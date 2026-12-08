"""
Resolve E3SM machine/compiler YAML configs into one dictionary of values, which is
either written as a CMake initial-cache file (`cmake -C <file>`) or read by name
by the buildlibs that compose their own command lines.

Config files live in cime_config/machines/yaml_configs. They are layered in this
order (missing files are skipped, later layers override/extend earlier ones):

    universal.yaml -> <compiler>.yaml -> <machine>.yaml -> <machine>_<compiler>.yaml

Each file may contain (all optional; a typo in a key is an error):

    include:    [name, ...]                        # apply those layer files first
    set:        {NAME: value}                      # assign (YAML bools are CMake BOOLs)
    append:     {NAME: "string"}                   # space-join onto the current value
    components: {COMP: {append: {NAME: "string"}}} # additions for one component only
    when:       [{if: {cond...}, set: ..., append: ..., components: ...}, ...]

Within a file: 'set', 'append', 'components', then each 'when' entry in order (an entry
without 'if' always applies; use it to pin the order of appended flags).

Conditions (all keys of an 'if' must hold): threaded (bool), arch, mpilib,
compiler_version, debug (bool), machine, compiler. A value may be a scalar (equality),
a list (any-of), {not: <cond>}, or, for compiler_version only, a string like ">=10".

Component additions are not applied to the global values. They are stored as
E3SM_COMP_<COMP>_APPEND_<NAME>, which components/cmake/component_flags.cmake appends
to <NAME> when it sets up COMP, and which MachineConfig applies for the buildlibs.

String values may use ${env:VAR}, expanded lazily: only the values actually used
(emitted in the cache file, or read from a MachineConfig) need the variable to be set.
The cache file only has plain (non-FORCE) entries, so -D options win over it.
"""

import fnmatch
import os
import platform
import re
import subprocess
from pathlib import Path

import yaml

from CIME.utils import expect

DEFAULT_CONFIG_DIR = (
    Path(__file__).resolve().parents[2] / "cime_config" / "machines" / "yaml_configs"
)

_CONTEXT_KEYS = ("threaded", "arch", "mpilib", "compiler_version", "debug", "machine", "compiler")
_BLOCK_KEYS = ("set", "append", "components")
_COMP_RE = re.compile(r"^E3SM_COMP_(.+?)_APPEND_(.+)$")
_ENV_RE = re.compile(r"\$\{env:([A-Za-z_][A-Za-z0-9_]*)\}")


###############################################################################
def _version_tuple(s):
###############################################################################
    return tuple(int(x) for x in re.findall(r"\d+", s))


###############################################################################
def _match(cond, actual, key):
###############################################################################
    if isinstance(cond, dict):
        expect(set(cond) == {"not"}, f"Bad condition for '{key}': {cond} (only 'not' allowed)")
        return not _match(cond["not"], actual, key)
    if isinstance(cond, list):
        return any(_match(c, actual, key) for c in cond)
    if key == "compiler_version" and isinstance(cond, str):
        m = re.match(r"^(>=|<=|>|<)\s*(.+)$", cond)
        expect(m, f"Bad compiler_version condition '{cond}'")
        op, ref, act = m.group(1), _version_tuple(m.group(2)), _version_tuple(actual)
        return {">=": act >= ref, "<=": act <= ref, ">": act > ref, "<": act < ref}[op]
    return cond == actual


###############################################################################
def expand_env(value, where="value"):
###############################################################################
    def repl(m):
        expect(m.group(1) in os.environ, f"{where}: environment variable {m.group(1)} is not set")
        return os.environ[m.group(1)]

    return _ENV_RE.sub(repl, value)


###############################################################################
def _check_keys(d, allowed, where):
###############################################################################
    expect(isinstance(d, dict), f"{where}: expected a mapping, got {type(d).__name__}")
    bad = set(d) - set(allowed)
    expect(not bad, f"{where}: unknown key(s) {sorted(bad)}; allowed: {list(allowed)}")


###############################################################################
class _Resolver:
###############################################################################
    def __init__(self, ctx, config_dir):
        self.ctx, self.config_dir = dict(ctx), Path(config_dir)
        self.values = {}  # name -> str, or bool for CMake BOOLs

    def _holds(self, cond, where):
        _check_keys(cond, _CONTEXT_KEYS, f"{where}: 'if'")
        for key, c in cond.items():
            expect(self.ctx.get(key) is not None,
                   f"{where}: condition on '{key}' but no value was provided")
            if callable(self.ctx[key]):  # computed only when a rule needs it (compiler version)
                self.ctx[key] = self.ctx[key](self)
            if not _match(c, self.ctx[key], key):
                return False
        return True

    def _append(self, block, where):
        for name, v in block.items():
            cur = self.values.get(name, "")
            expect(not isinstance(cur, bool), f"{where}: cannot append to BOOL variable {name}")
            self.values[name] = f"{cur} {v}".strip()

    def _apply(self, data, where):
        for name, v in (data.get("set") or {}).items():
            self.values[name] = v if isinstance(v, bool) else str(v)
        self._append(data.get("append") or {}, where)
        for comp, body in (data.get("components") or {}).items():
            _check_keys(body, ("append",), f"{where}: components.{comp}")
            self._append({f"E3SM_COMP_{comp}_APPEND_{n}": v
                          for n, v in (body.get("append") or {}).items()}, where)

    def apply_file(self, path):
        with open(path) as f:
            data = yaml.safe_load(f) or {}
        _check_keys(data, ("include",) + _BLOCK_KEYS + ("when",), path.name)
        for name in data.get("include") or []:  # e.g. gnugpu.yaml starts from gnu.yaml
            expect((self.config_dir / f"{name}.yaml").is_file(), f"{path.name}: cannot include {name}.yaml")
            self.apply_file(self.config_dir / f"{name}.yaml")
        self._apply(data, path.name)
        for i, entry in enumerate(data.get("when") or []):
            where = f"{path.name}: when[{i}]"
            _check_keys(entry, _BLOCK_KEYS + ("if",), where)
            # an entry without 'if' always applies; useful to pin ordering
            if "if" not in entry or self._holds(entry["if"], where):
                self._apply(entry, where)

    def post_process(self):
        """
        Mirror cime_config/machines/cmake_macros/post_process.cmake, which runs after
        all the layers: derive the compilers from the MPI lib (unless set already),
        and add CPPDEFS_DEBUG to CPPDEFS in debug builds.
        """
        if not self.values.get("CMAKE_Fortran_COMPILER"):
            serial = self.ctx["mpilib"] == "mpi-serial"
            for lang, ser, mpi in (("Fortran", "SFC", "MPIFC"), ("C", "SCC", "MPICC"),
                                   ("CXX", "SCXX", "MPICXX")):
                comp = self.values.get(ser if serial else mpi)
                if comp:
                    self.values[f"CMAKE_{lang}_COMPILER"] = comp
        if self.ctx.get("debug") and self.values.get("CPPDEFS_DEBUG"):
            self._append({"CPPDEFS": self.values["CPPDEFS_DEBUG"]}, "post_process")


###############################################################################
def resolve(machine, compiler, threaded, mpilib, compiler_version=None, arch=None,
            debug=None, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    Returns (values, files): values maps NAME -> str (or bool), files are the layers used.
    compiler_version may be a string or a callable(resolver) -> string, which
    is only invoked if some rule actually needs it.
    """
    names = ["universal", compiler, machine, f"{machine}_{compiler}"]
    files = [Path(config_dir) / f"{n}.yaml" for n in names if (Path(config_dir) / f"{n}.yaml").is_file()]
    expect(any(f.stem in (machine, f"{machine}_{compiler}") for f in files),
           f"No yaml config for machine '{machine}' with compiler '{compiler}': "
           f"expected {machine}.yaml or {machine}_{compiler}.yaml in {config_dir}")
    r = _Resolver({
        "machine": machine, "compiler": compiler, "threaded": bool(threaded),
        "mpilib": mpilib, "debug": debug, "compiler_version": compiler_version,
        "arch": arch or platform.machine(),
    }, config_dir)
    for f in files:
        r.apply_file(f)
    r.post_process()
    return r.values, files


###############################################################################
class MachineConfig(dict):
###############################################################################
    """
    The resolved values as seen by one component: its additions are folded in, lookups
    expand ${env:...}, and a variable that is not set reads as "" (BOOLs as "TRUE"/"FALSE").
    """
    def __init__(self, values, component):
        super().__init__({k: v for k, v in values.items() if not _COMP_RE.match(k)})
        for name, val in values.items():
            m = _COMP_RE.match(name)
            if m and m.group(1) == component:
                self[m.group(2)] = f"{self.get(m.group(2), '')} {val}".strip()

    def __missing__(self, key):
        return ""

    def __getitem__(self, key):
        v = super().__getitem__(key)
        return ("TRUE" if v else "FALSE") if isinstance(v, bool) else expand_env(v, key)


###############################################################################
def to_cache_script(values, files, select=None):
###############################################################################
    """CMake script of plain cache entries; select: optional fnmatch globs of names to emit."""
    lines = ["# Generated by share/build/yaml_config.py -- DO NOT EDIT.",
             "# Layers: " + ", ".join(f.name for f in files),
             # lets the CMakeLists know not to include the case's Macros.cmake
             'set(E3SM_YAML_CONFIG ON CACHE BOOL "E3SM machine config comes from yaml")']
    for name, val in values.items():
        if select is not None and not any(fnmatch.fnmatchcase(name, g) for g in select):
            continue
        if isinstance(val, bool):
            lines.append(f'set({name} "{"ON" if val else "OFF"}" CACHE BOOL "E3SM machine config")')
        else:
            esc = expand_env(val, name).replace("\\", "\\\\").replace('"', '\\"').replace("$", "\\$")
            lines.append(f'set({name} "{esc}" CACHE STRING "E3SM machine config")')
    return "\n".join(lines) + "\n"


###############################################################################
def detect_compiler_version(exe):
###############################################################################
    out = subprocess.run([exe, "--version"], capture_output=True, text=True, check=True).stdout
    m = re.search(r"\d+(\.\d+)+", out)
    expect(m, f"Could not parse a version from '{exe} --version'")
    return m.group(0)


###############################################################################
def resolve_for_case(case, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    Resolve for a CIME case (only needs get_value() and get_build_threaded()). Must be
    called with the module environment loaded: the compiler version, if a rule needs
    it, is queried from the resolved Fortran compiler.
    """
    def fortran_version(resolver):
        sfc = resolver.values.get("SFC")
        expect(sfc is not None, "compiler_version needed, but SFC has not been set yet")
        return detect_compiler_version(sfc)

    return resolve(
        machine=case.get_value("MACH"),
        compiler=case.get_value("COMPILER"),
        threaded=case.get_build_threaded(),
        mpilib=case.get_value("MPILIB"),
        compiler_version=fortran_version,
        debug=bool(case.get_value("DEBUG")),
        config_dir=config_dir,
    )
