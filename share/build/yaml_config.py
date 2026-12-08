#!/usr/bin/env python3
"""
Resolve E3SM machine/compiler YAML configs into a single CMake initial-cache
file, to be passed to CMake via `cmake -C <file>`.

Config files live in cime_config/machines/yaml_configs and are layered in this
order (missing files are skipped, later layers override/extend earlier ones):

    universal.yaml -> <compiler>.yaml -> <machine>.yaml -> <machine>_<compiler>.yaml

Each file may contain (all optional):

    set:    {NAME: value | {value: v, type: T}}     # assign
    append: {NAME: "string"}                        # space-join onto current value
    when:   [{if: {cond...}, set: {...}, append: {...}}, ...]

Within a file: 'set', then 'append', then each 'when' entry in order (an entry
without 'if' always applies; use it when the order of appended flags matters).

Conditions (all keys of an 'if' must hold). Keys:
    threaded (bool), arch (str), mpilib (str), component (str),
    compiler_version (str), debug (bool), machine (str), compiler (str)
A condition value may be a scalar (equality), a list (any-of),
{not: <cond>}, or, for compiler_version only, a string like ">=10".

String values may use ${env:VAR}. It is expanded lazily, only for values that are
actually used (emitted by to_cache_script, or read through get_value), so an unset
variable only errors if some consumer really needs that value.

The output uses only plain (non-FORCE) cache entries, so -D options given to
cmake before -C take precedence over the machine config.
"""

import argparse
import fnmatch
import os
import platform
import re
import subprocess
import sys
from pathlib import Path

import yaml

DEFAULT_CONFIG_DIR = (
    Path(__file__).resolve().parents[2] / "cime_config" / "machines" / "yaml_configs"
)

_CONTEXT_KEYS = (
    "threaded", "arch", "mpilib", "component", "compiler_version",
    "debug", "machine", "compiler",
)
_FILE_KEYS = ("set", "append", "when")
_WHEN_KEYS = ("if", "set", "append")
_ENV_RE = re.compile(r"\$\{env:([A-Za-z_][A-Za-z0-9_]*)\}")


class ConfigError(Exception):
    pass


###############################################################################
def layer_files(machine, compiler, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """Existing layer files, in application order."""
    config_dir = Path(config_dir)
    names = ["universal", compiler, machine, f"{machine}_{compiler}"]
    return [config_dir / f"{n}.yaml" for n in names if (config_dir / f"{n}.yaml").is_file()]


###############################################################################
def has_machine_config(machine, compiler, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    True if a machine-specific layer exists. The universal and compiler layers alone
    are not a machine config: they are shared by all machines.
    """
    config_dir = Path(config_dir)
    return any((config_dir / f"{n}.yaml").is_file() for n in (machine, f"{machine}_{compiler}"))


###############################################################################
def _version_tuple(s):
###############################################################################
    return tuple(int(x) for x in re.findall(r"\d+", s))


###############################################################################
def _match(cond, actual, key):
###############################################################################
    if isinstance(cond, dict):
        if set(cond) != {"not"}:
            raise ConfigError(f"Bad condition for '{key}': {cond} (only 'not' allowed)")
        return not _match(cond["not"], actual, key)
    if isinstance(cond, list):
        return any(_match(c, actual, key) for c in cond)
    if key == "compiler_version" and isinstance(cond, str):
        m = re.match(r"^(>=|<=|>|<)\s*(.+)$", cond)
        if not m:
            raise ConfigError(f"Bad compiler_version condition '{cond}'")
        op, ref = m.group(1), _version_tuple(m.group(2))
        act = _version_tuple(actual)
        return {">=": act >= ref, "<=": act <= ref, ">": act > ref, "<": act < ref}[op]
    return cond == actual


###############################################################################
def expand_env(value, where="value"):
###############################################################################
    if not isinstance(value, str):
        return value

    def repl(m):
        if m.group(1) not in os.environ:
            raise ConfigError(f"{where}: environment variable {m.group(1)} is not set")
        return os.environ[m.group(1)]

    return _ENV_RE.sub(repl, value)


###############################################################################
def get_value(values, name, default=None):
###############################################################################
    """Value of a resolved variable, with ${env:...} expanded."""
    if name not in values:
        return default
    return expand_env(values[name][0], name)


###############################################################################
def _check_keys(d, allowed, where):
###############################################################################
    if not isinstance(d, dict):
        raise ConfigError(f"{where}: expected a mapping, got {type(d).__name__}")
    bad = set(d) - set(allowed)
    if bad:
        raise ConfigError(f"{where}: unknown key(s) {sorted(bad)}; allowed: {list(allowed)}")


###############################################################################
class _Resolver:
###############################################################################
    def __init__(self, ctx):
        self.ctx = dict(ctx)
        self.values = {}  # name -> (value, type)
        self.prov = {}    # name -> [source files that touched it]

    def _ctx_value(self, key, where):
        if key not in self.ctx or self.ctx[key] is None:
            raise ConfigError(f"{where}: condition on '{key}' but no value was provided")
        val = self.ctx[key]
        if callable(val):  # lazily computed (e.g. compiler version)
            val = val(self)
            self.ctx[key] = val
        return val

    def _holds(self, cond, where):
        _check_keys(cond, _CONTEXT_KEYS, f"{where}: 'if'")
        return all(_match(c, self._ctx_value(k, where), k) for k, c in cond.items())

    def _set(self, block, src, where):
        for name, v in block.items():
            typ = None
            if isinstance(v, dict):
                _check_keys(v, ("value", "type"), f"{where}: {name}")
                typ, v = v.get("type"), v["value"]
            if typ is None:
                typ = "BOOL" if isinstance(v, bool) else "STRING"
            if typ == "BOOL":
                if not isinstance(v, bool):
                    raise ConfigError(f"{where}: {name} has type BOOL but value {v!r}")
            else:
                v = v if isinstance(v, str) else str(v)
            self.values[name] = (v, typ)
            self.prov[name] = [src]

    def _append(self, block, src, where):
        for name, v in block.items():
            cur, typ = self.values.get(name, ("", "STRING"))
            if typ == "BOOL":
                raise ConfigError(f"{where}: cannot append to BOOL variable {name}")
            v = str(v)
            self.values[name] = (f"{cur} {v}".strip(), typ)
            self.prov.setdefault(name, []).append(src)

    def post_process(self):
        """
        Mirror cime_config/machines/cmake_macros/post_process.cmake, which runs after
        all the layers: derive the compilers from the MPI lib (unless set already),
        and add CPPDEFS_DEBUG to CPPDEFS in debug builds.
        """
        src = "post_process"
        if not self.values.get("CMAKE_Fortran_COMPILER", ("", None))[0]:
            serial = self.ctx["mpilib"] == "mpi-serial"
            for lang, ser, mpi in (("Fortran", "SFC", "MPIFC"), ("C", "SCC", "MPICC"),
                                   ("CXX", "SCXX", "MPICXX")):
                comp = self.values.get(ser if serial else mpi, ("", None))[0]
                if comp:
                    self.values[f"CMAKE_{lang}_COMPILER"] = (comp, "STRING")
                    self.prov[f"CMAKE_{lang}_COMPILER"] = [src]
        if self.ctx.get("debug") and self.values.get("CPPDEFS_DEBUG", ("", None))[0]:
            self._append({"CPPDEFS": self.values["CPPDEFS_DEBUG"][0]}, src, src)

    def apply_file(self, path):
        src = path.name
        with open(path) as f:
            data = yaml.safe_load(f) or {}
        _check_keys(data, _FILE_KEYS, src)
        self._set(data.get("set") or {}, src, src)
        self._append(data.get("append") or {}, src, src)
        for i, entry in enumerate(data.get("when") or []):
            where = f"{src}: when[{i}]"
            _check_keys(entry, _WHEN_KEYS, where)
            # an entry without 'if' always applies; useful to pin ordering
            if "if" not in entry or self._holds(entry["if"], where):
                self._set(entry.get("set") or {}, src, where)
                self._append(entry.get("append") or {}, src, where)


###############################################################################
def resolve(machine, compiler, threaded, mpilib, component=None,
            compiler_version=None, arch=None, debug=None,
            config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    Returns (values, provenance, files) where values maps NAME -> (value, type).
    compiler_version may be a string or a callable(resolver) -> string, which
    is only invoked if some rule actually needs it.
    """
    if not has_machine_config(machine, compiler, config_dir):
        raise ConfigError(f"No yaml config for machine '{machine}' with compiler '{compiler}': "
                          f"expected {machine}.yaml or {machine}_{compiler}.yaml in {config_dir}")
    files = layer_files(machine, compiler, config_dir)
    r = _Resolver({
        "machine": machine, "compiler": compiler, "threaded": bool(threaded),
        "mpilib": mpilib, "component": component, "debug": debug,
        "compiler_version": compiler_version,
        "arch": arch or platform.machine(),
    })
    for f in files:
        r.apply_file(f)
    r.post_process()
    return r.values, r.prov, files


# What the string-composing shared libs (mct, mpi-serial, spio) need from the machine config
STANDARD_MACRO_VARS = ("SFC", "SCC", "SCXX", "MPIFC", "MPICC", "MPICXX",
                       "CMAKE_Fortran_FLAGS", "CMAKE_C_FLAGS", "CMAKE_CXX_FLAGS",
                       "CPPDEFS", "CMAKE_EXE_LINKER_FLAGS")
# Derived by post_process (MPI compilers, or the serial ones for mpi-serial)
COMPILER_VARS = ("CMAKE_Fortran_COMPILER", "CMAKE_C_COMPILER", "CMAKE_CXX_COMPILER")


###############################################################################
def macro_dict(values, extra_vars=()):
###############################################################################
    """
    Machine config as a plain {name: str} dict, for consumers that build command
    lines themselves: STANDARD_MACRO_VARS, COMPILER_VARS and extra_vars, with
    ${env:...} expanded. Unset variables are "", BOOLs are "TRUE"/"FALSE".
    """
    result = {}
    for name in list(STANDARD_MACRO_VARS) + list(COMPILER_VARS) + list(extra_vars):
        v = get_value(values, name, "")
        if isinstance(v, bool):
            v = "TRUE" if v else "FALSE"
        result[name] = v.strip()
    return result


###############################################################################
def _cmake_escape(s):
###############################################################################
    return s.replace("\\", "\\\\").replace('"', '\\"').replace("$", "\\$")


###############################################################################
def to_cache_script(values, prov, files, header="", select=None):
###############################################################################
    """select: optional list of fnmatch globs; only matching names are emitted."""
    lines = ["# Generated by share/build/yaml_config.py -- DO NOT EDIT.",
             "# Layers: " + ", ".join(f.name for f in files)]
    lines += [f"# {h}" for h in header.splitlines()]
    # Lets the CMakeLists know that the machine config is already in the cache,
    # so that they must not include the case's Macros.cmake
    lines.append('set(E3SM_YAML_CONFIG ON CACHE BOOL "E3SM machine config comes from yaml")')
    for name, (val, typ) in values.items():
        if select is not None and not any(fnmatch.fnmatchcase(name, g) for g in select):
            continue
        lines.append(f"# {name} <- {', '.join(prov[name])}")
        if typ == "BOOL":
            val = "ON" if val else "OFF"
        if typ != "BOOL":
            val = expand_env(val, name)
        lines.append(f'set({name} "{_cmake_escape(val)}" CACHE {typ} "E3SM machine config")')
    return "\n".join(lines) + "\n"


###############################################################################
def detect_compiler_version(exe):
###############################################################################
    out = subprocess.run([exe, "--version"], capture_output=True, text=True, check=True).stdout
    m = re.search(r"\d+(\.\d+)+", out)
    if not m:
        raise ConfigError(f"Could not parse a version from '{exe} --version'")
    return m.group(0)


###############################################################################
def resolve_for_case(case, component, config_dir=DEFAULT_CONFIG_DIR):
###############################################################################
    """
    Resolve for a CIME case. `case` only needs get_value() and
    get_build_threaded(). Must be called with the module environment loaded
    (the compiler version is queried from the resolved Fortran compiler).
    """
    def fortran_version(resolver):
        sfc = resolver.values.get("SFC")
        if sfc is None:
            raise ConfigError("compiler_version needed, but SFC has not been set yet")
        return detect_compiler_version(sfc[0])

    return resolve(
        machine=case.get_value("MACH"),
        compiler=case.get_value("COMPILER"),
        threaded=case.get_build_threaded(),
        mpilib=case.get_value("MPILIB"),
        component=component,
        compiler_version=fortran_version,
        debug=bool(case.get_value("DEBUG")),
        config_dir=config_dir,
    )


###############################################################################
def write_cache_file(resolved, component, output_path, select=None):
###############################################################################
    """Write the (optionally filtered) cache script; returns its path, for `cmake -C`."""
    values, prov, files = resolved
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(to_cache_script(values, prov, files, f"component: {component}", select))
    return output_path


###############################################################################
def main(argv=None):
###############################################################################
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--machine", required=True)
    p.add_argument("--compiler", required=True)
    p.add_argument("--mpilib", default="openmpi")
    p.add_argument("--threaded", action="store_true")
    p.add_argument("--component", default=None)
    p.add_argument("--debug", action="store_true")
    p.add_argument("--arch", default=None, help="default: this host's")
    p.add_argument("--compiler-version", default=None,
                   help="default: queried from the resolved SFC if needed")
    p.add_argument("--config-dir", default=str(DEFAULT_CONFIG_DIR))
    p.add_argument("-o", "--output", default="-")
    a = p.parse_args(argv)

    cv = a.compiler_version
    if cv is None:
        cv = lambda r: detect_compiler_version(r.values["SFC"][0])  # noqa: E731
    values, prov, files = resolve(a.machine, a.compiler, a.threaded, a.mpilib,
                                  a.component, cv, a.arch, a.debug, a.config_dir)
    text = to_cache_script(values, prov, files, f"component: {a.component}")
    if a.output == "-":
        sys.stdout.write(text)
    else:
        Path(a.output).write_text(text)


if __name__ == "__main__":
    try:
        main()
    except ConfigError as e:
        sys.exit(f"ERROR: {e}")
