"""
Reproducible Climate Statistics testing using multi-instance capability.

This test runs multiple EAMxx instances with different perturbation seeds
and uses statistical tests to verify that the climate state is identical
between different runs.

Two designs are available, selected by the 'design' entry of RCS_DEFAULTS
below:

- seasonal (default): one 40-day run per start month (boreal winter and
  boreal summer by default), written as 10-day means. The first chunk is
  discarded as spin-up and the rest are averaged, giving one value per
  member and season. Each of those samples is iid across members. Every
  (variable, season, region, test) is one sub-test, and the overall
  decision applies one multiple-testing correction across the whole family.
- monthly: the original design, a 12-month run of monthly means. With the
  default 'allmean' analysis each member's months are averaged into one
  value per variable and region.

Both designs compute area-weighted means over the regions in the 'regions'
entry (global plus five latitude bands by default) and test each region
separately, so a regional change that cancels in the global mean is still
seen. Set 'regions' to [["global", -90, 90]] for global means only.

RCS inherits from SystemTestsCommon and only overrides:
- setup_phase (to check the multi-instance setup)
- run_phase (to run each season with per-instance seeds and output files)
- generate_baseline_phase (move needed hist files to baseline directory)
- compare_baseline_phase (to run the statistical tests)

RCS relies on two util files:
- rcs_perts.py: seeds, and functions to write per-instance yaml files
- rcs_stats.py: functions to conduct statistical testing
"""

import glob
import json
import logging
import sys
from pathlib import Path

import CIME.test_status
import CIME.utils
from CIME.status import append_testlog
from CIME.SystemTests.system_tests_common import SystemTestsCommon
from CIME.utils import expect

logger = logging.getLogger(__name__)

# --------------------------------------------------------------------------------------------------
# Default configuration
#
# The test always runs with these settings; change them here to switch design. Ensemble size is
# set by the test name (_C32 or _N32), not here.
# --------------------------------------------------------------------------------------------------
RCS_DEFAULTS = {
    # 'seasonal' (40-day runs, 10-day means) or 'monthly' (12-month run, monthly means)
    "design": "seasonal",
    # seasonal design: start months, start day, run length, spin-up discard and averaging chunk
    "start_months": [1, 7],
    "start_day": 1,
    "run_days": 40,
    "discard_days": 10,
    "avg_chunk_days": 10,
    # both designs: regions for area-weighted means, each [name, lat_min, lat_max]
    "regions": [
        ["global", -90.0, 90.0],
        ["sh_polar", -90.0, -60.0],
        ["sh_midlat", -60.0, -30.0],
        ["tropics", -30.0, 30.0],
        ["nh_midlat", 30.0, 60.0],
        ["nh_polar", 60.0, 90.0],
    ],
    # seasonal design: tests run on every sample, and the family-wide correction
    "tests": ["ks", "ttest"],
    "alpha": 0.01,
    "correction": "fdr",  # bonferroni, fdr, by or none
    "max_failed": 0,
    # monthly design: run length in months, single test, correction over variables and regions
    "monthly_months": 12,
    "monthly_test": "ks",
    "monthly_correction": "bonferroni",  # bonferroni, fdr or none (no BY in this path)
    # seeds: 'hashed' (disjoint between baseline and test) or 'index' (legacy, seed = member)
    "seed_scheme": "hashed",
}

SEEDS_FILE_NAME = "rcs_seeds.json"


# pylint: disable=too-few-public-methods
class RCS(SystemTestsCommon):
    """Reproducible Climate Statistics Test using multi-instance capability"""

    # File pattern for multi-instance ensemble output files
    # Use ???? as placeholder for 4-digit instance number
    ENSEMBLE_FILE_PATTERN = "*.scream_????.h.AVERAGE.*.nc"
    # Seasonal design: {tag} is the season tag, e.g. m01
    SEASONAL_FILE_PATTERN = "*.scream_{tag}_????.h.AVERAGE.*.nc"

    # ----------------------------------------------------------------------------------------------
    # Helpers
    # ----------------------------------------------------------------------------------------------
    @staticmethod
    def _season_tag(month):
        return f"m{int(month):02d}"

    def _role(self):
        """'baseline' when generating a baseline, otherwise 'test'."""
        return "baseline" if self._case.get_value("GENERATE_BASELINE") else "test"

    def _git_hash(self):
        srcroot = self._case.get_value("SRCROOT")
        commit = CIME.utils.get_current_commit(repo=srcroot)
        return commit.strip() if commit else "unknown"

    @staticmethod
    def _import_sibling(name):
        """Import rcs_perts or rcs_stats from this directory."""
        path = Path(__file__).parent / f"{name}.py"
        expect(path.exists(), f"Cannot find {name}.py at {path}")
        script_dir = str(Path(__file__).parent)
        if script_dir not in sys.path:
            sys.path.insert(0, script_dir)
        # pylint: disable=import-outside-toplevel
        import importlib
        return importlib.import_module(name)

    def _patterns(self, cfg):
        if cfg["design"] == "monthly":
            return [self.ENSEMBLE_FILE_PATTERN]
        return [self.SEASONAL_FILE_PATTERN.replace("{tag}", self._season_tag(m))
                for m in cfg["start_months"]]

    # ----------------------------------------------------------------------------------------------
    # Phases
    # ----------------------------------------------------------------------------------------------
    # pylint: disable=too-many-arguments, too-many-positional-arguments
    def setup_phase(
        self,
        clean=False,
        test_mode=False,
        reset=False,
        keep=False,
        disable_git=False,
    ):
        """setup phase implementation"""
        # first call the parent method and flush
        self.setup_indv(
            clean=clean,
            test_mode=test_mode,
            reset=reset,
            keep=keep,
            disable_git=disable_git,
        )
        self._case.flush()

        # get n_inst
        n_inst = int(self._case.get_value("NINST_ATM"))
        # we really don't want people to run this test with n_inst=1
        expect(
            n_inst > 1,
            f"NINST_ATM = {n_inst}. This test requires NINST_ATM > 1. "
            "Consider setting NINST_ATM > 1 in your env_run.xml "
            "or use _C# specifier in test name for a multi-driver "
            "multi-instance setup (producing # pelayout copies), "
            "or _N# for a single-driver multi-instance setup "
            "(dividing specified pelayout among # instances)."
        )

        # the run length is part of the design, set in run_phase; a _L option in the test name
        # would be silently overwritten there, so refuse it rather than imply it had an effect
        case_opts = CIME.utils.parse_test_name(self._casebaseid)[1] or []
        length_opts = [opt for opt in case_opts if opt.startswith("L")]
        expect(
            not length_opts,
            f"RCS does not accept a run length option in the test name ({length_opts[0]}). "
            "The run length is fixed by the RCS design in RCS_DEFAULTS in rcs.py."
            if length_opts else "",
        )

    def run_phase(self):
        """Run one ensemble per season (seasonal) or one 12-month ensemble (monthly)."""
        cfg = RCS_DEFAULTS
        perts = self._import_sibling("rcs_perts")

        run_dir = Path(self._case.get_value("RUNDIR"))
        n_inst = int(self._case.get_value("NINST_ATM"))
        input_yaml = str(run_dir / "data" / "scream_input.yaml")
        output_yaml = str(run_dir / "data" / "monthly_average.yaml")

        role = self._role()
        git_hash = self._git_hash()
        seed_log = {
            "design": cfg["design"],
            "role": role,
            "git_hash": git_hash,
            "seed_scheme": cfg["seed_scheme"],
            "seeds": {},
        }

        def seeds_for(tag):
            if cfg["seed_scheme"] == "index":
                return {i: i for i in range(1, n_inst + 1)}
            return perts.ensemble_seeds(git_hash, role, tag, n_inst)

        if cfg["design"] == "monthly":
            # A rerun with a smaller monthly_months would otherwise keep the later months
            self._remove_stale(run_dir, self.ENSEMBLE_FILE_PATTERN)
            self._case.set_value("STOP_OPTION", "nmonths")
            self._case.set_value("STOP_N", int(cfg["monthly_months"]))
            self._case.flush()
            seeds = seeds_for("")
            seed_log["seeds"]["monthly"] = seeds
            perts.prepare_instance_yamls(input_yaml, output_yaml, seeds)
            self._write_seed_log(run_dir, seed_log)
            self.run_indv()
            return

        # A rerun with a shorter run_days or other start_months would otherwise pick up
        # history chunks left in RUNDIR by an earlier run, in the comparison and the baseline
        self._remove_stale(run_dir, self.SEASONAL_FILE_PATTERN.replace("{tag}", "m??"))

        orig_start = self._case.get_value("RUN_STARTDATE")
        year = orig_start.split("-")[0]
        n_chunks = cfg["run_days"] // cfg["avg_chunk_days"]
        try:
            for month in cfg["start_months"]:
                tag = self._season_tag(month)
                start = f"{year}-{int(month):02d}-{int(cfg['start_day']):02d}"
                self._case.set_value("RUN_STARTDATE", start)
                self._case.set_value("STOP_OPTION", "ndays")
                self._case.set_value("STOP_N", int(cfg["run_days"]))
                self._case.flush()
                # Rebuild the atm namelist so date-dependent defaults (e.g. a July initial
                # condition) are in the base yaml before it is copied per instance below
                self._case.create_namelists(component="atm")

                seeds = seeds_for(tag)
                seed_log["seeds"][tag] = seeds
                perts.prepare_instance_yamls(
                    input_yaml,
                    output_yaml,
                    seeds,
                    tag=tag,
                    freq=int(cfg["avg_chunk_days"]),
                    freq_units="ndays",
                )
                self._write_seed_log(run_dir, seed_log)
                logger.info(
                    "RCS season %s: start %s, %d days in %d chunks, %d members, role %s",
                    tag, start, cfg["run_days"], n_chunks, n_inst, role,
                )
                append_testlog(
                    f"RCS season {tag}: start {start}, role {role}, "
                    f"seeds {sorted(seeds.values())}",
                    self._orig_caseroot,
                )
                self.run_indv(suffix=None)
        finally:
            self._case.set_value("RUN_STARTDATE", orig_start)
            self._case.flush()

    @staticmethod
    def _remove_stale(directory, pattern):
        """Delete history files from an earlier run that match pattern in directory."""
        stale = sorted(glob.glob(str(directory / pattern)))
        for old in stale:
            Path(old).unlink()
        if stale:
            logger.info("RCS: removed %d stale history files from %s", len(stale), directory)

    @staticmethod
    def _write_seed_log(run_dir, seed_log):
        with open(run_dir / SEEDS_FILE_NAME, "w", encoding="utf-8") as f:
            json.dump(seed_log, f, indent=1)

    def generate_baseline_phase(self):
        """generate a new baseline case based on the current test"""
        # might as well call the parent method first
        psuccess, pshort, plong = super().generate_baseline_phase()
        cfg = RCS_DEFAULTS

        with CIME.utils.SharedArea():
            # get the baseline and run directories
            baseline_root = Path(self._case.get_value("BASELINE_ROOT"))
            basegen_case = self._case.get_value("BASEGEN_CASE")
            base_gen_dir = baseline_root / basegen_case
            run_dir = Path(self._case.get_value("RUNDIR"))

            for pattern in self._patterns(cfg):
                # remove stale baseline files for this pattern, so a smaller
                # ensemble does not inherit members from an older baseline;
                # this is safe because cime forces users to use -o
                self._remove_stale(base_gen_dir, pattern)

                for src in sorted(glob.glob(str(run_dir / pattern))):
                    tgt = base_gen_dir / Path(src).name
                    plong += f"Copying ... \n \t {src} \n ... to ... \n \t {tgt} \n\n"
                    CIME.utils.safe_copy(str(src), str(tgt), preserve_meta=False)

            seed_src = run_dir / SEEDS_FILE_NAME
            if seed_src.is_file():
                CIME.utils.safe_copy(
                    str(seed_src), str(base_gen_dir / SEEDS_FILE_NAME), preserve_meta=False
                )

        return psuccess, pshort, plong

    def _expected_members(self, base_dir):
        """
        Members each side should have: the run from NINST_ATM, the baseline from the seed log
        saved with it (skipped for a baseline without one). The sides need not be equal.
        """
        n_inst = int(self._case.get_value("NINST_ATM"))
        expected = {"run": [f"{i:04d}" for i in range(1, n_inst + 1)]}
        base_file = Path(base_dir) / SEEDS_FILE_NAME
        if base_file.is_file():
            with open(base_file, "r", encoding="utf-8") as f:
                base_seeds = json.load(f).get("seeds", {})
            expected["baseline"] = {
                tag: [f"{int(i):04d}" for i in seeds] for tag, seeds in base_seeds.items()
            }
        return expected

    @staticmethod
    def _baseline_design(base_dir):
        """The design recorded in the baseline's seed log, or None if it has none."""
        base_file = Path(base_dir) / SEEDS_FILE_NAME
        if not base_file.is_file():
            return None
        with open(base_file, "r", encoding="utf-8") as f:
            return json.load(f).get("design")

    def compare_baseline_phase(self):
        """compare phase implementation"""
        # if we are resubmitting, then we don't do the comparison
        if int(self._case.get_value("RESUBMIT")) > 0:
            return True, "", "Skipping due to resubmit"

        cfg = RCS_DEFAULTS

        # get the run and baseline directories
        run_dir = self._case.get_value("RUNDIR")
        baseline_root = Path(self._case.get_value("BASELINE_ROOT"))
        basecmp_case = self._case.get_value("BASECMP_CASE")
        base_dir = baseline_root / basecmp_case

        # a baseline made with the other design has different files and samples, so stop with
        # a clear message rather than a missing-files error (skipped for a baseline without
        # a seed log, or with one written before the design was recorded)
        base_design = self._baseline_design(base_dir)
        if base_design is not None and base_design != cfg["design"]:
            comments = (
                f"RCS design mismatch: the baseline in {base_dir} was generated with the "
                f"'{base_design}' design, but this test uses the '{cfg['design']}' design. "
                "Generate a new baseline with the current design."
            )
            return False, "", comments

        # note be extra safe and import whole file
        # because we want to avoid import errors of needed pkgs
        rcss = self._import_sibling("rcs_stats")

        if cfg["design"] == "monthly":
            comments, new_ts = rcss.run_stats_comparison(
                run_dir,
                str(base_dir),
                analysis_type="allmean",
                test_type=cfg["monthly_test"],
                alpha=cfg["alpha"],
                correction_method=cfg["monthly_correction"],
                max_failed_vars=cfg["max_failed"],
                regions=cfg["regions"],
                run_file_pattern=self.ENSEMBLE_FILE_PATTERN,
                base_file_pattern=self.ENSEMBLE_FILE_PATTERN,
            )
        else:
            comments, new_ts = rcss.run_seasonal_comparison(
                run_dir,
                str(base_dir),
                [self._season_tag(m) for m in cfg["start_months"]],
                file_pattern=self.SEASONAL_FILE_PATTERN,
                n_discard=cfg["discard_days"] // cfg["avg_chunk_days"],
                regions=cfg["regions"],
                tests=cfg["tests"],
                alpha=cfg["alpha"],
                correction=cfg["correction"],
                max_failed=cfg["max_failed"],
                n_chunks=cfg["run_days"] // cfg["avg_chunk_days"],
                expected_members=self._expected_members(base_dir),
            )

        return new_ts == "PASS", "", comments
