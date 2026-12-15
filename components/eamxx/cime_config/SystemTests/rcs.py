"""
Reproducible Climate Statistics testing using multi-instance capability.

This test runs multiple EAMxx instances with different perturbation seeds
and uses statistical tests to verify that the climate state is identical
between different runs.

Two designs are available, selected by the 'design' entry of the RCS
configuration (see RCS_DEFAULTS below and the optional rcs_config.json in
CASEROOT):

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
- rcs_perts.py: seeds, and functions to duplicate and modify yaml files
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
# Any key can be overridden by an rcs_config.json file in CASEROOT, for example written by a
# testmod's shell_commands. Ensemble size is set by the test name (_C32 or _N32), not here.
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
    "correction": "fdr",
    "max_failed": 0,
    # monthly design: run length in months, single test, correction over variables and regions
    "monthly_months": 12,
    "monthly_test": "ks",
    "monthly_correction": "bonferroni",
    # seeds: 'hashed' (disjoint between baseline and test) or 'index' (legacy, seed = member)
    "seed_scheme": "hashed",
}

CONFIG_FILE_NAME = "rcs_config.json"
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
    # Configuration helpers
    # ----------------------------------------------------------------------------------------------
    def _rcs_config(self):
        """Return RCS_DEFAULTS updated with CASEROOT/rcs_config.json, validated."""
        cfg = json.loads(json.dumps(RCS_DEFAULTS))
        cfg_file = Path(self._case.get_value("CASEROOT")) / CONFIG_FILE_NAME
        if cfg_file.is_file():
            with open(cfg_file, "r", encoding="utf-8") as f:
                user_cfg = json.load(f)
            unknown = sorted(set(user_cfg) - set(cfg))
            expect(not unknown, f"Unknown keys in {cfg_file}: {unknown}")
            cfg.update(user_cfg)

        expect(cfg["design"] in ("seasonal", "monthly"), f"Unknown design {cfg['design']}")
        expect(len(cfg["regions"]) > 0, "regions must not be empty")
        # The monthly design's correction has no BY branch, so it is limited to these methods
        expect(cfg["monthly_correction"] in ("bonferroni", "fdr", "none"),
               f"Unknown monthly_correction {cfg['monthly_correction']} "
               "(bonferroni, fdr or none)")
        expect(cfg["correction"] in ("bonferroni", "fdr", "by", "none"),
               f"Unknown correction {cfg['correction']} (bonferroni, fdr, by or none)")
        expect(cfg["seed_scheme"] in ("hashed", "index"),
               f"Unknown seed_scheme {cfg['seed_scheme']}")
        if cfg["design"] == "seasonal":
            chunk = cfg["avg_chunk_days"]
            expect(chunk > 0, "avg_chunk_days must be positive")
            expect(cfg["run_days"] % chunk == 0 and cfg["discard_days"] % chunk == 0,
                   "run_days and discard_days must be multiples of avg_chunk_days")
            expect(cfg["run_days"] > cfg["discard_days"],
                   "run_days must be longer than discard_days")
            expect(len(cfg["start_months"]) > 0, "start_months must not be empty")
            expect(len(set(cfg["start_months"])) == len(cfg["start_months"]),
                   "start_months must be unique")
            expect(len(cfg["tests"]) > 0, "tests must not be empty")
        return cfg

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
        # validate the configuration early, so a bad rcs_config.json fails at setup
        self._rcs_config()

    def run_phase(self):
        """Run one ensemble per season (seasonal) or one 12-month ensemble (monthly)."""
        cfg = self._rcs_config()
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
    def _remove_stale(run_dir, pattern):
        """Delete history files from an earlier run that match pattern in RUNDIR."""
        stale = sorted(glob.glob(str(run_dir / pattern)))
        for old in stale:
            Path(old).unlink()
        if stale:
            logger.info("RCS: removed %d history files from an earlier run", len(stale))

    @staticmethod
    def _write_seed_log(run_dir, seed_log):
        with open(run_dir / SEEDS_FILE_NAME, "w", encoding="utf-8") as f:
            json.dump(seed_log, f, indent=1)

    def generate_baseline_phase(self):
        """generate a new baseline case based on the current test"""
        # might as well call the parent method first
        psuccess, pshort, plong = super().generate_baseline_phase()
        cfg = self._rcs_config()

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
                for old in glob.glob(str(base_gen_dir / pattern)):
                    Path(old).unlink()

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

    def _seed_overlap_note(self, run_dir, base_dir):
        """Return a warning line if the run and baseline share any seed, else ''."""
        run_file = Path(run_dir) / SEEDS_FILE_NAME
        base_file = Path(base_dir) / SEEDS_FILE_NAME
        if not (run_file.is_file() and base_file.is_file()):
            return "Seed overlap check skipped: rcs_seeds.json missing on one side\n"
        with open(run_file, "r", encoding="utf-8") as f:
            run_seeds = json.load(f)["seeds"]
        with open(base_file, "r", encoding="utf-8") as f:
            base_seeds = json.load(f)["seeds"]
        shared = {}
        for tag, seeds in run_seeds.items():
            common = set(seeds.values()) & set(base_seeds.get(tag, {}).values())
            if common:
                shared[tag] = len(common)
        if shared:
            return (f"WARNING: run and baseline share seeds {shared}; "
                    "members with equal seeds are not independent draws\n")
        return "Seed overlap check: run and baseline seeds are disjoint\n"

    def compare_baseline_phase(self):
        """compare phase implementation"""
        # if we are resubmitting, then we don't do the comparison
        if int(self._case.get_value("RESUBMIT")) > 0:
            return True, "", "Skipping due to resubmit"

        cfg = self._rcs_config()

        # get the run and baseline directories
        run_dir = self._case.get_value("RUNDIR")
        baseline_root = Path(self._case.get_value("BASELINE_ROOT"))
        basecmp_case = self._case.get_value("BASECMP_CASE")
        base_dir = baseline_root / basecmp_case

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

        comments = self._seed_overlap_note(run_dir, base_dir) + comments
        return new_ts == "PASS", "", comments
