"""
CIME HOMME test. This class inherits from SystemTestsCommon
"""

import logging
import os
import re
import shutil

from CIME.build import post_build
from CIME.status import append_testlog
from CIME.SystemTests.system_tests_common import SystemTestsCommon
from CIME.test_utils import get_create_test_generate_args
from CIME.utils import (
    SharedArea,
    expect,
    get_scripts_root,
    gzip_existing_file,
    new_lid,
    run_cmd,
    run_cmd_no_fail,
)

logger = logging.getLogger(__name__)

# Markers written by HOMME's ctest wrapper scripts (test/reg_test/run_tests)
# when a test fails for a reason other than differing from the baseline.
_CHECK_RUN_FAIL_MARKERS = (
    "run failed for test",
    "did not pass",
    "timed out",
    "Timeout",
    "failed with message",
    "TOL EXCEEDED",
    "No RMS differences found",
)
# Marker written by diff_output.sh when cprnc finds the baseline differs.
_CHECK_DIFF_MARKER = "The files are different or missing"
# ctest summary lines, e.g. "\t  3 - swtc1 (Failed)"
_CTEST_FAILED_LINE = re.compile(r"^\s*\d+ - \S+ \(")


def get_check_diff_summary(log_text):
    """Classify a failed HOMME ``check`` target as a baseline diff.

    Args:
        log_text (str): Contents of the ``homme.log`` produced by ``cmake -t check``.

    Returns:
        str or None: Lines summarizing the diff, or ``None`` when the log shows no diff or any failure that is not a baseline diff.
    """
    if _CHECK_DIFF_MARKER not in log_text:
        return None

    if any(marker in log_text for marker in _CHECK_RUN_FAIL_MARKERS):
        return None

    return "\n".join(
        line
        for line in log_text.splitlines()
        if _CHECK_DIFF_MARKER in line or _CTEST_FAILED_LINE.match(line)
    )


class HommeBase(SystemTestsCommon):
    # Set by run_phase when the baseline comparison diffs; reported by
    # compare_baseline_phase so the framework records a BASELINE DIFF.
    _check_diff_summary = None

    def __init__(self, case, **kwargs):
        """
        initialize an object interface to the SMS system test
        """
        SystemTestsCommon.__init__(self, case, **kwargs)
        compiler = case.get_value("COMPILER")
        logger.info(f"[DEBUG] Detected compiler: {compiler}")
        case.load_env()
        self.csnd = "not defined"
        self.cmakesuffix = self.csnd

    @staticmethod
    def _parse_cmake_options(opts_string):
        """Parse a string of cmake options into a list of -DVAR=VAL flags.

        Supports '-DVAR=VAL', 'VAR=VAL', and 'VAR VAL' formats.

        Args:
            opts_string (str): Whitespace-separated CMake option string.

        Returns:
            list[str]: Parsed list of `-D...` CMake flags.
        """
        opts = []
        tokens = opts_string.strip().split()
        i = 0
        while i < len(tokens):
            tok = tokens[i]
            if tok.startswith("-D"):
                opts.append(tok)
                i += 1
            elif "=" in tok:
                opts.append(f"-D{tok}")
                i += 1
            elif i + 1 < len(tokens) and not tokens[i + 1].startswith("-"):
                opts.append(f"-D{tok}={tokens[i + 1]}")
                i += 2
            else:
                opts.append(f"-D{tok}")
                i += 1
        return opts

    def _get_extra_cmake_options(self):
        """Gather extra CMake options from HOMME_CMAKE_OPTIONS.

        Supports format 'OPT VAL ...' matching SCREAM_CMAKE_OPTIONS, or '-DOPT=VAL'.

        Returns:
            list[str]: Deduplicated list of `-D...` CMake flags.
        """
        homme_opts = self._case.get_value("HOMME_CMAKE_OPTIONS")
        if not homme_opts:
            return []
        opts_dict = {}
        for opt in self._parse_cmake_options(homme_opts):
            clean_opt = opt if opt.startswith("-D") else f"-D{opt}"
            var_name = clean_opt[2:].split("=")[0]
            opts_dict[var_name] = clean_opt
        return list(opts_dict.values())

    def build_phase(self, sharedlib_only=False, model_only=False):
        if not sharedlib_only:
            # Build HOMME
            srcroot = self._case.get_value("SRCROOT")
            mach = self._case.get_value("MACH")
            procs = self._case.get_value("TOTALPES")
            exeroot = self._case.get_value("EXEROOT")
            baseline = self._case.get_value("BASELINE_ROOT")
            basecmp = self._case.get_value("BASECMP_CASE")
            compare = self._case.get_value("COMPARE_BASELINE")
            gmake_j = self._case.get_value("GMAKE_J")
            cprnc = self._case.get_value("CCSM_CPRNC")
            is_debug = self._case.get_value("DEBUG")

            # Assign LID at start
            lid = new_lid(case=self._case)
            log_path = os.path.join(exeroot, f"homme.bldlog.{lid}")

            if compare:
                basename = basecmp
                baselinedir = baseline
            else:
                basename = ""
                baselinedir = exeroot

            expect(
                self.cmakesuffix != self.csnd,
                "ERROR in hommebaseclass: Must have cmakesuffix set up",
            )

            logger.info(
                f"[DEBUG] Machine: {mach}, Source root: {srcroot}, Total Procs: {procs}, Is Debug: {is_debug}"
            )
            cmake_cmd = "cmake -C {0}/components/homme/cmake/machineFiles/{1}{6}.cmake -DUSE_NUM_PROCS={2} {0}/components/homme -DHOMME_BASELINE_DIR={3}/{4} -DCPRNC_DIR={5}/..".format(
                srcroot, mach, procs, baselinedir, basename, cprnc, self.cmakesuffix
            )

            if is_debug:
                cmake_cmd += " -DCMAKE_BUILD_TYPE=Debug"

            extra_cmake_opts = self._get_extra_cmake_options()
            if extra_cmake_opts:
                extra_str = " ".join(extra_cmake_opts)
                logger.info(
                    f"[DEBUG] Appending extra CMake options to HOMME build: {extra_str}"
                )
                cmake_cmd += f" {extra_str}"

            logger.info(
                f"[DEBUG] Preparing to invoke CMake with constructed command: {cmake_cmd}"
            )

            run_cmd_no_fail(
                cmake_cmd,
                arg_stdout=log_path,
                combine_output=True,
                from_dir=exeroot,
            )
            run_cmd_no_fail(
                f"cmake --build . -j{gmake_j} -v -t test-execs",
                arg_stdout=log_path,
                combine_output=True,
                from_dir=exeroot,
            )

            post_build(self._case, [log_path], build_complete=True)

            # Prepend the LID as first line if log file exists
            if os.path.exists(log_path):
                with open(log_path, "r") as original:
                    original_content = original.read()
                with open(log_path, "w") as modified:
                    modified.write(f"LID: {lid}\n" + original_content)
                gzip_existing_file(log_path)
            else:
                logger.warning(
                    f"[WARN] Build log does not exist: {log_path}. Skipping LID prepend and gzip step."
                )

    def run_phase(self):
        rundir = self._case.get_value("RUNDIR")
        exeroot = self._case.get_value("EXEROOT")
        baseline = self._case.get_value("BASELINE_ROOT")
        compare = self._case.get_value("COMPARE_BASELINE")
        generate = self._case.get_value("GENERATE_BASELINE")
        basegen = self._case.get_value("BASEGEN_CASE")

        lid = new_lid(case=self._case)
        log = os.path.join(rundir, "homme.log." + lid)

        if generate:
            full_baseline_dir = os.path.join(baseline, basegen, "tests", "baseline")
            stat = run_cmd(
                "cmake --build . -j4 -v -t baseline",
                arg_stdout=log,
                combine_output=True,
                from_dir=exeroot,
            )[0]
            if stat == 0:
                if os.path.isdir(full_baseline_dir):
                    shutil.rmtree(full_baseline_dir)

                with SharedArea():
                    shutil.copytree(
                        os.path.join(exeroot, "tests", "baseline"),
                        full_baseline_dir,
                    )

        elif compare:
            stat = run_cmd(
                "cmake --build . -j4 -v -t check",
                arg_stdout=log,
                combine_output=True,
                from_dir=exeroot,
            )[0]

        else:
            stat = run_cmd(
                "cmake --build . -j4 -v -t baseline",
                arg_stdout=log,
                combine_output=True,
                from_dir=exeroot,
            )[0]
            if stat == 0:
                stat = run_cmd(
                    "cmake --build . -j4 -v -t check",
                    arg_stdout=log,
                    combine_output=True,
                    from_dir=exeroot,
                )[0]

        with open(log, "r") as fd:
            log_text = fd.read()

        # Add homme.log output to TestStatus.log so that it can
        # appear on the dashboard. Otherwise, the TestStatus.log
        # is pretty useless for this test.
        append_testlog(log_text)

        if stat != 0 and compare:
            # The check target also runs the baseline comparison, so a failure
            # caused only by a diff is a BASELINE DIFF, not a RUN FAIL.
            self._check_diff_summary = get_check_diff_summary(log_text)
            if self._check_diff_summary is not None:
                stat = 0

        if stat == 0:
            # Gzip the log file to be consistent with other CIME cases (bldglogs)
            gzip_existing_file(log)

        expect(stat == 0, "RUN FAIL for HOMME")

    # Homme is a bit of an oddball test since it's not really running the E3SM model
    # We need to override some methods to make the core infrastructure work.

    def generate_baseline_phase(self):
        return True, "skip", "skip"

    def compare_baseline_phase(self):
        if self._check_diff_summary is not None:
            return False, "DIFF", self._check_diff_summary

        return True, "", ""

    def bless_baseline_phase(self, baseline_root, baseline_name):
        # HOMME baselines are produced by its own build system during the run
        # phase, so re-run the test with baseline generation on.
        stat, out, _ = run_cmd(
            "{}/create_test {} {} --baseline-root {} -o --wait".format(
                get_scripts_root(),
                self._case.get_value("CASEBASEID"),
                get_create_test_generate_args(baseline_name),
                baseline_root,
            ),
            combine_output=True,
        )
        if stat != 0:
            return False, "HOMME baseline regen failed: '{}'".format(out)

        return True, None
