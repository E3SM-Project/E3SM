#!/usr/bin/env python3

import os
import re
import sys
from unittest import mock

import pytest

sys.path.insert(
    0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "SystemTests")
)

from hommebaseclass import HommeBase, get_check_diff_summary  # noqa: E402
from CIME.utils import CIMEError  # noqa: E402

LID = "251207-120000"

CHECK_LOG_PASS = """Test project /tmp/exeroot
    Start 1: swtc1
1/1 Test #1: swtc1 ............................   Passed    3.21 sec

100% tests passed, 0 tests failed out of 1
"""

CHECK_LOG_DIFF = """Test project /tmp/exeroot
    Start 1: swtc1
1/2 Test #1: swtc1 ............................***Failed    3.21 sec
Running test swtc1-run ... test swtc1-run was run successfully
Test name = swtc1
Examining cprnc baseline comparison output files
file = swtc1-run1.nc
The files are different or missing: DIFF_RESULT=DIFFERENT
CPRNC returned the following RMS differences
 RMS geop  1.2345E-05

    Start 2: swtc2
2/2 Test #2: swtc2 ............................   Passed    2.10 sec

50% tests passed, 1 tests failed out of 2

The following tests FAILED:
\t  1 - swtc1 (Failed)
Errors while running CTest
"""

CHECK_LOG_RUN_FAIL = """Test project /tmp/exeroot
    Start 1: swtc1
1/1 Test #1: swtc1 ............................***Failed    0.50 sec
Running test swtc1-run ... WARNING: run failed for test swtc1-run. check out/err files in:
/tmp/exeroot/tests/swtc1

ERROR: 1 test(s) did not pass:
  FAILED (1 test(s)):
    - swtc1-run(exit=1)

0% tests passed, 1 tests failed out of 1

The following tests FAILED:
\t  1 - swtc1 (Failed)
Errors while running CTest
"""


def create_homme_test(**values):
    # Skip __init__, the phases under test only need the case
    homme = HommeBase.__new__(HommeBase)
    homme._case = mock.MagicMock()
    homme._case.get_value.side_effect = {
        "CASEBASEID": "SMS.ne4_ne4.HOMME.docker_gnu",
        **values,
    }.__getitem__

    return homme


def create_compare_homme_test(tmp_path, log_text):
    """Create a HOMME test in compare mode whose check log is ``log_text``."""
    rundir = tmp_path / "run"
    rundir.mkdir()
    (rundir / "homme.log.{}".format(LID)).write_text(log_text)

    return create_homme_test(
        RUNDIR=str(rundir),
        EXEROOT=str(tmp_path / "bld"),
        BASELINE_ROOT=str(tmp_path / "baselines"),
        COMPARE_BASELINE=True,
        GENERATE_BASELINE=False,
        BASEGEN_CASE="",
    )


class TestUnitHommeBase:
    @mock.patch("hommebaseclass.get_create_test_generate_args")
    @mock.patch("hommebaseclass.get_scripts_root")
    @mock.patch("hommebaseclass.run_cmd")
    def test_bless_baseline_phase(
        self, run_cmd, get_scripts_root, get_create_test_generate_args
    ):
        # Context
        homme = create_homme_test()

        # Mocks
        get_scripts_root.return_value = "/tmp/cime"
        get_create_test_generate_args.return_value = "-g -b master"
        run_cmd.return_value = (0, "", "")

        # Act
        success, reason = homme.bless_baseline_phase("/tmp/baselines", "master")

        # Assert
        assert success
        assert reason is None
        get_create_test_generate_args.assert_called_once_with("master")
        run_cmd.assert_called_once()
        assert re.fullmatch(
            r"/tmp/cime/create_test SMS\.ne4_ne4\.HOMME\.docker_gnu -g -b master"
            r" --baseline-root /tmp/baselines -o --wait",
            run_cmd.call_args[0][0],
        )
        assert run_cmd.call_args[1] == {"combine_output": True}

    @mock.patch("hommebaseclass.get_create_test_generate_args")
    @mock.patch("hommebaseclass.get_scripts_root")
    @mock.patch("hommebaseclass.run_cmd")
    def test_bless_baseline_phase_fail(
        self, run_cmd, get_scripts_root, get_create_test_generate_args
    ):
        # Context
        homme = create_homme_test()

        # Mocks
        get_scripts_root.return_value = "/tmp/cime"
        get_create_test_generate_args.return_value = "-g -b master"
        run_cmd.return_value = (1, "RUN FAIL for HOMME", "")

        # Act
        success, reason = homme.bless_baseline_phase("/tmp/baselines", "master")

        # Assert
        assert not success
        assert reason == "HOMME baseline regen failed: 'RUN FAIL for HOMME'"

    @mock.patch("hommebaseclass.gzip_existing_file")
    @mock.patch("hommebaseclass.append_testlog")
    @mock.patch("hommebaseclass.new_lid", return_value=LID)
    @mock.patch("hommebaseclass.run_cmd")
    def test_run_phase_compare_pass(
        self, run_cmd, new_lid, append_testlog, gzip_existing_file, tmp_path
    ):
        # Context
        homme = create_compare_homme_test(tmp_path, CHECK_LOG_PASS)

        # Mocks
        run_cmd.return_value = (0, "", "")

        # Act
        homme.run_phase()

        # Assert
        assert "-t check" in run_cmd.call_args[0][0]
        assert homme.compare_baseline_phase() == (True, "", "")
        append_testlog.assert_called_once_with(CHECK_LOG_PASS)
        gzip_existing_file.assert_called_once()

    @mock.patch("hommebaseclass.gzip_existing_file")
    @mock.patch("hommebaseclass.append_testlog")
    @mock.patch("hommebaseclass.new_lid", return_value=LID)
    @mock.patch("hommebaseclass.run_cmd")
    def test_run_phase_compare_diff(
        self, run_cmd, new_lid, append_testlog, gzip_existing_file, tmp_path
    ):
        # Context
        homme = create_compare_homme_test(tmp_path, CHECK_LOG_DIFF)

        # Mocks
        run_cmd.return_value = (1, "", "")

        # Act
        homme.run_phase()
        success, short_comment, long_comment = homme.compare_baseline_phase()

        # Assert
        assert not success
        assert short_comment == "DIFF"
        assert long_comment == (
            "The files are different or missing: DIFF_RESULT=DIFFERENT\n"
            "\t  1 - swtc1 (Failed)"
        )
        append_testlog.assert_called_once_with(CHECK_LOG_DIFF)
        gzip_existing_file.assert_called_once()

    @mock.patch("hommebaseclass.gzip_existing_file")
    @mock.patch("hommebaseclass.append_testlog")
    @mock.patch("hommebaseclass.new_lid", return_value=LID)
    @mock.patch("hommebaseclass.run_cmd")
    def test_run_phase_compare_run_fail(
        self, run_cmd, new_lid, append_testlog, gzip_existing_file, tmp_path
    ):
        # Context
        homme = create_compare_homme_test(tmp_path, CHECK_LOG_RUN_FAIL)

        # Mocks
        run_cmd.return_value = (1, "", "")

        # Act / Assert
        with pytest.raises(CIMEError, match="RUN FAIL for HOMME"):
            homme.run_phase()

        assert homme.compare_baseline_phase() == (True, "", "")
        append_testlog.assert_called_once_with(CHECK_LOG_RUN_FAIL)
        gzip_existing_file.assert_not_called()

    @mock.patch("hommebaseclass.gzip_existing_file")
    @mock.patch("hommebaseclass.append_testlog")
    @mock.patch("hommebaseclass.new_lid", return_value=LID)
    @mock.patch("hommebaseclass.run_cmd")
    def test_run_phase_compare_unknown_fail(
        self, run_cmd, new_lid, append_testlog, gzip_existing_file, tmp_path
    ):
        # Context: a failure that is neither a run failure nor a diff
        homme = create_compare_homme_test(tmp_path, "ninja: build stopped\n")

        # Mocks
        run_cmd.return_value = (1, "", "")

        # Act / Assert
        with pytest.raises(CIMEError, match="RUN FAIL for HOMME"):
            homme.run_phase()

        gzip_existing_file.assert_not_called()


@pytest.mark.parametrize(
    "log_text,expected",
    [
        (CHECK_LOG_PASS, None),
        (
            CHECK_LOG_DIFF,
            "The files are different or missing: DIFF_RESULT=DIFFERENT\n"
            "\t  1 - swtc1 (Failed)",
        ),
        (CHECK_LOG_RUN_FAIL, None),
        # A run failure in one test outranks a diff in another
        (CHECK_LOG_DIFF + CHECK_LOG_RUN_FAIL, None),
        # ctest timeouts and reference-solution tolerance failures are not diffs
        (CHECK_LOG_DIFF + "1/1 Test #1: swtc1 ...***Timeout 1800.00 sec\n", None),
        (CHECK_LOG_DIFF + "1.0E-3 >  1.0E-6 ERROR: TOL EXCEEDED\n", None),
    ],
)
def test_get_check_diff_summary(log_text, expected):
    assert get_check_diff_summary(log_text) == expected
