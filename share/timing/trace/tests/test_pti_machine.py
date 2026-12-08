"""Check Aurora's case-owned PTI environment without loading site modules."""

import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import unittest
from unittest import mock
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "cime"))
sys.path.insert(0, str(ROOT / "cime/CIME/Tools"))
from CIME.XML.entry_id import EntryID
from CIME.XML.env_build import EnvBuild
from CIME.XML.env_mach_specific import EnvMachSpecific
from CIME.utils import run_cmd_no_fail

SETTING = "E3SM_TRACE_PTI_GPU"


class PTIMachineTests(unittest.TestCase):
    def case(self, enabled=False, **overrides):
        values = {SETTING: enabled, "MACH": "aurora", "COMPILER": "intelgpu",
                  "MPILIB": "mpich", "SRCROOT": str(ROOT)}
        values.update(overrides)
        case = mock.MagicMock()
        case.get_value.side_effect = values.get
        return case

    def environment(self, directory):
        machine = ET.parse(ROOT / "cime_config/machines/config_machines.xml").find(
            "./machine[@MACH='aurora']")
        root = ET.Element("file", id="env_mach_specific.xml", version="2.0")
        ET.SubElement(root, "header").text = "Isolated Aurora configuration test"
        group = ET.SubElement(root, "group", id="compliant_values")
        entry = ET.SubElement(group, "entry", id="run_exe", value="e3sm.exe")
        ET.SubElement(entry, "type").text = "char"
        ET.SubElement(entry, "desc").text = "Test executable"
        root.append(machine.find("module_system"))
        for entry in machine.findall("environment_variables"):
            if SETTING in entry.attrib:
                root.append(entry)
        path = Path(directory) / "env_mach_specific.xml"
        ET.ElementTree(root).write(path)
        return EnvMachSpecific(infile=str(path))

    def test_case_definition(self):
        definitions = []
        for driver in ("driver-mct", "driver-moab"):
            path = ROOT / driver / "cime_config/config_component_e3sm.xml"
            entry = ET.parse(path).find(f"./entry[@id='{SETTING}']")
            definitions.append(ET.tostring(entry))
            with tempfile.TemporaryDirectory() as directory:
                subset = ET.Element("entry_id", version="2.0")
                subset.append(entry)
                definition = Path(directory) / "definition.xml"
                ET.ElementTree(subset).write(definition)
                env = EnvBuild(case_root=directory)
                env.add_elements_by_group(EntryID(str(definition)))
                self.assertIs(env.get_value(SETTING), False)
                env.set_value(SETTING, True)
                self.assertIs(env.get_value(SETTING), True)
        self.assertEqual(*definitions)

    def test_modules_and_generated_runtime_environment(self):
        for enabled in (False, True):
            with self.subTest(enabled=enabled), tempfile.TemporaryDirectory() as directory:
                # Execute the real XML shell expressions with an isolated xmlquery fixture.
                query = Path(directory) / "xmlquery"
                query.write_text("#!/bin/sh\necho " + ("TRUE" if enabled else "FALSE") + "\n")
                query.chmod(0o755)
                env = self.environment(directory)
                case = self.case(enabled)
                resolve = lambda cmd: run_cmd_no_fail(cmd, from_dir=directory)
                with mock.patch("CIME.XML.generic_xml.run_cmd_no_fail", side_effect=resolve):
                    modules = " ".join(value or "" for _, value in env._get_modules_for_case(case))
                    shell = env._make_env_mach_specific_file_impl("sh", case)
                    csh = env._make_env_mach_specific_file_impl("csh", case)
                if enabled:
                    self.assertIn("oneapi/release/2026.1.0", modules)
                    self.assertIn("mpich/prd/5.0.0.aurora_test.87e2045", modules)
                    self.assertIn("pti-gpu/0.17.0", modules)
                    self.assertNotIn("2025.3.1", modules)
                    self.assertIn("export E3SM_TRACE_PTI_GPU=ON", shell)
                    self.assertIn("export ZE_ENABLE_TRACING_LAYER=1", shell)
                    self.assertIn("setenv ZE_ENABLE_TRACING_LAYER 1", csh)
                else:
                    self.assertIn("oneapi/release/2025.3.1", modules)
                    self.assertIn("mpich/prd/5.0.0.aurora_test.51a9474", modules)
                    self.assertNotIn("pti-gpu", modules)
                    self.assertIn("export E3SM_TRACE_PTI_GPU=OFF", shell)
                    self.assertIn("unset ZE_ENABLE_TRACING_LAYER", shell)
                    self.assertIn("unsetenv ZE_ENABLE_TRACING_LAYER", csh)
                # Check that CIME's live environment loader agrees with the job script.
                with mock.patch.dict(os.environ, {"ZE_ENABLE_TRACING_LAYER": "1"}):
                    env._load_envs(env._get_envs_for_case(case))
                    self.assertEqual(os.environ[SETTING], "ON" if enabled else "OFF")
                    self.assertEqual(os.environ.get("ZE_ENABLE_TRACING_LAYER"), "1" if enabled else None)

    def test_machine_macro_overrides_stale_cache(self):
        macro = ROOT / "cime_config/machines/cmake_macros/aurora_intelgpu.cmake"
        for requested in ("ON", "OFF"):
            with self.subTest(requested=requested), tempfile.TemporaryDirectory() as directory:
                script = Path(directory) / "check.cmake"
                opposite = "OFF" if requested == "ON" else "ON"
                script.write_text(f'set(GPTL_ENABLE_PTI_GPU {opposite} CACHE BOOL "")\n'
                                  f'include("{macro}")\n'
                                  f'if(NOT GPTL_ENABLE_PTI_GPU STREQUAL "{requested}")\n'
                                  '  message(FATAL_ERROR "PTI case setting lost")\nendif()\n')
                result = subprocess.run(["cmake", "-P", str(script)], capture_output=True,
                                        text=True, env=dict(os.environ, E3SM_TRACE_PTI_GPU=requested))
                self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_build_reuse_and_scope(self):
        option = runpy.run_path(str(ROOT / "share/build/buildlib.gptl"))["pti_case_option"]
        with tempfile.TemporaryDirectory() as directory:
            self.assertEqual(option(self.case(), directory, None), "OFF")
            self.assertIsNone(option(self.case(MACH="dane"), directory, None))
            with mock.patch.dict(os.environ, {SETTING: "ON", "ZE_ENABLE_TRACING_LAYER": "1"}):
                self.assertEqual(option(self.case(True), directory, None), "ON")
                for overrides in ({"MACH": "dane"}, {"COMPILER": "intel"}, {"MPILIB": "mpi-serial"}):
                    with self.assertRaisesRegex(Exception, "only Aurora"):
                        option(self.case(True, **overrides), directory, None)
                with self.assertRaisesRegex(Exception, "repository-built"):
                    option(self.case(True), directory, "/preinstalled")
                cache = Path(directory) / "CMakeCache.txt"
                cache.write_text("GPTL_ENABLE_PTI_GPU:BOOL=OFF\n")
                with self.assertRaisesRegex(Exception, "different E3SM_TRACE_PTI_GPU"):
                    option(self.case(True), directory, None)
                cache.write_text("GPTL_ENABLE_PTI_GPU:BOOL=ON\n")
                self.assertEqual(option(self.case(True), directory, None), "ON")
                self.assertIsNone(option(self.case(), directory, "/preinstalled"))
                with self.assertRaisesRegex(Exception, "different E3SM_TRACE_PTI_GPU"):
                    option(self.case(), directory, None)
            with mock.patch.dict(os.environ, {SETTING: "OFF", "ZE_ENABLE_TRACING_LAYER": "0"}):
                with self.assertRaisesRegex(Exception, "machine environment"):
                    option(self.case(True), directory, None)


if __name__ == "__main__":
    unittest.main()
