"""Exercise both drivers' trace defaults through CIME without creating a case."""

import os
from pathlib import Path
import runpy
import sys
import tempfile
import unittest
from unittest import mock
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(ROOT / "cime"))
sys.path.insert(0, str(ROOT / "cime/CIME/Tools"))
from CIME.nmlgen import NamelistGenerator


class TraceNamelistTests(unittest.TestCase):
    def generate(self, driver, settings="", gptl_root=None):
        definition = ET.parse(ROOT / driver / "cime_config/namelist_definition_drv.xml")
        # Use the actual definitions for trace controls and their timing_dir dependency.
        # Other driver defaults require component/case metadata unrelated to this test.
        subset = ET.Element("entry_id", version="2.0")
        for entry in definition.getroot():
            if entry.get("id") == "timing_dir" or entry.findtext("group") == "trace_inparm":
                subset.append(entry)
        helper = runpy.run_path(str(ROOT / driver / "cime_config/buildnml"))["_set_trace_defaults"]
        with tempfile.TemporaryDirectory() as directory:
            definition_path = Path(directory) / "definition.xml"
            ET.ElementTree(subset).write(definition_path)
            input_path = Path(directory) / "user_nl_cpl"
            input_path.write_text(settings)
            case = mock.MagicMock()
            case.get_value.return_value = directory
            generator = NamelistGenerator(case, [str(definition_path)])
            generator.init_defaults([str(input_path)], {})
            environment = dict(os.environ)
            environment.pop("GPTL_ROOT", None)
            if gptl_root is not None:
                environment["GPTL_ROOT"] = gptl_root
            with mock.patch.dict(os.environ, environment, clear=True):
                helper(generator)
            return generator

    def test_defaults(self):
        for driver in ("driver-mct", "driver-moab"):
            with self.subTest(driver=driver):
                generator = self.generate(driver)
                self.assertEqual(generator.get_value("trace_enable"), ".false.")
                self.assertEqual(generator.get_value("trace_output_dir"), "./timing/trace")
                self.assertEqual(generator.get_value("trace_step_start"), "1")
                self.assertEqual(generator.get_value("trace_step_count"), "5")
                self.assertEqual(generator.get_value("trace_buffer_bytes"), "67108864")
                self.assertEqual(generator.get_value("trace_detail_limit"), "0")
                self.assertEqual(generator.get_value("trace_gpu_backend"), "none")
                self.assertEqual(generator.get_value("trace_gpu_buffer_bytes"), "67108864")
                self.assertEqual(generator.get_value("trace_cpu_sample_ms"), "0")
                self.assertEqual(generator.get_value("trace_cpu_buffer_bytes"), "8388608")
                for name in ("trace_capture_init", "trace_capture_final", "trace_clock_check_final"):
                    self.assertEqual(generator.get_value(name), ".false.")
                for name in ("trace_components", "trace_ranks", "trace_nodes"):
                    self.assertEqual(generator.get_value(name), "*")

    def test_timing_directory_inheritance_and_override(self):
        for driver in ("driver-mct", "driver-moab"):
            with self.subTest(driver=driver):
                generator = self.generate(driver, "timing_dir = 'custom timing/'\n")
                self.assertEqual(generator.get_value("trace_output_dir"), "custom timing/trace")
                generator = self.generate(driver, "timing_dir = '/tmp/timing'\n"
                                          "trace_output_dir = 'chosen trace'\n")
                self.assertEqual(generator.get_value("trace_output_dir"), "chosen trace")

    def test_preinstalled_gptl(self):
        for driver in ("driver-mct", "driver-moab"):
            with self.subTest(driver=driver):
                self.generate(driver, gptl_root="/preinstalled/gptl")
                with self.assertRaisesRegex(Exception, "repository-built shared GPTL"):
                    self.generate(driver, "trace_enable = .true.\n", gptl_root="/preinstalled/gptl")
                generator = self.generate(driver, "trace_enable = .true.\n")
                self.assertEqual(generator.get_value("trace_enable"), ".true.")

    def test_definitions_match(self):
        definitions = []
        for driver in ("driver-mct", "driver-moab"):
            root = ET.parse(ROOT / driver / "cime_config/namelist_definition_drv.xml").getroot()
            definitions.append([ET.tostring(entry) for entry in root
                                if entry.findtext("group") == "trace_inparm"])
        self.assertEqual(len(definitions[0]), 16)
        self.assertEqual(definitions[0], definitions[1])

    def test_case_owned_metadata(self):
        values = {"COMP_ATM": "eamxx", "COMP_LND": "elm", "COMP_ROF": "srof",
                  "COMP_OCN": "docn", "COMP_ICE": "dice", "COMP_GLC": "sglc",
                  "COMP_WAV": "swav", "COMP_ESP": "sesp", "COMP_IAC": None,
                  "COMP_CPL": "driver's implementation"}
        for driver in ("driver-mct", "driver-moab"):
            with self.subTest(driver=driver), tempfile.TemporaryDirectory() as directory:
                case = mock.MagicMock()
                case.get_value.side_effect = values.get
                case.get_case_root.return_value = directory
                helper = runpy.run_path(str(ROOT / driver / "cime_config/buildnml"))["write_drv_in_file"]
                generator = mock.MagicMock()
                output = Path(directory) / "drv_in"
                generator.write_output_file.side_effect = lambda *args: output.write_text("&trace_inparm /\n")
                generator.get_value.return_value = ".false."
                helper(case, generator, directory)
                self.assertNotIn("trace_metadata", output.read_text())
                generator.get_value.return_value = ".true."
                helper(case, generator, directory)
                self.assertIn("trace_component_models = 'eamxx', 'elm', 'srof', 'docn', 'dice', "
                              "'sglc', 'swav', 'sesp', 'unknown', 'driver''s implementation'", output.read_text())
                self.assertEqual(output.read_text().count("&trace_metadata"), 1)


if __name__ == "__main__":
    unittest.main()
