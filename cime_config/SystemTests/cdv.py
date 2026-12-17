"""
Implementation of the CDV (compare drivers) test: MCT vs MOAB coupler.

This is just like running a smoke test twice, but the coupler driver
(COMP_INTERFACE) is switched for the second run.

(1) Run with the driver the test case was created with (suffix base).
(2) Run with the other driver (suffix altdrv): mct -> moab or moab -> mct.

The driver for run (1) is selected the usual way (``--driver`` on
``create_test``, the ``_V`` test option, or the model default). Both
cases must be built separately because the driver is compiled in.

The compare ignores field-list differences: if all fields present in both
history files are bit-for-bit, the test PASSes even when one driver writes
fields the other does not (for example ``So_fswpen`` in MCT is named
``So_fswpen_ao`` in MOAB). Fields present in only one file are not compared;
see ``run/*.cprnc.out`` to list them.

This is an E3SM test, not part of CIME. CIME finds it through the
``component="allactive"`` entries for SYSTEM_TESTS_DIR and CONFIG_TESTS_FILE
in ``cime_config/config_files.xml``. Its settings are in
``cime_config/config_tests.xml``.
"""

import logging
import os
from typing import Any, Dict, List, Optional, Set

from CIME.SystemTests.system_tests_compare_two import SystemTestsCompareTwo
from CIME.XML.component import Component
from CIME.XML.env_base import EnvBase
from CIME.XML.files import Files
from CIME.utils import expect

logger = logging.getLogger(__name__)

_DRIVER_PAIRS: Dict[str, str] = {"mct": "moab", "moab": "mct"}


class CDV(SystemTestsCompareTwo):
    """Compare a run using the MCT driver against one using the MOAB driver."""

    def __init__(self, case, **kwargs) -> None:
        SystemTestsCompareTwo.__init__(
            self,
            case,
            separate_builds=True,
            run_two_suffix="altdrv",
            run_one_description="original driver",
            run_two_description="alternate driver",
            # The drivers name or include a few coupler fields differently;
            # only compare the fields both write.
            ignore_fieldlist_diffs=True,
            **kwargs,
        )

    def _case_one_setup(self) -> None:
        pass

    def _case_two_setup(self) -> None:
        driver1: Optional[str] = self._case1.get_value("COMP_INTERFACE")
        expect(
            driver1 in _DRIVER_PAIRS,
            "CDV test requires COMP_INTERFACE to be one of {}, got {}".format(
                sorted(_DRIVER_PAIRS), driver1
            ),
        )
        assert driver1 is not None
        driver2 = _DRIVER_PAIRS[driver1]
        logger.info("CDV: case1 driver {}, case2 driver {}".format(driver1, driver2))

        self._case.set_value("COMP_INTERFACE", driver2)
        self._add_missing_driver_entries(driver2)

    def _add_missing_driver_entries(self, driver: str) -> None:
        """Add xml variables defined only by ``driver`` to the case env files.

        The clone of case 1 only contains the xml variables defined by the
        original driver's ``config_component*.xml`` files. Variables that exist
        only for the new driver are added here with their default values so
        that buildnml/build for the new driver can resolve them.

        Args:
            driver: Name of the driver (COMP_INTERFACE) now used by the case.
        """
        files = Files(comp_interface=driver)
        attlist: Dict[str, Optional[str]] = {
            "compset": self._case.get_value("COMPSET"),
            "grid": self._case.get_value("GRID"),
            "cime_model": self._case.get_value("MODEL"),
        }
        # Resolve the driver config files through config_files.xml (as
        # Case._get_component_config_data does) so no model layout is assumed.
        drv_files: List[str] = []
        for var in ("CONFIG_CPL_FILE", "CONFIG_CPL_FILE_MODEL_SPECIFIC"):
            path = files.get_value(var)
            if isinstance(path, str) and os.path.isfile(path):
                drv_files.append(path)

        for drv_file in drv_files:
            comp = Component(drv_file, "CPL")
            # Driver variables live only in env_build.xml and env_run.xml.
            for env_file in (self._case.get_env("build"), self._case.get_env("run")):
                infile = os.path.basename(env_file.filename)
                existing: Set[str] = {
                    env_file.get(node, "id") for node in env_file.scan_children("entry")
                }
                missing = [
                    node
                    for node in comp.get_elements_from_child_content("file", infile)
                    if comp.get(node, "id") not in existing
                ]
                if not missing:
                    continue
                logger.info(
                    "CDV: adding {} to {}".format(
                        [comp.get(n, "id") for n in missing], infile
                    )
                )
                was_locked = env_file.locked
                env_file.unlock()
                try:
                    _add_entries(env_file, comp, missing, attlist)
                finally:
                    if was_locked:
                        env_file.lock()


def _add_entries(
    env_file: EnvBase,
    srcobj: Component,
    nodes: List[Any],
    attlist: Dict[str, Optional[str]],
) -> None:
    """Copy entry ``nodes`` from ``srcobj`` into ``env_file`` with defaults.

    Mirrors ``EntryID.add_elements_by_group`` but restricted to ``nodes``.

    Args:
        env_file: Case env file (env_build.xml or env_run.xml) to add to.
        srcobj: Driver config_component*.xml the entries are copied from.
        nodes: Entry nodes of ``srcobj`` to copy. ``Any`` because CIME's
            XML node wrapper is untyped.
        attlist: Attributes used to select each entry's default value.
    """
    groups: Dict[str, Any] = {
        env_file.get(g, "id"): g for g in env_file.get_children("group")
    }
    for src_node in nodes:
        vid: str = srcobj.get(src_node, "id")
        node = env_file.copy(src_node)
        gname: str = srcobj.get_element_text("group", root=src_node) or "group_not_set"
        if gname not in groups:
            groups[gname] = env_file.make_child(name="group", attributes={"id": gname})
        env_file.cleanupnode(node)
        env_file.add_child(node, root=groups[gname])
        value = srcobj.get_default_value(src_node, attlist)
        if value:
            env_file.set_value(vid, value)
