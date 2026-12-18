#!/usr/bin/env python3

"""
Used by buildnml. See buildnml for documetation.
"""

import os, sys, re, pwd, grp, stat, getpass
from pathlib import Path

import xml.etree.ElementTree as ET
import xml.dom.minidom as md

# Add path to scream libs
sys.path.append(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))

# SCREAM imports
from eamxx_buildnml_impl import get_valid_selectors, get_child, has_child, refine_type, \
        resolve_all_inheritances, gen_atm_proc_group, check_all_values, find_node, \
        METADATA_ATTRIBS, is_metadata_attrib, is_leaf, is_open_node, apply_leaf_attribs
from atm_manip import apply_atm_procs_list_changes_from_buffer, apply_non_atm_procs_list_changes_from_buffer

from utils import ensure_yaml # pylint: disable=no-name-in-module
ensure_yaml()
import yaml

_CIMEROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..","..","..","cime")
sys.path.append(os.path.join(_CIMEROOT, "CIME", "Tools"))

# Cime imports
from standard_script_setup import * # pylint: disable=wildcard-import
from CIME.utils import expect, safe_copy, SharedArea
from CIME.test_status import TestStatus, RUN_PHASE

logger = logging.getLogger(__name__) # pylint: disable=undefined-variable

CIME_VAR_RE = re.compile(r'[$][{](\w+)[}]')

###############################################################################
def do_cime_vars(entry, case, refine=False, extra=None):
###############################################################################
    """
    For a parameter value, process any references to case values ("${CASEVAR}")

    >>> from eamxx_buildnml_impl import MockCase
    >>> case = MockCase({'foo':1, 'bar':2, 'baz_bar':'blah', 'baz2_bar2':4})
    >>> do_cime_vars('${foo}', case)
    '1'
    >>> do_cime_vars('hi ${foo} there', case)
    'hi 1 there'
    >>> do_cime_vars('hi ${foo}${bar} there', case)
    'hi 12 there'
    >>> do_cime_vars('hi ${baz_bar} there', case)
    'hi blah there'
    >>> do_cime_vars('hi ${baz2_bar2} there', case)
    'hi 4 there'
    >>> do_cime_vars('hi ${invalid} there', case)
    Traceback (most recent call last):
      ...
    CIME.core.exceptions.CIMEError: ERROR: Cannot resolve XML entry 'hi ${invalid} there', CIME has no value for 'invalid'
    >>> d = { 'foo' : '${foo}',
    ...      'subdict' : { 'bar' : 'foo', 'baz' : '${foo}' } }
    >>> do_cime_vars(d, case)
    {'foo': '1', 'subdict': {'bar': 'foo', 'baz': '1'}}
    """
    if type(entry) is dict:
        changed_keys = []
        for k,v in entry.items():
            # Apply replacement to the key.
            k1 = do_cime_vars(k,case,refine,extra)
            if (k1 != k): changed_keys.append((k,k1))
            # Apply replacement to the value.
            entry[k] = do_cime_vars(v,case,refine,extra)
        # Handle changed keys outside the original loop since keys can't change
        # in an items loop.
        for e in changed_keys:
            entry[e[1]] = entry[e[0]]
            del entry[e[0]]
    elif type(entry) is str:
        m = CIME_VAR_RE.search(entry)
        while m:
            cime_var = m.groups()[0]
            if type(extra) is dict and cime_var in extra:
                value = extra[cime_var]
            else:
                value = case.get_value(cime_var)
            expect(value is not None,
                   "Cannot resolve XML entry '{}', CIME has no value for '{}'".format(entry, cime_var))
            entry = entry.replace("${{{}}}".format(cime_var), str(value))
            m = CIME_VAR_RE.search(entry)

        if refine:
            entry = refine_type(entry)

    return entry

###############################################################################
def get_total_subcycles(root, name):
###############################################################################
    """
    Return the product of number_of_subcycles over the atm process with the
    given name and all of the atm process groups enclosing it, starting from
    the atm process node root. This is the number of times that process runs
    (i.e., how many steps its step counter advances) per atm coupling step.
    Only recurses through the processes listed in each group's atm_procs_list.

    >>> xml_str = '''
    ... <eamxx>
    ...   <number_of_subcycles>1</number_of_subcycles>
    ...   <atm_procs_list>sc_import,atm_step</atm_procs_list>
    ...   <sc_import>
    ...     <number_of_subcycles>1</number_of_subcycles>
    ...   </sc_import>
    ...   <atm_step>
    ...     <number_of_subcycles>2</number_of_subcycles>
    ...     <atm_procs_list>physics</atm_procs_list>
    ...     <physics>
    ...       <number_of_subcycles>3</number_of_subcycles>
    ...       <atm_procs_list>rrtmgp</atm_procs_list>
    ...       <rrtmgp>
    ...         <number_of_subcycles>1</number_of_subcycles>
    ...       </rrtmgp>
    ...     </physics>
    ...   </atm_step>
    ... </eamxx>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> get_total_subcycles(ET.fromstring(xml_str), "rrtmgp")
    6
    >>> get_total_subcycles(ET.fromstring(xml_str), "shoc")
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Atm process 'shoc' not found inside 'eamxx'
    """

    nsub_node = get_child(root,"number_of_subcycles",must_exist=False)
    expect (nsub_node is not None,
            f"Node '{root.tag}' does not look like an atm process (no number_of_subcycles)")
    nsub = int(nsub_node.text)

    if root.tag==name:
        return nsub

    apl = get_child(root,"atm_procs_list",must_exist=False)
    children = [] if apl is None or not apl.text else apl.text.split(',')
    for child in [get_child(root,c.strip()) for c in children]:
        if find_node(child,name) is not None:
            return nsub * get_total_subcycles(child,name)

    expect (False, f"Atm process '{name}' not found inside '{root.tag}'")

###############################################################################
def perform_consistency_checks(case, xml):
###############################################################################
    """
    There may be separate parts of the xml that must satisfy some consistency
    Here, we run any such check, so we can catch errors before submit time

    >>> from eamxx_buildnml_impl import MockCase
    >>> xml_str = '''
    ... <params>
    ...   <eamxx>
    ...     <number_of_subcycles>1</number_of_subcycles>
    ...     <atm_procs_list>rrtmgp</atm_procs_list>
    ...     <rrtmgp>
    ...       <number_of_subcycles>1</number_of_subcycles>
    ...       <rad_frequency type="integer">3</rad_frequency>
    ...     </rrtmgp>
    ...   </eamxx>
    ... </params>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> xml = ET.fromstring(xml_str)
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':24, 'REST_OPTION':'nsteps'})
    >>> perform_consistency_checks(case,xml)
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':2, 'REST_OPTION':'nsteps'})
    >>> perform_consistency_checks(case,xml)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: rrtmgp::rad_frequency (3 steps) incompatible with restart frequency (2 steps).
     Please, ensure restart happens on a step when rad is ON
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':10800, 'REST_OPTION':'nseconds'})
    >>> perform_consistency_checks(case,xml)
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':7200, 'REST_OPTION':'nseconds'})
    >>> perform_consistency_checks(case,xml)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: rrtmgp::rad_frequency incompatible with restart frequency.
     Please, ensure restart happens on a step when rad is ON
      rest_tstep: 7200
      rad_testep: 10800.0
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':180, 'REST_OPTION':'nminutes'})
    >>> perform_consistency_checks(case,xml)
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':120, 'REST_OPTION':'nminutes'})
    >>> perform_consistency_checks(case,xml)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: rrtmgp::rad_frequency incompatible with restart frequency.
     Please, ensure restart happens on a step when rad is ON
      rest_tstep: 7200
      rad_testep: 10800.0
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':6, 'REST_OPTION':'nhours'})
    >>> perform_consistency_checks(case,xml)
    >>> case = MockCase({'ATM_NCPL':'24', 'REST_N':8, 'REST_OPTION':'nhours'})
    >>> perform_consistency_checks(case,xml)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: rrtmgp::rad_frequency incompatible with restart frequency.
     Please, ensure restart happens on a step when rad is ON
      rest_tstep: 28800
      rad_testep: 10800.0
    >>> case = MockCase({'ATM_NCPL':'12', 'REST_N':2, 'REST_OPTION':'ndays'})
    >>> perform_consistency_checks(case,xml)
    >>> case = MockCase({'ATM_NCPL':'10', 'REST_N':2, 'REST_OPTION':'ndays'})
    >>> perform_consistency_checks(case,xml)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: rrtmgp::rad_frequency incompatible with restart frequency.
     Please, ensure restart happens on a step when rad is ON
     For daily (or less frequent) restart, rad_frequency must divide ATM_NCPL
    >>> subcycled_xml_str = '''
    ... <params>
    ...   <eamxx>
    ...     <number_of_subcycles>1</number_of_subcycles>
    ...     <atm_procs_list>atm_step</atm_procs_list>
    ...     <atm_step>
    ...       <number_of_subcycles>2</number_of_subcycles>
    ...       <atm_procs_list>rrtmgp</atm_procs_list>
    ...       <rrtmgp>
    ...         <number_of_subcycles>1</number_of_subcycles>
    ...         <rad_frequency type="integer">2</rad_frequency>
    ...       </rrtmgp>
    ...     </atm_step>
    ...   </eamxx>
    ... </params>
    ... '''
    >>> subcycled_xml = ET.fromstring(subcycled_xml_str)
    >>> case = MockCase({'ATM_NCPL':'48', 'REST_N':1, 'REST_OPTION':'nsteps'})
    >>> perform_consistency_checks(case,subcycled_xml)
    >>> case = MockCase({'ATM_NCPL':'48', 'REST_N':1800, 'REST_OPTION':'nseconds'})
    >>> perform_consistency_checks(case,subcycled_xml)
    >>> case = MockCase({'ATM_NCPL':'1', 'REST_N':1, 'REST_OPTION':'ndays'})
    >>> perform_consistency_checks(case,subcycled_xml)
    >>> subcycled_xml = ET.fromstring(subcycled_xml_str.replace('>2</rad','>3</rad'))
    >>> case = MockCase({'ATM_NCPL':'48', 'REST_N':1, 'REST_OPTION':'nsteps'})
    >>> perform_consistency_checks(case,subcycled_xml)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: rrtmgp::rad_frequency (3 steps) incompatible with restart frequency (1 steps, with 2 rrtmgp steps per atm step).
     Please, ensure restart happens on a step when rad is ON
    >>> turbulence_xml = ET.fromstring('''
    ... <params>
    ...   <homme><do_3d_turbulence_homme>false</do_3d_turbulence_homme></homme>
    ...   <ctl_nl><do_3d_turbulence>true</do_3d_turbulence></ctl_nl>
    ... </params>
    ... ''')
    >>> perform_consistency_checks(MockCase({}), turbulence_xml)
    >>> find_node(find_node(turbulence_xml, "homme"), "do_3d_turbulence_homme").text
    'true'
    """

    # RRTMGP can be supercycled. Restarts cannot fall in the middle
    # of a rad superstep
    rrtmgp = find_node(xml,"rrtmgp")
    rest_opt = case.get_value("REST_OPTION")
    is_test = case.get_value("TEST")
    caseraw = case.get_value("CASE")
    caseroot = case.get_value("CASEROOT")
    casebaseid  = case.get_value("CASEBASEID")
    if rrtmgp is not None and rest_opt is not None and rest_opt not in ["never","none"]:
        rest_n = int(case.get_value("REST_N"))
        rad_freq = int(find_node(rrtmgp,"rad_frequency").text)
        atm_ncpl = int(case.get_value("ATM_NCPL"))
        # rad_frequency counts rrtmgp steps, and rrtmgp runs rad_nsub times per
        # atm (coupling) step if it, or any group enclosing it, is subcycled
        rad_nsub = get_total_subcycles(get_child(xml,"eamxx"),"rrtmgp")
        atm_tstep = 86400 / atm_ncpl
        rad_tstep = atm_tstep * rad_freq / rad_nsub

        # Some tests (ERS) make late (run-phase) changes, so we cannot validate restart
        # settings until RUN phase
        is_test_not_yet_run = False
        if is_test:
            test_name = casebaseid if casebaseid is not None else caseraw
            ts = TestStatus(test_dir=caseroot, test_name=test_name)
            phase = ts.get_latest_phase()
            if phase != RUN_PHASE:
                is_test_not_yet_run = True

        if rad_freq==1 or is_test_not_yet_run:
            pass
        elif rest_opt in ["nsteps", "nstep"]:
            nsub_msg = "" if rad_nsub==1 else f", with {rad_nsub} rrtmgp steps per atm step"
            expect ((rest_n*rad_nsub) % rad_freq == 0,
                    f"rrtmgp::rad_frequency ({rad_freq} steps) incompatible with "
                    f"restart frequency ({rest_n} steps{nsub_msg}).\n"
                    " Please, ensure restart happens on a step when rad is ON")
        elif rest_opt in ["nseconds", "nsecond", "nminutes", "nminute", "nhours", "nhour"]:
            if rest_opt in ["nseconds", "nsecond"]:
                factor = 1
            elif rest_opt in ["nminutes", "nminute"]:
                factor = 60
            else:
                factor = 3600

            rest_tstep = factor*rest_n
            # Equivalent to rest_tstep % rad_tstep == 0, in integer arithmetic,
            # since rad_tstep may not be an integer number of seconds
            expect ((rest_tstep*atm_ncpl*rad_nsub) % (86400*rad_freq) == 0,
                    "rrtmgp::rad_frequency incompatible with restart frequency.\n"
                    " Please, ensure restart happens on a step when rad is ON\n"
                    f"  rest_tstep: {rest_tstep}\n"
                    f"  rad_testep: {rad_tstep}")

        else:
            # for "very infrequent" restarts, we request rad_freq to divide atm_ncpl
            expect ((atm_ncpl*rad_nsub) % rad_freq ==0,
                    "rrtmgp::rad_frequency incompatible with restart frequency.\n"
                    " Please, ensure restart happens on a step when rad is ON\n"
                    " For daily (or less frequent) restart, rad_frequency must divide ATM_NCPL")

    ctl_nl = find_node(xml, "ctl_nl")
    if ctl_nl is not None:
        # HOMME reads do_3d_turbulence from ctl_nl, while the atmosphere
        # driver needs the same value in HOMME's process parameters in order
        # to forward it to SHOC. Keep the process parameter as a locked mirror
        # so ctl_nl remains the single user-facing source of truth.
        homme = find_node(xml, "homme")
        do_3d_turbulence = find_node(ctl_nl, "do_3d_turbulence")
        if homme is not None and do_3d_turbulence is not None:
            homme_do_3d_turbulence = find_node(homme, "do_3d_turbulence_homme")
            expect(homme_do_3d_turbulence is not None,
                   "Missing locked homme::do_3d_turbulence_homme mirror")
            homme_do_3d_turbulence.text = do_3d_turbulence.text

        hypervis_subcycle = find_node(ctl_nl, "hypervis_subcycle")
        horiz_turb_subcycle = find_node(ctl_nl, "horiz_turb_subcycle")
        if hypervis_subcycle is not None and horiz_turb_subcycle is not None:
            if int(horiz_turb_subcycle.text) == -1:
                horiz_turb_subcycle.text = hypervis_subcycle.text
        hypervis_subcycle_q = find_node(ctl_nl, "hypervis_subcycle_q")
        horiz_turb_subcycle_q = find_node(ctl_nl, "horiz_turb_subcycle_q")
        if hypervis_subcycle_q is not None and horiz_turb_subcycle_q is not None:
            if int(horiz_turb_subcycle_q.text) < 0:
                horiz_turb_subcycle_q.text = hypervis_subcycle_q.text

    # Check for UNSET required file parameters. After selector evaluation, any
    # type="file" or type="array(file)" element still holding the sentinel value
    # "UNSET" and lacking any selector attributes means no entry in
    # namelist_defaults_eamxx.xml matched the current configuration (e.g. grid+nlev
    # combination). Catching this here gives a clear, actionable error at buildnml
    # time instead of an obscure "No such file or directory" from PIO at run time.
    #
    # Note: elements where a selector *did* match (e.g. topography_filename set to
    # UNSET for aquaplanet compsets) retain their selector attributes after
    # evaluation. We skip those - a deliberate UNSET is not an error.
    #
    # Note: elements marked optional="true" are also skipped - UNSET is a valid
    # value for them (e.g. iop_file, which is only needed for DP/IOP runs).
    parent_map = {child: parent for parent in xml.iter() for child in parent}
    unset_params = []
    file_type_elems = xml.findall('.//*[@type="file"]') + xml.findall('.//*[@type="array(file)"]')
    for item in file_type_elems:
        if item.text is None or not item.text.strip() or item.text.strip() == "UNSET":
            # Skip params explicitly marked optional: UNSET is valid for them.
            if item.attrib.get("optional") == "true":
                continue
            # If any non-metadata attribute is present, a selector matched and
            # intentionally set this value to UNSET, so skip it.
            selector_attribs = [k for k in item.attrib if not is_metadata_attrib(k)]
            if selector_attribs:
                continue
            parent = parent_map.get(item)
            path = "{} -> {}".format(parent.tag, item.tag) if parent is not None else item.tag
            unset_params.append(path)

    if unset_params:
        scream_cmake_opts = case.get_value("SCREAM_CMAKE_OPTIONS") or ""
        nlev_match = re.search(r"SCREAM_NUM_VERTICAL_LEV\s+(\d+)", scream_cmake_opts)
        nlev = nlev_match.group(1) if nlev_match else "unknown"
        atm_grid = case.get_value("ATM_GRID") or "unknown"
        params_str = "\n  ".join(unset_params)
        expect (False,
                "The following required file parameter(s) are UNSET for the current "
                f"configuration (ATM_GRID='{atm_grid}', nlev={nlev}):\n"
                f"  {params_str}\n"
                "This typically means no entry exists in namelist_defaults_eamxx.xml "
                "for this grid + vertical-level combination.\n"
                f"To fix, add an entry for ATM_GRID='{atm_grid}' with nlev={nlev} "
                "to namelist_defaults_eamxx.xml, or switch to a supported "
                "configuration.\n"
                "See existing entries in namelist_defaults_eamxx.xml for examples.")

###############################################################################
def ordered_dump(data, item, Dumper=yaml.SafeDumper, **kwds):
###############################################################################
    """
    Copied from: https://stackoverflow.com/a/21912744
    Added ability to pass filename
    """

    class OrderedDumper(Dumper):
        pass
    def _dict_representer(dumper, data):
        return dumper.represent_mapping(
            yaml.resolver.BaseResolver.DEFAULT_MAPPING_TAG,
            data.items())
    OrderedDumper.add_representer(dict, _dict_representer)

    if isinstance(item, str) and item.endswith(".yaml"):
        # Item is a filepath
        with open(item, "w") as fd:
            return yaml.dump(data, fd, OrderedDumper, **kwds)
    else:
        return yaml.dump(data, item, OrderedDumper, **kwds)

###############################################################################
def evaluate_selector(sel_name, sel_value, ez_selectors, case, child_name):
###############################################################################
    # Parse and and ors into separate statements
    and_syntax = " @@ "
    or_syntax  = " || "
    statements = []
    if and_syntax in sel_value:
        expect(or_syntax not in sel_value, "Cannot mix @@ and ||")
        statements = sel_value.split(and_syntax)
    elif or_syntax in sel_value:
        statements = sel_value.split(or_syntax)
    else:
        statements = [sel_value]

    # Get relevant value from case
    if sel_name in ez_selectors:
        ez_env, ez_regex = ez_selectors[sel_name]
        case_val = case.get_value(ez_env)
        expect(case_val is not None,
              "Bad easy selector '{}' definition. Relies on unknown case value '{}'".format(sel_name, ez_env))

        ez_regex_re = re.compile(ez_regex)
        m = ez_regex_re.match(case_val)
        if m:
            groups = m.groups()
            expect(len(groups) == 1,
                    "Selector '{}' has invalid custom regex '{}' which does not capture exactly 1 group".format(sel_name, ez_regex))
            val = groups[0]
        else:
            # If the regex doesn't even match the case val, always fail the selector
            return False

    else:
        val = case.get_value(sel_name)
        expect(val is not None,
               "Bad selector '{0}' for child '{1}'. '{0}' is not a valid case value or easy selector".format(sel_name, child_name))

    # Check value for matches with statements
    result = False if or_syntax in sel_value else True
    for statement in statements:
        is_negation = statement.startswith("!")
        if is_negation:
            statement = statement.lstrip("!")

        val_re = re.compile(statement)

        found_match   = val_re.match(val) is not None # check if regex yielded a match
        desired_match = not is_negation # whether we want to match regex or not
        curr_result   = found_match == desired_match # check if the match was desired or not

        if and_syntax in sel_value:
            result &= curr_result
        elif or_syntax in sel_value:
            result |= curr_result
        else:
            result = curr_result

    return result

###############################################################################
def evaluate_selectors(element, case, ez_selectors):
###############################################################################
    """
    Evaluate and remove selectors from the unprocessed XML nml file in the repo.

    Elements without selectors (the default element) are kept. If a selector
    evaluates to True, the matching element becomes the new selected element
    and the previously selected element is removed. Non-selector metadata
    attributes (e.g. type, constraints, doc) are copied from the previously
    selected element to the newly selected one, so that metadata defined on
    the default element is automatically inherited by all selector-specific
    variants.

    The metadata attributes are kept, to allow checks during calls to atmchange

    >>> from eamxx_buildnml_impl import MockCase
    >>> case = MockCase({'ATM_GRID':'ne4ne4', 'SCREAM_CMAKE_OPTIONS':'FOO=ON SCREAM_NUM_VERTICAL_LEV 128 BAR=OFF'})
    >>> xml_sel_good = '''
    ... <selectors_xml>
    ...   <selectors>
    ...     <selector name="grid" case_env="ATM_GRID"/>
    ...     <selector name="nlev" case_env="SCREAM_CMAKE_OPTIONS" regex=".*SCREAM_NUM_VERTICAL_LEV ([0-9]+).*"/>
    ...     <selector name="foo"  case_env="SCREAM_CMAKE_OPTIONS" regex=".*FOO=(ON|OFF).*"/>
    ...     <selector name="bar"  case_env="SCREAM_CMAKE_OPTIONS" regex=".*BAR=(ON|OFF).*"/>
    ...   </selectors>
    ... </selectors_xml>
    ... '''
    >>> xml_good = '''
    ... <namelist_defaults>
    ...   <var1>zero</var1>
    ...   <var1 grid="ne4ne4">one</var1>
    ...   <var2>zero</var2>
    ...   <var2 nlev="128">one</var2>
    ...   <var3>foo_off</var3>
    ...   <var3 foo="ON">foo_on</var3>
    ...   <var4>bar_off</var4>
    ...   <var4 bar="ON">bar_on</var4>
    ...   <var5>regex_wrong</var5>
    ...   <var5 SCREAM_CMAKE_OPTIONS=".*BAR=OFF">regex_right</var5>
    ...   <var6>and_right</var6>
    ...   <var6 SCREAM_CMAKE_OPTIONS=".*BAR=OFF @@ .*64">and_wrong</var6>
    ...   <var6a>and_wrong</var6a>
    ...   <var6a SCREAM_CMAKE_OPTIONS=".*BAR=OFF @@ .*128">and_right</var6a>
    ...   <var6b>or_right</var6b>
    ...   <var6b SCREAM_CMAKE_OPTIONS=".*BAR=ON || .*64">or_wrong</var6b>
    ...   <var6c>and_wrong</var6c>
    ...   <var6c SCREAM_CMAKE_OPTIONS=".*BAR=OFF || .*64">or_right</var6c>
    ...   <var7>negation_right</var7>
    ...   <var7 grid="!ne4ne4">negation_wrong</var7>
    ...   <var8>negation_wrong</var8>
    ...   <var8 grid="!pg2">negation_right</var8>
    ...   <var9>negation_right</var9>
    ...   <var9 grid="!.*ne4">negation_wrong</var9>
    ...   <var10>negation_wrong</var10>
    ...   <var10 grid="!.*pg2">negation_right</var10>
    ... </namelist_defaults>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> good = ET.fromstring(xml_good)
    >>> selectors_good = get_valid_selectors(ET.fromstring(xml_sel_good))
    >>> ############## ALL GOOD #####################
    >>> evaluate_selectors(good,case,selectors_good)
    >>> get_child(good,'var1').text=="one"
    True
    >>> get_child(good,'var2').text=="one"
    True
    >>> get_child(good,'var3').text=="foo_on"
    True
    >>> get_child(good,'var4').text=="bar_off"
    True
    >>> get_child(good,'var5').text=="regex_right"
    True
    >>> get_child(good,'var6').text=="and_right"
    True
    >>> get_child(good,'var6a').text=="and_right"
    True
    >>> get_child(good,'var6b').text=="or_right"
    True
    >>> get_child(good,'var6c').text=="or_right"
    True
    >>> get_child(good,'var7').text=="negation_right"
    True
    >>> get_child(good,'var8').text=="negation_right"
    True
    >>> get_child(good,'var9').text=="negation_right"
    True
    >>> get_child(good,'var10').text=="negation_right"
    True
    >>> ############## METADATA INHERITANCE #####################
    >>> xml_inherit = '''
    ... <namelist_defaults>
    ...   <ivar constraints="gt 0" doc="an integer">default</ivar>
    ...   <ivar grid="ne4ne4">selected</ivar>
    ... </namelist_defaults>
    ... '''
    >>> inherit = ET.fromstring(xml_inherit)
    >>> evaluate_selectors(inherit,case,selectors_good)
    >>> get_child(inherit,'ivar').text=="selected"
    True
    >>> get_child(inherit,'ivar').attrib.get('constraints')=='gt 0'
    True
    >>> get_child(inherit,'ivar').attrib.get('doc')=='an integer'
    True
    >>> ############## ARRAY ACTIONS #####################
    >>> xml_act = '''
    ... <namelist_defaults>
    ...   <a type="array(integer)">1,2</a>
    ...   <a nlev="128" action="append">3,4</a>
    ...   <a nlev="128" action="remove">2</a>
    ...   <a nlev="64" action="append">5</a>
    ...   <b type="array(string)">x,y,z</b>
    ...   <b grid="ne4ne4" action="remove">y,x</b>
    ...   <c type="array(integer)">1,2</c>
    ...   <c grid="ne4ne4">7,8</c>
    ... </namelist_defaults>
    ... '''
    >>> act = ET.fromstring(xml_act)
    >>> evaluate_selectors(act,case,selectors_good)
    >>> get_child(act,'a').text=="1,3,4"
    True
    >>> get_child(act,'b').text=="z"
    True
    >>> get_child(act,'c').text=="7,8"
    True
    >>> get_child(act,'b').attrib['type']=='array(string)'
    True
    >>> ############## EMPTY ARRAYS #####################
    >>> empty = ET.fromstring('<n><a type="array(integer)"></a><a grid="ne4ne4" action="append">1</a><b type="array(integer)">1</b><b grid="ne4ne4" action="remove">1</b><b nlev="128" action="append">2,3</b></n>')
    >>> evaluate_selectors(empty,case,selectors_good)
    >>> get_child(empty,'a').text=="1"
    True
    >>> get_child(empty,'b').text=="2,3"
    True
    >>> ############## BAD ACTIONS #####################
    >>> bad_act = ET.fromstring('<n><a type="array(integer)">1,2</a><a grid="ne4ne4" action="remove">3</a></n>')
    >>> evaluate_selectors(bad_act,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Cannot remove '3' from 'a': expected exactly one occurrence, found 0. Curr entries: 1,2
    >>> bad_act = ET.fromstring('<n><a type="array(integer)">1,2,2</a><a grid="ne4ne4" action="remove">2</a></n>')
    >>> evaluate_selectors(bad_act,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Cannot remove '2' from 'a': expected exactly one occurrence, found 2. Curr entries: 1,2,2
    >>> bad_act = ET.fromstring('<n><a type="array(integer)">1,2</a><a grid="ne4ne4" action="prepend">3</a></n>')
    >>> evaluate_selectors(bad_act,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Unrecognized value for 'action' attribute
      param name  : a
      action value: prepend
      valid values: append, remove, delete
    <BLANKLINE>
    >>> bad_act = ET.fromstring('<n><a type="integer">1</a><a grid="ne4ne4" action="append">3</a></n>')
    >>> evaluate_selectors(bad_act,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'action' metadata attribute is only supported for entries of array type
     param name: a
     param type: integer
    >>> bad_act = ET.fromstring('<n><a type="array(integer)" action="append">1</a></n>')
    >>> evaluate_selectors(bad_act,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'append' action for 'a' requires a previously selected value to modify
     Selector element attributes: {'type': 'array(integer)', 'action': 'append'}
    >>> ############## ARRAY ACTIONS IN OPEN NODES (type from leaf_type) #####################
    >>> d = ET.fromstring('<n open="true" leaf_type="array(real)"><a>1</a><a grid="ne4ne4" action="append">2</a><b>1,2</b><b nlev="128" action="remove">2</b></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> [(c.tag,c.text) for c in d]
    [('a', '1,2'), ('b', '1')]
    >>> d = ET.fromstring('<n open="true" leaf_type="real"><a>1</a><a grid="ne4ne4" action="append">2</a></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'action' metadata attribute is only supported for entries of array type
     param name: a
     param type: real
    >>> ############## DELETE ACTION (leaves of open nodes) #####################
    >>> hdr = '<n open="true" leaf_type="array(real)">'
    >>> d = ET.fromstring(hdr + '<a>1</a><b>2</b><a grid="ne4ne4" action="delete"/></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> [c.tag for c in d]
    ['b']
    >>> ###### Selectors are all required to match (here, nlev=128 does not)
    >>> d = ET.fromstring(hdr + '<a>1</a><b>2</b><a grid="ne4ne4" nlev="64" action="delete"/></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> [(c.tag,c.text) for c in d]
    [('a', '1'), ('b', '2')]
    >>> d = ET.fromstring(hdr + '<a>1</a><b>2</b><a grid="ne4ne4" nlev="128" action="delete"/></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> [(c.tag,c.text) for c in d]
    [('b', '2')]
    >>> ###### Elements are applied in order: a later match selects a new value
    >>> d = ET.fromstring(hdr + '<a>1</a><a grid="ne4ne4" action="delete"/><a nlev="128">3</a><a nlev="64">4</a></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> [(c.tag,c.text) for c in d]
    [('a', '3')]
    >>> ###### Leaf with only selector-specific elements
    >>> d = ET.fromstring(hdr + '<a grid="ne4ne4">1</a><a nlev="128" action="delete"/></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> len(d)
    0
    >>> ###### Negated selectors can be used too
    >>> d = ET.fromstring(hdr + '<a>1</a><a grid="!ne30ne30" action="delete"/></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> len(d)
    0
    >>> ###### Errors
    >>> evaluate_selectors(ET.fromstring('<n><a>1</a><a grid="ne4ne4" action="delete"/></n>'),case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'delete' action for 'a' is only supported for leaves of open nodes
     parent node: n
    >>> evaluate_selectors(ET.fromstring(hdr + '<a>1</a><a action="delete"/></n>'),case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'delete' action for 'a' requires at least one selector
     (otherwise, it would delete the leaf unconditionally)
    >>> evaluate_selectors(ET.fromstring(hdr + '<a>1</a><a grid="ne4ne4" action="delete">2</a></n>'),case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'delete' action for 'a' does not accept a value
     value found: 2
    >>> evaluate_selectors(ET.fromstring(hdr + '<a grid="ne4ne4" action="delete"/></n>'),case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: The 'delete' action for 'a' requires a previously selected value to delete
     Selector element attributes: {'grid': 'ne4ne4', 'action': 'delete'}
    >>> ###### Deleting a leaf that is only present in other grids is ok (nothing to delete, and no match)
    >>> d = ET.fromstring(hdr + '<a>1</a><a grid="ne30ne30" action="delete"/></n>')
    >>> evaluate_selectors(d,case,selectors_good)
    >>> [(c.tag,c.text) for c in d]
    [('a', '1')]
    >>> ############## BAD SELECTOR DEFINITION #####################
    >>> xml_sel_bad1 = '''
    ... <selectors_xml>
    ...   <selectors>
    ...     <selector name="grid" case_env="BADENV"/>
    ...   </selectors>
    ... </selectors_xml>
    ... '''
    >>> selectors_bad1 = get_valid_selectors(ET.fromstring(xml_sel_bad1))
    >>> good = ET.fromstring(xml_good)
    >>> evaluate_selectors(good,case,selectors_bad1)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Bad easy selector 'grid' definition. Relies on unknown case value 'BADENV'
    >>> ############## BAD SELECTOR DEFINITION #####################
    >>> xml_sel_bad2 = '''
    ... <selectors_xml>
    ...   <selectors>
    ...     <selector name="grid" case_env="ATM_GRID" regex=".*"/>
    ...   </selectors>
    ... </selectors_xml>
    ... '''
    >>> selectors_bad2 = get_valid_selectors(ET.fromstring(xml_sel_bad2))
    >>> good = ET.fromstring(xml_good)
    >>> evaluate_selectors(good,case,selectors_bad2)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Selector 'grid' has invalid custom regex '.*' which does not capture exactly 1 group
    >>> ############## BAD SELECTOR NAME #####################
    >>> xml_bad1 = '''
    ... <namelist_defaults>
    ...   <var1>zero</var1>
    ...   <var1 my_grid="ne4ne4">one</var1>
    ... </namelist_defaults>
    ... '''
    >>> bad1 = ET.fromstring(xml_bad1)
    >>> evaluate_selectors(bad1,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Bad selector 'my_grid' for child 'var1'. 'my_grid' is not a valid case value or easy selector
    >>> ############## BAD DEFAULTS ORDERING #####################
    >>> xml_bad2 = '''
    ... <namelist_defaults>
    ...   <var1 grid="ne4ne4">one</var1>
    ...   <var1>zero</var1>
    ... </namelist_defaults>
    ... '''
    >>> bad2 = ET.fromstring(xml_bad2)
    >>> evaluate_selectors(bad2,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: child 'var1' element without selectors occurred after other parameter elements for this parameter
    >>> ############## MULTIPLE MATCHES #####################
    >>> xml_bad3 = '''
    ... <namelist_defaults>
    ...   <var1>zero</var1>
    ...   <var1>one</var1>
    ... </namelist_defaults>
    ... '''
    >>> bad3 = ET.fromstring(xml_bad3)
    >>> evaluate_selectors(bad3,case,selectors_good)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: child 'var1' element without selectors occurred after other parameter elements for this parameter
    """

    selected_child = {} # elem_name -> evaluated XML element
    children_to_remove = []
    child_type  = {} # map elme name to its type (since only first entry may have type specified)
    for child in element:
        # Note: in our system, an XML element is either a "node" (has children,
        # or is marked as open) or a "leaf" (has a value).
        if not is_leaf(child):
            evaluate_selectors(child, case, ez_selectors)
        else:
            child_name = child.tag
            child.text = None if child.text is None else child.text.strip(' \n')
            child_val = child.text
            selectors = child.attrib

            # Leaves of open nodes get their type from the node (if they don't set it)
            if child_name not in child_type:
                child_type[child_name] = selectors["type"] if "type" in selectors.keys() \
                                         else element.attrib.get("leaf_type","unset")

            action = selectors.get("action")
            if action=="delete":
                # Delete the whole leaf (not just some of its values), which makes sense only
                # for leaves of open nodes, where the set of leaves is not fixed.
                expect (is_open_node(element),
                        f"The 'delete' action for '{child_name}' is only supported for leaves of open nodes\n"
                        f" parent node: {element.tag}")
                expect (any(not is_metadata_attrib(k) for k in selectors),
                        f"The 'delete' action for '{child_name}' requires at least one selector\n"
                        " (otherwise, it would delete the leaf unconditionally)")
                expect (not child_val,
                        f"The 'delete' action for '{child_name}' does not accept a value\n"
                        f" value found: {child_val}")
            elif action is not None:
                expect (child_type[child_name].startswith("array"),
                        "The 'action' metadata attribute is only supported for entries of array type\n"
                        f" param name: {child_name}\n"
                        f" param type: {child_type[child_name]}")
                expect (action in ["append","remove"],
                        "Unrecognized value for 'action' attribute\n"
                        f"  param name  : {child_name}\n"
                        f"  action value: {action}\n"
                        "  valid values: append, remove, delete\n")
            if selectors:
                all_match = True
                for sel_name, sel_value in selectors.items():
                    # Metadata attributes are used only when it's time to generate the input files
                    if is_metadata_attrib(sel_name):
                        if sel_name=="type" and child_name in selected_child.keys():
                            if "type" in selected_child[child_name].attrib:
                                expect (sel_value==selected_child[child_name].attrib["type"],
                                        f"The 'type' attribute of {child_name} is not consistent across different selectors")
                        continue

                    selectors_matched = evaluate_selector(sel_name, sel_value, ez_selectors, case, child_name)
                    if not selectors_matched:
                        all_match = False
                        children_to_remove.append(child)
                        break

                if all_match:
                    if action=="delete":
                        expect (child_name in selected_child.keys(),
                                f"The 'delete' action for '{child_name}' requires a previously selected value to delete\n"
                                f" Selector element attributes: {dict(child.attrib)}")
                        # Remove both the previously selected leaf and this one. Later elements
                        # with the same name that match are still selected (as if this was the first).
                        children_to_remove.append(selected_child.pop(child_name))
                        children_to_remove.append(child)

                    elif child_name in selected_child.keys():
                        orig_child = selected_child[child_name]
                        # Compute new_text before modifying child's attributes below.
                        # We replace orig_child with child (rather than updating orig_child
                        # in-place) so that the surviving element retains the selector
                        # attributes of the matching variant, e.g. for diagnostics.
                        if action=="append":
                            new_list = [] if not orig_child.text else orig_child.text.strip().split(",")
                            new_list.append(child.text)
                            new_text = ",".join(new_list)
                        elif action=="remove":
                            new_list = [] if not orig_child.text else [item.strip() for item in orig_child.text.split(",")]
                            items = [item.strip() for item in child.text.split(",")]
                            for item in items:
                                expect(new_list.count(item)==1,
                                       f"Cannot remove '{item}' from '{child_name}': expected exactly one occurrence, "
                                       f"found {new_list.count(item)}. Curr entries: {orig_child.text}")
                                new_list.remove(item)
                            new_text = ",".join(new_list)
                        else:
                            new_text = child.text
                        # Copy non-selector metadata from the previously selected element
                        # to the newly selected one (if not already set on the new element).
                        # This allows metadata (e.g. constraints, doc) to be defined only
                        # on the default element and inherited by all selector-specific variants.
                        # ('action' is specific to each element, so it is never inherited)
                        for attr in METADATA_ATTRIBS:
                            if attr!="action" and attr in orig_child.attrib and attr not in child.attrib:
                                child.attrib[attr] = orig_child.attrib[attr]
                        child.text = new_text
                        children_to_remove.append(orig_child)
                        selected_child[child_name] = child

                    else:
                        expect (action is None,
                                f"The '{action}' action for '{child_name}' requires a previously selected value to modify\n"
                                f" Selector element attributes: {dict(child.attrib)}")
                        selected_child[child_name] = child

            else:
                expect(child_name not in selected_child,
                       "child '{}' element without selectors occurred after other parameter elements for this parameter".format(child_name))
                selected_child[child_name] = child
                child.text = do_cime_vars(child_val, case)

    for child_to_remove in children_to_remove:
        element.remove(child_to_remove)

###############################################################################
def expand_cime_vars(element, case):
###############################################################################
    """
    Expand all CIME variables inside an XML node text
    """

    for child in element:
        # Note: in our system, an XML element is either a "node" (has children,
        # or is marked as open) or a "leaf" (has a value).
        if not is_leaf(child):
            expand_cime_vars(child, case)
        else:
            child.text = do_cime_vars(child.text, case)

###############################################################################
def write_pretty_xml(filepath, xml):
###############################################################################
    with open(filepath, "w") as fd:
        # dom has better pretty printing than ET in older python versions < 3.9
        dom = md.parseString(ET.tostring(xml, encoding="unicode"))
        pretty_xml = dom.toprettyxml(indent="  ")
        pretty_xml = os.linesep.join([s for s in pretty_xml.splitlines()
                                      if s.strip()])
        fd.write(pretty_xml)

###############################################################################
def _create_raw_xml_file_impl(case, xml, filepath=None):
###############################################################################
    """
    On input, xml contains the parsed content of namelist_defaults_eamxx.xml.
    On output, it contains the input parameters for this case.

    >>> from eamxx_buildnml_impl import MockCase
    >>> ############## BASIC TEST #####################
    >>> case = MockCase({'foo':1, 'bar':2, 'baz_bar':'blah', 'baz2_bar2':4})
    >>> xml = '''
    ... <namelist_defaults>
    ...     <selectors/>
    ...     <generated_files/>
    ...     <atmosphere_processes_defaults>
    ...         <atm_proc_base>
    ...             <prop1>zero</prop1>
    ...         </atm_proc_base>
    ...         <atm_proc_group inherit="atm_proc_base">
    ...             <atm_procs_list>NONE</atm_procs_list>
    ...             <prop2>one</prop2>
    ...         </atm_proc_group>
    ...         <eamxx inherit="atm_proc_group">
    ...             <atm_procs_list>P1,P2</atm_procs_list>
    ...         </eamxx>
    ...         <P1 inherit="atm_proc_base">
    ...             <prop1>two</prop1>
    ...         </P1>
    ...         <P2 inherit="atm_proc_base">
    ...         </P2>
    ...     </atmosphere_processes_defaults>
    ... </namelist_defaults>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> defaults = ET.fromstring(xml)
    >>> generated = _create_raw_xml_file_impl(case,defaults)
    >>> d = convert_to_dict(get_child(generated,'eamxx'))
    >>> import pprint
    >>> pp = pprint.PrettyPrinter(indent=4)
    >>> pp.pprint(d)
    {   'P1': {'prop1': 'two'},
        'P2': {'prop1': 'zero'},
        'atm_procs_list': 'P1,P2',
        'prop1': 'zero',
        'prop2': 'one'}
    >>> ############## INHERIT+CHILD SELECTOR #####################
    >>> case = MockCase({'ATM_GRID':'ne4ne4'})
    >>> xml = '''
    ... <namelist_defaults>
    ...     <selectors>
    ...         <selector name="grid" case_env="ATM_GRID"/>
    ...     </selectors>
    ...     <generated_files/>
    ...     <atmosphere_processes_defaults>
    ...         <atm_proc_base>
    ...             <prop1>zero</prop1>
    ...         </atm_proc_base>
    ...         <atm_proc_group inherit="atm_proc_base">
    ...             <atm_procs_list>NONE</atm_procs_list>
    ...             <prop2>one</prop2>
    ...         </atm_proc_group>
    ...         <eamxx inherit="atm_proc_group">
    ...             <atm_procs_list>P1,P2</atm_procs_list>
    ...         </eamxx>
    ...         <P1 inherit="atm_proc_base">
    ...             <prop1>two</prop1>
    ...             <prop1 grid='ne4ne4'>two_selected</prop1>
    ...         </P1>
    ...         <P2 inherit="atm_proc_base">
    ...         </P2>
    ...     </atmosphere_processes_defaults>
    ... </namelist_defaults>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> defaults = ET.fromstring(xml)
    >>> generated = _create_raw_xml_file_impl(case,defaults)
    >>> d = convert_to_dict(get_child(generated,'eamxx'))
    >>> import pprint
    >>> pp = pprint.PrettyPrinter(indent=4)
    >>> pp.pprint(d)
    {   'P1': {'prop1': 'two_selected'},
        'P2': {'prop1': 'zero'},
        'atm_procs_list': 'P1,P2',
        'prop1': 'zero',
        'prop2': 'one'}
    >>> ############## INHERIT+PARENT SELECTOR #####################
    >>> case = MockCase({'ATM_GRID':'ne4ne4'})
    >>> xml = '''
    ... <namelist_defaults>
    ...     <selectors>
    ...       <selector name='grid' case_env='ATM_GRID'/>
    ...     </selectors>
    ...     <generated_files/>
    ...     <atmosphere_processes_defaults>
    ...       <atm_proc_base>
    ...         <number_of_subcycles constraints='gt 0'>1</number_of_subcycles>
    ...         <enable_precondition_checks type='logical'>true</enable_precondition_checks>
    ...         <enable_postcondition_checks type='logical'>true</enable_postcondition_checks>
    ...       </atm_proc_base>
    ...       <eamxx inherit="atm_proc_group">
    ...         <atm_procs_list>P1,P2</atm_procs_list>
    ...       </eamxx>
    ...       <physics_proc_base inherit='atm_proc_base'>
    ...         <Grid>physics_gll</Grid>
    ...         <Grid grid='ne4ne4'>physics_pg2</Grid>
    ...       </physics_proc_base>
    ...       <atm_proc_group inherit="atm_proc_base">
    ...         <atm_procs_list>NONE</atm_procs_list>
    ...         <prop2>one</prop2>
    ...       </atm_proc_group>
    ...       <P1 inherit='physics_proc_base'>
    ...         <prop1>hi</prop1>
    ...       </P1>
    ...       <P2 inherit='atm_proc_base'>
    ...         <prop1>there</prop1>
    ...       </P2>
    ...     </atmosphere_processes_defaults>
    ... </namelist_defaults>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> defaults = ET.fromstring(xml)
    >>> generated = _create_raw_xml_file_impl(case,defaults)
    >>> d = convert_to_dict(get_child(generated,'eamxx'))
    >>> import pprint
    >>> pp = pprint.PrettyPrinter(indent=4)
    >>> pp.pprint(d)
    {   'P1': {   'Grid': 'physics_pg2',
                  'enable_postcondition_checks': True,
                  'enable_precondition_checks': True,
                  'number_of_subcycles': 1,
                  'prop1': 'hi'},
        'P2': {   'enable_postcondition_checks': True,
                  'enable_precondition_checks': True,
                  'number_of_subcycles': 1,
                  'prop1': 'there'},
        'atm_procs_list': 'P1,P2',
        'enable_postcondition_checks': True,
        'enable_precondition_checks': True,
        'number_of_subcycles': 1,
        'prop2': 'one'}
    >>> ############## OPEN NODES #####################
    >>> case = MockCase({'ATM_GRID':'ne4ne4'})
    >>> xml = '''
    ... <namelist_defaults>
    ...     <selectors>
    ...         <selector name='grid' case_env='ATM_GRID'/>
    ...     </selectors>
    ...     <generated_files/>
    ...     <atmosphere_processes_defaults>
    ...       <atm_proc_group>
    ...         <atm_procs_list type="array(string)"/>
    ...       </atm_proc_group>
    ...       <eamxx inherit="atm_proc_group">
    ...         <atm_procs_list>P1</atm_procs_list>
    ...       </eamxx>
    ...       <P1>
    ...         <prop1>hi</prop1>
    ...         <consts open="true" leaf_type="array(real)">
    ...           <f1>1</f1>
    ...           <f2>2</f2>
    ...           <f2 grid="ne4ne4">3,4</f2>
    ...           <f3 grid="ne30ne30">5</f3>
    ...         </consts>
    ...         <empty_consts open="true" leaf_type="array(real)"/>
    ...       </P1>
    ...     </atmosphere_processes_defaults>
    ... </namelist_defaults>
    ... '''
    >>> generated = _create_raw_xml_file_impl(case,ET.fromstring(xml))
    >>> check_all_values(generated)
    >>> consts = find_node(generated,'consts')
    >>> [(c.tag,c.text,c.attrib['type']) for c in consts]
    [('f1', '1', 'array(real)'), ('f2', '3,4', 'array(real)')]
    >>> pp.pprint(convert_to_dict(get_child(generated,'eamxx')))
    {   'P1': {   'consts': {'f1': [1.0], 'f2': [3.0, 4.0]},
                  'empty_consts': {},
                  'prop1': 'hi'},
        'atm_procs_list': ['P1']}
    >>> ############## OPEN NODES: bad definitions #####################
    >>> bad = ET.fromstring('<n><selectors/><generated_files/><atmosphere_processes_defaults><eamxx><atm_procs_list>P1</atm_procs_list></eamxx><P1><c open="true"/></P1></atmosphere_processes_defaults></n>')
    >>> _create_raw_xml_file_impl(case,bad)
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Open node 'c' must specify the 'leaf_type' attribute
    """

    # 0. Remove internal sections, that are not to appear in the
    #    processed xml file.
    #    Note: get_valid_selectors also removes the section
    get_child(xml,"generated_files",remove=True)
    selectors = get_valid_selectors(xml)

    try:
        # In the WHOLE xml, resolve inheritance, evaluate selectors, and expand CIME vars
        evaluate_selectors(xml, case, selectors)
        resolve_all_inheritances(xml)
        expand_cime_vars(xml,case)
        apply_leaf_attribs(xml)

        # Generate default atm process list for this COMPSET (i.e., NO atmchanges considered yet)
        atm_procs_defaults = get_child(xml,"atmosphere_processes_defaults",remove=True)
        eamxx_procs_list = get_child(get_child(atm_procs_defaults,"eamxx"),"atm_procs_list")
        eamxx_group = gen_atm_proc_group(eamxx_procs_list.text, atm_procs_defaults)
        eamxx_group.tag = "eamxx"

        # Apply atm changes that modify the list of processes
        any_change = apply_atm_procs_list_changes_from_buffer (case,eamxx_group)

        if any_change:
            # Re-generate the process group. To avoid regenerating the same atm proc group,
            # we MUST replace matching nodes in atm_procs_defaults with what is in the
            # current atm_procs tree (as some atm procs lists have changed)
            for default in atm_procs_defaults:
                actual = find_node(eamxx_group,default.tag)
                if actual is not None and has_child(actual,'atm_procs_list'):
                    # Update the atm_procs_list of the default with the one from actual
                    default_apl = get_child(default,'atm_procs_list')
                    actual_apl = get_child(actual,'atm_procs_list')
                    default_apl.text = actual_apl.text

            eamxx_procs_list = get_child(eamxx_group,"atm_procs_list")
            eamxx_group = gen_atm_proc_group(eamxx_procs_list.text, atm_procs_defaults)
            eamxx_group.tag = "eamxx"

        # Add atm procs node to xml
        xml.append(eamxx_group)

        # Apply remaining atm changes
        apply_non_atm_procs_list_changes_from_buffer (case,xml)

    except BaseException as e:
        if filepath is not None:
            dbg_xml_path = filepath.replace(".xml", ".dbg.xml")
            write_pretty_xml(dbg_xml_path, xml)
            print(f"Error during XML creation, writing {dbg_xml_path}")

        raise e

    perform_consistency_checks (case, xml)

    return xml

###############################################################################
def create_raw_xml_file(case, caseroot):
###############################################################################
    """
    Create the $case/namelist_scream.xml file. This file is intended to be
    modified by users via the atmchange script if they want,
    to make tweaks to input files (yaml and/or nml).
    Note: users calls to atmchange do two things: 1) they add the change
          to the SCREAM_ATMCHANGE_BUFFER case variable, and 2) they
          call this function, which regenerates the scream xml file from
          the defaults, applyin all buffered changes.
    """
    raw_xml_file = os.path.join(caseroot, "namelist_scream.xml")
    if os.path.exists(raw_xml_file) and case.get_value("SCREAM_HACK_XML"):
        print("{} already exists and SCREAM_HACK_XML is on, will not overwrite. Remove to regenerate".format(raw_xml_file))

    else:
        print("Regenerating {}. Manual edits will be lost.".format(raw_xml_file))

        src = os.path.join(case.get_value("SRCROOT"), "components/eamxx/cime_config/namelist_defaults_eamxx.xml")

        # Some atmchanges will require structural changes to the XML file and must
        # be processed early by treating them as if they were made to the defaults file.
        with open(src, "r") as fd:
            defaults = ET.parse(fd).getroot()
            raw_xml = _create_raw_xml_file_impl(case, defaults, filepath=raw_xml_file)

        check_all_values(raw_xml)

        write_pretty_xml(raw_xml_file, raw_xml)

###############################################################################
def convert_to_dict(element):
###############################################################################
    """
    Convert an XML element to a dictonary where the tags are the keys
    >>> xml = '''
    ... <my_root>
    ...   <my__int>1</my__int>
    ...   <my__list>
    ...     <my_ints type="array(integer)">2,3</my_ints>
    ...     <my_strings type="array(string)">two,three</my_strings>
    ...   </my__list>
    ... </my_root>
    ... '''
    >>> import xml.etree.ElementTree as ET
    >>> import pprint
    >>> pp = pprint.PrettyPrinter(indent=4)
    >>> root = ET.fromstring(xml)
    >>> d = convert_to_dict(root)
    >>> pp.pprint(d)
    {'my int': 1, 'my list': {'my_ints': [2, 3], 'my_strings': ['two', 'three']}}
    """
    result = {}
    for child in element:
        child_name = child.tag.replace("__", " ")

        if not is_leaf(child):
            result[child_name] = convert_to_dict(child)
        else:
            child_val = child.text
            force_type = None if "type" not in child.attrib.keys() else child.attrib["type"]
            result[child_name] = refine_type(child_val,force_type=force_type)

    return result

###############################################################################
def _dump_to_nml_impl(dict_contents):
###############################################################################
    """
    Given a dictionary representing namelists, dumps content to a string
    that can be directly written to file

    >>> ############# NON-NESTED DICT ##############
    >>> good1 = { 'bool': True, 'int': 1, 'real': 2.0, 'string': 's' }
    >>> print(_dump_to_nml_impl(good1))
    bool = .true.
    int = 1
    real = 2.0
    string = 's'
    <BLANKLINE>
    >>> ############# NESTED DICT ##############
    >>> good2 = {
    ...     'group1': {
    ...         'bool': True,
    ...         'int': 1
    ...     },
    ...     'group2': {
    ...         'real': 2.0,
    ...         'string': 's'
    ...     }
    ... }
    >>> print(_dump_to_nml_impl(good2))
    &group1
    bool = .true.
    int = 1
    /
    &group2
    real = 2.0
    string = 's'
    /
    <BLANKLINE>
    >>> ######### MIXED NESTED-NONNESTED DICT ##########
    >>> good2 = {
    ...     'group1': {
    ...         'bool': True,
    ...         'int': 1
    ...     },
    ...     'real': 2.0,
    ...     'string': 's'
    ... }
    >>> print(_dump_to_nml_impl(good2))
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: Error! _dump_to_nml_impl cannot mix nested and non-nested dicts.
    """

    result = ""
    nested = False
    not_nested = False
    for k, v in dict_contents.items():
        if isinstance(v, dict):
            result += "&{}\n".format(k)
            result += _dump_to_nml_impl(v)
            result += "/\n"
            nested = True

        elif isinstance(v, list):
            result += "{}(:) = {}\n".format(k, ", ".join([str(item) for item in v]))
            not_nested = True
        elif isinstance(v, bool):
            result += "{} = {}\n".format(k, ".true." if v else ".false.")
            not_nested = True
        elif isinstance(v, str):
            result += "{} = '{}'\n".format(k, v)
            not_nested = True
        else:
            result += "{} = {}\n".format(k, v)
            not_nested = True

    expect (not (nested and not_nested),
            "Error! _dump_to_nml_impl cannot mix nested and non-nested dicts.")

    return result

###############################################################################
def dump_to_nml(dict_contents, fd):
###############################################################################
    """
    Convert a dictionary to namelist file
    """
    fd.write(
"""!---------------------------------------------------------------
! Do NOT modify this file. It is generated by scream/buildnml using
! the data from $case/namelist_scream.xml. If you want to make some
! local changes, you can edit this XML file or use atmchange.
!---------------------------------------------------------------
""")

    fd.write(_dump_to_nml_impl(dict_contents))

###############################################################################
def create_input_files(caseroot, screamroot, rundir):
###############################################################################
    """
    Based on $case/namelist_scream.xml, create the actual input files.
    """
    raw_xml_file = os.path.join(caseroot, "namelist_scream.xml")
    with open(raw_xml_file, "r") as fd:
        tree = ET.parse(fd)
        raw_xml = tree.getroot()

    def_xml_file = os.path.join(screamroot, "cime_config/namelist_defaults_eamxx.xml")
    with open(def_xml_file, "r") as fd:
        tree = ET.parse(fd)
        generated_files = get_child(tree.getroot(),"generated_files")

    result = {}
    for file_ in generated_files:
        expect("name" in file_.attrib, "file element missing required 'name' attribute")
        expect("format" in file_.attrib, "file element missing required 'format' attribute")
        filename    = os.path.join(rundir, file_.attrib["name"])
        file_format = file_.attrib["format"]

        xml_sections = get_child(file_,"sections").text.split(",")

        dict_contents = {}
        for section_name in xml_sections:
            section = get_child(raw_xml,section_name)
            dict_contents[section_name.replace("__"," ")] = convert_to_dict(section)

        if file_format == "yaml":
            with open(filename, "w") as fd:
                fd.write(
"""################################################################
# Do NOT modify this file. It is generated by scream/buildnml using
# the data from $case/namelist_scream.xml. If you want to make some
# local changes, you can edit this XML file or use atmchange.
################################################################
""")
                ordered_dump(dict_contents, fd)

        elif file_format == "nml":
            with open(filename, "w") as fd:
                dump_to_nml(dict_contents, fd)

        else:
            expect(False, "Unknown input file format '{}'".format(file_format))

        result[file_.attrib["name"]] = dict_contents

    return result

###############################################################################
def get_file_parameters(caseroot):
###############################################################################
    """
    Find all XML elements with file="true" attribute. Returns a list
    of file paths.
    """
    raw_xml_file = os.path.join(caseroot, "namelist_scream.xml")
    with open(raw_xml_file, "r") as fd:
        tree    = ET.parse(fd)
        raw_xml = tree.getroot()

    result = []
    for item in raw_xml.findall('.//*[@type="file"]'):
        # Certain configurations may not need a file (e.g., a remap
        # file for SPA may not be needed if the model resolution
        # matches the data file resolution
        if item.text is None or item.text=="":
            continue
        result.append(item.text.strip())

    for item in raw_xml.findall('.//*[@type="array(file)"]'):
        result.extend(refine_type(item.text, force_type="array(file)"))

    # Remove duplicates. Not sure if an error would be warranted if dupes exist
    return list(dict.fromkeys(result))

###############################################################################
def create_input_data_list_file(case,caseroot):
###############################################################################
    """
    Create the scream.input_data_list file for this case. This will tell CIME
    what to download.
    """
    files_to_download = get_file_parameters(caseroot)

    # Grab all the output yaml files, open them, and check if horiz_remap_file or vertical_remap_file is used
    rundir   = case.get_value("RUNDIR")
    eamxx_xml_file = os.path.join(caseroot, "namelist_scream.xml")
    with open(eamxx_xml_file, "r") as fd:
        eamxx_xml = ET.parse(fd).getroot()

        scorpio = get_child(eamxx_xml,'scorpio')
        out_files_xml = get_child(scorpio,"output_yaml_files",must_exist=False)
        #  out_files = out_files_xml.text.split(",") if (out_files_xml is not None and out_files_xml.text is not None) else []
        #  for fn in out_files:
        if (out_files_xml is not None and out_files_xml.text is not None):
            for fn in out_files_xml.text.split(","):
                # Get full name
                src_yaml = os.path.expanduser(os.path.join(fn.strip()))
                dst_yaml = os.path.expanduser(os.path.join(rundir,'data',os.path.basename(src_yaml)))

                # Load file, and look for the remap file entries
                content = yaml.load(open(dst_yaml,"r"),Loader=yaml.SafeLoader)
                if 'horiz_remap_file' in content.keys():
                    files_to_download += [content['horiz_remap_file']]
                if 'vertical_remap_file' in content.keys():
                    files_to_download += [content['vertical_remap_file']]

    input_data_list_file = "{}/Buildconf/scream.input_data_list".format(caseroot)
    if os.path.exists(input_data_list_file):
        os.remove(input_data_list_file)

    din_loc_root = case.get_value("DIN_LOC_ROOT")
    with open(input_data_list_file, "w") as fd:
        for idx, file_path in enumerate(list(set(files_to_download))):
            # Only add files whose full path starts with the CIME's input data location
            if file_path.startswith(din_loc_root):
                fd.write("scream_dl_input_{} = {}\n".format(idx, file_path))
                if os.path.exists(file_path):
                    if os.path.isdir(file_path):
                        raise IsADirectoryError(f"Input file '{file_path}' is a directory, not a regular file.")
                    if not os.path.isfile(file_path):
                        raise OSError(f"Input file '{file_path}' exists but is not a regular file.")
                    if not os.access(file_path,os.R_OK):
                        try:
                            file_stat = os.stat(file_path)

                            # Get owner and group names
                            owner = pwd.getpwuid(file_stat.st_uid).pw_name
                            group = grp.getgrgid(file_stat.st_gid).gr_name

                            # Get file permissions
                            permissions = stat.filemode(file_stat.st_mode)

                        except Exception as e:
                            raise RuntimeError(f"Error retrieving file info for '{file_path}': {e}") from e

                        curr_user = getpass.getuser()
                        user_info = pwd.getpwnam(curr_user)
                        group_ids = os.getgrouplist(curr_user, user_info.pw_gid)
                        curr_groups = [grp.getgrgid(gid).gr_name for gid in group_ids]

                        raise PermissionError ("Input file exists but it is not readable for current user\n"
                            f" - file name: {file_path}\n"
                            f" - file owner: {owner}\n"
                            f" - file group: {group}\n"
                            f" - permissions: {permissions}\n"
                            f" - current user: {curr_user}\n"
                            f" - current user groups: {curr_groups}\n")

###############################################################################
def do_cime_vars_on_yaml_output_files(case, caseroot):
###############################################################################

    rundir   = case.get_value("RUNDIR")
    eamxx_xml_file = os.path.join(caseroot, "namelist_scream.xml")

    with open(eamxx_xml_file, "r") as fd:
        eamxx_xml = ET.parse(fd).getroot()

    scorpio = get_child(eamxx_xml,'scorpio')
    out_files_xml = get_child(scorpio,"output_yaml_files",must_exist=False)
    out_files = out_files_xml.text.split(",") if (out_files_xml is not None and out_files_xml.text is not None) else []

    # We will also change the 'output_yaml_files' entry in scream_input.yaml,
    # to point to the copied files in $rundir/data
    output_yaml_files = []
    file_signatures = []
    scream_input_file = os.path.join(rundir,'data','scream_input.yaml')
    scream_input = yaml.load(open(scream_input_file,"r"),Loader=yaml.SafeLoader)

    # Determine the physics grid type for use in CIME-var substitution.
    pgt = 'gll'
    atm_grid = case.get_value('ATM_GRID')
    if '.pg' in atm_grid:
        pgt = 'pg' + atm_grid[-1]

    for fn in out_files:
        # Get full name
        src_yaml = os.path.expanduser(os.path.join(fn.strip()))
        dst_yaml = os.path.expanduser(os.path.join(rundir,'data',os.path.basename(src_yaml)))

        # When expanding CIME vars, we load yaml, expand vars, and dump yaml.
        # In the process, comments are lost. So copy yaml to $rundir first,
        # to leave original file untouched.
        with SharedArea():
            safe_copy(src_yaml,dst_yaml)

        # Now load dst file, and process any CIME var present (if any)
        content = yaml.load(open(dst_yaml,"r"),Loader=yaml.SafeLoader)
        do_cime_vars(content,case,refine=True,
                     extra={'PHYSICS_GRID_TYPE': pgt})

        # ERS/ERP tests do not work well with INSTANT output. In particular, INSTANT
        # produces an output at t=0, which is not present in the restarted run, and
        # which also causes different timestamp in the file name.
        # Hence, change default output settings to perform a single AVERAGE step at the end of the run
        if case.get_value("TESTCASE") in ["ERP", "ERS"] and content['averaging_type'].upper()=="INSTANT":
            hist_n = int(case.get_value("HIST_N",resolved=True))
            hist_opt = case.get_value("HIST_OPTION",resolved=True)
            content['output_control']['frequency'] = hist_n
            content['output_control']['frequency_units'] = hist_opt
            content['output_control']['skip_t0_output'] = True
            print ("ERS/ERP test with INSTANT output detected. Adjusting output control specs:\n")
            print ("  - setting skip_t0_output=true\n")
            print ("  - setting freq and freq_units to HIST_N and HIST_OPTION respectively\n")

        # If frequency_units is not nsteps, verify that we don't request
        # a frequency faster than the model timestep
        if content['output_control']['frequency_units'] in ['nsecs','nmins','nhours']:
            freq  = content['output_control']['frequency']
            units = content['output_control']['frequency_units']
            dt_out = 1 if units=="nsecs" else 60 if units=="nmins" else 3600
            dt_out = dt_out*int(freq)

            dt_atm = 86400 / case.get_value("ATM_NCPL")
            expect (dt_atm<=dt_out,
                   "Cannot have output frequency faster than atm timestep.\n"
                   f"   yaml file: {fn.strip()}\n"
                   f"   frequency: {freq}\n"
                   f"   frequency_units: {units}\n"
                   f"   ATM_NCPL: {case.get_value('ATM_NCPL')}\n"
                   f" This yields dt_atm={dt_atm} > dt_output={dt_out}. Please, adjust 'frequency' and/or 'frequency_units'\n")

        # Check for duplicate output file signatures
        prefix = content['filename_prefix']
        avg_type = content['averaging_type'].upper()
        freq = content['output_control']['frequency']
        units = content['output_control']['frequency_units']
        signature = (prefix, avg_type, freq, units)
        for prev_fn, prev_sig in file_signatures:
            expect(signature != prev_sig,
                f"Duplicate output file configuration detected!\n"
                f"  File 1: {prev_fn}\n"
                f"  File 2: {fn}\n"
                f"  Both would generate files with:\n"
                f"    - averaging_type: {avg_type}\n"
                f"    - frequency: {freq}\n"
                f"    - frequency_units: {units}\n"
                f"    - filename_prefix: {prefix}\n"
                f"  This would cause both outputs to write to the same NetCDF file.\n"
                f"  Please modify one of the YAML files to use a different prefix or output frequency.")
        file_signatures.append((fn, signature))

        ordered_dump(content, open(dst_yaml, "w"))

        output_yaml_files.append(dst_yaml)

    # Now update the output yaml files entry, and dump the new content
    # of the scream input to YAML file
    scream_input["scorpio"]["output_yaml_files"] = refine_type(",".join(output_yaml_files),"array(string)")

    # Same for the water tracers file (if any), which also needs tracer ICs
    copy_water_tracers_file(case, caseroot, scream_input)

    with open(scream_input_file, "w") as fd:
        fd.write(
"""################################################################
# Do NOT modify this file. It is generated by scream/buildnml using
# the data from $case/namelist_scream.xml. If you want to make some
# local changes, you can edit this XML file or use atmchange.
################################################################
""")
        ordered_dump(scream_input, fd)

###############################################################################
def find_water_tracers_files(eamxx_dict):
###############################################################################
    """
    Return the water_tracers_file values of all water_tracers processes in the
    (dict form of the) eamxx atm procs tree.

    >>> d = {'atm_procs_list': ['sc_import', 'water_tracers', 'physics'],
    ...      'water_tracers': {'water_tracers_file': './wt.yaml'},
    ...      'physics': {'atm_procs_list': ['p3'], 'p3': {}}}
    >>> find_water_tracers_files(d)
    ['./wt.yaml']
    >>> find_water_tracers_files({'atm_procs_list': ['p3'], 'p3': {}})
    []
    """
    result = []
    for name, sub in eamxx_dict.items():
        if not isinstance(sub, dict):
            continue
        if name == "water_tracers" and "water_tracers_file" in sub:
            result.append(sub["water_tracers_file"])
        else:
            result.extend(find_water_tracers_files(sub))
    return result

###############################################################################
def atm_procs_init_order(group_dict):
###############################################################################
    """
    Return the names of all atm processes in the (dict form of the) eamxx atm
    procs tree, in the order they are initialized: the order of each group's
    atm_procs_list, with nested groups expanded in place.

    >>> d = {'atm_procs_list': ['sc_import', 'homme', 'physics'],
    ...      'physics': {'atm_procs_list': 'shoc,water_tracers', 'shoc': {}}}
    >>> atm_procs_init_order(d)
    ['sc_import', 'homme', 'shoc', 'water_tracers']
    """
    procs = group_dict.get("atm_procs_list", [])
    if isinstance(procs, str):
        procs = [p.strip() for p in procs.split(",") if p.strip()]

    result = []
    for name in procs:
        sub = group_dict.get(name)
        if isinstance(sub, dict) and "atm_procs_list" in sub:
            result.extend(atm_procs_init_order(sub))
        else:
            result.append(name)
    return result

###############################################################################
def check_water_tracers_init_order(eamxx_dict, physics_grid_type, has_ratio_init):
###############################################################################
    """
    On a pgN physics grid, water_tracers sets its init: ratio tracers on the
    physics_gll copies, which homme remaps to the dynamics and pgN grids at the
    end of its own initialization. So water_tracers must be initialized before
    homme, or those initial conditions are silently lost (see [pgN initial
    conditions] in eamxx_water_tracers_process_interface.cpp).

    >>> good = {'atm_procs_list': 'sc_import,water_tracers,homme,physics'}
    >>> check_water_tracers_init_order(good, 'pg2', True)
    >>> bad = {'atm_procs_list': ['sc_import', 'homme', 'physics'],
    ...        'physics': {'atm_procs_list': ['shoc', 'water_tracers']}}
    >>> check_water_tracers_init_order(bad, 'gll', True)
    >>> check_water_tracers_init_order(bad, 'pg2', False)
    >>> check_water_tracers_init_order(bad, 'pg2', True) # doctest: +ELLIPSIS
    Traceback (most recent call last):
    CIME.core.exceptions.CIMEError: ERROR: water_tracers must come before homme in atm_procs_list on a pg2 physics grid, ...
    """
    if str(physics_grid_type).strip().lower() == "gll" or not has_ratio_init:
        return

    order = atm_procs_init_order(eamxx_dict)
    if "homme" not in order or "water_tracers" not in order:
        return

    expect (order.index("water_tracers") < order.index("homme"),
            f"water_tracers must come before homme in atm_procs_list on a {physics_grid_type} physics grid, "
            "or its init: ratio initial conditions are lost.\n"
            "  Remove it from its current group and add it to the top-level list, e.g.\n"
            "    ./atmchange atm_procs_list=sc_import,water_tracers,homme,physics,sc_export")

###############################################################################
def add_water_tracer_initial_conditions(ic_dict, water_tracer_names):
###############################################################################
    """
    Initialize to 0 every tracer that has no initial_conditions entry yet, so the
    driver does not look for it in the IC file. Water tracers with init: ratio are
    then set by the tracer process itself on an initial run; restarts read
    tracers from the restart file.

    >>> ic = {'filename': 'ic.nc', 'wtrc_a': 2.0}
    >>> add_water_tracer_initial_conditions(ic, ['wtrc_a', 'wtrc_b'])
    ['wtrc_b']
    >>> ic['wtrc_a'], ic['wtrc_b']
    (2.0, 0.0)
    """
    added = []
    for name in water_tracer_names:
        if name not in ic_dict:
            ic_dict[name] = 0.0
            added.append(name)
    return added

###############################################################################
def copy_water_tracers_file(case, caseroot, scream_input):
###############################################################################
    """
    If water_tracers is active, copy its water_tracers_file to $RUNDIR/data, point
    the scream_input dict at the copy, and add initial_conditions::<name>: 0.0
    for each tracer without an IC entry.
    """
    tracers_files = find_water_tracers_files(scream_input["eamxx"])
    if len(tracers_files)==0:
        return

    expect (len(set(tracers_files))==1,
            f"water_tracers must have exactly one water_tracers_file, got {tracers_files}")
    src = tracers_files[0]
    expect (src is not None and str(src).strip() not in ("", "None"),
            "water_tracers is in atm_procs_list, but water_tracers_file is not set.\n"
            "  Use, e.g., ./atmchange water_tracers::water_tracers_file=/path/to/tracers.yaml")

    # Relative paths are relative to the case directory (where atmchange is run)
    src_yaml = os.path.expanduser(str(src).strip())
    if not os.path.isabs(src_yaml):
        src_yaml = os.path.join(caseroot, src_yaml)
    expect (os.path.isfile(src_yaml), f"water_tracers_file '{src_yaml}' does not exist")
    dst_yaml = os.path.join(case.get_value("RUNDIR"),'data',os.path.basename(src_yaml))
    with SharedArea():
        safe_copy(src_yaml,dst_yaml)

    with open(dst_yaml,"r") as fd:
        tracers = yaml.load(fd,Loader=yaml.SafeLoader)
    expect (isinstance(tracers,dict) and isinstance(tracers.get("tracers"),dict),
            f"water_tracers_file '{src_yaml}' must have a top-level 'tracers' map")

    # Every type defaults to init: ratio
    has_ratio_init = any(str(e.get("init", "ratio")) != "zero"
                         for e in tracers["tracers"].values() if isinstance(e, dict))
    check_water_tracers_init_order(scream_input["eamxx"],
                                   scream_input["grids_manager"].get("physics_grid_type", "gll"),
                                   has_ratio_init)

    def repoint(d):
        for name, sub in d.items():
            if isinstance(sub, dict):
                if name == "water_tracers" and "water_tracers_file" in sub:
                    sub["water_tracers_file"] = dst_yaml
                else:
                    repoint(sub)
    repoint(scream_input["eamxx"])

    add_water_tracer_initial_conditions(scream_input["initial_conditions"], list(tracers["tracers"].keys()))

###############################################################################
def archive_case_docs(caseroot):
###############################################################################
    # Copy ALL eamxx input yaml/nml files to CaseDocs, for provenance
    with SharedArea():
        # We for sure have scream_input.yaml and namelist.nl
        files = ['scream_input.yaml', 'namelist.nl']

        caseroot = Path(caseroot)

        # Get the XML configs, and find all output yaml files
        eamxx_xml_file = caseroot / "namelist_scream.xml"

        with open(eamxx_xml_file, "r") as fd:
            eamxx_xml = ET.parse(fd).getroot()

        scorpio = get_child(eamxx_xml,'scorpio')
        out_files_xml = get_child(scorpio,"output_yaml_files",must_exist=False)
        out_files = out_files_xml.text.split(",") if (out_files_xml is not None and out_files_xml.text is not None) else []

        for fn in out_files:
            # Get full name
            src_yaml = Path(fn.strip())
            files.append(src_yaml.name)

        casedocs = caseroot / 'CaseDocs'
        if casedocs.exists():
            for f in files:
                src = caseroot / 'run/data' / f
                if src.exists():
                    dst = caseroot / 'CaseDocs' / f
                    safe_copy(src,dst)
