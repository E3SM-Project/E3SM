#!/usr/bin/env python3
"""
See action.yml. Rule: run if any file other than config_machines.xml changed, or if the given machine's element changed. Compares, between HEAD^1 (PR base) and HEAD (PR merge commit), the <machine MACH="...">
element of cime_config/machines/config_machines.xml, but only if that is the sole file changed.
Writes run=true|false to $GITHUB_OUTPUT. On any doubt, run=true.
"""

import os
import subprocess
import sys
import xml.etree.ElementTree as ET

MACHINES_FILE = "cime_config/machines/config_machines.xml"


def git(*args):
    return subprocess.run(["git", *args], check=True, capture_output=True, text=True).stdout


def machine_element(rev, machine):
    """Canonical string of <machine MACH=machine> at git revision rev (None if missing)."""
    root = ET.fromstring(git("show", f"{rev}:{MACHINES_FILE}"))
    for m in root.iter("machine"):
        if m.get("MACH") == machine:
            # Comments are dropped by the parser; normalize() ignores formatting whitespace
            return normalize(m)
    return None


def normalize(elem):
    """Whitespace-insensitive representation of an element tree."""
    text = (elem.text or "").strip()
    return (elem.tag, tuple(sorted(elem.attrib.items())), text, tuple(normalize(c) for c in elem))


def decide():
    if os.environ.get("EVENT_NAME") != "pull_request":
        return True, "not a pull_request event"

    changed = [f for f in git("diff", "--name-only", "HEAD^1", "HEAD").splitlines() if f]
    others = [f for f in changed if f != MACHINES_FILE]
    if others:
        return True, f"other files changed (e.g., {others[0]})"
    if MACHINES_FILE not in changed:
        return True, f"{MACHINES_FILE} not among changed files"

    machine = os.environ["MACHINE"]
    old, new = machine_element("HEAD^1", machine), machine_element("HEAD", machine)
    if old is None and new is None:
        return True, f"machine '{machine}' not found"
    if old != new:
        return True, f"definition of machine '{machine}' changed"
    return False, f"only {MACHINES_FILE} changed, and machine '{machine}' is untouched"


def main():
    try:
        run, why = decide()
    except Exception as e:  # never block CI because of a bug here
        run, why = True, f"filter failed ({e!r}), running to be safe"

    print(f"run={run}: {why}")
    with open(os.environ["GITHUB_OUTPUT"], "a") as f:
        f.write(f"run={'true' if run else 'false'}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
