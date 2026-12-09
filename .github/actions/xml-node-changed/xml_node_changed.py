#!/usr/bin/env python3
"""
See action.yml. Compares the nodes of $XML_FILE selected by $XML_XPATH between HEAD^1 (PR base) and
HEAD (PR merge commit), and lists whether files other than $XML_FILE changed.
Writes changed=true|false and other-files-changed=true|false to $GITHUB_OUTPUT. On any doubt, both true.
"""

import os
import subprocess
import sys
import xml.etree.ElementTree as ET


def git(*args):
    return subprocess.run(["git", *args], check=True, capture_output=True, text=True).stdout


def normalize(elem):
    """Whitespace-insensitive representation of an element tree (comments are dropped by the parser)."""
    return (elem.tag, tuple(sorted(elem.attrib.items())), (elem.text or "").strip(),
            tuple(normalize(c) for c in elem))


def select(rev, xml_file, xpath):
    root = ET.fromstring(git("show", f"{rev}:{xml_file}"))
    # ElementTree's find* are relative to root, so root itself is not matchable: fine for our use
    return [normalize(n) for n in root.findall(xpath)]


def check(xml_file, xpath):
    """Returns (changed, other_files_changed, explanation)"""
    files = [f for f in git("diff", "--name-only", "HEAD^1", "HEAD").splitlines() if f]
    other = any(f != xml_file for f in files)

    if xml_file not in files:
        return False, other, f"{xml_file} not modified"

    old, new = select("HEAD^1", xml_file, xpath), select("HEAD", xml_file, xpath)
    if not old and not new:
        return True, True, f"selector '{xpath}' matches nothing in {xml_file}"
    return old != new, other, f"selector '{xpath}' in {xml_file}: {'differs' if old != new else 'identical'}"


def main():
    try:
        changed, other, why = check(os.environ["XML_FILE"], os.environ["XML_XPATH"])
    except Exception as e:  # never block CI because of a bug here
        changed, other, why = True, True, f"check failed ({e!r}), assuming everything changed"

    print(f"changed={changed}, other-files-changed={other}: {why}")
    with open(os.environ["GITHUB_OUTPUT"], "a") as f:
        f.write(f"changed={str(changed).lower()}\nother-files-changed={str(other).lower()}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
