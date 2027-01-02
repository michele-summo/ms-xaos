#!/usr/bin/env python3
"""Checks that a folder of Windows programs and libraries is complete.

    check-dlls.py OBJDUMP FOLDER

Whatever a file in FOLDER, or in the folders in it, asks another file there
for has to be there. Windows refuses to start a program otherwise ("entry
point not found"), while Wine starts it and stops only if the missing function
is called, so the tests run through Wine do not notice. The libraries that are
not in the folder are taken to be Windows' own.
"""

import re
import subprocess
import sys
from pathlib import Path


def read(objdump, file):
    """What a file asks each library for, and what it offers."""
    text = subprocess.run([objdump, "-p", file], capture_output=True,
                          text=True, errors="replace", check=True).stdout
    asks, offers = {}, set()
    library, names = None, False
    for line in text.splitlines():
        if found := re.match(r"\s*DLL Name: (\S+)", line):
            library = asks.setdefault(found[1].lower(), set())
        elif "Name Pointer] Table" in line:
            library, names = None, True
        elif names:
            if found := re.match(r"\s*\[\s*\d+\].*\s(\S+)\s*$", line):
                offers.add(found[1])
            elif offers and not line.strip():
                names = False
        elif library is not None:
            # address, ordinal, hint, name; a line of noughts ends the list
            if found := re.match(
                    r"\s+[0-9a-f]+\s+(?:<none>|\d+)\s+[0-9a-f]{4}\s+(\S+)",
                    line):
                library.add(found[1])
    return asks, offers


def main():
    objdump, folder = sys.argv[1], Path(sys.argv[2])
    files = [f for f in folder.rglob("*") if f.suffix.lower() in
             (".dll", ".exe")]
    read_files = {f: read(objdump, f) for f in files}
    offers = {f.name.lower(): there for f, (_, there) in read_files.items()}
    checked = missing = 0
    for file, (asks, _) in read_files.items():
        for library, names in asks.items():
            if library not in offers:
                continue
            checked += len(names)
            for name in sorted(names - offers[library]):
                missing += 1
                print(f"{file.relative_to(folder)}: {library} has no {name}")
    if not checked:
        sys.exit(f"nothing to check in {folder}")
    if missing:
        sys.exit(f"{missing} functions missing: Windows would not start this")
    print(f"{checked} functions asked for between {len(files)} files, all there")


main()
