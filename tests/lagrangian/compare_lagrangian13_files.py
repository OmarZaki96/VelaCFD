#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare OpenFOAM 13 Lagrangian files as written, except their values.

Usage: compare_lagrangian13_files.py <reference-dir> <vela-dir> <file>...

Each file (optionally <file>.gz in the reference directory) is compared
from the line after the header's "// * * *" separator to its end, with the
internalField entry's value replaced by a placeholder (the values are
compared elsewhere with a tolerance). Everything else - the boundary
conditions, the sources with their random generator states, the model
state dictionaries - must be identical.
"""
import gzip
import os
import re
import sys


def body(path):
    if os.path.exists(path):
        text = open(path).read()
    elif os.path.exists(path + ".gz"):
        text = gzip.open(path + ".gz", "rt").read()
    else:
        raise SystemExit("missing " + path)
    lines = text.split("\n")
    for i, line in enumerate(lines):
        if line.startswith("// * * *"):
            text = "\n".join(lines[i + 1:])
            break
    # internalField <value>; up to the first ';' outside brackets.
    m = re.search(r"\ninternalField\s", text)
    if m:
        depth, j = 0, m.end()
        while j < len(text):
            c = text[j]
            if c in "({":
                depth += 1
            elif c in ")}":
                depth -= 1
            elif c == ";" and depth == 0:
                break
            j += 1
        text = text[:m.start()] + "\ninternalField   <values>" + text[j:]
    return text


def main():
    ref, vela, files = sys.argv[1], sys.argv[2], sys.argv[3:]
    bad = 0
    for f in files:
        a, b = body(os.path.join(ref, f)), body(os.path.join(vela, f))
        if a == b:
            print("  %-40s identical" % f)
        else:
            bad += 1
            al, bl = a.split("\n"), b.split("\n")
            k = next((i for i in range(min(len(al), len(bl))) if al[i] != bl[i]), min(len(al), len(bl)))
            print("  %-40s DIFFERS at line %d:\n    OpenFOAM: %s\n    VelaCFD:  %s"
                  % (f, k + 1, al[k] if k < len(al) else "<end>", bl[k] if k < len(bl) else "<end>"))
    if bad:
        print("FAIL: %d of %d files differ" % (bad, len(files)))
        sys.exit(1)
    print("PASS: %d files" % len(files))


if __name__ == "__main__":
    main()
