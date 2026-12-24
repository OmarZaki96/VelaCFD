#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn one patch of a prepared case into a symmetry patch, in place.

Usage: make_symmetry_patch.py <case> <patch>

The patch becomes `type symmetry` in constant/polyMesh/boundary, and every
field in 0/ (and in files under 0/ that fields include) gets
`<patch> { type symmetry; }`: an existing entry with exactly that name is
replaced, otherwise the entry is added first in boundaryField. Gates use it
to make variants of tutorial cases with a symmetry wall.
"""
import os
import re
import sys


def main():
    case, patch = sys.argv[1], sys.argv[2]
    bp = os.path.join(case, "constant", "polyMesh", "boundary")
    with open(bp) as f:
        b = f.read()
    b, n = re.subn(r"(\b" + re.escape(patch) + r"\s*\{\s*)type\s+\w+;\s*(inGroups\s+[^;]*;)?\s*(physicalType\s+\w+;)?",
                   r"\1type symmetry; inGroups 1(symmetry);", b)
    if n != 1:
        sys.exit(f"{bp}: patch {patch} not found")
    with open(bp, "w") as f:
        f.write(b)
    entry = re.compile(r"(?<![\w\"|(])" + re.escape(patch) + r"\s*\{[^{}]*\}")
    for root, _, files in os.walk(os.path.join(case, "0")):
        for name in files:
            p = os.path.join(root, name)
            with open(p, errors="surrogateescape") as f:
                t = f.read()
            t2, n = entry.subn(patch + " { type symmetry; }", t)
            if n == 0 and "boundaryField" in t:
                t2 = re.sub(r"(boundaryField\s*\{)", r"\1\n    " + patch + " { type symmetry; }", t, count=1)
            if t2 != t:
                with open(p, "w", errors="surrogateescape") as f:
                    f.write(t2)


if __name__ == "__main__":
    main()
