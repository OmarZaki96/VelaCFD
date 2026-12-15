#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn a bubble-column case's side walls into a cyclic pair.

Usage: euler_cyclic_variant.py [--symmetry] <case-dir>

The bubbleColumn tutorials (twoPhaseEulerFoam, reactingTwoPhaseEulerFoam,
reactingMultiphaseEulerFoam, multiphaseEulerFoam; laminar and RAS) mesh one
block with the patches inlet (bottom), outlet (top) and walls (both sides).
This rewrites system/blockMeshDict so that the two side faces become the
cyclic patches left and right, and every "walls" entry of the 0/ fields
becomes a cyclic entry for both. Run blockMesh again afterwards; the cell
order does not change, so fields written by setFields stay valid.

With --symmetry the left side becomes the symmetryPlane patch "left"
instead and the right side stays the wall patch "walls"; every field gets a
symmetryPlane entry for left.
"""

import os
import re
import sys


def main():
    args = sys.argv[1:]
    symmetry = args[:1] == ["--symmetry"]
    if symmetry:
        args = args[1:]
    if len(args) != 1:
        sys.exit(__doc__)
    case = args[0]
    bm = os.path.join(case, "system", "blockMeshDict")
    with open(bm) as f:
        s = f.read()
    # The tutorial block's vertices 0..7: bottom (1 5 4 0), top (3 7 6 2),
    # sides (0 4 7 3) and (2 6 5 1).
    boundary = (
        "\nboundary\n(\n"
        "    inlet { type patch; faces ((1 5 4 0)); }\n"
        "    outlet { type patch; faces ((3 7 6 2)); }\n"
        "    left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }\n"
        "    right { type cyclic; neighbourPatch left; faces ((2 6 5 1)); }\n"
        ");"
    )
    if symmetry:
        boundary = (
            "\nboundary\n(\n"
            "    inlet { type patch; faces ((1 5 4 0)); }\n"
            "    outlet { type patch; faces ((3 7 6 2)); }\n"
            "    left { type symmetryPlane; faces ((0 4 7 3)); }\n"
            "    walls { type wall; faces ((2 6 5 1)); }\n"
            ");"
        )
    t = re.sub(r"\n(patches|boundary)\s*\(.*?\n\);", lambda m: boundary, s, count=1, flags=re.S)
    if t == s or "(1 5 4 0)" not in s:
        sys.exit(bm + ": not the bubbleColumn block (patches inlet/outlet/walls)")
    with open(bm, "w") as f:
        f.write(t)
    changed = 0
    zero = os.path.join(case, "0")
    for name in sorted(os.listdir(zero)):
        p = os.path.join(zero, name)
        if not os.path.isfile(p):
            continue
        with open(p) as f:
            s = f.read()
        if symmetry:
            t = re.sub(r"\n(\s*)walls(\s*\{)", r"\n\1left { type symmetryPlane; }\n\1walls\2", s, count=1)
        else:
            t = re.sub(r"\n(\s*)walls\s*\{[^}]*\}", r'\n\1"(left|right)" { type cyclic; }', s)
        if t != s:
            changed += 1
            with open(p, "w") as f:
                f.write(t)
    if changed == 0:
        sys.exit(zero + ": no field has a walls entry")


if __name__ == "__main__":
    main()
