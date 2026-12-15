#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the standard output of a VelaCFD thermophysical utility with
# OpenFOAM's: compare_thermo_logs.py <vela.out> <openfoam.out>
# OpenFOAM's banner (up to the "// * * *" line), "Create time" and its
# dictionary reader's warnings about unbalanced ')' in thermoData specie
# names are dropped, then the non-blank lines must be identical. Exit code
# 0 when they are.
import sys


def lines(path, openfoam):
    text = open(path).read().splitlines()
    if openfoam:
        for k, l in enumerate(text):
            if l.startswith("// * * *"):
                text = text[k + 1:]
                break
    out, skip = [], 0
    for l in text:
        if l.startswith("--> FOAM Warning") and openfoam:
            skip = 7  # 4 location lines, blank, the word, blank
            continue
        if skip:
            skip -= 1
            continue
        if l.strip() and l != "Create time":
            out.append(l)
    return out


a, b = lines(sys.argv[1], False), lines(sys.argv[2], True)
if a == b:
    print(f"  {len(a)} lines identical")
    sys.exit(0)
for k, (x, y) in enumerate(zip(a, b)):
    if x != y:
        print(f"  line {k + 1} differs:\n    vela:     {x}\n    OpenFOAM: {y}")
        break
else:
    print(f"  line counts differ: {len(a)} vs {len(b)}")
sys.exit(1)
