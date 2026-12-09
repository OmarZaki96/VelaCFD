#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares a `vela patchSummary` log with OpenFOAM patchSummary's.

    compare_patch_summary.py <of-log> <vela-log>

The logs must be identical from "Create time" on, except for what
OpenFOAM's libraries print while it reads the case, which VelaCFD does not:
"Overriding ...Switches according to controlDict" blocks, boundary
conditions' own messages ("Turbulent DFSEM patch ...", "AMI: Creating addressing ...") and warnings other
than the missing-header and no-time ones patchSummary itself causes.
"""
import sys

OWN_WARNINGS = ("IOobject::readHeader", "timeSelector::select0")
# Lines OpenFOAM's libraries print while the case and its fields are read.
NOISE = ("Turbulent DFSEM patch ", "profiling initialized", "sigWriteNow : ", "sigStopAtWriteNow : ", "AMI: ")


def body(path):
    lines = open(path).read().split("\n")
    start = next((i for i, l in enumerate(lines) if l == "Create time"), 0)
    lines = lines[start:]
    out = []
    i = 0
    while i < len(lines):
        l = lines[i]
        if l.startswith("Overriding ") and l.endswith("according to controlDict"):
            i += 1
            while i < len(lines) and (lines[i].startswith("    ") or lines[i] == ""):
                i += 1
            continue
        if l.startswith(NOISE):
            i += 1
            continue
        if l == "--> FOAM Warning : " and not any(w in lines[i + 1] for w in OWN_WARNINGS if i + 1 < len(lines)):
            i += 1
            while i < len(lines) and lines[i].startswith("    "):
                i += 1
            continue
        out.append(l)
        i += 1
    return out


def main():
    a, b = body(sys.argv[1]), body(sys.argv[2])
    if a == b:
        print("OK")
        return 0
    for k, (x, y) in enumerate(zip(a + [""] * len(b), b + [""] * len(a))):
        if x != y:
            print(f"line {k + 1}: OpenFOAM {x!r}, VelaCFD {y!r}")
            break
    return 1


if __name__ == "__main__":
    sys.exit(main())
