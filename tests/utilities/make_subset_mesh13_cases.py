#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 subsetMesh gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate), a file `args` holding the subsetMesh options, each ended by a NUL,
and for `set` a cellSet `keep` the gate copies into constant/polyMesh/sets
after blockMesh:

  dict   system/subsetMeshDict: a box zone generator selecting outside,
         the exposed faces added to the patch the dictionary names
  zone   -cellZone of a blockMesh block zone, -overwrite (deprecated)
  set    -cellSet, -patch, -noOverwrite (written to the next time)

All with -noFields.

Usage: make_subset_mesh13_cases.py <out> [box upper x]
"""
import os
import sys

CONTROL = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}

application     foamRun;
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          0.5;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""

HEADER = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}

"""

BLOCK = HEADER % "blockMeshDict" + """vertices
(
    (0 0 0) (0.6 0 0) (1 0 0)
    (0 0.25 0) (0.55 0.27 0) (1 0.24 0)
    (0 0.5 0) (0.62 0.5 0) (1.05 0.53 0)
    (0 0 0.3) (0.6 0 0.3) (1 0 0.3)
    (0 0.25 0.3) (0.55 0.27 0.3) (1 0.24 0.3)
    (0 0.5 0.3) (0.62 0.5 0.3) (1.05 0.53 0.3)
);

blocks
(
    hex (0 1 4 3 9 10 13 12) (4 3 2) simpleGrading (1.5 0.7 1)
    hex (1 2 5 4 10 11 14 13) block1 (3 3 2) simpleGrading (1 0.7 1)
    hex (3 4 7 6 12 13 16 15) (4 2 2) simpleGrading (1.5 1.3 1)
    hex (4 5 8 7 13 14 17 16) block3 (3 2 2) simpleGrading (1 1.3 1)
);

boundary
(
    front { type patch; faces ((0 3 4 1) (1 4 5 2) (3 6 7 4) (4 7 8 5)); }
    back { type patch; faces ((9 10 13 12) (10 11 14 13) (12 13 16 15) (13 14 17 16)); }
    bottom { type wall; faces ((0 1 10 9) (1 2 11 10)); }
    top { type wall; faces ((6 15 16 7) (7 16 17 8)); }
    inlet { type patch; inGroups (ends); faces ((0 9 12 3) (3 12 15 6)); }
    outlet { type patch; inGroups (ends); faces ((2 5 14 11) (5 8 17 14)); }
);
"""

SUBSET = HEADER % "subsetMeshDict" + """zone
{
    type        box;
    select      outside;
    box         (0.3 0.1 -1) (%s 0.4 1);
}

patch   top;
"""

CASES = {
    "dict": [],
    "zone": ["-cellZone", "block3", "-overwrite"],
    "set": ["-cellSet", "keep", "-patch", "inlet", "-noOverwrite"],
}


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    out = sys.argv[1]
    upper = sys.argv[2] if len(sys.argv) > 2 else "0.7"
    for name, args in CASES.items():
        d = os.path.join(out, name)
        write(os.path.join(d, "system", "controlDict"), CONTROL)
        write(os.path.join(d, "system", "blockMeshDict"), BLOCK)
        for f in ("fvSchemes", "fvSolution"):
            write(os.path.join(d, "system", f), HEADER % f)
        if name == "dict":
            write(os.path.join(d, "system", "subsetMeshDict"), SUBSET % upper)
        if name == "set":
            cells = [c for c in range(66) if c % 3 != 1]
            write(os.path.join(d, "keep"), """FoamFile
{
    format      ascii;
    class       cellSet;
    location    "constant/polyMesh/sets";
    object      keep;
}

%d
(
%s
)
""" % (len(cells), "\n".join(str(c) for c in cells)))
        with open(os.path.join(d, "args"), "w") as f:
            f.write("".join(a + "\0" for a in args + ["-noFields"]))


if __name__ == "__main__":
    main()
