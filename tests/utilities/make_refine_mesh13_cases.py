#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 refineMesh gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate; a warped four-block mesh) and a file `args` holding the refineMesh
options, each ended by a NUL. `set` also has a cellSet `keep` the gate
copies into constant/polyMesh/sets after blockMesh.

  zones   two zone generators refined in sequence, the second (inside the
          first, so its cells have split neighbours and are cut by the
          geometric looper) with its own coordinates
  zone    one box zone generator (a row of cells of the lower layer: the
          cut planes of neighbours meet no shared edge), globalCoeffs,
          geometricCut, -noOverwrite
  set     a cellSet, tilted e1, the deprecated -overwrite
  cellZone  a blockMesh block zone named by `zone`
  hex     useHexTopology with three directions (hexRef8)
  hexRef8  `hexRef8 yes` (2:1 extension, the hexRef8 level files) on a
          box zone at the front of a mesh whose front and back are a
          translational cyclic
  all     -all on the 3-D mesh
  all2d   -all on a 2-D mesh (front and back empty)

Usage: make_refine_mesh13_cases.py <out> [first box upper x]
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
    hex (0 1 4 3 9 10 13 12) (4 3 %(nz)s) simpleGrading (1.5 0.7 1)
    hex (1 2 5 4 10 11 14 13) block1 (3 3 %(nz)s) simpleGrading (1 0.7 1)
    hex (3 4 7 6 12 13 16 15) (4 2 %(nz)s) simpleGrading (1.5 1.3 1)
    hex (4 5 8 7 13 14 17 16) block3 (3 2 %(nz)s) simpleGrading (1 1.3 1)
);

boundary
(
    front { type %(fb)s;%(fbf)s faces ((0 3 4 1) (1 4 5 2) (3 6 7 4) (4 7 8 5)); }
    back { type %(fb)s;%(fbb)s faces ((9 10 13 12) (10 11 14 13) (12 13 16 15) (13 14 17 16)); }
    bottom { type wall; faces ((0 1 10 9) (1 2 11 10)); }
    top { type wall; faces ((6 15 16 7) (7 16 17 8)); }
    inlet { type patch; faces ((0 9 12 3) (3 12 15 6)); }
    outlet { type patch; faces ((2 5 14 11) (5 8 17 14)); }
);
"""

GLOBAL = """coordinates
{
    type        global;
    e1          (1 0 0);
    e2          (0 1 0);
    directions  (%s);
}
"""

DICTS = {
    "zones": GLOBAL % "e1 e2" + """
zones
{
    outer
    {
        type    box;
        box     (0.2 0.1 -1) (%(upper)s 0.45 1);
    }

    inner
    {
        type    box;
        box     (0.35 0.2 -1) (0.6 0.35 1);

        coordinates
        {
            type        global;
            e1          (1 0 0);
            e2          (0 1 0);
            directions  (e2);
        }
    }
}
""",
    "zone": """coordinates
{
    type        global;
    globalCoeffs
    {
        e1          (1 0 0);
        e2          (0 1 0);
    }
    directions  (e1);
}

geometricCut    yes;

zone
{
    type    box;
    box     (0.1 -1 -1) (%(upper)s 0.07 0.1);
}
""",
    "set": """set     keep;

coordinates
{
    type        global;
    e1          (1 0.2 0);
    e2          (0 1 0);
    directions  (e2 e1);
}
""",
    "cellZone": GLOBAL % "e3" + """
useHexTopology  yes;

zone    block3;
""",
    "hexRef8": """hexRef8         yes;

zone
{
    type    box;
    box     (0.3 0.1 -1) (%(upper)s 0.4 0.1);
}
""",
    "hex": GLOBAL % "e1 e2 e3" + """
useHexTopology  yes;

zone
{
    type    box;
    box     (0.3 0.1 -1) (%(upper)s 0.4 1);
}
""",
}

CASES = {
    "zones": [],
    "zone": ["-noOverwrite"],
    "set": ["-overwrite"],
    "cellZone": [],
    "hex": [],
    "hexRef8": [],
    "all": ["-all"],
    "all2d": ["-all"],
}


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    out = sys.argv[1]
    upper = sys.argv[2] if len(sys.argv) > 2 else "0.8"
    for name, args in CASES.items():
        d = os.path.join(out, name)
        write(os.path.join(d, "system", "controlDict"), CONTROL)
        two_d = name == "all2d"
        cyclic = name == "hexRef8"  # (front and back a translational cyclic)
        write(os.path.join(d, "system", "blockMeshDict"),
              BLOCK % {"nz": 1 if two_d else 2, "fb": "empty" if two_d else ("cyclic" if cyclic else "patch"),
                       "fbf": " neighbourPatch back;" if cyclic else "", "fbb": " neighbourPatch front;" if cyclic else ""})
        for f in ("fvSchemes", "fvSolution"):
            write(os.path.join(d, "system", f), HEADER % f)
        if name in DICTS:
            write(os.path.join(d, "system", "refineMeshDict"),
                  HEADER % "refineMeshDict" + DICTS[name] % {"upper": upper})
        if name == "set":
            cells = [c for c in range(70) if c % 3 != 1]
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
            f.write("".join(a + "\0" for a in args))


if __name__ == "__main__":
    main()
