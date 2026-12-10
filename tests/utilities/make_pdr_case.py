#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a small PDRsetFields case (PDRblockMeshDict, PDRsetFieldsDict,
obstacle files, empty 0/) for tests/utilities/mesh_conversion_validation.sh.

usage: make_pdr_case.py <dir> <obstacle set> [entry=value ...]

Obstacle sets: blocks (overlapping, porous and partly outside boxes, wall
beams, gratings, groups with locations, scale, disabled and too-small
entries, a second file), cylinders (x/y/z cylinders thicker and thinner
than the cells, crossing boxes), beams (diagonal beams, one turned into a
box, one turned by 90 degrees), patches (rectangular patches and louvres),
mixed (all of them). Extra arguments become PDRsetFieldsDict entries
("entry=value" -> "entry value;"); writePrecision=N sets the controlDict's."""
import os
import sys

HEAD = "FoamFile {{ version 2.0; format ascii; class dictionary; object {0}; }}\n"


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


BLOCKS = """
walls
{
    groupId 3;
    obstacles
    (
        box { point (1.1 0.6 0.2); size (0.9 2.8 1.7); }
        box { point (1.6 1.3 0.9); size (2.2 0.7 0.5); }
        box { point (1.8 1.0 0.7); size (0.6 1.4 1.0); }
        box { point (5.2 3.1 0.1); size (1.6 1.2 2.6); porosity 0.4; }
        box { point (5.9 3.4 1.0); size (1.9 0.3 0.4); porosities (0.2 0.5 0.7); }
        box { point (-1.0 4.2 0.4); size (2.3 0.9 0.6); }
        box { point (8.9 5.1 2.6); size (3.0 2.0 1.2); }
        box { point (20 20 20); size (1 1 1); }
        box { point (2 2 2); size (0.0005 0.0005 1); }
        wallbeam { point (3.3 0.2 2.0); size (3.1 0.25 0.3); }
        grating { point (0.4 5.0 1.45); size (4.0 1.6 0); slats 0.02; }
        grate { point (6.6 0.3 0.3); size (0 2.2 1.6); porosity 0.6; }
        box { point (4.05 2.05 1.55); size (0.16 0.14 0.12); }
    );
}
repeated
{
    locations ((0 0 0) (0.75 0.4 0.3) (2.5 1.1 0));
    obstacles
    (
        box { point (7.0 0.5 0.5); size (0.4 0.45 0.35); }
        grate { point (7.1 1.9 0.2); size (0.8 0 0.9); }
    );
}
skipped
{
    enabled false;
    obstacles ( box { point (1 1 1); size (2 2 2); } );
}
"""

SCALED = """
scale 0.5;
halfSize
{
    obstacles
    (
        box { point (4.2 9.8 1.4); size (2.4 1.6 3.0); }
        box { point (5.0 10.4 2.0); size (1.0 3.0 1.0); }
    );
}
"""

CYLINDERS = """
pipes
{
    groupId 7;
    obstacles
    (
        cyl { point (0.3 1.7 1.1); length 8.2; diameter 0.32; direction x; }
        cyl { point (2.4 -0.5 0.8); length 7.5; diameter 1.3; direction y; }
        cylinder { point (6.1 2.2 -0.2); length 2.9; diameter 0.11; direction z; }
        cyl { point (3.3 4.4 0.05); length 1.7; diameter 0.9; direction z; }
        cyl { point (1.25 2.1 1.35); length 4.6; diameter 0.06; direction x; }
        cyl { point (7.7 5.6 0.6); length 0.4; diameter 2.2; direction y; }
        cyl { point (9.6 0.6 1.9); length 3.0; diameter 0.5; direction x; }
    );
}
bundle
{
    locations ((0 0 0) (0 0.6 0) (0 1.2 0.15));
    obstacles
    (
        cyl { point (4.3 0.9 0.3); length 2.1; diameter 0.08; direction z; }
        cyl { point (0.6 3.0 2.3); length 5.5; diameter 0.15; direction x; }
    );
}
crossing
{
    obstacles
    (
        box { point (2.0 1.2 0.4); size (1.0 1.1 1.5); }
        box { point (5.5 1.4 0.9); size (1.2 0.8 0.6); }
        box { point (3.0 4.0 0.0); size (0.8 0.8 0.9); }
    );
}
"""

BEAMS = """
beams
{
    obstacles
    (
        diag { point (1.2 2.0 0.4); length 6.5; width (1 2); angle 30; direction x; }
        diagbeam { point (5.0 0.3 1.1); length 4.0; width (1 1); angle 45; direction y; }
        diag { point (3.1 3.3 0.2); length 2.0; width (2 1); angle 120; direction z; }
        diag { point (7.5 4.0 0.8); length 1.5; width (1 2); angle 0.4; direction z; }
        box { point (2.0 1.5 0.2); size (1.5 1.5 1.0); }
        box { point (5.3 1.0 1.0); size (0.7 1.4 0.9); }
    );
}
"""

PATCHES = """
vents
{
    obstacles
    (
        patch { name inlet; point (0 1.0 0.5); size (0 2.0 1.2); direction _x; }
        patch { name outlet; point (10 3.0 0.4); size (0 1.6 1.5); direction x; }
        patch { name roof; point (3.0 1.0 3.0); size (2.4 2.0 0); direction z; }
        louver { name panel1; point (6.0 0.5 0.6); size (0 2.0 1.6); pressure 0.15; time 0.01; }
        louvre { name panel2; point (2.0 6.0 0.3); size (2.0 0 1.0); pressure 12; type 2; }
        box { point (4.0 2.0 0.2); size (1.0 1.0 1.0); }
    );
}
"""


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    d, kind = sys.argv[1], sys.argv[2]
    extra = {}
    prec = 8
    for a in sys.argv[3:]:
        k, v = a.split("=", 1)
        if k == "writePrecision":
            prec = int(v)
        else:
            extra[k] = v
    write(f"{d}/system/controlDict", HEAD.format("controlDict") + f"""
application PDRFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1;
deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii;
writePrecision {prec}; writeCompression off; timeFormat general; timePrecision 6;
""")
    write(f"{d}/system/fvSchemes", HEAD.format("fvSchemes") + "ddtSchemes{} gradSchemes{} divSchemes{} laplacianSchemes{} interpolationSchemes{} snGradSchemes{}\n")
    write(f"{d}/system/fvSolution", HEAD.format("fvSolution") + "\n")
    write(f"{d}/system/PDRblockMeshDict", HEAD.format("PDRblockMeshDict") + """
scale 1;
x { points (0 2.5 6 10); nCells (5 6 4); ratios (1 1 2); }
y { points (0 1.5 4 7); nCells (3 5 3); ratios (0.5 1 1); }
z { points (0 1 3); nCells (3 4); ratios (1 1.5); }
defaultPatch { name defaultFaces; type wall; }
boundary
(
    outer { type patch; faces (0 1 2 3 5); }
    mergingFaces { type wall; faces (); }
    blockedFaces { type wall; faces (); }
    wallFaces { type wall; faces (4); }
);
""")
    sets = {"blocks": [BLOCKS], "cylinders": [CYLINDERS], "beams": [BEAMS], "patches": [PATCHES],
            "mixed": [BLOCKS, CYLINDERS, BEAMS, PATCHES]}[kind]
    names = []
    for i, body in enumerate(sets):
        names.append(f"obstacles{i}")
        write(f"{d}/geometry/obstacles{i}", HEAD.format("obstaclesDict") + body)
    if kind in ("blocks", "mixed"):
        names.append("scaled")
        write(f"{d}/geometry/scaled", HEAD.format("obstaclesDict") + SCALED)
    entries = {"obsFileDir": '"<case>/geometry"', "obsFileNames": "(" + " ".join(names) + ")"}
    entries.update(extra)
    write(f"{d}/system/PDRsetFieldsDict", HEAD.format("PDRsetFieldsDict") +
          "".join(f"{k} {v};\n" for k, v in entries.items()))
    os.makedirs(f"{d}/0", exist_ok=True)


main()
