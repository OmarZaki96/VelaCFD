#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 extrudeToRegionMesh gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate), an optional createZonesDict (run next) and a file `args` holding the
extrudeToRegionMesh options, each ended by a NUL:

  film      patch `top` extruded into the domain (intrude) as region film,
            two graded layers, the film tutorials' patch names and types
            (generic filmWall/mappedFilmSurface), adaptMesh no
  baffle    an internal plane faceZone, three layers with firstCellThickness,
            adaptMesh yes (mapped/mappedExtruded baffles, zone remapped)
  wall      patch `bottom`, default coupling names, adaptMesh yes, the old
            word + linearDirectionCoeffs model form, -noOverwrite
  oneD      the plane faceZone as 1-D columns (oneDEmptyPatch sides),
            -dict naming a file under system/

Usage: make_extrude_to_region_mesh13_cases.py <out> [film thickness]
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

ZONES = HEADER % "createZonesDict" + """baffle
{
    type        plane;
    point       (0.3 0 0);
    normal      (1 0 0);
}
"""

FILM = HEADER % "extrudeToRegionMeshDict" + """region          film;

patches         (top);

extrudeModel
{
    type            linearNormal;
    nLayers         2;
    expansionRatio  1.2;
    thickness       %s;
}

intrude         yes;

adaptMesh       no;

patchTypes      (mappedExtrudedWall);
patchNames      (film);

regionPatchTypes   (filmWall);
regionPatchNames   (wall);

regionOppositePatchTypes    (mappedFilmSurface);
regionOppositePatchNames    (surface);
"""

BAFFLE = HEADER % "extrudeToRegionMeshDict" + """region          solid;

faceZones       (baffle);

extrudeModel
{
    type            linearNormal;
    nLayers         3;
    expansionRatio  0.8;
    thickness       0.04;
    firstCellThickness 0.01;
}

adaptMesh       yes;
"""

WALL = HEADER % "extrudeToRegionMeshDict" + """region          shell;

patches         (bottom);

extrudeModel    linearDirection;

linearDirectionCoeffs
{
    nLayers         2;
    expansionRatio  1;
    direction       (0.1 -1 0.2);
    thickness       0.05;
}

adaptMesh       yes;
"""

ONED = HEADER % "extrudeToRegionMeshDict.oneD" + """region          plate;

faceZones       (baffle);

oneD            yes;
oneDPolyPatchType empty;

extrudeModel
{
    type            linearNormal;
    nLayers         1;
    expansionRatio  1;
    thickness       0.02;
}

adaptMesh       no;
"""

CASES = {
    "film": ([], "FILM"),
    "baffle": ([], "BAFFLE"),
    "wall": (["-noOverwrite"], "WALL"),
    "oneD": (["-dict", "system/extrudeToRegionMeshDict.oneD"], "ONED"),
}


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    out = sys.argv[1]
    thickness = sys.argv[2] if len(sys.argv) > 2 else "0.02"
    for name, (args, which) in CASES.items():
        d = os.path.join(out, name)
        write(os.path.join(d, "system", "controlDict"), CONTROL)
        write(os.path.join(d, "system", "blockMeshDict"), BLOCK)
        for f in ("fvSchemes", "fvSolution"):
            write(os.path.join(d, "system", f), HEADER % f)
        if name in ("baffle", "oneD"):
            write(os.path.join(d, "system", "createZonesDict"), ZONES)
        text = {"FILM": FILM % thickness, "BAFFLE": BAFFLE, "WALL": WALL, "ONED": ONED}[which]
        dictName = "extrudeToRegionMeshDict.oneD" if name == "oneD" else "extrudeToRegionMeshDict"
        write(os.path.join(d, "system", dictName), text)
        with open(os.path.join(d, "args"), "w") as f:
            f.write("".join(a + "\0" for a in args))


if __name__ == "__main__":
    main()
