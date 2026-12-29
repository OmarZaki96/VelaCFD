#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic topoSet case in OpenFOAM v2412's forms: two disconnected
blocks crossing the plane z = 0.13, and a topoSetDict with planeToFaceZone
(all faces, the closest region, a subtract that re-orients the faces it
keeps) and setAndNormalToFaceZone. "sources": one graded block with
named patches and a topoSetDict using most cell, face, point and zone
sources and actions, for v2412's wording of every message. "more": the
same block with inlet/outlet cyclic and writePrecision 12, for haloToCell,
the sphere/cylinder face and point sources, shapeToCell,
targetVolumeToCell, faceZoneToCell, regionToFace, cellToFaceZone,
searchableSurfaceToCell (box, sphere, cylinder),
cellToFace outside, a cell source on a faceSet and a missing patch.

Usage: make_topo_set2412_cases.py <out> [z of the planes]
"""
import os
import sys

HEADER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      %s;
}

"""

CONTROL = HEADER % "controlDict" + """application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""

BLOCKS = HEADER % "blockMeshDict" + """scale   1;

vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 1) (1 0 1) (1 1 1) (0 1 1)
    (2 0 0) (3.5 0 0) (3.5 1 0) (2 1 0)
    (2 0 1) (3.5 0 1) (3.5 1 1) (2 1 1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (3 2 5) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (4 3 5) simpleGrading (1 1 1.5)
);

edges
(
);

boundary
(
);
"""

TOPOSET = HEADER % "topoSetDict" + """actions
(
    {
        name    all;
        type    faceZoneSet;
        action  new;
        source  planeToFaceZone;
        point   (0 0 %(z)s);
        normal  (0 0 1);
    }
    {
        name    near;
        type    faceZoneSet;
        action  new;
        source  planeToFaceZone;
        point   (3 0.5 %(z)s);
        normal  (0 0 1);
        option  closest;
    }
    {
        name    all;
        type    faceZoneSet;
        action  subtract;
        source  planeToFaceZone;
        point   (0.4 0.5 %(z)s);
        normal  (0 0 -1);
        option  closest;
    }
    {
        name    lid;
        type    faceSet;
        action  new;
        source  boxToFace;
        box     (-1 -1 0.9) (5 5 1.1);
    }
    {
        name    lidZone;
        type    faceZoneSet;
        action  new;
        source  setAndNormalToFaceZone;
        faceSet lid;
        normal  (0.2 0 -1);
    }
);
"""


SOURCES_MESH = HEADER % "blockMeshDict" + """scale   1;

vertices
(
    (0 0 0) (2 0 0) (2 1 0) (0 1 0)
    (0 0 0.5) (2 0 0.5) (2 1 0.5) (0 1 0.5)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (16 8 4) simpleGrading (1.2 0.9 1)
);

boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
"""

SOURCES = HEADER % "topoSetDict" + """actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0 0 0) (%(x)s 0.5 1); }
    { name c1; type cellSet; action add; source sphereToCell; origin (1.5 0.5 0.25); radius 0.3; innerRadius 0.1; }
    { name c1; type cellSet; action subtract; source cylinderToCell; p1 (0.5 0 -1); p2 (0.5 0 1); radius 0.2; }
    { name c2; type cellSet; action new; source cylinderToCell; point1 (1 0.5 -1); point2 (1 0.5 1); radius 0.4; innerRadius 0.2; }
    { name c3; type cellSet; action new; source cellToCell; set c1; }
    { name c3; type cellSet; action subtract; source cellToCell; set c2; }
    { name c3; type cellSet; action invert; }
    { name f1; type faceSet; action new; source patchToFace; patch inlet; }
    { name f1; type faceSet; action add; source patchToFace; patches (outlet); }
    { name f2; type faceSet; action new; source cellToFace; set c1; option all; }
    { name f3; type faceSet; action new; source cellToFace; set c1; option both; }
    { name f4; type faceSet; action new; source faceToFace; set f2; }
    { name f4; type faceSet; action subtract; source faceToFace; set f3; }
    { name f5; type faceSet; action new; source boundaryToFace; }
    { name f6; type faceSet; action new; source normalToFace; normal (1 0 0); cos 0.1; }
    { name f7; type faceSet; action new; source labelToFace; value (1 2 3 400); }
    { name f8; type faceSet; action new; source boxToFace; box (0 0 0) (0.6 1 1); }
    { name p1; type pointSet; action new; source cellToPoint; set c1; option all; }
    { name p2; type pointSet; action new; source faceToPoint; set f1; option all; }
    { name p3; type pointSet; action new; source boxToPoint; box (0 0 0) (0.5 0.5 1); }
    { name p3; type pointSet; action subtract; source pointToPoint; set p2; }
    { name c4; type cellSet; action new; source pointToCell; set p3; option any; }
    { name c5; type cellSet; action new; source faceToCell; set f1; option owner; }
    { name c5; type cellSet; action subtract; source faceToCell; set f8; option any; }
    { name c6; type cellSet; action new; source patchToCell; patch outlet; }
    { name c6; type cellSet; action add; source boundaryToCell; }
    { name c7; type cellSet; action new; source labelToCell; value (0 5 17); }
    { name c7; type cellSet; action add; source nearestToCell; points ((1 0.5 0.25) (0.1 0.1 0.1)); }
    { name c7; type cellSet; action add; source rotatedBoxToCell; origin (1 0 0); i (0.3 0.1 0); j (-0.1 0.3 0); k (0 0 1); }
    { name c8; type cellSet; action new; source nbrToCell; neighbours 4; }
    { name z1; type cellZoneSet; action new; source setToCellZone; set c1; }
    { name z1; type cellZoneSet; action subtract; source setToCellZone; set c2; }
    { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet f8; }
    { name fz2; type faceZoneSet; action new; source setsToFaceZone; faceSet f1; cellSet c5; }
    { name fz3; type faceZoneSet; action new; source setsToFaceZone; faceSet f1; cellSet c5; flip true; }
    { name fz4; type faceZoneSet; action new; source faceZoneToFaceZone; zone fz2; }
    { name pz; type pointZoneSet; action new; source setToPointZone; set p2; }
    { name c9; type cellSet; action new; source zoneToCell; zone z1; }
    { name f9; type faceSet; action new; source zoneToFace; zone fz; }
    { name p4; type pointSet; action new; source zoneToPoint; zone pz; }
    { name p4; type pointSet; action add; source nearestToPoint; points ((0.1 0 0) (2 1 0.5)); }
    { name p4; type pointSet; action add; source labelToPoint; value (1 2 3); }
    { name f10; type faceSet; action new; source pointToFace; set p1; option all; }
    { name f11; type faceSet; action new; source pointToFace; set p1; option edge; }
    { name c10; type cellSet; action new; source regionToCell; set c3; insidePoints ((1.9 0.9 0.3)); }
    { name c11; type cellSet; action new; source boxToCell; box (0 0 0) (1 1 1); }
    { name c11; type cellSet; action subset; source boxToCell; box (0.5 0 0) (2 1 1); }
    { name z2; type cellZoneSet; action new; source setToCellZone; set c4; }
    { name z2; type cellZoneSet; action remove; }
    { name c2; type cellSet; action remove; }
);
"""


MORE_MESH = SOURCES_MESH.replace("inlet { type patch; faces ((0 4 7 3)); }",
                                 "inlet { type cyclic; neighbourPatch outlet; faces ((0 4 7 3)); }").replace(
    "outlet { type patch; faces ((1 2 6 5)); }", "outlet { type cyclic; neighbourPatch inlet; faces ((1 2 6 5)); }")

MORE = HEADER % "topoSetDict" + """actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0 0 0) (%(x)s 0.5 1); }
    { name c1; type cellSet; action add; source haloToCell; steps 2; }
    { name c2; type cellSet; action new; source boxToCell; box (-1 0 0) (0.3 1 1); }
    { name c2; type cellSet; action subtract; source haloToCell; steps 1; }
    { name c3; type cellSet; action new; source haloToCell; }
    { name f1; type faceSet; action new; source cellToFace; set c1; option outside; }
    { name f2; type faceSet; action new; source cellToFace; set c2; option both; }
    { name f3; type faceSet; action new; source sphereToFace; origin (1 0.5 0.25); radius 0.4; innerRadius 0.1; }
    { name f4; type faceSet; action new; source cylinderToFace; point1 (0 0.5 0.25); point2 (2 0.5 0.25); radius 0.2; }
    { name p1; type pointSet; action new; source sphereToPoint; centre (1 0.5 0.25); radius 0.3; }
    { name p2; type pointSet; action new; source cylinderToPoint; point1 (1 0 0.25); point2 (1 1 0.25); radius 0.4; innerRadius 0.15; }
    { name c4; type cellSet; action new; source shapeToCell; shape hex; }
    { name c4; type cellSet; action subtract; source shapeToCell; shape hex; }
    { name c5; type cellSet; action new; source targetVolumeToCell; volume 0.3; normal (1 0.2 0); }
    { name c6; type cellSet; action new; source targetVolumeToCell; volume 0.1; normal (0 1 0); set c1; }
    { name fz1; type faceZoneSet; action new; source cellToFaceZone; set c1; flip true; }
    { name fz2; type faceZoneSet; action new; source cellToFaceZone; sets (c2 c5); }
    { name c7; type cellSet; action new; source faceZoneToCell; option front; zone fz1; }
    { name c8; type cellSet; action new; source faceZoneToCell; option back; zones (fz1 fz2); }
    { name c9; type cellSet; action new; source faceZoneToCell; option both; zone fz2; }
    { name f5; type faceSet; action new; source regionToFace; set f1; nearPoint (0 0 0); }
    { name f6; type faceSet; action new; source boundaryToFace; }
    { name f6; type faceSet; action subtract; source regionToFace; set f1; nearPoint (2 1 0.5); }
    { name f7; type faceSet; action new; source faceToCell; set f1; option owner; }
    { name f8; type faceSet; action new; source patchToFace; patches (walls missing); }
    { name f9; type faceSet; action new; source patchToFace; patch nothere; }
    { name c10; type cellSet; action new; source regionToCell; set c1; insidePoints ((0.07 0.07 0.07)); }
    { name c11; type cellSet; action new; source regionToCell; set c2; insidePoints ((1.93 0.93 0.43)); }
    { name c12; type cellSet; action new; source searchableSurfaceToCell; surfaceType cylinder; point1 (0 0.5 0.25); point2 (1 0.5 0.25); radius 0.3; }
    { name c13; type cellSet; action new; source searchableSurfaceToCell; surfaceType searchableSphere; centre (1 0.5 0.25); radius 0.35; }
    { name c14; type cellSet; action new; source searchableSurfaceToCell; surface box; min (0.5 0 0); max (1.5 0.5 0.5); }
    { name c14; type cellSet; action subtract; source searchableSurfaceToCell; surfaceType sphere; surfaceName holes; origin (1 0.25 0.25); radius 0.2; }
);
"""


def main():
    out = sys.argv[1]
    z = sys.argv[2] if len(sys.argv) > 2 else "0.13"
    c = os.path.join(out, "planes")
    os.makedirs(os.path.join(c, "system"), exist_ok=True)
    os.makedirs(os.path.join(c, "constant"), exist_ok=True)
    for name, text in (("controlDict", CONTROL), ("blockMeshDict", BLOCKS), ("topoSetDict", TOPOSET % {"z": z})):
        with open(os.path.join(c, "system", name), "w") as f:
            f.write(text)
    c = os.path.join(out, "sources")
    os.makedirs(os.path.join(c, "system"), exist_ok=True)
    os.makedirs(os.path.join(c, "constant"), exist_ok=True)
    x = "0.8" if len(sys.argv) <= 2 else "0.9"
    for name, text in (("controlDict", CONTROL), ("blockMeshDict", SOURCES_MESH), ("topoSetDict", SOURCES % {"x": x})):
        with open(os.path.join(c, "system", name), "w") as f:
            f.write(text)
    c = os.path.join(out, "more")
    os.makedirs(os.path.join(c, "system"), exist_ok=True)
    os.makedirs(os.path.join(c, "constant"), exist_ok=True)
    for name, text in (
        ("controlDict", CONTROL.replace("writePrecision  6;", "writePrecision  12;")),
        ("blockMeshDict", MORE_MESH),
        ("topoSetDict", MORE % {"x": x}),
    ):
        with open(os.path.join(c, "system", name), "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
