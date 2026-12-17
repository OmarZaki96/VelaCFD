#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic topoSet case in OpenFOAM v2412's forms: two disconnected
blocks crossing the plane z = 0.13, and a topoSetDict with planeToFaceZone
(all faces, the closest region, a subtract that re-orients the faces it
keeps) and setAndNormalToFaceZone.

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


def main():
    out = sys.argv[1]
    z = sys.argv[2] if len(sys.argv) > 2 else "0.13"
    c = os.path.join(out, "planes")
    os.makedirs(os.path.join(c, "system"), exist_ok=True)
    os.makedirs(os.path.join(c, "constant"), exist_ok=True)
    for name, text in (("controlDict", CONTROL), ("blockMeshDict", BLOCKS), ("topoSetDict", TOPOSET % {"z": z})):
        with open(os.path.join(c, "system", name), "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
