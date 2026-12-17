#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic blockMesh cases in OpenFOAM v2412's dictionary forms.

"arcs": a quarter annulus in three blocks with arcs about an origin
(equidistant, with a radius multiplier, and an origin off the ends'
bisector that the arc's centre moves from), the three-point form, a
`grading` keyword with 1 and 3 entries, "-$var" vertices, "${{ expr }}",
#eval with "$r/sqrt(2)", and #if / #else / #endif with a default
"${FLAG:-true}". Written in binary (the points' exact bits).
"wedge": ASCII at writePrecision 6, vertices from nested #eval, a graded
wedge with arcs merged by points.
"transform": binary, two blocks whose cell counts come from #eval round(),
patch faces named by (block face) pairs and by vertices, `prescale`,
a `transform` with an origin and an axisAngle rotation, and `scale`.

Usage: make_block_mesh2412_cases.py <out> [vertex shift]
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
writeFormat     binary;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""

ARCS = HEADER % "blockMeshDict" + """scale   1;

ri      0.5;
ro      1.25;
h       0.2;
riDiag  ${{ $ri * sqrt(0.5) }};
roDiag  #eval{ $ro/sqrt(2) };

#if ${FLAG:-true}
nr      6;
#else
nr      2;
#endif

#if 0
nt      1;
#elif false
nt      2;
#else
nt      5;
#endif

vertices
(
    ($ri 0 0)               // 0
    ($ro 0 0)               // 1
    ($roDiag $roDiag 0)     // 2
    ($riDiag $riDiag 0)     // 3
    ($ri 0 $h)              // 4
    ($ro 0 $h)              // 5
    ($roDiag $roDiag $h)    // 6
    ($riDiag $riDiag $h)    // 7
    (0 $ro 0)               // 8
    (0 $ri 0)               // 9
    (0 $ro $h)              // 10
    (0 $ri $h)              // 11
    (-$riDiag $riDiag 0)    // 12
    (-$roDiag %(shift)s 0)  // 13
    (-$riDiag $riDiag $h)   // 14
    (-$roDiag $roDiag $h)   // 15
);

blocks
(
    hex (0 1 2 3 4 5 6 7) ($nr $nt 1) grading (1.5 2 1)
    hex (3 2 8 9 7 6 10 11) ($nr $nt 1) grading (1.5)
    hex (9 8 13 12 11 10 15 14) ($nr $nt 1) simpleGrading (1.5 0.7 1)
);

edges
(
    arc 0 3 origin (0 0 0)
    arc 4 7 origin (0 0 $h)
    arc 1 2 origin 1.1 (0 0 0)
    arc 5 6 origin 1.1 (0 0 $h)
    arc 3 9 origin (0.02 -0.01 0)
    arc 7 11 origin (0.02 -0.01 $h)
    arc 2 8 (0.4783542904563622 1.1548494156391084 0)
    arc 6 10 (0.4783542904563622 1.1548494156391084 $h)
    arc 9 12 origin 1.3 (0 0 0)
    arc 11 14 origin 1.3 (0 0 $h)
    arc 8 13 origin (0 0 0)
    arc 10 15 origin (0 0 $h)
);

boundary
(
    walls
    {
        type wall;
        faces
        (
            (0 4 7 3)
            (3 7 11 9)
            (9 11 14 12)
            (1 2 6 5)
            (2 8 10 6)
            (8 13 15 10)
        );
    }
    ends
    {
        type patch;
        faces
        (
            (0 1 5 4)
            (12 14 15 13)
        );
    }
);
"""

# ASCII at writePrecision 6: v2412 writes the points with at least 10
# digits, and expands $y into a later #eval with 16.
WEDGE = HEADER % "blockMeshDict" + """scale   1;
halfAngle 45.0;
radius  0.5;
y               #eval{ $radius*sin(degToRad($halfAngle)) };
z               #eval{ $radius*cos(degToRad($halfAngle)) };
minY            #eval{ -1*$y };

vertices
(
    (0 0 0)
    (2 0 0)
    (2 0 0)
    (0 0 0)
    (0 $minY $z)
    (2 $minY $z)
    (2 $y $z)
    (0 $y $z)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (6 3 4) simpleGrading (1 1 1.3)
);

edges
(
    arc 4 7 origin (0 0 0)
    arc 5 6 origin (2 0 0)
);

boundary
(
    walls
    {
        type wall;
        faces
        (
            (4 5 6 7)
        );
    }
);

mergeType points;
"""

TRANSFORM = HEADER % "blockMeshDict" + """prescale 2;
scale   0.001;

transform
{
    origin (10 -5 3);
    rotation axisAngle;
    axis   (1 1 1);
    angle  30;
}

len     70;
cellWidth 5;
nLen    #eval #{ round($len / $cellWidth) #};
nHigh   #eval #{ round(0.3 * $len / $cellWidth) #};

vertices
(
    (0 0 0) (70 0 0) (70 20 0) (0 20 0)
    (0 0 10) (70 0 10) (70 20 10) (0 20 10)
    (100 0 0) (100 20 0) (100 0 10) (100 20 10)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) ($nLen $nHigh 3) simpleGrading (1 1.2 1)
    hex (1 8 9 2 5 10 11 6) (5 $nHigh 3) simpleGrading (1 1.2 1)
);

edges
(
);

boundary
(
    inlet
    {
        type patch;
        faces ( (0 0) );
    }
    outlet
    {
        type patch;
        faces ( (1 1) );
    }
    lower
    {
        type wall;
        faces ( (0 2) (1 8 10 5) );
    }
);

defaultPatch
{
    type wall;
    name walls;
}
"""

CASES = {
    "arcs": (CONTROL, ARCS),
    "wedge": (CONTROL.replace("binary;", "ascii;"), WEDGE),
    "transform": (CONTROL, TRANSFORM),
}


def main():
    out = sys.argv[1]
    shift = sys.argv[2] if len(sys.argv) > 2 else "$roDiag"
    for name, (control, text) in CASES.items():
        c = os.path.join(out, name)
        os.makedirs(os.path.join(c, "system"), exist_ok=True)
        os.makedirs(os.path.join(c, "constant"), exist_ok=True)
        with open(os.path.join(c, "system", "controlDict"), "w") as f:
            f.write(control)
        with open(os.path.join(c, "system", "blockMeshDict"), "w") as f:
            f.write(text % {"shift": shift})


if __name__ == "__main__":
    main()
