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
"project": binary, a cube in a sphere (seven blocks) whose outer edges are
projected onto the sphere (some given against the blocks' direction, with
a graded radial direction) and whose outer faces are projected by
(block face) pairs and by vertices.
"cylinder": binary, a quarter-annulus block whose outer face and edges
are projected onto a cylinder, one edge reversed.
"merge": binary, three blocks with unequal divisions joined by two
mergePatchPairs whose patches share points (v2412 attaches them one
after the other); the merged patches and empty zones are removed.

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

PROJECT = HEADER % "blockMeshDict" + """geometry
{
    ball
    {
        type   sphere;
        origin (0 0 0);
        radius 1;
    }
}

vo   #eval{ 1/sqrt(3) };
vi   #eval{ 0.45*$vo };

vertices
(
    (-$vi -$vi -$vi) ( $vi -$vi -$vi) ( $vi  $vi -$vi) (-$vi  $vi -$vi)
    (-$vi -$vi  $vi) ( $vi -$vi  $vi) ( $vi  $vi  $vi) (-$vi  $vi  $vi)
    (-$vo -$vo -$vo) ( $vo -$vo -$vo) ( $vo  $vo -$vo) (-$vo  $vo -$vo)
    (-$vo -$vo  $vo) ( $vo -$vo  $vo) ( $vo  $vo  $vo) (-$vo  $vo  $vo)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (5 6 4) grading (1 1 1)
    hex ( 8  0  3 11 12  4  7 15) (4 6 4) grading (0.4 1 1)
    hex ( 1  9 10  2  5 13 14  6) (4 6 4) grading (2.5 1 1)
    hex ( 8  9  1  0 12 13  5  4) (5 4 4) grading (1 0.4 1)
    hex ( 3  2 10 11  7  6 14 15) (5 4 4) grading (1 2.5 1)
    hex ( 8  9 10 11  0  1  2  3) (5 6 4) grading (1 1 0.4)
    hex ( 4  5  6  7 12 13 14 15) (5 6 4) grading (1 1 2.5)
);

edges
(
    project  8  9 (ball)
    project 11 10 (ball)
    project 14 15 (ball)
    project 12 13 (ball)
    project  8 11 (ball)
    project 10  9 (ball)
    project 13 14 (ball)
    project 12 15 (ball)
    project  8 12 (ball)
    project  9 13 (ball)
    project 14 10 (ball)
    project 11 15 (ball)
    arc 0 1 origin 1.2 (0 0 0)
    arc 2 3 origin 1.2 (0 0 0)
    arc 6 7 origin 1.2 (0 0 0)
    arc 4 5 origin 1.2 (0 0 0)
);

faces
(
    project (1 0) ball
    project (2 1) ball
    project (9 13 12 8) ball
    project (3 2) ball
    project (11 10 9 8) ball
    project (6 5) ball
);

boundary
(
    walls
    {
        type wall;
        faces ( (1 0) (2 1) (3 2) (4 3) (5 4) (6 5) );
    }
);
"""

CYLINDER = HEADER % "blockMeshDict" + """geometry
{
    cyl
    {
        type   cylinder;
        point1 (0 0 -1);
        point2 (0 0 2);
        radius 1;
    }
}

c45  #eval{ sqrt(0.5) };

vertices
(
    (0.4 0 0) (1 0 0) ($c45 $c45 0) (0.3 0.3 0)
    (0.4 0 0.5) (1 0 0.5) ($c45 $c45 0.5) (0.3 0.3 0.5)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (6 7 3) grading (0.5 1 1)
);

edges
(
    project 1 2 (cyl)
    project 6 5 (cyl)
);

faces
(
    project (1 2 6 5) cyl
);

boundary
(
    outer
    {
        type wall;
        faces ( (1 2 6 5) );
    }
);
"""

# "spheroid": the "project" cube in an ellipsoid with three different
# radii (v2412's searchableSphere with a vector radius), the radius taken
# through a #eval "$[(vector) ...]" cast.
SPHEROID = (
    PROJECT.replace("radius 1;", "radius #eval{ 0.5*$[(vector) ../../rad] };")
    .replace("geometry\n{", "rad  (2.4 2 1.6);\n\ngeometry\n{", 1)
    .replace(
        """    (-$vo -$vo -$vo) ( $vo -$vo -$vo) ( $vo  $vo -$vo) (-$vo  $vo -$vo)
    (-$vo -$vo  $vo) ( $vo -$vo  $vo) ( $vo  $vo  $vo) (-$vo  $vo  $vo)""",
        """    (-$xo -$vo -$zo) ( $xo -$vo -$zo) ( $xo  $vo -$zo) (-$xo  $vo -$zo)
    (-$xo -$vo  $zo) ( $xo -$vo  $zo) ( $xo  $vo  $zo) (-$xo  $vo  $zo)""",
    )
    .replace("vi   #eval{ 0.45*$vo };", "vi   #eval{ 0.45*$vo };\nxo   #eval{ 1.2*$vo };\nzo   #eval{ 0.8*$vo };")
)

# "trisurf": the "project" cube projected onto a triangulated ball (an
# octahedron split three times, in constant/geometry, ASCII STL) by
# v2412's triSurfaceMesh, with one vertex projected too.
TRISURF = (
    PROJECT.replace(
        """        type   sphere;
        origin (0 0 0);
        radius 1;""",
        """        type   triSurfaceMesh;
        file   "ball.stl";""",
    ).replace("    (-$vo -$vo -$vo) ( $vo", "    project (-$vo -$vo -$vo) (ball) ( $vo")
)


def ball_stl():
    import math

    tris = []
    v = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    for a in (0, 1):
        for b in (2, 3):
            for c in (4, 5):
                t = [v[a], v[b], v[c]]
                # outward orientation
                n = (
                    (t[1][1] - t[0][1]) * (t[2][2] - t[0][2]) - (t[1][2] - t[0][2]) * (t[2][1] - t[0][1]),
                    (t[1][2] - t[0][2]) * (t[2][0] - t[0][0]) - (t[1][0] - t[0][0]) * (t[2][2] - t[0][2]),
                    (t[1][0] - t[0][0]) * (t[2][1] - t[0][1]) - (t[1][1] - t[0][1]) * (t[2][0] - t[0][0]),
                )
                if sum(n[k] * (t[0][k] + t[1][k] + t[2][k]) for k in range(3)) < 0:
                    t = [t[0], t[2], t[1]]
                tris.append(t)

    def unit(p):
        m = math.sqrt(sum(x * x for x in p))
        return tuple(x / m for x in p)

    for _ in range(3):
        nxt = []
        for a, b, c in tris:
            ab = unit(tuple((x + y) / 2 for x, y in zip(a, b)))
            bc = unit(tuple((x + y) / 2 for x, y in zip(b, c)))
            ca = unit(tuple((x + y) / 2 for x, y in zip(c, a)))
            nxt += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        tris = nxt
    out = ["solid ball"]
    for t in tris:
        out.append("  facet normal 0 0 0")
        out.append("    outer loop")
        for p in t:
            out.append("      vertex %.7e %.7e %.7e" % p)
        out.append("    endloop")
        out.append("  endfacet")
    out.append("endsolid ball")
    return "\n".join(out) + "\n"


MERGE = HEADER % "blockMeshDict" + """scale 0.01;

vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.5) (1 0 0.5) (1 1 0.5) (0 1 0.5)
    (1 0 0) (2.2 0 0) (2.2 1 0) (1 1 0) (1 0 0.5) (2.2 0 0.5) (2.2 1 0.5) (1 1 0.5)
    (0 1 0) (2.2 1 0) (2.2 1.4 0) (0 1.4 0) (0 1 0.5) (2.2 1 0.5) (2.2 1.4 0.5) (0 1.4 0.5)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) left (5 4 2) simpleGrading (1 1.3 1)
    hex (8 9 10 11 12 13 14 15) right (6 3 2) simpleGrading (0.8 1 1)
    hex (16 17 18 19 20 21 22 23) top (7 2 2) simpleGrading (1 1 1)
);

boundary
(
    leftSide { type patch; faces ((1 2 6 5)); }
    rightSide { type patch; faces ((8 12 15 11)); }
    lower { type wall; faces ((2 3 7 6) (10 11 15 14)); }
    upper { type wall; faces ((16 20 21 17)); }
    walls
    {
        type wall;
        faces
        (
            (0 4 7 3) (0 1 5 4) (0 3 2 1) (4 5 6 7)
            (9 10 14 13) (8 9 13 12) (8 11 10 9) (12 13 14 15)
            (16 19 23 20) (17 21 22 18) (19 18 22 23) (16 17 18 19) (20 23 22 21)
        );
    }
);

mergePatchPairs
(
    (leftSide rightSide)
    (lower upper)
);
"""

# An extruded circle about a curved centre line (written gzipped only, as
# the tutorials copy it), projected vertices, edges (projectCurve) and
# faces, with a vector prescale and a rotation applied to the final points.
PIPE = HEADER % "blockMeshDict" + """
prescale (1.25 1 1);
transform { origin (0 0 0); rotation axisAngle; axis (1 0 0); angle 30; }

geometry
{
    tube { type extrudedCircle; file "centre.vtk"; radius 0.5; }
    inletPlane { type plate; origin (-4 -50 -50); span (0 100 100); }
    outletPlane { type plate; origin (-1.5 -50 -50); span (0 100 100); }
}

vertices
(
    project (-4 0 -0.5) (tube inletPlane)
    project (-4 1 -0.5) (tube inletPlane)
    project (-4 1 0.5) (tube inletPlane)
    project (-4 0 0.5) (tube inletPlane)
    project (-1.5 0 -0.5) (tube outletPlane)
    project (-1.5 1 -0.5) (tube outletPlane)
    project (-1.5 1 0.5) (tube outletPlane)
    project (-1.5 0 0.5) (tube outletPlane)
);

blocks ( hex (0 4 5 1 3 7 6 2) (12 6 6) simpleGrading (1 1 1) );

edges
(
    project 0 1 (tube inletPlane)
    project 1 2 (tube inletPlane)
    project 2 3 (tube inletPlane)
    project 3 0 (tube inletPlane)
    project 4 5 (tube outletPlane)
    project 5 6 (tube outletPlane)
    project 6 7 (tube outletPlane)
    project 7 4 (tube outletPlane)
    projectCurve 0 4 (tube)
    projectCurve 1 5 (tube)
    projectCurve 2 6 (tube)
    projectCurve 3 7 (tube)
);

faces
(
    project (0 4 7 3) tube
    project (1 2 6 5) tube
    project (0 1 5 4) tube
    project (3 7 6 2) tube
);

boundary
(
    inlet { type patch; faces ((0 3 2 1)); }
    outlet { type patch; faces ((4 5 6 7)); }
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
"""


def centre_vtk(shift):
    import math
    n = 21
    pts = []
    for i in range(n):
        x = -5.0 + 4.0 * i / (n - 1)
        pts.append((x, 0.4 + 0.1 * math.sin(1.3 * x), 0.35 * math.sin(0.9 * x + 0.4)))
    s = "# vtk DataFile Version 4.0\nvtk output\nASCII\nDATASET POLYDATA\nPOINTS %d double\n" % n
    s += "\n".join("%.6g %.6g %.6g" % p for p in pts) + "\n"
    s += "LINES 1 %d\n%d %s\n" % (n + 1, n, " ".join(str(i) for i in range(n)))
    return s



COUPLE = HEADER % "blockMeshDict" + """scale 1;

vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (0 -1 0) (1 -1 0) (1 0 0) (0 0 0) (0 -1 0.1) (1 -1 0.1) (1 0 0.1) (0 0 0.1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (5 4 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (3 2 1) simpleGrading (1 1 1)
);

boundary
(
    upperBottom
    {
        type            cyclicAMI;
        inGroups        (pair);
        coupleGroup     pair;
        faces           ((0 4 5 1));
    }
    walls
    {
        type wall;
        faces           ((3 7 6 2) (0 3 7 4) (1 5 6 2) (8 11 15 12) (9 13 14 10) (8 9 13 12));
    }
    lowerTop
    {
        type            cyclicAMI;
        inGroups        (pair);
        coupleGroup     pair;
        faces           ((11 15 14 10));
    }
    frontAndBack
    {
        type empty;
        faces           ((0 1 2 3) (4 5 6 7) (8 9 10 11) (12 13 14 15));
    }
);
"""


PERIODIC = HEADER % "blockMeshDict" + """scale 1;

vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (1 -0.3 0) (2 -0.3 0) (2 0.7 0) (1 0.7 0) (1 -0.3 0.1) (2 -0.3 0.1) (2 0.7 0.1) (1 0.7 0.1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (4 5 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (3 7 1) simpleGrading (1 1 1)
);

boundary
(
    ami1
    {
        type            cyclicPeriodicAMI;
        inGroups        (cyclicAMI);
        neighbourPatch  ami2;
        periodicPatch   right1;
        nTransforms     1;
        maxIter         20;
        faces           ((1 2 6 5));
    }
    ami2
    {
        type            cyclicPeriodicAMI;
        inGroups        (cyclicAMI);
        neighbourPatch  ami1;
        periodicPatch   right1;
        nSectors        0;
        faces           ((8 12 15 11));
    }
    right1
    {
        type            cyclic;
        neighbourPatch  right2;
        transform       translational;
        separationVector (0 1 0);
        faces           ((8 9 13 12));
    }
    right2
    {
        type            cyclic;
        neighbourPatch  right1;
        transform       translational;
        separationVector (0 -1 0);
        faces           ((11 15 14 10));
    }
    walls
    {
        type wall;
        faces           ((0 4 7 3) (0 1 5 4) (3 7 6 2) (9 10 14 13));
    }
    frontAndBack
    {
        type empty;
        faces           ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15));
    }
);
"""


ACMI = HEADER % "blockMeshDict" + """scale 1;

vertices
(
    (0 0.3 0) (1 0.3 0) (1 0.7 0) (0 0.7 0) (0 0.3 0.1) (1 0.3 0.1) (1 0.7 0.1) (0 0.7 0.1)
    (1 0 0) (3 0 0) (3 1 0) (1 1 0) (1 0 0.1) (3 0 0.1) (3 1 0.1) (1 1 0.1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) inlet (4 5 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (6 7 1) simpleGrading (1 1 1)
);

boundary
(
    inlet
    {
        type patch;
        faces ((0 4 7 3));
    }
    acmi1
    {
        type            cyclicACMI;
        neighbourPatch  acmi2;
        nonOverlapPatch acmi1Blockage;
        faces           ((2 6 5 1));
        scale           table
        (
            (0.00   1.0)
            (0.25   0.5)
        );
    }
    acmi1Blockage
    {
        type wall;
        faces ((2 6 5 1));
    }
    acmi2
    {
        type            cyclicACMI;
        neighbourPatch  acmi1;
        nonOverlapPatch acmi2Blockage;
        faces           ((8 12 15 11));
    }
    acmi2Blockage
    {
        type wall;
        faces ((8 12 15 11));
    }
    walls
    {
        type wall;
        faces ((0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10) (9 10 14 13));
    }
);
"""

CASES = {
    "arcs": (CONTROL, ARCS),
    "wedge": (CONTROL.replace("binary;", "ascii;"), WEDGE),
    "transform": (CONTROL, TRANSFORM),
    "project": (CONTROL, PROJECT),
    "cylinder": (CONTROL, CYLINDER),
    "spheroid": (CONTROL, SPHEROID),
    "trisurf": (CONTROL, TRISURF),
    "merge": (CONTROL, MERGE),
    "pipe": (CONTROL, PIPE),
    "couple": (CONTROL, COUPLE),
    "periodic": (CONTROL, PERIODIC),
    "acmi": (CONTROL, ACMI),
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
        if name == "trisurf":
            os.makedirs(os.path.join(c, "constant", "geometry"), exist_ok=True)
            with open(os.path.join(c, "constant", "geometry", "ball.stl"), "w") as f:
                f.write(ball_stl())
        if name == "pipe":
            import gzip
            os.makedirs(os.path.join(c, "constant", "geometry"), exist_ok=True)
            with open(os.path.join(c, "constant", "geometry", "centre.vtk.gz"), "wb") as f:
                f.write(gzip.compress(centre_vtk(shift).encode(), mtime=0))


if __name__ == "__main__":
    main()
