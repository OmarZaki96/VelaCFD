#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 blockMesh gate.

Each case is a Foundation case directory (controlDict with foamRun) with
its own blockMeshDict and a file `args` holding the blockMesh options,
each ended by a NUL:

  graded      two blocks, multi-section simpleGrading and edgeGrading,
              named cell zones, wall/patch/internal patches, defaultPatch,
              convertToMeters
  curved      arc edges in both forms (point and angle-axis), a polyLine
              and a spline, a curved edge given reversed on a graded block,
              writePrecision 8
  nodefault   faces left out of every patch without a defaultPatch entry
              (the defaultPatch warning), writeOptionalEntries, scale
  quiet       verbose no, a patch named in a "patches"-free boundary list
              with groups
  cyclicT     translational cyclic pair on a scaled, sheared block pair
  cyclicR     rotational cyclic pair on an annular sector (arcs), cyclic
              faces listed in an order that needs reordering
  mapped      -region solid: mapped, mappedWall and mappedInternal patches
              with offsets, system/solid/blockMeshDict
  meshes      -mesh inner: system/meshes/inner/blockMeshDict
  dict        -dict with a bare name in system/

Usage: make_block_mesh13_cases.py <out>
"""
import gzip
import math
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
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  %d;
writeCompression off;
timeFormat      general;
timePrecision   6;
%s"""


def header(location="system"):
    return ("FoamFile\n{\n    format      ascii;\n    class       dictionary;\n"
            "    location    \"%s\";\n    object      blockMeshDict;\n}\n\n" % location)


def vertices(pts):
    return "vertices\n(\n" + "".join("    (%s)\n" % " ".join("%.9g" % c for c in p) for p in pts) + ");\n\n"


def case(out, name, dict_text, args=(), precision=6, extra_control="", dict_path="system/blockMeshDict"):
    d = os.path.join(out, name)
    os.makedirs(os.path.join(d, "system"), exist_ok=True)
    os.makedirs(os.path.join(d, "constant"), exist_ok=True)
    with open(os.path.join(d, "system/controlDict"), "w") as f:
        f.write(CONTROL % (precision, extra_control))
    p = os.path.join(d, dict_path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(dict_text)
    with open(os.path.join(d, "args"), "w") as f:
        f.write("".join(a + "\0" for a in args))


def graded(out):
    pts = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 0.2), (1, 0, 0.2), (1, 1, 0.2), (0, 1, 0.2),
           (2.5, 0, 0), (2.5, 1.2, 0), (2.5, 0, 0.2), (2.5, 1.2, 0.2)]
    t = header() + "convertToMeters 0.01;\n\n" + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) left (6 5 1) simpleGrading (((0.3 0.4 2) (0.7 0.6 0.5)) 3 1)
    hex (1 8 9 2 5 10 11 6) right (7 5 1) edgeGrading (4 4 0.25 0.25 3 ((0.5 0.5 3) (0.5 0.5 0.33)) 2 3 1 1 1 1)
);

edges
(
);

boundary
(
    inlet
    {
        type patch;
        faces ((0 4 7 3));
    }
    outlet
    {
        type patch;
        faces ((8 9 11 10));
    }
    walls
    {
        type wall;
        inGroups (heated);
        faces ((0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9));
    }
    cut
    {
        type internal;
        faces ();
    }
);

defaultPatch
{
    name frontAndBack;
    type empty;
}
"""
    case(out, "graded", t)


def curved(out):
    pts = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 0.5), (1, 0, 0.5), (1, 1, 0.5), (0, 1, 0.5)]
    t = header() + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) (5 4 3) simpleGrading (3 0.5 1)
);

edges
(
    arc 0 1 (0.5 -0.15 0)
    arc 4 5 20 (0 0 -1)
    arc 2 3 (0.5 1.2 0)
    polyLine 7 6 ((0.3 1.1 0.5) (0.7 1.05 0.5))
    spline 3 7 ((-0.05 1 0.2) (-0.1 1 0.35))
    arc 5 1 (1.1 0 0.25)
);

boundary
(
    lower
    {
        type wall;
        faces ((0 1 5 4));
    }
    sides
    {
        type patch;
        faces ((0 4 7 3) (1 2 6 5) (3 7 6 2) (0 3 2 1) (4 5 6 7));
    }
);
"""
    case(out, "curved", t, precision=8)


def nodefault(out):
    pts = [(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (0, 0, 1), (2, 0, 1), (2, 1, 1), (0, 1, 1)]
    t = header() + "scale 0.5;\n\n" + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) (4 2 2) simpleGrading (1 1 1)
);

boundary
(
    bottom
    {
        type wall;
        faces ((0 1 5 4));
    }
    top
    {
        type patch;
        faces ((3 7 6 2));
    }
);
"""
    case(out, "nodefault", t, extra_control="\nInfoSwitches\n{\n    writeOptionalEntries 1;\n}\n")


def quiet(out):
    pts = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    t = header() + "verbose no;\n\n" + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) (3 3 3) simpleGrading (1 2 1)
);

boundary
(
    box
    {
        type wall;
        inGroups (outer solidWalls);
        faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7));
    }
);
"""
    case(out, "quiet", t)


def cyclicT(out):
    pts = [(0, 0, 0), (1, 0, 0), (1.2, 1, 0), (0.2, 1, 0), (0, 0, 0.3), (1, 0, 0.3), (1.2, 1, 0.3), (0.2, 1, 0.3),
           (2, 0, 0), (2.2, 1, 0), (2, 0, 0.3), (2.2, 1, 0.3)]
    t = header() + "convertToMeters 0.1;\n\n" + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) (4 5 2) simpleGrading (1 2 1)
    hex (1 8 9 2 5 10 11 6) (4 5 2) simpleGrading (1 2 1)
);

boundary
(
    left
    {
        type cyclic;
        neighbourPatch right;
        faces ((0 4 7 3));
    }
    right
    {
        type cyclic;
        neighbourPatch left;
        faces ((8 9 11 10));
    }
    lowerWall
    {
        type wall;
        faces ((0 1 5 4) (1 8 10 5));
    }
    upperWall
    {
        type wall;
        faces ((3 7 6 2) (2 6 11 9));
    }
    frontAndBack
    {
        type empty;
        faces ((0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6));
    }
);
"""
    case(out, "cyclicT", t)


def cyclicR(out):
    # A 60-degree annular sector around z, two blocks in angle.
    r0, r1, h = 0.5, 1.0, 0.4
    a = [math.radians(d) for d in (0, 30, 60)]
    pts = []
    for z in (0, h):
        for ang in a:
            pts.append((r0 * math.cos(ang), r0 * math.sin(ang), z))
            pts.append((r1 * math.cos(ang), r1 * math.sin(ang), z))
    # vertex index: z-layer*6 + angle*2 + (0 inner, 1 outer)
    def v(layer, ai, outer):
        return layer * 6 + ai * 2 + outer
    hexes = []
    for ai in (0, 1):
        hexes.append((v(0, ai, 0), v(0, ai, 1), v(0, ai + 1, 1), v(0, ai + 1, 0),
                      v(1, ai, 0), v(1, ai, 1), v(1, ai + 1, 1), v(1, ai + 1, 0)))
    arcs = []
    for layer in (0, 1):
        z = layer * h
        for ai in (0, 1):
            m = 0.5 * (a[ai] + a[ai + 1])
            for outer, r in ((0, r0), (1, r1)):
                arcs.append("    arc %d %d (%.9g %.9g %.9g)\n" % (v(layer, ai, outer), v(layer, ai + 1, outer),
                                                                 r * math.cos(m), r * math.sin(m), z))
    t = header() + vertices(pts) + "blocks\n(\n" + "".join(
        "    hex (%s) (3 4 2) simpleGrading (2 1 1)\n" % " ".join(map(str, hx)) for hx in hexes) + ");\n\nedges\n(\n" + \
        "".join(arcs) + ");\n\n" + """boundary
(
    side1
    {
        type cyclic;
        neighbourPatch side2;
        faces ((%d %d %d %d));
    }
    side2
    {
        type cyclic;
        neighbourPatch side1;
        faces ((%d %d %d %d));
    }
    inner
    {
        type wall;
        faces ((%d %d %d %d) (%d %d %d %d));
    }
    outer
    {
        type patch;
        faces ((%d %d %d %d) (%d %d %d %d));
    }
);

defaultPatch
{
    name ends;
    type wall;
}
""" % ((v(0, 0, 0), v(0, 0, 1), v(1, 0, 1), v(1, 0, 0),
        v(0, 2, 1), v(0, 2, 0), v(1, 2, 0), v(1, 2, 1),
        v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(0, 1, 0),
        v(0, 1, 0), v(1, 1, 0), v(1, 2, 0), v(0, 2, 0),
        v(0, 0, 1), v(0, 1, 1), v(1, 1, 1), v(1, 0, 1),
        v(0, 1, 1), v(0, 2, 1), v(1, 2, 1), v(1, 1, 1)))
    case(out, "cyclicR", t)


def mapped(out):
    pts = [(0, 0, 0), (1, 0, 0), (1, 0.5, 0), (0, 0.5, 0), (0, 0, 0.1), (1, 0, 0.1), (1, 0.5, 0.1), (0, 0.5, 0.1)]
    t = header("system/solid") + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) (4 2 1) simpleGrading (1 1 1)
);

boundary
(
    toFluid
    {
        type mappedWall;
        neighbourRegion fluid;
        neighbourPatch fluidToSolid;
        offset (0 0.01 0);
        faces ((3 7 6 2));
    }
    selfMap
    {
        type mapped;
        neighbourRegion solid;
        neighbourPatch base;
        faces ((0 4 7 3));
    }
    inside
    {
        type mappedInternal;
        distance 0.2;
        faces ((1 2 6 5));
    }
    base
    {
        type wall;
        faces ((0 1 5 4));
    }
    frontAndBack
    {
        type empty;
        faces ((0 3 2 1) (4 5 6 7));
    }
);
"""
    case(out, "mapped", t, args=("-region", "solid"), dict_path="system/solid/blockMeshDict")


def meshes(out):
    pts = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    t = header("system/meshes/inner") + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) (2 3 2) simpleGrading (1 1 1)
);

defaultPatch
{
    name walls;
    type wall;
}
"""
    case(out, "meshes", t, args=("-mesh", "inner"), dict_path="system/meshes/inner/blockMeshDict")


def dictopt(out):
    pts = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    t = header() + vertices(pts) + """blocks
(
    hex (0 1 2 3 4 5 6 7) zoneA (2 2 3) simpleGrading (1 1 3)
);

boundary
(
    top
    {
        type patch;
        faces ((4 5 6 7));
    }
);

defaultPatch
{
    type wall;
}
"""
    case(out, "dict", t, args=("-dict", "blockMeshDict.alt"), dict_path="system/blockMeshDict.alt")


def projected(out):
    # Scaled (convertToMeters 0.01) projection onto a sphere and onto a
    # gzipped OBJ surface given as OpenFOAM 13's "type triSurface".
    pts = [(-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
    t = header() + "convertToMeters 0.01;\n\n" + """geometry
{
    ball
    {
        type sphere;
        centre (0.13 -0.07 3);
        radius 3;
    }
    dome
    {
        type triSurface;
        file "dome.obj";
    }
}

vertices
(
""" + "".join("    project (%s) (%s)\n" % (" ".join("%.9g" % c for c in q), "ball" if q[2] == 0 else "dome")
              for q in pts) + """);

blocks
(
    hex (0 1 2 3 4 5 6 7) (8 7 4) simpleGrading (1 1 1)
);

edges
(
    project 0 1 (ball)
    project 1 2 (ball)
    project 2 3 (ball)
    project 3 0 (ball)
    project 4 5 (dome)
    project 5 6 (dome)
    project 6 7 (dome)
    project 7 4 (dome)
);

faces
(
    project (0 3 2 1) ball
    project (4 5 6 7) dome
);

boundary
(
    bottom
    {
        type wall;
        faces ((0 3 2 1));
    }
    top
    {
        type patch;
        faces ((4 5 6 7));
    }
);
"""
    case(out, "projected", t)
    n = 10
    xs = [-1.6 + 3.2 * i / (n - 1) for i in range(n)]
    obj = ["v %.12g %.12g %.12g" % (x, y, 1.2 - 0.15 * (x * x + y * y) + 0.05 * x * y) for y in xs for x in xs]
    for j in range(n - 1):
        for i in range(n - 1):
            a, b, c, d = j * n + i + 1, j * n + i + 2, (j + 1) * n + i + 2, (j + 1) * n + i + 1
            obj += ["f %d %d %d" % (a, b, c), "f %d %d %d" % (a, c, d)]
    g = os.path.join(out, "projected/constant/geometry")
    os.makedirs(g, exist_ok=True)
    with gzip.GzipFile(os.path.join(g, "dome.obj.gz"), "wb", mtime=0) as f:
        f.write(("\n".join(obj) + "\n").encode())


def main():
    out = sys.argv[1]
    for f in (graded, curved, nodefault, quiet, cyclicT, cyclicR, mapped, meshes, dictopt, projected):
        f(out)


if __name__ == "__main__":
    main()
