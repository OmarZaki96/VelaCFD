#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the snappyHexMeshConfig gate (OpenFOAM 13).

Each case is a case directory with constant/geometry surfaces of its own
(OBJ with groups, ASCII and binary STL, a gzipped OBJ) and a file `args`
holding the command-line options, each ended by a NUL:

  external     closed stack with an inlet region inside a large -bounds box
               (external flow), explicit patches, refinement boxes and
               distances, as the stackPlume tutorial does
  internal     closed domain with inlet/outlet regions, a closed surface
               around another (a cellZone), an open baffle surface,
               explicit features, layers, surface levels, insidePoints,
               refinementBackground and minDimCells, one block-face patch
  regions      the same surfaces with -inletRegions/-outletRegions,
               -cellZones, -closedDomain, -clearBoundary, -region
  wallbox      one closed single-region surface given with -surface (a
               wall: no -closedDomain), automatic cell counts that need
               the even-count rounding, writePrecision 10
  cylinder     -cylindricalBackground around a rotatingZone, -nCells,
               -refineBackground, a zMin patch, -noBackground in "plain"
  cylfree      -cylindricalBackground without a rotatingZone (warning)

Usage: make_shm_config_cases.py <out>
"""
import gzip
import math
import os
import struct
import sys

CONTROL = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}

application     foamRun;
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
"""


def num(v):
    return "%.9g" % v


def box(lo, hi):
    """Points and quads (outward) of an axis-aligned box: faces xMin,xMax,yMin,yMax,zMin,zMax."""
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    p = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
         (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    q = [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]
    return p, q


def prism(n, r, z0, z1, phase=0.0):
    """Closed n-gon prism around the z axis: side quads, then bottom/top fans."""
    p = []
    for z in (z0, z1):
        for i in range(n):
            a = phase + 2 * math.pi * i / n
            p.append((r * math.cos(a), r * math.sin(a), z))
    p.append((0.0, 0.0, z0))
    p.append((0.0, 0.0, z1))
    side = [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)]
    bottom = [(2 * n, (i + 1) % n, i) for i in range(n)]
    top = [(2 * n + 1, n + i, n + (i + 1) % n) for i in range(n)]
    return p, side, bottom, top


def tris(face):
    return [(face[0], face[i], face[i + 1]) for i in range(1, len(face) - 1)]


def write_obj(path, points, groups, gz=False):
    """groups: list of (name, [faces]); faces are polygons triangulated as fans."""
    lines = ["# synthetic surface"]
    lines += ["v %s %s %s" % tuple(num(c) for c in pt) for pt in points]
    for name, faces in groups:
        lines.append("g " + name)
        for f in faces:
            for t in tris(f):
                lines.append("f %d %d %d" % tuple(i + 1 for i in t))
    data = ("\n".join(lines) + "\n").encode()
    if gz:
        with gzip.open(path + ".gz", "wb") as fh:
            fh.write(data)
    else:
        with open(path, "wb") as fh:
            fh.write(data)


def normal(a, b, c):
    u = [b[i] - a[i] for i in range(3)]
    v = [c[i] - a[i] for i in range(3)]
    n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    m = math.sqrt(sum(x * x for x in n)) or 1.0
    return [x / m for x in n]


def write_stl_ascii(path, points, groups):
    out = []
    for name, faces in groups:
        out.append("solid " + name)
        for f in faces:
            for t in tris(f):
                a, b, c = (points[i] for i in t)
                out.append("  facet normal %g %g %g" % tuple(normal(a, b, c)))
                out.append("    outer loop")
                for v in (a, b, c):
                    out.append("      vertex %s %s %s" % tuple(num(x) for x in v))
                out.append("    endloop")
                out.append("  endfacet")
        out.append("endsolid " + name)
    with open(path, "w") as fh:
        fh.write("\n".join(out) + "\n")


def write_stl_binary(path, points, faces):
    ts = [t for f in faces for t in tris(f)]
    with open(path, "wb") as fh:
        fh.write(b"binary synthetic".ljust(80, b" "))
        fh.write(struct.pack("<I", len(ts)))
        for t in ts:
            a, b, c = (points[i] for i in t)
            fh.write(struct.pack("<12fH", *normal(a, b, c), *a, *b, *c, 0))


def octahedron(c, r):
    p = [(c[0] + r, c[1], c[2]), (c[0] - r, c[1], c[2]), (c[0], c[1] + r, c[2]),
         (c[0], c[1] - r, c[2]), (c[0], c[1], c[2] + r), (c[0], c[1], c[2] - r)]
    f = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4), (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]
    return p, f


def make_case(out, name, prec, args):
    case = os.path.join(out, name)
    os.makedirs(os.path.join(case, "system"), exist_ok=True)
    os.makedirs(os.path.join(case, "constant", "geometry"), exist_ok=True)
    with open(os.path.join(case, "system", "controlDict"), "w") as fh:
        fh.write(CONTROL % prec)
    with open(os.path.join(case, "args"), "w") as fh:
        fh.write("".join(a + "\0" for a in args))
    return os.path.join(case, "constant", "geometry")


def main():
    out = sys.argv[1]

    # external: a stack (closed box, top = inlet) in a big bounding box
    g = make_case(out, "external", 6, [
        "-bounds", "(-50 -200 0)(950 200 200)", "-nCells", "(40 16 8)", "-clearBoundary",
        "-xMinPatch", "inletWind patch", "-zMinPatch", "ground wall", "-yMaxPatch", "side symmetryPlane",
        "-defaultPatch", "outlet patch", "-insidePoint", "(0 0 50)", "-refinementDists", "(stack 5 5)",
        "-refinementBoxes", " ((0 -10 0) (10 10 20) 2)\n ((-50 -80 0) (950 80 200.5) 1)\n"])
    p, q = box((-2.0, -1.999723, 0.0), (2.0, 1.999723, 20.0))
    write_obj(os.path.join(g, "stack.obj"), p, [("stack", q[:5]), ("inlet", q[5:])])

    # internal: domain with regions, ball around core (cellZone), open plate
    def internal_surfaces(g):
        p, q = box((-1.0, -0.75, -0.5), (1.3, 0.75, 0.6))
        write_obj(os.path.join(g, "domain.obj"), p,
                  [("inletA", [q[0]]), ("outletA", [q[1]]), ("outletB", [q[3]]), ("walls", [q[2], q[4], q[5]])])
        p, f = octahedron((0.1, 0.0, 0.05), 0.45)
        write_stl_ascii(os.path.join(g, "ball.stl"), p, [("ball", f)])
        p, q = box((0.0, -0.1, -0.05), (0.2, 0.1, 0.15))
        write_obj(os.path.join(g, "core.obj"), p, [("core", q)], gz=True)
        plate = [(0.6, -0.5, -0.3), (0.6, 0.5, -0.3), (0.6, 0.5, 0.4), (0.6, -0.5, 0.4)]
        write_stl_binary(os.path.join(g, "plate.stlb"), plate, [(0, 1, 2, 3)])
        with open(os.path.join(g, "notes.txt"), "w") as fh:
            fh.write("not a surface\n")

    g = make_case(out, "internal", 6, [
        "-explicitFeatures", "-layers", "(core 3) (plate 2)", "-firstLayerThickness", "0.01",
        "-layerExpansionRatio", "1.3", "-refinementRegions", "(ball 3)", "-surfaceLevels", "(core 4) (domain 1)",
        "-insidePoints", "(0.9 0.5 0.4) (-0.9 0.5 0.4)", "-nCellsBetweenLevels", "2", "-refineBackground", "2",
        "-minDimCells", "12", "-xMaxPatch", "outflow patch", "-baffles", "plate", "-refinementLevel", "3"])
    internal_surfaces(g)

    g = make_case(out, "regions", 6, [
        "-region", "fluid", "-inletRegions", "inletA", "-outletRegions", "outletA outletB",
        "-cellZones", "ball.stl core", "-closedDomain", "-clearBoundary", "-defaultPatch", "walls wall",
        "-baffles", "plate", "-insidePoint", "(0.9 0.5 0.4)"])
    internal_surfaces(g)

    # wallbox: single-region closed box given with -surface
    g = make_case(out, "wallbox", 10, ["-surface", "constant/geometry/wallbox.obj", "-xMinPatch", "in wall"])
    p, q = box((-0.137, 0.0213, -0.05), (2.71, 0.534, 0.6619))
    write_obj(os.path.join(g, "wallbox.obj"), p, [("wallbox", q)])

    # cylinder: tank around the z axis with a rotatingZone, inlet region
    def tank_surfaces(g, rotating):
        p, side, bottom, top = prism(24, 0.5, -0.2, 1.25)
        write_obj(os.path.join(g, "tank.obj"), p, [("walls", side + bottom), ("outlet", top)])
        if rotating:
            p, side, bottom, top = prism(16, 0.2, 0.04, 0.7)
            write_obj(os.path.join(g, "rotor.obj"), p, [("rotor", side + bottom + top)])
        p, side, bottom, top = prism(12, 0.12, -0.15, 0.0, phase=0.1)
        write_obj(os.path.join(g, "sparger.obj"), p, [("sparger", side + bottom), ("inlet", top)])

    g = make_case(out, "cylinder", 6, [
        "-cylindricalBackground", "-rotatingZones", "rotor", "-nCells", "(4 12 30)", "-refineBackground", "2",
        "-zMinPatch", "bottom wall", "-surfaceLevels", "(sparger 3)", "-layers", "(tank 2)"])
    tank_surfaces(g, True)

    g = make_case(out, "cylfree", 6, ["-cylindricalBackground", "-closedDomain"])
    tank_surfaces(g, False)

    g = make_case(out, "plain", 6, ["-noBackground", "-explicitFeatures"])
    tank_surfaces(g, False)


if __name__ == "__main__":
    main()
