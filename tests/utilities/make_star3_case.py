#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""The synthetic OpenFOAM 13 case of the star3ToFoam13 gate: a pro-STAR v3
mesh in star/block.{vrt,cel,bnd} (the cell file gzipped).

A 4x3x2 block of hexahedra on a slightly sheared grid, the cells of the
second x column each split into two prisms (degenerate hexes, the last two
vertices of each face repeated), the third column's cells into two prisms
along the other diagonal.
Vertex labels go up in steps of 3 (gaps), one vertex no cell uses, cells
listed in a shuffled order. Boundary regions: x min INLE 1, x max OUTL 2,
y min/max WALL 10, z min SYMP 3 (triangles on the prisms); z max is in no
region, so it ends in the empty defaultFaces patch.

Usage: make_star3_case.py <out> [dx]   (dx moves one vertex, for the control)
"""
import gzip
import os
import random
import sys

NX, NY, NZ = 4, 3, 2


def main():
    out = sys.argv[1]
    dx = float(sys.argv[2]) if len(sys.argv) > 2 else 0.0
    os.makedirs(os.path.join(out, "system"), exist_ok=True)
    os.makedirs(os.path.join(out, "star"), exist_ok=True)
    with open(os.path.join(out, "system", "controlDict"), "w") as f:
        f.write("""FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}

solver          fluid;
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
""")

    def star(i, j, k):  # STAR vertex label
        return 7 + 3 * (i + (NX + 1) * (j + (NY + 1) * k))

    lines = []
    for k in range(NZ + 1):
        for j in range(NY + 1):
            for i in range(NX + 1):
                x = 0.25 * i + 0.03 * j + 0.011 * k * i
                y = 0.2 * j + 0.017 * i * i
                z = 0.3 * k + 0.01 * i * j
                if (i, j, k) == (2, 1, 1):
                    x += dx
                lines.append("%15d%16.9g%16.9g%16.9g\n" % (star(i, j, k), x, y, z))
    lines.insert(5, "%15d%16.9g%16.9g%16.9g\n" % (2, 9.0, 9.0, 9.0))  # unused
    with open(os.path.join(out, "star", "block.vrt"), "w") as f:
        f.write("".join(lines))

    cells = []
    for k in range(NZ):
        for j in range(NY):
            for i in range(NX):
                a, b, c, d = star(i, j, k), star(i + 1, j, k), star(i + 1, j + 1, k), star(i, j + 1, k)
                e, f_, g, h = (star(i, j, k + 1), star(i + 1, j, k + 1), star(i + 1, j + 1, k + 1),
                               star(i, j + 1, k + 1))
                if i == 1:
                    cells.append([a, b, c, c, e, f_, g, g])
                    cells.append([a, c, d, d, e, g, h, h])
                elif i == 2:
                    cells.append([a, b, d, d, e, f_, h, h])
                    cells.append([b, c, d, d, f_, g, h, h])
                else:
                    cells.append([a, b, c, d, e, f_, g, h])
    order = list(range(len(cells)))
    random.Random(5).shuffle(order)
    text = "".join("%9d %8d %8d %8d %8d %8d %8d %8d %8d %8d %8d\n" % ((n + 1,) + tuple(cells[c]) + (1, 1))
                   for n, c in enumerate(order))
    with gzip.open(os.path.join(out, "star", "block.cel.gz"), "wt") as f:
        f.write(text)

    bnd = []

    def add(v, region, typ):
        bnd.append("%9d %8d %8d %8d %8d %8d %8d %s\n" % ((len(bnd) + 1,) + tuple(v) + (region, 0, typ)))

    for k in range(NZ):
        for j in range(NY):
            add([star(0, j, k), star(0, j + 1, k), star(0, j + 1, k + 1), star(0, j, k + 1)], 1, "INLE")
    for k in range(NZ):
        for i in range(NX):
            add([star(i, 0, k), star(i + 1, 0, k), star(i + 1, 0, k + 1), star(i, 0, k + 1)], 10, "WALL")
    for j in range(NY):
        for i in range(NX):
            a, b, c, d = star(i, j, 0), star(i + 1, j, 0), star(i + 1, j + 1, 0), star(i, j + 1, 0)
            if i == 1:
                add([a, c, b, b], 3, "SYMP")
                add([a, d, c, c], 3, "SYMP")
            elif i == 2:
                add([a, d, b, b], 3, "SYMP")
                add([b, d, c, c], 3, "SYMP")
            else:
                add([a, d, c, b], 3, "SYMP")
    for k in range(NZ):
        for j in range(NY):
            add([star(NX, j, k), star(NX, j, k + 1), star(NX, j + 1, k + 1), star(NX, j + 1, k)], 2, "OUTL")
    for k in range(NZ):
        for i in range(NX):
            add([star(i, NY, k), star(i, NY, k + 1), star(i + 1, NY, k + 1), star(i + 1, NY, k)], 10, "WALL")
    with open(os.path.join(out, "star", "block.bnd"), "w") as f:
        f.write("".join(bnd))


if __name__ == "__main__":
    main()
