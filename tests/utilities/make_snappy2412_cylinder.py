#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic ASCII STL for the snappyHexMesh2412 gate: a closed
cylinder (radius 0.25, axis z from -0.3 to 0.3, centre (0.03 0.02 0)),
40 segments, the side split into 6 bands, the end caps fanned from their
centres (sharp edges at the rims).
Usage: make_snappy2412_cylinder.py <file.stl>"""
import math
import sys

r = 0.25; n = 40; cx, cy = 0.03, 0.02; zs = [-0.3 + 0.1 * k for k in range(7)]
ring = [(cx + r * math.cos(2 * math.pi * i / n), cy + r * math.sin(2 * math.pi * i / n)) for i in range(n)]
out = ["solid cylinder"]
def tri(a, b, c):
    ux, uy, uz = [b[i] - a[i] for i in range(3)]; vx, vy, vz = [c[i] - a[i] for i in range(3)]
    nx, ny, nz = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx; m = math.sqrt(nx * nx + ny * ny + nz * nz) or 1
    out.append(" facet normal %.9g %.9g %.9g\n  outer loop" % (nx / m, ny / m, nz / m))
    for p in (a, b, c): out.append("   vertex %.9g %.9g %.9g" % p)
    out.append("  endloop\n endfacet")
for k in range(len(zs) - 1):
    for i in range(n):
        p0, p1 = ring[i], ring[(i + 1) % n]
        a, b = (p0[0], p0[1], zs[k]), (p1[0], p1[1], zs[k])
        c, d = (p1[0], p1[1], zs[k + 1]), (p0[0], p0[1], zs[k + 1])
        tri(a, b, c); tri(a, c, d)
for z, s in ((zs[0], -1), (zs[-1], 1)):
    for i in range(n):
        p0, p1 = ring[i], ring[(i + 1) % n]
        a, b = (p0[0], p0[1], z), (p1[0], p1[1], z)
        if s > 0: tri((cx, cy, z), a, b)
        else: tri((cx, cy, z), b, a)
out.append("endsolid cylinder")
open(sys.argv[1], "w").write("\n".join(out) + "\n")
