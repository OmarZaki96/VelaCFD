#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic box for the snappyHexMesh2412 gate's "split" case: a
0.62 x 0.54 x 0.58 box rotated 25 degrees about z and 15 degrees about x
(so its edges cross the mesh faces diagonally), as an ASCII STL with
outward normals and an OpenFOAM featureEdgeMesh of its 12 edges. With
"regions" each face pair of the box is a solid of its own (side0..side2).
Usage: make_snappy2412_rotbox.py <file.stl> <file.eMesh> [regions]"""
import math
import sys

hx, hy, hz = 0.31, 0.27, 0.29
cz, sz = math.cos(math.radians(25)), math.sin(math.radians(25))
cx, sx = math.cos(math.radians(15)), math.sin(math.radians(15))


def rot(p):
    x, y, z = p
    x, y = cz * x - sz * y, sz * x + cz * y
    y, z = cx * y - sx * z, sx * y + cx * z
    return (x + 0.03, y + 0.02, z + 0.01)


corners = [rot((sx_ * hx, sy_ * hy, sz_ * hz)) for sz_ in (-1, 1) for sy_ in (-1, 1) for sx_ in (-1, 1)]
# corner index: x bit 0, y bit 1, z bit 2 (hex order 0 1 3 2 / 4 5 7 6)
faces = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
regions = len(sys.argv) > 3 and sys.argv[3] == "regions"
out = [] if regions else ["solid rotbox"]


def tri(p, q, r):
    u = [q[i] - p[i] for i in range(3)]
    v = [r[i] - p[i] for i in range(3)]
    n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    m = sum(c * c for c in n) ** 0.5
    out.append(" facet normal %.9g %.9g %.9g\n  outer loop" % tuple(c / m for c in n))
    for pt in (p, q, r):
        out.append("   vertex %.12g %.12g %.12g" % pt)
    out.append("  endloop\n endfacet")


if regions:
    for k in range(3):
        out.append("solid side%d" % k)
        for a, b, c, d in faces[2 * k : 2 * k + 2]:
            P = [corners[i] for i in (a, b, c, d)]
            tri(P[0], P[1], P[2])
            tri(P[0], P[2], P[3])
        out.append("endsolid side%d" % k)
else:
    for a, b, c, d in faces:
        P = [corners[i] for i in (a, b, c, d)]
        tri(P[0], P[1], P[2])
        tri(P[0], P[2], P[3])
    out.append("endsolid rotbox")
with open(sys.argv[1], "w") as f:
    f.write("\n".join(out) + "\n")

edges = [(0, 1), (2, 3), (4, 5), (6, 7), (0, 2), (1, 3), (4, 6), (5, 7), (0, 4), (1, 5), (2, 6), (3, 7)]
banner = sys.stdin.read() if not sys.stdin.isatty() else ""
with open(sys.argv[2], "w") as f:
    f.write(banner)
    f.write("%d\n(\n" % len(corners))
    for p in corners:
        f.write("(%.12g %.12g %.12g)\n" % p)
    f.write(")\n%d\n(\n" % len(edges))
    for e in edges:
        f.write("(%d %d)\n" % e)
    f.write(")\n")
