#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic ASCII STL for the snappyHexMesh2412 gate: the surface of
the cube [-0.4, 0.4]^3 with a square hole (side 0.1) in the middle of its
+x face, outward normals. Usage: make_snappy2412_leakbox.py <file.stl> [hole side]"""
import sys

a = 0.4
h = float(sys.argv[2]) / 2 if len(sys.argv) > 2 else 0.05
g = [-a, -h, h, a]
out = ["solid leakbox"]


def tri(p, q, r):
    u = [q[i] - p[i] for i in range(3)]
    v = [r[i] - p[i] for i in range(3)]
    n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    m = sum(c * c for c in n) ** 0.5
    out.append(" facet normal %.9g %.9g %.9g\n  outer loop" % tuple(c / m for c in n))
    for pt in (p, q, r):
        out.append("   vertex %.9g %.9g %.9g" % pt)
    out.append("  endloop\n endfacet")


def quad(p, q, r, s):
    tri(p, q, r)
    tri(p, r, s)


def face(axis, sign, cells):
    # the face x_axis = sign*a, split along the other two axes at cells
    i, j = [k for k in range(3) if k != axis]
    for (u0, u1) in zip(cells[:-1], cells[1:]):
        for (v0, v1) in zip(cells[:-1], cells[1:]):
            if axis == 0 and sign > 0 and u0 == g[1] and v0 == g[1]:
                continue  # the hole
            pts = []
            for (u, v) in ((u0, v0), (u1, v0), (u1, v1), (u0, v1)):
                p = [0.0, 0.0, 0.0]
                p[axis], p[i], p[j] = sign * a, u, v
                pts.append(tuple(p))
            # outward: (i, j, axis) right-handed when sign > 0
            right = (i, j, axis) in ((1, 2, 0), (0, 1, 2), (2, 0, 1))
            if (sign > 0) != right:
                pts.reverse()
            quad(*pts)


for axis in range(3):
    for sign in (-1, 1):
        face(axis, sign, g if (axis == 0 and sign > 0) else [-a, a])
out.append("endsolid leakbox")
open(sys.argv[1], "w").write("\n".join(out) + "\n")
