# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Surfaces for the delaunayMesh gate: a box (-1..1)^3 of 12 triangles and
# an icosphere of radius 0.4 (320 triangles) inside it. Prints the volume
# between them. Usage: shapes.py <dir> [open|halves]  (open: drop a sphere
# triangle, for the must-fail control; halves: the sphere as two solids,
# top and bottom).
import math
import sys


def ico(r, sub):
    t = (1 + 5 ** 0.5) / 2
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    V = [tuple(x / math.sqrt(sum(y * y for y in v)) for x in v) for v in V]
    for _ in range(sub):
        m = {}
        NF = []

        def mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in m:
                p = [(V[a][i] + V[b][i]) / 2 for i in range(3)]
                l = math.sqrt(sum(x * x for x in p))
                V.append(tuple(x / l for x in p))
                m[k] = len(V) - 1
            return m[k]

        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            NF += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = NF
    return [[tuple(r * x for x in V[v]) for v in f] for f in F]


def box(lo, hi):
    T = []
    for a in range(3):
        for s in (0, 1):
            b, c = (a + 1) % 3, (a + 2) % 3

            def P(u, v):
                p = [0.0, 0.0, 0.0]
                p[a] = hi if s else lo
                p[b] = hi if u else lo
                p[c] = hi if v else lo
                return tuple(p)

            q = [P(0, 0), P(1, 0), P(1, 1), P(0, 1)]
            if not s:
                q = q[::-1]
            T += [[q[0], q[1], q[2]], [q[0], q[2], q[3]]]
    return T


def write(fn, name, T, mode="w"):
    with open(fn, mode) as f:
        f.write("solid %s\n" % name)
        for t in T:
            f.write(" facet normal 0 0 0\n  outer loop\n")
            for p in t:
                f.write("   vertex %.17g %.17g %.17g\n" % p)
            f.write("  endloop\n endfacet\n")
        f.write("endsolid %s\n" % name)


def volume(T):
    v = 0.0
    for a, b, c in T:
        v += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
    return v


d = sys.argv[1]
S = ico(0.4, 2)
B = box(-1.0, 1.0)
mode = sys.argv[2] if len(sys.argv) > 2 else ""
if mode == "open":
    S = S[1:]
write(d + "/box.stl", "walls", B)
if mode == "halves":
    write(d + "/sphere.stl", "top", [t for t in S if sum(p[2] for p in t) > 0])
    write(d + "/sphere.stl", "bottom", [t for t in S if sum(p[2] for p in t) <= 0], "a")
else:
    write(d + "/sphere.stl", "wall", S)
print("%.12g" % (volume(B) - abs(volume(S))))
