# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Messy test surface for the surfaceWrap gate: box A (1 m cube), box B
# overlapping A with duplicated and inverted triangles, box C with a
# square hole of HOLE x HOLE quads (0.05 m each) in its top, and a free
# zero-thickness sheet. Usage: messy.py <out.stl> <HOLE>
import sys


def box(lo, hi, n, skip=None):
    tris = []
    for a in range(3):
        for side in (0, 1):
            b, c = (a + 1) % 3, (a + 2) % 3
            for i in range(n):
                for j in range(n):
                    if skip and skip(a, side, i, j):
                        continue

                    def P(u, v):
                        p = [0.0, 0.0, 0.0]
                        p[a] = hi[a] if side else lo[a]
                        p[b] = lo[b] + (hi[b] - lo[b]) * u / n
                        p[c] = lo[c] + (hi[c] - lo[c]) * v / n
                        return p

                    q = [P(i, j), P(i + 1, j), P(i + 1, j + 1), P(i, j + 1)]
                    if not side:
                        q = q[::-1]
                    tris += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
    return tris


out, hole = sys.argv[1], int(sys.argv[2])
A = box((0, 0, 0), (1, 1, 1), 8)
B = box((0.6, 0.3, 0.3), (1.5, 0.7, 0.7), 6)
B += B[:20]
B[5] = B[5][::-1]
B[30] = B[30][::-1]
C = box((2, 0, 0), (2.8, 0.8, 0.8), 16, skip=lambda a, s, i, j: a == 2 and s == 1 and 8 <= i < 8 + hole and 8 <= j < 8 + hole)
D = []
for i in range(10):
    for j in range(10):
        q = [[u * 0.1, 1.4 + v * 0.1, 0.5] for u, v in ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))]
        D += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
with open(out, "w") as f:
    for name, tris in (("boxA", A), ("boxB", B), ("holed", C), ("sheet", D)):
        f.write("solid %s\n" % name)
        for t in tris:
            f.write(" facet normal 0 0 0\n  outer loop\n")
            for p in t:
                f.write("   vertex %.9g %.9g %.9g\n" % tuple(p))
            f.write("  endloop\n endfacet\n")
        f.write("endsolid %s\n" % name)
