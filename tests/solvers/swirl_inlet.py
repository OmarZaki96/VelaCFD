#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Replaces the codedFixedValue swirl inlet of the pipeCyclic tutorial
# (U = 2 Cf ^ (1 0 0) with the x component 1) by a fixedValue list of the
# same values at the face centres (area-weighted triangle centres, as
# OpenFOAM computes them), so both codes run it without code compilation.
#   swirl_inlet.py <case>
import re
import sys


def body(case, name):
    t = open(f"{case}/constant/polyMesh/{name}").read()
    t = re.sub(r"FoamFile\s*\{[^}]*\}", "", t)
    m = re.search(r"(\d+)\s*\(", t)
    return t[m.end():]


def face_centre(P):
    n = len(P)
    cx = [sum(p[k] for p in P) / n for k in range(3)]
    if n == 3:
        return cx
    total, acc = 0.0, [0.0, 0.0, 0.0]
    for i in range(n):
        a, b = P[i], P[(i + 1) % n]
        tc = [(a[k] + b[k] + cx[k]) / 3 for k in range(3)]
        u = [b[k] - a[k] for k in range(3)]
        w = [cx[k] - a[k] for k in range(3)]
        cr = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
        ar = sum(x * x for x in cr) ** 0.5
        total += ar
        acc = [acc[k] + ar * tc[k] for k in range(3)]
    return [acc[k] / total for k in range(3)] if total > 0 else cx


def main():
    case = sys.argv[1]
    pts = [tuple(map(float, x.split())) for x in re.findall(r"\(([-0-9.eE+ ]+)\)", body(case, "points"))]
    faces = [list(map(int, f.split())) for f in re.findall(r"\d+\(([0-9 ]+)\)", body(case, "faces"))]
    b = open(f"{case}/constant/polyMesh/boundary").read()
    m = re.search(r"inlet\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", b)
    n, start = int(m.group(1)), int(m.group(2))
    vals = []
    for f in faces[start:start + n]:
        C = face_centre([pts[i] for i in f])
        vals.append("(1 %.12g %.12g)" % (2 * C[2], -2 * C[1]))
    u = open(f"{case}/0/U").read()
    new = "inlet { type fixedValue; value nonuniform List<vector> %d\n(\n%s\n); }" % (n, "\n".join(vals))
    u, k = re.subn(r"inlet\s*\{.*?#\};[^}]*\}", lambda _: new, u, count=1, flags=re.S)
    if k != 1:
        sys.exit("swirl_inlet.py: coded inlet not found in 0/U")
    open(f"{case}/0/U", "w").write(u)


if __name__ == "__main__":
    main()
