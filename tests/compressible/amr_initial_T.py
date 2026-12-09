#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Smooth initial temperature for the refinement gate (cavityRefineRho):
#   amr_initial_T.py <case>
# Writes the internal field of <case>/0/T from the cell centres of
# <case>/constant/polyMesh: a linear background plus a hot Gaussian blob.
# No two neighbouring cells share a value, so TVD limiters are not decided
# by round-off on the first mesh.
import math
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvers"))
import compare_refined as cr  # noqa: E402


def main():
    case = sys.argv[1]
    d = f"{case}/constant/polyMesh"
    pts = cr.read_points(f"{d}/points")
    faces = cr.read_faces(f"{d}/faces")
    own, nbr = cr.read_labels(f"{d}/owner"), cr.read_labels(f"{d}/neighbour")
    cellPts = [set() for _ in range(max(own) + 1)]
    for f, c in enumerate(own):
        cellPts[c].update(faces[f])
    for f, c in enumerate(nbr):
        cellPts[c].update(faces[f])
    values = []
    for s in cellPts:
        x, y, z = (sum(pts[i][k] for i in s) / len(s) for k in range(3))
        r2 = ((x - 0.045) ** 2 + (y - 0.07) ** 2) / 0.02**2 + ((z - 0.0125) / 0.01) ** 2
        values.append(300 + 30 * x + 20 * y + 40 * z + 60 * math.exp(-r2))
    path = f"{case}/0/T"
    with open(path) as f:
        s = f.read()
    field = "internalField   nonuniform List<scalar> %d\n(\n%s\n)\n;" % (
        len(values),
        "\n".join("%.17g" % v for v in values),
    )
    s, n = re.subn(r"internalField\s+uniform\s+[^;]*;", lambda _: field, s, count=1)
    if n != 1:
        sys.exit(f"{path}: no uniform internalField")
    with open(path, "w") as f:
        f.write(s)


if __name__ == "__main__":
    main()
