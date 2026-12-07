#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Give a case's 0/U a smooth non-uniform internal field.

Usage: perturb_u.py <case>   (the mesh must be written in ascii)

U = (4 + 0.5 sin(20y) cos(15z), 0.3 sin(13z + 2x), 0.2 cos(11y + 3x)).
With a uniform start the TVD limiters of the two codes switch on
round-off differences, so the validation starts from a smooth field
instead. A "$internalField" reference in the boundary is replaced by the
original uniform value first. The position used for a cell is the mean
of its faces' vertex averages (any smooth function of position will do;
writeCellCentres needs a function-object digest that fails on some
OpenFOAM packages).
"""
import math
import re
import sys

case = sys.argv[1]


def foam_list(name):
    """Body of the top-level list of constant/polyMesh/<name>."""
    s = open(f"{case}/constant/polyMesh/{name}").read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    m = re.search(r"^(\d+)\s*\(", s, re.M)
    return int(m.group(1)), s[m.end():]


_, body = foam_list("points")
pts = [tuple(map(float, v)) for v in re.findall(r"\(\s*([^\s()]+)\s+([^\s()]+)\s+([^\s()]+)\s*\)", body)]
nf, body = foam_list("faces")
faces = [list(map(int, v.split())) for v in re.findall(r"\d+\(([^)]*)\)", body)[:nf]]
_, body = foam_list("owner")
owner = list(map(int, body[:body.index(")")].split()))
_, body = foam_list("neighbour")
neighbour = list(map(int, body[:body.index(")")].split()))
n = max(owner) + 1
acc = [[0.0, 0.0, 0.0, 0] for _ in range(n)]
for f, verts in enumerate(faces):
    c = [sum(pts[v][k] for v in verts) / len(verts) for k in range(3)]
    for cell in [owner[f]] + ([neighbour[f]] if f < len(neighbour) else []):
        a = acc[cell]
        a[0] += c[0]; a[1] += c[1]; a[2] += c[2]; a[3] += 1
centres = [(a[0] / a[3], a[1] / a[3], a[2] / a[3]) for a in acc]

u = open(f"{case}/0/U").read()
um = re.search(r"internalField\s+(uniform\s*\([^)]*\))\s*;", u)
u = u.replace("$internalField", um.group(1))
values = "\n".join(
    "(%.17g %.17g %.17g)" % (4 + 0.5 * math.sin(20 * y) * math.cos(15 * z),
                             0.3 * math.sin(13 * z + 2 * x),
                             0.2 * math.cos(11 * y + 3 * x))
    for x, y, z in centres)
um = re.search(r"internalField\s+uniform\s*\([^)]*\)\s*;", u)
u = (u[:um.start()] + f"internalField nonuniform List<vector> {n}\n(\n{values}\n);"
     + u[um.end():])
open(f"{case}/0/U", "w").write(u)
