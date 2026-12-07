#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Block meshes for the solarLoad validation (tests/heatTransfer/solar_validation.sh):
#   solar_mesh.py fin <case-dir>
#       A 3 x 0.1 x 2 box with a thin wall-bounded fin standing on the floor
#       and fine floor cells next to the far wall, so that shadows cast from
#       a few millimetres away (where v1912 starts its shading rays) show.
#   solar_mesh.py saddle <case-dir>
#       A 6 x 1 x 2 box with a sheared block on the floor whose top is one
#       warped quad (a saddle): its shadow depends on how the quad is split
#       into triangles.
# Writes system/blockMeshDict and the 0/ fields (all walls).
import os
import sys

kind, case = sys.argv[1], sys.argv[2]
os.makedirs(case + "/system", exist_ok=True)
os.makedirs(case + "/0", exist_ok=True)
points = []
index = {}


def point(key, x, y, z):
    index[key] = len(points)
    points.append((x, y, z))


def quad(*keys):
    return "(" + " ".join(str(index[k]) for k in keys) + ")"


blocks = []
patches = {}

if kind == "fin":
    # x stations: wall, fin left, fin right, far wall; z: floor, fin top, roof.
    xs, zs = [0.0, 1.0, 1.02, 3.0], [0.0, 0.5, 2.0]
    nx, nz = [400, 8, 990], [50, 30]
    for k, y in enumerate([0.0, 0.1]):
        for j, z in enumerate(zs):
            for i, x in enumerate(xs):
                point((i, j, k), x, y, z)
    names = {"XMin": [], "XMax": [], "YMin": [], "YMax": [], "ZMin": [], "ZMax": [], "fin": []}
    for i in range(3):
        for j in range(2):
            if i == 1 and j == 0:
                continue  # the fin
            blocks.append((
                [index[(i, j, 0)], index[(i + 1, j, 0)], index[(i + 1, j, 1)], index[(i, j, 1)],
                 index[(i, j + 1, 0)], index[(i + 1, j + 1, 0)], index[(i + 1, j + 1, 1)], index[(i, j + 1, 1)]],
                (nx[i], 1, nz[j])))
            names["YMin"].append(quad((i, j, 0), (i + 1, j, 0), (i + 1, j + 1, 0), (i, j + 1, 0)))
            names["YMax"].append(quad((i, j, 1), (i, j + 1, 1), (i + 1, j + 1, 1), (i + 1, j, 1)))
            if i == 0:
                names["XMin"].append(quad((0, j, 0), (0, j + 1, 0), (0, j + 1, 1), (0, j, 1)))
            if i == 2:
                names["XMax"].append(quad((3, j, 0), (3, j, 1), (3, j + 1, 1), (3, j + 1, 0)))
            if j == 0:
                names["ZMin"].append(quad((i, 0, 0), (i, 0, 1), (i + 1, 0, 1), (i + 1, 0, 0)))
            if j == 1:
                names["ZMax"].append(quad((i, 2, 0), (i + 1, 2, 0), (i + 1, 2, 1), (i, 2, 1)))
    names["fin"] = [quad((1, 0, 0), (1, 0, 1), (1, 1, 1), (1, 1, 0)),
                    quad((2, 0, 0), (2, 1, 0), (2, 1, 1), (2, 0, 1)),
                    quad((1, 1, 0), (1, 1, 1), (2, 1, 1), (2, 1, 0))]
    patches = names
elif kind == "saddle":
    # Block corners on the floor: A(1,0) B(1.5,0) C(1.2,1) D(0.7,1); the top
    # heights 0.5 (A, C) and 0.8 (B, D) make the top a saddle whose shorter
    # diagonal is A-C.
    H, L = 2.0, 3.0
    rows = [(0.0, 1.0, 1.5, 0.5, 0.8), (1.0, 0.7, 1.2, 0.8, 0.5)]  # y, x left, x right, h left, h right
    for j, (y, xl, xr, hl, hr) in enumerate(rows):
        for c, x, h in (("w", -3.0, hl), ("l", xl, hl), ("r", xr, hr), ("e", L, hr)):
            point((c + "0", j), x, y, 0.0)
            point((c + "1", j), x, y, h)
            point((c + "2", j), x, y, H)

    def hexa(a, b, lo, hi):
        return [index[(a + lo, 0)], index[(b + lo, 0)], index[(b + lo, 1)], index[(a + lo, 1)],
                index[(a + hi, 0)], index[(b + hi, 0)], index[(b + hi, 1)], index[(a + hi, 1)]]

    blocks = [(hexa("w", "l", "0", "1"), (500, 1, 20)), (hexa("w", "l", "1", "2"), (500, 1, 30)),
              (hexa("l", "r", "1", "2"), (1, 1, 30)),
              (hexa("r", "e", "0", "1"), (60, 1, 20)), (hexa("r", "e", "1", "2"), (60, 1, 30))]
    p = lambda c, j: (c, j)  # noqa: E731
    patches = {
        "ZMin": [quad(p("w0", 0), p("w0", 1), p("l0", 1), p("l0", 0)), quad(p("r0", 0), p("r0", 1), p("e0", 1), p("e0", 0))],
        "ZMax": [quad(p(a + "2", 0), p(b + "2", 0), p(b + "2", 1), p(a + "2", 1)) for a, b in (("w", "l"), ("l", "r"), ("r", "e"))],
        "XMin": [quad(p("w0", 0), p("w1", 0), p("w1", 1), p("w0", 1)), quad(p("w1", 0), p("w2", 0), p("w2", 1), p("w1", 1))],
        "XMax": [quad(p("e0", 0), p("e0", 1), p("e1", 1), p("e1", 0)), quad(p("e1", 0), p("e1", 1), p("e2", 1), p("e2", 0))],
        "YMin": [quad(p(a + lo, 0), p(b + lo, 0), p(b + hi, 0), p(a + hi, 0))
                 for a, b, lo, hi in (("w", "l", "0", "1"), ("w", "l", "1", "2"), ("l", "r", "1", "2"), ("r", "e", "0", "1"), ("r", "e", "1", "2"))],
        "YMax": [quad(p(a + lo, 1), p(a + hi, 1), p(b + hi, 1), p(b + lo, 1))
                 for a, b, lo, hi in (("w", "l", "0", "1"), ("w", "l", "1", "2"), ("l", "r", "1", "2"), ("r", "e", "0", "1"), ("r", "e", "1", "2"))],
        "block": [quad(p("l0", 0), p("l1", 0), p("l1", 1), p("l0", 1)), quad(p("r0", 0), p("r0", 1), p("r1", 1), p("r1", 0)),
                  quad(p("l1", 0), p("l1", 1), p("r1", 1), p("r1", 0))],
    }
else:
    sys.exit("usage: solar_mesh.py fin|saddle <case-dir>")

with open(case + "/system/blockMeshDict", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n")
    f.write("convertToMeters 1;\nvertices\n(\n")
    f.write("".join(f"    ({x} {y} {z})\n" for x, y, z in points))
    f.write(");\nblocks\n(\n")
    f.write("".join(f"    hex ({' '.join(map(str, h))}) ({n[0]} {n[1]} {n[2]}) simpleGrading (1 1 1)\n"
                    for h, n in blocks))
    f.write(");\nedges ();\nboundary\n(\n")
    for name, faces in patches.items():
        f.write(f"    {name} {{ type wall; faces ( {' '.join(faces)} ); }}\n")
    f.write(");\n")


def field(name, cls, dim, internal, bc):
    with open(f"{case}/0/{name}", "w") as f:
        f.write(f"FoamFile {{ version 2.0; format ascii; class {cls}; object {name}; }}\n"
                f"dimensions {dim};\ninternalField {internal};\n"
                f"boundaryField\n{{\n    \".*\" {{ {bc} }}\n}}\n")


field("T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 300", "type fixedValue; value uniform 300;")
field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", "type noSlip;")
field("p", "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 1e5", "type calculated; value uniform 1e5;")
field("p_rgh", "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 1e5", "type fixedFluxPressure; value uniform 1e5;")
