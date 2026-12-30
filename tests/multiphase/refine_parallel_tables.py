#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Position-keyed tables of a refined, moved processor mesh, for gates whose
# decomposed runs number the refined processor meshes differently from
# OpenFOAM (the cells and points are the same):
#   refine_parallel_tables.py dump <processor dir> <time> <out.gz> field...
#     writes one line per cell: its centre (the mean of its points) and the
#     fields' values, then one line per point: its position and its points0
#     entry, both sorted by position;
#   refine_parallel_tables.py check <processor dir> <time> <ref.gz> <tol> field...
#     compares the processor's tables with a dumped reference: the same
#     cells and points (positions to 1e-9 of the box), points0 to 1e-12,
#     every field to tol times its largest magnitude. Exit code 0 when all
#     pass.
import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvers"))
from compare_fields import read_internal  # noqa: E402
from compare_refined import read_faces, read_labels, read_points  # noqa: E402


def tables(case, time, fields):
    d = f"{case}/{time}/polyMesh"
    pts = read_points(f"{d}/points")
    p0 = read_points(f"{d}/points0")
    faces, own, nbr = read_faces(f"{d}/faces"), read_labels(f"{d}/owner"), read_labels(f"{d}/neighbour")
    ncells = max(max(own), max(nbr, default=-1)) + 1
    cell_pts = [set() for _ in range(ncells)]
    for f, c in enumerate(own):
        cell_pts[c].update(faces[f])
    for f, c in enumerate(nbr):
        cell_pts[c].update(faces[f])
    centres = [tuple(sum(pts[i][k] for i in s) / len(s) for k in range(3)) for s in cell_pts]
    values = []
    for name in fields:
        v = read_internal(f"{case}/{time}/{name}")
        values.append(v * ncells if len(v) == 1 else v)
    widths = [len(v[0]) for v in values]
    cells = sorted(
        (tuple(round(x, 9) for x in centres[c]), [x for v in values for x in v[c]]) for c in range(ncells))
    points = sorted((tuple(round(x, 9) for x in pts[i]), list(p0[i])) for i in range(len(pts)))
    return cells, points, widths


def dump(case, time, out, fields):
    cells, points, widths = tables(case, time, fields)
    with gzip.open(out, "wt") as f:
        f.write(f"{len(cells)} {len(points)} {' '.join(f'{n}:{w}' for n, w in zip(fields, widths))}\n")
        for k, v in cells:
            f.write(" ".join(repr(x) for x in (*k, *v)) + "\n")
        for k, v in points:
            f.write(" ".join(repr(x) for x in (*k, *v)) + "\n")


def check(case, time, ref, tol, fields):
    with gzip.open(ref, "rt") as f:
        head = f.readline().split()
        nc, npts = int(head[0]), int(head[1])
        names = [h.split(":")[0] for h in head[2:]]
        rows = [[float(x) for x in line.split()] for line in f]
    if names != fields:
        print(f"  reference fields {names}, asked {fields}  FAILED")
        return 1
    cells, points, widths = tables(case, time, fields)
    if len(cells) != nc or len(points) != npts:
        print(f"  {len(cells)} cells, {len(points)} points vs {nc}, {npts}  FAILED")
        return 1
    ok = True
    pos = max(max(abs(a - b) for a, b in zip(k, r[:3])) for (k, _), r in zip(cells + points, rows))
    if pos > 1e-9:
        print(f"  cell centres / points: max |diff| = {pos:.3e}  FAILED")
        return 1
    d0 = max(max(abs(a - b) for a, b in zip(v, r[3:])) for (_, v), r in zip(points, rows[nc:]))
    print(f"  points0: max |diff| = {d0:.3e}" + ("" if d0 <= 1e-12 else "  FAILED"))
    ok = ok and d0 <= 1e-12
    col = 0
    for name, width in zip(fields, widths):
        a = [v[col:col + width] for _, v in cells]
        b = [r[3 + col:3 + col + width] for r in rows[:nc]]
        col += width
        mag = max((abs(x) for r in b for x in r), default=0.0) or 1.0
        err = max((abs(x - y) for u, v in zip(a, b) for x, y in zip(u, v)), default=0.0)
        good = err <= tol * mag
        ok = ok and good
        print(f"  {name}: max |diff| = {err:.3e} (max |ref| = {mag:.3e}, rel {err / mag:.2e})" + ("" if good else "  FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "dump":
        dump(sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5:])
    elif mode == "check":
        sys.exit(check(sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5]), sys.argv[6:]))
    else:
        sys.exit("usage: refine_parallel_tables.py dump|check ...")
