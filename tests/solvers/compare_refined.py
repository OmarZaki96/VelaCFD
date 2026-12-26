#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare fields of two runs with adaptive mesh refinement, whose meshes
# have the same cells and faces but may number them differently:
#   compare_refined.py <caseA> <timeA> <caseB> <timeB> <rtol> field...
# Each time uses the newest <time>/polyMesh at or before it (else
# constant/polyMesh), with the newest points (a moving mesh). Cells are
# matched by the mean of their points, faces by the mean of theirs; fluxes
# (surfaceScalarFields) change sign where the
# two meshes orient a face differently. The meshes must have the same cells
# (the check fails otherwise), and every field's largest difference must be
# below rtol times the largest magnitude in B. Exit code 0 when all pass.
# With --part first, A is one processor of a decomposed run and B the whole
# (undecomposed) case: A's cells and internal faces are matched into B's.
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_fields import read_internal  # noqa: E402


def body(path):
    with open(path) as f:
        s = f.read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//[^\n]*", "", s)
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", s)
    return int(m.group(1)), s[m.end():]


def read_labels(path):
    n, s = body(path)
    return [int(x) for x in s[: s.index(")")].split()[:n]]


def read_points(path):
    n, s = body(path)
    return [tuple(float(x) for x in t.split()) for t in re.findall(r"\(([^()]*)\)", s)[:n]]


def read_faces(path):
    n, s = body(path)
    return [[int(x) for x in t.split()] for t in re.findall(r"\d+\s*\(([^()]*)\)", s)[:n]]


def mesh_dir(case, time, name="faces"):
    best = None
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t <= float(time) * (1 + 1e-12) + 1e-300 and os.path.exists(f"{case}/{d}/polyMesh/{name}"):
            if best is None or t > best[0]:
                best = (t, d)
    return f"{case}/{best[1]}/polyMesh" if best else f"{case}/constant/polyMesh"


def key(pts, ids, scale):
    n = len(ids)
    return tuple(round(sum(pts[i][k] for i in ids) / n / scale, 7) for k in range(3))


def geometry(case, time, scale=None):
    d = mesh_dir(case, time)
    # A moving mesh writes its points at every write time, the faces only
    # after a topology change.
    pts, faces = read_points(f"{mesh_dir(case, time, 'points')}/points"), read_faces(f"{d}/faces")
    own, nbr = read_labels(f"{d}/owner"), read_labels(f"{d}/neighbour")
    lo = [min(p[k] for p in pts) for k in range(3)]
    hi = [max(p[k] for p in pts) for k in range(3)]
    if scale is None:
        scale = max(h - l for h, l in zip(hi, lo)) or 1.0
    ncells = max(max(own), max(nbr, default=-1)) + 1
    cellPts = [set() for _ in range(ncells)]
    for f, c in enumerate(own):
        cellPts[c].update(faces[f])
    for f, c in enumerate(nbr):
        cellPts[c].update(faces[f])
    cells = [key(pts, list(s), scale) for s in cellPts]
    fkeys = [key(pts, faces[f], scale) for f in range(len(nbr))]
    return cells, fkeys, own, scale


def main():
    args = sys.argv[1:]
    part = bool(args) and args[0] == "--part"
    if part:
        args = args[1:]
    a, ta, b, tb, rtol = args[0], args[1], args[2], args[3], float(args[4])
    cb, fb, ob, scale = geometry(b, tb)
    ca, fa, oa, _ = geometry(a, ta, scale if part else None)
    if not part and (len(ca) != len(cb) or len(fa) != len(fb)):
        print(f"  mesh: {len(ca)} cells, {len(fa)} internal faces vs {len(cb)}, {len(fb)}  FAILED")
        return 1
    def lookup(table, k):
        # A position on a rounding boundary: the neighbouring keys too.
        i = table.get(k, -1)
        if i >= 0:
            return i
        for dx in (-1e-7, 0, 1e-7):
            for dy in (-1e-7, 0, 1e-7):
                for dz in (-1e-7, 0, 1e-7):
                    i = table.get((round(k[0] + dx, 7), round(k[1] + dy, 7), round(k[2] + dz, 7)), -1)
                    if i >= 0:
                        return i
        return -1

    ib = {k: i for i, k in enumerate(cb)}
    cellMap = [lookup(ib, k) for k in ca]
    jb = {k: i for i, k in enumerate(fb)}
    faceMap = [lookup(jb, k) for k in fa]
    if min(cellMap) < 0 or min(faceMap) < 0:
        print(f"  mesh: {cellMap.count(-1)} cells, {faceMap.count(-1)} faces without a match  FAILED")
        return 1
    print(f"  mesh: {len(ca)} cells, all matched")
    ok = True
    for name in args[5:]:
        A, B = read_internal(f"{a}/{ta}/{name}"), read_internal(f"{b}/{tb}/{name}")
        if len(A) == len(ca) and len(B) == len(cb):
            pairs = [(A[i], B[j]) for i, j in enumerate(cellMap)]
        elif len(A) >= len(fa) and len(B) >= len(fb) and (part or len(A) == len(fa)):
            # A flux changes sign where the owner cells differ.
            with open(f"{a}/{ta}/{name}") as f:
                flux = re.search(r"class\s+surfaceScalarField", f.read(2000)) is not None
            pairs = []
            for i, j in enumerate(faceMap):
                s = -1.0 if flux and cellMap[oa[i]] != ob[j] else 1.0
                pairs.append(([s * x for x in A[i]], B[j]))
        elif len(A) == 1 and len(B) == 1:
            pairs = [(A[0], B[0])]
        else:
            print(f"  {name}: size {len(A)} vs {len(B)}  FAILED")
            ok = False
            continue
        ref = max((abs(x) for _, v in pairs for x in v), default=0.0) or 1.0
        err = max((abs(x - y) for u, v in pairs for x, y in zip(u, v)), default=0.0)
        good = err <= rtol * ref
        ok = ok and good
        print(f"  {name}: max |diff| = {err:.3e} (max |ref| = {ref:.3e}, rel {err / ref:.2e})" + ("" if good else "  FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
