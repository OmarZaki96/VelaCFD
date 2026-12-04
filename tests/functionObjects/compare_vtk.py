#!/usr/bin/env python3
# Compares the VTK XML files of a vtkWrite function object (VelaCFD vs
# OpenFOAM): the same files, the same XML lines outside the data, the same
# points, offsets and cell types, each cell made of the same points (the
# vertex order of a shape may differ) with a positive volume in VTK's
# convention, and field values within a relative tolerance (Float32 data).
# usage: compare_vtk.py <vela postProcessing/<name>> <openfoam postProcessing/<name>> <tol>
#        [<vela case name> <openfoam case name>]  (file names start with the case name)
import base64
import os
import re
import struct
import sys

import numpy as np

ARRAY = re.compile(r"(<DataArray [^>]*>)\n(.*?)(\s*</DataArray>)", re.S)


RENAME = None  # (vela case name, OpenFOAM case name)


def read(path):
    s = open(path).read()
    return s.replace(RENAME[0], RENAME[1]) if RENAME else s


def parse(path):
    s = read(path)
    arrays = {}
    section = None
    skeleton = []
    pos = 0
    for m in ARRAY.finditer(s):
        skeleton.append(s[pos:m.start()])
        skeleton.append(m.group(1))
        pos = m.end()
        head = m.group(1)
        t = re.search(r"type='(\w+)'", head).group(1)
        name = re.search(r"Name='([^']*)'", head).group(1)
        fmt = re.search(r"format='(\w+)'", head).group(1)
        nc = re.search(r"NumberOfComponents='(\d+)'", head)
        nc = int(nc.group(1)) if nc else 1
        before = s[:m.start()]
        section = max(("PointData", "CellData", "Points", "Cells", "Polys", "FieldData"),
                      key=lambda k: before.rfind("<" + k + ">"))
        body = m.group(2)
        if fmt == "ascii":
            v = np.array(body.split(), dtype=float)
        else:
            raw = base64.b64decode(body.strip())
            n = struct.unpack("<Q", raw[:8])[0]
            dt = {"Float32": "<f4", "Float64": "<f8", "Int32": "<i4", "Int64": "<i8", "UInt8": "u1"}[t]
            v = np.frombuffer(raw[8:8 + n], dtype=dt).astype(float)
        arrays[(section, name)] = v.reshape(-1, nc) if nc > 1 else v
    skeleton.append(s[pos:])
    return "".join(skeleton), arrays


def cells(a, key):
    con = a[(key, "connectivity")].astype(int)
    off = a[(key, "offsets")].astype(int)
    start = np.concatenate([[0], off[:-1]])
    return [con[s:e] for s, e in zip(start, off)]


def tet(a, b, c, d):
    return np.dot(np.cross(b - a, c - a), d - a) / 6


def volume(P, t, c):
    p = P[c]
    if t == 10:
        return tet(*p)
    if t == 14:
        return tet(p[0], p[1], p[2], p[4]) + tet(p[0], p[2], p[3], p[4])
    if t == 13:  # wedge: (0 1 2) points away from (3 4 5)
        m = p.mean(0)
        faces = [[0, 1, 2], [3, 5, 4], [0, 3, 4, 1], [1, 4, 5, 2], [2, 5, 3, 0]]
    else:  # hexahedron
        m = p.mean(0)
        faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    v = 0
    for f in faces:  # outward faces, split about their mean
        fc = p[f].mean(0)
        for i in range(len(f)):
            v += tet(m, fc, p[f[i]], p[f[(i + 1) % len(f)]])
    return v


def main():
    global RENAME
    vela, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    if len(sys.argv) > 5:
        RENAME = (sys.argv[4], sys.argv[5])
    ok = True
    files = sorted(os.path.relpath(os.path.join(d, f), ref) for d, _, fs in os.walk(ref) for f in fs)
    for rel in files:
        vrel = rel.replace(RENAME[1] + "_", RENAME[0] + "_").replace(RENAME[1] + ".", RENAME[0] + ".") if RENAME else rel
        vp, rp = os.path.join(vela, vrel), os.path.join(ref, rel)
        if not os.path.exists(vp):
            print(f"  {rel}: missing in VelaCFD output  FAILED")
            ok = False
            continue
        if rel.endswith(".series"):
            same = read(vp) == open(rp).read()
            print(f"  {rel}: {'OK' if same else 'differs  FAILED'}")
            ok &= same
            continue
        sv, av = parse(vp)
        sr, ar = parse(rp)
        if sv != sr:
            print(f"  {rel}: XML lines differ  FAILED")
            for x, y in zip(sv.splitlines(), sr.splitlines()):
                if x != y:
                    print(f"    vela: {x}\n    ref:  {y}")
                    break
            ok = False
            continue
        worst = 0.0
        for key, r in ar.items():
            v = av[key]
            if key[1] == "connectivity":
                continue
            if v.shape != r.shape:
                print(f"  {rel}: {key[1]} shape {v.shape} vs {r.shape}  FAILED")
                ok = False
                continue
            if key[0] in ("Points", "Cells", "Polys") or key[1] in ("cellID", "patchID", "TimeValue"):
                if not np.array_equal(v, r):
                    print(f"  {rel}: {key[1]} differs  FAILED")
                    ok = False
            else:
                scale = max(np.abs(r).max(), 1e-30)
                worst = max(worst, np.abs(v - r).max() / scale)
        for kind in ("Cells", "Polys"):
            if (kind, "connectivity") not in ar:
                continue
            cv, cr = cells(av, kind), cells(ar, kind)
            if kind == "Polys":
                same = all(np.array_equal(x, y) for x, y in zip(cv, cr))
            else:
                same = all(sorted(x) == sorted(y) for x, y in zip(cv, cr))
                P = av[("Points", "Points")].astype(float)
                types = av[("Cells", "types")].astype(int)
                bad = sum(volume(P, t, c) <= 0 for t, c in zip(types, cv))
                if bad:
                    print(f"  {rel}: {bad} cells with non-positive volume  FAILED")
                    ok = False
            if not same:
                print(f"  {rel}: {kind} connectivity differs  FAILED")
                ok = False
        status = "OK" if worst <= tol else "FAILED"
        ok &= worst <= tol
        print(f"  {rel}: {status} (max relative difference {worst:.1e})")
    sys.exit(0 if ok else 1)


main()
