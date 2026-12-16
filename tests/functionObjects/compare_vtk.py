#!/usr/bin/env python3
# Compares the VTK XML files of a vtkWrite function object (VelaCFD vs
# OpenFOAM): the same files, the same XML lines outside the data, the same
# points, offsets and cell types, each cell made of the same points (the
# vertex order of a shape may differ) with a positive volume in VTK's
# convention, and field values within a relative tolerance (Float32 data).
# usage: compare_vtk.py <vela postProcessing/<name>> <openfoam postProcessing/<name>> <tol>
#        [<vela case name> <openfoam case name> [clouds]]  (file names start with the case name)
# clouds (vtkCloud files): the points are compared within the tolerance
# (parcel positions are computed values), Int32 data exactly.
import base64
import os
import re
import struct
import sys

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
        section = max(("PointData", "CellData", "Points", "Cells", "Polys", "Verts", "FieldData"),
                      key=lambda k: before.rfind("<" + k + ">"))
        body = m.group(2)
        if fmt == "ascii":
            v = [float(x) for x in body.split()]
        else:
            raw = base64.b64decode(body.strip())
            n = struct.unpack("<Q", raw[:8])[0]
            code = {"Float32": "f", "Float64": "d", "Int32": "i", "Int64": "q", "UInt8": "B"}[t]
            size = struct.calcsize(code)
            v = [float(x) for x in struct.unpack("<%d%s" % (n // size, code), raw[8:8 + n])]
        arrays[(section, name)] = (v, nc, t)
    skeleton.append(s[pos:])
    return "".join(skeleton), arrays


def cells(a, key):
    con = [int(x) for x in a[(key, "connectivity")][0]]
    off = [int(x) for x in a[(key, "offsets")][0]]
    start = [0] + off[:-1]
    return [con[s:e] for s, e in zip(start, off)]


def sub(a, b):
    return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]


def tet(a, b, c, d):
    u, v, w = sub(b, a), sub(c, a), sub(d, a)
    x = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return (x[0] * w[0] + x[1] * w[1] + x[2] * w[2]) / 6


def mean(pts):
    return [sum(q[i] for q in pts) / len(pts) for i in range(3)]


def volume(P, t, c):
    p = [P[i] for i in c]
    if t == 10:
        return tet(*p)
    if t == 14:
        return tet(p[0], p[1], p[2], p[4]) + tet(p[0], p[2], p[3], p[4])
    if t == 13:  # wedge: (0 1 2) points away from (3 4 5)
        m = mean(p)
        faces = [[0, 1, 2], [3, 5, 4], [0, 3, 4, 1], [1, 4, 5, 2], [2, 5, 3, 0]]
    else:  # hexahedron
        m = mean(p)
        faces = [[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]]
    v = 0
    for f in faces:  # outward faces, split about their mean
        fc = mean([p[i] for i in f])
        for i in range(len(f)):
            v += tet(m, fc, p[f[i]], p[f[(i + 1) % len(f)]])
    return v


def main():
    global RENAME
    vela, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    if len(sys.argv) > 5:
        RENAME = (sys.argv[4], sys.argv[5])
    clouds = len(sys.argv) > 6 and sys.argv[6] == "clouds"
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
            if key[1] == "connectivity":
                continue
            if key not in av or len(av[key][0]) != len(r[0]) or av[key][1] != r[1]:
                print(f"  {rel}: {key[1]} size differs  FAILED")
                ok = False
                continue
            t = av[key][2]
            v, r = av[key][0], r[0]
            if clouds and key[0] == "Points" and r:
                scale = max(max(abs(x) for x in r), 1e-30)
                worst = max(worst, max(abs(x - y) for x, y in zip(v, r)) / scale)
            elif clouds and t == "Int32":
                if v != r:
                    print(f"  {rel}: {key[1]} differs  FAILED")
                    ok = False
            elif key[0] in ("Points", "Cells", "Polys") or key[1] in ("cellID", "patchID", "TimeValue"):
                if v != r:
                    print(f"  {rel}: {key[1]} differs  FAILED")
                    ok = False
            elif r:
                scale = max(max(abs(x) for x in r), 1e-30)
                worst = max(worst, max(abs(x - y) for x, y in zip(v, r)) / scale)
        for kind in ("Cells", "Polys"):
            if (kind, "connectivity") not in ar:
                continue
            cv, cr = cells(av, kind), cells(ar, kind)
            if kind == "Polys":
                same = cv == cr
            else:
                same = all(sorted(x) == sorted(y) for x, y in zip(cv, cr))
                flat = av[("Points", "Points")][0]
                P = [flat[i:i + 3] for i in range(0, len(flat), 3)]
                types = [int(x) for x in av[("Cells", "types")][0]]
                # Polyhedra (42): their face streams are compared exactly above.
                bad = sum(t != 42 and volume(P, t, c) <= 0 for t, c in zip(types, cv))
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
