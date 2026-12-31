#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Cases for the polyHexcoreMesh gate.

usage: poly_hexcore_cases.py sphere <case> <subdivisions>
       poly_hexcore_cases.py sheet <case> <shadow-offset>
       poly_hexcore_cases.py volume <case>
       poly_hexcore_cases.py areas <case>
       poly_hexcore_cases.py cellSizes <case> <x> <y> <z> <rmin> <rmax>
       poly_hexcore_cases.py zoneRadius <case> <cellZone>

sphere: writes <case>/constant/triSurface/sphere.obj (an icosphere of radius
0.5 at the origin) and prints its enclosed volume (divergence theorem over
the facets).
sheet: adds a thin sheet to that sphere.obj: a curved plate in front of the
sphere (a section of a cylinder) as region "plate" and its reversed copy as
region "plate-shadow", moved by <shadow-offset> along x (0: coincident, a
zero-thickness part); prints the plate's area.
areas: prints, per boundary patch, its name, number of faces, summed face
area and summed area vector.
volume: prints the total cell volume and the summed area of the sphere
patch of <case>/constant/polyMesh, computed as OpenFOAM's primitiveMesh does
(face triangles around the face average, cell pyramids around the mean of
the face centres), and checks that every cell is closed (its face area
vectors sum to zero relative to its size).
cellSizes: prints the number of cells whose centre (mean of their points)
lies between rmin and rmax from (x y z), and the largest edge of their
bounding boxes."""
import math
import os
import re
import sys


def icosphere(n):
    t = (1 + 5 ** 0.5) / 2
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    V = [tuple(x / math.sqrt(sum(y * y for y in v)) for x in v) for v in V]
    for _ in range(n):
        cache = {}
        NF = []

        def mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in cache:
                p = [(V[a][i] + V[b][i]) / 2 for i in range(3)]
                m = math.sqrt(sum(x * x for x in p))
                V.append(tuple(x / m for x in p))
                cache[k] = len(V) - 1
            return cache[k]

        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            NF += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = NF
    return [tuple(0.5 * x for x in v) for v in V], F


def body(path):
    s = open(path).read()
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    s = re.sub(r'FoamFile\s*\{[^}]*\}', '', s, count=1)
    return re.sub(r'//[^\n]*', '', s)


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


if sys.argv[1] == 'sphere':
    case, n = sys.argv[2], int(sys.argv[3])
    V, F = icosphere(n)
    d = os.path.join(case, 'constant', 'triSurface')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'sphere.obj'), 'w') as o:
        for v in V:
            o.write('v %.17g %.17g %.17g\n' % v)
        o.write('g sphere\n')
        for f in F:
            o.write('f %d %d %d\n' % tuple(i + 1 for i in f))
    vol = sum(sum(a * b for a, b in zip(V[f[0]], cross(V[f[1]], V[f[2]]))) for f in F) / 6
    print('%.17g' % vol)
elif sys.argv[1] == 'box':
    # A cube of side 0.8 (centre (0.013 0.011 0.007), off the lattice),
    # each side split into k x k squares of two triangles, in place of the
    # sphere: twelve 90-degree convex edges.
    case, k = sys.argv[2], int(sys.argv[3])
    c, h = (0.013, 0.011, 0.007), 0.4
    V, F, ids = [], [], {}

    def vid(p):
        if p not in ids:
            ids[p] = len(V)
            V.append(tuple(c[i] + h * (2.0 * p[i] / k - 1) for i in range(3)))
        return ids[p]

    for a in range(3):
        b, e = (a + 1) % 3, (a + 2) % 3
        for side in (0, k):
            for i in range(k):
                for j in range(k):
                    q = []
                    for di, dj in ((0, 0), (1, 0), (1, 1), (0, 1)):
                        p = [0, 0, 0]
                        p[a], p[b], p[e] = side, i + di, j + dj
                        q.append(vid(tuple(p)))
                    if side == 0:
                        q.reverse()
                    F += [(q[0], q[1], q[2]), (q[0], q[2], q[3])]
    d = os.path.join(case, 'constant', 'triSurface')
    with open(os.path.join(d, 'sphere.obj'), 'w') as o:
        for v in V:
            o.write('v %.17g %.17g %.17g\n' % v)
        o.write('g sphere\n')
        for f in F:
            o.write('f %d %d %d\n' % tuple(i + 1 for i in f))
    vol = sum(sum(x * y for x, y in zip(V[f[0]], cross(V[f[1]], V[f[2]]))) for f in F) / 6
    print('%.17g' % vol)
elif sys.argv[1] == 'ledge':
    # A block with a ledge narrower than the cubes: profile in x-z (a step
    # 0.04 wide and 0.28 high at x = 0.57..0.61), from y = -0.6 to 0.6, in
    # place of the sphere: two sharp edges fall in one cube.
    case = sys.argv[2]
    prof = [(-0.61, -0.59), (0.61, -0.59), (0.61, 0.13), (0.57, 0.13), (0.57, 0.41), (-0.61, 0.41), (-0.61, 0.13)]
    caps = [[0, 1, 2, 3, 6], [6, 3, 4, 5]]  # convex parts of the profile
    ys = (-0.6, 0.6)
    V = [(x, y, z) for y in ys for (x, z) in prof]
    n = len(prof)
    F = []
    for i in range(n):
        j = (i + 1) % n
        F += [(i, j, n + j), (i, n + j, n + i)]
    for c in caps:
        for k in range(1, len(c) - 1):
            F.append((c[0], c[k + 1], c[k]))
            F.append((n + c[0], n + c[k], n + c[k + 1]))
    vol = sum(sum(a * b for a, b in zip(V[f[0]], cross(V[f[1]], V[f[2]]))) for f in F) / 6
    if vol < 0:
        F = [(f[0], f[2], f[1]) for f in F]
        vol = -vol
    d = os.path.join(case, 'constant', 'triSurface')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 'sphere.obj'), 'w') as o:
        for v in V:
            o.write('v %.17g %.17g %.17g\n' % v)
        o.write('g sphere\n')
        for f in F:
            o.write('f %d %d %d\n' % tuple(i + 1 for i in f))
    print('%.17g' % vol)
elif sys.argv[1] == 'slanted':
    # Area of a patch's faces whose normal is more than 25 degrees off every
    # axis (a sharp edge cut across).
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    bnd = re.findall(r'\n\s*(\S+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);', open(d + '/boundary').read())
    for name, nf, st in bnd:
        if name != sys.argv[3]:
            continue
        total = slanted = 0.0
        for i in range(int(st), int(st) + int(nf)):
            p = [pts[q] for q in faces[i]]
            avg = tuple(sum(q[j] for q in p) / len(p) for j in range(3))
            a = [0.0, 0.0, 0.0]
            for q in range(len(p)):
                c = cross(sub(p[q], avg), sub(p[(q + 1) % len(p)], avg))
                for j in range(3):
                    a[j] += 0.5 * c[j]
            ma = math.sqrt(sum(x * x for x in a))
            total += ma
            if ma > 0 and max(abs(x) for x in a) < 0.9 * ma:
                slanted += ma
        print('%.17g %.17g' % (total, slanted))
elif sys.argv[1] == 'sheet':
    case, offset = sys.argv[2], float(sys.argv[3])
    path = os.path.join(case, 'constant', 'triSurface', 'sphere.obj')
    lines = open(path).read().splitlines()
    nv = sum(1 for x in lines if x.startswith('v '))
    na, nz = 24, 16
    V = []
    for j in range(nz + 1):
        z = -0.551 + 1.164 * j / nz
        for i in range(na + 1):
            th = math.radians(150 + 60 * i / na)
            V.append((math.cos(th), 0.9 * math.sin(th) + 0.05, z))
    F = []
    for j in range(nz):
        for i in range(na):
            a = j * (na + 1) + i
            F += [(a, a + 1, a + na + 2), (a, a + na + 2, a + na + 1)]
    with open(path, 'a') as o:
        for v in V:
            o.write('v %.17g %.17g %.17g\n' % v)
        for v in V:
            o.write('v %.17g %.17g %.17g\n' % (v[0] + offset, v[1], v[2]))
        o.write('g plate\n')
        for f in F:
            o.write('f %d %d %d\n' % tuple(nv + 1 + i for i in f))
        o.write('g plate-shadow\n')
        for f in F:
            o.write('f %d %d %d\n' % tuple(nv + len(V) + 1 + i for i in (f[0], f[2], f[1])))
    area = 0.0
    for f in F:
        n = cross(sub(V[f[1]], V[f[0]]), sub(V[f[2]], V[f[0]]))
        area += 0.5 * math.sqrt(sum(x * x for x in n))
    print('%.17g' % area)
elif sys.argv[1] == 'areas':
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    bnd = re.findall(r'\n\s*(\S+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);', open(d + '/boundary').read())
    for name, n, s in bnd:
        total, vec = 0.0, [0.0, 0.0, 0.0]
        for i in range(int(s), int(s) + int(n)):
            p = [pts[k] for k in faces[i]]
            avg = tuple(sum(q[k] for q in p) / len(p) for k in range(3))
            a = [0.0, 0.0, 0.0]
            for k in range(len(p)):
                c = cross(sub(p[k], avg), sub(p[(k + 1) % len(p)], avg))
                for j in range(3):
                    a[j] += 0.5 * c[j]
            total += math.sqrt(sum(x * x for x in a))
            for j in range(3):
                vec[j] += a[j]
        print('%s %s %.17g %.17g %.17g %.17g' % (name, n, total, vec[0], vec[1], vec[2]))
elif sys.argv[1] == 'stlArea':
    # Area of a triangulated surface (ASCII or binary STL).
    import struct
    raw = open(sys.argv[2], 'rb').read()
    tris = []
    if raw[:5] == b'solid' and b'facet' in raw[:400]:
        v = [tuple(map(float, x.split())) for x in re.findall(rb'vertex\s+(\S+\s+\S+\s+\S+)', raw)]
        tris = [v[i:i + 3] for i in range(0, len(v) - 2, 3)]
    else:
        n = struct.unpack('<I', raw[80:84])[0]
        for i in range(n):
            f = struct.unpack('<12f', raw[84 + 50 * i:84 + 50 * i + 48])
            tris.append((f[3:6], f[6:9], f[9:12]))
    print('%.17g' % sum(0.5 * math.sqrt(sum(x * x for x in cross(sub(b, a), sub(c, a)))) for a, b, c in tris))
elif sys.argv[1] == 'axisAreas':
    # Per patch: its area, and the area of its faces within 18 degrees of
    # axis k (0, 1, 2).
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    k = int(sys.argv[3])
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    bnd = re.findall(r'\n\s*(\S+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);', open(d + '/boundary').read())
    for name, nf, st in bnd:
        total = along = 0.0
        for i in range(int(st), int(st) + int(nf)):
            p = [pts[q] for q in faces[i]]
            avg = tuple(sum(q[j] for q in p) / len(p) for j in range(3))
            a = [0.0, 0.0, 0.0]
            for q in range(len(p)):
                c = cross(sub(p[q], avg), sub(p[(q + 1) % len(p)], avg))
                for j in range(3):
                    a[j] += 0.5 * c[j]
            ma = math.sqrt(sum(x * x for x in a))
            total += ma
            if ma > 0 and abs(a[k]) >= 0.95 * ma:
                along += ma
        print('%s %s %.17g %.17g' % (name, nf, total, along))
elif sys.argv[1] == 'zone':
    # The volume of the first cell zone, and of what the first face zone
    # encloses by its oriented faces (divergence theorem, positive when the
    # zone's orientation points out of it), and the face zone's area.
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    own = list(map(int, re.findall(r'-?\d+', body(d + '/owner'))))[1:]
    nei = list(map(int, re.findall(r'-?\d+', body(d + '/neighbour'))))[1:]

    def zoneList(path, key):
        b = body(path)
        m = re.search(key + r'\s+List<\w+>\s*(\d+)\s*\((.*?)\)', b, re.S)
        return [int(x) for x in m.group(2).split()]

    cells = set(zoneList(d + '/cellZones', 'cellLabels'))
    flabels = zoneList(d + '/faceZones', 'faceLabels')
    flips = zoneList(d + '/faceZones', 'flipMap')

    def geom(f):
        p = [pts[i] for i in f]
        avg = tuple(sum(q[k] for q in p) / len(p) for k in range(3))
        area = [0.0, 0.0, 0.0]
        for k in range(len(p)):
            n = cross(sub(p[k], avg), sub(p[(k + 1) % len(p)], avg))
            for j in range(3):
                area[j] += 0.5 * n[j]
        return avg, area

    # Cell zone volume: the zone's closed surface (faces between a zone
    # cell and a non-zone cell or the boundary, outward from the zone).
    vol = 0.0
    for i, f in enumerate(faces):
        a = own[i] in cells
        b = (nei[i] in cells) if i < len(nei) else False
        if a == b:
            continue
        c, n = geom(f)
        sign = 1 if a else -1
        vol += sign * sum(n[j] * c[j] for j in range(3)) / 3
    enc, area = 0.0, 0.0
    for f, fl in zip(flabels, flips):
        c, n = geom(faces[f])
        sign = -1 if fl else 1
        enc += sign * sum(n[j] * c[j] for j in range(3)) / 3
        area += math.sqrt(sum(x * x for x in n))
    print('%.17g %.17g %.17g' % (vol, enc, area))
elif sys.argv[1] == 'cellSizes':
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    x0 = tuple(float(v) for v in sys.argv[3:6])
    rmin, rmax = float(sys.argv[6]), float(sys.argv[7])
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    own = list(map(int, re.findall(r'-?\d+', body(d + '/owner'))))[1:]
    nei = list(map(int, re.findall(r'-?\d+', body(d + '/neighbour'))))[1:]
    nc = max(max(own), max(nei, default=-1)) + 1
    cp = [set() for _ in range(nc)]
    for i, c in enumerate(own):
        cp[c].update(faces[i])
    for i, c in enumerate(nei):
        cp[c].update(faces[i])
    n, big = 0, 0.0
    for c in range(nc):
        q = [pts[i] for i in cp[c]]
        cen = [sum(v[k] for v in q) / len(q) for k in range(3)]
        r = math.sqrt(sum((cen[k] - x0[k]) ** 2 for k in range(3)))
        if rmin <= r <= rmax:
            n += 1
            big = max(big, max(max(v[k] for v in q) - min(v[k] for v in q) for k in range(3)))
    print(n, big)
elif sys.argv[1] == 'zoneRadius':
    # zoneRadius <case> <cellZone>: cells of the zone, the largest distance
    # of their centres (mean of points) from the y axis, and the smallest
    # of the other cells'.
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    own = list(map(int, re.findall(r'-?\d+', body(d + '/owner'))))[1:]
    nei = list(map(int, re.findall(r'-?\d+', body(d + '/neighbour'))))[1:]
    nc = max(max(own), max(nei, default=-1)) + 1
    cp = [set() for _ in range(nc)]
    for i, c in enumerate(own):
        cp[c].update(faces[i])
    for i, c in enumerate(nei):
        cp[c].update(faces[i])
    text = open(d + '/cellZones').read()
    m = re.search(sys.argv[3] + r'\s*\{[^}]*?cellLabels\s+List<label>\s+\d+\s*\(([\d\s]*)\)', text)
    zone = set(map(int, m.group(1).split())) if m else set()
    rin, rout = 0.0, 1e300
    for c in range(nc):
        q = [pts[i] for i in cp[c]]
        x = sum(v[0] for v in q) / len(q)
        z = sum(v[2] for v in q) / len(q)
        r = math.hypot(x, z)
        if c in zone:
            rin = max(rin, r)
        else:
            rout = min(rout, r)
    print(len(zone), rin, rout)
elif sys.argv[1] == 'volume':
    d = os.path.join(sys.argv[2], 'constant', 'polyMesh')
    pts = [tuple(map(float, x.split())) for x in re.findall(r'\(([-\d.eE+ ]+)\)', body(d + '/points'))]
    faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
    own = list(map(int, re.findall(r'-?\d+', body(d + '/owner'))))[1:]
    nei = list(map(int, re.findall(r'-?\d+', body(d + '/neighbour'))))[1:]
    bnd = re.findall(r'\n\s*(\S+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);', open(d + '/boundary').read())
    nc = max(max(own), max(nei, default=-1)) + 1
    fc, fa = [], []
    for f in faces:
        p = [pts[i] for i in f]
        avg = tuple(sum(q[k] for q in p) / len(p) for k in range(3))
        area = [0.0, 0.0, 0.0]
        cen = [0.0, 0.0, 0.0]
        w = 0.0
        for k in range(len(p)):
            n = cross(sub(p[k], avg), sub(p[(k + 1) % len(p)], avg))
            m = math.sqrt(sum(x * x for x in n))
            for j in range(3):
                area[j] += 0.5 * n[j]
                cen[j] += m * (p[k][j] + p[(k + 1) % len(p)][j] + avg[j]) / 3
            w += m
        fc.append(tuple(c / w for c in cen) if w > 0 else avg)
        fa.append(area)
    est = [[0.0, 0.0, 0.0, 0] for _ in range(nc)]
    asum = [[0.0, 0.0, 0.0, 0.0] for _ in range(nc)]
    for i, c in enumerate(own):
        for j in range(3):
            est[c][j] += fc[i][j]
            asum[c][j] += fa[i][j]
        est[c][3] += 1
        asum[c][3] += math.sqrt(sum(x * x for x in fa[i]))
    for i, c in enumerate(nei):
        for j in range(3):
            est[c][j] += fc[i][j]
            asum[c][j] -= fa[i][j]
        est[c][3] += 1
        asum[c][3] += math.sqrt(sum(x * x for x in fa[i]))
    vol = 0.0
    for i, c in enumerate(own):
        ce = [est[c][j] / est[c][3] for j in range(3)]
        vol += sum(fa[i][j] * (fc[i][j] - ce[j]) for j in range(3)) / 3
    for i, c in enumerate(nei):
        ce = [est[c][j] / est[c][3] for j in range(3)]
        vol -= sum(fa[i][j] * (fc[i][j] - ce[j]) for j in range(3)) / 3
    openness = max(math.sqrt(sum(x * x for x in a[:3])) / a[3] for a in asum)
    sphereArea = 0.0
    for name, n, s in bnd:
        if name == 'sphere':
            sphereArea = sum(math.sqrt(sum(x * x for x in fa[i])) for i in range(int(s), int(s) + int(n)))
    print('%.17g %.17g %.3g' % (vol, sphereArea, openness))
