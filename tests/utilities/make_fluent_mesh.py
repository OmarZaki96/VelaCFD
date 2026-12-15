#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic ASCII Fluent mesh for the fluentMeshToFoam gate.

usage: make_fluent_mesh.py <out.msh> <3d|tet|2d> [mixedFaces] [mixedCells] [tgrid] [noSym] [interiorBoundary]

3d: a unit box of 4x4x4 blocks made of hexahedra, a column of prisms and
blocks split into six pyramids; tet: every block split into six
tetrahedra; 2d: a 6x4 grid of quadrilaterals with every third one split
into two triangles. Two cell zones (x < 0.5 and x > 0.5, numbered zone by
zone), face zones interior (two: the x = 0.5 plane is its own zone),
velocity-inlet (x = 0), pressure-outlet (x = 1), wall (y faces) and
symmetry (z faces, 3d). mixedFaces/mixedCells write element type 0 groups
with per-face node counts / a cell type list; tgrid writes cell group
headers without the element type (TGrid files); noSym leaves the z faces
out of every zone; interiorBoundary declares the outlet zone interior."""
import sys
out, mode = sys.argv[1], sys.argv[2]
opt = set(sys.argv[3:])
pts = {}
def P(*x):
    k = tuple(round(c, 9) for c in x)
    if k not in pts: pts[k] = len(pts) + 1
    return pts[k]
cells = []  # (fluent type, faces outward (lists), zone)
HEXF = [[0,4,7,3],[1,2,6,5],[0,1,5,4],[3,7,6,2],[0,3,2,1],[4,5,6,7]]
PRF = [[0,2,1],[3,4,5],[0,3,5,2],[1,2,5,4],[0,1,4,3]]
PYF = [[0,3,2,1],[0,4,3],[3,4,2],[1,2,4],[0,1,4]]
TETF = [[1,2,3],[0,3,2],[0,1,3],[0,2,1]]
def vol(t4):
    q = {v: k for k, v in pts.items()}
    a, b, c, d = (q[x] for x in t4)
    u = [b[i] - a[i] for i in range(3)]; v = [c[i] - a[i] for i in range(3)]; w = [d[i] - a[i] for i in range(3)]
    return u[0]*(v[1]*w[2]-v[2]*w[1]) - u[1]*(v[0]*w[2]-v[2]*w[0]) + u[2]*(v[0]*w[1]-v[1]*w[0])
def add(t, n, F, z): cells.append((t, [[n[i] for i in f] for f in F], z))
if mode == '2d':
    NX, NY, h = 6, 4, 1.0 / 6
    for zone in (1, 2):
        for j in range(NY):
            for i in range(NX):
                if (i < 3) != (zone == 1): continue
                a, b, c, d = P(i*h, j*h), P((i+1)*h, j*h), P((i+1)*h, (j+1)*h), P(i*h, (j+1)*h)
                # 2-D faces are edges; outward from the owner = clockwise in xy
                if (i + j) % 3 == 1:
                    cells.append((1, [[a, c], [c, b], [b, a]], zone))
                    cells.append((1, [[a, d], [d, c], [c, a]], zone))
                else:
                    cells.append((3, [[a, d], [d, c], [c, b], [b, a]], zone))
else:
    N, h = 4, 0.25
    for zone in (1, 2):
        for k in range(N):
            for j in range(N):
                for i in range(N):
                    if (i < 2) != (zone == 1): continue
                    c8 = [(i,j,k),(i+1,j,k),(i+1,j+1,k),(i,j+1,k),(i,j,k+1),(i+1,j,k+1),(i+1,j+1,k+1),(i,j+1,k+1)]
                    n = [P(a*h, b*h, c*h) for a, b, c in c8]
                    if mode == 'tet':
                        for a, b in ((1, 2), (1, 5), (3, 2), (3, 7), (4, 5), (4, 7)):
                            t4 = [n[0], n[a], n[b], n[6]]
                            if vol(t4) < 0: t4[1], t4[2] = t4[2], t4[1]
                            add(2, t4, TETF, zone)
                    elif i == 3 and j == 1:
                        add(6, [n[0], n[1], n[2], n[4], n[5], n[6]], PRF, zone)
                        add(6, [n[0], n[2], n[3], n[4], n[6], n[7]], PRF, zone)
                    elif (i + j + k) % 5 == 2:
                        c = P((i+.5)*h, (j+.5)*h, (k+.5)*h)
                        for q in [[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]:
                            add(5, [n[x] for x in q[::-1]] + [c], PYF, zone)
                    else:
                        add(4, n, HEXF, zone)
dim = 2 if mode == '2d' else 3
coord = {v: k for k, v in pts.items()}
faces = {}  # key -> [face as owner (c1) sees it, c1, c0]
for ci, (t, fl, z) in enumerate(cells, 1):
    for f in fl:
        key = tuple(sorted(f))
        if key in faces: faces[key][2] = ci
        else: faces[key] = [f, ci, 0]
L = 1.0
groups = {}
for key, (f, c1, c0) in faces.items():
    xs = [coord[p] for p in f]
    on = lambda d, v: all(abs(x[d] - v) < 1e-9 for x in xs)
    if c0:
        g = 'baffle' if on(0, 0.5) else 'interior'
        # Fluent: right-hand normal towards c0; the owner (c1) sees it outwards
        groups.setdefault(g, []).append((f, c0, c1))
    else:
        if on(0, 0): g = 'inlet'
        elif on(0, L): g = 'outlet'
        elif on(1, 0) or on(1, L): g = 'walls'
        else: g = 'sym'
        # boundary: c1 = 0, the face points into the domain (towards c0)
        groups.setdefault(g, []).append((f[::-1], c1, 0))
zones = [('interior', 3, 'interior', 2), ('baffle', 4, 'interior', 2), ('inlet', 5, 'velocity-inlet', 10),
         ('outlet', 6, 'interior' if 'interiorBoundary' in opt else 'pressure-outlet', 5), ('walls', 17, 'wall', 3),
         ('sym', 8, 'symmetry', 7)]
o = open(out, 'w')
o.write('(0 "synthetic mesh for the VelaCFD fluentMeshToFoam gate")\n(1 "VelaCFD test (generator)")\n')
o.write('(0 "Dimensions:")\n(2 %d)\n' % dim)
nf = sum(len(v) for v in groups.values())
o.write('(10 (0 1 %x 0 %d))\n(13 (0 1 %x 0))\n(12 (0 1 %x 0))\n' % (len(pts), dim, nf, len(cells)))
o.write('(10 (1 1 %x 1 %d) (\n' % (len(pts), dim))
for k, v in sorted(pts.items(), key=lambda kv: kv[1]):
    o.write(' '.join('%.12g' % c for c in k[:dim]) + '\n')
o.write('))\n')
start = 1
for name, zid, typ, bc in zones:
    fl = groups.get(name, [])
    if not fl: continue
    ftype = 0 if 'mixedFaces' in opt else len(fl[0][0])
    if ftype and any(len(f) != ftype for f, _, _ in fl): ftype = 0
    o.write('(13 (%x %x %x %x %x)(\n' % (zid, start, start + len(fl) - 1, bc, ftype))
    for f, c0, c1 in fl:
        o.write(('%x ' % len(f) if ftype == 0 else '') + ' '.join('%x' % p for p in f) + ' %x %x\n' % (c0, c1))
    o.write('))\n')
    start += len(fl)
cstart = 1
for z in (1, 2):
    zc = [c for c in cells if c[2] == z]
    types = {c[0] for c in zc}
    end = cstart + len(zc) - 1
    if 'tgrid' in opt and dim == 2 and types == {1}:
        o.write('(12 (%x %x %x 1))\n' % (z, cstart, end))
    elif 'mixedCells' in opt or len(types) > 1:
        o.write('(12 (%x %x %x 1 0)(\n' % (z, cstart, end))
        tl = [str(c[0]) for c in zc]
        for i in range(0, len(tl), 10): o.write(' ' + ' '.join(tl[i:i + 10]) + '\n')
        o.write('))\n')
    else:
        o.write('(12 (%x %x %x 1 %x))\n' % (z, cstart, end, types.pop()))
    cstart = end + 1
for name, zid, typ, bc in zones:
    if name == 'sym' and 'noSym' in opt: continue
    o.write('(45 (%d %s %s-%d)())\n' % (zid, typ, name, zid))
o.write('(45 (1 fluid left)())\n(45 (2 fluid right)())\n')
print(out, len(pts), 'points', len(cells), 'cells', nf, 'faces')
