#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic ANSYS input file for the ansysToFoam gate.

usage: make_ansys_mesh.py <out.ans> [tet]

A unit box of 4x4x4 blocks: hexahedra, a column of prisms and blocks split
into six pyramids (tet: every block split into six tetrahedra), written as
8-node EN elements (degenerate for prisms, pyramids and tetrahedra). Node
and element numbers have gaps and some nodes are unused. ET lines name
element types LEFT, RIGHT and SPARE (unused); the first cells come before
any TYPE line. SFE pressure faces: 1 on x = 0, 2 on x = 1, 3 on the y
faces, 5 on the internal plane x = 0.5 (patch4 stays empty); the z faces
are in no SFE set (defaultFaces)."""
import sys
out = sys.argv[1]; tet = 'tet' in sys.argv[2:]
pts = {}
def P(x, y, z):
    k = (round(x, 9), round(y, 9), round(z, 9))
    if k not in pts: pts[k] = 10 + 2 * len(pts)
    return pts[k]
# OpenFOAM model faces and v1912's ANSYS face number -> model face tables
FACES = {4: [[1,2,3],[0,3,2],[0,1,3],[0,2,1]],
         6: [[0,2,1],[3,4,5],[0,3,5,2],[1,2,5,4],[0,1,4,3]],
         5: [[0,3,2,1],[0,4,3],[3,4,2],[1,2,4],[0,1,4]],
         8: [[0,4,7,3],[1,2,6,5],[0,1,5,4],[3,7,6,2],[0,3,2,1],[4,5,6,7]]}
INDEX = {4: [3, 2, 0, -1, 1, -1], 5: [0, 4, 3, -1, 2, 1], 6: [4, 2, 1, 3, 0, 5]}
cells = []  # (en labels (8), shape points, ansys type)
def add(kind, n, typ):
    if kind == 8: en = n
    elif kind == 6: en = [n[0], n[1], n[2], n[2], n[3], n[4], n[5], n[5]]
    elif kind == 5: en = n[:4] + [n[4]] * 4
    else: en = [n[0], n[1], n[2], n[2]] + [n[3]] * 4
    cells.append((kind, n, en, typ))
def vol(t4):
    q = {v: k for k, v in pts.items()}
    a, b, c, d = (q[x] for x in t4)
    u = [b[i] - a[i] for i in range(3)]; v = [c[i] - a[i] for i in range(3)]; w = [d[i] - a[i] for i in range(3)]
    return u[0]*(v[1]*w[2]-v[2]*w[1]) - u[1]*(v[0]*w[2]-v[2]*w[0]) + u[2]*(v[0]*w[1]-v[1]*w[0])
N, h = 4, 0.25
for k in range(N):
    for j in range(N):
        for i in range(N):
            typ = -1 if (k == 0 and j == 0 and i < 2) else (1 if i < 2 else 2)
            c8 = [(i,j,k),(i+1,j,k),(i+1,j+1,k),(i,j+1,k),(i,j,k+1),(i+1,j,k+1),(i+1,j+1,k+1),(i,j+1,k+1)]
            n = [P(a*h, b*h, c*h) for a, b, c in c8]
            if tet:
                for a, b in ((1, 2), (1, 5), (3, 2), (3, 7), (4, 5), (4, 7)):
                    t4 = [n[0], n[a], n[b], n[6]]
                    if vol(t4) < 0: t4[1], t4[2] = t4[2], t4[1]
                    add(4, t4, typ)
            elif i == 3 and j == 1:
                add(6, [n[0], n[1], n[2], n[4], n[5], n[6]], typ)
                add(6, [n[0], n[2], n[3], n[4], n[6], n[7]], typ)
            elif (i + j + k) % 5 == 2:
                c = P((i+.5)*h, (j+.5)*h, (k+.5)*h)
                for q in [[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]]:
                    add(5, [n[x] for x in q[::-1]] + [c], typ)
            else:
                add(8, n, typ)
for x in range(3): P(5 + x, 5, 5)  # unused nodes
coord = {v: k for k, v in pts.items()}
nf = {4: 4, 6: 5, 5: 5, 8: 6}
sfe = []
seen = {}
for ci, (kind, n, en, typ) in enumerate(cells):
    eid = 5 + 3 * ci
    row = INDEX[nf[kind]]
    for mf, f in enumerate(FACES[kind]):
        xs = [coord[n[v]] for v in f]
        on = lambda d, v: all(abs(x[d] - v) < 1e-9 for x in xs)
        key = tuple(sorted(n[v] for v in f))
        seen[key] = seen.get(key, 0) + 1
        if mf not in row: continue
        fn = row.index(mf) + 1
        idx = 1 if on(0, 0) else 2 if on(0, 1) else 3 if (on(1, 0) or on(1, 1)) else 5 if (on(0, 0.5) and xs[0][0] == 0.5 and ci % 2 == 0) else 0
        if idx: sfe.append((eid, fn, idx))
o = open(out, 'w')
o.write('/BATCH\n/PREP7\n/COM synthetic mesh for the VelaCFD ansysToFoam gate\nCSYS,0\n')
for k, v in sorted(pts.items(), key=lambda kv: kv[1]):
    o.write('N,%d,%s,%s,%s \n' % (v, *('%.6g' % c for c in k)))
o.write('ET,   1, LEFT\nET,   2, RIGHT\nET,   7, SPARE\nET,   3,  45,   0,   0\n')
cur = None
for ci, (kind, n, en, typ) in enumerate(cells):
    if typ != cur and typ != -1:
        o.write('TYPE,  %d\n' % typ); cur = typ
    o.write('EN,%d,%s\n' % (5 + 3 * ci, ','.join(map(str, en))))
for eid, fn, idx in sfe:
    o.write('SFE,  %5d, %6d,  PRES, 0,  %.5f    \n' % (eid, fn, idx))
o.write('SFEDELE, ALL, ALL, PRES\nFINISH\n')
print(out, len(pts), 'nodes', len(cells), 'cells', len(sfe), 'faces')
