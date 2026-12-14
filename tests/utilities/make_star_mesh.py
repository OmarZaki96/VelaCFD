#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic PROSTAR v4 mesh (<prefix>.vrt/.cel/.bnd) for the
star4ToFoam gate.

usage: make_star_mesh.py <prefix> [cyclic]

A 3x2x2 box of unit blocks (millimetre-like coordinates): hexahedra, two
prisms in the column x in [1, 2], y in [0, 1], the block (2, 1, 0) as a
polyhedron (shape 255, one face with a repeated point), the block
(0, 1, 1) as six pyramids around its centre with the top one split into
two tetrahedra, and the block (0, 0, 0) a solid cell (kept only with
-solids). Cell tables 2 (x < 1.5) and 5 (x > 1.5); a shell (table 11) is
ignored. Two baffles on internal faces: one in a BAFF region, one in no
region. Vertex ids have gaps and one vertex is unused.

Regions: 1 INLE (x = 0), 2 OUTL (x = 3), 3 WALL (y faces), 4 SYMP
(z = 0), 6 MONI (the internal plane x = 1 of the top layer, a faceZone),
7 BAFF, and 8 INLE whose faces name a missing cell (empty, so v1912's
physical types shift). The z = 2 faces are not listed (default patch).
cyclic: region 4 is CYCL instead (refused)."""
import sys

prefix = sys.argv[1]
opt = set(sys.argv[2:])
NX, NY, NZ = 3, 2, 2
H = 25.0
pts, pid = [], {}
def P(x, y, z):
    k = (x, y, z)
    if k not in pid:
        pid[k] = len(pts)
        pts.append((x * H + 0.37 * y * y, y * H, z * H + 0.11 * x))
    return pid[k]

def hexpts(i, j, k):
    return [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
            P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)]

FACES = {
    'hex': [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)],
    'prism': [(0, 2, 1), (3, 4, 5), (0, 3, 5, 2), (1, 2, 5, 4), (0, 1, 4, 3)],
    'pyr': [(0, 3, 2, 1), (0, 4, 3), (3, 4, 2), (1, 2, 4), (0, 1, 4)],
    'tet': [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)],
}
STAR = {'hex': [4, 5, 2, 3, 0, 1], 'prism': [0, 1, 4, -1, 2, 3], 'tet': [3, -1, 2, -1, 1, 0],
        'pyr': [0, -1, 4, 2, 1, 3]}
SHAPE = {'hex': 11, 'prism': 12, 'tet': 13, 'pyr': 14, 'poly': 255}

cells = []  # dict(model, v | faces, table, type)
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            c = hexpts(i, j, k)
            table = 2 if i + 0.5 < 1.5 else 5
            if i == 1 and j == 0:
                cells.append(dict(model='prism', v=[c[0], c[1], c[3], c[4], c[5], c[7]], table=table, type=1))
                cells.append(dict(model='prism', v=[c[1], c[2], c[3], c[5], c[6], c[7]], table=table, type=1))
            elif (i, j, k) == (2, 1, 0):
                faces = [[c[q] for q in f] for f in FACES['hex']]
                faces[3] = faces[3][:2] + [faces[3][1]] + faces[3][2:]  # repeated point (collapsed)
                cells.append(dict(model='poly', faces=faces, table=table, type=1))
            elif (i, j, k) == (0, 1, 1):
                a = len(pts)
                pts.append(((i + 0.5) * H + 0.37 * (j + 0.5) ** 2, (j + 0.5) * H, (k + 0.5) * H + 0.11 * (i + 0.5)))
                for n, f in enumerate(FACES['hex']):
                    b = [c[f[0]], c[f[3]], c[f[2]], c[f[1]]]
                    if n == 5:
                        cells.append(dict(model='tet', v=[b[0], b[1], b[2], a], table=table, type=1))
                        cells.append(dict(model='tet', v=[b[0], b[2], b[3], a], table=table, type=1))
                    else:
                        cells.append(dict(model='pyr', v=b + [a], table=table, type=1))
            elif (i, j, k) == (0, 0, 0):
                cells.append(dict(model='hex', v=c, table=9, type=2))
            else:
                cells.append(dict(model='hex', v=c, table=table, type=1))

def cellFaces(c):
    if c['model'] == 'poly':
        return c['faces']
    return [[c['v'][q] for q in f] for f in FACES[c['model']]]

def key(f):
    return tuple(sorted(set(f)))

# Faces of fluid cells only decide what is boundary (solids are dropped).
count = {}
for c in cells:
    if c['type'] == 1:
        for f in cellFaces(c):
            count[key(f)] = count.get(key(f), 0) + 1

def coords(f, ax):
    return {round([(p[0] - 0.37 * (p[1] / H) ** 2) / H, p[1] / H, None][ax], 9) if ax < 2 else None
            for p in (pts[q] for q in f)}

def where(f):
    xs = {round((pts[q][0] - 0.37 * (pts[q][1] / H) ** 2) / H, 9) for q in f}
    ys = {round(pts[q][1] / H, 9) for q in f}
    zs = {round((pts[q][2] - 0.11 * (pts[q][0] - 0.37 * (pts[q][1] / H) ** 2) / H) / H, 9) for q in f}
    if xs == {0.0}: return 1
    if xs == {float(NX)}: return 2
    if ys == {0.0} or ys == {float(NY)}: return 3
    if zs == {0.0}: return 4
    return None

starId = {n: 1 + 2 * n for n in range(len(cells))}
vid = [10 + 3 * n for n in range(len(pts))]
bnd = []  # (cell id, face no, region, type)
types = {1: 'INLE', 2: 'OUTL', 3: 'WALL', 4: 'CYCL' if 'cyclic' in opt else 'SYMP', 6: 'MONI', 7: 'BAFF', 8: 'INLE'}
for n, c in enumerate(cells):
    if c['type'] != 1:
        continue
    fl = cellFaces(c)
    for m, f in enumerate(fl):
        if count[key(f)] == 1 and where(f):
            sf = m if c['model'] == 'poly' else STAR[c['model']].index(m)
            bnd.append((starId[n], sf + 1, where(f), types[where(f)]))
        # monitoring: the x = 1 plane of the top layer, from the x < 1 side
        xs = {round((pts[q][0] - 0.37 * (pts[q][1] / H) ** 2) / H, 9) for q in f}
        zs = {round(pts[q][2] / H, 3) >= 1 for q in f}
        if count[key(f)] == 2 and xs == {1.0} and zs == {True} and c['model'] == 'hex':
            bnd.append((starId[n], STAR['hex'].index(m) + 1, 6, 'MONI'))
bnd.append((9999, 1, 8, 'INLE'))

# Baffles on the internal faces between (2,0,0)/(2,0,1) and (2,1,1)/(1,1,1).
extra = []
b1 = [P(2, 0, 1), P(3, 0, 1), P(3, 1, 1), P(2, 1, 1)]
b2 = [P(2, 1, 1), P(2, 2, 1), P(2, 2, 2), P(2, 1, 2)]
nb = len(cells)
extra.append((1 + 2 * nb, 3, 3, 7, 3, b1))
extra.append((1 + 2 * (nb + 1), 3, 3, 7, 3, b2))
extra.append((1 + 2 * (nb + 2), 3, 3, 11, 4, [P(0, 0, 0), P(1, 0, 0), P(1, 1, 0)]))  # a shell
bnd.append((1 + 2 * nb, 1, 7, 'BAFF'))
pts.append((999.0, 999.0, 999.0))  # unused vertex
vid.append(10 + 3 * (len(pts) - 1))

with open(prefix + '.vrt', 'w') as o:
    o.write('PROSTAR_VERTEX\n4000 0 0 0 0 0 0 0\n')
    for n, p in enumerate(pts):
        o.write('%d %.8f %.8f %.8f\n' % (vid[n], p[0], p[1], p[2]))

def labels_lines(cid, labs):
    return ''.join('%d ' % cid + ' '.join(str(x) for x in labs[s:s + 8]) + '\n' for s in range(0, len(labs), 8))

with open(prefix + '.cel', 'w') as o:
    o.write('PROSTAR_CELL\n4000 0 0 0 0 0 0 0\n')
    for n, c in enumerate(cells):
        if c['model'] == 'poly':
            fl = c['faces']
            idx, flat = [], []
            start = len(fl) + 1
            for f in fl:
                idx.append(start + len(flat))
                flat += [vid[q] for q in f]
            idx.append(start + len(flat))
            labs = idx + flat
        else:
            labs = [vid[q] for q in c['v']]
        o.write('%d %d %d %d %d\n' % (starId[n], SHAPE[c['model']], len(labs), c['table'], c['type']))
        o.write(labels_lines(starId[n], labs))
    for cid, shape, nl, table, typ, labs in extra:
        o.write('%d %d %d %d %d\n' % (cid, shape, len(labs), table, typ))
        o.write(labels_lines(cid, [vid[q] for q in labs]))

with open(prefix + '.bnd', 'w') as o:
    o.write('PROSTAR_BOUNDARY\n4000 0 0 0 0 0 0 0\n')
    for n, (cid, f, r, t) in enumerate(bnd):
        o.write('%d %d %d %d 0 %s\n' % (n + 1, cid, f, r, t))
