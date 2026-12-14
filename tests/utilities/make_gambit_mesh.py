#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic GAMBIT neutral file for the gambitToFoam gate.

usage: make_gambit_mesh.py <out.neu>

A 3x2x2 box of unit blocks: bricks, the column x in [1, 2], y in [0, 1]
split into wedges, and the block x in [2, 3], y in [1, 2], z in [0, 1]
split into six pyramids around its centre, the bottom one split again into
two tetrahedra. Node labels are not contiguous and the elements are written
in shuffled order (bricks with a continuation line for their 8th node).
Boundary sets inlet (x = 0), outlet (x = 3), walls (y faces) and bottom
(z = 0, with two values per face) cover every boundary face but the top
(defaultFaces); one element group lists every cell."""
import random
import sys

out = sys.argv[1]
NX, NY, NZ = 3, 2, 2
H = 0.05
pts, pid = [], {}
def P(x, y, z):
    key = (x, y, z)
    if key not in pid:
        pid[key] = len(pts)
        pts.append((x * H, y * H + 0.003 * x * x, z * H))
    return pid[key]

def hexpts(i, j, k):
    return [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
            P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)]

FACES = {
    'hex': [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)],
    'prism': [(0, 2, 1), (3, 4, 5), (0, 3, 5, 2), (1, 2, 5, 4), (0, 1, 4, 3)],
    'pyr': [(0, 3, 2, 1), (0, 4, 3), (3, 4, 2), (1, 2, 4), (0, 1, 4)],
    'tet': [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)],
}
# v1912: GAMBIT face n -> OpenFOAM model face TABLE[model][n - 1]
TABLE = {'hex': [2, 1, 3, 0, 4, 5], 'prism': [4, 3, 2, 0, 1], 'pyr': [0, 4, 3, 2, 1], 'tet': [2, 1, 0, 3]}
GTYPE = {'hex': 4, 'prism': 5, 'tet': 6, 'pyr': 7}

cells = []  # (model, OpenFOAM-ordered points)
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            c = hexpts(i, j, k)
            if i == 1 and j == 0:
                cells.append(('prism', [c[0], c[1], c[3], c[4], c[5], c[7]]))
                cells.append(('prism', [c[1], c[2], c[3], c[5], c[6], c[7]]))
            elif i == 2 and j == 1 and k == 0:
                a = len(pts)
                pts.append(((i + 0.5) * H, (j + 0.5) * H + 0.003 * (i + 0.5) ** 2, (k + 0.5) * H))
                # bases as the hex model faces (outward), so (0 1 2 3) seen from the apex
                for n, f in enumerate(FACES['hex']):
                    b = [c[f[0]], c[f[3]], c[f[2]], c[f[1]]]  # pyramid base (0 3 2 1) = hex face
                    if n == 4:  # z-min: two tetrahedra
                        cells.append(('tet', [b[0], b[1], b[2], a]))
                        cells.append(('tet', [b[0], b[2], b[3], a]))
                    else:
                        cells.append(('pyr', b + [a]))
            else:
                cells.append(('hex', c))

count = {}
for m, v in cells:
    for f in FACES[m]:
        key = tuple(sorted(v[q] for q in f))
        count[key] = count.get(key, 0) + 1

def where(face):
    xs = {round(pts[p][0] / H, 9) for p in face}
    ys = {round((pts[p][1] - 0.003 * (pts[p][0] / H) ** 2) / H, 9) for p in face}
    zs = {round(pts[p][2] / H, 9) for p in face}
    if xs == {0.0}: return 'inlet'
    if xs == {float(NX)}: return 'outlet'
    if ys == {0.0} or ys == {float(NY)}: return 'walls'
    if zs == {0.0}: return 'bottom'
    return None

order = list(range(len(cells)))
random.Random(3).shuffle(order)
cellId = {c: n + 1 for n, c in enumerate(order)}  # ids 1..N in shuffled order
sets = {'inlet': [], 'outlet': [], 'walls': [], 'bottom': []}
for c in order:
    m, v = cells[c]
    for gf, mf in enumerate(TABLE[m]):
        f = [v[q] for q in FACES[m][mf]]
        if count[tuple(sorted(f))] == 1 and where(f):
            sets[where(f)].append((cellId[c], GTYPE[m], gf + 1))

nodeLabel = [5 + 2 * n for n in range(len(pts))]
def gorder(m, v):
    if m == 'hex': return [v[0], v[1], v[3], v[2], v[4], v[5], v[7], v[6]]
    if m == 'tet': return [v[0], v[3], v[1], v[2]]
    if m == 'pyr': return [v[0], v[1], v[3], v[2], v[4]]
    return v

with open(out, 'w') as o:
    o.write('        CONTROL INFO 2.4.6\n** GAMBIT NEUTRAL FILE\nbox\n')
    o.write('PROGRAM:                Gambit     VERSION:  2.4.6\n 6 Dec 2026    10:00:00\n')
    o.write('     NUMNP     NELEM     NGRPS    NBSETS     NDFCD     NDFVL\n')
    o.write('%10d%10d%10d%10d%10d%10d\nENDOFSECTION\n' % (len(pts), len(cells), 1, len(sets), 3, 3))
    o.write('   NODAL COORDINATES 2.4.6\n')
    for n, p in enumerate(pts):
        o.write('%10d%20.11e%20.11e%20.11e\n' % (nodeLabel[n], p[0], p[1], p[2]))
    o.write('ENDOFSECTION\n      ELEMENTS/CELLS 2.4.6\n')
    for c in order:
        m, v = cells[c]
        g = [nodeLabel[q] for q in gorder(m, v)]
        o.write('%8d %2d %2d ' % (cellId[c], GTYPE[m], len(g)) + ''.join('%8d' % x for x in g[:7]) + '\n')
        if len(g) > 7:
            o.write('               ' + ''.join('%8d' % x for x in g[7:]) + '\n')
    o.write('ENDOFSECTION\n       ELEMENT GROUP 2.4.6\n')
    o.write('GROUP:          1 ELEMENTS:%11d MATERIAL:          2 NFLAGS:          1\n' % len(cells))
    o.write('                           fluid\n       0\n')
    ids = list(range(1, len(cells) + 1))
    for s in range(0, len(ids), 10):
        o.write(''.join('%8d' % x for x in ids[s:s + 10]) + '\n')
    o.write('ENDOFSECTION\n')
    for name, faces in sets.items():
        nv = 2 if name == 'bottom' else 0
        o.write(' BOUNDARY CONDITIONS 2.4.6\n')
        o.write('%32s%8d%8d%8d%8d\n' % (name, 1, len(faces), nv, 6))
        for cid, t, f in faces:
            o.write('%10d%5d%5d' % (cid, t, f) + ''.join('%20.12e' % (0.5 * q + 1) for q in range(nv)) + '\n')
        o.write('ENDOFSECTION\n')
