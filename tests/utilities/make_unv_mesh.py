#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic I-DEAS universal file for the ideasUnvToFoam gate.

usage: make_unv_mesh.py <out.unv> <hex|tet> [mm] [quadratic] [nogroups]

A 3x2x2 box of unit blocks. hex: hexahedra, with the block column at
x in [1, 2], y in [0, 1] split into two prisms; tet: every block split into
six tetrahedra (Kuhn subdivision, conforming). Point labels are not
contiguous; face elements (41/44) come before volume elements and cover
every boundary face (some written the wrong way round) plus the internal
plane x = 1. Groups (dataset 2467): inlet (x = 0), outlet (x = 3), walls
(y faces) become patches, the z faces stay ungrouped (defaultFaces), mid
(the x = 1 plane) a faceZone, left/right (x < 1.5 / x > 1.5 cells)
cellZones. A rod (11) and an unsupported element (81) are skipped. mm:
coordinates in millimetres with a units dataset (164) of length scale
1000. quadratic (tet): the first tetrahedron is written as a 10-node 118
element. nogroups: no groups dataset (every face in defaultFaces)."""
import sys

out, mode = sys.argv[1], sys.argv[2]
opt = set(sys.argv[3:])
scale = 1000.0 if 'mm' in opt else 1.0
NX, NY, NZ = 3, 2, 2
pid = {}
pts = []
def P(i, j, k):
    key = (i, j, k)
    if key not in pid:
        pid[key] = 7 + 3 * len(pid)  # non-contiguous labels
        pts.append((pid[key], i * scale, j * scale, k * scale))
    return pid[key]
for k in range(NZ + 1):
    for j in range(NY + 1):
        for i in range(NX + 1):
            P(i, j, k)
extra = []  # fake mid-side nodes for the quadratic tet
def extraPoint(x, y, z):
    lab = 10000 + len(extra)
    extra.append((lab, x * scale, y * scale, z * scale))
    return lab

cells = []  # (feID, node lines, zone, centre x)
def corners(i, j, k):
    return [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
            P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)]
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            c = corners(i, j, k)
            zone = 'left' if i + 0.5 < 1.5 else 'right'
            if mode == 'hex':
                if i == 1 and j == 0:
                    # two prisms: triangles (0 1 3) and (1 2 3) extruded in z
                    cells.append((112, [[c[0], c[1], c[3], c[4], c[5], c[7]]], zone))
                    cells.append((112, [[c[1], c[2], c[3], c[5], c[6], c[7]]], zone))
                else:
                    cells.append((115, [c], zone))
            else:
                # Kuhn: paths from corner 0 to corner 6
                for path in ((1, 2), (1, 5), (3, 2), (3, 7), (4, 5), (4, 7)):
                    t = [c[0], c[path[0]], c[path[1]], c[6]]
                    cells.append((111, [t], zone))

def vol(t):
    q = {p[0]: p[1:] for p in pts}
    a, b, cc, d = (q[x] for x in t)
    u = [b[m] - a[m] for m in range(3)]; v = [cc[m] - a[m] for m in range(3)]; w = [d[m] - a[m] for m in range(3)]
    return u[0]*(v[1]*w[2]-v[2]*w[1]) - u[1]*(v[0]*w[2]-v[2]*w[0]) + u[2]*(v[0]*w[1]-v[1]*w[0])
if mode == 'tet':
    fixed = []
    for fe, nl, z in cells:
        t = nl[0]
        if vol(t) < 0:
            t = [t[0], t[2], t[1], t[3]]
        fixed.append((fe, [t], z))
    cells = fixed
    if 'quadratic' in opt:
        fe, nl, z = cells[0]
        t = nl[0]
        q = {p[0]: p[1:] for p in pts}
        def mid(a, b):
            return extraPoint(*[(q[a][m] + q[b][m]) / 2 / scale for m in range(3)])
        line1 = [t[0], mid(t[0], t[1]), t[1], mid(t[1], t[2]), t[2], mid(t[2], t[0]), mid(t[0], t[3]), mid(t[1], t[3])]
        line2 = [mid(t[2], t[3]), t[3]]
        cells[0] = (118, [line1, line2], z)

# Faces of the cells (outward) to find boundary faces.
HEXF = [[0, 4, 7, 3], [1, 2, 6, 5], [0, 1, 5, 4], [3, 7, 6, 2], [0, 3, 2, 1], [4, 5, 6, 7]]
PRF = [[0, 2, 1], [3, 4, 5], [0, 3, 5, 2], [1, 2, 5, 4], [0, 1, 4, 3]]
TETF = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]]
def faces(fe, nl):
    if fe == 115: v, F = nl[0], HEXF
    elif fe == 112: v, F = nl[0], PRF
    elif fe == 111: v, F = nl[0], TETF
    else: v, F = [nl[0][0], nl[0][2], nl[0][4], nl[1][1]], TETF
    return [[v[x] for x in f] for f in F]
count = {}
for fe, nl, z in cells:
    for f in faces(fe, nl):
        key = tuple(sorted(f))
        count.setdefault(key, []).append(f)
coord = {}
for (i, j, k), lab in pid.items():
    coord[lab] = (i, j, k)
faceElems = []  # (nodes, group)
for key, fl in count.items():
    xs = [coord[p] for p in key]
    if len(fl) == 1:
        f = fl[0]
        if all(c[0] == 0 for c in xs): g = 'inlet'
        elif all(c[0] == NX for c in xs): g = 'outlet'
        elif all(c[1] == 0 for c in xs) or all(c[1] == NY for c in xs): g = 'walls'
        else: g = None
        faceElems.append((f, g))
    elif all(c[0] == 1 for c in xs):
        faceElems.append((fl[0], 'mid'))
faceElems.sort(key=lambda e: (str(e[1]), sorted(e[0])))
for n in range(0, len(faceElems), 5):  # some written the wrong way round
    f, g = faceElems[n]
    if g != 'mid':
        faceElems[n] = (f[::-1], g)

o = open(out, 'w')
def sep(): o.write('    -1\n')
sep(); o.write('   151\n'); o.write('synthetic\nVelaCFD ideasUnvToFoam gate\n'); sep()
if 'mm' in opt:
    sep(); o.write('   164\n')
    o.write('%10d%-20s%10d\n' % (5, 'mm (milli newton)', 2))
    o.write('%25s%25s%25s\n' % ('1.0000000000000000D+03', '1.0000000000000000D+00', '1.0000000000000000D+00'))
    o.write('%25s\n' % '2.7314999999999998D+02')
    sep()
sep(); o.write('  2411\n')
for lab, x, y, z in pts + extra:
    o.write('%10d%10d%10d%10d\n' % (lab, 1, 1, 11))
    o.write('%25.16E%25.16E%25.16E\n' % (x, y, z))
sep()
sep(); o.write('  2412\n')
elem = 1
groups = {}
o.write('%10d%10d%10d%10d%10d%10d\n' % (elem, 11, 2, 1, 7, 2))
o.write('%10d%10d%10d\n' % (0, 1, 1))
o.write('%10d%10d\n' % (pts[0][0], pts[1][0]))
elem += 1
o.write('%10d%10d%10d%10d%10d%10d\n' % (elem, 81, 2, 1, 7, 3))
o.write('%10d%10d%10d\n' % (pts[0][0], pts[1][0], pts[2][0]))
elem += 1
for f, g in faceElems:
    o.write('%10d%10d%10d%10d%10d%10d\n' % (elem, 44 if len(f) == 4 else 41, 2, 1, 7, len(f)))
    o.write(''.join('%10d' % p for p in f) + '\n')
    if g: groups.setdefault(g, []).append(elem)
    elem += 1
for fe, nl, z in cells:
    n = sum(len(l) for l in nl)
    o.write('%10d%10d%10d%10d%10d%10d\n' % (elem, fe, 2, 1, 7, n))
    for l in nl: o.write(''.join('%10d' % p for p in l) + '\n')
    groups.setdefault(z, []).append(elem)
    elem += 1
sep()
if 'nogroups' not in opt:
    sep(); o.write('  2467\n')
gi = 1
for name in (() if 'nogroups' in opt else ('inlet', 'outlet', 'walls', 'mid', 'right', 'left')):
    ids = groups.get(name, [])
    o.write('%10d%10d%10d%10d%10d%10d%10d%10d\n' % (gi, 0, 0, 0, 0, 0, 0, len(ids)))
    o.write(name + '\n')
    for n in range(0, len(ids), 2):
        o.write(''.join('%10d%10d%10d%10d' % (8, e, 0, 0) for e in ids[n:n + 2]) + '\n')
    gi += 1
if 'nogroups' not in opt:
    sep()
o.close()
print(out, len(pts) + len(extra), 'points', len(cells), 'cells', len(faceElems), 'faces')
