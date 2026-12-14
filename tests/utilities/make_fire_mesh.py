#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic AVL/FIRE polyhedral mesh (.fpma ASCII or .fpmb binary)
for the fireToFoam gate.

usage: make_fire_mesh.py <file.fpma|file.fpmb> [option...]

A 3x2x2 box of curved unit blocks; the block (1, 0, 0) split into two
prisms and the block (2, 1, 1) a polyhedron with one face split in two.
Faces are listed once, in a shuffled order with random orientation (FIRE
faces point into their first cell); each cell lists its faces in a
shuffled order. Selections: three cell selections (names with a space and
a leading digit, one cell in no selection), a node selection, face
selections inlet (x = 0), walls (y faces), outlet (x = 3, one face also
in walls before it), mid (internal faces only, so empty) and nothing for
the z faces (left to v1912's missed-faces patch).

Options:
  duplicate   two face selections with the same name (refused)
  third       one face listed by three cells (v1912 warns and drops it)
"""
import random
import struct
import sys

path = sys.argv[1]
opt = set(sys.argv[2:])
binary = path.endswith('.fpmb')
rng = random.Random(7)
NX, NY, NZ = 3, 2, 2
pts, pid, lat = [], {}, []


def P(x, y, z):
    k = (x, y, z)
    if k not in pid:
        pid[k] = len(pts)
        lat.append(k)
        pts.append((x + 0.031 * y * y, y - 0.017 * z * x, z + 0.013 * x))
    return pid[k]


def hexpts(i, j, k):
    return [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
            P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)]


HEXF = [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]
cells = []  # list of faces (outward, as point lists)
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            c = hexpts(i, j, k)
            if (i, j, k) == (1, 0, 0):
                # prisms split along the diagonal c0-c2 / c4-c6
                cells.append([[c[0], c[2], c[1]], [c[4], c[5], c[6]], [c[0], c[1], c[5], c[4]],
                              [c[1], c[2], c[6], c[5]], [c[0], c[4], c[6], c[2]]])
                cells.append([[c[0], c[3], c[2]], [c[4], c[6], c[7]], [c[2], c[3], c[7], c[6]],
                              [c[0], c[4], c[7], c[3]], [c[0], c[2], c[6], c[4]]])
            elif (i, j, k) == (2, 1, 1):
                fl = [[c[q] for q in f] for f in HEXF]
                top = fl[5]  # z+ face (outer boundary) split in two triangles
                fl[5:6] = [[top[0], top[1], top[2]], [top[0], top[2], top[3]]]
                cells.append(fl)
            else:
                cells.append([[c[q] for q in f] for f in HEXF])

faces, fid = [], {}
cellFaces = []
for n, fl in enumerate(cells):
    ids = []
    for f in fl:
        key = tuple(sorted(f))
        if key not in fid:
            fid[key] = len(faces)
            faces.append(f)
        ids.append(fid[key])
    cellFaces.append(ids)
order = list(range(len(faces)))
rng.shuffle(order)
newId = {old: new for new, old in enumerate(order)}
fileFaces = []
for old in order:
    f = list(faces[old])
    if rng.random() < 0.5:
        f = f[::-1]
    s = rng.randrange(len(f))
    fileFaces.append(f[s:] + f[:s])
cellFaces = [[newId[x] for x in ids] for ids in cellFaces]
for ids in cellFaces:
    rng.shuffle(ids)
users = {}
for n, ids in enumerate(cellFaces):
    for f in ids:
        users.setdefault(f, []).append(n)
if 'third' in opt:  # an internal face of cell 0 listed again by the last cell
    cellFaces[-1].append([f for f in cellFaces[0] if len(users[f]) == 2][0])


def where(f):
    xs = {lat[q][0] for q in f}
    ys = {lat[q][1] for q in f}
    if xs == {0}: return 'x0'
    if xs == {NX}: return 'x1'
    if ys == {0} or ys == {NY}: return 'y'
    return None


bnd = [f for f in range(len(fileFaces)) if len(users[f]) == 1]
internal = [f for f in range(len(fileFaces)) if len(users[f]) == 2]
inlet = [f for f in bnd if where(fileFaces[f]) == 'x0']
walls = [f for f in bnd if where(fileFaces[f]) == 'y']
outlet = [f for f in bnd if where(fileFaces[f]) == 'x1']
walls.append(outlet[0])  # listed in walls, then again in outlet (last wins)
nCells = len(cellFaces)
sel = [
    ('fluid zone', 2, [c for c in range(nCells) if c % 3 == 0]),
    ('2ndBlock', 2, [c for c in range(nCells) if c % 3 == 1 and c != 1]),
    ('nodes', 1, [0, 1, 2]),
    ('inlet', 3, inlet),
    ('walls', 3, walls),
    ('outlet' if 'duplicate' not in opt else 'walls', 3, outlet),
    ('mid', 3, internal[:3]),
    ('  rest of cells  ', 2, [c for c in range(nCells) if c % 3 == 2]),
]

if binary:
    out = bytearray()
    I = lambda v: out.extend(struct.pack('<i', v))
    I(len(pts))
    for p in pts:
        out.extend(struct.pack('<3d', *p))
    I(len(fileFaces))
    for f in fileFaces:
        I(len(f))
        for q in f: I(q)
    I(nCells)
    for ids in cellFaces:
        I(len(ids))
        for q in ids: I(q)
    I(len(sel))
    for name, t, ids in sel:
        b = name.encode()
        out.extend(struct.pack('<q', len(b)))
        out.extend(b)
        I(t)
        I(len(ids))
        for q in ids: I(q)
    open(path, 'wb').write(bytes(out))
else:
    with open(path, 'w') as o:
        o.write('%d\n' % len(pts))
        for p in pts:
            o.write(' %.12g %.12g %.12g\n' % p)
        o.write('\n%d\n' % len(fileFaces))
        for f in fileFaces:
            o.write(' %d %s\n' % (len(f), ' '.join(map(str, f))))
        o.write('\n%d\n' % nCells)
        for ids in cellFaces:
            o.write(' %d %s\n' % (len(ids), ' '.join(map(str, ids))))
        o.write('\n%d\n' % len(sel))
        for name, t, ids in sel:
            o.write('%s\n%d\n' % (name, t))
            o.write(' %d %s\n\n' % (len(ids), ' '.join(map(str, ids))))
