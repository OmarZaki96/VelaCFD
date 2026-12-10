#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Test meshes for the polyDualMesh gate.

usage: poly_dual_cases.py <case> nx ny nz [--tet] [--lshape] [--perturb a]
                          [--seed s] [--fields]

Writes <case>/constant/polyMesh: a unit box of nx*ny*nz hexes (optionally
the L shape that leaves out the x>0.5, y>0.5 quarter, which has concave
edges), each hex optionally split into six tetrahedra around its 0-6
diagonal, with interior points moved by up to a*cell size. Patches: inlet
(x=0), outlet (x=1, absent from the L shape's corner), walls (the rest).
Internal faces upper-triangular, as OpenFOAM orders them.

--fields: writes 0/T, 0/U and 0/R (volScalar/Vector/SymmTensorField) with
nonuniform internal values (smooth functions of the cell point average) and
nonuniform fixedValue, zeroGradient and calculated patches. The case's
system/ directory is left to the caller."""
import argparse
import os
import random

ap = argparse.ArgumentParser()
ap.add_argument('case')
ap.add_argument('n', type=int, nargs=3)
ap.add_argument('--tet', action='store_true')
ap.add_argument('--lshape', action='store_true')
ap.add_argument('--perturb', type=float, default=0)
ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--fields', action='store_true')
a = ap.parse_args()
nx, ny, nz = a.n
random.seed(a.seed)


def pid(i, j, k):
    return i + (nx + 1) * (j + (ny + 1) * k)


pts = []
for k in range(nz + 1):
    for j in range(ny + 1):
        for i in range(nx + 1):
            p = [i / nx, j / ny, k / nz]
            for d, (ii, nn) in enumerate(((i, nx), (j, ny), (k, nz))):
                if a.perturb and 0 < ii < nn:
                    p[d] += random.uniform(-a.perturb, a.perturb) / nn
            pts.append(p)


def tet_faces(t):
    fs = []
    for skip in range(4):
        f = [t[x] for x in range(4) if x != skip]
        P = [pts[x] for x in f]
        O = pts[t[skip]]
        u = [P[1][d] - P[0][d] for d in range(3)]
        w = [P[2][d] - P[0][d] for d in range(3)]
        n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
        if sum(n[d] * (O[d] - P[0][d]) for d in range(3)) > 0:
            f = [f[0], f[2], f[1]]
        fs.append(tuple(f))
    return fs


HEX_FACES = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (3, 7, 6, 2), (0, 4, 7, 3), (1, 2, 6, 5)]
cells = []
for k in range(nz):
    for j in range(ny):
        for i in range(nx):
            if a.lshape and i >= nx // 2 and j >= ny // 2:
                continue
            v = [pid(i, j, k), pid(i + 1, j, k), pid(i + 1, j + 1, k), pid(i, j + 1, k),
                 pid(i, j, k + 1), pid(i + 1, j, k + 1), pid(i + 1, j + 1, k + 1), pid(i, j + 1, k + 1)]
            if a.tet:
                for p1, p2 in ((1, 2), (1, 5), (3, 2), (3, 7), (4, 5), (4, 7)):
                    cells.append(tet_faces([v[0], v[p1], v[p2], v[6]]))
            else:
                cells.append([tuple(v[x] for x in f) for f in HEX_FACES])

byKey = {}
for c, fs in enumerate(cells):
    for f in fs:
        byKey.setdefault(frozenset(f), []).append((c, f))
used = sorted({x for fs in cells for f in fs for x in f})
ren = {o: i for i, o in enumerate(used)}
pts = [pts[o] for o in used]
internal, bnd = [], {}
for l in byKey.values():
    l = [(c, tuple(ren[x] for x in f)) for c, f in l]
    if len(l) == 2:
        (c0, f0), (c1, _) = sorted(l)
        internal.append((c0, c1, f0))
    else:
        c, f = l[0]
        x = sum(pts[v][0] for v in f) / len(f)
        name = 'inlet' if abs(x) < 1e-12 else 'outlet' if abs(x - 1) < 1e-12 else 'walls'
        bnd.setdefault(name, []).append((c, f))
internal.sort()
faces = [f for _, _, f in internal]
own = [c for c, _, _ in internal]
nei = [c for _, c, _ in internal]
patches = []
for name in ('inlet', 'outlet', 'walls'):
    l = sorted(bnd.get(name, []))
    patches.append((name, len(faces), len(l)))
    for c, f in l:
        faces.append(f)
        own.append(c)


def header(cls, obj, loc):
    return ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n'
            '    location    "%s";\n    object      %s;\n}\n\n' % (cls, loc, obj))


d = os.path.join(a.case, 'constant', 'polyMesh')
os.makedirs(d, exist_ok=True)
L = 'constant/polyMesh'
with open(d + '/points', 'w') as o:
    o.write(header('vectorField', 'points', L) + '%d\n(\n' % len(pts))
    o.write(''.join('(%.17g %.17g %.17g)\n' % tuple(p) for p in pts) + ')\n')
with open(d + '/faces', 'w') as o:
    o.write(header('faceList', 'faces', L) + '%d\n(\n' % len(faces))
    o.write(''.join('%d(%s)\n' % (len(f), ' '.join(map(str, f))) for f in faces) + ')\n')
for name, l in (('owner', own), ('neighbour', nei)):
    with open(d + '/' + name, 'w') as o:
        o.write(header('labelList', name, L) + '%d\n(\n' % len(l) + ''.join('%d\n' % x for x in l) + ')\n')
with open(d + '/boundary', 'w') as o:
    o.write(header('polyBoundaryMesh', 'boundary', L) + '%d\n(\n' % len(patches))
    for name, start, n in patches:
        o.write('    %s\n    {\n        type            %s;\n        nFaces          %d;\n'
                '        startFace       %d;\n    }\n' % (name, 'wall' if name == 'walls' else 'patch', n, start))
    o.write(')\n')

if a.fields:
    sums = [[0.0, 0.0, 0.0, 0] for _ in cells]
    for fi, f in enumerate(faces):
        for c in [own[fi]] + ([nei[fi]] if fi < len(nei) else []):
            for v in f:
                for k in range(3):
                    sums[c][k] += pts[v][k]
                sums[c][3] += 1
    centres = [(s[0] / s[3], s[1] / s[3], s[2] / s[3]) for s in sums]
    os.makedirs(os.path.join(a.case, '0'), exist_ok=True)
    defs = (('T', 'volScalarField', 'scalar', lambda x: '%.15g' % (x[0] * x[0] + 3 * x[1] - x[2])),
            ('U', 'volVectorField', 'vector', lambda x: '(%.15g %.15g %.15g)' % (x[1], -x[0], 0.5 * x[2] + 1)),
            ('R', 'volSymmTensorField', 'symmTensor',
             lambda x: '(%.15g 0 %.15g 1 2 %.15g)' % (x[0], x[1], x[2])))
    for name, cls, typ, fn in defs:
        s = header(cls, name, '0') + 'dimensions      [0 0 0 0 0 0 0];\n\n'
        s += 'internalField   nonuniform List<%s> %d\n(\n' % (typ, len(cells))
        s += ''.join(fn(x) + '\n' for x in centres) + ')\n;\n\nboundaryField\n{\n'
        for i, (pn, start, n) in enumerate(patches):
            if i == 0:
                fc = [[sum(pts[v][k] for v in faces[start + j]) / len(faces[start + j]) for k in range(3)]
                      for j in range(n)]
                s += '    %s { type fixedValue; value nonuniform List<%s> %d(%s); }\n' % (
                    pn, typ, n, ' '.join(fn(x) for x in fc))
            elif i == 1:
                s += '    %s { type zeroGradient; }\n' % pn
            else:
                s += '    %s { type calculated; value uniform %s; }\n' % (pn, fn((1, 2, 3)))
        s += '}\n'
        with open(os.path.join(a.case, '0', name), 'w') as o:
            o.write(s)
