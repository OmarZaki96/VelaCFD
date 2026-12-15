#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic KIVA grid (otape17 layout) for the kivaToFoam gate.

usage: make_kiva_grid.py <out> <box|wedge> [kiva3] [bc0] [cyclic]

box: 4x3x5 cells (cm), x fastest; bc 4 marks faces that are not on the
boundary. Left wall liner (bc 2; fv 6 on its upper points, so those faces
become cylinder head and the liner faces above them follow), right wall
liner with a row of bc 4 faces (left open: defaultFaces), front (y = 0)
liner faces that become symmetryPlane, back inflow (7) and outflow (8),
bottom piston (1) with two valves (idface 1, 2), top axis (3), presin (9)
and presout (10).
wedge: 3x1x2 cells with front bc 5 and back bc 6 (one wedge pair per
cell), bottom piston, top and left axis, right liner; with cyclic the
left wall is bc 5 too, so the wedge faces no longer pair up (v1912: an
oldCyclic patch).
kiva3 writes no idface column; bc0 gives the first cell's left face bc 0
(an error in v1912)."""
import sys
out, mode = sys.argv[1], sys.argv[2]
kiva3 = 'kiva3' in sys.argv[3:]
NX, NY, NZ = (4, 3, 5) if mode == 'box' else (3, 1, 2)
def pid(i, j, k): return i + (NX + 1) * (j + (NY + 1) * k)
n = (NX + 1) * (NY + 1) * (NZ + 1)
P = [None] * n
for k in range(NZ + 1):
    for j in range(NY + 1):
        for i in range(NX + 1):
            x = 1.0 + 0.5 * i + 0.05 * k
            y = 0.4 * j
            z = 0.3 * k + 0.02 * i
            p = pid(i, j, k)
            fv = 6 if (mode == 'box' and i == 0 and k >= 3) else 0
            idf = 0
            if mode == 'box' and k == 0: idf = 1 if (i < 2 and j < 2) else 2 if (i >= 3 and j >= 2) else 0
            f = 1 if (i < NX and j < NY and k < NZ) else 0
            bcl = bcf = bcb = 4
            if mode == 'box':
                if i == 0: bcl = 2
                if i == NX: bcl = 4 if k == 2 else 2
                if j == 0: bcf = 2
                if j == NY: bcf = 7 if i < 2 else 8
                if k == 0: bcb = 1
                if k == NZ: bcb = 9 if (i == 0 and j == 0) else 10 if (i == 3 and j == 2) else 3
            else:
                if i == 0: bcl = 5 if 'cyclic' in sys.argv[3:] else 3
                if i == NX: bcl = 2
                if j == 0: bcf = 5
                if j == NY: bcf = 6
                if k == 0: bcb = 1
                if k == NZ: bcb = 3
            if 'bc0' in sys.argv[3:] and p == 0: bcl = 0
            P[p] = dict(x=x, y=y, z=z, fv=fv, idf=idf, f=f, bcl=bcl, bcf=bcf, bcb=bcb,
                        i1=pid(min(i + 1, NX), j, k), i3=pid(i, min(j + 1, NY), k), i8=pid(i, j, min(k + 1, NZ)),
                        im=pid(max(i - 1, 0), j, k), jm=pid(i, max(j - 1, 0), k), km=pid(i, j, max(k - 1, 0)),
                        reg=1 + (k >= 3))
ncells = NX * NY * NZ
o = open(out, 'w')
o.write(' synthetic KIVA grid for the VelaCFD kivaToFoam gate\n')
o.write('%d %d %d\n' % (ncells, n, 2))
for p, d in enumerate(P):
    o.write('%d %.9g %.9g %.9g %d' % (p + 1, d['x'], d['y'], d['z'], d['fv']) + ('' if kiva3 else ' %d' % d['idf']) + '\n')
for p, d in enumerate(P):
    o.write('%d %d %d %d %.1f %.1f %.1f %.1f %d\n' % (d['i1'] + 1, d['i3'] + 1, p + 1, d['i8'] + 1, d['f'], d['bcl'], d['bcf'], d['bcb'], d['reg']))
o.write('1\n')
for p, d in enumerate(P):
    o.write('%d %d %d %d\n' % (p + 1, d['im'] + 1, d['jm'] + 1, d['km'] + 1))
print(out, n, 'points', ncells, 'cells')
