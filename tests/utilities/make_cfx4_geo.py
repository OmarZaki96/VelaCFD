#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic CFX-4 geometry file for the cfx4ToFoam gate.

usage: make_cfx4_geo.py <out.geo>

Three curved blocks around block 1 (x, y, z in [0, 1], 4x3x3 nodes):
block 2 beyond x = 1 (3x3x3 nodes, left-handed: its k runs down) and
block 3 beyond y = 1 (4x2x3 nodes), each glued to block 1 by a pair of
BLKBDY patches, so the points of the edge x = y = 1 merge through block 1.
Patches: INLET (x = 0), OUTLET (block 2, x = 2), PRESS (block 3, y = 2),
two WALL patches both named walls (y = 0 of blocks 1 and 2), SYMMET
(block 1, z = 0, part of its range), a POROUS volume patch (dropped);
the other outside faces go to defaultFaces. A comment is mixed in."""
import math
import sys

def pt(x, y, z):
    return (0.1 * x + 0.004 * math.sin(2 * y + z), 0.1 * y + 0.003 * x * x, 0.05 * z + 0.002 * x * y)

def block(x0, x1, y0, y1, nx, ny, nz, flipk):
    P = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                kk = nz - 1 - k if flipk else k
                P.append(pt(x0 + (x1 - x0) * i / (nx - 1), y0 + (y1 - y0) * j / (ny - 1), kk / (nz - 1)))
    return P

blocks = [('BLOCK-NUMBER-1', 4, 3, 3, block(0, 1, 0, 1, 4, 3, 3, False)),
          ('BLOCK-NUMBER-2', 3, 3, 3, block(1, 2, 0, 1, 3, 3, 3, True)),
          ('BLOCK-NUMBER-3', 4, 2, 3, block(0, 1, 1, 2, 4, 2, 3, False))]
# type name range(imin imax jmin jmax kmin kmax) direction block
patches = [
    ('INLET', 'inlet', (1, 1, 1, 2, 1, 2), 4, 1),
    ('BLKBDY', 'b12', (3, 3, 1, 2, 1, 2), 1, 1),
    ('BLKBDY', 'b21', (1, 1, 1, 2, 1, 2), 4, 2),
    ('BLKBDY', 'b13', (1, 3, 2, 2, 1, 2), 2, 1),
    ('BLKBDY', 'b31', (1, 3, 1, 1, 1, 2), 5, 3),
    ('OUTLET', 'outlet', (2, 2, 1, 2, 1, 2), 1, 2),
    ('PRESS', 'top', (1, 3, 1, 1, 1, 2), 2, 3),
    ('WALL', 'walls', (1, 3, 1, 1, 1, 2), 5, 1),
    ('POROUS', 'porous', (1, 3, 1, 2, 1, 2), 0, 1),
    ('WALL', 'walls', (1, 2, 1, 1, 1, 2), 5, 2),
    ('SYMMET', 'sym', (1, 2, 1, 2, 1, 1), 6, 1),
]
glues = [(2, 3), (4, 5)]
with open(sys.argv[1], 'w') as o:
    o.write('%d %d %d %d %d\n' % (len(blocks), len(patches), len(glues), 30, 99))
    for name, nx, ny, nz, _ in blocks:
        o.write('%s %d %d %d\n' % (name, nx - 1, ny - 1, nz - 1))  # cells per direction
    for n, (t, name, r, d, b) in enumerate(patches):
        o.write('%-8s %-8s %3d  %s  %d %d %d\n' % (t, name, n + 1, ' '.join(str(v) for v in r), d, b, n + 1))
    o.write('// glueing\n')
    for m, s in glues:
        o.write('%d %d 1 2 3 1\n' % (m, s))
    for _, _, _, _, P in blocks:
        for p in P:
            o.write('%.15g %.15g %.15g\n' % p)
