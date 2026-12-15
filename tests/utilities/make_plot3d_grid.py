#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic ASCII PLOT3D grid for the plot3dToFoam gate.

usage: make_plot3d_grid.py <out.xyz> [single] [noblank] [2d] [collapsed]

Default: two blocks of a curved channel sharing the face x = 1 (the same
coordinates in both, merged by the converter). The second block is
left-handed (its k runs downwards), comments (// and /* */) are mixed in,
and every point has a blanking value. single: only the first block and no
block count (-singleBlock). noblank: no blanking values (-noBlank). 2d:
x and y only, "nx ny" sizes (-2D). collapsed: the first block's j = 0
row squeezed to a line (cells with coincident corners)."""
import math
import sys

out = sys.argv[1]
opt = set(sys.argv[2:])

def pt(x, y, z):
    # gently curved coordinates
    return (0.3 * x + 0.01 * math.sin(1.3 * y + 0.2 * z), 0.2 * y + 0.015 * x * x, 0.25 * z + 0.004 * x * y)

def block(x0, nx, ny, nz, flipk, squeeze):
    P = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                kk = nz - 1 - k if flipk else k
                x = x0 + i / (nx - 1)
                y = j / (ny - 1)
                if squeeze and j == 0:
                    x = x0
                P.append(pt(x, y, kk / (nz - 1) if nz > 1 else 0.0))
    return P

blocks = [(3, 4, 3, block(0.0, 3, 4, 3, False, 'collapsed' in opt))]
if 'single' not in opt:
    blocks.append((4, 4, 3, block(1.0, 4, 4, 3, True, False)))
two_d = '2d' in opt
if two_d:
    blocks = [(nx, ny, 1, block(x0, nx, ny, 1, False, False)) for (nx, ny, _), x0 in zip([b[:3] for b in blocks], [0.0, 1.0])]

f = lambda v: '%.15g' % v
with open(out, 'w') as o:
    o.write('// synthetic PLOT3D grid\n')
    if 'single' not in opt:
        o.write('%d\n' % len(blocks))
    for nx, ny, nz, _ in blocks:
        o.write(('%d %d\n' % (nx, ny)) if two_d else ('%d %d %d\n' % (nx, ny, nz)))
    for n, (nx, ny, nz, P) in enumerate(blocks):
        o.write('/* block %d */\n' % n)
        for c in range(2 if two_d else 3):
            vals = [f(p[c]) for p in P]
            for s in range(0, len(vals), 5):
                o.write(' '.join(vals[s:s + 5]) + '\n')
        if 'noblank' not in opt:
            o.write(' '.join('1' for _ in P) + '\n')
