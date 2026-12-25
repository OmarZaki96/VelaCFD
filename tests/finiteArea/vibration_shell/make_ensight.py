#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# make_ensight.py <dir> <binary 0|1>: an ensight surface series (p per
# element, three times) on a plane over the plate, with tria3, quad4 and
# nsided elements on a coarser, non-matching grid.
import math, os, struct, sys
d, binary = sys.argv[1], sys.argv[2] == '1'
os.makedirs(d + '/data', exist_ok=True)
# A third argument 'grid' writes a fine regular quad grid instead: its
# nearly collinear rows and columns after the planar jitter are where the
# Delaunay tolerances of the planar interpolation decide the triangles.
grid = len(sys.argv) > 3 and sys.argv[3] == 'grid'
nx, ny = (10, 8) if grid else (7, 6)
pts = [(0.1 * i / nx, 0.08 * j / ny, 0.0) for j in range(ny + 1) for i in range(nx + 1)]
pid = lambda i, j: j * (nx + 1) + i
extra = len(pts)
if not grid: pts.append((0.1 * 3.5 / nx, 0.08 * 3 / ny, 0.0))
tris, quads, polys = [], [], []
for j in range(ny):
    for i in range(nx):
        a, b, c, e = pid(i, j), pid(i + 1, j), pid(i + 1, j + 1), pid(i, j + 1)
        if grid: quads.append([a, b, c, e])
        elif (i, j) == (3, 3): polys.append([a, extra, b, c, e])
        elif (i + j) % 3 == 0: tris += [[a, b, c], [a, c, e]]
        else: quads.append([a, b, c, e])
faces = tris + quads + polys
def cen(f):
    return [sum(pts[v][k] for v in f) / len(f) for k in range(3)]
class W:
    def __init__(s, path): s.f = open(path, 'wb')
    def s(s, t):
        if binary: s.f.write(t.encode().ljust(80, b'\0')[:80])
        else: s.f.write((t + '\n').encode())
    def i(s, v):
        if binary: s.f.write(struct.pack('<i', v))
        else: s.f.write(('%10d\n' % v).encode())
    def r(s, v):
        if binary: s.f.write(struct.pack('<f', v))
        else: s.f.write(('%12.5e\n' % v).encode())
g = W(d + '/data/geometry')
if binary: g.s('C Binary')
g.s('Ensight Geometry File'); g.s('Written by mkens'); g.s('node id assign'); g.s('element id assign')
g.s('part'); g.i(1); g.s('window'); g.s('coordinates'); g.i(len(pts))
for k in range(3):
    for p in pts: g.r(p[k])
for name, blk in (('tria3', tris), ('quad4', quads)):
    g.s(name); g.i(len(blk))
    for f in blk:
        for v in f: g.i(v + 1)
g.s('nsided'); g.i(len(polys))
for f in polys: g.i(len(f))
for f in polys:
    for v in f: g.i(v + 1)
g.f.close()
times = [0, 1e-05, 2e-05]
for n, t in enumerate(times):
    os.makedirs(d + '/data/%08d' % n, exist_ok=True)
    w = W(d + '/data/%08d/p' % n)
    w.s('p'); w.s('part'); w.i(1)
    for name, blk in (('tria3', tris), ('quad4', quads), ('nsided', polys)):
        if not blk: continue  # as OpenFOAM's writer: no header for an empty element type
        w.s(name)
        for f in blk:
            x, y, _ = cen(f)
            w.r(1e5 + 2000 * math.sin(2 * math.pi * x / 0.1 + 3e4 * t) * (1 + 3 * y) + 500 * (n == 1) * x)
    w.f.close()
open(d + '/windowPatch.case', 'w').write("""FORMAT
type: ensight gold

GEOMETRY
model:  data/geometry

VARIABLE
scalar per element:     1  p  data/********/p

TIME
time set:               1
number of steps:        3
filename start number:  0
filename increment:     1
time values:
0 1e-05 2e-05
""")
