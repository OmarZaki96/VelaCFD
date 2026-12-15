#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic legacy ASCII VTK unstructured grid for the
vtkUnstructuredToFoam gate.

usage: make_vtk_mesh.py <file.vtk> [option...]

A 3x2x2 box of curved unit blocks: hexahedra; the column x in [1, 2],
y in [0, 1] as two wedges per block (VTK order, the upper one written
upside down so v1912 swaps it); the block (2, 1, 0) as six pyramids
around its centre with the top one split into two tetrahedra; an unused
point; besides the cells a vertex, a line, a poly-line, triangles, a
quad, a polygon and a polyhedron (skipped), all before or between the
volume cells. Point and cell data: SCALARS (int and float), VECTORS,
NORMALS, a FIELD with two arrays, TEXTURE_COORDINATES and METADATA.

Options:
  nodata    no point/cell data
  split     CELLS/CELL_TYPES given as two blocks (cells appended)
  string    a FIELD array of type string (refused by VelaCFD)
  degenerate  one hexahedron with a repeated point (refused)
  binary    BINARY in the header (refused by both)
"""
import sys

path = sys.argv[1]
opt = set(sys.argv[2:])
NX, NY, NZ = 3, 2, 2
H = 1.0
pts, pid = [], {}


def P(x, y, z):
    k = (x, y, z)
    if k not in pid:
        pid[k] = len(pts)
        pts.append((x * H + 0.037 * y * y, y * H - 0.021 * z * x, z * H + 0.011 * x))
    return pid[k]


def hexpts(i, j, k):
    return [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k),
            P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j + 1, k + 1), P(i, j + 1, k + 1)]


HEXF = [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)]
VTK = {'vertex': 1, 'polyvertex': 2, 'line': 3, 'polyline': 4, 'tri': 5, 'polygon': 7, 'quad': 9,
       'tet': 10, 'hex': 12, 'wedge': 13, 'pyr': 14, 'polyhedron': 42}
elems = []  # (vtk type, labels)
for k in range(NZ):
    for j in range(NY):
        for i in range(NX):
            c = hexpts(i, j, k)
            if i == 1 and j == 0:
                # VTK wedge: (0 1 2) with its normal away from (3 4 5) in v1912's eyes
                lo = [c[0], c[3], c[1], c[4], c[7], c[5]]
                hi = [c[1], c[3], c[2], c[5], c[7], c[6]]
                if k == 1:
                    hi = hi[3:] + hi[:3]  # upside down: v1912 swaps top and bottom
                elems.append(('wedge', lo))
                elems.append(('wedge', hi))
            elif (i, j, k) == (2, 1, 0):
                a = len(pts)
                pts.append(((i + 0.5) * H + 0.01, (j + 0.5) * H - 0.02, (k + 0.5) * H + 0.005))
                for n, f in enumerate(HEXF):
                    b = [c[f[0]], c[f[3]], c[f[2]], c[f[1]]]
                    if n == 5:
                        elems.append(('tet', [b[0], b[1], b[2], a]))
                        elems.append(('tet', [b[0], b[2], b[3], a]))
                    else:
                        elems.append(('pyr', b + [a]))
            else:
                v = list(c)
                if 'degenerate' in opt and (i, j, k) == (0, 0, 0):
                    v[3] = v[2]
                elems.append(('hex', v))
pts.append((9.0, 9.0, 9.0))  # unused point

# Non-volume elements, skipped by the converter, spread through the list.
c0 = hexpts(0, 0, 0)
others = [('vertex', [c0[0]]), ('line', [c0[0], c0[1]]), ('polyline', [c0[0], c0[1], c0[2]]),
          ('tri', [c0[0], c0[1], c0[2]]), ('quad', c0[:4]), ('polygon', c0[:4] + [c0[5]]),
          ('polyvertex', [c0[1], c0[2]]),
          ('polyhedron', [2, 3, c0[0], c0[1], c0[2], 3, c0[0], c0[2], c0[3]])]
mixed = []
for n, e in enumerate(elems):
    if n % 4 == 1 and others:
        mixed.append(others.pop(0))
    mixed.append(e)
mixed += others

nTri = sum(1 for t, _ in mixed if t in ('tri', 'quad', 'polygon'))
nLine = sum(1 for t, _ in mixed if t in ('line', 'polyline'))
nVol = sum(1 for t, _ in mixed if t in ('tet', 'hex', 'wedge', 'pyr'))


def cells_block(lst):
    s = 'CELLS %d %d\n' % (len(lst), sum(len(v) + 1 for _, v in lst))
    for t, v in lst:
        s += '%d %s\n' % (len(v) if t != 'polyhedron' else len(v), ' '.join(map(str, v)))
    s += '\nCELL_TYPES %d\n' % len(lst)
    s += ''.join('%d\n' % VTK[t] for t, _ in lst)
    return s


with open(path, 'w') as o:
    o.write('# vtk DataFile Version 2.0\n')
    o.write('synthetic grid for vtkUnstructuredToFoam\n')
    o.write('BINARY\n' if 'binary' in opt else 'ASCII\n')
    o.write('DATASET UNSTRUCTURED_GRID\n')
    o.write('POINTS %d double\n' % len(pts))
    for p in pts:
        o.write('%.12g %.12g %.12g\n' % p)
    if 'split' in opt:
        h = len(mixed) // 2
        o.write(cells_block(mixed[:h]))
        o.write(cells_block(mixed[h:]))
    else:
        o.write(cells_block(mixed))
    if 'nodata' not in opt:
        nC = nVol + nTri + nLine
        o.write('\nCELL_DATA %d\n' % nC)
        o.write('SCALARS cellId int 1\nLOOKUP_TABLE default\n')
        o.write(' '.join(str(n) for n in range(nC)) + '\n')
        o.write('SCALARS quality float\nLOOKUP_TABLE default\n')
        o.write(' '.join('%.3f' % (0.5 + n * 0.01) for n in range(nC)) + '\n')
        o.write('FIELD FieldData 2\n')
        o.write('density 1 %d double\n' % nC)
        o.write(' '.join('%.4e' % (1.2 + n) for n in range(nC)) + '\n')
        if 'string' in opt:
            o.write('label 1 %d string\n' % nC)
            o.write(''.join('cell%d\n' % n for n in range(nC)))
        else:
            o.write('flags 2 %d vtkIdType\n' % nC)
            o.write(' '.join('%d %d' % (n, -n) for n in range(nC)) + '\n')
        o.write('POINT_DATA %d\n' % len(pts))
        o.write('VECTORS U double\n')
        o.write(''.join('%g %g %g\n' % (p[0], -p[1], 0.5 * p[2]) for p in pts))
        o.write('NORMALS n float\n')
        o.write(''.join('0 0 1\n' for _ in pts))
        o.write('TEXTURE_COORDINATES tc 2 float\n')
        o.write(''.join('%g %g\n' % (p[0], p[1]) for p in pts))
        o.write('METADATA\nINFORMATION 1\nNAME L2_NORM_RANGE LOCATION vtkDataArray\nDATA 2 0 1\n')
