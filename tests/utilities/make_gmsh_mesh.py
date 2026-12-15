#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a synthetic Gmsh mesh for the gmshToFoam gate.

usage: make_gmsh_mesh.py <out.msh> <1|2|4> [flip] [tet] [extra]

A unit box of 4x4x4 blocks: hexahedra, a column of prisms and blocks split
into six pyramids (or, with tet, every block split into six tetrahedra).
Physical volumes left/right become cellZones; physical surfaces inlet,
outlet and walls become patches, the internal plane baffle a faceZone; the
z faces carry no physical surface (defaultFaces). flip writes some cells
inside out. Version 1 is $NOD/$ELM, 2 is MSH 2.2, 4 is MSH 4.1 with
$Entities (plus one entity without a physical tag). extra adds a point
and a line element first (gmshToFoam skips them in versions 1 and 2)."""
import sys
out, ver = sys.argv[1], sys.argv[2]; flip = 'flip' in sys.argv[3:]; tet = 'tet' in sys.argv[3:]; extra = 'extra' in sys.argv[3:]
N = 4; h = 0.25
pts = {}
def P(x, y, z):
    k = (round(x, 9), round(y, 9), round(z, 9))
    if k not in pts: pts[k] = len(pts) + 1
    return pts[k]
cells = []  # (gtype, nodes, physVol)
def hexn(i, j, k):
    c = [(i,j,k),(i+1,j,k),(i+1,j+1,k),(i,j+1,k),(i,j,k+1),(i+1,j,k+1),(i+1,j+1,k+1),(i,j+1,k+1)]
    return [P(a*h, b*h, c_*h) for a, b, c_ in c]
cnt = 0
for k in range(N):
    for j in range(N):
        for i in range(N):
            v = 1 if i < 2 else 2
            n = hexn(i, j, k); cnt += 1
            if tet:
                for a, b in ((1, 2), (1, 5), (3, 2), (3, 7), (4, 5), (4, 7)):  # Kuhn split along 0-6
                    tt = [n[0], n[a], n[b], n[6]]
                    if flip and (cnt + a + b) % 3 == 0: tt = [tt[0], tt[2], tt[1], tt[3]]
                    cells.append((4, tt, v))
            elif i == 3 and j == 1:  # prism column, split along xy diagonal
                a = [n[0], n[1], n[2], n[4], n[5], n[6]]; b = [n[0], n[2], n[3], n[4], n[6], n[7]]
                if flip and k % 2 == 0: a = [a[0], a[2], a[1], a[3], a[5], a[4]]
                cells += [(6, a, v), (6, b, v)]
            elif (i + j + k) % 5 == 2 and not (i == 3 and j == 1):  # 6 pyramids
                c = P((i+.5)*h, (j+.5)*h, (k+.5)*h)
                quads = [[n[0],n[3],n[2],n[1]],[n[4],n[5],n[6],n[7]],[n[0],n[1],n[5],n[4]],
                         [n[3],n[7],n[6],n[2]],[n[0],n[4],n[7],n[3]],[n[1],n[2],n[6],n[5]]]
                for qi, q in enumerate(quads):
                    if flip and qi % 3 == 1: q = q[::-1]
                    cells.append((7, q + [c], v))
            else:
                if flip and cnt % 4 == 0: n = n[4:] + n[:4]
                cells.append((5, n, v))
# boundary/zone faces from cell faces
FACES = {4: [[1,2,3],[0,3,2],[0,1,3],[0,2,1]], 5: [[0,4,7,3],[1,2,6,5],[0,1,5,4],[3,7,6,2],[0,3,2,1],[4,5,6,7]],
         6: [[0,2,1],[3,4,5],[0,3,5,2],[1,2,5,4],[0,1,4,3]],
         7: [[0,3,2,1],[0,4,3],[3,4,2],[1,2,4],[0,1,4]]}
coord = {v: k for k, v in pts.items()}
faces = {}
for t, n, _ in cells:
    for f in FACES[t]:
        fn = [n[x] for x in f]; key = tuple(sorted(fn))
        faces.setdefault(key, []).append(fn)
L = N * h; surf = []  # (gtype, nodes, phys)
seen = set()
for key, fl in faces.items():
    fn = fl[0]; xs = [coord[p] for p in fn]
    allx = lambda val, d: all(abs(c[d] - val) < 1e-9 for c in xs)
    phys = None
    if len(fl) == 1:
        if allx(0, 0): phys = 3
        elif allx(L, 0): phys = 4
        elif allx(0, 1) or allx(L, 1): phys = 5
    elif allx(2 * h, 0): phys = 6
    if phys: surf.append((2 if len(fn) == 3 else 3, fn, phys))
names = {1: (3, 'left'), 2: (3, 'right'), 3: (2, 'inlet'), 4: (2, 'outlet'), 5: (2, 'walls'), 6: (2, 'baffle')}
if extra: surf = [(15, [1], 3), (1, [1, 2], 3)] + surf
o = open(out, 'w')
fmt = lambda x: repr(float(x))
if ver == '1':
    o.write('$NOD\n%d\n' % len(pts))
    for k, v in sorted(pts.items(), key=lambda kv: kv[1]): o.write('%d %s %s %s\n' % (v, *map(fmt, k)))
    o.write('$ENDNOD\n$ELM\n%d\n' % (len(surf) + len(cells)))
    e = 0
    for t, n, p in surf + cells:
        e += 1; o.write('%d %d %d %d %d %s\n' % (e, t, p, p, len(n), ' '.join(map(str, n))))
    o.write('$ENDELM\n')
elif ver == '2':
    o.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n%d\n' % len(names))
    for k, (d, nm) in names.items(): o.write('%d %d "%s"\n' % (d, k, nm))
    o.write('$EndPhysicalNames\n$Nodes\n%d\n' % len(pts))
    for k, v in sorted(pts.items(), key=lambda kv: kv[1]): o.write('%d %s %s %s\n' % (v, *map(fmt, k)))
    o.write('$EndNodes\n$Elements\n%d\n' % (len(surf) + len(cells)))
    e = 0
    for t, n, p in surf + cells:
        e += 1; o.write('%d %d 2 %d %d %s\n' % (e, t, p, p, ' '.join(map(str, n))))
    o.write('$EndElements\n')
else:
    o.write('$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$PhysicalNames\n%d\n' % len(names))
    for k, (d, nm) in names.items(): o.write('%d %d "%s"\n' % (d, k, nm))
    o.write('$EndPhysicalNames\n')
    # entities: surfaces 3..6 tagged with physical, plus surface 7 untagged (unused); volumes 1,2
    o.write('$Entities\n0 0 5 2\n')
    for s in (3, 4, 5, 6): o.write('%d 0 0 0 1 1 1 1 %d 0\n' % (s, s))
    o.write('7 0 0 0 1 1 1 0 0\n')
    for vv in (1, 2): o.write('%d 0 0 0 1 1 1 1 %d 0\n' % (vv, vv))
    o.write('$EndEntities\n')
    np_ = len(pts); o.write('$Nodes\n1 %d 1 %d\n3 1 0 %d\n' % (np_, np_, np_))
    srt = sorted(pts.items(), key=lambda kv: kv[1])
    for k, v in srt: o.write('%d\n' % v)
    for k, v in srt: o.write('%s %s %s\n' % tuple(map(fmt, k)))
    o.write('$EndNodes\n')
    blocks = {}
    for t, n, p in surf: blocks.setdefault((2 if t > 1 else t, p, t), []).append(n)
    for t, n, p in cells: blocks.setdefault((3, p, t), []).append(n)
    ne = len(surf) + len(cells)
    o.write('$Elements\n%d %d 1 %d\n' % (len(blocks), ne, ne))
    e = 0
    for (d, p, t), lst in blocks.items():
        o.write('%d %d %d %d\n' % (d, p, t, len(lst)))
        for n in lst: e += 1; o.write('%d %s\n' % (e, ' '.join(map(str, n))))
    o.write('$EndElements\n')
print(out, len(pts), 'points', len(cells), 'cells', len(surf), 'faces')
