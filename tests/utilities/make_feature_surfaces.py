#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write the synthetic surfaceFeatureExtract cases of the utility gate.

usage: make_feature_surfaces.py <root> [--of13]

Each case is <root>/<name> with system/controlDict,
system/surfaceFeatureExtractDict and constant/triSurface/<surfaces>:
regions (STL solids, OBJ groups), open and non-manifold edges, merged
STL points, degenerate faces, plane and open-edge subsets, baffles,
binary output, writeObj, trimFeatures on flat grids, insideBox/outsideBox
subsets and geometricTestOnly.

--of13 writes the same cases for OpenFOAM 13's surfaceFeatures instead
(constant/geometry, system/surfaceFeaturesDict with one sub-dictionary per
surface; entries whose options VelaCFD refuses there are left out) and a
`folds` case of folded strips (the flat-edge tolerance)."""
import math, os, random, struct, sys

root = sys.argv[1]
of13 = '--of13' in sys.argv[2:]
UNSUPPORTED13 = ('baffles', 'plane', 'openEdges no', 'nonManifoldEdges no')


def case(name, entries, fmt='ascii', prec=6):
    d = os.path.join(root, name)
    os.makedirs(os.path.join(d, 'system'), exist_ok=True)
    os.makedirs(os.path.join(d, 'constant', 'triSurface'), exist_ok=True)
    with open(os.path.join(d, 'system', 'controlDict'), 'w') as f:
        f.write('FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n'
                'application none; startFrom startTime; startTime 0; stopAt endTime; endTime 1;\n'
                'deltaT 1; writeControl timeStep; writeInterval 1; writeFormat %s;\n'
                'writePrecision %d; writeCompression off; timeFormat general; timePrecision 6;\n' % (fmt, prec))
    if of13:
        os.rmdir(os.path.join(d, 'constant', 'triSurface'))
        os.makedirs(os.path.join(d, 'constant', 'geometry'), exist_ok=True)
        body = ''
        for k, v in entries:
            if any(u in x for x in v for u in UNSUPPORTED13):
                continue
            v = [x.replace('extractFromSurfaceCoeffs { ', '').replace('; }', ';') if 'Coeffs' in x else x for x in v]
            body += '%s\n{\n    surfaces ("%s");\n%s}\n\n' % (k.replace('.', '_'), k, ''.join('    %s\n' % x for x in v))
        with open(os.path.join(d, 'system', 'surfaceFeaturesDict'), 'w') as f:
            f.write('FoamFile { version 2.0; format ascii; class dictionary; object surfaceFeaturesDict; }\n\n' + body)
        return os.path.join(d, 'constant', 'geometry')
    body = ''.join('%s\n{\n    extractionMethod extractFromSurface;\n%s}\n\n' % (k, ''.join('    %s\n' % x for x in v))
                   for k, v in entries)
    with open(os.path.join(d, 'system', 'surfaceFeatureExtractDict'), 'w') as f:
        f.write('FoamFile { version 2.0; format ascii; class dictionary; object surfaceFeatureExtractDict; }\n\n' + body)
    return os.path.join(d, 'constant', 'triSurface')


def write_obj(path, pts, tris, groups=None):
    out = ['# generated'] + ['v %.17g %.17g %.17g' % p for p in pts]
    cur = None
    for k, t in enumerate(tris):
        g = groups[k] if groups else None
        if g is not None and g != cur:
            out.append('g %s' % g)
            cur = g
        out.append('f %d %d %d' % (t[0] + 1, t[1] + 1, t[2] + 1))
    open(path, 'w').write('\n'.join(out) + '\n')


def write_stl(path, pts, tris, solids):
    """solids: list of (name, [face indices]) blocks, in file order."""
    out = []
    for name, faces in solids:
        out.append('solid %s' % name)
        for k in faces:
            out.append('  facet normal 0 0 0\n    outer loop')
            for v in tris[k]:
                out.append('      vertex %.9g %.9g %.9g' % pts[v])
            out.append('    endloop\n  endfacet')
        out.append('endsolid %s' % name)
    open(path, 'w').write('\n'.join(out) + '\n')


def write_stl_binary(path, pts, tris):
    b = bytearray(b'binary STL written for the VelaCFD gate'.ljust(80, b' '))
    b += struct.pack('<I', len(tris))
    for t in tris:
        b += struct.pack('<3f', 0, 0, 0)
        for v in t:
            b += struct.pack('<3f', *pts[v])
        b += struct.pack('<H', 0)
    open(path, 'wb').write(bytes(b))


def cube(scale=1.0, off=(0, 0, 0)):
    p = [(off[0] + scale * x, off[1] + scale * y, off[2] + scale * z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    # outward-facing triangles; index = 4x + 2y + z
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    t = []
    for a, b, c, d in quads:
        t += [(a, b, c), (a, c, d)]
    return p, t


def icosphere(level, rng, noise):
    g = (1 + 5 ** 0.5) / 2
    p = [(-1, g, 0), (1, g, 0), (-1, -g, 0), (1, -g, 0), (0, -1, g), (0, 1, g), (0, -1, -g), (0, 1, -g),
         (g, 0, -1), (g, 0, 1), (-g, 0, -1), (-g, 0, 1)]
    t = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    p = [tuple(x / math.sqrt(sum(c * c for c in q)) for x in q) for q in p]
    for _ in range(level):
        mid = {}

        def m(a, b):
            k = (min(a, b), max(a, b))
            if k not in mid:
                q = tuple((p[a][i] + p[b][i]) / 2 for i in range(3))
                r = math.sqrt(sum(c * c for c in q))
                p.append(tuple(c / r for c in q))
                mid[k] = len(p) - 1
            return mid[k]
        nt = []
        for a, b, c in t:
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            nt += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        t = nt
    p = [tuple(round(c * (1 + noise * rng.uniform(-1, 1)), 6) for c in q) for q in p]
    return p, t


def centroid(p, t):
    return tuple(sum(p[v][i] for v in t) / 3 for i in range(3))


def grid(n, blocks):
    """Flat n x n grid of unit squares (two triangles each); blocks maps
    (i, j) to a group name, the rest is group 'a'."""
    p = [(float(i), float(j), 0.0) for j in range(n + 1) for i in range(n + 1)]
    t, g = [], []
    for j in range(n):
        for i in range(n):
            a, b, c, d = j * (n + 1) + i, j * (n + 1) + i + 1, (j + 1) * (n + 1) + i + 1, (j + 1) * (n + 1) + i
            t += [(a, b, c), (a, c, d)]
            g += [blocks.get((i, j), 'a')] * 2
    return p, t, g


rng = random.Random(1912)
on = ['writeObj yes;']

# --- shapes: regions, mixed points, non-manifold, open, merged, degenerate.
ts = case('shapes', [
    ('box.stl', ['includedAngle 150;'] + on),
    ('ball.obj', ['includedAngle 165;'] + on),
    ('fin.stl', ['includedAngle 150;'] + on),
    ('openbox.obj', ['includedAngle 120;'] + on),
    ('plate.stl', ['includedAngle 150;'] + on),
    ('dup.stl', ['includedAngle 150;'] + on),
    ('sliver.obj', ['includedAngle 150;'] + on),
    ('baffle.obj', ['includedAngle 150;', 'baffles (baf);'] + on),
], prec=10)
p, t = cube(0.7, (0.1, -0.2, 0.3))
write_stl(os.path.join(ts, 'box.stl'), p, t, [('walls', list(range(0, 6))), ('lid', [6, 7]), ('walls', list(range(8, 12)))])
bp, bt = icosphere(2, rng, 0.08)
bg = ['n' if centroid(bp, f)[2] > 0.3 else ('e' if centroid(bp, f)[0] > 0 else 'w') for f in bt]
write_obj(os.path.join(ts, 'ball.obj'), bp, bt, bg)
p, t = cube()
p = p + [(0.5, -0.8, -0.6)]
t = t + [(0, 4, 8)]  # a fin on edge 0-4: three faces
write_stl(os.path.join(ts, 'fin.stl'), p, t, [('cube', list(range(12))), ('fin', [12])])
p, t = cube()
write_obj(os.path.join(ts, 'openbox.obj'), p, [f for k, f in enumerate(t) if k not in (10, 11)])
gp, gt, gg = grid(4, {(1, 1): 'b', (2, 1): 'b', (1, 2): 'b'})
gp = [(x, y, 0.02 * x * y) for x, y, _ in gp]
write_stl(os.path.join(ts, 'plate.stl'), gp, gt,
          [('a', [k for k in range(len(gt)) if gg[k] == 'a']), ('b', [k for k in range(len(gt)) if gg[k] == 'b'])])
# Merged points: copies within the tolerance and copies just outside it.
p, t = cube(2.0)
write_stl(os.path.join(ts, 'dup.stl'), p, t, [('s', list(range(12)))])
lines = open(os.path.join(ts, 'dup.stl')).read().replace('vertex 2 2 2', 'vertex 2.0000001 2 2', 1)
open(os.path.join(ts, 'dup.stl'), 'w').write(lines)
# A degenerate (zero-area) face and a sliver.
p, t = cube()
p = p + [(0.5, 0.0, 0.0)]
t = [f for k, f in enumerate(t) if k not in (4, 5)] + [(8, 4, 5), (8, 5, 1), (8, 1, 0), (0, 4, 8)]
write_obj(os.path.join(ts, 'sliver.obj'), p, t)
p, t = cube()
write_obj(os.path.join(ts, 'baffle.obj'), p, t, ['baf' if k < 4 else 'wall' for k in range(12)])

# --- subsets.
ts = case('subsets', [
    ('ball.obj', ['includedAngle 165;', 'subsetFeatures { plane (0.3 0.2 1) (0 0 0.1); }', 'writeObj no;']),
    ('openbox.obj', ['includedAngle 120;', 'subsetFeatures { openEdges no; }'] + on),
    ('plate.stl', ['extractFromSurfaceCoeffs { includedAngle 150; }', 'subsetFeatures { openEdges no; nonManifoldEdges no; }', 'writeObj no;']),
])
write_obj(os.path.join(ts, 'ball.obj'), bp, bt, bg)
p, t = cube()
write_obj(os.path.join(ts, 'openbox.obj'), p, [f for k, f in enumerate(t) if k not in (10, 11)])
write_stl(os.path.join(ts, 'plate.stl'), gp, gt,
          [('a', [k for k in range(len(gt)) if gg[k] == 'a']), ('b', [k for k in range(len(gt)) if gg[k] == 'b'])])

# --- insideBox/outsideBox subsets (the box also goes to subsetBox.obj /
# deleteBox.obj in the working directory) and geometricTestOnly (region
# changes alone are no features).
if not of13:
    ts = case('boxes', [
        ('ball.obj', ['includedAngle 165;', 'subsetFeatures { insideBox (-0.6 -0.5 -2) (0.5 0.45 0.3); }',
                      'writeObj no;']),
        ('plate.stl', ['includedAngle 150;', 'subsetFeatures { outsideBox (0 0 -1) (0.5 1 1); }', 'writeObj no;']),
    ])
    write_obj(os.path.join(ts, 'ball.obj'), bp, bt, bg)
    write_stl(os.path.join(ts, 'plate.stl'), gp, gt,
              [('a', [k for k in range(len(gt)) if gg[k] == 'a']), ('b', [k for k in range(len(gt)) if gg[k] == 'b'])])
    ts = case('geometric', [
        ('ball.obj', ['extractFromSurfaceCoeffs { includedAngle 165; geometricTestOnly yes; }', 'writeObj no;']),
        ('plate.stl', ['includedAngle 150;', 'geometricTestOnly yes;', 'writeObj no;']),
    ])
    write_obj(os.path.join(ts, 'ball.obj'), bp, bt, bg)
    write_stl(os.path.join(ts, 'plate.stl'), gp, gt,
              [('a', [k for k in range(len(gt)) if gg[k] == 'a']), ('b', [k for k in range(len(gt)) if gg[k] == 'b'])])

# --- binary output, binary STL.
ts = case('binary', [
    ('box.stl', ['includedAngle 150;'] + on),
    ('ball.obj', ['includedAngle 170;', 'writeObj no;']),
], fmt='binary', prec=8)
p, t = cube(0.5)
write_stl_binary(os.path.join(ts, 'box.stl'), p, t)
write_obj(os.path.join(ts, 'ball.obj'), bp, bt, bg)

# --- trimFeatures: region loops on flat grids (one case per entry).
trims = [
    (4, {(1, 1): 'b'}, 'minElem 2;'),
    (4, {(1, 1): 'b'}, 'minElem 1;'),
    (5, {(1, 1): 'b', (2, 1): 'b', (1, 2): 'b', (2, 2): 'b'}, 'minElem 8;'),
    (5, {(1, 1): 'b', (2, 1): 'b', (1, 2): 'b', (2, 2): 'b'}, 'minElem 9;'),
    (5, {(1, 1): 'b', (2, 1): 'b', (1, 2): 'b', (2, 2): 'b'}, 'minLen 7.9;'),
    (5, {(1, 1): 'b', (2, 1): 'b', (1, 2): 'b', (2, 2): 'b'}, 'minLen 8.1;'),
    (6, {(1, 1): 'b', (2, 1): 'b', (3, 1): 'b', (1, 2): 'b', (1, 3): 'b'}, 'minElem 12;'),
    (6, {(1, 1): 'b', (2, 1): 'b', (3, 1): 'b', (1, 2): 'b', (1, 3): 'b'}, 'minElem 13;'),
    (4, {}, 'minElem 16;'),
    (4, {}, 'minElem 17;'),
]
for k, (n, blocks, spec) in enumerate(trims):
    ts = case('trim%d' % k, [('g.obj', ['includedAngle 150;', 'trimFeatures { %s }' % spec, 'writeObj no;'])])
    p, t, g = grid(n, blocks)
    write_obj(os.path.join(ts, 'g.obj'), p, t, g)


# --- OpenFOAM 13 only: strips folded at angles around the flat-edge
# tolerance (cos(0.1), 0.1 in radians) and the feature angle; one region
# per panel (all region edges) and one region (geometric features at an
# included angle of 178 degrees).
def fold(angles, regions):
    a, x, z = 0.0, 0.0, 0.0
    dirs = [0.0]
    for i, t in enumerate(angles):
        a += t if i % 2 == 0 else -t
        dirs.append(a)
    pts2 = [(0.0, 0.0)]
    for d in dirs:
        x += math.cos(math.radians(d))
        z += math.sin(math.radians(d))
        pts2.append((x, z))
    pts = []
    for (x, z) in pts2:
        pts += [(x, 0.0, z), (x, 1.0, z)]
    tris, groups = [], []
    for i in range(len(pts2) - 1):
        b = 2 * i
        tris += [(b, b + 2, b + 3), (b, b + 3, b + 1)]
        groups += ['p%d' % i if regions else 'p'] * 2
    return pts, tris, groups


if not of13:
    # Geometric features flatter than the flat tolerance (0.1 degrees in
    # v1912) are classified flat.
    ts = case('nearflat', [('fold.obj', ['includedAngle 179.95;', 'writeObj no;'])], prec=17)
    p, t, g = fold([0.07, 0.2, 0.08], False)
    write_obj(os.path.join(ts, 'fold.obj'), p, t, g)

if not of13:
    # nonManifoldEdges no on edges of more than two faces: duplicated faces
    # (one normal bin: dropped; flipped copies in the same region: dropped;
    # copies in another region: kept), a fin across a plate (two bins at a
    # feature angle: kept) and odd counts (kept).
    nm = ['includedAngle 150;', 'subsetFeatures { nonManifoldEdges no; }'] + on
    ts = case('nonmanifold', [(n, nm) for n in ('dupcube.obj', 'fin.obj', 'dupfold.obj', 'dupfold2.obj')],
              prec=17)
    p, t = cube()
    write_obj(os.path.join(ts, 'dupcube.obj'), p, t + [(a, c, b) for (a, b, c) in t[2:4]] + [t[6]])
    fp = [(0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (1, 0, 0), (1, 2, 0), (1, 0, 1), (1, 2, 1), (1, 0, -1),
          (1, 2, -1)]
    ft = [(0, 4, 5), (0, 5, 3), (4, 1, 2), (4, 2, 5), (4, 5, 7), (4, 7, 6), (4, 9, 5), (4, 8, 9)]
    write_obj(os.path.join(ts, 'fin.obj'), fp, ft, ['plate'] * 4 + ['fin'] * 4)
    p, t, g = fold([10, 12], False)
    write_obj(os.path.join(ts, 'dupfold.obj'), p, t + [(a, c, b) for (a, b, c) in t], g + g)
    write_obj(os.path.join(ts, 'dupfold2.obj'), p, t + [(a, c, b) for (a, b, c) in t], g + ['q'] * len(t))

if of13:
    angles = [1, 3, 5, 5.7, 5.73, 10, 20, 25, 29, 31, 35, 45]
    ts = case('folds', [
        ('regions.obj', ['includedAngle 150;'] + on),
        ('single.obj', ['includedAngle 178;', 'writeObj no;']),
        ('trimmed.obj', ['includedAngle 150;', 'trimFeatures { minLen 1.5; }', 'writeObj no;']),
    ], prec=17)
    for nm, reg in (('regions', True), ('single', False), ('trimmed', True)):
        p, t, g = fold(angles, reg)
        write_obj(os.path.join(ts, nm + '.obj'), p, t, g)

if of13:
    # A shell between a bumpy sphere and a smaller, off-centre one turned
    # inside out (two groups): point closeness across the gap and through
    # the inner hole, the VTK file, and geometricTestOnly with verboseObj.
    crng = random.Random(13)
    op, otri = icosphere(2, crng, 0.06)
    ip, itri = icosphere(1, crng, 0.04)
    ip = [(0.45 * x + 0.12, 0.45 * y - 0.05, 0.45 * z + 0.03) for (x, y, z) in ip]
    n = len(op)
    pts = op + ip
    tris = otri + [(a + n, c + n, b + n) for (a, b, c) in itri]
    groups = ['outer'] * len(otri) + ['inner'] * len(itri)
    ts = case('closeness', [
        ('shell.obj', ['includedAngle 160;', 'closeness { pointCloseness yes; externalAngleTolerance 70; }',
                       'writeVTK yes;']),
        ('shellGeom.obj', ['includedAngle 160;', 'geometricTestOnly yes;', 'writeObj yes;', 'verboseObj yes;']),
    ])
    for nm in ('shell', 'shellGeom'):
        write_obj(os.path.join(ts, nm + '.obj'), pts, tris, groups)
