#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Give an ASCII polyMesh hanging vertices (for the zipUpMesh gate).

usage: make_hanging_points.py <polyMeshDir> edge <a> <b> <w> <face>...
       make_hanging_points.py <polyMeshDir> random <seed> <nEdges>

edge: add the point at fraction w along a->b and insert it between a and b
in each listed face. random: pick nEdges random edges (repeats skipped) and
put 1 to 3 evenly spaced points on each into one random face using it."""
import random
import re
import sys


def read(path):
    t = open(path).read()
    i = t.index('\n(', t.index('FoamFile'))
    j = t.rindex('\n)')
    return t[:t.rindex('\n', 0, i)], t[i + 2:j].strip().split('\n'), t[j + 2:]


def main():
    d, mode = sys.argv[1], sys.argv[2]
    hp, pts, tp = read(d + '/points')
    hf, fs, tf = read(d + '/faces')
    P = [tuple(map(float, p.strip('()').split())) for p in pts]
    F = [list(map(int, re.match(r'\d+\((.*)\)', f).group(1).split())) for f in fs]

    def insert(fi, a, b, weights):
        f = F[fi]
        for i in range(len(f)):
            s, t = f[i], f[(i + 1) % len(f)]
            if {s, t} == {a, b}:
                new = []
                for w in weights:
                    P.append(tuple(P[s][c] + w * (P[t][c] - P[s][c]) for c in range(3)))
                    new.append(len(P) - 1)
                F[fi] = f[:i + 1] + new + f[i + 1:]
                return new
        raise SystemExit(f'edge {a}-{b} not in face {fi}')

    if mode == 'edge':
        a, b, w = int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
        faces = [int(x) for x in sys.argv[6:]]
        P.append(tuple(P[a][c] + w * (P[b][c] - P[a][c]) for c in range(3)))
        new = len(P) - 1
        for fi in faces:
            f = F[fi]
            for i in range(len(f)):
                if {f[i], f[(i + 1) % len(f)]} == {a, b}:
                    F[fi] = f[:i + 1] + [new] + f[i + 1:]
                    break
            else:
                raise SystemExit(f'edge {a}-{b} not in face {fi}')
    else:
        random.seed(int(sys.argv[3]))
        edges = {}
        for fi, f in enumerate(F):
            for i in range(len(f)):
                edges.setdefault(tuple(sorted((f[i], f[(i + 1) % len(f)]))), []).append(fi)
        keys = sorted(edges)
        used = set()
        for _ in range(int(sys.argv[4])):
            e = random.choice(keys)
            if e in used:
                continue
            used.add(e)
            fi = random.choice(edges[e])
            k = random.randint(1, 3)
            f = F[fi]
            for i in range(len(f)):
                if {f[i], f[(i + 1) % len(f)]} == set(e):
                    s, t = f[i], f[(i + 1) % len(f)]
                    break
            insert(fi, s, t, [j / (k + 1) for j in range(1, k + 1)])
    pts = ['(%s)' % ' '.join('%.12g' % c for c in p) for p in P]
    open(d + '/points', 'w').write(f'{hp}\n{len(pts)}\n(\n' + '\n'.join(pts) + '\n)' + tp)
    fs = [f'{len(f)}(' + ' '.join(map(str, f)) + ')' for f in F]
    open(d + '/faces', 'w').write(f'{hf}\n{len(fs)}\n(\n' + '\n'.join(fs) + '\n)' + tf)


main()
