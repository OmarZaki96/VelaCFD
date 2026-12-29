#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""C-grid around the RAE 2822 aerofoil, written straight as a one-cell-thick
OpenFOAM polyMesh (chord 1, span 0.1). Plain Python, no NumPy.

Surface: the measured model ordinates of AGARD AR-138 (Cook, McDonald and
Firmin 1979), Table 6.1, in data/rae2822/ordinates.txt, splined in
t = sqrt(x/c) (not-a-knot cubic). Patches: wall, farfield (a C of radius 50
chords round the leading edge, closed by straight lines 50 chords behind the
trailing edge), frontAndBack (empty).

Level L scales the cell counts by 1.5**L: 80 cells along each surface, 32 along
each wake line and 48 off the wall at level 0 (10,752 cells), first cell
6e-6 chord at level 0 divided by 1.5**L.

usage: rae2822_mesh.py <case dir> [level]"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def solve(A, b):
    """Dense Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(M[r][c]))
        M[c], M[p] = M[p], M[c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                for k in range(c, n + 1):
                    M[r][k] -= f * M[c][k]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        x[r] = (M[r][n] - sum(M[r][k] * x[k] for k in range(r + 1, n))) / M[r][r]
    return x


class Spline:
    """Not-a-knot cubic spline y(t) with first derivative."""

    def __init__(self, t, y):
        n = len(t)
        h = [t[i + 1] - t[i] for i in range(n - 1)]
        A = [[0.0] * n for _ in range(n)]
        b = [0.0] * n
        # unknowns: second derivatives m_i
        A[0][0], A[0][1], A[0][2] = h[1], -(h[0] + h[1]), h[0]
        A[n - 1][n - 3], A[n - 1][n - 2], A[n - 1][n - 1] = h[n - 2], -(h[n - 3] + h[n - 2]), h[n - 3]
        for i in range(1, n - 1):
            A[i][i - 1], A[i][i], A[i][i + 1] = h[i - 1], 2 * (h[i - 1] + h[i]), h[i]
            b[i] = 6 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1])
        self.t, self.y, self.h, self.m = t, y, h, solve(A, b)

    def _seg(self, x):
        lo, hi = 0, len(self.t) - 2
        while lo < hi:
            mid = (lo + hi + 1) // 2
            if self.t[mid] <= x:
                lo = mid
            else:
                hi = mid - 1
        return lo

    def __call__(self, x, der=0):
        i = self._seg(x)
        h, m, y = self.h[i], self.m, self.y
        a, b = self.t[i + 1] - x, x - self.t[i]
        if der == 0:
            return (m[i] * a ** 3 + m[i + 1] * b ** 3) / (6 * h) + (y[i] / h - m[i] * h / 6) * a \
                + (y[i + 1] / h - m[i + 1] * h / 6) * b
        return (-m[i] * a ** 2 + m[i + 1] * b ** 2) / (2 * h) - (y[i] / h - m[i] * h / 6) \
            + (y[i + 1] / h - m[i + 1] * h / 6)


def unit(v):
    n = math.hypot(v[0], v[1])
    return (v[0] / n, v[1] / n)


def geom(n, d0, L):
    """n+1 node distances from 0 to L, geometric from the first spacing d0."""
    if abs(n * d0 - L) < 1e-12:
        return [L * k / n for k in range(n + 1)]
    lo, hi = 1.0 + 1e-12, 2.0
    for _ in range(200):
        r = 0.5 * (lo + hi)
        if d0 * (r ** n - 1) / (r - 1) > L:
            hi = r
        else:
            lo = r
    out, s = [0.0], 0.0
    for k in range(n):
        s += d0 * r ** k
        out.append(s)
    return out


def interp(x, xs, ys):
    lo, hi = 0, len(xs) - 2
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if xs[mid] <= x:
            lo = mid
        else:
            hi = mid - 1
    w = (x - xs[lo]) / (xs[lo + 1] - xs[lo]) if xs[lo + 1] > xs[lo] else 0.0
    w = min(max(w, 0.0), 1.0)
    return ys[lo] + w * (ys[lo + 1] - ys[lo])


def main():
    case = sys.argv[1]
    lev = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    f = 1.5 ** lev
    NS, NW, NJ = int(round(80 * f)), int(round(32 * f)), int(round(48 * f))
    ds0, R, span = 6e-6 / f, 50.0, 0.1
    TW, TO = 0.3, 0.5

    xg, zl, zu = [], [], []
    for line in open(os.path.join(HERE, 'data/rae2822/ordinates.txt')):
        w = line.split()
        if len(w) == 3 and not line.lstrip().startswith('#'):
            xg.append(float(w[0])); zl.append(-float(w[1])); zu.append(float(w[2]))
    tg = [math.sqrt(x) for x in xg]
    su, sl = Spline(tg, zu), Spline(tg, zl)

    xs = [1 - math.cos(0.5 * math.pi * k / NS) for k in range(NS + 1)]
    xs[-1] = 1.0
    up = [(x, su(math.sqrt(x))) for x in xs]
    lo = [(x, sl(math.sqrt(x))) for x in xs]
    wx = [1 + d for d in geom(NW, xs[-1] - xs[-2], R)]
    wake = [(x, 0.0) for x in wx]
    inner = wake[::-1] + lo[::-1][1:] + up[1:] + wake[1:]
    NI = len(inner) - 1
    iTEl, iTEu = NW, NW + 2 * NS

    def nrm(x, upper):
        t = math.sqrt(min(max(x, 0.0), 1.0))
        tz = (su if upper else sl)(t, 1)
        return unit((-tz, 2 * t)) if upper else unit((tz, -2 * t))
    n0 = [(0.0, -1.0)] * iTEl + [nrm(p[0], False) for p in lo[::-1]] \
        + [nrm(p[0], True) for p in up[1:]] + [(0.0, 1.0)] * (NI - iTEu)
    n0[iTEl + NS] = (-1.0, 0.0)
    n0[iTEl] = unit((n0[iTEl][0], n0[iTEl][1] - 1))
    n0[iTEu] = unit((n0[iTEu][0], n0[iTEu][1] + 1))
    for _ in range(int(100 * f * f)):
        n0 = [n0[0]] + [unit((0.25 * n0[i - 1][0] + 0.5 * n0[i][0] + 0.25 * n0[i + 1][0],
                              0.25 * n0[i - 1][1] + 0.5 * n0[i][1] + 0.25 * n0[i + 1][1]))
                        for i in range(1, NI)] + [n0[NI]]

    dsi = [math.hypot(inner[i + 1][0] - inner[i][0], inner[i + 1][1] - inner[i][1]) for i in range(NI)]
    Lc = 2 * R + math.pi * R

    def ccurve(l):
        if l <= R:
            return (1 + R - l, -R)
        if l <= R + math.pi * R:
            a = -0.5 * math.pi - (l - R) / R
            return (1 + R * math.cos(a), R * math.sin(a))
        return (1 + (l - R - math.pi * R), R)
    ls = [0.0] * (NI + 1)
    for i0, i1, l0, l1 in ((0, iTEl, 0, R), (iTEl, iTEu, R, R + math.pi * R), (iTEu, NI, R + math.pi * R, Lc)):
        w = [math.log(d) for d in dsi[i0:i1]]
        for _ in range(300):
            w = [w[0]] + [0.25 * w[k - 1] + 0.5 * w[k] + 0.25 * w[k + 1] for k in range(1, len(w) - 1)] + [w[-1]]
        c = [0.0]
        for v in w:
            c.append(c[-1] + math.exp(v))
        for k in range(i1 - i0 + 1):
            ls[i0 + k] = l0 + (l1 - l0) * c[k] / c[-1]
    outer = [ccurve(l) for l in ls]

    NU = 4000
    uu = [k / NU for k in range(NU + 1)]
    H = [(2 * u ** 3 - 3 * u ** 2 + 1, u ** 3 - 2 * u ** 2 + u, -2 * u ** 3 + 3 * u ** 2, u ** 3 - u ** 2) for u in uu]
    P = []
    for i in range(NI + 1):
        P0, P1 = inner[i], outer[i]
        L = math.hypot(P1[0] - P0[0], P1[1] - P0[1])
        d1 = ((P1[0] - P0[0]) / L, (P1[1] - P0[1]) / L)
        C = [tuple(h0 * P0[k] + h1 * n0[i][k] * TW * L + h2 * P1[k] + h3 * d1[k] * TO * L for k in range(2))
             for h0, h1, h2, h3 in H]
        cl = [0.0]
        for k in range(NU):
            cl.append(cl[-1] + math.hypot(C[k + 1][0] - C[k][0], C[k + 1][1] - C[k][1]))
        cx, cy = [c[0] for c in C], [c[1] for c in C]
        P.append([(interp(d, cl, cx), interp(d, cl, cy)) for d in geom(NJ, ds0, cl[-1])])

    pid = [[-1] * (NJ + 1) for _ in range(NI + 1)]
    pts = []
    for i in range(NI + 1):
        for j in range(NJ + 1):
            if j == 0 and i > iTEu:
                pid[i][j] = pid[NI - i][0]
                continue
            pid[i][j] = len(pts)
            pts.append(P[i][j])
    npl = len(pts)

    def cell(i, j):
        return i * NJ + j
    cc = [(sum(P[a][b][0] for a in (i, i + 1) for b in (j, j + 1)) / 4,
           sum(P[a][b][1] for a in (i, i + 1) for b in (j, j + 1)) / 4) for i in range(NI) for j in range(NJ)]

    def quad(own, a, b):
        pa, pb = pts[a], pts[b]
        nx, ny = pb[1] - pa[1], -(pb[0] - pa[0])
        if nx * ((pa[0] + pb[0]) / 2 - cc[own][0]) + ny * ((pa[1] + pb[1]) / 2 - cc[own][1]) < 0:
            a, b = b, a
        return (a, b, b + npl, a + npl)
    internal, wall, far = [], [], []
    for i in range(NI):
        for j in range(NJ):
            c = cell(i, j)
            e = (pid[i + 1][j], pid[i + 1][j + 1])
            if i + 1 < NI:
                internal.append((c, cell(i + 1, j), e))
            else:
                far.append((c, e))
            e = (pid[i + 1][j + 1], pid[i][j + 1])
            if j + 1 < NJ:
                internal.append((c, cell(i, j + 1), e))
            else:
                far.append((c, e))
            if i == 0:
                far.append((c, (pid[0][j + 1], pid[0][j])))
            if j == 0:
                e = (pid[i][0], pid[i + 1][0])
                if i < iTEl:
                    internal.append((c, cell(NI - 1 - i, 0), e))
                elif i < iTEu:
                    wall.append((c, e))
    internal = sorted((min(o, n), max(o, n), quad(min(o, n), *e)) for o, n, e in internal)
    faces = [q for _, _, q in internal]
    owner = [o for o, _, _ in internal]
    nei = [n for _, n, _ in internal]
    patches = []
    for name, ty, lst in (('wall', 'wall', wall), ('farfield', 'patch', far)):
        st = len(faces)
        for o, e in lst:
            faces.append(quad(o, *e)); owner.append(o)
        patches.append((name, ty, st, len(faces) - st))
    st = len(faces)
    for i in range(NI):
        for j in range(NJ):
            q = [pid[i][j], pid[i + 1][j], pid[i + 1][j + 1], pid[i][j + 1]]
            a = [pts[k] for k in q]
            A = 0.5 * sum(a[k][0] * a[(k + 1) % 4][1] - a[(k + 1) % 4][0] * a[k][1] for k in range(4))
            faces.append(tuple(q[::-1] if A > 0 else q)); owner.append(cell(i, j))
            faces.append(tuple(k + npl for k in (q if A > 0 else q[::-1]))); owner.append(cell(i, j))
    patches.append(('frontAndBack', 'empty', st, len(faces) - st))

    d = os.path.join(case, 'constant/polyMesh')
    os.makedirs(d, exist_ok=True)

    def head(cls, obj):
        return ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n'
                '    location    "constant/polyMesh";\n    object      %s;\n}\n\n' % (cls, obj))
    P3 = [(x, y, 0.0) for x, y in pts] + [(x, y, span) for x, y in pts]
    with open(d + '/points', 'w') as o:
        o.write(head('vectorField', 'points') + '%d\n(\n' % len(P3))
        o.writelines('(%.15g %.15g %.15g)\n' % p for p in P3)
        o.write(')\n')
    with open(d + '/faces', 'w') as o:
        o.write(head('faceList', 'faces') + '%d\n(\n' % len(faces))
        o.writelines('4(%d %d %d %d)\n' % q for q in faces)
        o.write(')\n')
    for nm, arr in (('owner', owner), ('neighbour', nei)):
        with open(d + '/' + nm, 'w') as o:
            o.write(head('labelList', nm) + '%d\n(\n' % len(arr))
            o.writelines('%d\n' % v for v in arr)
            o.write(')\n')
    with open(d + '/boundary', 'w') as o:
        o.write(head('polyBoundaryMesh', 'boundary') + '%d\n(\n' % len(patches))
        for nm, ty, s0, n in patches:
            grp = '        inGroups        1(%s);\n' % ty if ty != 'patch' else ''
            o.write('    %s\n    {\n        type            %s;\n%s        nFaces          %d;\n'
                    '        startFace       %d;\n    }\n' % (nm, ty, grp, n, s0))
        o.write(')\n')
    print('RAE 2822 C-grid level %d: %d cells (%d x %d), %d wall faces' % (lev, NI * NJ, NI, NJ, len(wall)))


if __name__ == '__main__':
    main()
