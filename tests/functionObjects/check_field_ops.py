#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# check_field_ops.py <vela time dir> <OpenFOAM time dir>
#
# Lambda2: VelaCFD's field against minus the middle eigenvalue of
# S&S + W&W computed here from OpenFOAM's grad(U) (OpenFOAM v1912's own
# Lambda2 differs from that in part of the cells: its eigenvalue solver).
# div(phi): both fields are round-off (continuity residual) next to the
# cell flux scale |U|/cbrt(V); checked to be so.
# Pure Python (the CI runner has no numpy); eigenvalues by Jacobi rotations,
# independent of VelaCFD's trigonometric solver.
import math
import re
import sys


def internal(path):
    text = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", text)
    n = int(m.group(2))
    body = text[m.end():]
    if m.group(1) == "scalar":
        return [float(x) for x in body.split(")", 1)[0].split()[:n]]
    rows = re.findall(r"\(([^()]*)\)", body)[:n]
    return [[float(x) for x in r.split()] for r in rows]


def eigenvalues(a):
    """Sorted eigenvalues of a symmetric 3x3 matrix (list of rows), Jacobi."""
    a = [row[:] for row in a]
    for _ in range(50):
        off = a[0][1] ** 2 + a[0][2] ** 2 + a[1][2] ** 2
        if off <= 1e-30 * (a[0][0] ** 2 + a[1][1] ** 2 + a[2][2] ** 2) or off == 0:
            break
        for p, q in ((0, 1), (0, 2), (1, 2)):
            if a[p][q] == 0:
                continue
            theta = (a[q][q] - a[p][p]) / (2 * a[p][q])
            t = math.copysign(1.0, theta) / (abs(theta) + math.sqrt(theta * theta + 1))
            c = 1 / math.sqrt(t * t + 1)
            s = t * c
            for k in range(3):  # columns p, q
                akp, akq = a[k][p], a[k][q]
                a[k][p], a[k][q] = c * akp - s * akq, s * akp + c * akq
            for k in range(3):  # rows p, q
                apk, aqk = a[p][k], a[q][k]
                a[p][k], a[q][k] = c * apk - s * aqk, s * apk + c * aqk
    return sorted(a[i][i] for i in range(3))


def lambda2(g):
    G = [g[0:3], g[3:6], g[6:9]]
    S = [[0.5 * (G[i][j] + G[j][i]) for j in range(3)] for i in range(3)]
    W = [[0.5 * (G[i][j] - G[j][i]) for j in range(3)] for i in range(3)]
    M = [[sum(S[i][k] * S[k][j] + W[i][k] * W[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
    M = [[0.5 * (M[i][j] + M[j][i]) for j in range(3)] for i in range(3)]
    return -eigenvalues(M)[1]


def main():
    vela, ref = sys.argv[1], sys.argv[2]
    ok = True
    expected = [lambda2(g) for g in internal(f"{ref}/grad(U)")]
    L = internal(f"{vela}/Lambda2")
    rel = max(abs(a - b) for a, b in zip(L, expected)) / max(abs(x) for x in expected)
    print(f"  Lambda2 vs eigenvalues of OpenFOAM's grad(U): rel {rel:.2e}", "OK" if rel < 1e-8 else "FAILED")
    ok = ok and rel < 1e-8
    U = internal(f"{vela}/U")
    V = internal(f"{vela}/V")
    scale = max(math.sqrt(u[0] ** 2 + u[1] ** 2 + u[2] ** 2) / v ** (1 / 3) for u, v in zip(U, V))
    for name, d in (("vela", internal(f"{vela}/div(phi)")), ("OpenFOAM", internal(f"{ref}/div(phi)"))):
        r = max(abs(x) for x in d) / scale
        print(f"  div(phi) ({name}) relative to |U|/cbrt(V): {r:.2e}", "OK" if r < 1e-6 else "FAILED")
        ok = ok and r < 1e-6
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
