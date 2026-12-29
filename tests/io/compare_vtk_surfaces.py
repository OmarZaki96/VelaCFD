#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the points of two legacy-VTK surface files (sampled surfaces):
#   compare_vtk_surfaces.py <ref.vtk> <test.vtk> <tol> <maxFraction>
# Every point of each file is matched to the nearest point of the other;
# a point more than tol away is unmatched. Passes (exit 0) when the share
# of unmatched points of either file is at most maxFraction. Iso surfaces
# through points whose values equal the iso value to the last bit (a plane
# of the mesh lying on the surface) are cut differently by round-off: the
# fraction allows those few points.
import math
import sys


def points(path):
    tokens = open(path).read().split()
    i = tokens.index("POINTS")
    n = int(tokens[i + 1])
    v = [float(x) for x in tokens[i + 3 : i + 3 + 3 * n]]
    return [tuple(v[j : j + 3]) for j in range(0, 3 * n, 3)]


def unmatched(a, b, tol):
    grid = {}
    for p in b:
        grid.setdefault(tuple(math.floor(x / tol) for x in p), []).append(p)
    count = 0
    for p in a:
        key = tuple(math.floor(x / tol) for x in p)
        found = False
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for q in grid.get((key[0] + dx, key[1] + dy, key[2] + dz), ()):
                        if math.dist(p, q) <= tol:
                            found = True
                            break
                    if found:
                        break
                if found:
                    break
            if found:
                break
        count += not found
    return count


def main():
    ref, test, tol, frac = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
    a, b = points(ref), points(test)
    ua, ub = unmatched(a, b, tol), unmatched(b, a, tol)
    ok = len(a) > 0 and ua <= frac * len(a) and ub <= frac * len(b)
    print(f"  {len(a)} / {len(b)} points, unmatched beyond {tol:g}: {ua} / {ub}")
    sys.exit(0 if ok else 1)


main()
