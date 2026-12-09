#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""perturb_points.py <case> <amplitude>: moves every point of the ASCII
constant/polyMesh that is not on a boundary face by a deterministic
pseudo-random offset of up to +-amplitude in each direction (an irregular
mesh for the validation gates; boundary points stay)."""
import re
import sys


def body(path):
    s = open(path).read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//[^\n]*", "", s)
    i = s.index("}", s.index("FoamFile")) + 1
    head, s = s[:i], s[i:]
    m = re.search(r"(\d+)\s*\(", s)
    return head, int(m.group(1)), s[m.end():]


def main():
    case, amp = sys.argv[1], float(sys.argv[2])
    pm = case + "/constant/polyMesh/"
    head, n, b = body(pm + "points")
    pts = [list(map(float, x.split())) for x in re.findall(r"\(([^()]*)\)", b)[:n]]
    _, nf, fb = body(pm + "faces")
    faces = [list(map(int, x.split())) for x in re.findall(r"\d+\s*\(([^()]*)\)", fb)[:nf]]
    nInternal = body(pm + "neighbour")[1]
    onBoundary = {p for f in faces[nInternal:] for p in f}
    seed = 12345
    for i, p in enumerate(pts):
        for k in range(3):
            seed = (1103515245 * seed + 12345) % 2147483648
            if i not in onBoundary:
                p[k] += amp * (2.0 * seed / 2147483648.0 - 1.0)
    with open(pm + "points", "w") as f:
        f.write(head + "\n\n%d\n(\n" % n)
        f.write("".join("(%.15g %.15g %.15g)\n" % tuple(p) for p in pts))
        f.write(")\n")


main()
