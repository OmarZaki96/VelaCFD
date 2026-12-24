#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Test surfaces for tests/meshing/cfmesh_validation.sh: a 2-D channel with
# a tilted square obstacle, extruded in z (the closed boundary of the
# fluid), as an ASCII STL with one solid per patch.
#   cfmesh_cases.py channel <file.stl>   prints the fluid's 2-D area
import math
import sys


def channel(path):
    L, H, Z = 2.0, 1.0, 0.1
    c, s = (0.7, 0.45), 0.2
    a = math.radians(20)
    sq = [(c[0] + s * (math.cos(a + k * math.pi / 2) - math.sin(a + k * math.pi / 2)) / 2,
           c[1] + s * (math.sin(a + k * math.pi / 2) + math.cos(a + k * math.pi / 2)) / 2) for k in range(4)]
    # Outer boundary counter-clockwise, obstacle clockwise (fluid on the left).
    loops = {
        "inlet": [((0, H), (0, 0))],
        "lowerWall": [((0, 0), (L, 0))],
        "outlet": [((L, 0), (L, H))],
        "upperWall": [((L, H), (0, H))],
        "obstacle": [(sq[(k + 1) % 4], sq[k]) for k in range(4)],
    }
    out = []
    for name, segs in loops.items():
        out.append("solid %s\n" % name)
        for (x0, y0), (x1, y1) in segs:
            n = (y1 - y0, -(x1 - x0))
            m = math.hypot(*n)
            n = (n[0] / m, n[1] / m)
            for tri in (((x0, y0, 0), (x1, y1, 0), (x1, y1, Z)), ((x0, y0, 0), (x1, y1, Z), (x0, y0, Z))):
                out.append(" facet normal %.9g %.9g 0\n  outer loop\n" % n)
                for p in tri:
                    out.append("   vertex %.9g %.9g %.9g\n" % p)
                out.append("  endloop\n endfacet\n")
        out.append("endsolid %s\n" % name)
    with open(path, "w") as f:
        f.write("".join(out))
    print("%.12g" % (L * H - s * s))


if __name__ == "__main__":
    {"channel": channel}[sys.argv[1]](sys.argv[2])
