#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Replaces the #codeStream entry of a v1912 tutorial's blockMeshDict with
# the text its code writes, computed here, so that OpenFOAM's package (which
# cannot compile code) can mesh the case as a reference:
#   expand_code_stream.py cylinder <blockMeshDict> <precision>
#     potentialFoam cylinder: 19 vertices and their mirror in z
#   expand_code_stream.py bump2D <blockMeshDict> <precision>
#     simpleFoam bump2D: two 100-point splines of 0.05 sin^4(pi x/0.9 - pi/3)
# Scalars are written as OpenFOAM's stream writes them (%.<precision>g).
import math
import re
import sys


def entry_span(s, key):
    """Start and end of `key #codeStream { ... };` in s."""
    i = s.index(key + " #codeStream")
    j = s.index("{", i)
    depth, k = 0, j
    while True:
        if s.startswith("#{", k):
            k = s.index("#}", k) + 2
            continue
        if s[k] == "{":
            depth += 1
        elif s[k] == "}":
            depth -= 1
            if depth == 0:
                break
        k += 1
    end = s.index(";", k) + 1
    return i, end


def plist(pts, g):
    if len(pts) <= 10:
        return "%d(%s)" % (len(pts), " ".join("(%s %s %s)" % tuple(g(c) for c in p) for p in pts))
    return "\n%d\n(\n%s)\n" % (len(pts), "".join("(%s %s %s)\n" % tuple(g(c) for c in p) for p in pts))


def main():
    mode, path, prec = sys.argv[1], sys.argv[2], int(sys.argv[3])

    def g(v):
        return "%.*g" % (prec, v)

    s = open(path).read()
    if mode == "cylinder":
        pts = [tuple(float(v) for v in m.split(","))
               for m in re.findall(r"points\[\d+\]\s*=\s*point\(([^)]*)\)", s)]
        pts += [(x, y, -z) for x, y, z in pts]
        i, j = entry_span(s, "vertices")
        s = s[:i] + "vertices " + plist(pts, g) + ";" + s[j:]
    else:
        x_min, x_max, n = 0.3, 1.2, 100
        dx = (x_max - x_min) / (n - 1)
        prof = []
        for k in range(n):
            x = x_min + k * dx
            t = math.sin(math.pi * x / 0.9 - (math.pi / 3))
            prof.append((x, 0.05 * ((t * t) * (t * t)), 1.0))
        out = "(\nspline 2 3\n" + plist(prof, g) + "\nspline 14 15\n" + plist([(a, b, -1.0) for a, b, _ in prof], g)
        i, j = entry_span(s, "edges")
        s = s[:i] + "edges " + out + "\n);" + s[j:]
    open(path, "w").write(s)


if __name__ == "__main__":
    main()
