#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""An order-free text signature of an ascii polyMesh.

mesh_signature.py <polyMesh dir>: the cell count, the cell centres (mean
of the cell's face centres, rounded to 1e-9) sorted, and for each patch
(sorted by name) its type, size and its face centres sorted. Two meshes
with the same cells and patches numbered differently give the same text.
"""
import re
import sys


def body(path):
    s = open(path).read()
    s = s[s.index("FoamFile"):]
    s = s[s.index("}") + 1:]
    s = re.sub(r"//[^\n]*", "", s)
    m = re.search(r"(\d+)\s*\(", s)
    return int(m.group(1)), s[m.end():]


def points(path):
    n, b = body(path)
    return [tuple(map(float, t.split())) for t in re.findall(r"\(([^()]*)\)", b)[:n]]


def faces(path):
    n, b = body(path)
    out = []
    for m in re.finditer(r"\d+\s*\(([^()]*)\)", b):
        out.append(list(map(int, m.group(1).split())))
        if len(out) == n:
            break
    return out


def labels(path):
    n, b = body(path)
    return list(map(int, b[: b.index(")")].split()))[:n]


def patches(path):
    s = open(path).read()
    s = s[s.index("FoamFile"):]
    s = s[s.index("}") + 1:]
    out = []
    for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", s):
        d = dict(re.findall(r"(\w+)\s+([^;]*);", m.group(2)))
        out.append((m.group(1), d.get("type", ""), int(d["nFaces"]), int(d["startFace"])))
    return out


def key(c):
    return " ".join("%.9f" % (round(x * 1e9) / 1e9 + 0.0) for x in c)


def main(md):
    p = points(md + "/points")
    f = faces(md + "/faces")
    own = labels(md + "/owner")
    nei = labels(md + "/neighbour")
    fc = [tuple(sum(p[v][k] for v in fa) / len(fa) for k in range(3)) for fa in f]
    nc = max(own + nei) + 1
    s = [[0.0, 0.0, 0.0] for _ in range(nc)]
    c = [0] * nc
    for i, o in enumerate(own):
        for k in range(3):
            s[o][k] += fc[i][k]
        c[o] += 1
    for i, o in enumerate(nei):
        for k in range(3):
            s[o][k] += fc[i][k]
        c[o] += 1
    print("cells %d" % nc)
    for k in sorted(key([x / c[i] for x in s[i]]) for i in range(nc)):
        print(k)
    for name, typ, n, start in sorted(patches(md + "/boundary")):
        print("patch %s %s %d" % (name, typ, n))
        for k in sorted(key(fc[i]) for i in range(start, start + n)):
            print(k)


if __name__ == "__main__":
    main(sys.argv[1])
