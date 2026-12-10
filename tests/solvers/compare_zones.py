#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the cellZones, faceZones and pointZones of two runs with adaptive mesh
# refinement, whose meshes number faces and points differently:
#   compare_zones.py <caseA> <caseB> <time>...
# Each time uses the newest <time>/polyMesh at or before it. Zone faces are
# matched by the mean of their points, with the zone's orientation (the
# face normal, reversed where flipMap is set); zone points by position;
# zone cells by the mean of their points.
# Exit code 0 when every zone has the same members and orientations.
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_refined import geometry, mesh_dir, read_faces, read_points  # noqa: E402


def read_zones(path):
    if not os.path.exists(path):
        return {}
    with open(path) as f:
        s = f.read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//[^\n]*", "", s)
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    zones = {}
    for m in re.finditer(r"(\w+)\s*\{(.*?)\n\}", s, re.S):
        d = {}
        for key, n, bracket, inner in re.findall(
                r"(faceLabels|flipMap|pointLabels|cellLabels)\s+(?:List<\w+>)?\s*(\d*)\s*([({])([^)}]*)[)}]", m.group(2)):
            d[key] = [int(inner)] * int(n) if bracket == "{" else [int(x) for x in inner.split()]
        zones[m.group(1)] = d
    return zones


def zone_sets(case, time):
    d = mesh_dir(case, time)
    pts, faces = read_points(f"{d}/points"), read_faces(f"{d}/faces")
    lo = [min(p[k] for p in pts) for k in range(3)]
    hi = [max(p[k] for p in pts) for k in range(3)]
    scale = max(h - l for h, l in zip(hi, lo)) or 1.0
    out = {}
    for name, z in read_zones(f"{d}/faceZones").items():
        labels = z.get("faceLabels", [])
        flips = z.get("flipMap") or [0] * len(labels)
        members = set()
        for f, flip in zip(labels, flips):
            p = [pts[i] for i in faces[f]]
            n = [0.0, 0.0, 0.0]
            for i in range(len(p)):  # Newell normal
                a, b = p[i], p[(i + 1) % len(p)]
                n[0] += (a[1] - b[1]) * (a[2] + b[2])
                n[1] += (a[2] - b[2]) * (a[0] + b[0])
                n[2] += (a[0] - b[0]) * (a[1] + b[1])
            k = max(range(3), key=lambda i: abs(n[i]))
            sign = (1 if n[k] > 0 else -1) * (-1 if flip else 1)
            centre = tuple(round(sum(q[j] for q in p) / len(p) / scale, 7) for j in range(3))
            members.add((centre, sign))
        out["faceZone " + name] = members
    for name, z in read_zones(f"{d}/pointZones").items():
        out["pointZone " + name] = {tuple(round(pts[i][j] / scale, 7) for j in range(3)) for i in z.get("pointLabels", [])}
    czones = read_zones(f"{d}/cellZones")
    if any(z.get("cellLabels") for z in czones.values()):
        cells = geometry(case, time)[0]
        for name, z in czones.items():
            out["cellZone " + name] = {cells[c] for c in z.get("cellLabels", [])}
    return out


def main():
    a, b = sys.argv[1], sys.argv[2]
    ok = True
    for t in sys.argv[3:]:
        A, B = zone_sets(a, t), zone_sets(b, t)
        for name in sorted(set(A) | set(B)):
            x, y = A.get(name, set()), B.get(name, set())
            good = x == y
            ok = ok and good
            print(f"  {name} at {t}: {len(x)} vs {len(y)}" + ("" if good else f", {len(x ^ y)} differ  FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
