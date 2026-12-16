#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare two <time>/polyMesh directories written after layer
# addition/removal, which VelaCFD numbers as OpenFOAM v1912 does:
#   compare_layer_mesh.py <polyMeshA> <polyMeshB> <rtol>
# faces, owner, neighbour, cellZones and faceZones must be identical;
# points and points0 within rtol times the largest coordinate of B; the
# meshModifiers' oldLayerThickness values within rtol (relative).
import re
import sys


def tokens(path):
    with open(path) as f:
        s = f.read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//[^\n]*", "", s)
    return s[s.index("}", s.index("FoamFile")) + 1:]


def numbers(path):  # the coordinates (after the list size)
    t = tokens(path)
    t = t[t.index("(") + 1:]
    return [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", t)]


a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
ok = True
for f in ["faces", "owner", "neighbour", "cellZones", "faceZones"]:
    same = tokens(f"{a}/{f}").split() == tokens(f"{b}/{f}").split()
    print(f"  {f}: {'identical' if same else 'DIFFER'}")
    ok = ok and same
for f in ["points", "points0"]:
    x, y = numbers(f"{a}/{f}"), numbers(f"{b}/{f}")
    if len(x) != len(y):
        print(f"  {f}: {len(x)} vs {len(y)} numbers")
        ok = False
        continue
    d = max(abs(p - q) for p, q in zip(x, y))
    scale = max(abs(q) for q in y)
    print(f"  {f}: max difference {d:.3e} (scale {scale:.3e})")
    ok = ok and d <= rtol * scale


def old_thickness(path):
    with open(path) as f:
        return [float(v) for v in re.findall(r"oldLayerThickness\s+([^;]+);", f.read())]


x, y = old_thickness(f"{a}/meshModifiers"), old_thickness(f"{b}/meshModifiers")
good = len(x) == len(y) and len(y) > 0 and all(abs(p - q) <= rtol * abs(q) for p, q in zip(x, y))
print(f"  oldLayerThickness: {x} vs {y}: {'ok' if good else 'DIFFER'}")
ok = ok and good
sys.exit(0 if ok else 1)
