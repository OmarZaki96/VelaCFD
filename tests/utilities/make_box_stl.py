#!/usr/bin/env python3
"""Write a rotated box STL (generated test geometry for the snappyHexMesh gate).

Usage: make_box_stl.py cx cy cz hx hy hz angleZdeg angleXdeg
"""
import math
import sys

cx, cy, cz, hx, hy, hz, az, ax = map(float, sys.argv[1:9])
cz_, sz_ = math.cos(math.radians(az)), math.sin(math.radians(az))
cx_, sx_ = math.cos(math.radians(ax)), math.sin(math.radians(ax))


def place(x, y, z):
    x, y = cz_ * x - sz_ * y, sz_ * x + cz_ * y
    y, z = cx_ * y - sx_ * z, sx_ * y + cx_ * z
    return (cx + x, cy + y, cz + z)


v = [place(sx * hx, sy * hy, sz * hz) for sz in (-1, 1) for sy in (-1, 1) for sx in (-1, 1)]
# outward-facing quads (corner indices: bit0 x, bit1 y, bit2 z)
quads = [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]
print("solid box")
for a, b, c, d in quads:
    for t in ((a, b, c), (a, c, d)):
        print(" facet normal 0 0 0\n  outer loop")
        for i in t:
            print("   vertex %.9g %.9g %.9g" % v[i])
        print("  endloop\n endfacet")
print("endsolid box")
