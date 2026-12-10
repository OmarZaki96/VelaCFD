#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compares the interface-tracking function objects' files of two cases:
# history/<start>/<file> (pointHistory) and <time>/freeSurfaceControlPoints.vtk
# (writeFreeSurface). Every non-numeric token must be identical (the VTK
# title, the case path, may differ); numbers must agree within tol relative
# to the largest |value| of the file.
import glob
import os
import re
import sys

NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


def tokens(path, skip_title):
    with open(path) as f:
        lines = f.read().splitlines()
    if skip_title and len(lines) > 1:
        lines = lines[:1] + lines[2:]
    return [t for line in lines for t in line.split()]


def main():
    a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    files = sorted(os.path.relpath(p, b) for p in glob.glob(os.path.join(b, "history", "*", "*")))
    files += sorted(os.path.relpath(p, b) for p in glob.glob(os.path.join(b, "*", "freeSurfaceControlPoints.vtk")))
    if not files:
        print("  history: no pointHistory/writeFreeSurface files in the reference  FAILED")
        return 1
    bad = 0
    for rel in files:
        pa, pb = os.path.join(a, rel), os.path.join(b, rel)
        if not os.path.exists(pa):
            print(f"  {rel}: missing  FAILED")
            bad = 1
            continue
        vtk = rel.endswith(".vtk")
        ta, tb = tokens(pa, vtk), tokens(pb, vtk)
        if len(ta) != len(tb):
            print(f"  {rel}: {len(ta)} vs {len(tb)} tokens  FAILED")
            bad = 1
            continue
        ref = max((abs(float(t)) for t in tb if NUM.match(t)), default=0.0) or 1.0
        d, layout = 0.0, True
        for x, y in zip(ta, tb):
            if NUM.match(x) and NUM.match(y):
                d = max(d, abs(float(x) - float(y)))
            elif x != y:
                layout = False
        ok = layout and d <= tol * ref
        print(f"  {rel}: max |diff| = {d:.3e} (max |ref| = {ref:.3e})" + ("" if layout else ", layout differs")
              + ("" if ok else "  FAILED"))
        bad |= not ok
    return bad


if __name__ == "__main__":
    sys.exit(main())
