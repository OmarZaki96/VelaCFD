#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares two DSMC cloud directories (lagrangian/<cloud>) entry by entry.

usage: compare_dsmc.py <reference cloud dir> <vela cloud dir> [rtol]

The barycentric coordinates are read from `coordinates`, or from
`positions` where there is no coordinates file (OpenFOAM 13). The parcels
are compared in file order (the order decides the collision
pairs, so it must match too): barycentric coordinates and cell, U, Ei,
typeId and origId. Each field's largest difference, relative to its largest
magnitude in the reference, must be at most rtol (default 0: bit-identical
at the written precision). Exit code 0 when everything matches.
"""
import os
import re
import sys


def read_list(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    text = re.sub(r"FoamFile\s*\{.*?\}", "", text, flags=re.S)
    tok = text.replace("(", " ( ").replace(")", " ) ").replace("{", " { ").replace("}", " } ").split()
    n = int(tok[0])
    if n == 0:
        return 0, []
    vals = [t for t in tok[1:] if t not in "(){}" and t != ";"]
    if tok[1] == "{":  # uniform list: N{value}
        return n, [float(v) for v in vals] * n
    return n, [float(v) for v in vals]


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    a, b = sys.argv[1], sys.argv[2]
    rtol = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    ok = True
    for name in ("coordinates", "U", "Ei", "typeId", "origId"):
        fa = name if name != "coordinates" or os.path.exists(f"{a}/coordinates") else "positions"
        fb = name if name != "coordinates" or os.path.exists(f"{b}/coordinates") else "positions"
        na, va = read_list(f"{a}/{fa}")
        nb, vb = read_list(f"{b}/{fb}")
        if na != nb or len(va) != len(vb):
            print(f"  {name}: {na} vs {nb} parcels  FAILED")
            ok = False
            continue
        ref = max((abs(x) for x in va), default=0.0) or 1.0
        err = max((abs(x - y) for x, y in zip(va, vb)), default=0.0)
        good = err <= rtol * ref
        ok = ok and good
        print(f"  {name}: {na} parcels, max |diff| = {err:.3e} (max |ref| = {ref:.3e})" + ("" if good else "  FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
