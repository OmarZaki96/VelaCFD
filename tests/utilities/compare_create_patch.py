#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare a polyMesh written by `vela createPatch` with OpenFOAM's.

Usage: compare_create_patch.py <openfoam polyMesh dir> <vela polyMesh dir>

Every mesh file (points, faces, owner, neighbour, boundary and the zone
files) must exist in both and have the same contents after the FoamFile
header; blank lines are ignored (the banner and header layout differ).
A polyMesh/sets directory must exist in both or in neither.
"""
import gzip
import os
import sys

FILES = ["points", "faces", "owner", "neighbour", "boundary", "cellZones", "faceZones", "pointZones"]


def body(path):
    if os.path.exists(path):
        with open(path, "rb") as f:
            data = f.read()
    elif os.path.exists(path + ".gz"):
        with gzip.open(path + ".gz", "rb") as f:
            data = f.read()
    else:
        return None
    sep = data.find(b"// * * *")
    if sep < 0:
        raise SystemExit(f"{path}: no header separator")
    data = data[data.index(b"\n", sep) + 1:]
    return [line for line in data.split(b"\n") if line.strip()]


def main():
    ref, test = sys.argv[1], sys.argv[2]
    bad = 0
    for f in FILES:
        a, b = body(os.path.join(ref, f)), body(os.path.join(test, f))
        if a is None and b is None:
            continue
        if a is None or b is None:
            print(f"{f}: present in {'vela' if a is None else 'OpenFOAM'} output only")
            bad += 1
            continue
        if a != b:
            n = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
            ra = a[n].decode(errors="replace")[:100] if n < len(a) else "<end>"
            rb = b[n].decode(errors="replace")[:100] if n < len(b) else "<end>"
            print(f"{f}: differs at line {n + 1} of the body: OpenFOAM '{ra}' vela '{rb}'")
            bad += 1
    sa, sb = os.path.isdir(os.path.join(ref, "sets")), os.path.isdir(os.path.join(test, "sets"))
    if sa != sb:
        print(f"sets: OpenFOAM {'has' if sa else 'has no'} sets directory, vela {'has' if sb else 'has none'}")
        bad += 1
    if bad:
        print(f"FAIL: {bad} mismatch(es)")
        return 1
    print("createPatch output matches")
    return 0


if __name__ == "__main__":
    sys.exit(main())
