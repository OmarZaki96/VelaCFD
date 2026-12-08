#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare a polyMesh written by `vela blockMesh` with OpenFOAM's.

Usage: compare_block_mesh.py <openfoam polyMesh dir> <vela polyMesh dir>

faces, owner, neighbour, boundary and the zone files must have the same
contents after the FoamFile header (blank lines ignored); points must agree
to 1e-9 of the mesh size (both are written with 10 significant digits, so
the last digit may round differently); binary points are compared the same
way.
"""
import gzip
import os
import re
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_create_patch import body

FILES = ["faces", "owner", "neighbour", "boundary", "cellZones", "faceZones", "pointZones"]


def points(path):
    f = os.path.join(path, "points")
    if os.path.exists(f):
        with open(f, "rb") as fh:
            raw = fh.read()
    else:
        with gzip.open(f + ".gz", "rb") as fh:
            raw = fh.read()
    head = raw[: raw.find(b"// * * *")]
    data = raw[raw.index(b"\n", raw.find(b"// * * *")) + 1 :]
    if re.search(rb"format\s+binary", head):
        m = re.search(rb"(\d+)\s*\(", data)
        n = int(m.group(1))
        vals = struct.unpack(f"<{3 * n}d", data[m.end() : m.end() + 24 * n])
        return [vals[3 * i : 3 * i + 3] for i in range(n)]
    text = data.decode()
    vals = re.findall(r"\(([^()]*)\)", text[text.index("(") + 1 :])
    return [tuple(float(x) for x in v.split()) for v in vals]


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
    pa, pb = points(ref), points(test)
    if len(pa) != len(pb):
        print(f"points: OpenFOAM {len(pa)}, vela {len(pb)}")
        bad += 1
    else:
        size = max((max(abs(c) for c in p) for p in pa), default=1.0) or 1.0
        worst, at = 0.0, -1
        for i, (p, q) in enumerate(zip(pa, pb)):
            d = max(abs(x - y) for x, y in zip(p, q))
            if d > worst:
                worst, at = d, i
        if worst > 1e-9 * size:
            print(f"points: differ by up to {worst:.3g} (point {at}: OpenFOAM {pa[at]} vela {pb[at]})")
            bad += 1
    if bad:
        print(f"FAIL: {bad} mismatch(es)")
        return 1
    print(f"blockMesh output matches ({len(pa)} points)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
