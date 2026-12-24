#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Gather the internal fields of a decomposed region into one ASCII file per
# field, in the undecomposed cell order (processor<N>/constant/<region>/
# polyMesh/cellProcAddressing, as decomposePar writes it in ASCII), for
# comparison with compare_fields.py where reconstructPar cannot read the
# fields (OpenFOAM v1912 and a case in a newer dialect):
#   gather_processor_fields.py <case> <region> <time> <out-dir> field...
# Only the internal values are written (boundaryField is left empty).
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "solvers"))
from compare_fields import read_internal  # noqa: E402


def read_labels(path):
    with open(path) as f:
        s = f.read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"FoamFile\s*\{[^}]*\}", "", s, count=1)
    m = re.search(r"(\d+)\s*\(", s)
    n = int(m.group(1))
    vals = [int(x) for x in s[m.end():].split(")")[0].split()]
    if len(vals) != n:
        raise ValueError(f"{path}: expected {n} labels, read {len(vals)}")
    return vals


def main():
    case, region, time, out = sys.argv[1:5]
    procs = sorted((d for d in os.listdir(case) if re.fullmatch(r"processor\d+", d)), key=lambda d: int(d[9:]))
    if not procs:
        sys.exit(f"{case}: no processor directories")
    addr = [read_labels(os.path.join(case, p, "constant", region, "polyMesh", "cellProcAddressing")) for p in procs]
    n = 1 + max((max(a) for a in addr if a), default=-1)
    os.makedirs(out, exist_ok=True)
    for name in sys.argv[5:]:
        vals = [None] * n
        width = 1
        for p, a in zip(procs, addr):
            v = read_internal(os.path.join(case, p, time, region, name))
            if len(v) == 1 and len(a) != 1:
                v = v * len(a)
            if len(v) != len(a):
                sys.exit(f"{p}/{time}/{region}/{name}: {len(v)} values for {len(a)} cells")
            width = len(v[0]) if v else width
            for c, x in zip(a, v):
                vals[c] = x
        if any(x is None for x in vals):
            sys.exit(f"{region}/{name}: cells missing from every processor")
        kind = "scalar" if width == 1 else "vector"
        with open(os.path.join(out, name), "w") as f:
            f.write("internalField nonuniform List<%s>\n%d\n(\n" % (kind, n))
            for x in vals:
                f.write(("%.17g\n" % x[0]) if width == 1 else "(" + " ".join("%.17g" % y for y in x) + ")\n")
            f.write(");\nboundaryField\n{\n}\n")


if __name__ == "__main__":
    main()
