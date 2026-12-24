#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares a `vela checkMesh` log and sets with OpenFOAM checkMesh's.

    compare_check_mesh.py <of-log> <vela-log> [<of-sets-dir> <vela-sets-dir>]

The reports must have the same lines from "Create mesh" on (banner and
timing lines ignored). Numbers agree to 1e-5 relative (6 printed digits);
quantities that are pure round-off (openness, skewness and coupled point
mismatch below 1e-10) only have to stay below 1e-10 on both sides. Sets
must hold the same labels in the same (hash-table) order; sets are
gzipped (name.gz) when the case has writeCompression on.
"""
import gzip
import os
import re
import sys

NUM = re.compile(r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?")
NOISE = ("openness", "skewness", "point location match")


def body(path):
    lines = open(path).read().split("\n")
    start = next((i for i, l in enumerate(lines) if l.startswith("Create mesh")), 0)
    return [l.rstrip() for l in lines[start:] if l.strip() and not l.startswith("ExecutionTime") and l != "End"]


def same_number(p, q, line):
    p, q = float(p), float(q)
    if any(k in line for k in NOISE) and abs(p) < 1e-10 and abs(q) < 1e-10:
        return True
    return abs(p - q) <= 1e-5 * max(abs(p), abs(q))


def labels(path):
    text = gzip.open(path, "rt").read() if path.endswith(".gz") else open(path).read()
    text = text[text.index("}", text.index("FoamFile")) + 1 :]
    text = re.sub(r"//.*", "", text)
    numbers = re.findall(r"\d+", text)
    return [int(n) for n in numbers[1:]]


def main():
    a, b = body(sys.argv[1]), body(sys.argv[2])
    bad = []
    if len(a) != len(b):
        import difflib

        bad += list(difflib.unified_diff(a, b, "OpenFOAM", "vela", lineterm="", n=0))
    else:
        for x, y in zip(a, b):
            if NUM.sub("#", x) != NUM.sub("#", y) or not all(
                same_number(p, q, x) for p, q in zip(NUM.findall(x), NUM.findall(y))
            ):
                bad += ["OpenFOAM: " + x, "vela:     " + y]
    if len(sys.argv) > 4:
        da, db = sys.argv[3], sys.argv[4]
        na = set(os.listdir(da)) if os.path.isdir(da) else set()
        nb = set(os.listdir(db)) if os.path.isdir(db) else set()
        for f in sorted(na ^ nb):
            bad.append("set %s written by %s only" % (f, "OpenFOAM" if f in na else "vela"))
        for f in sorted(na & nb):
            if labels(os.path.join(da, f)) != labels(os.path.join(db, f)):
                bad.append("set %s differs" % f)
    for l in bad:
        print(l)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
