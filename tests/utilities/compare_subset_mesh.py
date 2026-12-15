#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare a case after OpenFOAM's and VelaCFD's subsetMesh.

usage: compare_subset_mesh.py <openfoam case> <vela case> <log> [skip ...]

Every file must match token for token (compare_trees.py: mesh, zones,
sets and fields, which subsetMesh writes as new fields in the form their
conditions write), and the log <log> must match line for line from
"Create time" on (the case directories' own names aside)."""

import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def log_tail(path, case):
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    for i, line in enumerate(lines):
        if line == "Create time":
            lines = lines[i:]
            break
    out = [line.replace(os.path.abspath(case), "<case>") for line in lines]
    while out and not out[-1]:
        out.pop()
    return out


def main():
    ref, test, log, skip = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
    r = subprocess.run(
        [sys.executable, os.path.join(HERE, "compare_trees.py"), ref, test, log] + skip,
        capture_output=True,
        text=True,
        check=False,
    )
    bad = r.returncode != 0
    if bad:
        print(r.stdout.strip())
    a, b = log_tail(os.path.join(ref, log), ref), log_tail(os.path.join(test, log), test)
    if a != b:
        bad = True
        for i in range(max(len(a), len(b))):
            x = a[i] if i < len(a) else "<none>"
            y = b[i] if i < len(b) else "<none>"
            if x != y:
                print(f"DIFF {log} line {i + 1}: {x!r} vs {y!r}")
                break
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
