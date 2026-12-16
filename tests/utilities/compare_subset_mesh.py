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
    r = subprocess.run(
        [sys.executable, os.path.join(HERE, "compare_logs.py"), os.path.join(ref, log), os.path.join(test, log)],
        capture_output=True,
        text=True,
        check=False,
    )
    if r.returncode != 0:
        bad = True
        print(r.stdout.strip().replace("DIFF log", "DIFF " + log))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
