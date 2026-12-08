#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare a case after OpenFOAM's and VelaCFD's subsetMesh.

usage: compare_subset_mesh.py <openfoam case> <vela case> [skip ...]

Every file must match token for token (compare_trees.py: mesh, zones and
sets exactly). Field files that differ there are compared by value instead
(compare_set_fields.py: internal values, and each patch's value entry and
values), since OpenFOAM rewrites some patch dictionaries in its own form
(totalPressure gains rho/psi/gamma, fixedFluxPressure drops phi, ...)."""

import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    ref, test, skip = sys.argv[1], sys.argv[2], sys.argv[3:]
    r = subprocess.run(
        [sys.executable, os.path.join(HERE, "compare_trees.py"), ref, test] + skip,
        capture_output=True,
        text=True,
        check=False,
    )
    bad = []
    for line in r.stdout.splitlines():
        m = re.match(r"DIFF (\S+)", line)
        if m and "polyMesh" not in m.group(1) and "/" in m.group(1):
            d, f = m.group(1).rsplit("/", 1)
            v = subprocess.run(
                [
                    sys.executable,
                    os.path.join(HERE, "compare_set_fields.py"),
                    os.path.join(test, d),
                    os.path.join(ref, d),
                    f,
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            if v.returncode != 0:
                bad.append(f"{m.group(1)}: {v.stdout.strip()}")
        elif line.startswith(("DIFF", "MISSING", "EXTRA")) or (
            line and "problem" not in line and line != "OK"
        ):
            bad.append(line)
    if bad:
        print("\n".join(bad[:10]))
        print(f"FAIL: {len(bad)} mismatch(es)")
        return 1
    print("subsetMesh output matches")
    return 0


if __name__ == "__main__":
    sys.exit(main())
