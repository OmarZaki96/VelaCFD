#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare two solver residual histories line by line: same words and
# iteration counts, numbers equal to ~3 significant digits (or both below
# 1e-6, i.e. converged noise). Used by openfoam_compat.sh, where exact
# equality is not expected because OpenFOAM's ASCII number parser is not
# always correctly rounded and inputs can differ in the last bit.
import re
import sys

NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


def same(x, y):
    if NUM.match(x) and NUM.match(y):
        u, v = float(x), float(y)
        return u == v or abs(u - v) <= 1e-3 * max(abs(u), abs(v)) or max(abs(u), abs(v)) < 1e-6
    return x == y


def main():
    with open(sys.argv[1]) as f:
        a = f.read().splitlines()
    with open(sys.argv[2]) as f:
        b = f.read().splitlines()
    if len(a) != len(b) or not a:
        return 1
    for p, q in zip(a, b):
        ws, vs = p.split(), q.split()
        if len(ws) != len(vs):
            return 1
        if not all(same(x.strip(","), y.strip(",")) for x, y in zip(ws, vs)):
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
