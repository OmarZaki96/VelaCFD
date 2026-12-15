#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare an OpenFOAM utility log with VelaCFD's, line for line.

usage: compare_logs.py <openfoam log> <vela log>

Both are compared from their "Create time" line on (OpenFOAM's banner
before it differs), with each log's case directory (the log's own
directory) written as <case> and trailing blank lines dropped. A log
without "Create time" is compared from the end of OpenFOAM's banner."""

import os
import sys


def tail(path):
    case = os.path.dirname(os.path.abspath(path))
    with open(path, encoding="utf-8", errors="replace") as f:
        lines = f.read().splitlines()
    for i, line in enumerate(lines):
        if line == "Create time":
            lines = lines[i:]
            break
    else:
        # No Time created the usual way (mergeMeshes): after the banner.
        for i, line in enumerate(lines):
            if line.startswith("// * * * "):
                lines = lines[i + 1:]
                break
    out = [line.replace(case, "<case>") for line in lines]
    while out and not out[-1]:
        out.pop()
    return out


def main():
    a, b = tail(sys.argv[1]), tail(sys.argv[2])
    for i in range(max(len(a), len(b))):
        x = a[i] if i < len(a) else "<none>"
        y = b[i] if i < len(b) else "<none>"
        if x != y:
            print(f"DIFF log line {i + 1}: {x!r} vs {y!r}")
            sys.exit(1)


if __name__ == "__main__":
    main()
