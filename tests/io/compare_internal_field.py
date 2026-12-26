#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare a scalar volScalarField::Internal file with a reference.

The layout (everything from the FoamFile line on except the values) must
be identical and the values within a tolerance relative to the largest
reference value.

Usage: compare_internal_field.py <file> <reference[.gz]> <tolerance>
"""
import gzip
import sys


def read(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        return f.read()


def parts(text):
    lines = text.split("\n")
    start = lines.index("FoamFile")
    i = next(k for k, line in enumerate(lines) if line.startswith("value"))
    n = int(lines[i + 1])
    values = [float(x) for x in lines[i + 3:i + 3 + n]]
    return lines[start:i + 3] + lines[i + 3 + n:], values


def main():
    layout, values = parts(read(sys.argv[1]))
    ref_layout, ref = parts(read(sys.argv[2]))
    name = sys.argv[1].rsplit("/", 1)[-1]
    if layout != ref_layout or len(values) != len(ref):
        print("  %s: layout differs from the reference" % name)
        return 1
    scale = max(abs(x) for x in ref) or 1.0
    err = max(abs(a - b) for a, b in zip(values, ref)) / scale
    print("  %s: max difference %.3g of the largest value" % (name, err))
    return 0 if err <= float(sys.argv[3]) else 1


if __name__ == "__main__":
    sys.exit(main())
