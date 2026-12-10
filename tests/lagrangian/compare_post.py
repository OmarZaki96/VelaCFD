#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares the cloud-function output (postProcessing/lagrangian/**) of two
cases: the same files, the same lines and words, numbers to a relative
tolerance (0: identical text).

Usage: compare_post.py <reference-case> <case> <tol> [min-data-lines]
"""
import os
import re
import sys

SPLIT = re.compile(r"[\s()]+")


def files(case):
    root = os.path.join(case, "postProcessing", "lagrangian")
    out = []
    for d, _, names in os.walk(root):
        out += [os.path.relpath(os.path.join(d, n), case) for n in names]
    return sorted(out)


def main():
    ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    need = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    a, b = files(ref), files(got)
    if not a:
        sys.exit("  no cloud-function output in " + ref)
    if a != b:
        sys.exit("  cloud-function files differ: %s" % sorted(set(a) ^ set(b)))
    worst, lines = 0.0, 0
    for f in a:
        la = open(os.path.join(ref, f)).read().splitlines()
        lb = open(os.path.join(got, f)).read().splitlines()
        if len(la) != len(lb):
            sys.exit("  %s: %d vs %d lines" % (f, len(la), len(lb)))
        lines += sum(1 for x in la if not x.startswith("#"))
        for x, y in zip(la, lb):
            if x == y:
                continue
            if tol == 0:
                sys.exit("  %s differs:\n    %s\n    %s" % (f, x[:200], y[:200]))
            tx, ty = SPLIT.split(x), SPLIT.split(y)
            if len(tx) != len(ty):
                sys.exit("  %s: lines differ in length" % f)
            for u, v in zip(tx, ty):
                if u == v:
                    continue
                try:
                    fu, fv = float(u), float(v)
                except ValueError:
                    sys.exit("  %s: %s vs %s" % (f, u, v))
                worst = max(worst, abs(fu - fv) / max(abs(fu), abs(fv), 1e-300))
    print("  cloud functions: %d files, %d samples, max relative difference %.3e" % (len(a), lines, worst))
    if lines < need:
        sys.exit("  too few samples (%d, need %d): the case does not test the output" % (lines, need))
    sys.exit(0 if worst <= tol else 1)


if __name__ == "__main__":
    main()
