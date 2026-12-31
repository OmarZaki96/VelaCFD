#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the internal fields of two ASCII OpenFOAM time directories:
#   compare_fields.py [--l2] [--skip N] <timeDirA> <timeDirB> <rtol> field...
# The maximum difference over all cells/faces must be below rtol times the
# largest magnitude in the reference (B); with --l2, the L2 norm of the
# difference must be below rtol times the L2 norm of the reference (for
# fields that are not fully converged, where the maximum is too sensitive).
# --abs A passes any difference up to A. --skip N leaves out the N cells with the largest difference from the
# maximum (cells that oscillate from iteration to iteration in both codes),
# and prints the largest difference it left out. --zero-mean subtracts each
# field's (cell) average first: pressures without a fixed level, solved
# singular (dnsFoam), whose level depends on the linear solver's path. A
# field given as name@offset is compared relative to its largest deviation
# from the offset (for fields that change little from a uniform start, such
# as T). A field given as name*weight is compared multiplied by another
# field of the same time directory (each side its own), such as a phase's
# mass fraction times its phase fraction where the phase is nearly absent.
# Exit code 0 when all fields pass.
import itertools
import math
import re
import sys


def read_internal(path):
    with open(path) as f:
        s = f.read()
    m = re.search(r"internalField\s+(uniform|nonuniform)\s+", s)
    if not m:
        # A DimensionedField (class volScalarField::Internal): its top-level value.
        m = re.search(r"^value\s+(uniform|nonuniform)\s+", s, re.M)
    if not m:
        raise ValueError(f"{path}: no internalField")
    rest = s[m.end():]
    if m.group(1) == "uniform":
        v = rest[: rest.index(";")].strip().strip("()").split()
        return [[float(x) for x in v]]
    rest = rest[rest.index(">") + 1:]
    n = int(re.match(r"\s*(\d+)", rest).group(1))
    body = rest[rest.index("(") + 1:]
    if body.lstrip().startswith("("):
        vals = [[float(x) for x in t.group(1).split()] for t in itertools.islice(re.finditer(r"\(([^()]*)\)", body), n)]
    else:
        vals = [[float(x)] for x in body.split(")")[0].split()[:n]]
    if len(vals) != n:
        raise ValueError(f"{path}: expected {n} values, read {len(vals)}")
    return vals


def remove_mean(F):
    means = [sum(c) / len(F) for c in zip(*F)]
    return [[x - m for x, m in zip(v, means)] for v in F]


def main():
    args = sys.argv[1:]
    l2 = args[0] == "--l2"
    if l2:
        args = args[1:]
    zero_mean = args[0] == "--zero-mean"
    if zero_mean:
        args = args[1:]
    # --abs A: a difference up to A always passes (a few ulps of a field
    # compared against an offset, such as T@300, where the field barely
    # moves from the offset).
    atol = 0.0
    if args[0] == "--abs":
        atol = float(args[1])
        args = args[2:]
    skip = 0
    if args[0] == "--skip":
        skip = int(args[1])
        args = args[2:]
    a, b, rtol = args[0], args[1], float(args[2])
    ok = True
    for spec in args[3:]:
        name, _, off = spec.partition("@")
        name, _, wname = name.partition("*")
        offset = float(off) if off else 0.0
        A, B = read_internal(f"{a}/{name}"), read_internal(f"{b}/{name}")
        if wname:
            WA, WB = read_internal(f"{a}/{wname}"), read_internal(f"{b}/{wname}")
            A = [[x * w[0] for x in v] for v, w in zip(A, WA)]
            B = [[x * w[0] for x in v] for v, w in zip(B, WB)]
            name = f"{name} * {wname}"
        if offset:
            A = [[x - offset for x in v] for v in A]
            B = [[x - offset for x in v] for v in B]
            name = f"{name} - {off}"
        if zero_mean:
            A, B = remove_mean(A), remove_mean(B)
        # A uniform field against a list (OpenFOAM writes `uniform` only
        # when every value is bit-identical): the uniform value everywhere.
        if len(A) == 1 and len(B) > 1:
            A = A * len(B)
        elif len(B) == 1 and len(A) > 1:
            B = B * len(A)
        if len(A) != len(B):
            print(f"  {name}: size {len(A)} vs {len(B)}  FAILED")
            ok = False
            continue
        bad = sum(1 for v in A + B for x in v if not math.isfinite(x))
        if bad:
            print(f"  {name}: {bad} values that are not finite  FAILED")
            ok = False
            continue
        if l2:
            ref = math.sqrt(sum(x * x for v in B for x in v)) or 1.0
            err = math.sqrt(sum((x - y) ** 2 for u, v in zip(A, B) for x, y in zip(u, v)))
            good = err <= rtol * ref
            ok = ok and good
            print(f"  {name}: L2 |diff| / L2 |ref| = {err / ref:.2e}" + ("" if good else "  FAILED"))
            continue
        ref = max((abs(x) for v in B for x in v), default=0.0) or 1.0
        diffs = sorted((max(abs(x - y) for x, y in zip(u, v)) for u, v in zip(A, B)), reverse=True)
        err = diffs[skip] if len(diffs) > skip else 0.0
        good = err <= max(rtol * ref, atol)
        ok = ok and good
        left = f", {skip} cells left out (largest {diffs[0]:.3e})" if skip and diffs else ""
        print(f"  {name}: max |diff| = {err:.3e} (max |ref| = {ref:.3e}, rel {err / ref:.2e}{left})" + ("" if good else "  FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
