#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare the fields that cloud function objects write into the time
directories (VoidFraction's <cloud>Theta, ParticleErosion's <cloud>Q and
PatchCollisionDensity's <cloud>:collisionDensity and
<cloud>:collisionDensityRate) of two cases, whole files: the same words
(patch types, layout) and numbers within a relative tolerance.

usage: compare_cloud_fn_fields.py <case-a> <case-b> <tol> [min-files]
"""
import os
import re
import sys

PATTERN = re.compile(r".+(Theta|Q|:collisionDensity|:collisionDensityRate)$")


def tokens(path):
    s = open(path).read()
    s = s[s.index("dimensions"):]
    s = re.sub(r"//.*", "", s)
    return re.findall(r"[(){};\[\]]|[^\s(){};\[\]]+", s)


def is_time(name):
    try:
        float(name)
        return True
    except ValueError:
        return False


def files(case):
    out = set()
    for t in os.listdir(case):
        d = os.path.join(case, t)
        if not is_time(t) or not os.path.isdir(d):
            continue
        for f in os.listdir(d):
            if PATTERN.match(f) and os.path.isfile(os.path.join(d, f)):
                out.add(os.path.join(t, f))
    return out


def main():
    a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    min_files = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    fa, fb = files(a), files(b)
    ok = True
    for f in sorted(fa ^ fb):
        print(f"  {f}: only in {'the first' if f in fa else 'the second'} case")
        ok = False
    worst = 0.0
    for f in sorted(fa & fb):
        ta, tb = tokens(os.path.join(a, f)), tokens(os.path.join(b, f))
        if len(ta) != len(tb):
            print(f"  {f}: {len(ta)} tokens against {len(tb)}")
            ok = False
            continue
        scale = 0.0
        nums = []
        for x, y in zip(ta, tb):
            try:
                nums.append((float(x), float(y)))
                scale = max(scale, abs(float(x)))
            except ValueError:
                if x != y:
                    print(f"  {f}: '{x}' against '{y}'")
                    ok = False
                    break
        for x, y in nums:
            d = abs(x - y) / max(abs(x), abs(y), 1e-300 + 1e-12 * scale)
            worst = max(worst, d)
            if d > tol:
                print(f"  {f}: {x!r} against {y!r}")
                ok = False
                break
    if len(fa & fb) < min_files:
        print(f"  only {len(fa & fb)} cloud function field files (expected at least {min_files})")
        ok = False
    print(f"cloud function fields: {len(fa & fb)} files, max relative difference {worst:.1e}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
