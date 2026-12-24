#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare OpenFOAM 13 Lagrangian cloud fields (<time>/Lagrangian/<cloud>/)
particle by particle, in file order.

Usage: compare_lagrangian13.py <ref-dir> <test-dir> <tol> [field...]
The reference files may be gzipped (<field>.gz). The label fields (cell,
face, faceTri) must be equal; the others must agree to tol relative to the
field's largest magnitude. A field with one value for every particle
(`uniform v`, N{v}) stands for that many equal values. Exit status 1 on a
mismatch."""
import gzip
import os
import re
import sys


def read(path):
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        path = path + ".gz"
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as f:
        s = f.read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    i = s.find("internalField")
    if i >= 0:
        s = s[i:]
    # One value for every particle: `uniform v` (count unknown, None) or
    # N{v}.
    u = re.match(r"internalField\s+uniform\s+(\([^()]*\)|[-+0-9.eE]+)", s)
    if u:
        v = u.group(1).strip("()").split()
        return None, [float(x) for x in v]
    m = re.search(r"(\d+)\s*([({])", s)
    n = int(m.group(1))
    if m.group(2) == "{":
        v = re.match(r"\s*(\([^()]*\)|[-+0-9.eE]+)", s[m.end():]).group(1).strip("()").split()
        return n, [float(x) for x in v]
    # OpenFOAM writes short lists on one line: N(a b c) or N((x y z) ...).
    body = s[m.end():]
    values = re.findall(r"\(([^()]*)\)|([-+0-9.eE]+)", body)
    out = []
    for vec, num in values:
        if len(out) == n:
            break
        out.append([float(x) for x in vec.split()] if vec else [float(num)])
    if len(out) != n:
        raise ValueError(f"{path}: {len(out)} of {n} values")
    return n, out


def expand(a, b):
    """The values of a, its single value repeated for b's particles."""
    na, va = a
    if na is not None and (not va or isinstance(va[0], list)):
        return va
    nb = b[0] if b[0] is not None else (len(b[1]) if b[1] and isinstance(b[1][0], list) else 1)
    return [list(va)] * (nb if na is None else na)


def main():
    ref, test, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    fields = sys.argv[4:] or ["cell", "face", "faceTri", "coordinates", "U", "d", "age"]
    ok = True
    for f in fields:
        ra = read(os.path.join(ref, f))
        rb = read(os.path.join(test, f))
        a, b = expand(ra, rb), expand(rb, ra)
        if len(a) != len(b):
            print(f"{f}: {len(b)} particles, reference {len(a)}")
            ok = False
            continue
        scale = max((abs(v) for r in a for v in r), default=0.0) or 1.0
        worst = max((abs(u - v) for r, q in zip(a, b) for u, v in zip(r, q)), default=0.0)
        exact = f in ("cell", "face", "faceTri")
        bad = worst != 0 if exact else worst > tol * scale
        print(f"{f:12s} n={len(a)} max diff {worst:.3e} (scale {scale:.3e}){'  FAIL' if bad else ''}")
        ok = ok and not bad
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
