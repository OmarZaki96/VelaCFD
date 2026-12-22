#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compares two tabulated (ISAT) chemistry runs through their error against
# the same case run without tabulation ("exact"): the two ISAT codes share
# no algorithmic details below the method, so their results agree to about
# the tabulation tolerance, not to round-off.
#
# usage: compare_isat.py <vela-isat> <ref-isat> <ref-exact> <factor> <field[:floor]>...
#
# For each field, e_vela = max |vela - exact| and e_ref = max |ref - exact|
# over the cells (vectors: the largest component); the field passes when
# e_vela <= factor * e_ref + floor (floor: the tabulation tolerance times
# the field's scale factor, 0 if not given). Exit status 1 when a field
# fails. Also prints the TabulationResults counts (0 added, 1 grown,
# 2 retrieved) of both ISAT runs.

import re
import sys


def read_internal(path):
    """Cell values as a list of tuples (scalars: 1-tuples), or one tuple
    for a uniform field (applies to every cell)."""
    s = open(path).read()
    i = s.index("internalField")
    m = re.compile(r"internalField\s+nonuniform\s+List<(scalar|vector)>\s*(\d+)\s*\(").search(s, i)
    if not m:
        u = re.compile(r"internalField\s+uniform\s+(\([^)]*\)|[^;]+);").search(s, i)
        v = u.group(1).strip()
        return tuple(float(x) for x in v.strip("()").split())
    n = int(m.group(2))
    body = s[m.end():]
    if m.group(1) == "vector":
        rows = re.findall(r"\(([^()]*)\)", body)[:n]
        return [tuple(float(x) for x in r.split()) for r in rows]
    return [(float(x),) for x in body.split(")", 1)[0].split()[:n]]


def cells(f, n):
    return f if isinstance(f, list) else [f] * n


def maxdiff(a, b):
    n = max(len(a) if isinstance(a, list) else 1, len(b) if isinstance(b, list) else 1)
    return max(abs(x - y) for p, q in zip(cells(a, n), cells(b, n)) for x, y in zip(p, q))


def main():
    if len(sys.argv) < 6:
        print(__doc__ or "usage: compare_isat.py vela ref exact factor field[:floor]...")
        return 2
    vela, ref, exact, factor = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    fail = False
    for spec in sys.argv[5:]:
        name, _, floor = spec.partition(":")
        floor = float(floor) if floor else 0.0
        V, R, E = (read_internal(f"{d}/{name}") for d in (vela, ref, exact))
        ev = maxdiff(V, E)
        er = maxdiff(R, E)
        ok = ev <= factor * er + floor
        fail |= not ok
        print(f"  {name}: |vela - exact| = {ev:.3e}, |v1912 - exact| = {er:.3e}, limit {factor * er + floor:.3e}"
              + ("" if ok else "  FAILED"))
    for label, d in (("vela", vela), ("v1912", ref)):
        t = [c[0] for c in cells(read_internal(f"{d}/TabulationResults"), 1)]
        print(f"  TabulationResults {label}: " + ", ".join(
            f"{k} {sum(1 for x in t if x == v)}" for k, v in (("added", 0), ("grown", 1), ("retrieved", 2))))
    return 1 if fail else 0


if __name__ == "__main__":
    sys.exit(main())
