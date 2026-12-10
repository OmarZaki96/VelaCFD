#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Comparisons for the lumpedPointDisplacement gate:
#   compare_lumped.py forces <fileA> <fileB> <rtol>
#       the forces files written to the external program (plain log
#       movement.log or the dictionary-format forces.out): the same lines and
#       words, and every number within rtol of the largest magnitude of its
#       quantity (points, forces or moments) in the same record of B.
#   compare_lumped.py points <pointsA> <pointsB> <rtol>
#       two polyMesh/points files: max |a - b| below rtol times max |b|.
import re
import sys

NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


def tokens(line):
    return re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[A-Za-z_]+|\S", line)


def records(path):
    """Lines grouped into records: each starts at a "////////" line or at a
    "########" line that opens a header (followed by a comment line)."""
    lines = open(path).read().splitlines()
    recs, cur = [], []
    for i, line in enumerate(lines):
        opens = line.startswith("////////") or (
            line.startswith("########") and i + 1 < len(lines) and lines[i + 1].startswith("# "))
        if opens and cur:
            recs.append(cur)
            cur = []
        cur.append(line)
    if cur:
        recs.append(cur)
    return recs


def groups(rec):
    """(group, value) for every number of the record's data lines."""
    out, section = [], ""
    for line in rec:
        if line.startswith("#") or line.startswith("//"):
            continue
        t = tokens(line)
        nums = [x for x in t if NUM.match(x)]
        words = [x for x in t if re.match(r"[A-Za-z_]", x)]
        if words and not nums:
            section = words[0]
            continue
        if len(nums) == 9 and not section:  # plain row: points forces moments
            out += [((k // 3), float(x)) for k, x in enumerate(nums)]
        elif len(nums) == 3:
            out += [(section, float(x)) for x in nums]
    return out


def compare_forces(a, b, rtol):
    ra, rb = records(a), records(b)
    if len(ra) != len(rb):
        print(f"  {a}: {len(ra)} records, {b}: {len(rb)}")
        return False
    worst, ok = 0.0, True
    for i, (x, y) in enumerate(zip(ra, rb)):
        # Words and comments must agree exactly (numbers apart).
        wx = [[w for w in tokens(l) if not NUM.match(w)] for l in x]
        wy = [[w for w in tokens(l) if not NUM.match(w)] for l in y]
        tx = [l for l in x if l.startswith("# Time") or l.startswith("// Time")]
        ty = [l for l in y if l.startswith("# Time") or l.startswith("// Time")]
        if wx != wy or [tokens(l) for l in tx] != [tokens(l) for l in ty]:
            print(f"  record {i}: the text differs")
            for l1, l2 in zip(x, y):
                if l1 != l2:
                    print(f"    {l1!r}\n    {l2!r}")
                    break
            return False
        gx, gy = groups(x), groups(y)
        if len(gx) != len(gy):
            print(f"  record {i}: {len(gx)} numbers against {len(gy)}")
            return False
        scale = {}
        for g, v in gy:
            scale[g] = max(scale.get(g, 0.0), abs(v))
        for (g, u), (_, v) in zip(gx, gy):
            s = scale[g] if scale[g] > 0 else 1.0
            d = abs(u - v) / s
            worst = max(worst, d)
            if d > rtol:
                ok = False
    print(f"  {a.split('/')[-1]}: {len(rb)} records, max rel diff {worst:.3e} ({'ok' if ok else 'FAIL'}, rtol {rtol:g})")
    return ok


def read_points(path):
    s = open(path).read()
    body = s[s.index("(", s.index("}") if "FoamFile" in s else 0) + 1:]
    vals = re.findall(r"\(\s*([-+\deE.]+)\s+([-+\deE.]+)\s+([-+\deE.]+)\s*\)", body)
    return [tuple(map(float, v)) for v in vals]


def compare_points(a, b, rtol):
    pa, pb = read_points(a), read_points(b)
    if len(pa) != len(pb):
        print(f"  points: {len(pa)} against {len(pb)}")
        return False
    scale = max(max(abs(c) for c in p) for p in pb)
    worst = max(max(abs(x - y) for x, y in zip(p, q)) for p, q in zip(pa, pb)) / scale
    ok = worst <= rtol
    print(f"  points: max rel diff {worst:.3e} ({'ok' if ok else 'FAIL'}, rtol {rtol:g})")
    return ok


if __name__ == "__main__":
    mode, a, b, tol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    good = compare_forces(a, b, tol) if mode == "forces" else compare_points(a, b, tol)
    sys.exit(0 if good else 1)
