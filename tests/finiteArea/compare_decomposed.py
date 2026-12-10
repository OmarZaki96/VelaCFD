#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the area fields of two decomposed cases processor by processor:
#   compare_decomposed.py <caseA> <caseB> <time> <rtol> field...
# Each processorN/<time>/<field> is read in both cases (ASCII), and its
# internal values and the "value" entries of every boundary patch
# (processor patches included) are compared. The largest difference must be
# below rtol times the largest magnitude of the field over all processors
# of case B. Exit code 0 when every field passes.
import os
import re
import sys

NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def parse_value(text):
    """Values of a 'uniform x' / 'nonuniform List<T> n (...)' entry, flat."""
    text = text.strip()
    if text.startswith("uniform"):
        return [float(x) for x in NUMBER.findall(text[len("uniform"):].split(";")[0])], True
    m = re.match(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", text)
    if not m:
        return None, False
    body = text[m.end():]
    depth = 1
    for i, ch in enumerate(body):
        depth += ch == "("
        depth -= ch == ")"
        if depth == 0:
            return [float(x) for x in NUMBER.findall(body[:i])], False
    raise ValueError("unterminated list")


def read_field(path):
    """{'internal': values, patch: values} of one field file."""
    s = open(path).read()
    out = {}
    i = s.index("internalField") + len("internalField")
    out["internal"] = parse_value(s[i:])
    b = s[s.index("boundaryField"):]
    for m in re.finditer(r"\n    (\S+)\n    \{(.*?)\n    \}", b, re.S):
        k = m.group(2).find("value")
        if k >= 0:
            out[m.group(1)] = parse_value(m.group(2)[k + len("value"):])
    return out


def expand(a, b):
    """Broadcast a uniform entry against a list."""
    (va, ua), (vb, ub) = a, b
    if ua and not ub and vb:
        va = va * (len(vb) // len(va))
    if ub and not ua and va:
        vb = vb * (len(va) // len(vb))
    return va, vb


def main():
    if len(sys.argv) < 6:
        sys.exit("usage: compare_decomposed.py <caseA> <caseB> <time> <rtol> field...")
    a_case, b_case, time, rtol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
    procs = sorted((d for d in os.listdir(b_case) if re.fullmatch(r"processor\d+", d)), key=lambda d: int(d[9:]))
    if not procs:
        sys.exit(f"{b_case}: no processor directories")
    ok = True
    for field in sys.argv[5:]:
        data = []
        for p in procs:
            pa, pb = (f"{c}/{p}/{time}/{field}" for c in (a_case, b_case))
            if not os.path.exists(pa) or not os.path.exists(pb):
                print(f"  {field}: missing in {p}/{time}")
                ok = False
                break
            data.append((p, read_field(pa), read_field(pb)))
        else:
            ref = max((abs(x) for _, _, fb in data for v, _ in fb.values() if v for x in v), default=0.0) or 1.0
            worst, where = 0.0, ""
            for p, fa, fb in data:
                if set(fa) != set(fb):
                    print(f"  {field}: {p} patches differ: {sorted(set(fa) ^ set(fb))}")
                    ok = False
                for key in fb:
                    if key not in fa or fb[key][0] is None or fa[key][0] is None:
                        continue
                    va, vb = expand(fa[key], fb[key])
                    if len(va) != len(vb):
                        print(f"  {field}: {p} {key}: {len(va)} values against {len(vb)}")
                        ok = False
                        continue
                    d = max((abs(x - y) for x, y in zip(va, vb)), default=0.0) / ref
                    if d > worst:
                        worst, where = d, f"{p} {key}"
            passed = worst <= rtol
            ok &= passed
            print(f"  {field}: max rel diff {worst:.3e}{' (' + where + ')' if where else ''}"
                  f" over {len(procs)} processors {'ok' if passed else 'FAIL'}")
    sys.exit(0 if ok else 1)


main()
