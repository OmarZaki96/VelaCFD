#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the boundary values of scalar fields of two ASCII OpenFOAM time
# directories (fields such as qr that live on the walls):
#   compare_patches.py <timeDirA> <timeDirB> <rtol> field...
# For every patch of B with a "value" entry, the maximum difference must be
# below rtol times the largest boundary magnitude of the field in B.
# Exit code 0 when all fields pass.
import re
import sys


def patch_values(path):
    with open(path) as f:
        s = f.read()
    s = s[s.index("boundaryField"):]
    out = {}
    for m in re.finditer(r"\n    (\w+)\s*\n    \{(.*?)\n    \}", s, re.S):
        body = m.group(2)
        v = re.search(r"\n\s*value\s+(uniform|nonuniform)\s+", body)
        if not v:
            continue
        rest = body[v.end():]
        if v.group(1) == "uniform":
            out[m.group(1)] = ("uniform", float(rest[: rest.index(";")].strip()))
        else:
            rest = rest[rest.index(">") + 1:]
            n = int(re.match(r"\s*(\d+)", rest).group(1))
            body2 = rest[rest.index("(") + 1:]
            out[m.group(1)] = ("list", [float(x) for x in body2.split(")")[0].split()[:n]])
    return out


def expand(entry, n):
    kind, v = entry
    return [v] * n if kind == "uniform" else v


def main():
    a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    ok = True
    for field in sys.argv[4:]:
        pa, pb = patch_values(f"{a}/{field}"), patch_values(f"{b}/{field}")
        diff = ref = 0.0
        for name, eb in pb.items():
            if name not in pa:
                print(f"{field}: patch {name} missing in {a}")
                ok = False
                continue
            n = len(eb[1]) if eb[0] == "list" else (len(pa[name][1]) if pa[name][0] == "list" else 1)
            vb, va = expand(eb, n), expand(pa[name], n)
            if len(va) != len(vb):
                print(f"{field}: patch {name} sizes differ")
                ok = False
                continue
            for x, y in zip(va, vb):
                diff = max(diff, abs(x - y))
                ref = max(ref, abs(y))
        rel = diff / ref if ref > 0 else diff
        good = rel <= rtol
        ok = ok and good
        print(f"  {field} (patches): max |diff| = {diff:.3e} (max |ref| = {ref:.3e}, rel {rel:.2e})" +
              ("" if good else "  FAILED"))
    sys.exit(0 if ok else 1)


main()
