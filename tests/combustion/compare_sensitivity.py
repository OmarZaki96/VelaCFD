#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the reactionsSensitivityAnalysis tables of a VelaCFD run with
# OpenFOAM's:
#   compare_sensitivity.py <velaDir> <openfoamDir> <rtol>
# (the postProcessing/<name>/<start> directories). The four files
# (production, consumption, productionInt, consumptionInt) must have the
# same lines with the numbers replaced, and the numbers must agree: the
# time lines within rtol, a reaction row within rtol times the larger of its
# largest value and 1e-5 times the largest value of its write (smaller
# rates come from radicals below the chemistry solver's tolerances and
# are compared to 1e-12 of the largest at rtol 1e-7).
import re
import sys
from pathlib import Path

NUM = re.compile(r"-?\d\.\d+e[-+]\d+")


def blocks(path):
    """Lines grouped by write: each group is a list of (text, numbers)."""
    out, cur = [], []
    for line in open(path):
        if line.startswith("time :") or line.startswith("start time :"):
            if cur:
                out.append(cur)
            cur = []
        cur.append((NUM.sub("N", line), [float(x) for x in NUM.findall(line)]))
    out.append(cur)
    return out


def main():
    vela, ref, rtol = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])
    ok = True
    for name in ("production", "consumption", "productionInt", "consumptionInt"):
        bv, br = blocks(vela / f"{name}.dat"), blocks(ref / f"{name}.dat")
        if [[t for t, _ in b] for b in bv] != [[t for t, _ in b] for b in br]:
            print(f"  {name}.dat: the lines differ")
            ok = False
            continue
        worst = 0.0
        for gv, gr in zip(bv, br):
            big = max([abs(x) for t, nums in gr if not t.startswith(("time", "delta", "start", "#")) for x in nums] + [0.0])
            for (t, xv), (_, xr) in zip(gv, gr):
                if t.startswith(("time", "delta", "start")):
                    scales = [max(abs(y), 1e-300) for y in xr]
                else:
                    s = max([abs(y) for y in xr] + [1e-5 * big, 1e-300])
                    scales = [s] * len(xr)
                for a, b, s in zip(xv, xr, scales):
                    worst = max(worst, abs(a - b) / s)
        good = worst <= rtol
        ok = ok and good
        print(f"  {name}.dat: {len(br)} writes, {'OK' if good else 'FAILED'} (max relative difference {worst:.1e})")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
