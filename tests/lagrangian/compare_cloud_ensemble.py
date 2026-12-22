#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares an ensemble of VelaCFD clouds with an ensemble of OpenFOAM clouds.

usage: compare_cloud_ensemble.py --vela <dir>... --ref <dir>... [--factor F] [--up x|y|z]

For chaotic clouds (colliding granular flow) one run is one sample of a
distribution: the same case with the particle density changed by 1e-9 ends
in another pile. Each code is therefore run several times with such
perturbations, and the bulk statistics of compare_cloud_stats.py (count,
mean and spread of the positions, height quantiles, mean speed, kinetic
energy) are compared as means over the runs: the difference of the two
ensemble means must stay within F (default 3) standard errors, from the
pooled standard deviation of all runs, plus a small floor (1% of the mean
parcel diameter for lengths, 0.1% of the mean speed for velocities, 0.2%
of the kinetic energy, one parcel for counts) for the early times when the
runs still agree to round-off. Prints the difference in standard errors
(z) of every statistic; exits non-zero when one is outside.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_cloud_stats import AXES, stats  # noqa: E402


def main():
    argv = sys.argv[1:]
    factor, up = 3.0, 1
    vela, ref, cur = [], [], None
    i = 0
    while i < len(argv):
        a = argv[i]
        if a == "--factor":
            factor = float(argv[i + 1])
            i += 2
            continue
        if a == "--up":
            up = AXES.index(argv[i + 1])
            i += 2
            continue
        if a == "--vela":
            cur = vela
        elif a == "--ref":
            cur = ref
        elif cur is None:
            sys.exit(__doc__)
        else:
            cur.append(a)
        i += 1
    if len(vela) < 2 or len(ref) < 2:
        sys.exit(__doc__)
    sv = [stats(d, up)[0] for d in vela]
    so, dm, um = [], [], []
    for d in ref:
        s, dmean, umean = stats(d, up)
        so.append(s)
        dm.append(dmean)
        um.append(umean)
    dmean, umean = sum(dm) / len(dm), sum(um) / len(um)
    nout = 0
    print("%-10s %16s %16s %12s %12s %7s  %s" % ("statistic", "OpenFOAM mean", "VelaCFD mean", "|diff|", "band", "z", ""))
    for k in so[0]:
        o = [s[k] for s in so]
        v = [s.get(k, float("nan")) for s in sv]
        mo, mv = sum(o) / len(o), sum(v) / len(v)
        ss = sum((x - mo) ** 2 for x in o) + sum((x - mv) ** 2 for x in v)
        sd = math.sqrt(ss / (len(o) + len(v) - 2))
        se = sd * math.sqrt(1.0 / len(o) + 1.0 / len(v))
        if k == "count":
            floor = 1.0
        elif k.startswith("mean U") or k == "mean |U|":
            floor = 0.001 * umean
        elif k == "KE/mass":
            floor = 0.002 * abs(mo)
        else:
            floor = 0.01 * dmean
        band = factor * se + floor
        diff = abs(mv - mo)
        good = diff <= band
        nout += 0 if good else 1
        z = diff / se if se > 0 else 0.0
        print("%-10s %16.9g %16.9g %12.3e %12.3e %7.2f  %s" % (k, mo, mv, diff, band, z, "" if good else "OUTSIDE"))
    print("PASS" if nout == 0 else "FAIL")
    return 0 if nout == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
