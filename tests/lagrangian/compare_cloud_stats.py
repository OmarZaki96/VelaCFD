#!/usr/bin/env python3
"""Compares a cloud statistically against a set of OpenFOAM runs.

usage: compare_cloud_stats.py <vela cloud dir> <reference cloud dir> <perturbed reference dir>... [--factor F]

For clouds whose parcels cannot be matched one by one (colliding granular
flow is chaotic: round-off differences grow until individual parcels go
their own way), compares bulk statistics instead: parcel count, mean and
spread of the positions, height quantiles, mean speed and kinetic energy.

The tolerance of each statistic comes from OpenFOAM itself: the reference
run is repeated with a perturbation far below any physical meaning (e.g.
the particle density changed by 1e-9), and the largest difference between
the reference and those runs is OpenFOAM's own scatter. VelaCFD must stay
within F times that scatter (default 3) plus a small floor (a quarter of
the mean parcel diameter for lengths, 1% of the mean speed for velocities,
one parcel for counts), which covers the times when the scatter is still
near zero. Exits non-zero when a statistic is outside its band.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_cloud import read_list  # noqa: E402


def quantile(sorted_v, q):
    if not sorted_v:
        return 0.0
    x = q * (len(sorted_v) - 1)
    i = int(math.floor(x))
    j = min(i + 1, len(sorted_v) - 1)
    return sorted_v[i] + (x - i) * (sorted_v[j] - sorted_v[i])


def stats(d):
    pos = read_list(d + "/positions")
    U = read_list(d + "/U")
    dia = read_list(d + "/d")
    n = len(pos)
    s = {"count": float(n)}
    if n == 0:
        return s, 0.0, 0.0
    for k, name in ((0, "x"), (1, "y")):
        v = [p[k] for p in pos]
        m = sum(v) / n
        s["mean " + name] = m
        s["std " + name] = math.sqrt(sum((a - m) ** 2 for a in v) / n)
    ys = sorted(p[1] for p in pos)
    for q in (0.05, 0.25, 0.5, 0.75, 0.95):
        s["y %2d%%" % round(100 * q)] = quantile(ys, q)
    speed = [math.sqrt(sum(c * c for c in u)) for u in U]
    s["mean |U|"] = sum(speed) / n
    s["mean Uy"] = sum(u[1] for u in U) / n
    s["KE/mass"] = 0.5 * sum(v * v for v in speed) / n
    return s, sum(dia) / n, s["mean |U|"]


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    factor = 3.0
    if "--factor" in sys.argv:
        factor = float(sys.argv[sys.argv.index("--factor") + 1])
        args.remove(sys.argv[sys.argv.index("--factor") + 1])
    if len(args) < 3:
        sys.exit(__doc__)
    vela, ref, perturbed = args[0], args[1], args[2:]
    sv, _, _ = stats(vela)
    sr, dmean, umean = stats(ref)
    sp = [stats(p)[0] for p in perturbed]
    ok = True
    print("%-10s %16s %16s %12s %12s  %s" % ("statistic", "OpenFOAM", "VelaCFD", "|diff|", "band", ""))
    for k, r in sr.items():
        v = sv.get(k, float("nan"))
        scatter = max(abs(p.get(k, r) - r) for p in sp)
        if k == "count":
            floor = 1.0
        elif k in ("mean |U|", "mean Uy"):
            floor = 0.01 * umean
        elif k == "KE/mass":
            floor = 0.02 * sr[k]
        else:
            floor = 0.25 * dmean
        band = factor * scatter + floor
        diff = abs(v - r)
        good = diff <= band
        ok = ok and good
        print("%-10s %16.9g %16.9g %12.3e %12.3e  %s" % (k, r, v, diff, band, "" if good else "OUTSIDE"))
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
