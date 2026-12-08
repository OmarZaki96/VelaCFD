#!/usr/bin/env python3
"""Compares a cloud statistically against a set of OpenFOAM runs.

usage: compare_cloud_stats.py <vela cloud dir> <reference cloud dir> <perturbed reference dir>... [--factor F] [--floor G] [--up x|y|z] [--allow-outside N]

For clouds whose parcels cannot be matched one by one (colliding granular
flow is chaotic: round-off differences grow until individual parcels go
their own way), compares bulk statistics instead: parcel count, mean and
spread of the positions, height quantiles, mean speed and kinetic energy.
The height is the y coordinate unless --up names another axis (the one
against gravity).

The tolerance of each statistic comes from OpenFOAM itself: the reference
run is repeated with a perturbation far below any physical meaning (e.g.
the particle density changed by 1e-9), and the largest difference between
the reference and those runs is OpenFOAM's own scatter. VelaCFD must stay
within F times that scatter (default 3) plus a small floor (a quarter of
the mean parcel diameter for lengths, 1% of the mean speed for velocities,
one parcel for counts), which covers the times when the scatter is still
near zero; --floor scales those floors by G (default 1). Exits non-zero when more than N statistics (default 0)
are outside their bands: the scatter comes from only two perturbed runs, so
one tail statistic can overrun its band by chance in a chaotic flow.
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


AXES = "xyz"


def stats(d, up=1):
    pos = read_list(d + "/positions")
    U = read_list(d + "/U")
    dia = read_list(d + "/d")
    n = len(pos)
    s = {"count": float(n)}
    if n == 0:
        return s, 0.0, 0.0
    for k in sorted({0, 1, up}):
        name = AXES[k]
        v = [p[k] for p in pos]
        m = sum(v) / n
        s["mean " + name] = m
        s["std " + name] = math.sqrt(sum((a - m) ** 2 for a in v) / n)
    ys = sorted(p[up] for p in pos)
    for q in (0.05, 0.25, 0.5, 0.75, 0.95):
        s["%s %2d%%" % (AXES[up], round(100 * q))] = quantile(ys, q)
    speed = [math.sqrt(sum(c * c for c in u)) for u in U]
    s["mean |U|"] = sum(speed) / n
    s["mean U" + AXES[up]] = sum(u[up] for u in U) / n
    s["KE/mass"] = 0.5 * sum(v * v for v in speed) / n
    return s, sum(dia) / n, s["mean |U|"]


def main():
    argv = sys.argv[1:]
    factor, up, fscale = 3.0, 1, 1.0
    if "--floor" in argv:
        i = argv.index("--floor")
        fscale = float(argv[i + 1])
        del argv[i:i + 2]
    allow = 0
    if "--allow-outside" in argv:
        i = argv.index("--allow-outside")
        allow = int(argv[i + 1])
        del argv[i:i + 2]
    if "--factor" in argv:
        i = argv.index("--factor")
        factor = float(argv[i + 1])
        del argv[i:i + 2]
    if "--up" in argv:
        i = argv.index("--up")
        up = AXES.index(argv[i + 1])
        del argv[i:i + 2]
    args = argv
    if len(args) < 3:
        sys.exit(__doc__)
    vela, ref, perturbed = args[0], args[1], args[2:]
    sv, _, _ = stats(vela, up)
    sr, dmean, umean = stats(ref, up)
    sp = [stats(p, up)[0] for p in perturbed]
    nout = 0
    print("%-10s %16s %16s %12s %12s  %s" % ("statistic", "OpenFOAM", "VelaCFD", "|diff|", "band", ""))
    for k, r in sr.items():
        v = sv.get(k, float("nan"))
        scatter = max(abs(p.get(k, r) - r) for p in sp)
        if k == "count":
            floor = 1.0
        elif k.startswith("mean U") or k == "mean |U|":
            floor = 0.01 * umean
        elif k == "KE/mass":
            floor = 0.02 * sr[k]
        else:
            floor = 0.25 * dmean
        band = factor * scatter + fscale * floor
        diff = abs(v - r)
        good = diff <= band
        nout += 0 if good else 1
        print("%-10s %16.9g %16.9g %12.3e %12.3e  %s" % (k, r, v, diff, band, "" if good else "OUTSIDE"))
    ok = nout <= allow
    if nout and ok:
        print("%d statistic(s) outside, %d allowed" % (nout, allow))
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
