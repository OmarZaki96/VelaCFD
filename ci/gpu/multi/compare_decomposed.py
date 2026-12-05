#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares the latest time of a decomposed run (processor*/ directories,
mapped back with decomposePar's cellProcAddressing) with a serial run of the
same case, without OpenFOAM's reconstructPar (internal fields, ASCII).

    compare_decomposed.py <decomposed-case> <serial-case> <rel-tol> <field>...

A field "<region>/<name>" is read from the region's directories.

COMPARE_TIME=<time> compares that time instead of the latest.
"""
import glob
import os
import re
import sys

NUM = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def latest(d):
    times = [t for t in os.listdir(d) if NUM.fullmatch(t) and float(t) > 0]
    return max(times, key=float)


def read_list(path, key):
    s = open(path).read()
    m = re.search(key + r"\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", s) if key else re.search(r"\n(\d+)\s*\n\(", s)
    if key:
        n = int(m.group(2))
        body = s[m.end():]
    else:
        n = int(m.group(1))
        body = s[m.end():]
    vals = [float(x) for x in NUM.findall(body[: body.index("\n)")])]
    per = len(vals) // n
    return [vals[i * per:(i + 1) * per] for i in range(n)]


def main():
    dec, ser, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    fields = sys.argv[4:]
    procs = sorted(glob.glob(os.path.join(dec, "processor*")), key=lambda p: int(p.split("processor")[-1]))
    t = os.environ.get("COMPARE_TIME") or latest(procs[0])
    ts = os.environ.get("COMPARE_TIME") or latest(ser)
    ok = True
    for f in fields:
        # "region/field" in multi-region cases.
        region = os.path.dirname(f)
        ref = read_list(os.path.join(ser, ts, f), "internalField")
        got = [None] * len(ref)
        for p in procs:
            addr = read_list(os.path.join(p, "constant", region, "polyMesh", "cellProcAddressing"), None)
            vals = read_list(os.path.join(p, t, f), "internalField")
            for (g,), v in zip(addr, vals):
                got[int(g)] = v
        diff = max(abs(a - b) for r, v in zip(ref, got) for a, b in zip(r, v))
        scale = max(abs(a) for r in ref for a in r) or 1.0
        status = "ok" if diff <= tol * scale else "DIFFERS"
        ok = ok and diff <= tol * scale
        print(f"  {f}: max |diff| = {diff:.3e} (max |ref| = {scale:.3e}, rel {diff / scale:.2e}) {status}")
    print(f"  times: decomposed {t}, serial {ts}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
