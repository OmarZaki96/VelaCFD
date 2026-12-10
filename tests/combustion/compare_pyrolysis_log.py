#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the pyrolysis lines of two fireFoam logs (VelaCFD's against
# OpenFOAM's):
#   compare_pyrolysis_log.py <logA> <logB> <rtol>
# Each time step's "Initial/final volumes", "pyrolysis min/max(T)" and the
# three totals of the pyrolysis summary ("Total gas mass produced", "Total
# solid mass lost", "Total heat release rate") are read; both logs must
# hold the same number of each, and every value must agree with the other
# log's within rtol times the largest magnitude of that quantity over the
# run. The linear-solver lines are not compared: OpenFOAM's DICPCG on h
# stops after one iteration where VelaCFD's takes a few, so the residuals
# differ though both solve to the tolerance.
import re
import sys

NUM = r"([-+0-9.eE]+|-?nan|-?inf)"
PATTERNS = {
    "Initial/final volumes": re.compile(r"^Initial/final volumes = " + NUM),
    "min(T)": re.compile(r"^pyrolysis min/max\(T\) = " + NUM + r", "),
    "max(T)": re.compile(r"^pyrolysis min/max\(T\) = [^,]+, " + NUM),
    "gas mass produced": re.compile(r"^\s+Total gas mass produced\s+\[kg\] = " + NUM),
    "solid mass lost": re.compile(r"^\s+Total solid mass lost\s+\[kg\] = " + NUM),
    "heat release rate": re.compile(r"^\s+Total heat release rate \[J/s\] = " + NUM),
}


def read(path):
    out = {k: [] for k in PATTERNS}
    with open(path, errors="replace") as f:
        for line in f:
            for k, p in PATTERNS.items():
                m = p.match(line)
                if m:
                    out[k].append(float(m.group(1)))
    return out


def main():
    a, b, rtol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
    ok = True
    for k in PATTERNS:
        va, vb = a[k], b[k]
        if len(va) != len(vb):
            print(f"  log {k}: {len(va)} values against {len(vb)}  FAILED")
            ok = False
            continue
        if not vb:
            continue
        scale = max(abs(x) for x in vb) or 1.0
        diff = max(abs(x - y) for x, y in zip(va, vb))
        bad = not diff <= rtol * scale
        print(f"  log {k} ({len(vb)} values): max |diff| = {diff:.3e} (max |ref| = {scale:.3e}, "
              f"rel {diff / scale:.2e}){'  FAILED' if bad else ''}")
        ok = ok and not bad
    if not any(b.values()):
        print("  log: no pyrolysis lines in the reference log  FAILED")
        ok = False
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
