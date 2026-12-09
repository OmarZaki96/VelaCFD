#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares molecular dynamics results of OpenFOAM and VelaCFD.

usage:
  compare_md.py cloud <reference cloud dir> <vela cloud dir> <rtol> [fields]
      The molecules in file order: coordinates, Q, v, a, pi, tau, id,
      origId, special and specialPosition (or the comma-separated [fields]);
      each field's largest difference relative to its largest magnitude in
      the reference must be <= rtol.
  compare_md.py log <reference log> <vela log> <rtol>
      The step summaries (number of molecules, densities, momentum, kinetic
      and potential energies) of every time step, and the averaged
      temperature and pressure: relative differences <= rtol. The angular
      momentum line is left out: it is a sum of terms that cancel to about
      1e-4 of their size, so its relative round-off is larger.
  compare_md.py temperature <reference cloud dir> <vela cloud dir> <mass> <rtol>
      The mean linear kinetic energy of the molecules (all of mass <mass>) of
      two independently initialised clouds: relative difference <= rtol.
  compare_md.py idlist <reference idList> <vela idList>
      The two constant/idList files hold the same ids (headers ignored).
Exit code 0 when everything matches.
"""
import re
import sys


def read_list(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    text = re.sub(r"FoamFile\s*\{.*?\}", "", text, flags=re.S)
    tok = text.replace("(", " ").replace(")", " ").replace("{", " { ").replace("}", " } ").split()
    n = int(tok[0])
    if n == 0:
        return 0, []
    if tok[1] == "{":
        return n, [float(v) for v in tok[2:-1]] * n
    return n, [float(v) for v in tok[1:]]


CLOUD_FIELDS = ("coordinates", "Q", "v", "a", "pi", "tau", "id", "origId", "special", "specialPosition")


def strip(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    return re.sub(r"FoamFile\s*\{.*?\}", "", text, flags=re.S).split()


def idlist(a, b):
    ok = strip(a) == strip(b)
    print("  constant/idList " + ("identical" if ok else "differs  FAILED"))
    return ok


def cloud(a, b, rtol, fields=CLOUD_FIELDS):
    ok = True
    for name in fields:
        na, va = read_list(f"{a}/{name}")
        nb, vb = read_list(f"{b}/{name}")
        if na != nb or len(va) != len(vb):
            print(f"  {name}: {na} vs {nb} molecules  FAILED")
            ok = False
            continue
        ref = max((abs(x) for x in va), default=0.0) or 1.0
        err = max((abs(x - y) for x, y in zip(va, vb)), default=0.0)
        good = err <= rtol * ref
        ok = ok and good
        print(f"  {name}: {na} molecules, max |diff| / max |ref| = {err / ref:.2e}" + ("" if good else "  FAILED"))
    return ok


def summaries(path):
    steps, order, t = {}, [], None
    for line in open(path):
        if line.startswith("Time = "):
            t = line.split()[2]
            steps[t] = []
            order.append(t)
        elif t and " = " in line:
            key = line.split("=")[0].strip()
            if key in ("ExecutionTime", "Target temperature", "Measured temperature") or "angular momentum" in key:
                continue
            if key.startswith(("Number of", "Overall", "Average", "Maximum", "Temperature correction")):
                vals = re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", line.split("=", 1)[1])
                steps[t].append((key, [float(v) for v in vals]))
    return steps, order


def log(a, b, rtol):
    sa, order = summaries(a)
    sb, _ = summaries(b)
    worst, where, ok = 0.0, "", True
    for t in order:
        if t not in sb or [k for k, _ in sa[t]] != [k for k, _ in sb[t]]:
            print(f"  time {t}: the summaries differ in shape  FAILED")
            return False
        for (k, va), (_, vb) in zip(sa[t], sb[t]):
            for x, y in zip(va, vb):
                r = abs(x - y) / max(abs(x), 1e-300)
                if r > worst:
                    worst, where = r, f"{k} at {t}"
    ok = worst <= rtol
    print(f"  {len(order)} steps, largest relative difference {worst:.2e} ({where})" + ("" if ok else "  FAILED"))
    return ok and len(order) > 0


def temperature(a, b, mass, rtol):
    ke = []
    for d in (a, b):
        n, v = read_list(f"{d}/v")
        ke.append(sum(0.5 * mass * (v[3 * i] ** 2 + v[3 * i + 1] ** 2 + v[3 * i + 2] ** 2) for i in range(n)) / n)
    r = abs(ke[1] - ke[0]) / ke[0]
    ok = r <= rtol
    print(f"  mean linear KE {ke[0]:.4e} vs {ke[1]:.4e}, relative difference {r:.2e}" + ("" if ok else "  FAILED"))
    return ok


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "idlist" and len(sys.argv) == 4:
        return 0 if idlist(sys.argv[2], sys.argv[3]) else 1
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    if mode == "cloud":
        fields = sys.argv[5].split(",") if len(sys.argv) > 5 else CLOUD_FIELDS
        ok = cloud(sys.argv[2], sys.argv[3], float(sys.argv[4]), fields)
    elif mode == "log":
        ok = log(sys.argv[2], sys.argv[3], float(sys.argv[4]))
    elif mode == "temperature":
        ok = temperature(sys.argv[2], sys.argv[3], float(sys.argv[4]), float(sys.argv[5]))
    else:
        sys.exit(__doc__)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
