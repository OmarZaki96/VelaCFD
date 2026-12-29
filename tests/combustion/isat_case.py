#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Cases and comparisons of isat_validation.sh.

  isat_case.py prepare <case> <steps> <deltaT> [banner]
      fixed steps written every step in full precision, upwind convection,
      tight linear solvers and a tight ODE tolerance; banner 2412 makes it a
      v2412 case.
  isat_case.py compare <vela> <reference> <tolerance> [first] [allowed]
      <reference>: a case directory or a file written by store. Every step's
      TabulationResults (from step <first> on) must be the same in every cell
      and every specie, T and Qdot (a stored reference: the fields it holds)
      within <tolerance> of the field's largest value; <allowed> decisions may
      differ (default 0). Decomposed cases are
      compared processor by processor.
  isat_case.py store <case> <file.json.gz>
"""

import gzip
import json
import os
import re
import sys

STORED = ["T", "OH", "HO2", "H2O2"]
# Fields that stay below these are rounding noise (Qdot in W/m^3: the flame has 1e6).
SMALLEST = {"Qdot": 1.0}
SMALLEST_OTHER = 1e-9


def edit(path, change):
    with open(path) as f:
        s = f.read()
    with open(path, "w") as f:
        f.write(change(s))


def prepare(c, steps, dt, banner=None):
    end = f"{int(steps) * float(dt):.10g}"

    def control(s):
        if banner:
            s = re.sub(r"(Version:\s*)\S+", rf"\g<1>v{banner}", s, count=1)
        return s + (f"\nstartFrom startTime; startTime 0; stopAt endTime; endTime {end}; deltaT {dt};\n"
                    "adjustTimeStep no; writeControl timeStep; writeInterval 1; purgeWrite 0;\n"
                    "writeFormat ascii; writeCompression off; writePrecision 17; timePrecision 10;\n")

    edit(f"{c}/system/controlDict", control)
    edit(f"{c}/system/fvSchemes", lambda s: re.sub(r"(div\(phi,[^)]*\)\s+)[^;]*;", r"\1Gauss upwind;", s))
    edit(f"{c}/system/fvSolution",
         lambda s: re.sub(r"(\brelTol\s+)\S+;", r"\g<1>0;", re.sub(r"(\btolerance\s+)\S+;", r"\g<1>1e-14;", s)))
    edit(f"{c}/constant/chemistryProperties", lambda s: re.sub(r"(\blog\s+)on;", r"\1off;", s)
         + "\nodeCoeffs { relTol 1e-4; absTol 1e-12; }\n")


def times(d):
    return sorted((t for t in os.listdir(d) if re.fullmatch(r"[0-9.]+(e-?[0-9]+)?", t) and float(t) > 0), key=float)


def read(path):
    """Cell values, or one number for a uniform field; None: not a volScalarField."""
    with open(path) as f:
        s = f.read()
    if not re.search(r"class\s+volScalarField;", s[:1500]):
        return None
    i = s.index("internalField")
    m = re.compile(r"internalField\s+uniform\s+(\S+);").match(s, i)
    if m:
        return float(m.group(1))
    j = s.index("(", i)
    return [float(x) for x in s[j + 1:s.index(")", j)].split()]


def cells(v, n):
    return v if isinstance(v, list) else [v] * n


def decisions(d, t, n):
    return "".join(str(round(x)) for x in cells(read(f"{d}/{t}/TabulationResults"), n))


def field_error(name, a, b):
    n = max(len(x) if isinstance(x, list) else 1 for x in (a, b))
    a, b = cells(a, n), cells(b, n)
    if len(a) != len(b):
        return float("inf")
    size = max(map(abs, b))
    return 0.0 if size < SMALLEST.get(name, SMALLEST_OTHER) else max(abs(x - y) for x, y in zip(a, b)) / size


def compare_dirs(v, r, first):
    """(steps, decisions that differ, first such step, worst error, its field, counts)"""
    steps = off = 0
    where, worst, who, count = "", 0.0, "", [0, 0, 0]
    for t in times(r):
        if float(t) < first:
            continue
        if not os.path.exists(f"{v}/{t}/TabulationResults"):
            raise SystemExit(f"  no results at {v}/{t}")
        steps += 1
        n = max(len(x) if isinstance(x, list) else 1 for x in (read(f"{r}/{t}/T"), read(f"{r}/{t}/TabulationResults")))
        a, b = decisions(v, t, n), decisions(r, t, n)
        d = sum(x != y for x, y in zip(a, b))
        if d and not off:
            where = t
        off += d
        for k in range(3):
            count[k] += b.count(str(k))
        for f in sorted(os.listdir(f"{r}/{t}")):
            p = f"{r}/{t}/{f}"
            if f == "TabulationResults" or not os.path.isfile(p) or not os.path.exists(f"{v}/{t}/{f}"):
                continue
            y = read(p)
            if y is None:
                continue
            e = field_error(f, read(f"{v}/{t}/{f}"), y)
            if e > worst:
                worst, who = e, f"{f} at {t}"
    return steps, off, where, worst, who, count


def compare_stored(v, file):
    with gzip.open(file, "rt") as f:
        ref = json.load(f)
    steps = off = 0
    where, worst, who, count = "", 0.0, "", [0, 0, 0]
    for t, b in ref["decisions"].items():
        a = decisions(v, t, len(b))
        d = sum(x != y for x, y in zip(a, b))
        if d and not off:
            where = t
        off += d
        steps += 1
        for k in range(3):
            count[k] += b.count(str(k))
    for f, y in ref["fields"].items():
        e = field_error(f, read(f"{v}/{t}/{f}"), y)
        if e > worst:
            worst, who = e, f"{f} at {t}"
    return steps, off, where, worst, who, count


def compare(v, ref, tol, first=0.0, allowed=0):
    if os.path.isfile(ref):
        parts = [("", compare_stored(v, ref))]
    elif os.path.isdir(f"{ref}/processor0"):
        procs = sorted(p for p in os.listdir(ref) if re.fullmatch(r"processor\d+", p))
        parts = [(p + " ", compare_dirs(f"{v}/{p}", f"{ref}/{p}", first)) for p in procs]
    else:
        parts = [("", compare_dirs(v, ref, first))]
    ok = True
    for name, (steps, off, where, worst, who, count) in parts:
        good = steps > 0 and off <= allowed and worst <= tol
        ok = ok and good
        print(f"  {name}{steps} steps, OpenFOAM added/grew/retrieved {'/'.join(map(str, count))}; "
              f"decisions that differ: {off}{f' (first at {where})' if off else ''}; "
              f"largest field difference {worst:.1e}{f' ({who})' if who else ''}  {'ok' if good else 'FAILED'}")
    return ok


def store(c, file):
    ts = times(c)
    n = len(read(f"{c}/{ts[-1]}/T"))
    ref = {"decisions": {t: decisions(c, t, n) for t in ts},
           "fields": {f: [float(f"{x:.11g}") for x in cells(read(f"{c}/{ts[-1]}/{f}"), n)] for f in STORED}}
    with open(file, "wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as f:
        f.write(json.dumps(ref).encode())


def main():
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    what, args = sys.argv[1], sys.argv[2:]
    if what == "prepare":
        prepare(*args)
    elif what == "store":
        store(*args)
    elif what == "compare":
        sys.exit(0 if compare(args[0], args[1], float(args[2]), float(args[3]) if len(args) > 3 else 0.0,
                             int(args[4]) if len(args) > 4 else 0) else 1)
    else:
        raise SystemExit(__doc__)


main()
