#!/usr/bin/env python3
"""Turn a prepared Euler bubble-column case into another phase turbulence model.

Usage: euler_turbulence_variant.py kOmegaSST|kEqn|clamp <case-dir>

kOmegaSST: a kEpsilon (or mixtureKEpsilon) case gets kOmegaSST in every
phase. Each phase's omega file is made from its epsilon file (same patch
types with omegaWallFunction for epsilonWallFunction, internal value 44.44
1/s, i.e. epsilon/(0.09 k) of the tutorial's values); the k/epsilon scheme
and solver patterns gain omega; the wall distance is computed with
meshWave.

kEqn: an LES case gets kEqn in the phases whose model is NicenoKEqn and
Smagorinsky in those with continuousGasKEqn. kEqn's equation vanishes with
the phase fraction, and OpenFOAM divides by zero where a phase is absent, so
every phase-fraction list in 0/ is held within [0.01, 0.99].

clamp: only that (for kEpsilon cases).
"""

import glob
import os
import re
import sys


def edit(path, fn):
    with open(path) as f:
        s = f.read()
    t = fn(s)
    with open(path, "w") as f:
        f.write(t)
    return s != t


def k_omega_sst(case):
    eps = sorted(glob.glob(os.path.join(case, "0", "epsilon.*")))
    if not eps:
        sys.exit(case + ": no epsilon.<phase> files")
    for e in eps:
        with open(e) as f:
            s = f.read()
        s = s.replace("epsilon", "omega")
        s = s.replace("[0 2 -3 0 0 0 0]", "[0 0 -1 0 0 0 0]")
        s = re.sub(r"internalField\s+uniform\s+[^;]+;", "internalField   uniform 44.44;", s, count=1)
        s = re.sub(r"(inletValue|value)(\s+)uniform\s+[^;]+;", r"\1\2$internalField;", s)
        with open(e.replace("epsilon.", "omega."), "w") as f:
            f.write(s)
        os.remove(e)
    for extra in ("epsilonm", "km"):
        p = os.path.join(case, "0", extra)
        if os.path.exists(p):
            os.remove(p)
    for t in glob.glob(os.path.join(case, "constant", "turbulenceProperties.*")):
        if not edit(t, lambda s: re.sub(r"(RASModel\s+)\w+;", r"\1kOmegaSST;", s)):
            sys.exit(t + ": no RASModel entry")
    for f in ("fvSchemes", "fvSolution"):
        p = os.path.join(case, "system", f)
        if not edit(p, lambda s: s.replace("(k|epsilon", "(k|epsilon|omega")):
            sys.exit(p + ": no (k|epsilon...) pattern")
    p = os.path.join(case, "system", "fvSchemes")
    edit(p, lambda s: s if re.search(r"^wallDist", s, re.M)
         else s + "\nwallDist\n{\n    method meshWave;\n    nRequired yes;\n}\n")


def clamp_fractions(case):
    for a in glob.glob(os.path.join(case, "0", "alpha.*")):
        if a.endswith(".orig"):
            continue
        with open(a) as f:
            s = f.read()
        m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", s)
        if not m:
            continue
        body = s[m.end():]
        j = body.find(")")
        v = [min(max(float(x), 0.01), 0.99) for x in body[:j].split()]
        if len(v) != int(m.group(1)):
            sys.exit(a + ": cannot read the internal field")
        with open(a, "w") as f:
            f.write(s[:m.end()] + "\n" + "\n".join(repr(x) for x in v) + "\n" + body[j:])


def k_eqn(case):
    n = 0
    for t in glob.glob(os.path.join(case, "constant", "turbulenceProperties.*")):
        def sub(s):
            s = re.sub(r"(LESModel\s+)NicenoKEqn;", r"\1kEqn;", s)
            return re.sub(r"(LESModel\s+)continuousGasKEqn;", r"\1Smagorinsky;", s)
        n += edit(t, sub)
    if n == 0:
        sys.exit(case + ": no NicenoKEqn/continuousGasKEqn model to replace")
    clamp_fractions(case)


def main():
    modes = {"kOmegaSST": k_omega_sst, "kEqn": k_eqn, "clamp": clamp_fractions}
    if len(sys.argv) != 3 or sys.argv[1] not in modes:
        sys.exit(__doc__)
    modes[sys.argv[1]](sys.argv[2])


if __name__ == "__main__":
    main()
