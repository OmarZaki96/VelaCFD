#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Wrong settings and unphysical starts that OpenFOAM stops at (mistakes_validation.sh)."""
import os
import re
import shutil
import subprocess
import sys

SPECIES = "H2 O2 H O OH H2O HO2 H2O2 N2".split()
CELL = 100
R0 = r'(reaction\s+"H \+ O2 = O \+ )OH"'


def sub(files, a, b):
    """Replaces the first match of `a` in the first of the files that has one."""

    def f(case):
        for name in files.split():
            p = f"{case}/{name}"
            if not os.path.exists(p):
                continue
            s, k = re.subn(a, b, open(p).read(), count=1, flags=re.S)
            if k:
                open(p, "w").write(s)
                return
        raise SystemExit(f"  nothing to change: {a} in {files}")

    return f


def cell(name, value):
    """One cell of an initial field."""

    def f(case):
        p = f"{case}/0/{name}"
        s = open(p).read()
        i, j = s.index("internalField"), s.index("boundaryField")
        body = s[i:j]
        if "nonuniform" in body:
            v = body[body.index("(") + 1:body.index(")")].split()
        else:
            v = [re.search(r"uniform\s+(\S+);", body).group(1)] * 240
        v[CELL] = value
        s = s[:i] + f"internalField nonuniform List<scalar> {len(v)}\n(\n" + "\n".join(v) + "\n);\n" + s[j:]
        open(p, "w").write(s)

    return f


def each(*fs):
    return lambda case: [f(case) for f in fs]


def inlet(name, value):
    return sub(f"0/{name}", r"\bfuel \{[^}]*\}", f"fuel {{ type fixedValue; value uniform {value}; }}")


THERMO = "constant/thermo.gas constant/physicalProperties"
REACT = "constant/reactions constant/chemistryProperties"
CHEM = "constant/chemistryProperties"
FINITE = "floating point exception|failed in some cell|temperature iteration did not converge"

# name, change, the error expected of (v2412, OpenFOAM 13); None: the run goes on, as in OpenFOAM
MISTAKES = [
    ("no change", lambda case: None, None, None),
    ("T NaN in a cell", cell("T", "nan"), FINITE, FINITE),
    ("p NaN in a cell", cell("p", "nan"), FINITE, FINITE),
    ("O2 NaN in a cell", cell("O2", "nan"), FINITE, FINITE),
    ("T zero at an inlet", inlet("T", 0), FINITE, FINITE),
    ("p zero in a cell", cell("p", "0"), "Courant number is not finite", FINITE),
    ("no species in a cell", each(*[cell(s, "0") for s in SPECIES]), "mass fractions is zero in a cell",
     "mass fractions is zero in a cell"),
    ("no species at an inlet", each(*[inlet(s, 0) for s in SPECIES]), "mass fractions is zero in patch fuel",
     "mass fractions is zero in patch fuel"),
    ("H2 in kg", sub("0/H2", r"\[0 0 0 0 0 0 0\]", "[1 0 0 0 0 0 0]"), "specie H2: .*dimensions",
     "specie H2: .*dimensions"),
    ("Tlow above Thigh", sub(THERMO, r"Tlow\s+200;", "Tlow 5000;"), "Tlow .* >= Thigh", "Tlow .* >= Thigh"),
    ("Tcommon below Tlow", sub(THERMO, r"Tcommon\s+1000;", "Tcommon 100;"), "Tcommon .* <= Tlow",
     "Tcommon .* <= Tlow"),
    ("Tcommon above Thigh", sub(THERMO, r"Tcommon\s+1000;", "Tcommon 9000;"), "Tcommon .* > Thigh",
     "Tcommon .* > Thigh"),
    ("unbalanced reaction", sub(REACT, R0, r'\g<1>2OH"'), None, "does not conserve mass"),
    ("Troe Tsss zero", sub(REACT, r"Tsss \S+;", "Tsss 0;"), "Troe temperatures", "Troe temperatures"),
    ("Troe Ts zero", sub(REACT, r"\bTs [\d.]+; Tss", "Ts 0; Tss"), "Troe temperatures", "Troe temperatures"),
    ("table tolerance zero", sub(CHEM, r"(tabulation\s*\{.*?tolerance )\S+;", r"\g<1>0;"), "must not be zero",
     "must not be zero"),
    ("table without records", sub(CHEM, r"maxNLeafs \S+;", "maxNLeafs 0;"), "must not be zero", "must not be zero"),
    ("species scale zero", sub(CHEM, r"otherSpecies \S+;", "otherSpecies 0;"), "must not be zero",
     "must not be zero"),
    ("no scaleFactor", sub(CHEM, r"scaleFactor\s*\{[^}]*\}", ""), "scaleFactor", "scaleFactor"),
]


def run(vela, case, env=None):
    p = subprocess.run([vela, "-case", case], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       env=dict(os.environ, **(env or {})))
    open(f"{case}/log.vela", "w").write(p.stdout)
    return p.returncode, p.stdout


def values(path):
    s = open(path).read()
    i = s.index("(", s.index("internalField"))
    return [float(x) for x in s[i + 1:s.index(")", i)].split()]


def zero_epsilon(vela, base, work, ref):
    """A zero epsilon: OpenFOAM 13 raises it to Cmu k^2/(nutMaxCoeff nu), not to a local average."""
    case = f"{work}/of13-epsilon"
    shutil.copytree(base, case)
    cell("epsilon", "0")(case)
    rc, out = run(vela, case)
    if rc:
        print("  FAILED epsilon zero in a cell: " + out[-300:])
        return 1
    t = max((d for d in os.listdir(case) if re.fullmatch(r"[\d.e+-]+", d)), key=float)
    worst = 0.0
    for name in ("k", "epsilon", "nut", "T"):
        a, b = values(f"{case}/{t}/{name}"), values(f"{ref}/{name}")
        worst = max(worst, max(abs(x - y) for x, y in zip(a, b)) / max(map(abs, b)))
    ok = len(a) == len(b) and worst < 1e-9
    print(f"  {'ok    ' if ok else 'FAILED'} OpenFOAM 13: epsilon zero in a cell, against OpenFOAM 13's fields: {worst:.1e}")
    return 0 if ok else 1


def main():
    vela, data, work = sys.argv[1:4]
    bad = 0
    for col, base, title in ((2, "v2412", "v2412"), (3, "of13", "OpenFOAM 13")):
        for k, m in enumerate(MISTAKES):
            case = f"{work}/{base}-{k}"
            shutil.copytree(f"{data}/{base}", case)
            m[1](case)
            rc, out = run(vela, case)
            want = m[col]
            ok = rc == 0 if want is None else rc != 0 and "FATAL ERROR" in out and re.search(want, out) is not None
            bad += not ok
            said = "runs" if rc == 0 else re.sub(r"\s+", " ", out[out.find("FATAL ERROR"):])[:150]
            print(f"  {'ok    ' if ok else 'FAILED'} {title}: {m[0]}: {said}")
    # FOAM_SIGFPE=false turns OpenFOAM's trap off, and VelaCFD's check.
    case = f"{work}/no-trap"
    shutil.copytree(f"{data}/v2412", case)
    each(inlet("U", "(1e200 0 0)"))(case)
    trapped = run(vela, case)[0]
    free = run(vela, case, {"FOAM_SIGFPE": "false"})[1]
    ok = trapped != 0 and "floating point exception" not in free
    bad += not ok
    print(f"  {'ok    ' if ok else 'FAILED'} FOAM_SIGFPE=false goes on past a NaN")
    bad += zero_epsilon(vela, f"{data}/of13", work, f"{data}/of13-epsilon-ref")
    print("mistakes validation: " + ("PASSED" if not bad else f"{bad} FAILED"))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
