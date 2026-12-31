#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Cases, references and comparison of foundation_isat_validation.sh.

  foundation_isat_case.py make <run> <13|14> <dir> [control]   write the case
  foundation_isat_case.py store <dir> <reference file>         keep a result
  foundation_isat_case.py compare <dir> <reference file> <tolerance>

Every case is a row of cells, each with its own composition and temperature,
so that one step puts many different queries to the ISAT table.
TabulationResults (0 added, 1 grew a record, 2 retrieved) is the decision the
table took in each cell. A reference file holds, gzipped, the decisions of
every step and the last step's temperature and mass fractions.
"""
import gzip
import json
import os
import random
import re
import shutil
import sys

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "foundationChemistry13")
SPECIES = "H2 O2 H O OH HO2 H2O H2O2 CO CO2 N2 AR".split()
FIELDS = ["T", "H2", "O2", "H", "O", "OH", "H2O", "CO", "CO2"]
BANNER = r"""/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  %s
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/
"""
TABLE = dict(tolerance=1e-3, maxNLeafs=2000, chPMaxLifeTime=100, maxGrowth=10, checkEntireTreeInterval=5,
             maxDepthFactor=2, minBalanceThreshold=30, growPoints="true", maxNumNewDim=0)
SCALE = dict(otherSpecies=1, Temperature=10000, Pressure=1e15, deltaT=1)


def burning(n, seed, clusters):
    """n burning hydrogen/carbon monoxide states around a few mean states"""
    r = random.Random(seed)
    base = dict(H2=0.01, O2=0.15, H=1e-4, O=1e-3, OH=3e-3, HO2=1e-5, H2O=0.1, H2O2=1e-6, CO=0.01, CO2=0.02)
    mean = [(1500 + r.uniform(-300, 300), {k: 1 + r.uniform(-0.5, 0.5) for k in ("H2", "O2", "OH", "H2O", "CO")})
            for _ in range(clusters)]
    states = []
    for _ in range(n):
        T, f = r.choice(mean)
        states.append((T + r.uniform(-20, 20),
                       {k: v * f.get(k, 1) * (1 + r.uniform(-0.05, 0.05)) for k, v in base.items()}))
    return states


def cold(n, seed):
    """n unreactive mixtures"""
    r = random.Random(seed)
    return [(400 + r.uniform(-100, 100),
             dict(H2=0.05 + r.uniform(-1, 1) * 0.025, O2=0.2 + r.uniform(-1, 1) * 0.05,
                  H2O=0.1 + r.uniform(-1, 1) * 0.035, CO2=0.1 + r.uniform(-1, 1) * 0.02)) for _ in range(n)]


def tilted(n, seed):
    """n states of air along a temperature line, some with a little CO"""
    r = random.Random(seed)
    return [(300 + r.uniform(0, 60), dict(O2=0.23, CO=0.001) if r.random() < 0.3 else dict(O2=0.23)) for _ in range(n)]


def cases():
    return {
        # growth, rejection and the cutting planes of a reacting mixture
        "grow": dict(states=burning(80, 3, 3), steps=3, dt=1e-6, size=1000, table=dict(maxGrowth=3)),
        # records that wear out or expire, a table that fills up, balancing
        "turnover": dict(states=cold(80, 5), steps=8, dt=2e-3, size=1e-3,
                         table=dict(tolerance=0.02, maxNLeafs=24, chPMaxLifeTime=3, maxGrowth=2, maxDepthFactor=0.8,
                                    minBalanceThreshold=4)),
        # mechanism reduction: records take up new species
        "reduced": dict(states=burning(120, 7, 4), steps=2, dt=1e-6, size=1000, reduction=1e-2,
                        table=dict(tolerance=5e-3, maxNumNewDim=3)),
        # the other reduction methods, each with its own set of species per cell
        **{f"reduced{m}": dict(states=burning(80, 11 + i, 4), steps=2, dt=1e-6, size=1000, reduction=tol, method=m,
                               table=dict(tolerance=5e-3, maxNumNewDim=3))
           for i, (m, tol) in enumerate((("DRG", 0.1), ("DRGEP", 0.05), ("PFA", 0.2), ("EFA", 0.05), ("automaticSIS", 0.05)))},
        # a loose integrator, whose step control differs between OpenFOAM 13 and 14
        "looseode": dict(states=burning(80, 5, 4), steps=2, dt=1e-6, size=1000, relTol=1e-2, table=dict(tolerance=1e-3)),
        # local time steps: records tilted towards deltaT
        "localstep": dict(states=tilted(150, 9), steps=1, dt=1, size=1, reduction=1e-4, lts=True,
                          table=dict(tolerance=3e-3, maxNumNewDim=10, maxGrowth=3),
                          scale=dict(Temperature=1000, deltaT=0.03)),
    }


def header(cls, obj):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\n" % (cls, obj)


def make(run, version, d, control):
    c = cases()[run]
    states, n, lts = c["states"], len(c["states"]), c.get("lts", False)
    of14 = version == "14"
    shutil.rmtree(d, ignore_errors=True)
    for s in ("0", "constant", "system"):
        os.makedirs(os.path.join(d, s))

    def write(name, cls, text, banner=""):
        with open(os.path.join(d, name), "w") as f:
            f.write(banner + header(cls, os.path.basename(name)) + text)

    write("system/blockMeshDict", "dictionary", f"""convertToMeters {c['size']};
vertices ( (0 0 0) ({n} 0 0) ({n} 1 0) (0 1 0) (0 0 1) ({n} 0 1) ({n} 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) ({n} 1 1) simpleGrading (1 1 1) );
boundary
(
    walls {{ type {'patch' if lts else 'wall'}; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (7 6 2 3)); }}
    frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}
);
""")
    write("system/controlDict", "dictionary", f"""solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime {c['steps'] * c['dt']!r}; deltaT {c['dt']!r};
writeControl timeStep; writeInterval 1; purgeWrite 0; writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false; adjustTimeStep no;
""", BANNER % version)
    write("system/fvSchemes", "dictionary", f"""ddtSchemes {{ default {'localEuler' if lts else 'Euler'}; }}
gradSchemes {{ default Gauss linear; }}
divSchemes
{{
    default none;
    div(phi,U) Gauss linear;
    div(phi,Yi_h) Gauss upwind;
    div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear orthogonal; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default orthogonal; }}
""")
    write("system/fvSolution", "dictionary", """solvers
{
    "rho.*" { solver diagonal; }
    "p(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }
    "(U|h|Yi)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0;
    """ + ("maxCo 0.4; maxDeltaT 1; rDeltaTSmoothingCoeff 1; rDeltaTDampingCoeff 1;" if lts else "") + "\n}\n")
    write("constant/physicalProperties", "dictionary", """thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
species (""" + " ".join(SPECIES) + """);
defaultSpecie N2;
#include "thermo"
""")
    for f in ("thermo", "reactions"):
        shutil.copy(os.path.join(DATA, f), os.path.join(d, "constant", f))
    table = {**TABLE, **c["table"]}
    if control:
        table["maxGrowth"] += 1
    entries = lambda e: " ".join(f"{k} {v};" for k, v in e.items())
    ode = f"{{ solver seulex; absTol 1e-12; relTol {c.get('relTol', 1e-5)}; }}\n"
    chem = "ode " + ode if of14 else "chemistryType { solver ode; }\nchemistry on;\nodeCoeffs " + ode
    chem += "initialChemicalTimeStep 1e-8;\n"
    if "reduction" in c:
        method = c.get("method", "DAC")
        start = "initialSet (H2 O2); automaticSIS off;"
        if method == "automaticSIS":
            method, start = "DAC", "initialSet (H2 O2); automaticSIS on; fuelSpecies ((CO 1) (H2 0.1));"
        chem += f"reduction {{ method {method}; tolerance {c['reduction']}; {start} }}\n"
    chem += (f"tabulation\n{{\n    method ISAT; {entries(table)}\n"
             f"    scaleFactor {{ {entries({**SCALE, **c.get('scale', {})})} }}\n}}\n")
    write("constant/chemistryProperties", "dictionary", chem + '#include "reactions"\n')
    if of14:
        write("constant/reactionProperties", "dictionary", "reactionModel laminar;\n")
    else:
        write("constant/combustionProperties", "dictionary", "combustionModel laminar;\n")
    write("constant/momentumTransport", "dictionary", "simulationType laminar;\n")

    def scalar(name, values, dims):
        write("0/" + name, "volScalarField", f"dimensions {dims};\ninternalField nonuniform List<scalar> {n}\n(\n" +
              "\n".join(repr(float(v)) for v in values) +
              "\n);\nboundaryField { walls { type zeroGradient; } frontAndBack { type empty; } }\n")

    for s in SPECIES:
        scalar(s, [y.get(s, 0) if s != "N2" else 1 - sum(y.values()) for _, y in states], "[0 0 0 0 0 0 0]")
    scalar("T", [t for t, _ in states], "[0 0 0 1 0 0 0]")
    scalar("p", [1e5] * n, "[1 -1 -2 0 0 0 0]")
    r = random.Random(1)
    u = [400 + r.uniform(-90, 90) if lts else 0 for _ in range(n)]  # (sets the local time steps)
    write("0/U", "volVectorField", f"dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> {n}\n(\n" +
          "\n".join(f"({x!r} 0 0)" for x in u) + "\n);\nboundaryField { walls { type " +
          ("zeroGradient" if lts else "noSlip") + "; } frontAndBack { type empty; } }\n")


def read(path, n=None):
    s = open(path).read()
    i = re.search(r"^(internalField|value)\s", s, re.M).start()
    m = re.match(r"\w+\s+uniform\s+(\S+);", s[i:])
    if m:
        return [float(m.group(1))] * n
    j = s.index("(", i)
    return [float(x) for x in s[j + 1:s.index(")", j)].split()]


def result(d):
    n = int(re.search(r"hex \([\d ]+\) \((\d+)", open(os.path.join(d, "system/blockMeshDict")).read()).group(1))
    times = sorted((t for t in os.listdir(d) if re.fullmatch(r"[0-9.e-]+", t) and float(t) > 0), key=float)
    return dict(decisions=["".join(str(round(x)) for x in read(os.path.join(d, t, "TabulationResults"), n)) for t in times],
                fields={f: read(os.path.join(d, times[-1], f), n) for f in FIELDS})


def compare(d, reference, tol):
    a, b, ok = result(d), json.loads(gzip.open(reference).read()), True
    if len(a["decisions"]) != len(b["decisions"]):
        print(f"  {len(a['decisions'])} steps written, the reference has {len(b['decisions'])}")
        return False
    for k, (x, y) in enumerate(zip(a["decisions"], b["decisions"])):
        off = sum(p != q for p, q in zip(x, y))
        ok &= off == 0
        print(f"  step {k + 1}: added/grown/retrieved {'/'.join(str(x.count(c)) for c in '012')}, "
              f"OpenFOAM {'/'.join(str(y.count(c)) for c in '012')}, {off} cells differ")
    for f in FIELDS:
        scale = max(max(map(abs, b["fields"][f])), 1e-12)
        e = max(abs(p - q) for p, q in zip(a["fields"][f], b["fields"][f])) / scale
        ok &= e <= tol
        print(f"  {f}: {e:.1e}{'' if e <= tol else '  FAILED'}")
    return ok


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "make":
        make(sys.argv[2], sys.argv[3], sys.argv[4], len(sys.argv) > 5)
    elif what == "store":
        with open(sys.argv[3], "wb") as out, gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as z:
            r = result(sys.argv[2])
            r["fields"] = {f: [float("%.11g" % x) for x in v] for f, v in r["fields"].items()}
            z.write(json.dumps(r).encode())
    elif what == "compare":
        sys.exit(0 if compare(sys.argv[2], sys.argv[3], float(sys.argv[4])) else 1)
    else:
        sys.exit(__doc__)
