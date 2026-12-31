#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Time per step of the OpenFOAM 13 chemistry table against direct chemistry.

  foundation_isat_speed.py <vela> <chemkin dir> <work dir> [cells across] [steps] [run ...]

Not a pass/fail gate. A methane-air counterflow flame starts from hot gas, with
the 36-species GRI subset of OpenFOAM's DLR_A_LTS and SandiaD_LTS tutorials
(<chemkin dir>: grimech30.dat, thermo30.dat, transportProperties, for example
from Ubuntu's openfoam-examples package). It runs with no table and no mechanism
reduction, with DAC reduction (both batched on the GPU in a CUDA build), with the
ISAT table, and with both. A run name ending in -serial looks every cell up on
one host thread instead of in one batch (VELA_ISAT_SERIAL). Prints one line per run:
wall-clock seconds per step over the first and the last quarter of the steps
(without the very last one, which writes the results), the
table's hits, and the largest temperature difference from the first run.
"""
import os
import re
import shutil
import subprocess
import sys
import time

from foundation_isat_case import BANNER, header, read

MODES = {"direct": (False, False), "DAC": (True, False), "ISAT": (False, True), "ISAT+DAC": (True, True)}


def make(d, chemkin, vela, n, steps, dac, isat):
    shutil.rmtree(d, ignore_errors=True)
    for s in ("0", "constant", "system"):
        os.makedirs(os.path.join(d, s))

    def write(name, cls, text, banner=""):
        with open(os.path.join(d, name), "w") as f:
            f.write(banner + header(cls, os.path.basename(name)) + text)

    write("system/controlDict", "dictionary", f"""solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime {steps}e-6; deltaT 1e-6;
writeControl timeStep; writeInterval {steps}; writeFormat ascii; writePrecision 12; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false; adjustTimeStep no;
""", BANNER % "13")
    write("system/blockMeshDict", "dictionary", f"""convertToMeters 0.02;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) ({n} {n} 1) simpleGrading (1 1 1) );
boundary
(
    fuel {{ type patch; faces ((0 4 7 3)); }}
    air {{ type patch; faces ((1 2 6 5)); }}
    outlet {{ type patch; faces ((0 1 5 4) (7 6 2 3)); }}
    frontAndBack {{ type empty; faces ((0 3 2 1) (4 5 6 7)); }}
);
""")
    write("system/fvSchemes", "dictionary", """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,Yi_h) Gauss upwind;
    div(phi,K) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
""")
    write("system/fvSolution", "dictionary", """solvers
{
    "rho.*" { solver diagonal; }
    "p(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; }
    "(U|h|Yi)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
""")
    write("constant/physicalProperties", "dictionary", """thermoType
{
    type hePsiThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
defaultSpecie N2;
#include "thermo"
""")
    table = """tabulation
{
    method ISAT; tolerance 3e-3; maxNLeafs 2000; chPMaxLifeTime 100; maxGrowth 10; checkEntireTreeInterval 5;
    maxDepthFactor 2; minBalanceThreshold 30; growPoints true; maxNumNewDim 10;
    scaleFactor { otherSpecies 1; Temperature 10000; Pressure 1e15; deltaT 1; }
}
"""
    write("constant/chemistryProperties", "dictionary", """chemistryType { solver ode; }
chemistry on;
initialChemicalTimeStep 1e-7;
odeCoeffs { solver seulex; absTol 1e-8; relTol 1e-1; }
""" + ("reduction { method DAC; tolerance 1e-4; initialSet (CO CH4 HO2); automaticSIS off; }\n" if dac else "") +
          (table if isat else "") + '#include "reactions"\n')
    write("constant/combustionProperties", "dictionary", "combustionModel laminar;\n")
    write("constant/momentumTransport", "dictionary", "simulationType laminar;\n")

    def field(name, dims, inside, fuel, air, outlet=None):
        cls = "volVectorField" if name == "U" else "volScalarField"
        out = outlet or f"type inletOutlet; inletValue uniform {inside}; value uniform {inside};"
        write("0/" + name, cls, f"""dimensions {dims};
internalField uniform {inside};
boundaryField
{{
    fuel {{ {fuel} }}
    air {{ {air} }}
    outlet {{ {out} }}
    frontAndBack {{ type empty; }}
}}
""")

    fixed = lambda v: f"type fixedValue; value uniform {v};"
    field("U", "[0 1 -1 0 0 0 0]", "(0 0 0)", fixed("(0.1 0 0)"), fixed("(-0.1 0 0)"),
          "type pressureInletOutletVelocity; value uniform (0 0 0);")
    field("T", "[0 0 0 1 0 0 0]", 2000, fixed(293), fixed(293))
    field("p", "[1 -1 -2 0 0 0 0]", 1e5, "type zeroGradient;", "type zeroGradient;",
          "type totalPressure; p0 uniform 1e5; value uniform 1e5;")
    field("Ydefault", "[0 0 0 0 0 0 0]", 0, fixed(0), fixed(0))
    field("CH4", "[0 0 0 0 0 0 0]", 0.03, fixed(1), fixed(0))
    field("O2", "[0 0 0 0 0 0 0]", 0.21, fixed(0), fixed(0.23))
    field("N2", "[0 0 0 0 0 0 0]", 0.76, fixed(0), fixed(0.77))
    for cmd in (["chemkinToFoam", *(os.path.join(chemkin, f) for f in ("grimech30.dat", "thermo30.dat", "transportProperties")),
                 "constant/reactions", "constant/thermo"], ["blockMesh"]):
        subprocess.run([vela, *cmd], cwd=d, check=True, stdout=subprocess.DEVNULL)


def main():
    vela, chemkin, work = map(os.path.abspath, sys.argv[1:4])
    n = int(sys.argv[4]) if len(sys.argv) > 4 else 60
    steps = int(sys.argv[5]) if len(sys.argv) > 5 else 40
    direct, first = None, ""
    for mode in sys.argv[6:] or MODES:
        dac, isat = MODES[mode.removesuffix("-serial")]
        d = os.path.join(work, f"speed-{mode}-{n}")
        make(d, chemkin, vela, n, steps, dac, isat)
        clock, log = [], []  # wall-clock time at the end of each step
        env = dict(os.environ, VELA_PROFILE="1")
        if mode.endswith("-serial"):
            env["VELA_ISAT_SERIAL"] = "1"
        with subprocess.Popen([vela, "-case", d], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env) as run:
            for line in run.stdout:
                log.append(line)
                if line.startswith("ExecutionTime ="):
                    clock.append(time.monotonic())
        if run.returncode:
            print(f"SPEED {n}x{n} {mode}: failed", "".join(log)[-600:])
            continue
        q = max(1, steps // 4)
        out = os.path.join(d, f"{steps}e-06" if steps < 10 else "%.8g" % (steps * 1e-6))
        T = read(os.path.join(out, "T"), n * n)
        if not direct:
            direct, first = T, mode
        hits = ""
        if isat:
            t = read(os.path.join(out, "TabulationResults"), n * n)
            hits = f", last step {100 * sum(round(x) == 2 for x in t) / len(t):.0f}% retrieved"
            hits += "".join(", " + x.split("): ")[1].strip() for x in log if x.startswith("Chemistry table"))
        print(f"SPEED {n}x{n} {mode}: {(clock[q] - clock[0]) / q:.4f} s/step early, {(clock[-2] - clock[-2 - q]) / q:.4f} late{hits}, "
              f"T off {first} {max(abs(a - b) for a, b in zip(T, direct)):.2g} K", flush=True)


if __name__ == "__main__":
    main()
