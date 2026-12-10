#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn a prepared wallBoiling1D case into a polydisperse wall-boiling case
(thermalPhaseChangePopulationBalanceTwoPhaseSystem, or ...MultiphaseSystem
for the reactingMultiphaseEulerFoam wallBoiling1D_2phase tutorial).

Usage: wallboiling_polydisperse.py <case-dir>

The case must come from the reacting two-phase gate's wallBoilingCase
(wallBoiling1D) or the N-phase gate's nphaseBoilingCase (wallBoiling1D_2phase):
mesh, linear schemes, seeded steam. The steam's constant
diameter becomes a velocityGroup of ten size groups (1e-4 to 2.07e-3 m, the
initial bubbles split between the two groups around the tutorial's 4.5e-4 m)
of the population balance "bubbles" in the water. The bubbles grow or
shrink with the interfacial phase change (phaseChange drift of the
(gas and liquid) pair, number weighted when "numberWeighted" is given as the
second argument) and are born at the heated walls' departure diameters
(wallBoiling nucleation); no coalescence or breakup. The size groups take
multivariate upwind convection and are solved every outer corrector.

For the wallBoiling1D_3phase tutorial (phases gas, gas2 and liquid) both
vapour phases become velocity groups of "bubbles": the gas the five smaller
size groups (initial bubbles in groups 2 and 3), gas2 the five larger
(groups 5 and 6), so bubbles drifting across the boundary carry mass
between them (the population balance's pDmdt of the (gas and gas2) pair);
both (gas and liquid) and (gas2 and liquid) drive the phaseChange drift.
"""

import re
import sys

case = sys.argv[1]
numberWeighted = len(sys.argv) > 2 and sys.argv[2] == "numberWeighted"


def read(rel):
    with open(f"{case}/{rel}") as f:
        return f.read()


def write(rel, text):
    with open(f"{case}/{rel}", "w") as f:
        f.write(text)


def sub(pattern, repl, text, flags=0):
    out, n = re.subn(pattern, repl, text, count=1, flags=flags)
    assert n == 1, pattern
    return out


ds = [1e-4 * 1.4**k for k in range(10)]
pp = read("constant/phaseProperties")
threePhase = re.search(r"\nphases\s*\(\s*gas\s+gas2\s+liquid\s*\);", pp) is not None
if threePhase:
    vgs = {"gas": (range(0, 5), [0, 0, 0.5, 0.5, 0]), "gas2": (range(5, 10), [0.5, 0.5, 0, 0, 0])}
else:
    vgs = {"gas": (range(0, 10), [0, 0, 0, 0, 0.5, 0.5, 0, 0, 0, 0])}

pp = sub(r"\ntype\s+thermalPhaseChange(TwoPhase|Multiphase)System;", r"\ntype    thermalPhaseChangePopulationBalance\1System;", pp)
if threePhase:
    pp = sub(r"\nphases\s*\(\s*gas\s+gas2\s+liquid\s*\);", "\nphases (gas gas2 liquid);\n\npopulationBalances (bubbles);", pp)
else:
    pp = sub(r"\nphases\s*\(\s*gas\s+liquid\s*\);", "\nphases (gas liquid);\n\npopulationBalances (bubbles);", pp)
for ph, (ks, values) in vgs.items():
    groups = "\n".join("            f%d { d %.17g; value %g; }" % (k, ds[k], v) for k, v in zip(ks, values))
    pp = sub(r"(\n" + ph + r"\n\{\n\s*type\s+purePhaseModel;\n)\s*diameterModel\s+constant;\s*constantCoeffs\s*\{[^}]*\}",
             r"\1    diameterModel   velocityGroup;\n    velocityGroupCoeffs\n    {\n"
             "        populationBalance bubbles;\n        formFactor      0.5235987756;\n"
             "        sizeGroups\n        (\n" + groups.replace("\\", "\\\\") + "\n        );\n    }", pp, re.S)
pairs = " ".join("(%s and liquid)" % ph for ph in vgs)
drift = "phaseChange { pairs (%s);%s }" % (pairs, " numberWeighted yes;" if numberWeighted else "")
pp += """
populationBalanceCoeffs
{
    bubbles
    {
        continuousPhase liquid;
        coalescenceModels ();
        binaryBreakupModels ();
        breakupModels ();
        driftModels
        (
            %s
        );
        nucleationModels
        (
            wallBoiling { velocityGroup gas; }
        );
    }
}
""" % drift
write("constant/phaseProperties", pp)

for ph in vgs:
    alpha = read("0/alpha." + ph)
    # (The 3-phase tutorial's alpha.gas2 says "object alpha.gas" and
    # "phi phi.gas".)
    f = sub(r"object\s+alpha\.\w+;", "object      f.%s.bubbles;" % ph, alpha)
    f = sub(r"internalField\s+uniform\s+[0-9.eE+-]+;", "internalField   uniform 0;", f)
    f = sub(r"(inlet\s*\{\s*type\s+fixedValue;\s*value\s+)uniform [0-9.eE+-]+;", r"\1$internalField;", f, re.S)
    f = sub(r"(outlet\s*\{\s*type\s+inletOutlet;\s*phi\s+phi\.\w+;\s*inletValue\s+)uniform [0-9.eE+-]+;(\s*value\s+)uniform [0-9.eE+-]+;",
            r"\1$internalField;\2$internalField;", f, re.S)
    write("0/f.%s.bubbles" % ph, f)

sol = read("system/fvSolution")
sol = sub(r"\nsolvers\n\{", """
solvers
{
    bubbles
    {
        nCorr                1;
        tolerance            1e-30;
        renormalize          false;
        solveOnFinalIterOnly false;
    }

    "f.*"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-14;
        relTol          0;
        maxIter         5000;
    }
""", sol)
write("system/fvSolution", sol)

sch = read("system/fvSchemes")
sch = sub(r"(\n\s*\"div\\\(alphaRhoPhi\.\*,\(h\|e\)\.\*\\\)\"[^\n]*)", r'\1\n    "div\\(alphaRhoPhi.*,f\\)" Gauss upwind;', sch)
write("system/fvSchemes", sch)
