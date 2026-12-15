#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn a prepared bubbleColumnPolydisperse case into a three-phase
reactingMultiphaseEulerFoam case with two velocity groups.

Usage: polydisperse_nphase.py <case-dir> [split]

The case must come from the reactingTwoPhaseEulerFoam RAS tutorial prepared
by the reacting two-phase gate (polydisperseCase: mesh, setFields, linear
schemes, multivariate upwind for the size groups). The air becomes two
velocityGroup phases of the one population balance "bubbles": air1 holds the
size groups f0..f<split-1>, air2 the rest (default split 14, so the
tutorial's initial f13 bubbles start in air1 and f14, f15 in air2; each
phase's fraction is its share of the initial air and its groups are
renormalised; cell fractions between 0.01 and 0.98 of the share, so the water
kEpsilon never sees zero water). Coalescence and breakup then move mass between the two
phases (pDmdt). The water has kEpsilon turbulence (the multiphase library
has no mixtureKEpsilon), the air phases are laminar.
"""

import re
import sys

case = sys.argv[1]
split = int(sys.argv[2]) if len(sys.argv) > 2 else 14
H = "FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n"


def read(rel):
    with open(f"{case}/{rel}") as f:
        return f.read()


def write(rel, text):
    with open(f"{case}/{rel}", "w") as f:
        f.write(text)


pp = read("constant/phaseProperties")
groups = re.findall(r"(f\d+)\s*\{\s*d\s+([0-9.eE+-]+);\s*value\s+([0-9.eE+-]+)\s*;\s*\}", pp)
assert len(groups) == 22, groups
popBal = re.search(r"\npopulationBalanceCoeffs\n\{.*?\n\}\n", pp, re.S).group(0)


def phaseGroups(sel):
    tot = sum(float(groups[i][2]) for i in sel)
    lines = ["            %s { d %s; value %.17g; }" % (groups[i][0], groups[i][1], float(groups[i][2]) / tot)
             for i in sel]
    return tot, "\n".join(lines)


tot1, g1 = phaseGroups(range(0, split))
tot2, g2 = phaseGroups(range(split, 22))
share = {"air1": tot1 / (tot1 + tot2), "air2": tot2 / (tot1 + tot2)}
airs = ["air1", "air2"]


def velocityGroup(name, g):
    return """%s
{
    type            purePhaseModel;
    diameterModel   velocityGroup;
    velocityGroupCoeffs
    {
        populationBalance bubbles;
        formFactor      0.5235987756;
        sizeGroups
        (
%s
        );
    }
    residualAlpha   1e-6;
}
""" % (name, g)


def pairs(fmt):
    return "\n".join(fmt % {"a": a} for a in airs)


blend = "\n".join("        minFullyContinuousAlpha.%s 0.7;\n        minPartlyContinuousAlpha.%s %s;" % (p, p, "%s")
                  for p in airs + ["water"])
text = (H % "phaseProperties") + """
type populationBalanceMultiphaseSystem;
phases (air1 air2 water);
populationBalances (bubbles);

""" + velocityGroup("air1", g1) + velocityGroup("air2", g2) + """
water
{
    type            purePhaseModel;
    diameterModel   constant;
    constantCoeffs { d 1e-4; }
    residualAlpha   1e-6;
}
""" + popBal + """
blending
{
    default
    {
        type linear;
""" + (blend % (0.3, 0.3, 0.3)) + """
    }
    drag
    {
        type linear;
""" + (blend % (0.5, 0.5, 0.5)) + """
    }
}

surfaceTension
(
""" + pairs("    (%(a)s and water) { type constant; sigma 0.07; }") + """
    (air1 and air2) { type constant; sigma 0; }
);

interfaceCompression
(
""" + pairs("    (%(a)s and water) 0") + """
    (air1 and air2) 0
);

aspectRatio
(
""" + pairs("    (%(a)s in water) { type constant; E0 1.0; }\n    (water in %(a)s) { type constant; E0 1.0; }") + """
);

drag
(
""" + pairs("    (%(a)s in water) { type SchillerNaumann; residualRe 1e-3; swarmCorrection { type none; } }\n"
            "    (water in %(a)s) { type SchillerNaumann; residualRe 1e-3; swarmCorrection { type none; } }\n"
            "    (%(a)s and water) { type segregated; m 0.5; n 8; swarmCorrection { type none; } }") + """
);

virtualMass
(
""" + pairs("    (%(a)s in water) { type constantCoefficient; Cvm 0.5; }\n"
            "    (water in %(a)s) { type constantCoefficient; Cvm 0.5; }") + """
);

heatTransfer
(
""" + pairs("    (%(a)s in water) { type RanzMarshall; residualAlpha 1e-4; }\n"
            "    (water in %(a)s) { type RanzMarshall; residualAlpha 1e-4; }") + """
);

phaseTransfer ();
lift ();
wallLubrication ();
turbulentDispersion ();

pMin            10000;
"""
write("constant/phaseProperties", text)

# Fields: the air ones per air phase (fraction scaled by its share).
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")


def scaleAlpha(t, s):
    # Cell values at least 0.01 (exact-zero fractions make MULES::limitSum
    # divide by zero in OpenFOAM).
    def lst(m):
        return m.group(1) + num.sub(lambda x: "%.17g" % max(min(float(x.group(0)), 0.98) * s, 0.01), m.group(2)) + m.group(3)
    t = re.sub(r"(List<scalar>\s*\d+\s*\()(.*?)(\))", lst, t, flags=re.S)
    return re.sub(r"(uniform\s+)(" + num.pattern + ")", lambda m: m.group(1) + "%.17g" % (min(float(m.group(2)), 0.98) * s), t)


import os

def waterAlpha(t):
    # 1 - alpha.air1 - alpha.air2, with the same clamps.
    def cell(v):
        return 1 - sum(max(min(v, 0.98) * share[a], 0.01) for a in airs)

    def lst(m):
        return m.group(1) + num.sub(lambda x: "%.17g" % cell(float(x.group(0))), m.group(2)) + m.group(3)
    t = re.sub(r"(List<scalar>\s*\d+\s*\()(.*?)(\))", lst, t, flags=re.S)
    return re.sub(r"(uniform\s+)(" + num.pattern + ")",
                  lambda m: m.group(1) + "%.17g" % (1 - min(float(m.group(2)), 0.98)), t)


write("0/alpha.water", waterAlpha(read("0/alpha.air")).replace("alpha.air", "alpha.water").replace("phi.air",
                                                                                                    "phi.water"))
for a in airs:
    for f in ["U", "T"]:
        write(f"0/{f}.{a}", read(f"0/{f}.air").replace("air", a))
    write(f"0/alpha.{a}", scaleAlpha(read("0/alpha.air"), share[a]).replace("air", a))
    write(f"0/f.{a}.bubbles", read("0/f.air.bubbles").replace("phi.air", f"phi.{a}").replace("f.air", f"f.{a}"))
    write(f"constant/thermophysicalProperties.{a}", read("constant/thermophysicalProperties.air"))
    write(f"constant/turbulenceProperties.{a}", (H % "turbulenceProperties") + "simulationType laminar;\n")
for f in ["U.air", "T.air", "alpha.air", "alpha.air.orig", "f.air.bubbles", "alphat.air", "nut.air", "k.air",
          "epsilon.air", "km", "epsilonm", "Theta"]:
    if os.path.exists(f"{case}/0/{f}"):
        os.remove(f"{case}/0/{f}")
for f in ["thermophysicalProperties.air", "turbulenceProperties.air"]:
    os.remove(f"{case}/constant/{f}")
# Water: kEpsilon (the tutorial's mixtureKEpsilon is two-phase only).
tp = read("constant/turbulenceProperties.water")
tp2 = re.sub(r"RASModel\s+\w+;", "RASModel kEpsilon;", tp)
assert tp2 != tp
write("constant/turbulenceProperties.water", tp2)

# Schemes: the multiphase phase-fraction schemes.
fs = read("system/fvSchemes")
fs2 = re.sub(r"\n\s*div\(phi,alpha\.air\)[^\n]*", '\n    "div\\(phi,alpha.*\\)" Gauss vanLeer;', fs)
fs2 = re.sub(r"\n\s*div\(phir,alpha\.air\)[^\n]*", '\n    "div\\(phir,alpha.*,alpha.*\\)" Gauss vanLeer;', fs2)
assert fs2.count("div\\(phi,alpha.*\\)") == 1 and fs2.count("div\\(phir,alpha") == 1, fs2
write("system/fvSchemes", fs2)
print("air shares: air1 %.6g, air2 %.6g" % (share["air1"], share["air2"]))
