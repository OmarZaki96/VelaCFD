#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Make the air of a reactingMultiphaseEulerFoam bubble-column case a
multi-component phase (air and H2O).

Usage: euler_species_variant.py <case-dir> <bubbleColumnEvaporating-tutorial-dir>

The case is a column case of the reactingMultiphaseEulerFoam gate (25 x 75
cells, 0.15 x 1 m). The air phase takes the gas thermophysical properties of
the reactingTwoPhaseEulerFoam bubbleColumnEvaporating tutorial (heRhoThermo,
multiComponentMixture of air and H2O, janaf/sutherland, inert air) and
becomes a multiComponentPhaseModel (Sct 0.7). The vapour mass fraction is
seeded between 0.005 and 0.035 (0.02 at the inlet), so the species equation
has convection and diffusion from the first step. The species are solved
with upwind convection to 1e-14.
"""

import math
import re
import sys

case, tut = sys.argv[1], sys.argv[2]
NX, NY = 25, 75


def read(path):
    with open(path) as f:
        return f.read()


def write(path, text):
    with open(path, "w") as f:
        f.write(text)


# Thermophysical properties: the tutorial's gas mixture.
t = read(tut + "/constant/thermophysicalProperties.gas")
t = t.replace("thermophysicalProperties.gas", "thermophysicalProperties.air")
assert "multiComponentMixture" in t and "inertSpecie air;" in t
write(case + "/constant/thermophysicalProperties.air", t)

# The phase model.
pp = read(case + "/constant/phaseProperties")
new = re.sub(r"(\nair\n\{\n\s*type\s+)purePhaseModel;", r"\1multiComponentPhaseModel;\n    Sct 0.7;", pp, count=1)
assert new != pp, "air phase not found"
write(case + "/constant/phaseProperties", new)

# Fields: seeded vapour, air the remainder.
cells = [((i + 0.5) * 0.15 / NX, (j + 0.5) / NY) for j in range(NY) for i in range(NX)]
y = [0.02 + 0.015 * math.sin(8 * yy + 25 * x) for x, yy in cells]


def field(name, vals, inlet):
    body = "\n".join("%.17g" % v for v in vals)
    return (
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class volScalarField;\n"
        '    location "0";\n    object %s;\n}\n\n'
        "dimensions [0 0 0 0 0 0 0];\n\n"
        "internalField nonuniform List<scalar>\n%d\n(\n%s\n);\n\n"
        "boundaryField\n{\n"
        "    inlet\n    {\n        type fixedValue;\n        value uniform %s;\n    }\n"
        "    outlet\n    {\n        type inletOutlet;\n        phi phi.air;\n"
        "        inletValue uniform %s;\n        value uniform %s;\n    }\n"
        "    walls\n    {\n        type zeroGradient;\n    }\n}\n" % (name, len(vals), body, inlet, inlet, inlet)
    )


write(case + "/0/H2O.air", field("H2O.air", y, "0.02"))
write(case + "/0/air.air", field("air.air", [1 - v for v in y], "0.98"))

# Solver and scheme.
fs = read(case + "/system/fvSolution")
new = re.sub(
    r"(\nsolvers\n\{\n)",
    r'\1    "Yi.*"\n    {\n        solver smoothSolver;\n        smoother symGaussSeidel;\n'
    r"        tolerance 1e-14;\n        relTol 0;\n        maxIter 5000;\n        minIter 1;\n"
    r"        residualAlpha 1e-8;\n    }\n",
    fs,
    count=1,
)
assert new != fs, "fvSolution solvers not found"
write(case + "/system/fvSolution", new)
sc = read(case + "/system/fvSchemes")
new = re.sub(r"(\ndivSchemes\n\{\n)", r'\1    "div\\(alphaRhoPhi.*,Yi\\)" Gauss upwind;\n', sc, count=1)
assert new != sc, "divSchemes not found"
write(case + "/system/fvSchemes", new)
