#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes a small OpenFOAM 14 thermal bending case: a heated plate
(solidDisplacement, thermal stress) on a cooled solid block, coupled through
coupledTemperature with an `h` layer. Usage: make_case.py <dir> gap|layers [kappa]"""
import os, sys

d, mode = sys.argv[1], sys.argv[2]
kap = sys.argv[3] if len(sys.argv) > 3 else "0.02"
BANNER = (
    "/*--------------------------------*- C++ -*----------------------------------*\\\n"
    "  =========                 |\n"
    "  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n"
    "   \\\\    /   O peration     | Website:  https://openfoam.org\n"
    "    \\\\  /    A nd           | Version:  14\n"
    "     \\\\/     M anipulation  |\n"
    "\\*---------------------------------------------------------------------------*/\n")
H = BANNER + "FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n\n"


def w(path, cls, obj, body):
    p = os.path.join(d, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, "w") as f:
        f.write(H % (cls, obj) + body)


def uni(name, v):
    return "%s\n{\n    type uniform;\n    value %s;\n}\n" % (name, v)


w("system/controlDict", "dictionary", "controlDict",
  "regionSolvers\n{\n    block solid;\n    plate solidDisplacement;\n}\n\n"
  "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 6;\ndeltaT 1;\n"
  "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 16;\n"
  "timeFormat general;\ntimePrecision 6;\n")
w("system/fvSolution", "dictionary", "fvSolution", "PIMPLE\n{\n    nOuterCorrectors 1;\n}\n")
pcg = "    {\n        solver PCG;\n        preconditioner DIC;\n        tolerance 1e-15;\n        relTol 0;\n        maxIter 5000;\n    }\n"
for r in ("plate", "block"):
    sol = "solvers\n{\n    e\n" + pcg + ("    D\n" + pcg if r == "plate" else "") + "}\n\n"
    pim = "PIMPLE\n{\n" + ("    compactNormalStress no;\n    nCorrectors 2;\n    D 1e-9;\n" if r == "plate" else "") + "}\n"
    w("system/%s/fvSolution" % r, "dictionary", "fvSolution", sol + pim)
    sch = ("d2dt2Schemes { default steadyState; }\n" if r == "plate" else "") + \
        "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n" \
        "divSchemes { default %s; }\nlaplacianSchemes { default Gauss linear corrected; }\n" \
        "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n" % (
            "Gauss linear" if r == "plate" else "none")
    w("system/%s/fvSchemes" % r, "dictionary", "fvSchemes", sch)

# Plate: 80 x 4 mm, three blocks along x (clamped strips at both ends).
w("system/plate/blockMeshDict", "dictionary", "blockMeshDict", """convertToMeters 0.001;
vertices
(
    (0 0 0) (8 0 0) (72 0 0) (80 0 0)
    (0 4 0) (8 4 0) (72 4 0) (80 4 0)
    (0 0 1) (8 0 1) (72 0 1) (80 0 1)
    (0 4 1) (8 4 1) (72 4 1) (80 4 1)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (3 4 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) (20 4 1) simpleGrading (1 1.3 1)
    hex (2 3 7 6 10 11 15 14) (3 4 1) simpleGrading (1 1 1)
);
defaultPatch { type empty; }
boundary
(
    top { type patch; faces ((4 12 13 5) (5 13 14 6) (6 14 15 7)); }
    contact { type mappedWall; neighbourRegion block; neighbourPatch contact; faces ((1 2 10 9)); }
    clamp { type mappedWall; neighbourRegion block; neighbourPatch clamp; faces ((0 1 9 8) (2 3 11 10)); }
    sides { type patch; faces ((0 8 12 4) (3 7 15 11)); }
);
""")
# Block: 80 x 6 mm below the plate, coarser along x.
w("system/block/blockMeshDict", "dictionary", "blockMeshDict", """convertToMeters 0.001;
vertices
(
    (0 -6 0) (8 -6 0) (72 -6 0) (80 -6 0)
    (0 0 0) (8 0 0) (72 0 0) (80 0 0)
    (0 -6 1) (8 -6 1) (72 -6 1) (80 -6 1)
    (0 0 1) (8 0 1) (72 0 1) (80 0 1)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (2 3 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) (14 3 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) (2 3 1) simpleGrading (1 1 1)
);
defaultPatch { type empty; }
boundary
(
    base { type patch; faces ((0 8 9 1) (1 9 10 2) (2 10 11 3)); }
    contact { type mappedWall; neighbourRegion plate; neighbourPatch contact; faces ((5 13 14 6)); }
    clamp { type mappedWall; neighbourRegion plate; neighbourPatch clamp; faces ((4 5 13 12) (6 7 15 14)); }
    sides { type patch; faces ((0 4 12 8) (3 11 15 7)); }
);
""")
w("constant/plate/physicalProperties", "dictionary", "physicalProperties",
  uni("rho", 7800) + uni("nu", 0.3) + uni("E", 1.9e11) + uni("Cv", 450) + uni("kappa", 45) +
  uni("alphav", 1.2e-5) + "planeStress yes;\nthermalStress yes;\n")
w("constant/block/physicalProperties", "dictionary", "physicalProperties",
  "thermoType constSolidThermo;\n" + uni("rho", 2700) + uni("Cv", 900) + uni("kappa", 200))
w("constant/plate/fvModels", "dictionary", "fvModels",
  "heater\n{\n    type heatSource;\n    cellZone all;\n    q 4e5;\n}\n")

gapH = "        h\n        {\n            type displacementGapHeatTransferCoefficient;\n            kappa %s;\n        }\n" % kap
layH = "        h\n        {\n            type wallLayersHeatTransferCoefficient;\n            thicknessLayers (2e-5 1e-5);\n            kappaLayers (%s 0.5);\n        }\n" % kap
plateH = gapH if mode == "gap" else ""
blockH = layH if mode == "layers" else ""
trac = "        type tractionDisplacement;\n        traction uniform (0 0 0);\n        pressure uniform 0;\n        value uniform (0 0 0);\n"
w("0/plate/D", "volVectorField", "D", "dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
  "    top\n    {\n" + trac + "    }\n    contact\n    {\n" + trac + "    }\n    sides\n    {\n" + trac + "    }\n"
  "    clamp\n    {\n        type fixedValue;\n        value uniform (0 0 0);\n    }\n"
  "    defaultFaces { type empty; }\n}\n")
w("0/plate/T", "volScalarField", "T", "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 310;\nboundaryField\n{\n"
  "    top { type zeroGradient; }\n    sides { type zeroGradient; }\n"
  "    contact\n    {\n        type coupledTemperature;\n" + plateH + "        value uniform 310;\n    }\n"
  "    clamp\n    {\n        type coupledTemperature;\n        value uniform 310;\n    }\n"
  "    defaultFaces { type empty; }\n}\n")
w("0/block/T", "volScalarField", "T", "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\nboundaryField\n{\n"
  "    base { type fixedValue; value uniform 295; }\n    sides { type zeroGradient; }\n"
  "    contact\n    {\n        type coupledTemperature;\n" + blockH + "        value uniform 300;\n    }\n"
  "    clamp\n    {\n        type coupledTemperature;\n        value uniform 300;\n    }\n"
  "    defaultFaces { type empty; }\n}\n")
