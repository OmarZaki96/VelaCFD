#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic OpenFOAM Foundation (foamRun) cases for the foundationParForms gate.

make_foundation_par_cases.py <dir> writes <dir>/ascii and <dir>/binary: a
2-D tank (blockMesh) with walls, an open top and a patch in two groups,
fields for an incompressibleVoF run (alpha.water.orig, U, p_rgh with
fixedFluxPressure and prghTotalPressure, p with a uniformTotalPressure p0
table and no value, k as a 0/uniform-free scalar),
a setFieldsDict box and a simple decomposition (2 and 3 processors).
"""
import os
import sys

HEAD = "FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    \"%s\";\n    object      %s;\n}\n\n"


def write(path, cls, loc, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEAD % (cls, loc, os.path.basename(path).replace(".orig", "")) + text)


def field(cls, dims, internal, patches):
    s = "dimensions      %s;\n\ninternalField   %s;\n\nboundaryField\n{\n" % (dims, internal)
    for name, body in patches:
        s += "    %s\n    {\n%s    }\n" % (name, "".join("        %s;\n" % b for b in body))
    return s + "}\n"


def case(root, fmt, nProcs):
    write(f"{root}/system/controlDict", "dictionary", "system",
          "application     foamRun;\nsolver          incompressibleVoF;\nstartFrom       startTime;\n"
          "startTime       0;\nstopAt          endTime;\nendTime         1;\ndeltaT          0.01;\n"
          "writeControl    adjustableRunTime;\nwriteInterval   0.5;\n"
          f"writeFormat     {fmt};\nwritePrecision  8;\nwriteCompression off;\ntimeFormat      general;\n"
          "timePrecision   6;\nrunTimeModifiable true;\n")
    write(f"{root}/system/blockMeshDict", "dictionary", "system",
          "convertToMeters 0.1;\n\nvertices\n(\n    (0 0 0) (4 0 0) (4 3 0) (0 3 0)\n"
          "    (0 0 0.2) (4 0 0.2) (4 3 0.2) (0 3 0.2)\n);\n\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (13 9 1) simpleGrading (1 1.5 1)\n);\n\n"
          "boundary\n(\n"
          "    leftWall { type wall; inGroups (walls tank); faces ((0 4 7 3)); }\n"
          "    rightWall { type wall; inGroups (walls); faces ((2 6 5 1)); }\n"
          "    lowerWall { type wall; inGroups (walls); faces ((1 5 4 0)); }\n"
          "    atmosphere { type patch; faces ((3 7 6 2)); }\n"
          "    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }\n);\n")
    write(f"{root}/system/fvSchemes", "dictionary", "system",
          "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
          "divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n"
          "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")
    write(f"{root}/system/fvSolution", "dictionary", "system", "solvers {}\nPIMPLE {}\n")
    write(f"{root}/system/setFieldsDict", "dictionary", "system",
          "defaultFieldValues\n(\n    volScalarFieldValue alpha.water 0\n);\n\n"
          "regions\n(\n    boxToCell\n    {\n        box (0 0 -1) (0.1461 0.1123 1);\n"
          "        fieldValues ( volScalarFieldValue alpha.water 1 );\n    }\n);\n")
    write(f"{root}/system/decomposeParDict", "dictionary", "system",
          f"numberOfSubdomains {nProcs};\n\nmethod          simple;\n\n"
          f"simpleCoeffs\n{{\n    n               ({nProcs} 1 1);\n}}\n")
    walls = ["leftWall", "rightWall", "lowerWall"]
    write(f"{root}/0/alpha.water.orig", "volScalarField", "0", field(
        "volScalarField", "[0 0 0 0 0 0 0]", "uniform 0",
        [(w, ["type zeroGradient"]) for w in walls] +
        [("atmosphere", ["type inletOutlet", "inletValue uniform 0", "value uniform 0"]),
         ("frontAndBack", ["type empty"])]))
    write(f"{root}/0/U", "volVectorField", "0", field(
        "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
        [(w, ["type noSlip"]) for w in walls] +
        [("atmosphere", ["type pressureInletOutletVelocity", "value uniform (0 0 0)"]),
         ("frontAndBack", ["type empty"])]))
    write(f"{root}/0/p_rgh", "volScalarField", "0", field(
        "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 100000",
        [(w, ["type fixedFluxPressure", "value uniform 100000"]) for w in walls] +
        [("atmosphere", ["type prghTotalPressure", "p0 uniform 100000"]),
         ("frontAndBack", ["type empty"])]))
    # A coded Function1 written inline (pitzDailyPulse): OpenFOAM 13 writes it
    # back as a dictionary with the type, the name and the code as read.
    write(f"{root}/0/Upulse", "volVectorField", "0", field(
        "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
        [(w, ["type noSlip"]) for w in walls] +
        [("atmosphere", ["type uniformFixedValue", "uniformValue coded", "name pulse",
                         "codeInclude\n        #{\n            #include \"mathematicalConstants.H\"\n        #}",
                         "code\n        #{\n            return vector(0.5*(1 - cos(constant::mathematical::twoPi*min(x/0.3, 1))), 0, 0);\n        #}"]),
         ("frontAndBack", ["type empty"])]))
    # uniformTotalPressure with a p0 Function1 dictionary and no value:
    # OpenFOAM 13 sets the patch to p0 at the field's time (TJunction).
    write(f"{root}/0/p", "volScalarField", "0", field(
        "volScalarField", "[1 -1 -2 0 0 0 0]", "uniform 100000",
        [(w, ["type zeroGradient"]) for w in walls] +
        [("atmosphere", ["type uniformTotalPressure",
                         "p0\n        {\n            type table;\n            values ((0 100010) (1 100040))"
                         ";\n        }\n        rho rho"]),
         ("frontAndBack", ["type empty"])]))
    write(f"{root}/0/T", "volScalarField", "0", field(
        "volScalarField", "[0 0 0 1 0 0 0]", "uniform 300.12345678901234",
        [("walls", ["type fixedValue", "value uniform 310.98765432101234"]),
         ("atmosphere", ["type inletOutlet", "inletValue uniform 300", "value uniform 300"]),
         ("frontAndBack", ["type empty"])]))
    # A point field only as .orig (DTCHullMoving's pointDisplacement.orig):
    # OpenFOAM 13 decomposes it as pointDisplacement.
    write(f"{root}/0/pointDisplacement.orig", "pointVectorField", "0", field(
        "pointVectorField", "[0 1 0 0 0 0 0]", "uniform (0 0 0)",
        [("walls", ["type fixedValue", "value uniform (0 0.001 0)"]),
         ("atmosphere", ["type calculated", "value uniform (0 0 0)"]),
         ("frontAndBack", ["type empty"])]))
    write(f"{root}/0/uniform/time", "dictionary", "0/uniform",
          "value           0;\nname            \"0\";\nindex           0;\ndeltaT          0.01;\n")
    write(f"{root}/constant/g", "uniformDimensionedVectorField", "constant",
          "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 -9.81 0);\n")


def main():
    out = sys.argv[1]
    case(os.path.join(out, "ascii"), "ascii", 2)
    case(os.path.join(out, "binary"), "binary", 3)


if __name__ == "__main__":
    main()
