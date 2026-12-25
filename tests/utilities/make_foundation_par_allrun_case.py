#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic OpenFOAM 13 (foamRun) case for the foundationParAllrun gate.

make_foundation_par_allrun_case.py <dir>: a 2-D channel (blockMesh, 8 x 3
cells) periodic in x (cyclic left/right), split in two along x so that
each processor gets processor and processorCyclic faces. Fields as the
decomposed OpenFOAM 13 tutorials have them: U only as U.orig (top
pressureInletOutletVelocity with a tangentialVelocity, bottom
outletPhaseMeanVelocity without a value), alpha.water.orig beside
alpha.water, p_rgh, p (a uniformTotalPressure table in [bar]), Ub (a
turbulentBL flowRateInletVelocity); a setFieldsDict box for setFields
-parallel.
"""
import os
import sys

HEAD = "FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    \"%s\";\n    object      %s;\n}\n\n"


def write(path, cls, loc, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEAD % (cls, loc, os.path.basename(path).replace(".orig", "")) + text)


def field(dims, internal, patches):
    s = "dimensions      %s;\n\ninternalField   %s;\n\nboundaryField\n{\n" % (dims, internal)
    for name, body in patches:
        s += "    %s\n    {\n%s    }\n" % (name, "".join("        %s;\n" % b for b in body))
    return s + "}\n"


def main(root):
    write(f"{root}/system/controlDict", "dictionary", "system",
          "application     foamRun;\nsolver          incompressibleVoF;\nstartFrom       startTime;\n"
          "startTime       0;\nstopAt          endTime;\nendTime         1;\ndeltaT          0.01;\n"
          "writeControl    timeStep;\nwriteInterval   1;\nwriteFormat     ascii;\nwritePrecision  10;\n"
          "writeCompression off;\ntimeFormat      general;\ntimePrecision   6;\nrunTimeModifiable true;\n")
    write(f"{root}/system/blockMeshDict", "dictionary", "system",
          "vertices\n(\n    (0 0 0) (8 0 0) (8 3 0) (0 3 0)\n    (0 0 1) (8 0 1) (8 3 1) (0 3 1)\n);\n\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (8 3 1) simpleGrading (1 1 1)\n);\n\n"
          "boundary\n(\n"
          "    left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }\n"
          "    right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }\n"
          "    top { type patch; faces ((3 7 6 2)); }\n"
          "    bottom { type patch; faces ((0 1 5 4)); }\n"
          "    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }\n);\n")
    write(f"{root}/system/decomposeParDict", "dictionary", "system",
          "numberOfSubdomains 2;\nmethod          simple;\nsimpleCoeffs { n (2 1 1); }\n")
    write(f"{root}/system/setFieldsDict", "dictionary", "system",
          "defaultFieldValues ( volScalarFieldValue alpha.water 0 );\n"
          "regions\n(\n    boxToCell\n    {\n        box (2.5 -1 -1) (5.5 1.5 2);\n"
          "        fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0.5 0 0) );\n"
          "    }\n);\n")
    for f in ("fvSchemes", "fvSolution"):
        write(f"{root}/system/{f}", "dictionary", "system", "")
    write(f"{root}/constant/g", "uniformDimensionedVectorField", "constant",
          "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 -9.81 0);\n")
    cyc = [("left", ["type cyclic"]), ("right", ["type cyclic"]), ("frontAndBack", ["type empty"])]
    write(f"{root}/0/U.orig", "volVectorField", "0", field(
        "[0 1 -1 0 0 0 0]", "uniform (1 0 0)",
        [("top", ["type pressureInletOutletVelocity", "tangentialVelocity uniform (2 0 0)",
                  "value uniform (1 0 0)"]),
         ("bottom", ["type outletPhaseMeanVelocity", "alpha alpha.water", "UnMean 1"])] + cyc))
    for name in ("alpha.water", "alpha.water.orig"):
        write(f"{root}/0/{name}", "volScalarField", "0", field(
            "[0 0 0 0 0 0 0]", "uniform 0",
            [("top", ["type inletOutlet", "inletValue uniform 0", "value uniform 0"]),
             ("bottom", ["type zeroGradient"])] + cyc))
    # A table in units (OpenFOAM 13 writes it in SI, without the units) and
    # a turbulentBL profile (its default exponent written).
    write(f"{root}/0/p", "volScalarField", "0", field(
        "[1 -1 -2 0 0 0 0]", "uniform 100000",
        [("top", ["type uniformTotalPressure",
                  "p0 { type table; units ([s] [bar]); values ((0 1) (1 1.5)); outOfBounds clamp; }",
                  "value uniform 100000"]),
         ("bottom", ["type zeroGradient"])] + cyc))
    write(f"{root}/0/Ub", "volVectorField", "0", field(
        "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
        [("top", ["type zeroGradient"]),
         ("bottom", ["type flowRateInletVelocity", "volumetricFlowRate 0.1", "profile turbulentBL",
                     "value uniform (0 0 0)"])] + cyc))
    write(f"{root}/0/p_rgh", "volScalarField", "0", field(
        "[1 -1 -2 0 0 0 0]", "uniform 0",
        [("top", ["type fixedValue", "value uniform 0"]), ("bottom", ["type fixedFluxPressure", "value uniform 0"])]
        + cyc))


if __name__ == "__main__":
    main(sys.argv[1])
