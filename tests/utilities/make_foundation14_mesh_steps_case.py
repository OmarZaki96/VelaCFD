#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""make_foundation14_mesh_steps_case.py <dir>: a small OpenFOAM 14 case.

A 2-D wave tank (12 x 6 cells, three blocks, two of them cell zones) with
OpenFOAM 14's forms that its mesh and utility steps read:
 - waveAlpha and waveVelocity field functions for the internal fields and
   wave patches without values (constant/waveProperties: one Airy wave);
 - pressureInletOutletVelocity without a value, with and without a
   tangentialVelocity;
 - decomposeParDict with the coefficients in a `simple` sub-dictionary;
 - mirrorMeshDict with point and normal and no planeType.
"""
import os
import sys

BANNER = """/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
"""


def write(root, path, cls, obj, body):
    p = os.path.join(root, path)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    loc = os.path.dirname(path)
    with open(p, "w") as f:
        f.write(BANNER)
        f.write('FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    "%s";\n'
                '    object      %s;\n}\n\n' % (cls, loc, obj))
        f.write(body)


def main():
    root = sys.argv[1]
    write(root, "system/controlDict", "dictionary", "controlDict",
          "solver incompressibleVoF;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n"
          "deltaT 0.01;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 6;\n"
          "timePrecision 6;\n")
    # Three blocks along x: zoneA, zoneB, then cells in no zone.
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "convertToMeters 1;\n"
          "vertices\n(\n"
          "    (0 -6 0) (4 -6 0) (8 -6 0) (12 -6 0)\n"
          "    (0 3 0) (4 3 0) (8 3 0) (12 3 0)\n"
          "    (0 -6 1) (4 -6 1) (8 -6 1) (12 -6 1)\n"
          "    (0 3 1) (4 3 1) (8 3 1) (12 3 1)\n"
          ");\n"
          "blocks\n(\n"
          "    hex (0 1 5 4 8 9 13 12) zoneA (4 6 1) simpleGrading (1 1 1)\n"
          "    hex (1 2 6 5 9 10 14 13) zoneB (4 6 1) simpleGrading (1 1 1)\n"
          "    hex (2 3 7 6 10 11 15 14) (4 6 1) simpleGrading (1.5 1 1)\n"
          ");\n"
          "boundary\n(\n"
          "    left { type patch; faces ((0 8 12 4)); }\n"
          "    right { type patch; faces ((3 7 15 11)); }\n"
          "    bottom { type wall; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10)); }\n"
          "    top { type patch; faces ((4 12 13 5) (5 13 14 6)); }\n"
          "    topRight { type patch; faces ((6 14 15 7)); }\n"
          "    frontAndBack { type empty; faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13)"
          " (10 11 15 14)); }\n"
          ");\n")
    write(root, "system/decomposeParDict", "dictionary", "decomposeParDict",
          "numberOfSubdomains 2;\nmethod simple;\nsimple\n{\n    n (2 1 1);\n}\n")
    write(root, "system/mirrorMeshDict", "dictionary", "mirrorMeshDict",
          "point (12 0 0);\nnormal (1 0 0);\nplaneTolerance 1e-3;\n")
    for f in ("fvSchemes", "fvSolution"):
        write(root, "system/" + f, "dictionary", f, "")
    write(root, "constant/g", "uniformDimensionedVectorField", "g",
          "dimensions      [0 1 -2 0 0 0 0];\nvalue           (0 -9.81 0);\n")
    write(root, "constant/waveProperties", "dictionary", "waveProperties",
          "origin (0 0 0);\ndirection (1 0 0);\n"
          "waves\n(\n    Airy\n    {\n        length 20;\n        amplitude 0.7;\n        phase 0.3;\n"
          "        angle 0;\n    }\n);\nUMean (1.5 0 0);\nscale constant 1;\ncrossScale constant 1;\n")
    alpha_patches = (
        "    left { type waveAlpha; libs (\"libwaves.so\"); }\n"
        "    right { type zeroGradient; }\n"
        "    bottom { type zeroGradient; }\n"
        "    top { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        "    topRight { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"
        "    frontAndBack { type empty; }\n")
    write(root, "0/alpha.water", "volScalarField", "alpha.water",
          "dimensions [0 0 0 0 0 0 0];\n"
          "internalField\n{\n    type waveAlpha;\n    libs (\"libwaves.so\");\n}\n"
          "boundaryField\n{\n" + alpha_patches + "}\n")
    write(root, "0/U", "volVectorField", "U",
          "dimensions [0 1 -1 0 0 0 0];\n"
          "internalField\n{\n    type waveVelocity;\n    libs (\"libwaves.so\");\n}\n"
          "boundaryField\n{\n"
          "    left { type waveVelocity; libs (\"libwaves.so\"); }\n"
          "    right { type zeroGradient; }\n"
          "    bottom { type noSlip; }\n"
          "    top { type pressureInletOutletVelocity; tangentialVelocity uniform (0.5 0 0); }\n"
          "    topRight { type pressureInletOutletVelocity; }\n"
          "    frontAndBack { type empty; }\n"
          "}\n")
    write(root, "0/p_rgh", "volScalarField", "p_rgh",
          "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\n"
          "boundaryField\n{\n"
          "    left { type fixedFluxPressure; value uniform 0; }\n"
          "    right { type fixedFluxPressure; value uniform 0; }\n"
          "    bottom { type fixedFluxPressure; value uniform 0; }\n"
          "    top { type prghTotalPressure; p0 uniform 0; value uniform 0; }\n"
          "    topRight { type prghTotalPressure; p0 uniform 0; value uniform 0; }\n"
          "    frontAndBack { type empty; }\n"
          "}\n")


if __name__ == "__main__":
    main()
