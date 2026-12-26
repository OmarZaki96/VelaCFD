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


def sweep(root):
    """A case of OpenFOAM 14 sweep faces: a quarter torus swept along its
    minor arcs (rotation fraction 1), a second one listing the major arcs
    first (fraction 0, the transposed layout) and a cube-to-ball block."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 8;\n")
    s = 0.6154797086703874  # (degrees: 35.26438968, the half angle of a cube edge seen from the centre)
    # A #calc value is kept to the last digit; #neg writes it at the stream
    # precision first (OpenFOAM 14).
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "zB #calc \"sqrt(26.0)\";\n"
          "yB #calc \"1.0 + 1.234567e-7\";\n"
          "vertices\n(\n"
          "    (2 0 0) (3 -1 0) (4 0 0) (3 1 0) (5 0 3) (5 -1 2) (5 0 1) (5 1 2)\n"
          "    (2 0 $zB) (3 #neg $yB $zB) (4 0 $zB) (3 $yB $zB) (5 0 8) (5 #neg $yB 7) (5 0 6) (5 $yB 7)\n"
          "    (8 -1 0) (8 1 0) (8 1 2) (8 -1 2) (10 -1 0) (10 1 0) (10 1 2) (10 -1 2)\n"
          ");\n"
          "blocks\n(\n"
          "    hex (0 1 2 3 4 5 6 7) (5 5 9) simpleGrading (1 1 1)\n"
          "    hex (8 9 10 11 12 13 14 15) (4 6 7) simpleGrading (1 1 1)\n"
          "    hex (16 17 18 19 20 21 22 23) (6 5 7) simpleGrading (1 1 1)\n"
          ");\n"
          "edges\n(\n"
          "    arc 0 1 90 (0 0 1)\n    arc 1 2 90 (0 0 1)\n    arc 2 3 90 (0 0 1)\n    arc 3 0 90 (0 0 1)\n"
          "    arc 4 5 90 (1 0 0)\n    arc 5 6 90 (1 0 0)\n    arc 6 7 90 (1 0 0)\n    arc 7 4 90 (1 0 0)\n"
          "    arc 0 4 90 (0 1 0)\n    arc 1 5 90 (0 1 0)\n    arc 2 6 90 (0 1 0)\n    arc 3 7 90 (0 1 0)\n"
          "    arc 8 9 90 (0 0 1)\n    arc 9 10 90 (0 0 1)\n    arc 10 11 90 (0 0 1)\n    arc 11 8 90 (0 0 1)\n"
          "    arc 12 13 90 (1 0 0)\n    arc 13 14 90 (1 0 0)\n    arc 14 15 90 (1 0 0)\n    arc 15 12 90 (1 0 0)\n"
          "    arc 8 12 90 (0 1 0)\n    arc 9 13 90 (0 1 0)\n    arc 10 14 90 (0 1 0)\n    arc 11 15 90 (0 1 0)\n"
          + "".join("    arc %d %d %.16g (%s)\n" % (a, b, 2 * s * 57.29577951308232, d) for a, b, d in (
              (16, 17, "1 0 -1"), (17, 18, "1 1 0"), (18, 19, "1 0 1"), (19, 16, "1 -1 0"),
              (20, 21, "1 0 1"), (21, 22, "1 -1 0"), (22, 23, "1 0 -1"), (23, 20, "1 1 0"),
              (16, 20, "0 -1 1"), (17, 21, "0 -1 -1"), (18, 22, "0 1 -1"), (19, 23, "0 1 1"))) +
          ");\n"
          "faces\n(\n"
          "    sweep (0 1 5 4) 1\n    sweep (1 2 6 5) 1\n    sweep (2 3 7 6) 1\n    sweep (3 0 4 7) 1\n"
          "    sweep (9 13 12 8) 0\n    sweep (10 14 13 9) 0\n    sweep (11 15 14 10) 0\n    sweep (8 12 15 11) 0\n"
          "    sweep (16 17 18 19) 0.5\n    sweep (16 17 21 20) 1\n    sweep (17 18 22 21) 1\n"
          "    sweep (18 19 23 22) 0.5\n    sweep (19 16 20 23) 1\n    sweep (20 21 22 23) 1\n"
          ");\n"
          "defaultPatch { name walls; type wall; }\n")


def surfaces(root):
    """A unit cube (10 x 10 x 10 cells) with OpenFOAM 14's surfaces field
    function: the internal field cut by a sphere, a cylinder, a box and a
    plane (later surfaces blend over earlier ones), and a patch value from
    functionalFixedValue with a cylinder that cuts the patch faces."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 15;\n")
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "vertices\n(\n    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1)\n);\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 1 1)\n);\n"
          "boundary\n(\n"
          "    left { type patch; faces ((0 4 7 3)); }\n"
          "    walls { type wall; faces ((1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n"
          ");\n")
    write(root, "system/decomposeParDict", "dictionary", "decomposeParDict",
          "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n")
    write(root, "0/a", "volScalarField", "a",
          "dimensions [];\n"
          "internalField\n{\n    type surfaces;\n    defaultValue 1;\n    surfaces\n    {\n"
          "        ball { type sphere; centre (0.43 0.52 0.48); radius 0.27; value 0; }\n"
          "        rod { type cylinder; point1 (0.1 0.13 0.2); point2 (0.9 0.8 0.75); radius 0.11; value 3; }\n"
          "        brick { type box; min (0.62 0.05 0.33); max (0.97 0.41 0.86); value 5; }\n"
          "        top { type plane; point (0 0.83 0); normal (0.1 -1 0.2); value 7; }\n"
          "    }\n}\n"
          "boundaryField\n{\n"
          "    left\n    {\n        type functionalFixedValue;\n        value\n        {\n"
          "            type surfaces;\n            defaultValue 0;\n            surfaces\n            {\n"
          "                jet { type cylinder; point1 (-0.01 0.47 0.53); point2 (0.01 0.47 0.53); radius 0.23; value 1; }\n"
          "            }\n        }\n    }\n"
          "    walls { type zeroGradient; }\n}\n")


def coded(root):
    """A box (8 x 6 x 4 cells) whose length is a #calc of a typed variable
    in degrees (OpenFOAM 14 hands the variable to the code with all of its
    digits), with OpenFOAM 14's coded field function for the internal
    field and, through functionalFixedValue, an inlet patch."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 15;\n")
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "half 30.0000001 [deg];\n"
          "L #calc \"2*sin($<scalar>half)\";\n"
          "vertices\n(\n    (0 -0.3 -0.2) ($L -0.3 -0.2) ($L 0.3 -0.2) (0 0.3 -0.2)\n"
          "    (0 -0.3 0.2) ($L -0.3 0.2) ($L 0.3 0.2) (0 0.3 0.2)\n);\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (8 6 4) simpleGrading (2 1 0.5)\n);\n"
          "boundary\n(\n"
          "    inlet { type patch; faces ((0 4 7 3)); }\n"
          "    walls { type wall; faces ((1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n"
          ");\n")
    write(root, "system/decomposeParDict", "dictionary", "decomposeParDict",
          "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n")
    write(root, "0/U", "volVectorField", "U",
          "dimensions [velocity];\n"
          "internalField\n{\n    type coded;\n\n    evaluate\n    #{\n"
          "        field = velocity(1, 0, 0) + (C ^ rate(2, 0, 0)) + (C & C)*velocity(0, 0, 0.5)/area(0.25);\n"
          "    #};\n}\n"
          "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n"
          "    inlet\n    {\n        type functionalFixedValue;\n        value\n        {\n"
          "            $internalField;\n        }\n    }\n"
          "    walls { type noSlip; }\n}\n")
    write(root, "0/T", "volScalarField", "T",
          "dimensions [temperature];\n"
          "internalField\n{\n    type coded;\n\n    evaluate\n    #{\n"
          "        field = temperature(300) + mag(C)/length(0.1)*temperature(10);\n"
          "    #};\n}\n"
          "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n"
          "    inlet\n    {\n        type functionalFixedValue;\n        value\n        {\n"
          "            $internalField;\n        }\n    }\n"
          "    walls { type zeroGradient; }\n}\n")


def zones(root):
    """A box (4 x 8 x 2 cells) periodic in y through a cyclic, with an
    OpenFOAM 14 createZonesDict whose plane zones come from #codeDict code
    in a #codeBlock (reading blockMeshDict values), a plane zone that cuts
    across the cyclic, a cellFaces zone looked up by name, and print."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 15;\n")
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "height 3.2;\nnPlanes 3;\n"
          "vertices\n(\n    (0 0 0) (1 0 0) (1 $height 0) (0 $height 0)\n"
          "    (0 0 0.5) (1 0 0.5) (1 $height 0.5) (0 $height 0.5)\n);\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (4 8 2) simpleGrading (1 1.5 1)\n);\n"
          "boundary\n(\n"
          "    bottom { type cyclic; neighbourPatch top; faces ((0 1 5 4)); }\n"
          "    top { type cyclic; neighbourPatch bottom; faces ((3 7 6 2)); }\n"
          "    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 3 2 1) (4 5 6 7)); }\n"
          ");\n")
    write(root, "system/createZonesDict", "dictionary", "createZonesDict",
          "#codeBlock\n\n"
          "planes\n{\n    type union;\n\n    #codeDict\n    {\n        code\n        #{\n"
          "            const label n = $<label>blockMeshDict!nPlanes;\n"
          "            for (label i = 0; i < n; i++)\n            {\n"
          "                const scalar y = scalar(2*i + 1)/(2*n)*$<scalar>blockMeshDict!height;\n"
          "                dict.set\n                (\n                    word(\"plane\" + name(i)),\n"
          "                    dictionary::entries\n                    (\n"
          "                        \"type\", \"plane\",\n"
          "                        \"point\", vector(0, y, 0),\n"
          "                        \"normal\", vector(0, 1, 0.1*i)\n"
          "                    )\n                );\n            }\n        #};\n    }\n}\n\n"
          "#endCodeBlock\n\n"
          "seam\n{\n    type plane;\n    point (0 0.05 0);\n    normal (0 1 0);\n}\n\n"
          "lower\n{\n    type box;\n    zoneType cell;\n    box (-1 -1 -1) (0.6 1.5 1);\n}\n\n"
          "lowerFaces\n{\n    type face;\n    cellFaces outerInternal;\n    lower;\n}\n\n"
          "print;\n")


def features(root):
    """surfaceFeatures on a folded strip of two groups (a 1 degree fold on
    the region edge between them, 40 degree folds inside each) with two fins
    on one edge (a 4-face non-manifold edge) and nonManifoldEdges no:
    OpenFOAM 14 calls a region edge flat only within 0.1 degrees (13: 0.1
    radians)."""
    import math
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwritePrecision 10;\n")
    write(root, "system/surfaceFeaturesDict", "dictionary", "surfaceFeaturesDict",
          'surfaces ("strip.obj");\nincludedAngle 150;\n'
          "subsetFeatures\n{\n    nonManifoldEdges no;\n    openEdges yes;\n}\n")
    # Fold lines at x = 1..4; the slope angle (degrees) of each panel.
    slopes = [0, 40, 42, 43, 5]
    xs, zs = [0.0], [0.0]
    for k, a in enumerate(slopes):
        xs.append(xs[-1] + math.cos(math.radians(a)))
        zs.append(zs[-1] + math.sin(math.radians(a)))
    pts = []
    for x, z in zip(xs, zs):
        pts += [(x, 0.0, z), (x, 1.0, z)]
    # Fins up and down on the panel edge x index 1 (points 2, 3).
    fin = len(pts)
    pts += [(xs[1], 0.0, zs[1] + 0.7), (xs[1], 1.0, zs[1] + 0.7), (xs[1], 0.0, zs[1] - 0.7),
            (xs[1], 1.0, zs[1] - 0.7)]
    lines = ["# strip with fins"] + ["v %.12g %.12g %.12g" % p for p in pts]
    for g, panels in (("left", range(0, 3)), ("right", range(3, 5))):
        lines.append("g " + g)
        for i in panels:
            a, b, c, d = 2 * i + 1, 2 * i + 3, 2 * i + 4, 2 * i + 2
            lines += ["f %d %d %d" % (a, b, c), "f %d %d %d" % (a, c, d)]
    lines.append("g fins")
    p2, p3 = 3, 4  # (1-based) the edge at x index 1
    lines += ["f %d %d %d" % (p2, p3, fin + 2), "f %d %d %d" % (p2, fin + 2, fin + 1),
              "f %d %d %d" % (p2, fin + 3, p3), "f %d %d %d" % (p3, fin + 3, fin + 4)]
    os.makedirs(os.path.join(root, "constant/geometry"), exist_ok=True)
    with open(os.path.join(root, "constant/geometry/strip.obj"), "w") as f:
        f.write("\n".join(lines) + "\n")


def regionRefine(root):
    """A solid region block (8 x 6 x 5 cells, binary files) refined by
    hexRef8 in OpenFOAM 14 zones (a hemisphere, a smaller one inside it
    refined again and an overlapping sphere): refineMesh -region, then
    decomposePar -region on 2 processors (hexRef8 files, refinementHistory
    and level0Edge included)."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat binary;\nwritePrecision 10;\n")
    write(root, "system/solid/blockMeshDict", "dictionary", "blockMeshDict",
          "convertToMeters 0.01;\n"
          "vertices\n(\n    (0 0 0) (4 0 0) (4 3 0) (0 3 0)\n    (0 0 2.5) (4 0 2.5) (4 3 2.5) (0 3 2.5)\n);\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (8 6 5) simpleGrading (1 1.5 1)\n);\n"
          "boundary\n(\n    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n);\n")
    write(root, "system/solid/refineMeshDict", "dictionary", "refineMeshDict",
          "hexRef8 yes;\n"
          "zones\n{\n    cap\n    {\n        type hemisphere;\n        centre (0.021 0.013 0.012);\n"
          "        radius 0.011;\n        axis (0.021 0.03 0.015);\n    }\n"
          "    inner\n    {\n        $cap;\n        radius 0.006;\n    }\n"
          "    side\n    {\n        type sphere;\n        centre (0.03 0.01 0.008);\n        radius 0.007;\n    }\n}\n")
    write(root, "system/decomposeParDict", "dictionary", "decomposeParDict",
          "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n")


def scaledPatches(root):
    """A block (4 x 4 x 2 cells) with `convertToMeters 0.01`: a mapped
    inlet with an offset, a mapped outlet with a normal distance and a
    translational cyclic pair with its separation (OpenFOAM 14 scales those
    lengths with the points)."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 12;\n")
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "convertToMeters 0.01;\n"
          "vertices\n(\n"
          "    (0 0 0) (4 0 0) (4 4 0) (0 4 0) (0 0 1) (4 0 1) (4 4 1) (0 4 1)\n);\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (4 4 2) simpleGrading (1 1 1)\n);\n"
          "boundary\n(\n"
          "    inlet { type mappedInternal; offset (1.5 0 0); faces ((0 4 7 3)); }\n"
          "    outlet { type mappedInternal; offsetMode normal; distance 0.75; faces ((1 2 6 5)); }\n"
          "    lower { type cyclic; neighbourPatch upper; transformType translational;\n"
          "        separation (0 -4 0); faces ((0 1 5 4)); }\n"
          "    upper { type cyclic; neighbourPatch lower; transformType translational;\n"
          "        separation (0 4 0); faces ((3 7 6 2)); }\n"
          "    walls { type wall; faces ((0 3 2 1) (4 5 6 7)); }\n"
          ");\n")


def precision17(root):
    """Uniform blocks (a 1 x 0.1 x 1 box in 3 x 2 blocks) written at
    writePrecision 17: OpenFOAM 14 writes mesh points at
    max(writePrecision, 15) digits, so 0.7 here is 0.69999999999999984."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 17;\n")
    xs, zs = (0, 0.4, 0.6, 1), (0, 0.8, 1)
    verts = [(x, y, z) for y in (0, 0.1) for z in zs for x in xs]

    def v(i, j, k):
        return k * 12 + j * 4 + i

    blocks = []
    for j, nz in ((0, 16), (1, 4)):
        for i, nx in ((0, 8), (1, 4), (2, 8)):
            blocks.append("hex (%d %d %d %d %d %d %d %d) (%d 1 %d) simpleGrading (1 1 1)" % (
                v(i, j, 0), v(i + 1, j, 0), v(i + 1, j, 1), v(i, j, 1),
                v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j + 1, 1), v(i, j + 1, 1), nx, nz))
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "convertToMeters 1;\nvertices\n(\n" + "".join("    (%g %g %g)\n" % p for p in verts) +
          ");\nblocks\n(\n" + "".join("    %s\n" % b for b in blocks) + ");\nboundary\n(\n);\n")


def abl(root):
    """A 2-D-ish box (6 x 4 x 8 cells, 20 m high) with OpenFOAM 14's
    atmospheric boundary layer field functions for U, k and epsilon (the
    internal field, an inlet patch of that type and a freestream outlet
    value) and an empty Lagrangian cloud whose fields have boundary conditions by pattern
    and group, decomposed on 2 processors."""
    write(root, "system/controlDict", "dictionary", "controlDict",
          "solver fluid;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n"
          "writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 15;\n")
    write(root, "system/blockMeshDict", "dictionary", "blockMeshDict",
          "vertices\n(\n    (0 0 0) (30 0 0) (30 10 0) (0 10 0)\n"
          "    (0 0 20) (30 0 20) (30 10 20) (0 10 20)\n);\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (6 4 8) simpleGrading (1 1 3)\n);\n"
          "boundary\n(\n"
          "    inletWind { type patch; faces ((0 4 7 3)); }\n"
          "    outlet { type patch; faces ((1 2 6 5)); }\n"
          "    ground { type wall; faces ((0 3 2 1)); }\n"
          "    sides { type patch; faces ((0 1 5 4) (3 7 6 2) (4 5 6 7)); }\n"
          ");\n")
    write(root, "system/decomposeParDict", "dictionary", "decomposeParDict",
          "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n")
    write(root, "constant/atmosphericBoundaryLayerProperties", "dictionary",
          "atmosphericBoundaryLayerProperties",
          "flowDir (1 0.2 0);\nzDir (0 0 1);\nUref 7;\nZref 12;\nz0 constant 0.05;\nzGround constant 0.5;\n"
          "kappa 0.4;\nCmu 0.087;\n")
    for name, cls, dims, fn, extra in [
            ("U", "volVectorField", "[velocity]", "Velocity",
             "    ground { type noSlip; }\n"
             "    outlet\n    {\n        type freestreamVelocity;\n        freestreamValue\n        {\n"
             "            $internalField;\n        }\n    }\n"
             "    sides { type slip; }\n"),
            ("k", "volScalarField", "[0 2 -2 0 0 0 0]", "TurbulentKineticEnergy",
             "    \"(outlet|sides|ground)\" { type zeroGradient; }\n"),
            ("epsilon", "volScalarField", "[0 2 -3 0 0 0 0]", "TurbulentEpsilon",
             "    \"(outlet|sides|ground)\" { type zeroGradient; }\n")]:
        write(root, "0/" + name, cls, name,
              f"dimensions {dims};\n"
              f"internalField\n{{\n    type atmosphericBoundaryLayer{fn};\n"
              "    libs (\"libatmosphericModels.so\");\n}\n"
              "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n"
              "    inletWind\n    {\n        $internalField;\n    }\n" + extra + "}\n")
    for name, cls, dims, value in [("U", "LagrangianVectorField", "[velocity]", "(0 0 0)"),
                                   ("d", "LagrangianScalarField", "[length]", "0")]:
        write(root, "0/Lagrangian/cloud/" + name, cls, name,
              f"dimensions {dims};\ninternalField uniform {value};\n"
              "boundaryField\n{\n    #includeEtc \"caseDicts/setConstraintTypes\"\n"
              "    \".*\" { type escapeVelocity; }\n    wall { type stickVelocity; }\n}\n"
              "sources\n{\n    stack\n    {\n        type uniformFixedValue;\n"
              f"        uniformValue constant {value};\n    }}\n}}\n")


if __name__ == "__main__":
    main()
