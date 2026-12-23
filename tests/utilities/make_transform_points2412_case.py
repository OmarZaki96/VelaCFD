#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic OpenFOAM v2412 case for transformPoints: two graded blocks
with a pulled-in corner (blockMeshDict, writePrecision 8), a time 0.5
holding moved points only, and once meshed (``fields``) the fields of time
0: U (vector, varying per cell), R (symmTensor), p (scalar).

Usage: make_transform_points2412_case.py <case>         (dictionaries)
       make_transform_points2412_case.py <case> fields  (after blockMesh)
"""
import os
import re
import sys

HEADER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
    object      %s;
}

"""

CONTROL = """application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          0.5;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""

SCHEMES = """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""

SOLUTION = "solvers {}\n"

BLOCKS = """scale 1;
vertices
(
    (0 0 0) (1 0 0) (0.8 0.9 0) (0 1 0)
    (0 0 1) (1 0 1) (1 1 1) (0 1 1)
    (2 0 0) (2 1 0) (2 0 1) (2.2 1 1.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 3 2) simpleGrading (3 1 1)
    hex (1 8 9 2 5 10 11 6) (3 3 2) simpleGrading (0.3 1 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((8 9 11 10)); }
    walls { type wall; faces ((0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9) (0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
"""


def write(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEADER % (cls, obj) + body)


def dictionaries(case):
    write(case + "/system/controlDict", "dictionary", "controlDict", CONTROL)
    write(case + "/system/fvSchemes", "dictionary", "fvSchemes", SCHEMES)
    write(case + "/system/fvSolution", "dictionary", "fvSolution", SOLUTION)
    write(case + "/system/blockMeshDict", "dictionary", "blockMeshDict", BLOCKS)


def ncells(case):
    with open(case + "/constant/polyMesh/owner") as f:
        return int(re.search(r"nCells:\s*(\d+)", f.read()).group(1))


def fields(case):
    n = ncells(case)
    u = "\n".join("(%g %g %g)" % (1 + 0.1 * i, 0.5 - 0.03 * i, 0.2 * (i % 5)) for i in range(n))
    r = "\n".join("(%g 0.1 %g 2 0.3 %g)" % (1 + 0.01 * i, -0.2 + 0.02 * i, 3 - 0.05 * i) for i in range(n))
    bnd = """boundaryField
{
    inlet { type fixedValue; value uniform %s; }
    outlet { type zeroGradient; }
    walls { type fixedValue; value uniform %s; }
}
"""
    write(case + "/0/U", "volVectorField", "U",
          "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d\n(\n%s\n);\n" % (n, u)
          + bnd % ("(1 0.2 0)", "(0 0 0)"))
    write(case + "/0/R", "volSymmTensorField", "R",
          "dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<symmTensor> %d\n(\n%s\n);\n" % (n, r)
          + bnd % ("(1 0 0 1 0 1)", "(0 0 0 0 0 0)"))
    write(case + "/0/p", "volScalarField", "p",
          "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n" + bnd % ("0", "0"))
    # Time 0.5: moved points only (read by -time 0.5 and later).
    with open(case + "/constant/polyMesh/points") as f:
        text = f.read()
    body = text[text.index("\n(") :]
    pts = re.findall(r"\(([^()]+)\)", body)
    moved = "\n".join(
        "(%s)" % " ".join("%.10g" % (float(c) * (1.1 if k == 0 else 1.0)) for k, c in enumerate(p.split()))
        for p in pts
    )
    write(case + "/0.5/polyMesh/points", "vectorField", "points", "%d\n(\n%s\n)\n" % (len(pts), moved))


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[2] == "fields":
        fields(sys.argv[1])
    elif len(sys.argv) == 2:
        dictionaries(sys.argv[1])
    else:
        sys.exit(__doc__)
