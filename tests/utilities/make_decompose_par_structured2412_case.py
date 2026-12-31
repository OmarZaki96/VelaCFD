#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes the synthetic OpenFOAM v2412 case of the decomposePar
`structured` gate: a graded box (7 x 5 x 6 cells) whose layer of cells
next to the patches `base` (x = 0) and `side` (y = 0) is split by
hierarchical (2 2 1) and carried through the mesh, a 0/T with a
mappedField on base. "control" selects only `base`.

Usage: make_decompose_par_structured2412_case.py <dir> [control]"""
import os
import sys

BANNER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
"""


def header(obj, cls="dictionary"):
    return BANNER + "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n\n" % (cls, obj)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    d = sys.argv[1]
    control = len(sys.argv) > 2 and sys.argv[2] == "control"
    write(d + "/system/controlDict", header("controlDict") + """application     fireFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
""")
    write(d + "/system/fvSchemes", header("fvSchemes") + "ddtSchemes {}\ngradSchemes {}\ndivSchemes {}\nlaplacianSchemes {}\n")
    write(d + "/system/fvSolution", header("fvSolution"))
    write(d + "/system/blockMeshDict", header("blockMeshDict") + """scale 1;
vertices
(
    (0 0 0) (1.2 0 0) (1.3 0.9 0) (0 1 0)
    (0 0 0.7) (1.2 0 0.8) (1.3 0.9 0.8) (0 1 0.7)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (7 5 6) simpleGrading (1.4 0.7 1.2)
);
edges ();
boundary
(
    base { type wall; faces ((0 4 7 3)); }
    side { type wall; faces ((0 1 5 4)); }
    walls { type wall; faces ((1 2 6 5) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
""")
    patches = "(base)" if control else "(base \"si.*\")"
    write(d + "/system/decomposeParDict", header("decomposeParDict") + """numberOfSubdomains 4;

method          structured;

structuredCoeffs
{
    method      hierarchical;
    patches     %s;
    coeffs
    {
        n       (2 2 1);
    }
}

coeffs
{
    n           (4 1 1);
}
""" % patches)
    write(d + "/0/T", header("T", "volScalarField") + """dimensions      [0 0 0 1 0 0 0];

internalField   uniform 300;

boundaryField
{
    base
    {
        type            mappedField;
        sampleRegion    region0;
        sampleMode      nearestPatchFace;
        samplePatch     side;
        offset          (0 0 0);
        field           T;
        setAverage      no;
        average         0;
        value           uniform 310;
    }
    side
    {
        type            mappedField;
        sampleMode      nearestPatchFace;
        samplePatch     base;
        field           Tside;
        value           uniform 305;
    }
    walls
    {
        type            zeroGradient;
    }
}
""")


main()
