#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic makeFaMesh cases in OpenFOAM v2412's layout (system/finite-area).

A box of 6x4x2 cells whose bottom is split into the area patches "filmA"
and "filmB" (selected by a regular expression); the side patches meet the
area mesh's boundary edges:
  "plain"  (ASCII): definitions by neighbourPolyPatch, one also with a
           matching ownerPolyPatch, one with an owner that does not match
           (falls back to the neighbour match), a definition matching no
           edge (written empty), an undefined side going to a named
           defaultPatch, and an emptyPatch entry.
  "binary" (binary, writePrecision 8): -empty-patch on the command line,
           the definition in system/faMeshDefinition (selected by
           system/faMesh/faMeshDefinition existing), every side defined.

Usage: make_fa_mesh2412_cases.py <out> [x-shift of vertex 1 for a control]
"""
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


def header(obj):
    return BANNER + """FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      %s;
}

""" % obj


def control(fmt, prec):
    return header("controlDict") + """application     pimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     %s;
writePrecision  %d;
writeCompression off;
timeFormat      general;
timePrecision   6;
""" % (fmt, prec)


BLOCK = header("blockMeshDict") + """scale 1;
vertices
(
    (0 0 0) (%(x1)s 0 0) (3 2 0) (0 2 0)
    (0 0 1) (3 0 1) (3 2 1) (0 2 1)
    (3.5 0 0) (3.5 2 0) (3.5 0 1) (3.5 2 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (6 4 2) simpleGrading (1.2 1 1)
    hex (1 8 9 2 5 10 11 6) (2 4 2) simpleGrading (1.5 1 1)
);
edges ();
boundary
(
    filmA { type wall; faces ((0 3 2 1)); }
    filmB { type wall; faces ((1 2 9 8)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((8 9 11 10)); }
    front { type wall; faces ((0 1 5 4) (1 8 10 5)); }
    back { type symmetryPlane; faces ((3 7 6 2) (2 6 11 9)); }
    top { type patch; faces ((4 5 6 7) (5 10 11 6)); }
);
"""

PLAIN_DEF = header("faMeshDefinition") + """polyMeshPatches ( "film.*" );

boundary
{
    inlet
    {
        type patch;
        ownerPolyPatch filmA;
        neighbourPolyPatch inlet;
    }
    outlet
    {
        type patch;
        ownerPolyPatch filmA;       // the outlet edges are filmB's
        neighbourPolyPatch outlet;
    }
    sides
    {
        type symmetry;
        neighbourPolyPatch back;
    }
    unused
    {
        type patch;
        neighbourPolyPatch top;
    }
}

emptyPatch frontAndBack;

defaultPatch
{
    name wallEdges;
    type patch;
}
"""

BINARY_DEF = header("faMeshDefinition") + """polyMeshPatches ( filmA filmB );

boundary
{
    walls
    {
        type patch;
        neighbourPolyPatch front;
    }
    ends
    {
        type patch;
        neighbourPolyPatch inlet;
    }
    exit
    {
        type patch;
        ownerPolyPatch filmB;
        neighbourPolyPatch outlet;
    }
    back
    {
        type symmetry;
        neighbourPolyPatch back;
    }
}
"""


FA_SCHEMES = header("faSchemes") + """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""

FA_SOLUTION = header("faSolution") + """solvers {}
"""


def main():
    out = sys.argv[1]
    x1 = sys.argv[2] if len(sys.argv) > 2 else "3"
    cases = {
        "plain": (control("ascii", 6), PLAIN_DEF, "system/finite-area/faMeshDefinition", ""),
        "binary": (control("binary", 8), BINARY_DEF, "system/faMeshDefinition", "-empty-patch frontAndBack"),
    }
    for name, (ctl, defn, defPath, args) in cases.items():
        c = os.path.join(out, name)
        os.makedirs(os.path.join(c, "system", "finite-area"), exist_ok=True)
        os.makedirs(os.path.join(c, "constant"), exist_ok=True)
        with open(os.path.join(c, "system", "controlDict"), "w") as f:
            f.write(ctl)
        with open(os.path.join(c, "system", "blockMeshDict"), "w") as f:
            f.write(BLOCK % {"x1": x1})
        with open(os.path.join(c, defPath), "w") as f:
            f.write(defn)
        for d in ("system", os.path.join("system", "finite-area")):
            with open(os.path.join(c, d, "faSchemes"), "w") as f:
                f.write(FA_SCHEMES)
            with open(os.path.join(c, d, "faSolution"), "w") as f:
                f.write(FA_SOLUTION)
        if name == "binary":
            os.makedirs(os.path.join(c, "system", "faMesh"), exist_ok=True)
            with open(os.path.join(c, "system", "faMesh", "faMeshDefinition"), "w") as f:
                f.write(defn)
        with open(os.path.join(c, "args"), "w") as f:
            f.write(args)


if __name__ == "__main__":
    main()
