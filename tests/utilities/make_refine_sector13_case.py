#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Case for the OpenFOAM 13 refine-in-sector gate.

A curved quarter annulus refined in steps the way OpenFOAM 13's
mesh/refineMesh/sector tutorial does: a coded function object writes the
cylindrical directions as vectorIOFields (one uniform), foamDictionary
-set ... -output makes each step's refineMeshDict from a template, and
refineMesh cuts along the fieldBased directions. The steps are in
refine_sector13_validation.sh; the argument is the first inner radius.

Usage: make_refine_sector13_case.py <out>
"""
import os
import sys

HEADER = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}

"""

CONTROL = HEADER % "controlDict" + """application     foamRun;
solver          incompressibleFluid;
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
"""

BLOCK = HEADER % "blockMeshDict" + """vertices
(
    (1 0 0) (2 0 0) (0 2 0) (0 1 0)
    (1 0 0.4) (2 0 0.4) (0 2 0.4) (0 1 0.4)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (5 7 2) simpleGrading (1.3 1 1)
);

edges
(
    arc 1 2 (1.41421356 1.41421356 0)
    arc 0 3 (0.70710678 0.70710678 0)
    arc 5 6 (1.41421356 1.41421356 0.4)
    arc 4 7 (0.70710678 0.70710678 0.4)
);

boundary
(
    inner { type wall; faces ((0 4 7 3)); }
    outer { type wall; faces ((1 2 6 5)); }
    sides { type patch; faces ((0 1 5 4) (3 7 6 2)); }
    ends { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
"""

# Radial, tangential and axial unit vectors of the cell centres.
DIRECTIONS = HEADER % "cylDirections" + """type            coded;
libs            ("libutilityFunctionObjects.so");
name            cylDirections;

codeInclude
#{
    #include "volFields.H"
#};

codeWrite
#{
    const tensor radial(1, 0, 0, 0, 1, 0, 0, 0, 0);
    const vectorField& cc = mesh().C().primitiveField();
    const vectorField r(radial & cc);
    const vectorField axial((tensor::I - radial) & cc);

    vectorIOField
    (
        IOobject("cylR", mesh().time().name(), mesh()),
        r/mag(r)
    ).write();

    vectorIOField
    (
        IOobject("cylZ", mesh().time().name(), mesh()),
        axial/mag(axial)
    ).write();

    vectorIOField
    (
        IOobject("cylT", mesh().time().name(), mesh()),
        (axial ^ r)/mag(axial ^ r)
    ).write();
#};
"""

TEMPLATE = HEADER % "refineMeshDict" + """coordinates
{
    type            fieldBased;
    directions      (cylR cylT);
}

zone
{
    type            annulus;
    point1          (0 0 -1);
    point2          (0 0 1);
    outerRadius     1.5;
    innerRadius     1;
}
"""


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    out = sys.argv[1]
    write(os.path.join(out, "system", "controlDict"), CONTROL)
    write(os.path.join(out, "system", "blockMeshDict"), BLOCK)
    write(os.path.join(out, "system", "cylDirections"), DIRECTIONS)
    write(os.path.join(out, "system", "refineMeshDict.cyl"), TEMPLATE)
    for f in ("fvSchemes", "fvSolution"):
        write(os.path.join(out, "system", f), HEADER % f)


if __name__ == "__main__":
    main()
