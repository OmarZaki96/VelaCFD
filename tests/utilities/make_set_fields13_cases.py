#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 setFields gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate), fields T and U in 0/ with fixedValue, zeroGradient, calculated,
inletOutlet and empty patches, and a setFieldsDict in OpenFOAM 13's form
(defaultValues, then zones of zone generators):

  cells     box, sphere, cylinder and select-outside box cell zones, a field missing
            from the case (warning)
  faces     face zones (zoneType face): a box through internal faces (the
            internal-face warning), a patch generator, values on fixed
            and zero-gradient patches
  optional  InfoSwitches/writeOptionalEntries (the Default lines of Time
            and of each zone generator)

Usage: make_set_fields13_cases.py <out>
"""
import os
import sys

CONTROL = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}

application     foamRun;
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
%s"""

HEADER = """FoamFile
{
    format      ascii;
    class       %s;
    location    "%s";
    object      %s;
}

"""

BLOCK = HEADER % ("dictionary", "system", "blockMeshDict") + """vertices
(
    (0 0 0) (2 0 0) (2 1 0) (0 1 0)
    (0 0 0.1) (2 0 0.1) (2 1 0.1) (0 1 0.1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (10 5 1) simpleGrading (1 2 1)
);

boundary
(
    inlet
    {
        type patch;
        faces ((0 4 7 3));
    }
    outlet
    {
        type patch;
        faces ((1 2 6 5));
    }
    walls
    {
        type wall;
        faces ((0 1 5 4) (3 7 6 2));
    }
    frontAndBack
    {
        type empty;
        faces ((0 3 2 1) (4 5 6 7));
    }
);
"""

T = HEADER % ("volScalarField", "0", "T") + """dimensions      [0 0 0 1 0 0 0];

internalField   uniform 300;

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform 310;
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform 300;
        value           uniform 300;
    }
    walls
    {
        type            zeroGradient;
    }
    frontAndBack
    {
        type            empty;
    }
}
"""

U = HEADER % ("volVectorField", "0", "U") + """dimensions      [0 1 -1 0 0 0 0];

internalField   uniform (1 0 0);

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           uniform (1 0 0);
    }
    outlet
    {
        type            calculated;
        value           uniform (1 0 0);
    }
    walls
    {
        type            noSlip;
    }
    frontAndBack
    {
        type            empty;
    }
}
"""

CELLS = """defaultValues
{
    T       290;
    U       (0.5 0 0);
}

zones
{
    hotBox
    {
        type        box;
        box         (0.3 0.1 -1) (0.9 0.6 1);
        values
        {
            T       350;
            p       1;
        }
    }
    ball
    {
        type        sphere;
        centre      (1.5 0.5 0.05);
        radius      0.3;
        values
        {
            U       (0 0.2 0);
        }
    }
    rod
    {
        type        cylinder;
        point1      (0 0.9 0);
        point2      (2 0.9 0);
        radius      0.15;
        values
        {
            T       270;
        }
    }
    outside
    {
        type        box;
        box         (0 0 -1) (1.8 0.8 1);
        select      outside;
        values
        {
            T       400;
            U       (0 0 0);
        }
    }
}
"""

FACES = """defaultValues
{
    T       295;
}

zones
{
    slab
    {
        type        box;
        zoneType    face;
        box         (-0.01 -0.01 -1) (0.81 0.31 1);
        values
        {
            T       320;
            U       (2 0 0);
        }
    }
    outletFaces
    {
        type        patch;
        patch       outlet;
        values
        {
            T       330;
        }
    }
}
"""

OPTIONAL = """zones
{
    warm
    {
        type        box;
        box         (0.5 0 -1) (1.5 0.5 1);
        values
        {
            T       305;
        }
    }
    named
    {
        type        sphere;
        name        sphereZone;
        moveUpdate  false;
        centre      (0.2 0.8 0.05);
        radius      0.25;
        values
        {
            T       280;
        }
    }
}
"""

CASES = {
    "cells": (CELLS, ""),
    "faces": (FACES, ""),
    "optional": (OPTIONAL, "\nInfoSwitches\n{\n    writeOptionalEntries 1;\n}\n"),
}


def main():
    out = sys.argv[1]
    for name, (body, extra) in CASES.items():
        d = os.path.join(out, name)
        for sub in ("system", "constant", "0"):
            os.makedirs(os.path.join(d, sub), exist_ok=True)
        files = {
            "system/controlDict": CONTROL % extra,
            "system/blockMeshDict": BLOCK,
            "system/setFieldsDict": HEADER % ("dictionary", "system", "setFieldsDict") + body,
            "0/T": T,
            "0/U": U,
        }
        for rel, text in files.items():
            with open(os.path.join(d, rel), "w") as f:
                f.write(text)


if __name__ == "__main__":
    main()
