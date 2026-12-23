#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 createPatch gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate), a createPatchDict and a file `args` holding the createPatch
options, each ended by a NUL:

  zones       `patches` as a dictionary: new patches from box zone
              generators (one box per wall), a patch emptied and removed,
              an emptied `empty` patch kept (constraint type)
  existing    faces moved into an existing patch from other patches named
              by a group and a regular expression ("already exists")
  normal      a `normal` generator over a `patch` generator, -overwrite
              (the deprecation message)
  list        the older `patches` list form, -noOverwrite (written to the
              next time), -dict with a bare name

Usage: make_create_patch13_cases.py <out>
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
deltaT          0.5;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""

HEADER = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}

"""

BLOCK = HEADER % "blockMeshDict" + """vertices
(
    (0 0 0) (2 0 0) (2 1 0) (0 1 0)
    (0 0 0.5) (2 0 0.5) (2 1 0.5) (0 1 0.5)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (8 4 2) simpleGrading (1 1 1)
);

boundary
(
    left
    {
        type patch;
        faces ((0 4 7 3));
    }
    right
    {
        type patch;
        faces ((1 2 6 5));
    }
    bottom
    {
        type wall;
        inGroups (lowerWalls);
        faces ((0 1 5 4));
    }
    top
    {
        type wall;
        faces ((3 7 6 2));
    }
    front
    {
        type empty;
        faces ((0 3 2 1));
    }
    back
    {
        type symmetryPlane;
        faces ((4 5 6 7));
    }
);
"""

CASES = {
    "zones": ("createPatchDict", (), """patches
{
    inletLow
    {
        patchInfo
        {
            type patch;
        }
        constructFrom zone;
        zone
        {
            type    box;
            box     (-0.01 -0.01 -0.01) (0.01 0.5 0.51);
        }
    }
    outletAll
    {
        patchInfo
        {
            type            patch;
            inGroups        (outlets);
        }
        constructFrom zone;
        zone
        {
            type    box;
            min     (1.99 -0.01 -0.01);
            max     (2.01 1.01 0.51);
        }
    }
    sides
    {
        patchInfo
        {
            type wall;
        }
        constructFrom patches;
        patches (front);
    }
}
"""),
    "existing": ("createPatchDict", (), """patches
{
    top
    {
        constructFrom patches;
        patches (lowerWalls "l.*t");
    }
}
"""),
    "normal": ("createPatchDict", ("-overwrite",), """patches
{
    sideWalls
    {
        patchInfo
        {
            type wall;
        }
        constructFrom zone;
        zone
        {
            type    normal;
            normal  (1 0 0);
            tol     0.01;
            ends
            {
                type    patch;
                patches (left right);
            }
        }
    }
}
"""),
    "list": ("createPatchDict.alt", ("-noOverwrite", "-dict", "createPatchDict.alt"), """patches
(
    {
        name half;
        patchInfo
        {
            type patch;
        }
        constructFrom zone;
        zone
        {
            type    box;
            box     (0.9 0.99 -0.01) (2.01 1.01 0.51);
        }
    }
);
"""),
}


def main():
    out = sys.argv[1]
    for name, (dname, args, body) in CASES.items():
        d = os.path.join(out, name)
        os.makedirs(os.path.join(d, "system"), exist_ok=True)
        os.makedirs(os.path.join(d, "constant"), exist_ok=True)
        with open(os.path.join(d, "system/controlDict"), "w") as f:
            f.write(CONTROL)
        with open(os.path.join(d, "system/blockMeshDict"), "w") as f:
            f.write(BLOCK)
        with open(os.path.join(d, "system", dname), "w") as f:
            f.write(HEADER % "createPatchDict" + body)
        with open(os.path.join(d, "args"), "w") as f:
            f.write("".join(a + "\0" for a in args))


if __name__ == "__main__":
    main()
