#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 extrudeMesh gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate), an extrudeMesh dictionary and a file `args` holding the extrudeMesh
options, each ended by a NUL:

  wedge       extrudeModel as a sub-dictionary (wedge, axisPt/axis/angle)
              from a graded, skewed patch touching the axis: the edges on
              the axis collapse, the axis faces go, the moved points come
              last; front and back become wedge patches
  plane       the older form (`extrudeModel plane;` with thickness at the
              top level) from -dict with a bare name, flipNormals true;
              front and back become empty patches
  mesh        constructFrom mesh: linearNormal sub-dictionary with
              nLayers 3 and expansionRatio 1.5 on an outlet patch, no
              edge collapsing (mergeTol 0), cellSet addedCells
  direction   linearDirection sub-dictionary (2 layers) on two source
              patches, sourceCase "."
  path        constructFrom mesh with the path model (12 graded layers)
              along a gzipped OBJ polyline (a comment, an unused vertex):
              the outlet patch first moves onto the path's start plane

Usage: make_extrude_mesh13_cases.py <out> [wedge angle] [path shift]
"""
import gzip
import math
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
writePrecision  %d;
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

# A 2 x 2 block box, the top-right vertex pulled out, graded; patches
# front (z = 0), back (z = h), axis (y = 0), top, inlet (x = 0), outlet.
BLOCK = HEADER % "blockMeshDict" + """vertices
(
    (0 0 0) (0.6 0 0) (1 0 0)
    (0 0.25 0) (0.55 0.27 0) (1 0.24 0)
    (0 0.5 0) (0.62 0.5 0) (1.05 0.53 0)
    (0 0 %(h)s) (0.6 0 %(h)s) (1 0 %(h)s)
    (0 0.25 %(h)s) (0.55 0.27 %(h)s) (1 0.24 %(h)s)
    (0 0.5 %(h)s) (0.62 0.5 %(h)s) (1.05 0.53 %(h)s)
);

blocks
(
    hex (0 1 4 3 9 10 13 12) (4 3 %(nz)s) simpleGrading (1.5 0.7 1)
    hex (1 2 5 4 10 11 14 13) (3 3 %(nz)s) simpleGrading (1 0.7 1)
    hex (3 4 7 6 12 13 16 15) (4 2 %(nz)s) simpleGrading (1.5 1.3 1)
    hex (4 5 8 7 13 14 17 16) (3 2 %(nz)s) simpleGrading (1 1.3 1)
);

boundary
(
    front { type patch; faces ((0 3 4 1) (1 4 5 2) (3 6 7 4) (4 7 8 5)); }
    back { type patch; faces ((9 10 13 12) (10 11 14 13) (12 13 16 15) (13 14 17 16)); }
    axis { type patch; faces ((0 1 10 9) (1 2 11 10)); }
    top { type wall; faces ((6 15 16 7) (7 16 17 8)); }
    inlet { type patch; inGroups (ends); faces ((0 9 12 3) (3 12 15 6)); }
    outlet { type patch; inGroups (ends); faces ((2 5 14 11) (5 8 17 14)); }
);
"""

EXTRUDE = {
    "wedge": ("extrudeMeshDict", """constructFrom patch;
sourceCase "$FOAM_CASE";
sourcePatches (front);
exposedPatchName back;

extrudeModel
{
    type            wedge;
    axisPt          (0 0 0);
    axis            (1 0 0);
    angle           %(angle)s;
}

flipNormals false;
mergeFaces false;
""", []),
    "plane": ("extrudeMeshDict.plane", """constructFrom patch;
sourceCase "$FOAM_CASE";
sourcePatches (back);
exposedPatchName front;

extrudeModel    plane;
thickness       0.3;

flipNormals true;
mergeFaces false;
""", ["-dict", "extrudeMeshDict.plane"]),
    "mesh": ("extrudeMeshDict", """constructFrom mesh;
sourceCase "$FOAM_CASE";
sourcePatches (outlet);

extrudeModel
{
    type            linearNormal;
    nLayers         3;
    expansionRatio  1.5;
    thickness       0.4;
}

flipNormals false;
mergeFaces false;
mergeTol 0;
""", []),
    "direction": ("extrudeMeshDict", """constructFrom patch;
sourceCase ".";
sourcePatches (front);
exposedPatchName back;

extrudeModel
{
    type            linearDirection;
    nLayers         2;
    expansionRatio  1;
    direction       (0.2 0.1 -1);
    thickness       0.25;
}

flipNormals false;
mergeFaces false;
""", []),
    "path": ("extrudeMeshDict", """constructFrom mesh;
sourceCase "$FOAM_CASE";
sourcePatches (outlet);

extrudeModel
{
    type            path;
    nLayers         12;
    expansionRatio  1.2;
    path            "constant/geometry/curve.obj";
}

flipNormals false;
mergeFaces false;
""", []),
}


def curve(shift):
    """A bending, rising polyline from the outlet, as OBJ text."""
    lines = ["# path for the extrusion", "v 9 9 9"]
    n = 14
    for i in range(n):
        a = 0.35 * i
        x = 1.02 + 0.6 * math.sin(a)
        y = 0.26 + 0.6 * (1 - math.cos(a)) + 0.03 * i * i / n
        z = 0.05 + 0.04 * i + (shift if i == 4 else 0.0)
        lines.append("v %.9g %.9g %.9g" % (x, y, z))
    lines.append("l " + " ".join(str(i + 2) for i in range(n)))
    return "\n".join(lines) + "\n"


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    out = sys.argv[1]
    angle = sys.argv[2] if len(sys.argv) > 2 else "5"
    shift = float(sys.argv[3]) if len(sys.argv) > 3 else 0.0
    for name, (dictName, body, args) in EXTRUDE.items():
        d = os.path.join(out, name)
        h = "0.1"
        nz = 2 if name in ("mesh", "path") else 1
        write(os.path.join(d, "system", "controlDict"), CONTROL % (8 if name == "wedge" else 7))
        write(os.path.join(d, "system", "blockMeshDict"), BLOCK % {"h": h, "nz": nz})
        write(os.path.join(d, "system", dictName), HEADER % "extrudeMeshDict" + body % {"angle": angle})
        for f in ("fvSchemes", "fvSolution"):
            write(os.path.join(d, "system", f), HEADER % f)
        if name == "path":
            os.makedirs(os.path.join(d, "constant", "geometry"), exist_ok=True)
            with gzip.GzipFile(os.path.join(d, "constant", "geometry", "curve.obj.gz"), "wb", mtime=0) as g:
                g.write(curve(shift).encode())
        with open(os.path.join(d, "args"), "w") as f:
            f.write("".join(a + "\0" for a in args))


if __name__ == "__main__":
    main()
