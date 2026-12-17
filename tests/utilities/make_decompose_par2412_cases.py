#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic decomposePar cases in OpenFOAM v2412's layout.

Two graded blocks of 10x6x3 and 4x6x3 cells (cellZones zoneA and zoneB)
with a cyclic pair left/right, walls top/bottom and patches front/back:
  "cyclic" (ASCII, writePrecision 6): hierarchical with n at the top level
           of decomposeParDict, preservePatches on the cyclics (the
           constrained, weighted split) and a refinementHistory constraint
           without a history; DebugSwitches in the controlDict; fields with
           a nonuniform internal field, freestream without a value,
           inletOutlet (empty lists on processors without the patch).
  "zones"  (binary, writePrecision 8): simple with simpleCoeffs, a
           faceZone (written here from the block structure) kept on one
           processor by preserveFaceZones, -cellDist.
  "region" (ASCII): the mesh in constant/fluid, -region fluid with
           system/fluid/decomposeParDict, hierarchical with coeffs and
           order zyx, a uniform/ directory linked into the processors.

Usage: make_decompose_par2412_cases.py <out> [x-shift of vertex 1 for a control]
"""
import math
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


def header(obj, cls="dictionary", location=None):
    loc = '    location    "%s";\n' % location if location else ""
    return BANNER + """FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
%s    object      %s;
}

""" % (cls, loc, obj)


def control(fmt, prec, debug):
    s = header("controlDict")
    if debug:
        s += "DebugSwitches\n{\n    GAMGAgglomeration   1;\n}\n\n"
    return s + """application     simpleFoam;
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


NX = (10, 4)
NY, NZ = 6, 3


def block_mesh(x1):
    return header("blockMeshDict") + """scale 1;
vertices
(
    (0 0 0) (%(x1)s 0 0) (2.5 1.5 0) (0 1.5 0)
    (0 0 0.6) (2.5 0 0.6) (2.5 1.5 0.6) (0 1.5 0.6)
    (3.4 0 0) (3.4 1.5 0) (3.4 0 0.6) (3.4 1.5 0.6)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) zoneA (10 6 3) simpleGrading (1.3 0.8 1)
    hex (1 8 9 2 5 10 11 6) zoneB (4 6 3) simpleGrading (1 0.8 1)
);
edges ();
boundary
(
    left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left; faces ((8 9 11 10)); }
    bottom { type wall; faces ((0 1 5 4) (1 8 10 5)); }
    top { type wall; faces ((3 7 6 2) (2 6 11 9)); }
    front { type patch; faces ((0 3 2 1) (1 2 9 8)); }
    back { type patch; faces ((4 5 6 7) (5 10 11 6)); }
);
""" % {"x1": x1}


def field(name, cls, internal, bfield, location="0"):
    return header(name, cls, location) + "dimensions      [0 0 0 0 0 0 0];\n\ninternalField   %s;\n\nboundaryField\n{\n%s}\n" % (
        internal, bfield)


def nonuniform_scalars(n, f):
    return "nonuniform List<scalar> %d\n(\n%s\n)" % (n, "\n".join("%.6g" % f(i) for i in range(n)))


N_CELLS = (NX[0] + NX[1]) * NY * NZ

CYCLIC_BCS = """    left { type cyclic; }
    right { type cyclic; }
"""


def fields(d, location="0"):
    os.makedirs(d, exist_ok=True)
    p = nonuniform_scalars(N_CELLS, lambda i: 0.5 + 0.25 * math.sin(0.37 * i))
    with open(os.path.join(d, "p"), "w") as f:
        f.write(field("p", "volScalarField", p, CYCLIC_BCS + """    bottom { type zeroGradient; }
    top { type fixedValue; value uniform 0; }
    front { type zeroGradient; }
    back { type zeroGradient; }
""", location))
    with open(os.path.join(d, "U"), "w") as f:
        f.write(field("U", "volVectorField", "uniform (1 0 0)", CYCLIC_BCS + """    bottom { type noSlip; }
    top { type freestream; freestreamValue uniform (2 0.5 0); }
    front { type fixedValue; value uniform (1 0 0); }
    back { type slip; }
""", location))
    with open(os.path.join(d, "T"), "w") as f:
        f.write(field("T", "volScalarField", "uniform 300", CYCLIC_BCS + """    bottom { type fixedValue; value uniform 310; }
    top { type inletOutlet; inletValue uniform 290; value uniform 300; }
    front { type zeroGradient; }
    back { type zeroGradient; }
""", location))


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def system(d, fmt, prec, debug, decomp, region=""):
    write(os.path.join(d, "system/controlDict"), control(fmt, prec, debug))
    for name in ("fvSchemes", "fvSolution"):
        write(os.path.join(d, "system", region, name), header(name) + "\n")
    write(os.path.join(d, "system", region, "decomposeParDict"), header("decomposeParDict") + decomp)
    write(os.path.join(d, "system", region, "blockMeshDict"), block_mesh(X1))


CYCLIC_DECOMP = """numberOfSubdomains 4;
method          hierarchical;
n               (2 2 1);
constraints
{
    cyclics
    {
        type            preservePatches;
        patches         (left "ri.*");
    }
    history
    {
        type            refinementHistory;
    }
    unused
    {
        type            preserveFaceZones;
        zones           (nothing);
        enabled         false;
    }
}
"""

ZONES_DECOMP = """numberOfSubdomains 3;
method          simple;
simpleCoeffs
{
    n               (3 1 1);
    delta           0.001;
}
constraints
{
    faces
    {
        type            preserveFaceZones;
        zones           (cut);
    }
}
"""

REGION_DECOMP = """numberOfSubdomains 6;
method          hierarchical;
coeffs
{
    n               (3 2 1);
    order           zyx;
}
"""


def face_zone(d, nx):
    """A faceZone file for the internal x-faces between columns 4 and 5,
    with blockMesh's face numbering of the two-block mesh (internal faces
    by owner cell, in cell order: x, then y, then z neighbours)."""
    # Cells of block 0 then block 1, each x fastest; the internal faces of
    # cell c come in increasing neighbour order. Rebuild the upper-triangular
    # face list to find the labels.
    nx0, nx1 = nx

    def cell(b, i, j, k):
        base = 0 if b == 0 else nx0 * NY * NZ
        n = nx0 if b == 0 else nx1
        return base + i + n * (j + NY * k)

    neighbours = {}
    for b, n in ((0, nx0), (1, nx1)):
        for k in range(NZ):
            for j in range(NY):
                for i in range(n):
                    c = cell(b, i, j, k)
                    nb = []
                    if i + 1 < n:
                        nb.append(cell(b, i + 1, j, k))
                    elif b == 0:
                        nb.append(cell(1, 0, j, k))
                    if j + 1 < NY:
                        nb.append(cell(b, i, j + 1, k))
                    if k + 1 < NZ:
                        nb.append(cell(b, i, j, k + 1))
                    neighbours[c] = nb
    faces = []
    for c in sorted(neighbours):
        for nb in sorted(neighbours[c]):
            faces.append((c, nb))
    labels = [f for f, (o, n) in enumerate(faces)
              if any(o == cell(0, 4, j, k) and n == cell(0, 5, j, k)
                     for j in range(NY) for k in range(NZ))]
    text = header("faceZones", "regIOobject", "constant/polyMesh") + "1\n(\ncut\n{\n    type faceZone;\n" + \
        "faceLabels      List<label> %d(%s);\nflipMap         List<bool> %d{0};\n}\n)\n" % (
            len(labels), " ".join(map(str, labels)), len(labels))
    write(os.path.join(d, "faceZones.extra"), text)


def main():
    global X1
    out = sys.argv[1]
    X1 = sys.argv[2] if len(sys.argv) > 2 else "2.5"

    d = os.path.join(out, "cyclic")
    system(d, "ascii", 6, True, CYCLIC_DECOMP)
    fields(os.path.join(d, "0"))
    write(os.path.join(d, "args"), "\n")

    d = os.path.join(out, "zones")
    system(d, "binary", 8, False, ZONES_DECOMP)
    fields(os.path.join(d, "0"))
    face_zone(d, NX)
    write(os.path.join(d, "args"), "-cellDist\n")

    d = os.path.join(out, "region")
    system(d, "ascii", 6, False, REGION_DECOMP, "fluid")
    fields(os.path.join(d, "0", "fluid"), "0/fluid")
    write(os.path.join(d, "0/fluid/uniform/time"), header("time", "dictionary", "0/fluid/uniform") + "value 0;\n")
    write(os.path.join(d, "args"), "-region fluid\n")
    write(os.path.join(d, "blockArgs"), "-region fluid\n")


if __name__ == "__main__":
    main()
