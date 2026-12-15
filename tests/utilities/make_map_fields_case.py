#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write cases for the mapFieldsPar gate.

usage: make_map_fields_case.py mesh <dir> nx ny nz [x0 x1 "gx gy gz"]
       make_map_fields_case.py fields <dir> <time>

mesh: system/ of a box [x0,x1] x [0,1] x [0,0.6] (blockMesh) with patches
inlet (x-), outlet (x+), walls (y- and y+, wall), sym (z-, symmetryPlane)
and top (z+, symmetry); writePrecision 15.
fields: nonuniform T (scalar), U (vector), S (symmTensor) and R (tensor)
in <time>, smooth functions of the cell index (cell count from the mesh's
owner file), with fixedValue, inletOutlet, mixed (with a refGradient),
fixedGradient, zeroGradient, noSlip, calculated and constraint patches."""
import math
import os
import re
import sys

H = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"


def mesh(d, nx, ny, nz, x0=0.0, x1=1.0, g="1 1 1"):
    for sub in ("system", "constant", "0"):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    with open(os.path.join(d, "system/blockMeshDict"), "w") as f:
        f.write(H % ("dictionary", "blockMeshDict") + f"""
vertices ( ({x0} 0 0) ({x1} 0 0) ({x1} 1 0) ({x0} 1 0) ({x0} 0 0.6) ({x1} 0 0.6) ({x1} 1 0.6) ({x0} 1 0.6) );
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading ({g}) );
boundary (
 inlet {{ type patch; faces ((0 4 7 3)); }}
 outlet {{ type patch; faces ((1 2 6 5)); }}
 walls {{ type wall; faces ((0 1 5 4) (3 7 6 2)); }}
 sym {{ type symmetryPlane; faces ((0 3 2 1)); }}
 top {{ type symmetry; faces ((4 5 6 7)); }}
);
""")
    with open(os.path.join(d, "system/controlDict"), "w") as f:
        f.write(H % ("dictionary", "controlDict") + """
application icoFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6;
""")
    with open(os.path.join(d, "system/fvSchemes"), "w") as f:
        f.write(H % ("dictionary", "fvSchemes") + "ddtSchemes{default Euler;} gradSchemes{default Gauss linear;} "
                "divSchemes{default none;} laplacianSchemes{default Gauss linear corrected;} "
                "interpolationSchemes{default linear;} snGradSchemes{default corrected;}\n")
    with open(os.path.join(d, "system/fvSolution"), "w") as f:
        f.write(H % ("dictionary", "fvSolution") + "\n")


def lst(typ, items):
    return "nonuniform List<%s> %d(%s)" % (typ, len(items), " ".join(items))


def fields(d, t):
    owner = open(os.path.join(d, "constant/polyMesh/owner")).read()
    n = int(re.search(r"nCells:\s*(\d+)", owner).group(1))
    P = [(i / n, math.sin(0.37 * i), math.cos(0.11 * i)) for i in range(n)]
    tdir = os.path.join(d, t)
    os.makedirs(tdir, exist_ok=True)

    def write(name, cls, dims, typ, vals, boundary):
        with open(os.path.join(tdir, name), "w") as f:
            f.write(H % (cls, name) + "dimensions %s;\ninternalField %s;\nboundaryField {\n%s}\n"
                    % (dims, lst(typ, vals), boundary))

    write("T", "volScalarField", "[0 0 0 1 0 0 0]", "scalar",
          ["%.15g" % (300 + 10 * math.sin(3 * x) + 5 * y * y - 2 * z) for x, y, z in P], """\
 inlet { type fixedValue; value uniform 310; }
 outlet { type inletOutlet; inletValue uniform 295; value uniform 1; }
 walls { type mixed; refValue uniform 280; refGradient uniform 40; valueFraction uniform 0.3; value uniform 0; }
 sym { type symmetryPlane; }
 top { type symmetry; }
""")
    write("U", "volVectorField", "[0 1 -1 0 0 0 0]", "vector",
          ["(%.15g %.15g %.15g)" % (1 + x * y, math.cos(2 * y) - z, 0.3 * x * z) for x, y, z in P], """\
 inlet { type fixedValue; value uniform (2 0.5 0); }
 outlet { type zeroGradient; }
 walls { type noSlip; }
 sym { type symmetryPlane; }
 top { type symmetry; }
""")
    write("S", "volSymmTensorField", "[0 0 0 0 0 0 0]", "symmTensor",
          ["(%.15g %.15g %.15g %.15g %.15g %.15g)" % (x, y, z, x * y, y * z, 1 + x) for x, y, z in P], """\
 inlet { type calculated; value uniform (1 0 0 1 0 1); }
 outlet { type fixedGradient; gradient uniform (0 0 0 1 0 0); }
 walls { type zeroGradient; }
 sym { type symmetryPlane; }
 top { type symmetry; }
""")
    write("R", "volTensorField", "[0 0 0 0 0 0 0]", "tensor",
          ["(%.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g %.15g)" % (x, y, z, x * y, y * z, 1 + x, z * z, -x, 2 * y)
           for x, y, z in P], """\
 inlet { type fixedValue; value uniform (1 0 0 0 1 0 0 0 1); }
 outlet { type mixed; refValue uniform (1 2 3 4 5 6 7 8 9); refGradient uniform (0 0 0 0 0 0 0 0 1); valueFraction uniform 0.5; value uniform (0 0 0 0 0 0 0 0 0); }
 walls { type zeroGradient; }
 sym { type symmetryPlane; }
 top { type symmetry; }
""")


if __name__ == "__main__":
    if sys.argv[1] == "mesh":
        a = sys.argv[2:]
        mesh(a[0], int(a[1]), int(a[2]), int(a[3]), *(float(v) for v in a[4:6]), *a[6:7])
    elif sys.argv[1] == "fields":
        fields(sys.argv[2], sys.argv[3])
    else:
        sys.exit(__doc__)
