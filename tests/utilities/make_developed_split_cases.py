#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""make_developed_split_cases.py case|state <dir> <1912|2412|13>

case: a 4x3x2 box (blockMeshDict, controlDict, decomposeParDict for 2
processors) for OpenFOAM v1912, v2412 or 13. state (after blockMesh): a
later time 0.1 as a moving-mesh run leaves it: polyMesh/points moved,
U, T (OpenFOAM 13: with fvFieldSources), the face velocity Uf (not
oriented) and the flux phi (oriented), pointDisplacement with a
uniformFixedValue wall (value written), and for OpenFOAM 13 a cloud
(positions, d, origId and collision-record field fields), one particle at
the centroid of a tet of every third cell.
"""
import os
import re
import sys

BANNER = {"1912": "v1912", "2412": "v2412", "13": "13"}


def write(path, cls, loc, obj, text, tree):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write("/*--------------------------------*- C++ -*----------------------------------*\\\n"
                "| Version:  %s |\n\\*---------------------------------------------------------------------------*/\n"
                "FoamFile\n{\n%s    format      ascii;\n    class       %s;\n    location    \"%s\";\n"
                "    object      %s;\n}\n\n%s\n" % (BANNER[tree], "    version     2.0;\n" if tree == "1912" else "",
                                               cls, loc, obj, text))


def case(root, tree):
    app = "foamRun;\nsolver incompressibleFluid" if tree == "13" else "pimpleFoam"
    write(f"{root}/system/controlDict", "dictionary", "system", "controlDict",
          f"application {app};\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n"
          "deltaT 0.1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 17;\n"
          "timeFormat general;\ntimePrecision 6;\n", tree)
    write(f"{root}/system/blockMeshDict", "dictionary", "system", "blockMeshDict",
          "convertToMeters 1;\nvertices ((0 0 0) (1 0 0) (1 0.6 0) (0 0.6 0) (0 0 0.3) (1 0 0.3) (1 0.6 0.3) "
          "(0 0.6 0.3));\nblocks (hex (0 1 2 3 4 5 6 7) (4 3 2) simpleGrading (1 1 1));\n"
          "boundary (\n inlet { type patch; faces ((0 4 7 3)); }\n outlet { type patch; faces ((1 2 6 5)); }\n"
          " walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }\n);\n", tree)
    write(f"{root}/system/fvSchemes", "dictionary", "system", "fvSchemes",
          "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
          "divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n"
          "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n", tree)
    write(f"{root}/system/fvSolution", "dictionary", "system", "fvSolution", "solvers {}\nPIMPLE {}\n", tree)
    write(f"{root}/system/decomposeParDict", "dictionary", "system", "decomposeParDict",
          "numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n"
          "coeffs { n (2 1 1); }\n", tree)


def tokens(path):
    s = open(path).read()
    s = re.sub(r"/\*.*?\*/", " ", s, flags=re.S)
    s = re.sub(r"//[^\n]*", " ", s)
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    return s


def readPoints(path):
    s = tokens(path)
    s = s[s.index("(") + 1:s.rindex(")")]
    return [tuple(float(x) for x in m.groups())
            for m in re.finditer(r"\(\s*([^\s()]+)\s+([^\s()]+)\s+([^\s()]+)\s*\)", s)]


def readLabels(path):
    s = tokens(path)
    s = s[s.index("(") + 1:s.rindex(")")]
    return [int(x) for x in s.split()]


def readFaces(path):
    s = tokens(path)
    s = s[s.index("(") + 1:s.rindex(")")]
    return [[int(x) for x in m.group(1).split()] for m in re.finditer(r"\d+\s*\(([^)]*)\)", s)]


def g(x):
    return repr(float(x))


def state(root, tree):
    pm = f"{root}/constant/polyMesh"
    pts = readPoints(f"{pm}/points")
    owner = readLabels(f"{pm}/owner")
    faces = readFaces(f"{pm}/faces")
    nCells = max(owner) + 1
    t = "0.1"
    moved = [(x * 1.01 + 0.002 * y, y, z * 0.99) for x, y, z in pts]
    write(f"{root}/{t}/polyMesh/points", "vectorField", f"{t}/polyMesh", "points",
          "%d\n(\n%s\n)\n" % (len(moved), "\n".join("(%s %s %s)" % tuple(g(c) for c in p) for p in moved)), tree)
    U = "\n".join("(%s %s %s)" % (g(0.1 * c + 1), g(0.01 * (c % 5)), g(-0.003 * c)) for c in range(nCells))
    pf = ("    inlet\n    {\n        type            fixedValue;\n        value           uniform (1 0 0);\n    }\n"
          "    outlet\n    {\n        type            zeroGradient;\n    }\n"
          "    walls\n    {\n        type            noSlip;\n    }\n")
    write(f"{root}/{t}/U", "volVectorField", t, "U",
          "dimensions      [0 1 -1 0 0 0 0];\n\ninternalField   nonuniform List<vector> %d\n(\n%s\n)\n;\n\n"
          "boundaryField\n{\n%s}\n" % (nCells, U, pf), tree)
    T = "\n".join(g(300 + 0.5 * c) for c in range(nCells))
    src = ("\nsources\n{\n    massSource\n    {\n        type            uniformInletOutlet;\n"
           "        uniformInletValue\n        {\n            type            constant;\n"
           "            value           450;\n        }\n    }\n}\n") if tree == "13" else ""
    write(f"{root}/{t}/T", "volScalarField", t, "T",
          "dimensions      [0 0 0 1 0 0 0];\n\ninternalField   nonuniform List<scalar> %d\n(\n%s\n)\n;\n\n"
          "boundaryField\n{\n    inlet\n    {\n        type            fixedValue;\n        value           "
          "uniform 300;\n    }\n    outlet\n    {\n        type            zeroGradient;\n    }\n    walls\n"
          "    {\n        type            zeroGradient;\n    }\n}\n%s" % (nCells, T, src), tree)
    disp = "\n".join("(%s 0 %s)" % (g(p[0] * 0.01 + 0.002 * p[1]), g(-0.01 * p[2])) for p in pts)
    write(f"{root}/{t}/pointDisplacement", "pointVectorField", t, "pointDisplacement",
          "dimensions      [0 1 0 0 0 0 0];\n\ninternalField   nonuniform List<vector> %d\n(\n%s\n)\n;\n\n"
          "boundaryField\n{\n    inlet\n    {\n        type            uniformFixedValue;\n"
          "        value           uniform (0.001 0 0);\n        uniformValue    constant (0.001 0 0);\n    }\n"
          "    outlet\n    {\n        type            fixedValue;\n        value           uniform (0 0 0);\n    }\n"
          "    walls\n    {\n        type            slip;\n    }\n}\n" % (len(pts), disp), tree)
    nInternal = len(readLabels(f"{pm}/neighbour"))
    bnames = re.findall(r"\n\s*(\w+)\s*\n\s*\{\s*\n\s*type", tokens(f"{pm}/boundary"))
    def surf(cls, obj, dims, vals, zero, oriented):
        pf = "".join("    %s\n    {\n        type            calculated;\n        value           uniform %s;\n"
                     "    }\n" % (n, zero) for n in bnames)
        write(f"{root}/{t}/{obj}", cls, t, obj,
              "dimensions      %s;\n\n%sinternalField   nonuniform List<%s> %d\n(\n%s\n)\n;\n\n"
              "boundaryField\n{\n%s}\n" % (dims, "oriented        oriented;\n\n" if oriented else "",
                                            "vector" if cls == "surfaceVectorField" else "scalar", nInternal,
                                            "\n".join(vals), pf), tree)
    surf("surfaceVectorField", "Uf", "[0 1 -1 0 0 0 0]",
         ["(%s %s 0)" % (g(0.5 + 0.01 * i), g(-0.02 * (i % 7))) for i in range(nInternal)], "(0 0 0)", False)
    surf("surfaceScalarField", "phi", "[0 3 -1 0 0 0 0]",
         [g(0.001 * (i + 1) * (-1) ** i) for i in range(nInternal)], "0", True)
    write(f"{root}/{t}/uniform/time", "dictionary", f"{t}/uniform", "time",
          "value           0.1;\nname            \"0.1\";\nindex           1;\ndeltaT          0.1;\n"
          "deltaT0         0.1;\n", tree)
    if tree != "13":
        return
    # One particle per third cell, at the centroid of its first face's tet 1.
    first = {}
    for f, c in enumerate(owner):
        first.setdefault(c, f)
    rows, n = [], 0
    for c in range(0, nCells, 3):
        rows.append("(0.25 0.25 0.25 0.25) %d %d 1" % (c, first[c]))
        n += 1
    cdir = f"{root}/{t}/lagrangian/cloud"
    loc = f"{t}/lagrangian/cloud"
    write(f"{cdir}/positions", "IOPosition", loc, "positions", "%d\n(\n%s\n)\n" % (n, "\n".join(rows)), tree)
    write(f"{cdir}/d", "scalarField", loc, "d",
          "%d\n(\n%s\n)\n" % (n, "\n".join(g(1e-3 * (1 + k)) for k in range(n))), tree)
    write(f"{cdir}/origId", "labelField", loc, "origId", "%d\n(\n%s\n)\n" % (n, "\n".join(str(k) for k in range(n))),
          tree)
    write(f"{cdir}/collisionRecordsPairAccessed", "labelFieldField", loc, "collisionRecordsPairAccessed",
          "%d\n(\n%s\n)\n" % (n, "\n".join("1(1)" if k % 2 else "0()" for k in range(n))), tree)
    write(f"{cdir}/collisionRecordsPairData", "vectorFieldField", loc, "collisionRecordsPairData",
          "%d\n(\n%s\n)\n" % (n, "\n".join("1((%s 0 0))" % g(0.1 * k) if k % 2 else "0()" for k in range(n))), tree)


def main():
    what, root, tree = sys.argv[1], sys.argv[2], sys.argv[3]
    (case if what == "case" else state)(root, tree)


if __name__ == "__main__":
    main()
