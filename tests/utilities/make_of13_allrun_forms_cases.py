#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 Allrun-forms gate.

The forms OpenFOAM 13 tutorial scripts (multiphaseEuler and others) use
around the solver, each in its own Foundation case directory:

  quiet     foamDictionary -entry ... -quiet (RunFunctions getApplication)
  split     splitMeshRegions -cellZones on a two-zone mesh: OpenFOAM 13
            overwrites by default
  splitnew  the same with -noOverwrite (meshes and fields in time 1)
  splitold  the same with the deprecated -overwrite (its warning line)
  mapint    the same with a mappedInternal wall naming its own region as
            neighbourRegion (CHT wallBoiling's inlet): OpenFOAM 13 writes
            that entry only when it names another region; then foamPostProcess
            -region left (graphCell, written to postProcessing/left/g)
  project   blockMesh projecting block faces onto a `type triSurface`
            geometry read from a gzipped OBJ (constant/geometry); the face
            is not symmetric, since a symmetric one puts sample points
            midway between two nearest surface points (a round-off tie)
  projectmm the same in millimetres with convertToMeters 1e-3 (pipeBend's
            form): OpenFOAM 13 projects in the dictionary's units and
            scales afterwards
  post      foamPostProcess with a -func written over several lines
            (patchSurface, raw, cell values) and a controlDict
            `#includeFunc removeObjects(...)` OpenFOAM 13 configuration
  coded     a codedFixedValue velocity using transform, Rz and
            Field::append, two foamRun steps
  table     a decomposed foamRun (2 processors) whose inlet velocity is a
            CSV table read with a path relative to the case

Usage: make_of13_allrun_forms_cases.py <out>
"""
import gzip
import math
import os
import re
import sys


def header(cls, loc, obj):
    return ("FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    \"%s\";\n"
            "    object      %s;\n}\n\n" % (cls, loc, obj))


def write(case, rel, cls, body):
    path = os.path.join(case, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    d, obj = os.path.split(rel)
    with open(path, "w") as f:
        f.write(header(cls, d, obj) + body)


CONTROL = """application     foamRun;
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         %(end)s;
deltaT          0.01;
writeControl    timeStep;
writeInterval   %(wi)s;
writeFormat     ascii;
writePrecision  15;
timePrecision   6;
%(extra)s
"""

CHANNEL = """convertToMeters 1;
vertices
(
    (0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 0.1) (2 0 0.1) (2 1 0.1) (0 1 0.1)
);
blocks ( hex (0 1 2 3 4 5 6 7) (16 8 1) simpleGrading (1 1.5 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
"""

ZONES = """convertToMeters 1;
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.5) (1 0 0.5) (1 1 0.5) (0 1 0.5)
    (2 0 0) (2 1 0) (2 0 0.5) (2 1 0.5)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) left (4 3 2) simpleGrading (1 1 1)
    hex (1 8 9 2 5 10 11 6) right (5 3 2) simpleGrading (1.3 1 1)
);
boundary
(
    leftWall { type wall; faces ((0 4 7 3)); }
    rightWall { type wall; faces ((8 9 11 10)); }
    sides { type patch; faces ((0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9) (0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
"""

FVSCHEMES = """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
"""

FVSOLUTION = """solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
"""


def flowCase(case, end, wi, inletU, extraControl="", extraFiles=None):
    write(case, "system/controlDict", "dictionary", CONTROL % {"end": end, "wi": wi, "extra": extraControl})
    write(case, "system/blockMeshDict", "dictionary", CHANNEL)
    write(case, "system/fvSchemes", "dictionary", FVSCHEMES)
    write(case, "system/fvSolution", "dictionary", FVSOLUTION)
    write(case, "constant/physicalProperties", "dictionary", "viscosityModel constant;\nnu 0.01;\n")
    write(case, "constant/momentumTransport", "dictionary", "simulationType laminar;\n")
    write(case, "0/U", "volVectorField",
          "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
          "    inlet\n    {\n%s\n    }\n    outlet { type zeroGradient; }\n"
          "    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n" % inletU)
    write(case, "0/p", "volScalarField",
          "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
          "    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"
          "    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n")
    for rel, (cls, body) in (extraFiles or {}).items():
        write(case, rel, cls, body)


def zonesCase(case, leftWall=None):
    write(case, "system/controlDict", "dictionary", CONTROL % {"end": 1, "wi": 1, "extra": ""})
    mesh = ZONES
    if leftWall:
        mesh = mesh.replace("leftWall { type wall;", "leftWall { " + leftWall)
    write(case, "system/blockMeshDict", "dictionary", mesh)
    write(case, "0/T", "volScalarField",
          "dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\nboundaryField\n{\n"
          "    leftWall { type fixedValue; value uniform 350; }\n    rightWall { type zeroGradient; }\n"
          "    sides { type zeroGradient; }\n}\n")


def icosphere(n):
    t = (1 + math.sqrt(5)) / 2
    v = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    v = [tuple(c / math.sqrt(sum(x * x for x in p)) for c in p) for p in v]
    f = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2),
         (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11),
         (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    for _ in range(n):
        mid = {}

        def m(a, b):
            k = (min(a, b), max(a, b))
            if k not in mid:
                p = [(x + y) / 2 for x, y in zip(v[a], v[b])]
                r = math.sqrt(sum(x * x for x in p))
                v.append(tuple(x / r for x in p))
                mid[k] = len(v) - 1
            return mid[k]

        nf = []
        for a, b, c in f:
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            nf += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        f = nf
    return v, f


def projectCase(case, mm=False):
    write(case, "system/controlDict", "dictionary", CONTROL % {"end": 1, "wi": 1, "extra": ""})
    v, f = icosphere(3)
    k = 1000.0 if mm else 1.0
    r = 1.3 * k
    os.makedirs(os.path.join(case, "constant/geometry"), exist_ok=True)
    with gzip.open(os.path.join(case, "constant/geometry/ball.obj.gz"), "wt") as g:
        for p in v:
            g.write("v %.15g %.15g %.15g\n" % tuple(r * x for x in p))
        for a, b, c in f:
            g.write("f %d %d %d\n" % (a + 1, b + 1, c + 1))
    verts = """    (-0.5 -0.5 -0.5) (0.5 -0.5 -0.5) (0.5 0.5 -0.5) (-0.5 0.5 -0.5)
    project (-0.93 -0.81 0.9) (ball) project (0.77 -0.88 0.86) (ball)
    project (0.84 0.97 0.93) (ball) project (-0.86 0.79 0.88) (ball)"""
    scaled = re.sub(r"[-+]?\d*\.\d+|[-+]?\d+(?=[ )])", lambda m: "%.15g" % (float(m.group(0)) * k), verts)
    write(case, "system/blockMeshDict", "dictionary", """convertToMeters %s;
geometry
{
    ball { type triSurface; file "ball.obj"; }
}
vertices
(
%s
);
blocks ( hex (0 1 2 3 4 5 6 7) (6 6 5) simpleGrading (1 1 1) );
edges
(
    project 4 5 (ball) project 5 6 (ball) project 6 7 (ball) project 7 4 (ball)
);
faces ( project (4 5 6 7) ball );
boundary
(
    top { type wall; faces ((4 5 6 7)); }
    rest { type patch; faces ((0 3 2 1) (0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)); }
);
""" % ("1e-3" if mm else "1", scaled))


def mergeCase(case, tgtCells=4):
    # An L of two blocks whose faces on x = 0.04 coincide for y < 0.04
    # (OpenFOAM 13 mergePatchPairs; tgtCells 5 does not coincide).
    write(case, "system/controlDict", "dictionary",
          (CONTROL % {"end": 1, "wi": 1, "extra": ""}).replace("writePrecision  15", "writePrecision  17"))
    write(case, "system/blockMeshDict", "dictionary", """convertToMeters 1;
vertices
(
    (0 0 -0.01) (0.04 0 -0.01) (0.04 0.14 -0.01) (0 0.14 -0.01)
    (0 0 0.01) (0.04 0 0.01) (0.04 0.14 0.01) (0 0.14 0.01)
    (0.04 0 -0.01) (0.5 0 -0.01) (0.5 0.04 -0.01) (0.04 0.04 -0.01)
    (0.04 0 0.01) (0.5 0 0.01) (0.5 0.04 0.01) (0.04 0.04 0.01)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (5 14 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (23 %d 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((3 7 6 2)); }
    wall1 { type wall; faces ((0 4 7 3) (1 5 4 0)); }
    merge1 { type wall; faces ((2 6 5 1)); }
    sides1 { type empty; faces ((0 3 2 1) (4 5 6 7)); }
    wall2 { type wall; faces ((11 15 14 10) (9 13 12 8)); }
    merge2 { type wall; faces ((8 12 15 11)); }
    outlet { type patch; faces ((10 14 13 9)); }
    sides2 { type empty; faces ((8 11 10 9) (12 13 14 15)); }
);
mergePatchPairs ( (merge1 merge2) );
""" % tgtCells)


def main(out):
    os.makedirs(out, exist_ok=True)
    flowCase(os.path.join(out, "quiet"), 0.02, 1, "        type fixedValue; value uniform (1 0 0);")
    for c in ("split", "splitnew", "splitold"):
        zonesCase(os.path.join(out, c))
    zonesCase(os.path.join(out, "mapint"), "type mappedInternal; neighbourRegion left; offset (0.25 0 0);")
    projectCase(os.path.join(out, "project"))
    projectCase(os.path.join(out, "projectmm"), mm=True)
    mergeCase(os.path.join(out, "merge"))
    mergeCase(os.path.join(out, "mergeoff"), tgtCells=5)
    flowCase(os.path.join(out, "post"), 0.02, 2, "        type fixedValue; value uniform (1 0 0);",
             extraControl="functions\n{\n    #includeFunc removeObjects(nonexistent)\n}\n")
    coded = """        type            codedFixedValue;
        value           uniform (1 0 0);
        name            swirlInlet;
        code
        #{
            const vectorField& Cf = patch().Cf();
            vectorField u(0);
            forAll(Cf, i)
            {
                u.append(vector(1 + Cf[i].y()*(1 - Cf[i].y()), 0, 0));
            }
            operator==(transform(Rz(0.1)&Rx(0.0), transform(Ry(0.0), u)));
        #};"""
    flowCase(os.path.join(out, "coded"), 0.02, 2, coded)
    table = """        type            uniformFixedValue;
        uniformValue
        {
            type            table;
            format          csv;
            nHeaderLine     1;
            refColumn       0;
            componentColumns (1 2 3);
            separator       ",";
            mergeSeparators no;
            file            "constant/inlet.csv";
        }"""
    flowCase(os.path.join(out, "table"), 0.03, 3, table,
             extraFiles={"system/decomposeParDict": ("dictionary",
                                                     "numberOfSubdomains 2;\nmethod simple;\n"
                                                     "simpleCoeffs { n (2 1 1); }\n")})
    with open(os.path.join(out, "table/constant/inlet.csv"), "w") as f:
        f.write("t,Ux,Uy,Uz\n0,0.2,0,0\n0.015,1.1,0.05,0\n1,1.3,0,0\n")


if __name__ == "__main__":
    main(sys.argv[1])
