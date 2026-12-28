#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Cases of check_mesh_parallel2606_validation.sh (OpenFOAM v2606 cases).

  cube <dir> [angle]  a background box with a rotated cube as an internal
                      faceZone (snappyHexMesh, explicit feature snap), four
                      processors: the zone is multiply connected across them
  multi <dir>         two cells sharing two faces (their interface split in
                      two): "multiple inbetween faces" in the upper
                      triangular check
"""
import math
import os
import sys

BANNER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2606                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
"""
EMPTY_SCHEMES = ("FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\n"
                 "ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} "
                 "snGradSchemes {}\n")


def write(c, path, text):
    os.makedirs(os.path.dirname(os.path.join(c, path)), exist_ok=True)
    with open(os.path.join(c, path), "w") as f:
        f.write(text)


def system(c, application):
    write(c, "system/controlDict", BANNER +
          "FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }\n"
          f"application {application};\nstartFrom latestTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n"
          "deltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 8;\n")
    write(c, "system/fvSchemes", EMPTY_SCHEMES)
    write(c, "system/fvSolution", "FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n")
    write(c, "system/decomposeParDict",
          "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n"
          "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n")


def cube(c, angle):
    system(c, "snappyHexMesh")
    write(c, "system/blockMeshDict", """FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((-1.5 -1.4 -1.3) (1.6 -1.4 -1.3) (1.6 1.7 -1.3) (-1.5 1.7 -1.3)
          (-1.5 -1.4 1.8) (1.6 -1.4 1.8) (1.6 1.7 1.8) (-1.5 1.7 1.8));
blocks (hex (0 1 2 3 4 5 6 7) (12 12 12) simpleGrading (1 1 1));
boundary ( outer { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
""")
    a, b = math.radians(angle), math.radians(0.7 * angle)

    def rot(p):  # about z by a, then about x by b, then shifted
        x, y, z = p
        x, y = x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a)
        y, z = y * math.cos(b) - z * math.sin(b), y * math.sin(b) + z * math.cos(b)
        return (x + 0.05, y + 0.02, z - 0.03)

    h = 0.65
    corners = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
    pts = [rot((sx * h, sy * h, sz * h)) for sx, sy, sz in corners]
    quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (0, 4, 7, 3), (1, 2, 6, 5)]
    obj = "o cube\n" + "".join("v %.12g %.12g %.12g\n" % p for p in pts)
    for q in quads:
        obj += "f %d %d %d\nf %d %d %d\n" % (q[0] + 1, q[1] + 1, q[2] + 1, q[0] + 1, q[2] + 1, q[3] + 1)
    write(c, "constant/triSurface/cube.obj", obj)
    write(c, "system/surfaceFeatureExtractDict",
          "FoamFile { version 2.0; format ascii; class dictionary; object surfaceFeatureExtractDict; }\n"
          "cube.obj { extractionMethod extractFromSurface; includedAngle 150; writeObj no; }\n")
    write(c, "system/meshQualityDict",
          "FoamFile { version 2.0; format ascii; class dictionary; object meshQualityDict; }\n"
          "maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13;\n"
          "minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001; minFaceWeight 0.05;\n"
          "minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75;\n")
    write(c, "system/snappyHexMeshDict", """FoamFile { version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }
castellatedMesh true;
snap true;
addLayers false;
geometry { cube { type triSurfaceMesh; file "cube.obj"; } }
castellatedMeshControls
{
    maxLocalCells 100000; maxGlobalCells 2000000; minRefinementCells 0; nCellsBetweenLevels 1;
    features ( { file "cube.eMesh"; level 0; } );
    refinementSurfaces { cube { level (1 1); faceZone cube; faceType internal; } }
    resolveFeatureAngle 180;
    refinementRegions {}
    locationInMesh (0.011 0.013 0.017);
    allowFreeStandingZoneFaces false;
}
snapControls
{
    nSmoothPatch 3; tolerance 1.0; nSolveIter 100; nRelaxIter 5;
    nFeatureSnapIter 10; implicitFeatureSnap false; explicitFeatureSnap true; multiRegionFeatureSnap false;
}
addLayersControls
{
    relativeSizes true; layers {} expansionRatio 1; finalLayerThickness 0.5; minThickness 0.1; nGrow 0;
    featureAngle 30; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedialAxisAngle 90; nBufferCellsNoExtrude 0;
    nLayerIter 50;
}
meshQualityControls { #include "meshQualityDict" }
mergeTolerance 1e-6;
""")


def multi(c):
    system(c, "simpleFoam")
    pts = [(0, 0, 0), (1, 0, 0), (2, 0, 0), (0, 1, 0), (1, 1, 0), (2, 1, 0), (0, 0, 1), (1, 0, 1), (2, 0, 1),
           (0, 1, 1), (1, 1, 1), (2, 1, 1), (1, 0.5, 0), (1, 0.5, 1)]
    faces = [((1, 12, 13, 7), 0), ((12, 4, 10, 13), 0),  # the interface, in two
             ((0, 6, 9, 3), 0), ((0, 1, 7, 6), 0), ((3, 9, 10, 4), 0), ((0, 3, 4, 12, 1), 0), ((6, 7, 13, 10, 9), 0),
             ((2, 5, 11, 8), 1), ((1, 2, 8, 7), 1), ((4, 10, 11, 5), 1), ((2, 1, 12, 4, 5), 1), ((7, 8, 11, 10, 13), 1)]
    note = "nPoints:14  nCells:2  nFaces:12  nInternalFaces:2"

    def header(cls, obj, with_note=False):
        n = f'    note        "{note}";\n' if with_note else ""
        return (f"FoamFile\n{{\n    version     2.0;\n    format      ascii;\n{n}    class       {cls};\n"
                f'    location    "constant/polyMesh";\n    object      {obj};\n}}\n')

    d = "constant/polyMesh/"
    write(c, d + "points", header("vectorField", "points") + f"\n{len(pts)}\n(\n" +
          "".join("(%g %g %g)\n" % p for p in pts) + ")\n")
    write(c, d + "faces", header("faceList", "faces") + f"\n{len(faces)}\n(\n" +
          "".join("%d(%s)\n" % (len(f), " ".join(map(str, f))) for f, _ in faces) + ")\n")
    write(c, d + "owner", header("labelList", "owner", True) + f"\n{len(faces)}\n(\n" +
          "".join(f"{o}\n" for _, o in faces) + ")\n")
    write(c, d + "neighbour", header("labelList", "neighbour", True) + "\n2\n(\n1\n1\n)\n")
    write(c, d + "boundary", header("polyBoundaryMesh", "boundary") +
          "\n1\n(\n    walls\n    {\n        type            wall;\n        nFaces          10;\n"
          "        startFace       2;\n    }\n)\n")


if __name__ == "__main__":
    if sys.argv[1] == "cube":
        cube(sys.argv[2], float(sys.argv[3]) if len(sys.argv) > 3 else 35.0)
    else:
        multi(sys.argv[2])
