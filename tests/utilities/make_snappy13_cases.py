#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic OpenFOAM 13 snappyHexMesh cases for the snappyHexMesh13 gate.

make_snappy13_cases.py <dir> [control] writes, castellation only (addLayers
off):

  surface  a gzipped two-region ASCII STL body (a tilted hexagonal
           bipyramid, type triSurface in constant/geometry), an edgeMesh
           feature file, refinementRegions sphere (inside, level 2) and box
           (outside, level 1), insidePoint, writeFlags scalarLevels, the
           defaults from #includeEtc snappyHexMeshDict.cfg and
           meshQualityDict;
  analytic a sphere, a cylinder and a collection of two scaled boxes
           (coordinateSystem cartesian), insidePoints with two points, no
           refinementRegions.

the span case (insideSpan and outsideSpan regions with closeness fields),
and snapped: surfaceSnap (explicit multi-region feature snapping),
surfaceImplicit (implicit feature snapping, the snappyHexMeshDict.cfg
default, with near-surface gap detection), analyticSnap and minVolScaled
(analyticSnap with minVol 1e-4).

With "control" the surface case's sphere wants level 3.
"""
import gzip
import math
import os
import sys

BANNER = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "  =========                 |\n"
          "  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n"
          "   \\\\    /   O peration     | Website:  https://openfoam.org\n"
          "    \\\\  /    A nd           | Version:  13\n"
          "     \\\\/     M anipulation  |\n"
          "\\*---------------------------------------------------------------------------*/\n")
HEAD = BANNER + "FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    \"%s\";\n    object      %s;\n}\n\n"


def write(path, text, cls="dictionary", loc="system"):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEAD % (cls, loc, os.path.basename(path)) + text)


def common(root, lo, hi, n, ends="patch"):
    write(f"{root}/system/controlDict",
          "application     foamRun;\n\nsolver          fluid;\n\nstartFrom       startTime;\n\nstartTime       0;\n\n"
          "stopAt          endTime;\n\nendTime         1;\n\ndeltaT          1;\n\nwriteControl    timeStep;\n\n"
          "writeInterval   1;\n\nwriteFormat     ascii;\n\nwritePrecision  6;\n\nwriteCompression off;\n\n"
          "timeFormat      general;\n\ntimePrecision   6;\n")
    write(f"{root}/system/fvSchemes", "")
    write(f"{root}/system/fvSolution", "")
    write(f"{root}/system/meshQualityDict", "#includeEtc \"caseDicts/mesh/generation/meshQualityDict\"\n")
    v = [(lo[0], lo[1], lo[2]), (hi[0], lo[1], lo[2]), (hi[0], hi[1], lo[2]), (lo[0], hi[1], lo[2]),
         (lo[0], lo[1], hi[2]), (hi[0], lo[1], hi[2]), (hi[0], hi[1], hi[2]), (lo[0], hi[1], hi[2])]
    write(f"{root}/system/blockMeshDict",
          "vertices\n(\n" + "".join("    (%g %g %g)\n" % p for p in v) + ");\n\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1)\n);\n\n" % n +
          "boundary\n(\n    walls\n    {\n        type wall;\n        faces\n        (\n"
          "            (0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2)\n        );\n    }\n"
          "    ends\n    {\n        type %s;\n        faces ((0 3 2 1) (4 5 6 7));\n    }\n);\n" % ends)


def rot(p):
    # Tilt about x by 0.3 rad and about z by 0.2 rad.
    x, y, z = p
    c, s = math.cos(0.3), math.sin(0.3)
    y, z = c * y - s * z, s * y + c * z
    c, s = math.cos(0.2), math.sin(0.2)
    x, y = c * x - s * y, s * x + c * y
    return (x + 0.05, y - 0.03, z + 0.02)


def bipyramid():
    ring = [rot((0.45 * math.cos(k * math.pi / 3), 0.45 * math.sin(k * math.pi / 3), 0)) for k in range(6)]
    top, bot = rot((0, 0, 0.5)), rot((0, 0, -0.4))
    upper = [(top, ring[k], ring[(k + 1) % 6]) for k in range(6)]
    lower = [(bot, ring[(k + 1) % 6], ring[k]) for k in range(6)]
    # Split every facet in four so each region has more triangles.
    def split(tris):
        out = []
        for a, b, c in tris:
            m = lambda p, q: tuple(0.5 * (p[i] + q[i]) for i in range(3))
            ab, bc, ca = m(a, b), m(b, c), m(c, a)
            out += [(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)]
        return out
    return split(upper), split(lower), ring, top, bot


def stl(solids, fmt="%.9g"):
    s = ""
    for name, tris in solids:
        s += "solid %s\n" % name
        for a, b, c in tris:
            u = [b[i] - a[i] for i in range(3)]
            w = [c[i] - a[i] for i in range(3)]
            n = (u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0])
            m = math.sqrt(sum(x * x for x in n)) or 1
            s += "  facet normal %.9g %.9g %.9g\n    outer loop\n" % tuple(x / m for x in n)
            for p in (a, b, c):
                s += "      vertex " + " ".join(fmt % x for x in p) + "\n"
            s += "    endloop\n  endfacet\n"
        s += "endsolid %s\n" % name
    return s


def surface_case(root, control, snap=False, layers=False, ends="patch", distance=False):
    common(root, (-1, -0.9, -0.8), (1.2, 1, 0.9), (11, 10, 9), ends)
    upper, lower, ring, top, bot = bipyramid()
    os.makedirs(f"{root}/constant/geometry", exist_ok=True)
    with gzip.open(f"{root}/constant/geometry/body.stl.gz", "wt") as f:
        f.write(stl([("cap", upper), ("base", lower)]))
    pts = ring + [top]
    edges = [(k, (k + 1) % 6) for k in range(6)] + [(6, k) for k in range(6)]
    write(f"{root}/constant/geometry/body.eMesh",
          "%d\n(\n" % len(pts) + "".join("(%.9g %.9g %.9g)\n" % p for p in pts) + ")\n\n"
          "%d\n(\n" % len(edges) + "".join("(%d %d)\n" % e for e in edges) + ")\n",
          cls="featureEdgeMesh", loc="constant/geometry")
    level = 3 if control else 2
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh true;\nsnap            %s;\naddLayers       %s;\n\n"
          % ("true" if snap else "false", "true" if layers else "false") +
          "geometry\n{\n    body\n    {\n        type triSurface;\n        file \"body.stl\";\n    }\n"
          "    ball\n    {\n        type sphere;\n        centre (0.3 0.2 0.1);\n        radius 0.35;\n    }\n"
          "    far\n    {\n        type box;\n        min (-0.6 -0.6 -0.6);\n        max (0.8 0.7 0.7);\n    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n\n"
          "    features\n    (\n        {\n            file \"body.eMesh\";\n            level 1;\n        }\n    );\n\n"
          "    refinementSurfaces\n    {\n        body\n        {\n            level (1 1);\n"
          "            regions\n            {\n                cap\n                {\n"
          "                    level (2 2);\n                }\n            }\n        }\n    }\n\n"
          "    resolveFeatureAngle 30;\n\n" +
          ("    refinementRegions\n    {\n        ball\n        {\n            mode distance;\n"
           "            levels ((0.08 3) (0.25 2));\n        }\n        far\n        {\n            mode outside;\n"
           "            level 1;\n        }\n    }\n\n" if distance else
           "    refinementRegions\n    {\n        ball\n        {\n            mode inside;\n"
           "            level %d;\n        }\n        far\n        {\n            mode outside;\n"
           "            level 1;\n        }\n    }\n\n" % level) +
          "    insidePoint (-0.71 -0.62 -0.53);\n}\n\n"
          "snapControls\n{\n%s}\n\naddLayersControls\n{\n    layers\n    {\n%s    }\n\n"
          % ("    nSolveIter 30;\n    nFeatureSnapIter 5;\n" + ("    explicitFeatureSnap true;\n"
             "    multiRegionFeatureSnap true;\n    implicitFeatureSnap false;\n" if snap == "explicit" else "")
             if snap else "",
             "        body_cap\n        {\n            nSurfaceLayers 2;\n        }\n"
             "        body_base\n        {\n            nSurfaceLayers 3;\n        }\n" if layers else "") +
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "writeFlags\n(\n    scalarLevels\n%s);\n\nmergeTolerance 1e-6;\n"
          % ("    layerSets\n    layerFields\n" if layers else ""))


def analytic_case(root, snap=False, layers=False):
    common(root, (-2, -2, 0), (8, 8, 5), (10, 10, 5))
    write(f"{root}/system/snappyHexMeshDict",
          "castellatedMesh true;\nsnap            %s;\naddLayers       %s;\n\n"
          % ("true" if snap else "false", "true" if layers else "false") +
          "geometry\n{\n    dome\n    {\n        type sphere;\n        centre (3 3 0);\n        radius 4;\n    }\n"
          "    pillar\n    {\n        type cylinder;\n        point1 (6 1 0);\n        point2 (6 1 3);\n"
          "        radius 0.6;\n    }\n"
          "    crate\n    {\n        type box;\n        min (0 0 0);\n        max (1 1 1);\n    }\n"
          "    pair\n    {\n        type collection;\n        mergeSubRegions true;\n"
          + "".join("        %s\n        {\n            surface crate;\n            scale (1.0 1.0 1.6);\n"
                    "            transform\n            {\n                coordinateSystem\n                {\n"
                    "                    type    cartesian;\n                    origin  (%s);\n"
                    "                    coordinateRotation\n                    {\n"
                    "                        type    axesRotation;\n                        e1      (1 0 0);\n"
                    "                        e3      (0 0 1);\n                    }\n                }\n"
                    "            }\n        }\n" % (n, o) for n, o in (("left", "2.1 2.2 0"), ("right", "3.4 3.1 0")))
          + "    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 2;\n\n    features\n    (\n    );\n\n"
          "    refinementSurfaces\n    {\n        dome\n        {\n            level (1 1);\n        }\n"
          "        pillar\n        {\n            level (1 2);\n            patchInfo\n            {\n"
          "                type patch;\n            }\n        }\n        pair\n        {\n"
          "            level (2 2);\n        }\n    }\n\n    resolveFeatureAngle 60;\n\n"
          "    insidePoints ((3 0.28 0.43) (4.5 4.4 0.7));\n\n    allowFreeStandingZoneFaces true;\n}\n\n"
          "snapControls\n{\n    nSmoothPatch 3;\n    tolerance 4.0;\n    nSolveIter 30;\n    nRelaxIter 5;\n%s}\n\n"
          % ("    nFeatureSnapIter 3;\n    implicitFeatureSnap true;\n" if snap else "") +
          "addLayersControls\n{\n    relativeSizes true;\n    layers\n    {\n%s    }\n    expansionRatio %s;\n"
          % ("        pillar\n        {\n            nSurfaceLayers 2;\n        }\n"
             "        \"pair.*\"\n        {\n            nSurfaceLayers 1;\n        }\n" if layers else "",
             "1.1" if layers else "1.0") +
          "    finalLayerThickness 0.5;\n    minThickness 0.25;\n    nGrow 0;\n    featureAngle 60;\n"
          "    nRelaxIter 5;\n    nSmoothSurfaceNormals 1;\n    nSmoothNormals 3;\n    nSmoothThickness 10;\n"
          "    maxFaceThicknessRatio 0.5;\n    maxThicknessToMedialRatio 0.3;\n    %s 90;\n"
          % ("minMedianAxisAngle" if layers else "minMedialAxisAngle") +
          "    nBufferCellsNoExtrude 0;\n    nLayerIter 50;\n}\n\n"
          "meshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\nmergeTolerance 1e-6;\n")


def span_case(root):
    """insideSpan and outsideSpan regions on closed surfaces with closeness
    fields, after feature refinement along mesh faces (castellation only)."""
    common(root, (-1, -0.9, -0.8), (1.2, 1, 0.9), (11, 10, 9))
    upper, lower, ring, top, bot = bipyramid()
    os.makedirs(f"{root}/constant/geometry", exist_ok=True)
    with gzip.open(f"{root}/constant/geometry/body.stl.gz", "wt") as f:
        f.write(stl([("cap", upper), ("base", lower)]))
    scale = lambda tris, k, o: [tuple(tuple(k * p[i] + o[i] for i in range(3)) for p in t) for t in tris]
    shells = {"hull": scale(upper + lower, 1.5, (0.02, 0.01, 0.03)),
              "cage": scale(upper + lower, 0.55, (0.35, 0.3, 0.2))}
    for name, tris in shells.items():
        with open(f"{root}/constant/geometry/{name}.stl", "w") as f:
            f.write(stl([(name, tris)]))
        # Local points: first use in the faces.
        seen = []
        for t in tris:
            for p in t:
                if p not in seen:
                    seen.append(p)
        kind = "internal" if name == "hull" else "external"
        vals = [0.12 + 0.07 * ((3 * i) % 8) for i in range(len(seen))]
        write(f"{root}/constant/geometry/{name}.closeness.{kind}PointCloseness",
              "dimensions      [0 1 0 0 0 0 0];\n\nvalue           nonuniform List<scalar> \n%d\n(\n" % len(vals)
              + "".join("%g\n" % v for v in vals) + ")\n;\n",
              cls="triSurfacePointScalarField", loc="constant/geometry")
    # Feature edges on the domain's bottom plane and on an internal mesh
    # plane (x = 0.2): the tracks run along mesh faces, where the cells they
    # pass depend on the tracking's round-off and thresholds.
    rim = [(0.1, 0.05, -0.8), (0.9, 0.62, -0.8), (-0.7, 0.81, -0.8), (-0.43, -0.77, -0.8), (0.2, -0.5, 0.3),
           (0.2, 0.6, -0.3), (0.2, 0.33, 0.71)]
    rim_edges = [(0, 1), (0, 2), (0, 3), (1, 2), (4, 5), (5, 6)]
    write(f"{root}/constant/geometry/rim.eMesh",
          "%d\n(\n" % len(rim) + "".join("(%.9g %.9g %.9g)\n" % p for p in rim) + ")\n\n"
          "%d\n(\n" % len(rim_edges) + "".join("(%d %d)\n" % e for e in rim_edges) + ")\n",
          cls="featureEdgeMesh", loc="constant/geometry")
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh true;\nsnap            false;\naddLayers       false;\n\n"
          "geometry\n{\n    body\n    {\n        type triSurface;\n        file \"body.stl\";\n    }\n"
          "    hull\n    {\n        type closedTriSurface;\n        file \"hull.stl\";\n    }\n"
          "    cage\n    {\n        type closedTriSurface;\n        file \"cage.stl\";\n    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n\n"
          "    features\n    (\n        {\n            file \"rim.eMesh\";\n            level 1;\n        }\n    );\n\n"
          "    refinementSurfaces\n    {\n        body\n        {\n            level (1 1);\n        }\n    }\n\n"
          "    resolveFeatureAngle 30;\n\n"
          "    refinementRegions\n    {\n        hull\n        {\n            mode insideSpan;\n"
          "            level (1000 2);\n            cellsAcrossSpan 2;\n        }\n        cage\n        {\n"
          "            mode outsideSpan;\n            level (0.45 2);\n            cellsAcrossSpan 3;\n        }\n"
          "    }\n\n    insidePoint (-0.71 -0.62 -0.53);\n}\n\n"
          "snapControls\n{\n}\n\naddLayersControls\n{\n    layers\n    {\n    }\n\n"
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "mergeTolerance 1e-6;\n")


def tangent_case(root):
    """A cylinder whose vertex line at angle 0 lies on a column of cell-centre
    lines that round-off puts an ulp outside it (castellation only): the
    segments hit the side triangles within the intersection tolerance, but
    OpenFOAM 13 rejects them on the triangles' cached bounding boxes."""
    common(root, (-0.55, -0.55, -1), (0.55, 0.55, 1.1), (11, 11, 5))
    r, n, z0, z1 = 0.5, 50, -0.4, 0.75
    ring = lambda z: [(r * math.cos(2 * math.pi * k / n), r * math.sin(2 * math.pi * k / n), z) for k in range(n)]
    lo, hi = ring(z0), ring(z1)
    side, caps = [], []
    for k in range(n):
        m = (k + 1) % n
        side += [(lo[k], lo[m], hi[m]), (lo[k], hi[m], hi[k])]
        caps += [((0, 0, z0), lo[m], lo[k]), ((0, 0, z1), hi[k], hi[m])]
    os.makedirs(f"{root}/constant/geometry", exist_ok=True)
    with open(f"{root}/constant/geometry/can.stl", "w") as f:
        f.write(stl([("side", side), ("caps", caps)]))
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh true;\nsnap            false;\naddLayers       false;\n\n"
          "geometry\n{\n    can\n    {\n        type triSurface;\n        file \"can.stl\";\n    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n\n    features\n    (\n    );\n\n"
          "    refinementSurfaces\n    {\n        can\n        {\n            level (1 1);\n        }\n    }\n\n"
          "    resolveFeatureAngle 30;\n\n    refinementRegions\n    {\n    }\n\n"
          "    insidePoint (-0.52 -0.51 -0.93);\n}\n\n"
          "snapControls\n{\n}\n\naddLayersControls\n{\n    layers\n    {\n    }\n\n"
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "mergeTolerance 1e-6;\n")


def zones_case(root):
    """Named closed surfaces: a cellZone found by an inside test (mode
    inside) and one found by walking from a point (mode insidePoint), with
    the zone faces baffled and merged again around the snap; layers asked on
    the zone patches, which are empty again by then."""
    common(root, (-1, -0.9, -0.8), (1.2, 1, 0.9), (11, 10, 9))
    upper, lower, ring, top, bot = bipyramid()
    scale = lambda tris, k, o: [tuple(tuple(k * p[i] + o[i] for i in range(3)) for p in t) for t in tris]
    os.makedirs(f"{root}/constant/geometry", exist_ok=True)
    with open(f"{root}/constant/geometry/body.stl", "w") as f:
        f.write(stl([("cap", upper), ("base", lower)]))
    with open(f"{root}/constant/geometry/pod.stl", "w") as f:
        f.write(stl([("pod", scale(upper + lower, 0.3, (-0.65, 0.6, 0.45)))]))
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh true;\nsnap            true;\naddLayers       true;\n\n"
          "geometry\n{\n    body\n    {\n        type triSurface;\n        file \"body.stl\";\n    }\n"
          "    pod\n    {\n        type triSurface;\n        file \"pod.stl\";\n    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n\n    features\n    (\n    );\n\n"
          "    refinementSurfaces\n    {\n        body\n        {\n            level (1 1);\n"
          "            faceZone bodyFaces;\n            cellZone bodyCells;\n            mode inside;\n        }\n"
          "        pod\n        {\n            level (2 2);\n            faceZone podFaces;\n"
          "            cellZone podCells;\n            mode insidePoint;\n"
          "            insidePoint (-0.64 0.59 0.46);\n        }\n    }\n\n"
          "    resolveFeatureAngle 30;\n\n    refinementRegions\n    {\n    }\n\n"
          "    insidePoint (-0.71 -0.62 -0.53);\n}\n\n"
          "snapControls\n{\n    nSmoothPatch 3;\n    tolerance 2.0;\n    nSolveIter 30;\n    nRelaxIter 5;\n"
          "    nFeatureSnapIter 5;\n    implicitFeatureSnap true;\n}\n\n"
          "addLayersControls\n{\n    layers\n    {\n        \"body.*\"\n        {\n            nSurfaceLayers 2;\n"
          "        }\n        pod\n        {\n            nSurfaceLayers 1;\n        }\n    }\n\n"
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "mergeTolerance 1e-6;\n")


def baffles_case(root, face_type="baffle"):
    """An open named surface asked for an inside test (OpenFOAM 13 warns and
    walks), a plate whose faceZone is of type baffle, feature refinement
    then shell steps grown by buffer layers (which faces count as split
    after each step), and snapping with features."""
    common(root, (-1, -0.9, -0.8), (1.2, 1, 0.9), (11, 10, 9))
    upper, lower, ring, top, bot = bipyramid()
    os.makedirs(f"{root}/constant/geometry", exist_ok=True)
    with open(f"{root}/constant/geometry/dome.stl", "w") as f:
        f.write(stl([("dome", upper)]))
    plate = [(-0.75, -0.6, -0.35), (0.85, -0.55, -0.42), (0.8, 0.7, -0.38), (-0.7, 0.65, -0.33)]
    with open(f"{root}/constant/geometry/plate.stl", "w") as f:
        f.write(stl([("plate", [(plate[0], plate[1], plate[2]), (plate[0], plate[2], plate[3])])]))
    write(f"{root}/constant/geometry/rim.eMesh",
          "4\n(\n" + "".join("(%g %g %g)\n" % p for p in plate) + ")\n\n4\n(\n(0 1)\n(1 2)\n(2 3)\n(3 0)\n)\n",
          cls="featureEdgeMesh", loc="constant/geometry")
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh true;\nsnap            true;\naddLayers       false;\n\n"
          "geometry\n{\n    dome\n    {\n        type triSurface;\n        file \"dome.stl\";\n    }\n"
          "    plate\n    {\n        type triSurface;\n        file \"plate.stl\";\n    }\n"
          "    ball\n    {\n        type sphere;\n        centre (0.3 -0.2 0.25);\n        radius 0.42;\n    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 2;\n\n"
          "    features\n    (\n        {\n            file \"rim.eMesh\";\n            level 3;\n        }\n    );\n\n"
          "    refinementSurfaces\n    {\n        dome\n        {\n            level (1 1);\n"
          "            faceZone domeFaces;\n            cellZone domeCells;\n            mode inside;\n        }\n"
          "        plate\n        {\n            level (2 2);\n            faceZone plateFaces;\n"
          "            faceType %s;\n        }\n    }\n\n" % face_type +
          "    resolveFeatureAngle 30;\n\n    refinementRegions\n    {\n        ball\n        {\n"
          "            mode inside;\n            level 1;\n        }\n    }\n\n"
          "    insidePoint (-0.71 -0.62 -0.53);\n}\n\n"
          "snapControls\n{\n    nSmoothPatch 3;\n    tolerance 2.0;\n    nSolveIter 30;\n    nRelaxIter 5;\n"
          "    nFeatureSnapIter 5;\n    implicitFeatureSnap true;\n}\n\n"
          "addLayersControls\n{\n    layers\n    {\n    }\n\n"
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "mergeTolerance 1e-6;\n")


ZONES_PY = """import re

b = open("constant/polyMesh/boundary").read()
m = re.search(r"ends\\s*\\{[^}]*?nFaces\\s+(\\d+);\\s*startFace\\s+(\\d+);", b)
n, start = int(m.group(1)), int(m.group(2))
faces = " ".join(str(start + i) for i in range(n))
body = "".join(
    "%s\\n{\\n    type faceZone;\\n    faceLabels List<label> %d(%s);\\n    flipMap List<bool> %d(%s);\\n}\\n"
    % (name, n, faces, n, " ".join(flip for i in range(n))) for name, flip in (("endsA", "0"), ("endsB", "1")))
open("constant/polyMesh/faceZones", "w").write(
    "FoamFile\\n{\\n    format      ascii;\\n    class       faceZoneList;\\n"
    "    location    \\"constant/polyMesh\\";\\n    object      faceZones;\\n}\\n\\n2\\n(\\n" + body + ")\\n")
"""


def zoned_layers_case(root):
    """Layers only (castellatedMesh and snap off) on a patch whose faces are
    in two faceZones (addZones.py writes them after blockMesh): OpenFOAM 13
    keeps both, and the layer faces join the zones of their patch face."""
    common(root, (-1, -0.9, -0.8), (1.2, 1, 0.9), (11, 10, 9))
    with open(f"{root}/addZones.py", "w") as f:
        f.write(ZONES_PY)
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh false;\nsnap            false;\naddLayers       true;\n\n"
          "geometry\n{\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n\n    features\n    (\n    );\n\n"
          "    refinementSurfaces\n    {\n    }\n\n    resolveFeatureAngle 30;\n\n"
          "    refinementRegions\n    {\n    }\n\n    insidePoint (-0.71 -0.62 -0.53);\n}\n\n"
          "snapControls\n{\n}\n\naddLayersControls\n{\n    layers\n    {\n"
          "        ends\n        {\n            nSurfaceLayers 2;\n        }\n    }\n\n"
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "writeFlags\n(\n    layerSets\n    layerFields\n);\n\nmergeTolerance 1e-6;\n")


SIDE_ZONES_PY = """import re

def body(name):
    s = open("constant/polyMesh/" + name).read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    n = int(re.search(r"\\d+", s).group(0))
    return s, n

pts_s, _ = body("points")
pts = [tuple(map(float, m.groups())) for m in re.finditer(r"\\(([-+0-9.eE]+) ([-+0-9.eE]+) ([-+0-9.eE]+)\\)", pts_s)]
fs, _ = body("faces")
faces = [list(map(int, m.group(1).split())) for m in re.finditer(r"\\d+\\(([\\d\\s]+)\\)", fs)]
nInternal = int(re.search(r"nInternalFaces:\\s*(\\d+)", open("constant/polyMesh/owner").read()).group(1))
cx = lambda f, k: sum(pts[i][k] for i in f) / len(f)
def normalAxis(f):
    a, b, c = pts[f[0]], pts[f[1]], pts[f[2]]
    u = [b[k] - a[k] for k in range(3)]; v = [c[k] - a[k] for k in range(3)]
    n = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]]
    return max(range(3), key=lambda k: abs(n[k]))
xs = sorted({round(cx(faces[i], 0), 9) for i in range(nInternal) if normalAxis(faces[i]) == 0})
ys = sorted({round(cx(faces[i], 1), 9) for i in range(nInternal) if normalAxis(faces[i]) == 1})
X = xs[len(xs) // 2]
Y = ys[len(ys) // 3]
planeX = [i for i in range(nInternal) if normalAxis(faces[i]) == 0 and abs(cx(faces[i], 0) - X) < 1e-9]
planeY = [i for i in range(nInternal) if normalAxis(faces[i]) == 1 and abs(cx(faces[i], 1) - Y) < 1e-9]
flips = ["1" if cx(faces[i], 1) > 0 else "0" for i in planeX]
body = ("planeX\\n{\\n    type faceZone;\\n    faceLabels List<label> %d(%s);\\n    flipMap List<bool> %d(%s);\\n}\\n"
        % (len(planeX), " ".join(map(str, planeX)), len(planeX), " ".join(flips)))
body += ("planeY\\n{\\n    type faceZone;\\n    faceLabels List<label> %d(%s);\\n}\\n"
         % (len(planeY), " ".join(map(str, planeY))))
open("constant/polyMesh/faceZones", "w").write(
    "FoamFile\\n{\\n    format      ascii;\\n    class       faceZoneList;\\n"
    "    location    \\"constant/polyMesh\\";\\n    object      faceZones;\\n}\\n\\n2\\n(\\n" + body + ")\\n")
"""


def side_zone_layers_case(root):
    """zonedLayers' layers on the ends next to internal faceZones that meet
    them (sideZones.py): an oriented one across x (flip by the sign of y)
    and an unoriented one across y. OpenFOAM 13 puts the side faces of the
    layers next to the oriented zone's faces into that zone."""
    zoned_layers_case(root)
    os.remove(f"{root}/addZones.py")
    with open(f"{root}/addZones.py", "w") as f:
        f.write(SIDE_ZONES_PY)


def poly_background_case(root):
    """A background mesh refined in two directions inside a box by
    refineMesh (the cells around the box get split faces, so they are not
    hexahedra), then castellated around the body: OpenFOAM 13 leaves those
    cells unrefined."""
    common(root, (-1.6, -1.5, -1.4), (1.7, 1.5, 1.4), (11, 10, 9))
    upper, lower, ring, top, bot = bipyramid()
    os.makedirs(f"{root}/constant/geometry", exist_ok=True)
    with open(f"{root}/constant/geometry/body.stl", "w") as f:
        f.write(stl([("cap", upper), ("base", lower)]))
    write(f"{root}/system/refineMeshDict",
          "coordinates\n{\n    type        global;\n    e1          (1 0 0);\n    e2          (0 1 0);\n"
          "    directions  (e1 e2);\n}\n\nzones\n{\n    inner\n    {\n        type    box;\n"
          "        box     (-1.25 -1.2 -1.1) (1.4 1.2 1.1);\n    }\n}\n")
    write(f"{root}/system/snappyHexMeshDict",
          "#includeEtc \"caseDicts/mesh/generation/snappyHexMeshDict.cfg\"\n\n"
          "castellatedMesh true;\nsnap            false;\naddLayers       false;\n\n"
          "geometry\n{\n    body\n    {\n        type triSurface;\n        file \"body.stl\";\n    }\n};\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n\n    features\n    (\n    );\n\n"
          "    refinementSurfaces\n    {\n        body\n        {\n            level (1 1);\n        }\n    }\n\n"
          "    resolveFeatureAngle 30;\n\n    refinementRegions\n    {\n    }\n\n"
          "    insidePoint (-1.41 -1.32 -1.23);\n}\n\n"
          "snapControls\n{\n}\n\naddLayersControls\n{\n    layers\n    {\n    }\n\n"
          "    relativeSizes true;\n    expansionRatio 1.2;\n    finalLayerThickness 0.5;\n"
          "    minThickness 1e-3;\n}\n\nmeshQualityControls\n{\n    #include \"meshQualityDict\"\n}\n\n"
          "writeFlags\n(\n    scalarLevels\n);\n\nmergeTolerance 1e-6;\n")


def ball_zone_layers_case(root):
    """A sphere carrying an internal faceZone, with layers on the box walls
    only. The layer shrinker checks across the zone's baffles, and with a
    zero error reduction grows the bad region from the owner cell of each
    pair's first face, which OpenFOAM 13 takes as the face kept on the old
    owner side. After the baffles are merged back, OpenFOAM 13 reorders the
    layer thicknesses with inplaceReorder, so the printed thickness takes
    the values of the removed faces at their old indices."""
    common(root, (-1, -1, -1), (1, 1, 1), (11, 11, 11))
    v = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
    write(f"{root}/system/blockMeshDict",
          "vertices\n(\n" + "".join("    (%g %g %g)\n" % q for q in v) + ");\n\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (11 11 11) simpleGrading (1 1 1)\n);\n\n"
          "boundary\n(\n    walls\n    {\n        type wall;\n        faces\n        (\n"
          "            (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)\n        );\n    }\n);\n")
    write(f"{root}/system/snappyHexMeshDict",
          "castellatedMesh true;\nsnap            true;\naddLayers       true;\n\n"
          "geometry\n{\n    body\n    {\n        type sphere;\n        centre (0.13 0.07 0.05);\n"
          "        radius 0.55;\n    }\n}\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 2;\n    features ();\n"
          "    refinementSurfaces\n    {\n        body\n        {\n            level (1 1);\n"
          "            faceZone bz;\n        }\n    }\n    resolveFeatureAngle 180;\n"
          "    refinementRegions\n    {\n    }\n    insidePoint (0.91 0.93 0.97);\n"
          "    allowFreeStandingZoneFaces true;\n}\n\n"
          "snapControls\n{\n    nSmoothPatch 3;\n    tolerance 2.0;\n    nSolveIter 30;\n    nRelaxIter 5;\n}\n\n"
          "addLayersControls\n{\n    relativeSizes true;\n    finalLayerThickness 0.3;\n    minThickness 0.1;\n"
          "    layers\n    {\n        walls\n        {\n            nSurfaceLayers 2;\n        }\n    }\n"
          "    expansionRatio 1.1;\n    nGrow 0;\n    featureAngle 60;\n    nRelaxIter 3;\n"
          "    nSmoothSurfaceNormals 1;\n    nSmoothNormals 3;\n    nSmoothThickness 10;\n"
          "    maxFaceThicknessRatio 0.5;\n    maxThicknessToMedialRatio 0.3;\n    minMedialAxisAngle 90;\n"
          "    nBufferCellsNoExtrude 0;\n    nLayerIter 50;\n}\n\n"
          "meshQualityControls\n{\n    maxNonOrtho 65;\n    maxBoundarySkewness 20;\n    maxInternalSkewness 4;\n"
          "    maxConcave 80;\n    minVol 1e-13;\n    minTetQuality 1e-30;\n    minArea -1;\n    minTwist 0.02;\n"
          "    minDeterminant 0.001;\n    minFaceWeight 0.02;\n    minVolRatio 0.01;\n    minTriangleTwist -1;\n"
          "    nSmoothScale 4;\n    errorReduction 0.75;\n}\n\nmergeTolerance 1e-6;\n")


def restore14_case(root):
    """An OpenFOAM 14 case (banner Version 14): a cylinder carrying a faceZone
    of type boundary, snapped. Snapping merges patch faces and restores some
    of them; OpenFOAM 14's hexRef8 no longer restores the point levels it
    stored, so the restored points get point level -1."""
    ball_zone_layers_case(root)
    write(f"{root}/system/snappyHexMeshDict",
          "castellatedMesh true;\nsnap            true;\naddLayers       false;\n\n"
          "geometry\n{\n    body\n    {\n        type cylinder;\n        point1 (-0.6 0.05 0.02);\n"
          "        point2 (0.6 0.11 0.07);\n        radius 0.4;\n    }\n}\n\n"
          "castellatedMeshControls\n{\n    maxLocalCells 100000;\n    maxGlobalCells 2000000;\n"
          "    minRefinementCells 0;\n    nCellsBetweenLevels 1;\n    features ();\n"
          "    refinementSurfaces\n    {\n        body\n        {\n            level (1 1);\n"
          "            faceZone bz;\n            faceType boundary;\n        }\n    }\n"
          "    resolveFeatureAngle 180;\n    refinementRegions\n    {\n    }\n"
          "    insidePoint (0.91 0.93 0.97);\n    allowFreeStandingZoneFaces true;\n}\n\n"
          "snapControls\n{\n    nSmoothPatch 3;\n    tolerance 2.0;\n    nSolveIter 30;\n    nRelaxIter 5;\n}\n\n"
          "addLayersControls\n{\n    layers\n    {\n    }\n    relativeSizes true;\n    expansionRatio 1.1;\n"
          "    finalLayerThickness 0.3;\n    minThickness 0.1;\n}\n\n"
          "meshQualityControls\n{\n    maxNonOrtho 65;\n    maxBoundarySkewness 20;\n    maxInternalSkewness 4;\n"
          "    maxConcave 80;\n    minVol 1e-13;\n    minTetQuality 1e-30;\n    minArea -1;\n    minTwist 0.02;\n"
          "    minDeterminant 0.001;\n    minFaceWeight 0.02;\n    minVolRatio 0.01;\n    minTriangleTwist -1;\n"
          "    nSmoothScale 4;\n    errorReduction 0.75;\n}\n\nmergeTolerance 1e-6;\n")
    for name in os.listdir(f"{root}/system"):
        path = f"{root}/system/{name}"
        with open(path) as f:
            text = f.read()
        with open(path, "w") as f:
            f.write(text.replace("Version:  13", "Version:  14"))


def main():
    out = sys.argv[1]
    control = len(sys.argv) > 2 and sys.argv[2] == "control"
    surface_case(os.path.join(out, "surface"), control)
    analytic_case(os.path.join(out, "analytic"))
    if not control:
        surface_case(os.path.join(out, "surfaceSnap"), False, snap="explicit")
        surface_case(os.path.join(out, "surfaceImplicit"), False, snap="implicit")
        surface_case(os.path.join(out, "symmetrySnap"), False, snap="implicit", ends="symmetry")
        surface_case(os.path.join(out, "distance"), False, distance=True)
        analytic_case(os.path.join(out, "analyticSnap"), snap=True)
        surface_case(os.path.join(out, "surfaceLayers"), False, snap="implicit", layers=True)
        analytic_case(os.path.join(out, "analyticLayers"), snap=True, layers=True)
        span_case(os.path.join(out, "span"))
        tangent_case(os.path.join(out, "tangent"))
        zones_case(os.path.join(out, "zones"))
        baffles_case(os.path.join(out, "baffles"))
        baffles_case(os.path.join(out, "boundaryPlate"), "boundary")
        zoned_layers_case(os.path.join(out, "zonedLayers"))
        side_zone_layers_case(os.path.join(out, "sideZoneLayers"))
        poly_background_case(os.path.join(out, "polyBackground"))
        ball_zone_layers_case(os.path.join(out, "ballZoneLayers"))
        analytic_case(os.path.join(out, "minVolScaled"), snap=True)
        # (OpenFOAM 13 scales minVol by the cube of the mesh's smallest span)
        with open(os.path.join(out, "minVolScaled", "system", "meshQualityDict"), "a") as f:
            f.write("minVol 1e-4;\n")
        restore14_case(os.path.join(out, "restore14"))


if __name__ == "__main__":
    main()
