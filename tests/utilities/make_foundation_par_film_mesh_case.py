#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic OpenFOAM 13 multi-region case for the foundationParFilmMesh gate.

make_foundation_par_film_mesh_case.py <dir>: a fluid box (blockMesh -region
fluid, 12 x 12 x 9 cells) with a film patch on its floor, decomposed on 4
processors (hierarchical 2 x 2 x 1). subsetMesh (system/fluid/
subsetMeshDict) removes two boxes, one of them across the processor
boundaries, and adds their faces to the film patch; extrudeToRegionMesh
(system/fluid/extrudeToRegionMeshDict) extrudes the film patch into a
1-layer film region, as the multiRegion/film/hotBoxes tutorial does.
"""
import os
import sys

HEAD = "FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    location    \"%s\";\n    object      %s;\n}\n\n"


def write(path, loc, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEAD % (loc, os.path.basename(path)) + text)


def main(root):
    write(f"{root}/system/controlDict", "system",
          "regionSolvers\n{\n    film            film;\n    fluid           multicomponentFluid;\n}\n\n"
          "startFrom       startTime;\nstartTime       0;\nstopAt          endTime;\nendTime         1;\n"
          "deltaT          0.1;\nwriteControl    timeStep;\nwriteInterval   1;\nwriteFormat     ascii;\n"
          "writePrecision  12;\nwriteCompression off;\ntimeFormat      general;\ntimePrecision   6;\n")
    write(f"{root}/system/decomposeParDict", "system",
          "numberOfSubdomains 4;\n\nmethod          hierarchical;\n\nhierarchicalCoeffs\n{\n"
          "    n               (2 2 1);\n    order           xyz;\n}\n")
    write(f"{root}/system/fluid/blockMeshDict", "system/fluid",
          "convertToMeters 1;\n\nvertices\n(\n    (0 0 0) (1.2 0 0) (1.2 1.2 0) (0 1.2 0)\n"
          "    (0 0 0.9) (1.2 0 0.9) (1.2 1.2 0.9) (0 1.2 0.9)\n);\n\n"
          "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (12 12 9) simpleGrading (1 1 1)\n);\n\n"
          "boundary\n(\n    walls\n    {\n        type wall;\n        faces\n        (\n"
          "            (0 4 7 3) (2 6 5 1) (4 5 6 7) (3 7 6 2) (1 5 4 0)\n        );\n    }\n"
          "    film\n    {\n        type            mappedExtrudedWall;\n        neighbourRegion film;\n"
          "        neighbourPatch  surface;\n        isExtrudedRegion no;\n        faces ((0 3 2 1));\n    }\n);\n")
    write(f"{root}/system/fluid/subsetMeshDict", "system/fluid",
          "zone\n{\n    type        box;\n    select      outside;\n    boxes\n    (\n"
          "        (0.1 0.1 0.1) (0.4 0.3 0.4)\n        (0.4 0.5 0.2) (0.8 0.9 0.5)\n    );\n}\n\n"
          "patch   film;\n")
    write(f"{root}/system/fluid/extrudeToRegionMeshDict", "system/fluid",
          "region          film;\n\npatches         (film);\n\nextrudeModel\n{\n    type            linearNormal;\n"
          "    nLayers         1;\n    expansionRatio  1;\n    thickness       0.001;\n}\n\n"
          "intrude         yes;\n\nadaptMesh       no;\n\npatchTypes      (mappedExtrudedWall);\n"
          "patchNames      (film);\n\nregionPatchTypes   (filmWall);\nregionPatchNames   (wall);\n\n"
          "regionOppositePatchTypes    (mappedFilmSurface);\nregionOppositePatchNames    (surface);\n")
    os.makedirs(f"{root}/constant/fluid", exist_ok=True)
    os.makedirs(f"{root}/constant/film", exist_ok=True)


if __name__ == "__main__":
    main(sys.argv[1])
