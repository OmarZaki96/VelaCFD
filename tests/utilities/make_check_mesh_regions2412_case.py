#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic OpenFOAM v2412 case in three regions for checkMesh -allRegions.

"lower" (fluid), "upper" and "side" (solids) are boxes meshed by blockMesh
-region <r>. Their touching faces are mappedWall patches sampled with
nearestPatchFaceAMI: lower/top (6 faces, requireMatch false) against
upper/bottom (5 faces, requireMatch true), and lower/right (3 faces) against
side/left (4 faces over a longer span: some side faces only partly covered).
A cellZone-free, set-free mesh except for what checkMesh itself writes.

Usage: make_check_mesh_regions2412_case.py <case dir> [control]
("control" moves one vertex of "upper" by 0.02 in x.)
"""
import os
import sys

BANNER = """/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
"""


def header(cls, obj, location=None):
    loc = f'    location    "{location}";\n' if location else ""
    return (BANNER + "FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
            f"    class       {cls};\n{loc}    object      {obj};\n}}\n\n")


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def box(lo, hi, n, patches, shift=None):
    """blockMeshDict text for one hex block; patches: name -> (dict body, face)."""
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    pts = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0),
           (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    if shift:
        i, dx = shift
        p = list(pts[i])
        p[0] += dx
        pts[i] = tuple(p)
    faces = {"xmin": (0, 4, 7, 3), "xmax": (1, 2, 6, 5), "ymin": (0, 1, 5, 4),
             "ymax": (3, 7, 6, 2), "zmin": (0, 3, 2, 1), "zmax": (4, 5, 6, 7)}
    t = header("dictionary", "blockMeshDict")
    t += "scale 1;\n\nvertices\n(\n"
    t += "".join(f"    ({p[0]:g} {p[1]:g} {p[2]:g})\n" for p in pts)
    t += ");\n\nblocks\n(\n    hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1)\n);\n\n" % n
    t += "boundary\n(\n"
    used = set()
    for name, (body, side) in patches.items():
        used.add(side)
        f = faces[side]
        t += f"    {name}\n    {{\n{body}        faces (({f[0]} {f[1]} {f[2]} {f[3]}));\n    }}\n"
    rest = [faces[s] for s in faces if s not in used]
    t += "    walls\n    {\n        type wall;\n        faces\n        (\n"
    t += "".join(f"            ({f[0]} {f[1]} {f[2]} {f[3]})\n" for f in rest)
    t += "        );\n    }\n);\n"
    return t


def mapped(region, patch, require=None):
    t = ("        type mappedWall;\n        sampleMode nearestPatchFaceAMI;\n"
         f"        sampleRegion {region};\n        samplePatch {patch};\n")
    if require is not None:
        t += f"        requireMatch {require};\n"
    return t


def main():
    root = sys.argv[1]
    control = len(sys.argv) > 2 and sys.argv[2] == "control"
    write(f"{root}/system/controlDict", header("dictionary", "controlDict", "system") +
          "application chtMultiRegionFoam;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\n"
          "endTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\n"
          "writePrecision 8;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n")
    write(f"{root}/constant/regionProperties", header("dictionary", "regionProperties", "constant") +
          "regions\n(\n    fluid (lower)\n    solid (upper side)\n);\n")
    for r in ("lower", "upper", "side"):
        write(f"{root}/system/{r}/fvSchemes", header("dictionary", "fvSchemes", f"system/{r}") +
              "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
              "divSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\n"
              "interpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")
        write(f"{root}/system/{r}/fvSolution", header("dictionary", "fvSolution", f"system/{r}"))
    write(f"{root}/system/lower/blockMeshDict",
          box((0, 0, 0), (1, 0.5, 0.2), (6, 3, 1),
              {"lower_to_upper": (mapped("upper", "upper_to_lower", "false"), "ymax"),
               "lower_to_side": (mapped("side", "side_to_lower", "false"), "xmax")}))
    write(f"{root}/system/upper/blockMeshDict",
          box((0, 0.5, 0), (1, 1, 0.2), (5, 4, 1),
              {"upper_to_lower": (mapped("lower", "lower_to_upper"), "ymin")},
              shift=(0, 0.02) if control else None))
    write(f"{root}/system/side/blockMeshDict",
          box((1, 0, 0), (1.5, 0.7, 0.2), (2, 4, 1),
              {"side_to_lower": (mapped("lower", "lower_to_side", "false"), "xmin")}))


if __name__ == "__main__":
    main()
