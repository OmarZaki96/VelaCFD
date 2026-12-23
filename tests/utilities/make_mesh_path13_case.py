#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""The synthetic OpenFOAM 13 case of the meshPath13 gate: meshes kept in
constant/meshes/<name> and built by utilities given -mesh, as the
engine2Valve2D tutorial does.

  main   a channel (blockMesh -dict system/blockMeshDict.main)
  valve  half a port block above it (blockMesh -dict
         system/blockMeshDict.valve), mirrored about its side
         (mirrorMeshDict with the plane entries beside planeType), moved
         along x (transformPoints)
then mergeMeshes -mesh main -addMeshes '(valve)', createBaffles (a plate
whose span comes from #calc on $blockMeshDict.main!keywords), splitBaffles,
transformPoints (Rx and scale), createPatch (a box zone generator; the
face zones of the baffles keep their labels) and createNonConformalCouples
(the valve on the channel, the baffle sides, and two mapped walls to a
region without a mesh there, of which only the region0 sides are added),
each with -mesh main. The channel's inlet side is a mappedWall with method
and moveUpdate entries.

The file `steps` lists the commands, one per line, arguments separated by
tabs.

Usage: make_mesh_path13_case.py <out>
"""
import os
import sys

HEADER = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}

"""

CONTROL = HEADER % "controlDict" + """solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          0.1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""


def block(name, x0, x1, y0, y1, cells, patches):
    """A one-block blockMeshDict over [x0,x1]x[y0,y1]x[0,0.5]; patches maps
    a patch name to (type, faces of the block: x0 x1 y0 y1 z)."""
    faces = {"x0": "(0 4 7 3)", "x1": "(1 2 6 5)", "y0": "(0 1 5 4)", "y1": "(3 7 6 2)",
             "z": "(0 3 2 1) (4 5 6 7)"}
    out = [HEADER % name, "convertToMeters 1;\n\n"]
    out.append("x0 %s;\nx1 %s;\ny0 %s;\ny1 %s;\n\n" % (x0, x1, y0, y1))
    out.append("""vertices
(
    ($x0 $y0 0) ($x1 $y0 0) ($x1 $y1 0) ($x0 $y1 0)
    ($x0 $y0 0.5) ($x1 $y0 0.5) ($x1 $y1 0.5) ($x0 $y1 0.5)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (%d %d 1) simpleGrading (1 1 1)
);

boundary
(
""" % cells)
    for pname, (ptype, sides, *extra) in patches.items():
        out.append("    %s\n    {\n        type %s;\n%s        faces (%s);\n    }\n"
                   % (pname, ptype, "".join("        %s;\n" % e for e in extra),
                      " ".join(faces[s] for s in sides)))
    out.append(");\n")
    return "".join(out)


MIRROR = HEADER % "mirrorMeshDict" + """planeType       pointAndNormal;

point           (1 0 0);
normal          (1 0 0);

planeTolerance  1e-6;
"""

BAFFLES = HEADER % "createBafflesDict" + """internalFacesOnly true;

left $blockMeshDict.main!x0;
span #calc "$blockMeshDict.main!x1 / 2 - $left";

baffles
{
    plate
    {
        type        surface;
        surface     plate;
        origin      ($left 0.6 -1e3);
        span        ($span 0 2e3);

        owner
        {
            name            nonCouple_below;
            type            patch;
        }
        neighbour
        {
            name            nonCouple_above;
            type            patch;
        }
    }
}
"""

PATCH = HEADER % "createPatchDict.fuel" + """patches
(
    {
        name inletFuel;

        patchInfo
        {
            type patch;
        }

        constructFrom zone;

        zone
        {
            type        box;
            box         (0.25 -0.01 -0.1) (0.32 0.01 0.1);
        }
    }
);
"""

NCC = HEADER % "createNonConformalCouplesDict" + """nonConformalCouples
{
    port
    {
        patches         (nonCouple_valve nonCouple_top);
        transform       none;
    }

    plate
    {
        patches         (nonCouple_below nonCouple_above);
        transform       none;
    }

    // Couples with a region that has no mesh under constant/meshes/main:
    // only the side in region0 is added.
    heaterOut
    {
        owner
        {
            region      region0;
            patch       outlet;
        }

        neighbour
        {
            region      heater;
            patch       heaterIn;
        }
    }

    heaterWalls
    {
        owner
        {
            region      heater;
            patch       heaterSide;
        }

        neighbour
        {
            region      region0;
            patch       walls;
        }
    }
}
"""

STEPS = [
    ["blockMesh", "-mesh", "main", "-dict", "system/blockMeshDict.main"],
    ["blockMesh", "-mesh", "valve", "-dict", "system/blockMeshDict.valve"],
    ["mirrorMesh", "-mesh", "valve"],
    ["transformPoints", "-mesh", "valve", "translate=(0.75 0 0)"],
    ["mergeMeshes", "-mesh", "main", "-addMeshes", "(valve)"],
    ["createBaffles", "-mesh", "main", "-dict", "system/createBafflesDict"],
    ["splitBaffles", "-mesh", "main"],
    ["transformPoints", "-mesh", "main", "Rx=90, scale=(0.1 0.1 0.1)"],
    ["createPatch", "-mesh", "main", "-dict", "system/createPatchDict.fuel"],
    ["createNonConformalCouples", "-mesh", "main", "-dict", "system/createNonConformalCouplesDict"],
]


def main():
    c = sys.argv[1]
    os.makedirs(os.path.join(c, "system"), exist_ok=True)
    os.makedirs(os.path.join(c, "constant", "meshes"), exist_ok=True)
    files = {
        "controlDict": CONTROL,
        "blockMeshDict.main": block("blockMeshDict.main", 0, 4, 0, 2, (16, 7),
                                    {"walls": ("wall", ["y0"]),
                                     "hot": ("mappedWall", ["x0"], "neighbourRegion heater",
                                             "neighbourPatch heaterHot", "moveUpdate never", "method nearest"),
                                     "outlet": ("patch", ["x1"]),
                                     "nonCouple_top": ("patch", ["y1"]), "frontAndBack": ("empty", ["z"])}),
        "blockMeshDict.valve": block("blockMeshDict.valve", 1, 1.5, 2, 3, (3, 5),
                                     {"valveWall": ("wall", ["x1"]), "inlet": ("patch", ["y1"]),
                                      "nonCouple_valve": ("patch", ["y0"]), "symmetry": ("patch", ["x0"]),
                                      "frontAndBack": ("empty", ["z"])}),
        "mirrorMeshDict": MIRROR,
        "createBafflesDict": BAFFLES,
        "createPatchDict.fuel": PATCH,
        "createNonConformalCouplesDict": NCC,
    }
    for name, text in files.items():
        with open(os.path.join(c, "system", name), "w") as f:
            f.write(text)
    with open(os.path.join(c, "steps"), "w") as f:
        f.write("".join("\t".join(s) + "\n" for s in STEPS))


if __name__ == "__main__":
    main()
