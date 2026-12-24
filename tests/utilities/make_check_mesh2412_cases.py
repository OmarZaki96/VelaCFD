#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic checkMesh cases in OpenFOAM v2412's forms (blockMesh, then
zone files written here).

"zones": two graded blocks with a pulled-in corner (all volumes positive),
overlapping cell, face and point zones, writeCompression on, and an
fvSolution with an old-style solver entry (v2412 prints it rewritten).
"broken": the corner pulled further, so cells turn inside out (negative
volumes, non-orthogonality errors, wrong pyramids, skew faces), with
writePrecision 8. "plane": a 2-D mesh (empty front and back) with one back
point lifted, so edges leave the plane (edge alignment check) and the
empty faces no longer divide by the cells. "ami": two blocks coupled by a
partly covering cyclicAMI (-allGeometry writes its weight sums).

Usage: make_check_mesh2412_cases.py <out> [control]
"control" moves one point of "zones" a little (must-fail control).
make_check_mesh2412_cases.py <case> zones|moved adds the zone files / a
time 2 with moved points to a meshed case.
"""
import os
import sys

HEADER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      %s;
}

"""

CONTROL = """application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  %d;
writeCompression %s;
timeFormat      general;
timePrecision   6;
"""

SCHEMES = """ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
"""

SOLUTION_NEW = """solvers
{
    p
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-06;
        relTol          0.05;
    }
}
"""

# Old syntax: "U|k" smoothSolver { ... } is rewritten on reading.
SOLUTION_OLD = """solvers
{
    p
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-06;
        relTol          0.05;
    }

    "U|k"   smoothSolver
    {
        smoother    GaussSeidel;
        tolerance   1e-9;
        nSweeps     2;
        relTol      0.1;
    };
}
"""


def two_blocks(corner, top):
    return """scale 1;
vertices
(
    (0 0 0) (1 0 0) %s (0 1 0)
    (0 0 1) (1 0 1) %s (0 1 1)
    (2 0 0) (2 1 0) (2 0 1) (2.2 1 1.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) left (4 4 3) simpleGrading (20 1 1)
    hex (1 8 9 2 5 10 11 6) right (3 4 3) simpleGrading (0.005 1 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((8 9 11 10)); }
    walls { type wall; faces ((0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9) (0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
""" % (
        corner,
        top,
    )


PLANE = """scale 1;
vertices
(
    (0 0 0) (3 0 0) (3 1 0) (0 1 0)
    (0 0 0.1) (3 0 0.1) (3 1 0.13) (0 1 0.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (12 5 1) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
"""


# Two blocks meeting at x = 1 through a cyclicAMI couple; the right one is
# shifted up by 0.33 and finer, so part of each side is uncovered (weight
# sums below 1, reported against lowWeightCorrection).
AMI = """scale 1;
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 1) (1 0 1) (1 1 1) (0 1 1)
    (1 0.33 0) (2 0.33 0) (2 1.33 0) (1 1.33 0)
    (1 0.33 1) (2 0.33 1) (2 1.33 1) (1 1.33 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 4 2) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (3 5 3) simpleGrading (1 1 1)
);
boundary
(
    amiA { type cyclicAMI; neighbourPatch amiB; lowWeightCorrection 0.5; faces ((1 2 6 5)); }
    amiB { type cyclicAMI; neighbourPatch amiA; lowWeightCorrection 0.5; faces ((8 12 15 11)); }
    walls { type wall; faces ((0 4 7 3) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)
        (9 10 14 13) (8 9 13 12) (11 15 14 10) (8 11 10 9) (12 13 14 15)); }
);
"""


def zone_file(kind, zones, flips=False):
    key = {"cellZones": "cellLabels", "faceZones": "faceLabels", "pointZones": "pointLabels"}[kind]
    zt = kind[:-1]
    s = HEADER.replace("class       dictionary", "class       regIOobject").replace(
        "object      %s;", 'location    "constant/polyMesh";\n    object      %s;'
    ) % kind
    s += "%d\n(\n" % len(zones)
    for name, labels in zones:
        s += "%s\n{\n    type %s;\n    %s List<label> %d(%s);\n" % (
            name,
            zt,
            key,
            len(labels),
            " ".join(map(str, labels)),
        )
        if flips:
            s += "    flipMap List<bool> %d(%s);\n" % (len(labels), " ".join("0" for _ in labels))
        s += "}\n"
    return s + ")\n"


def case(out, name, mesh, precision, compress, solution):
    d = os.path.join(out, name)
    os.makedirs(os.path.join(d, "system"), exist_ok=True)
    os.makedirs(os.path.join(d, "constant"), exist_ok=True)
    files = {
        "controlDict": CONTROL % (precision, compress),
        "fvSchemes": SCHEMES,
        "fvSolution": solution,
        "blockMeshDict": mesh,
    }
    for f, text in files.items():
        with open(os.path.join(d, "system", f), "w") as fh:
            fh.write(HEADER % f + text)


def add_zones(case_dir):
    """Overlapping cell, face and point zones (after blockMesh)."""
    pm = os.path.join(case_dir, "constant", "polyMesh")
    with open(os.path.join(pm, "cellZones"), "w") as f:
        f.write(zone_file("cellZones", [("lower", list(range(0, 12))), ("middle", list(range(8, 20)))]))
    with open(os.path.join(pm, "faceZones"), "w") as f:
        f.write(
            zone_file(
                "faceZones",
                [("firstFaces", [0, 1, 2, 3, 4, 5]), ("overlap", [4, 5, 6, 7]), ("ring", [10, 11, 30, 31])],
                flips=True,
            )
        )
    with open(os.path.join(pm, "pointZones"), "w") as f:
        f.write(zone_file("pointZones", [("corner", [0, 1, 2, 3, 4]), ("more", [3, 4, 5, 40, 41])]))


def main():
    out = sys.argv[1]
    control = len(sys.argv) > 2 and sys.argv[2] == "control"
    corner = "(1 1 0.6)" if not control else "(1 1 0.61)"
    case(out, "zones", two_blocks(corner, "(1.4 1.15 0.5)"), 6, "on", SOLUTION_OLD)
    case(out, "broken", two_blocks("(1 1 0.8)", "(1.5 1.15 0.35)"), 8, "off", SOLUTION_NEW)
    case(out, "plane", PLANE, 6, "off", SOLUTION_NEW)
    case(out, "ami", AMI, 6, "off", SOLUTION_NEW)


def add_moved_points(case_dir):
    """Time 2 with moved points only (as moveDynamicMesh writes them)."""
    import gzip
    import re

    src = os.path.join(case_dir, "constant", "polyMesh", "points")
    if os.path.exists(src):
        with open(src) as f:
            text = f.read()
    else:
        with gzip.open(src + ".gz", "rt") as f:
            text = f.read()
    head, body = text.split("\n(", 1)

    def move(m):
        x, y, z = map(float, m.group(1).split())
        return "(%.10g %.10g %.10g)" % (x * 1.01 + 0.02 * y, y, z * 0.98)

    body = re.sub(r"\(([-0-9.e ]+)\)", move, body)
    out = os.path.join(case_dir, "2", "polyMesh")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "points"), "w") as f:
        f.write((head + "\n(" + body).replace('"constant/polyMesh"', '"2/polyMesh"'))


if __name__ == "__main__":
    if len(sys.argv) > 2 and sys.argv[2] == "zones":
        add_zones(sys.argv[1])
    elif len(sys.argv) > 2 and sys.argv[2] == "moved":
        add_moved_points(sys.argv[1])
    else:
        main()
