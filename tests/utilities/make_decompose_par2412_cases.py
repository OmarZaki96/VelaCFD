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
           inletOutlet (empty lists on processors without the patch); a
           lagrangian cloud (post.py: coordinates on owned and neighbour
           faces, label/scalar/vector fields).
  "zones"  (binary, writePrecision 8): simple with simpleCoeffs, a
           faceZone (written here from the block structure) kept on one
           processor by preserveFaceZones, -cellDist; hexRef8 data
           (cellLevel, pointLevel, level0Edge, a refinementHistory) and
           two cellSets.
  "region" (ASCII): the mesh in constant/fluid, -region fluid with
           system/fluid/decomposeParDict, hierarchical with coeffs and
           order zyx, a uniform/ directory linked into the processors.
  "regions" (ASCII, writePrecision 12): -allRegions over the regions of
           constant/regionProperties (fluid, solid); the solid's entry under
           `regions` splits it into 2 of the 4 processors; the solid's top
           becomes a mappedWall with an unsized group list and a tiny
           offset (post.py, after blockMesh); flowRateInletVelocity and a
           generic patch type with list entries; uniform/ in 0/ and 0/fluid.
  "collated" (binary): the cyclic mesh and fields decomposed with
           -fileHandler collated (processors4/ decomposedBlockData files);
           atmosphericModels boundary-layer inlets (U, T) evaluated on read;
           a csvFile uniformValue (T back).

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
    back { type prghPermeableAlphaTotalPressure; alpha alpha.water; alphaMin 0.01; p uniform 0; value uniform 0; }
""", location))
    with open(os.path.join(d, "U"), "w") as f:
        f.write(field("U", "volVectorField", "uniform (1 0 0)", CYCLIC_BCS + """    bottom { type noSlip; }
    top { type freestream; freestreamValue uniform (2 0.5 0); }
    front { type fixedValue; value uniform (1 0 0); }
    back { type permeableAlphaPressureInletOutletVelocity; alpha alpha.water; alphaMin 0.01; value uniform (0 0 0); }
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
    write(os.path.join(d, "extra/faceZones"), text)


REGIONS_FLUID_DECOMP = """numberOfSubdomains 4;
method          hierarchical;
n               (2 2 1);
"""

REGIONS_SOLID_DECOMP = """numberOfSubdomains 4;
method          hierarchical;
n               (2 2 1);
regions
{
    solid
    {
        numberOfSubdomains 2;
        method          simple;
        coeffs
        {
            n               (2 1 1);
        }
    }
}
"""

POST = r"""import re
p = "constant/solid/polyMesh/boundary"
s = open(p).read()


def top(m):
    body = m.group(1)
    body = body.replace("type            wall;", "type            mappedWall;")
    body = body.replace("inGroups        1(wall);", "inGroups        ( coupleGroup );")
    return ("    top\n    {\n" + body + "        sampleMode      nearestPatchFace;\n"
            "        sampleRegion    fluid;\n        samplePatch     top;\n"
            "        offset          ( 1.23456789012e-17 0 -2.5e-19 );\n    }\n")


s = re.sub(r"    top\n    \{\n(.*?)    \}\n", top, s, count=1, flags=re.S)
open(p, "w").write(s)
"""


def regions_case(d):
    # (fieldFunctionObjects does not bring v2412's thermoTools types: the
    # coupled temperature stays a generic patch field.)
    write(os.path.join(d, "system/controlDict"),
          control("ascii", 12, False) + "\nlibs (fieldFunctionObjects);\n")
    for r, decomp in (("fluid", REGIONS_FLUID_DECOMP), ("solid", REGIONS_SOLID_DECOMP)):
        write(os.path.join(d, "system", r, "decomposeParDict"), header("decomposeParDict") + decomp)
        write(os.path.join(d, "system", r, "blockMeshDict"), block_mesh(X1))
    write(os.path.join(d, "constant/regionProperties"),
          header("regionProperties", "dictionary", "constant") + "regions\n(\n    solid (solid)\n    fluid (fluid)\n);\n")
    fields(os.path.join(d, "0", "fluid"), "0/fluid")
    with open(os.path.join(d, "0/fluid/U"), "w") as f:
        f.write(field("U", "volVectorField", "uniform (1 0 0)", CYCLIC_BCS + """    bottom { type noSlip; }
    top { type noSlip; }
    front { type flowRateInletVelocity; volumetricFlowRate constant 0.25; extrapolateProfile false; value uniform (0 0 0); }
    back { type zeroGradient; }
""", "0/fluid"))
    write(os.path.join(d, "0/solid/T"), field("T", "volScalarField", "uniform 300", CYCLIC_BCS + """    bottom { type fixedValue; value uniform 310; }
    top { type compressible::turbulentTemperatureRadCoupledMixed; Tnbr T; kappaMethod solidThermo;
          thicknessLayers (0.001); kappaLayers (0.0005); value uniform 300; }
    front { type zeroGradient; }
    back { type zeroGradient; }
""", "0/solid"))
    write(os.path.join(d, "0/uniform/time"), header("time", "dictionary", "0/uniform") + "value 0;\n")
    write(os.path.join(d, "0/fluid/uniform/time"), header("time", "dictionary", "0/fluid/uniform") + "value 0;\n")
    write(os.path.join(d, "post.py"), POST)
    write(os.path.join(d, "blockRegions"), "fluid solid\n")
    write(os.path.join(d, "args"), "-allRegions\n")


N_POINTS = (NX[0] + 1 + NX[1]) * (NY + 1) * (NZ + 1)


def refinement_history():
    """A two-level history over the first 192 cells (24 splits of 8 cells,
    16 of them under 2 parent splits), entries out of order and one
    recombined (unused) entry: decomposePar clones and compacts it."""
    n_leaf, n_split = 192, 24
    # Entry indices: leaves at 3 + c, splits at 3 + n_leaf + g, parents at 0 and 2,
    # the recombined entry at 1.
    leaf = lambda c: 3 + c
    split = lambda g: 3 + n_leaf + g
    top = [0, 2]
    entries = {1: (-1, [])}
    for j in range(2):
        entries[top[j]] = (-1, [split(8 * j + k) for k in range(8)])
    for g in range(n_split):
        entries[split(g)] = (top[g // 8] if g < 16 else -1, [leaf(8 * g + k) for k in range(8)])
    for c in range(n_leaf):
        entries[leaf(c)] = (split(c // 8), [])
    lines = ["%d %s" % (p, "%d(%s)" % (len(a), " ".join(map(str, a)))) for p, a in
             (entries[i] for i in range(len(entries)))]
    visible = [leaf(c) if c < n_leaf else -1 for c in range(N_CELLS)]
    return (header("refinementHistory", "refinementHistory", "constant/polyMesh") +
            "// splitCells\n\n%d\n(\n%s\n)\n\n// visibleCells\n\n%d\n(\n%s\n)\n" % (
                len(lines), "\n".join(lines), len(visible), "\n".join(map(str, visible))))


def refinement_data(d):
    """hexRef8 data (cellLevel, pointLevel, level0Edge) and a cellSet of more
    than ten cells, copied into constant/polyMesh after blockMesh."""
    def labels(obj, values):
        return header(obj, "labelList", "constant/polyMesh") + "%d\n(\n%s\n)\n" % (
            len(values), "\n".join(map(str, values)))
    write(os.path.join(d, "extra/cellLevel"), labels("cellLevel", [(i * 7) % 3 for i in range(N_CELLS)]))
    write(os.path.join(d, "extra/pointLevel"), labels("pointLevel", [(i * 5) % 4 for i in range(N_POINTS)]))
    write(os.path.join(d, "extra/level0Edge"),
          header("level0Edge", "uniformDimensionedScalarField", "constant/polyMesh") +
          "dimensions      [0 1 0 0 0 0 0];\nvalue           0.0123456789012345;\n")
    write(os.path.join(d, "extra/refinementHistory"), refinement_history())
    cells = [c for c in range(N_CELLS) if (c * 37) % 11 < 4]
    write(os.path.join(d, "extra/sets/someCells"),
          header("someCells", "cellSet", "constant/polyMesh/sets") + "%d\n(\n%s\n)\n" % (
              len(cells), "\n".join(map(str, cells))))
    few = cells[:7]
    write(os.path.join(d, "extra/sets/fewCells"),
          header("fewCells", "cellSet", "constant/polyMesh/sets") + "%d(%s)\n" % (
              len(few), " ".join(map(str, few))))


CLOUD_POST = r'''"""A lagrangian cloud in 0/lagrangian/sprays, made from the mesh blockMesh
wrote: particles in every third cell (two in some, in file order out of
cell order), each on an owned or a neighbour face of its cell, with label,
scalar and vector fields."""
import os
import re


def body(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    text = re.sub(r"//[^\n]*", " ", text)
    return text[text.index("}", text.index("FoamFile")) + 1:]


def labels(path):
    t = body(path)
    n = int(t.split("(")[0].split()[-1])
    return [int(x) for x in t[t.index("(") + 1:t.rindex(")")].split()][:n]


faces = []
t = body("constant/polyMesh/faces")
for m in re.finditer(r"(\d+)\(([\d ]+)\)", t[t.index("(") + 1:]):
    faces.append(int(m.group(1)))
owner = labels("constant/polyMesh/owner")
neighbour = labels("constant/polyMesh/neighbour")
ncells = max(owner) + 1
cellFaces = [[] for _ in range(ncells)]
for f, c in enumerate(owner):
    cellFaces[c].append(f)
for f, c in enumerate(neighbour):
    cellFaces[c].append(f)
parts = []
for c in range(0, ncells, 3):
    for j in range(1 + (c % 2)):
        fs = sorted(cellFaces[c])
        f = fs[(c + j) % len(fs)]
        pt = 1 + (c + j) % (faces[f] - 2)
        a = 0.1 + 0.01 * (c % 7)
        b = 0.2 + 0.005 * j
        cc = 0.3 - 0.002 * (c % 5)
        parts.append(((a, b, cc, 1 - a - b - cc), c, f, pt))
parts = parts[1::2] + parts[0::2]  # not in cell order
d = "0/lagrangian/sprays"
os.makedirs(d, exist_ok=True)
head = open("system/controlDict").read()
banner = head[:head.index("FoamFile")]


def write(name, cls, items):
    with open(os.path.join(d, name), "w") as f:
        f.write(banner + "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
                "    location    \"0/lagrangian/sprays\";\n    object      %s;\n}\n\n%d\n(\n%s\n)\n"
                % (cls, name, len(items), "\n".join(items)))


write("coordinates", "Cloud<passiveParticle>",
      ["(%.15g %.15g %.15g %.15g) %d %d %d" % (y + (c, f, pt)) for y, c, f, pt in parts])
write("origId", "labelField", [str(i) for i in range(len(parts))])
write("origProcId", "labelField", ["0" for _ in parts])
write("d", "scalarField", ["%.12g" % (1e-4 * (1 + 0.37 * i)) for i in range(len(parts))])
write("U", "vectorField", ["(%.9g %.9g 0)" % (0.5 + 0.01 * i, -0.25 * (i % 3)) for i in range(len(parts))])
'''


N_AREA = (NX[0] + NX[1]) * NZ

FA_DEFINITION = """polyMeshPatches (bottom);
boundary
{
    inlet { type patch; neighbourPolyPatch left; }
    outlet { type patch; neighbourPolyPatch right; }
    sides { type patch; neighbourPolyPatch front; }
    far { type symmetry; neighbourPolyPatch back; }
}
"""


def finite_area(d):
    """A finite-area mesh on the bottom wall (made by makeFaMesh) and its
    area fields."""
    write(os.path.join(d, "system/finite-area/faMeshDefinition"), header("faMeshDefinition") + FA_DEFINITION)
    write(os.path.join(d, "system/finite-area/faSchemes"), header("faSchemes") + "".join(
        "%s\n{\n    default         none;\n}\n" % k for k in (
            "ddtSchemes", "gradSchemes", "divSchemes", "laplacianSchemes", "interpolationSchemes",
            "snGradSchemes")))
    write(os.path.join(d, "system/finite-area/faSolution"), header("faSolution") + "\n")
    loc = "0/finite-area"
    cs = nonuniform_scalars(N_AREA, lambda i: 1.0 + 0.5 * math.cos(0.61 * i))
    write(os.path.join(d, loc, "Cs"), field("Cs", "areaScalarField", cs, """    inlet { type fixedValue; value uniform 1; }
    outlet { type inletOutlet; phi phis; inletValue uniform 0; value uniform 0.5; }
    sides { type zeroGradient; }
    far { type symmetry; }
""", loc))
    write(os.path.join(d, loc, "Us"), field("Us", "areaVectorField", "uniform (0.1 0 0.02)", """    inlet { type fixedValue; value uniform (0.1 0 0); }
    outlet { type calculated; value uniform (0.2 0 0); }
    sides { type slip; }
    far { type symmetry; }
""", loc))
    write(os.path.join(d, "faMesh"), "\n")


def main():
    global X1
    out = sys.argv[1]
    X1 = sys.argv[2] if len(sys.argv) > 2 else "2.5"

    d = os.path.join(out, "cyclic")
    system(d, "ascii", 6, True, CYCLIC_DECOMP)
    fields(os.path.join(d, "0"))
    write(os.path.join(d, "post.py"), CLOUD_POST)
    finite_area(d)
    write(os.path.join(d, "args"), "\n")

    d = os.path.join(out, "zones")
    system(d, "binary", 8, False, ZONES_DECOMP)
    fields(os.path.join(d, "0"))
    face_zone(d, NX)
    refinement_data(d)
    finite_area(d)
    write(os.path.join(d, "args"), "-cellDist\n")

    d = os.path.join(out, "region")
    system(d, "ascii", 6, False, REGION_DECOMP, "fluid")
    fields(os.path.join(d, "0", "fluid"), "0/fluid")
    write(os.path.join(d, "0/fluid/uniform/time"), header("time", "dictionary", "0/fluid/uniform") + "value 0;\n")
    write(os.path.join(d, "args"), "-region fluid\n")
    write(os.path.join(d, "blockArgs"), "-region fluid\n")

    regions_case(os.path.join(out, "regions"))

    # -fileHandler collated: processors4/ decomposedBlockData files.
    d = os.path.join(out, "collated")
    system(d, "binary", 6, False, CYCLIC_DECOMP)
    fields(os.path.join(d, "0"))
    write(os.path.join(d, "args"), "-fileHandler collated\n")
    # atmosphericModels inlets on front (y varies there): evaluated profiles.
    abl = ("initABL true; flowDir (0 0 1); zDir (0 1 0); Uref 10.0; Zref 20; "
           "z0 uniform 0.1; d 0.05; kappa 0.4; C1 0.5; C2 1.5;")
    with open(os.path.join(d, "system/controlDict"), "a") as f:
        f.write("\nlibs (atmosphericModels);\n")
    write(os.path.join(d, "constant/inlet.csv"), "time,T\n-1,290.25\n1,310.5\n")
    for name, old, new in (
            ("U", "front { type fixedValue; value uniform (1 0 0); }",
             "front { type atmBoundaryLayerInletVelocity; " + abl + " }"),
            ("T", "front { type zeroGradient; }", "front { type atmBoundaryLayerInletK; " + abl + " }"),
            ("T", "back { type zeroGradient; }",
             "back { type uniformFixedValue; uniformValue { type csvFile; nHeaderLine 1; refColumn 0; "
             "componentColumns (1); separator \",\"; mergeSeparators no; file \"<constant>/inlet.csv\"; } }")):
        path = os.path.join(d, "0", name)
        text = open(path).read()
        assert old in text
        open(path, "w").write(text.replace(old, new))


if __name__ == "__main__":
    main()
