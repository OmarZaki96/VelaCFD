#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic cases for the OpenFOAM 13 createNonConformalCouples gate.

Each case is a Foundation case with a blockMeshDict (built first by the
gate) and a file `args` holding the createNonConformalCouples options, each
ended by a NUL. Two block groups touch along an interface whose faces do
not match: blockMesh leaves them as two patches.

  curved  3-D, the interface curved (arc edges, so the two sides' faces
          leave gaps and overlaps), the right side shifted along z (part
          of each patch is uncovered), the two-patch form
  slab2d  2-D (front and back empty), binary writeFormat, -noOverwrite
  dict    createNonConformalCouplesDict with two couples along a split
          interface (the owner patches share an edge): one `patches` entry
          with moveUpdate detect, one owner/neighbour pair with a name
  rotational  a 30 degree sector in two unmatched halves: a plain couple
          between them and a rotational couple between its sides
  fields  `fields yes`: the fields rewritten in OpenFOAM 13's form (a
          uniformTotalPressure table, values at 10 digits), the fan couple
          with a fanPressureJump on the pressure (owner patchFields, the
          neighbour's by reference)
  regions three region meshes (blockMesh -region): a cyclic couple inside
          the fluid region, then nonConformalMappedWall couples between
          the regions, the rod's bottom patch coupled to two regions;
          `fields yes` (each region's T, the mapped sides' patchFields),
          writePrecision 8 (the log's numbers follow it)

  cyclicSector  a 30 degree sector, inner and outer rings unmatched at a
          curved interface, its sides a rotational cyclic (blockMesh): the
          coupled patches' edges on the cyclic are synchronised across it
          (the two-patch form)

Cases with region meshes also get a file `regions` with the regions'
names, one per line, each built by blockMesh -region.

Usage: make_create_non_conformal_couples13_cases.py <out> [z shift of curved]
       make_create_non_conformal_couples13_cases.py time1 <decomposed case>
"""
import math
import os
import re
import shutil
import sys

CONTROL = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      controlDict;
}

application     foamRun;
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          0.25;
writeControl    timeStep;
writeInterval   1;
writeFormat     %s;
writePrecision  %d;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""

HEADER = """FoamFile
{
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}

"""

# Faces of hex (0 1 2 3 4 5 6 7), shifted by the block's first vertex.
FACES = {
    "x0": (0, 4, 7, 3),
    "x1": (1, 2, 6, 5),
    "y0": (0, 1, 5, 4),
    "y1": (3, 7, 6, 2),
    "z0": (0, 3, 2, 1),
    "z1": (4, 5, 6, 7),
}


class Mesh:
    def __init__(self):
        self.vertices = []
        self.blocks = []
        self.edges = []
        self.patches = {}  # name -> (type, [faces])

    def block(self, x, y, z, cells, grading=(1, 1, 1)):
        """A hexahedron over x = (x0, x1), ... with its own vertices."""
        b = len(self.vertices)
        for k in (0, 1):
            for j, i in ((0, 0), (0, 1), (1, 1), (1, 0)):
                self.vertices.append((x[i], y[j], z[k]))
        self.blocks.append(([b + i for i in range(8)], cells, grading))
        return len(self.blocks) - 1

    def stack(self, below, y1, cells, grading=(1, 1, 1)):
        """A hexahedron on top (in y) of block `below`, sharing its face."""
        v = self.blocks[below][0]
        top = []
        for i in (3, 2, 6, 7):
            x, _, z = self.vertices[v[i]]
            top.append(len(self.vertices))
            self.vertices.append((x, y1, z))
        labels = [v[3], v[2], top[1], top[0], v[7], v[6], top[2], top[3]]
        self.blocks.append((labels, cells, grading))
        return len(self.blocks) - 1

    def face(self, patch, ptype, b, side):
        v = self.blocks[b][0]
        self.patches.setdefault(patch, (ptype, []))[1].append(tuple(v[i] for i in FACES[side]))

    def arc(self, b, i, j, mid):
        v = self.blocks[b][0]
        self.edges.append("    arc %d %d (%s)" % (v[i], v[j], " ".join(repr(c) for c in mid)))

    def text(self):
        out = [HEADER % "blockMeshDict", "convertToMeters 1;\n\nvertices\n(\n"]
        for v in self.vertices:
            out.append("    (%s)\n" % " ".join(repr(c) for c in v))
        out.append(");\n\nblocks\n(\n")
        for labels, cells, grading in self.blocks:
            out.append("    hex (%s) (%d %d %d) simpleGrading (%s)\n"
                       % (" ".join(str(i) for i in labels), *cells,
                          " ".join(repr(g) for g in grading)))
        out.append(");\n\nedges\n(\n%s\n);\n\nboundary\n(\n" % "\n".join(self.edges))
        for name, (ptype, faces) in self.patches.items():
            out.append("    %s\n    {\n        type %s;\n        faces\n        (\n" % (name, ptype))
            for f in faces:
                out.append("            (%s)\n" % " ".join(str(v) for v in f))
            out.append("        );\n    }\n")
        out.append(");\n")
        return "".join(out)


def walls(m, b, sides, name="walls", ptype="wall"):
    for s in sides:
        m.face(name, ptype, b, s)


def curved(shift):
    m = Mesh()
    a = m.block((0, 1), (0, 1), (0, 0.4), (4, 5, 3), (1.3, 1, 1))
    b = m.block((1, 2), (0, 1), (shift, 0.4 + shift), (3, 4, 4), (1, 0.6, 1.2))
    # The interface bulges to x = 1.1 at y = 0.5 on both sides.
    for blk, (z0, z1) in ((a, (0, 0.4)), (b, (shift, 0.4 + shift))):
        i, j, k, l = (1, 2, 5, 6) if blk == a else (0, 3, 4, 7)
        m.arc(blk, i, j, (1.1, 0.5, z0))
        m.arc(blk, k, l, (1.1, 0.5, z1))
    m.face("inlet", "patch", a, "x0")
    m.face("outlet", "patch", b, "x1")
    walls(m, a, ("y0", "y1", "z0", "z1"))
    walls(m, b, ("y0", "y1", "z0", "z1"))
    m.face("nonCouple1", "patch", a, "x1")
    m.face("nonCouple2", "patch", b, "x0")
    return m, "ascii", ["nonCouple1", "nonCouple2"], None, curvedFields()


def curvedFields():
    # Fields for decomposePar: the couple patches with their constraint
    # types (as caseDicts/setConstraintTypes gives them).
    nc = [("nonConformalCyclic_on_nonCouple1", ["type nonConformalCyclic"]),
          ("nonConformalCyclic_on_nonCouple2", ["type nonConformalCyclic"]),
          ("nonConformalError_on_nonCouple1", ["type nonConformalError"]),
          ("nonConformalError_on_nonCouple2", ["type nonConformalError"])]
    zg = ["type zeroGradient"]
    return {
        "p": fieldFile("volScalarField", "p", "[0 2 -2 0 0 0 0]", "nonuniform List<scalar> 108(%s)"
                       % " ".join("%g" % (0.25 * i) for i in range(108)), [
            ("inlet", zg), ("outlet", ["type fixedValue", "value uniform 0"]),
            ("walls", zg), ("nonCouple1", zg), ("nonCouple2", zg)] + nc),
        "U": fieldFile("volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (1 0.5 0)", [
            ("inlet", ["type fixedValue", "value uniform (1 0 0)"]),
            ("outlet", zg), ("walls", ["type noSlip"]), ("nonCouple1", zg), ("nonCouple2", zg)] + nc),
    }


def slab2d(shift):
    m = Mesh()
    a = m.block((0, 1), (0, 1), (0, 0.1), (4, 6, 1), (1, 1.4, 1))
    b = m.block((1, 2), (0, 1), (0, 0.1), (5, 4, 1), (0.7, 1, 1))
    m.arc(a, 1, 2, (1.05, 0.5, 0))
    m.arc(a, 5, 6, (1.05, 0.5, 0.1))
    m.arc(b, 0, 3, (1.05, 0.5, 0))
    m.arc(b, 4, 7, (1.05, 0.5, 0.1))
    m.face("inlet", "patch", a, "x0")
    m.face("outlet", "patch", b, "x1")
    walls(m, a, ("y0", "y1"))
    walls(m, b, ("y0", "y1"))
    for blk in (a, b):
        m.face("front", "empty", blk, "z0")
        m.face("back", "empty", blk, "z1")
    m.face("left", "patch", a, "x1")
    m.face("right", "patch", b, "x0")
    return m, "binary", ["-noOverwrite", "left", "right"], None


def dictCase(shift):
    m = Mesh()
    lo = m.block((0, 1), (0, 0.5), (0, 0.3), (3, 3, 2))
    up = m.stack(lo, 1, (3, 4, 2))
    rlo = m.block((1, 2), (shift / 2, 0.4), (0, 0.3), (2, 3, 3))
    rup = m.stack(rlo, 1, (2, 5, 3), (1, 1.5, 1))
    m.face("inlet", "patch", lo, "x0")
    m.face("inlet", "patch", up, "x0")
    m.face("outlet", "patch", rlo, "x1")
    m.face("outlet", "patch", rup, "x1")
    walls(m, lo, ("y0", "z0", "z1"))
    walls(m, up, ("y1", "z0", "z1"))
    walls(m, rlo, ("y0", "z0", "z1"))
    walls(m, rup, ("y1", "z0", "z1"))
    m.face("lowerA", "patch", lo, "x1")
    m.face("upperA", "patch", up, "x1")
    m.face("lowerB", "patch", rlo, "x0")
    m.face("upperB", "patch", rup, "x0")
    d = HEADER % "createNonConformalCouplesDict" + """fields no;

nonConformalCouples
{
    lower
    {
        patches         (lowerA lowerB);
        transform       none;
        moveUpdate      detect;
    }

    upper
    {
        owner
        {
            patch       upperA;
        }

        neighbour
        {
            patch       upperB;
            name        upperCouple;
        }
    }
}
"""
    return m, "ascii", [], d


def polar(r, deg, z):
    a = math.radians(deg)
    return (round(r * math.cos(a), 12), round(r * math.sin(a), 12), z)


def sector(m, r, t, z, cells, grading=(1, 1, 1)):
    """A hexahedron over radii r, angles t (degrees) and heights z, with
    arcs along its circular edges."""
    b = len(m.vertices)
    for k in (0, 1):
        for j, i in ((0, 0), (0, 1), (1, 1), (1, 0)):
            m.vertices.append(polar(r[i], t[j], z[k]))
    m.blocks.append(([b + i for i in range(8)], cells, grading))
    blk = len(m.blocks) - 1
    mid = 0.5 * (t[0] + t[1])
    for k in (0, 1):
        m.arc(blk, 4 * k + 0, 4 * k + 3, polar(r[0], mid, z[k]))
        m.arc(blk, 4 * k + 1, 4 * k + 2, polar(r[1], mid, z[k]))
    return blk


def rotational(shift):
    m = Mesh()
    # A 30 degree sector in two halves that do not match at 15 degrees;
    # its 0 and 30 degree sides are coupled by a rotation.
    a = sector(m, (0.5, 1), (0, 15), (0, 0.3), (4, 3, 2), (1.4, 1, 1))
    b = sector(m, (0.5, 1), (15, 30), (0, 0.3), (5, 2, 3))
    for blk in (a, b):
        walls(m, blk, ("x0", "x1", "z0", "z1"))
    m.face("side0", "patch", a, "y0")
    m.face("side30", "patch", b, "y1")
    m.face("midA", "patch", a, "y1")
    m.face("midB", "patch", b, "y0")
    d = HEADER % "createNonConformalCouplesDict" + """nonConformalCouples
{
    middle
    {
        patches         (midA midB);
    }

    periodic
    {
        patches         (side0 side30);
        transform       rotational;
        rotationAxis    (0 0 2);
        rotationCentre  (0 0 0);
        rotationAngle   -30;
    }
}
"""
    # setFields afterwards (a mesh with rotational non-conformal couples:
    # the stitcher's log), with extrapolatePatches forcing a fixedValue.
    zg = ["type zeroGradient"]
    files = {
        "alpha.water": fieldFile("volScalarField", "alpha.water", "[]", "uniform 0", [
            ("walls", ["type fixedValue", "value uniform 0"]),
            ('"side.*"', ["type calculated", "value uniform 0"]), ("midA", zg), ("midB", zg),
            ("nonConformalCyclic", ["type nonConformalCyclic"]), ("nonConformalError", ["type nonConformalError"])]),
        "system/setFieldsDict": HEADER % "setFieldsDict" + """defaultValues
{
    alpha.water 0;
}

zones
{
    lower
    {
        type        box;
        box         (-10 -10 -10) (10 10 0.15);
        values
        {
            alpha.water 1;
        }
    }
}

extrapolatePatches
{
    "wal.*"     ("alpha\\..*");
}
"""}
    return m, "ascii", [], d, files


def cyclicSector(shift):
    m = Mesh()
    inner = sector(m, (0.5, 0.75), (0, 30), (0, 0.3), (3, 4, 2), (1.3, 1, 1))
    outer = sector(m, (0.75, 1), (0, 30), (shift, 0.3 + shift), (2, 5, 3))
    for blk in (inner, outer):
        walls(m, blk, ("z0", "z1"))
    walls(m, inner, ("x0",))
    walls(m, outer, ("x1",))
    rot = "cyclic;\n        neighbourPatch %s;\n        transformType rotational;\n" \
          "        rotationAxis (0 0 1);\n        rotationCentre (0 0 0);\n        rotationAngle %s"
    for blk in (inner, outer):
        m.face("side0", rot % ("side30", "-30"), blk, "y0")
        m.face("side30", rot % ("side0", "30"), blk, "y1")
    m.face("nonCoupleIn", "patch", inner, "x1")
    m.face("nonCoupleOut", "patch", outer, "x0")
    return m, "ascii", ["nonCoupleIn", "nonCoupleOut"], None


FIELD = """FoamFile
{
    format      ascii;
    class       %s;
    location    "0";
    object      %s;
}

dimensions      %s;

internalField   %s;

boundaryField
{
%s}
"""


def fieldFile(cls, name, dims, internal, patches):
    body = "".join("    %s\n    {\n%s    }\n" % (p, "".join("        %s;\n" % e for e in es))
                   for p, es in patches)
    return FIELD % (cls, name, dims, internal, body)


def fieldsCase(shift):
    m, _, _, _, _ = curved(0)
    zg = ["type zeroGradient"]
    files = {
        "p": fieldFile("volScalarField", "p", "[0 2 -2 0 0 0 0]", "uniform 0", [
            ("inlet", ["type uniformTotalPressure", "p0 table ((0 10) (1 40))"]),
            ("outlet", ["type fixedValue", "value uniform 0"]),
            ("walls", zg), ("nonCouple1", zg), ("nonCouple2", zg)]),
        "U": fieldFile("volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)", [
            ("inlet", ["type fixedValue", "value uniform (1 0 0)"]),
            ("outlet", zg), ("walls", ["type noSlip"]), ("nonCouple1", zg), ("nonCouple2", zg)]),
        "k": fieldFile("volScalarField", "k", "[0 2 -2 0 0 0 0]", "uniform 0.1234567890123", [
            ("inlet", ["type fixedValue", "value uniform 0.375"]),
            ("outlet", ["type inletOutlet", "inletValue uniform 0.375", "value uniform 0.375"]),
            ("walls", zg), ("nonCouple1", zg), ("nonCouple2", zg)]),
        "nut": fieldFile("volScalarField", "nut", "[0 2 -1 0 0 0 0]", "uniform 0", [
            ("inlet", ["type calculated", "value uniform 0"]), ("outlet", ["type calculated", "value uniform 0"]),
            ("walls", ["type calculated", "value uniform 0"]), ("nonCouple1", zg), ("nonCouple2", zg)]),
    }
    d = HEADER % "createNonConformalCouplesDict" + """fields yes;

nonConformalCouples
{
    fan
    {
        owner
        {
            patch       nonCouple1;

            patchFields
            {
                p
                {
                    type        fanPressureJump;
                    patchType   nonConformalCyclic;
                    jump        uniform 0;
                    value       uniform 0;
                    jumpTable   polynomial (100 -2.5);
                }
            }
        }

        neighbour
        {
            patch       nonCouple2;

            patchFields
            {
                $../../owner/patchFields;
            }
        }
    }
}
"""
    return m, "ascii", [], d, files


def regionsCase(shift):
    # fluid: two unmatched blocks side by side; solid: a block to their
    # right; rod: a block over all of them (its bottom face meets the
    # fluid's and the solid's tops).
    fluid = Mesh()
    a = fluid.block((0, 1), (0, 1), (0, 0.3), (3, 4, 2))
    b = fluid.block((1, 2), (0, 1), (0, 0.3), (4, 3, 2), (1.3, 1, 1))
    fluid.face("inlet", "patch", a, "x0")
    walls(fluid, a, ("y0", "z0", "z1"))
    walls(fluid, b, ("y0", "z0", "z1"))
    fluid.face("aRight", "patch", a, "x1")
    fluid.face("bLeft", "patch", b, "x0")
    fluid.face("fluidRight", "wall", b, "x1")
    fluid.face("fluidTop", "wall", a, "y1")
    fluid.face("fluidTop", "wall", b, "y1")
    solid = Mesh()
    s = solid.block((2, 3), (0, 1), (0, 0.3), (2, 5, 3))
    walls(solid, s, ("x1", "y0", "z0", "z1"))
    solid.face("solidLeft", "wall", s, "x0")
    solid.face("solidTop", "wall", s, "y1")
    rod = Mesh()
    r = rod.block((0, 3), (1, 1.3), (0, 0.3), (7, 2, 3))
    walls(rod, r, ("x0", "x1", "y1", "z0", "z1"))
    rod.face("rodBottom", "wall", r, "y0")
    zg = ["type zeroGradient"]
    files = {
        "fluid": {"T": fieldFile("volScalarField", "T", "[0 0 0 1 0 0 0]", "uniform 300", [
            ("inlet", ["type fixedValue", "value uniform 310"]), ("walls", zg), ("aRight", zg), ("bLeft", zg),
            ("fluidRight", zg), ("fluidTop", zg)])},
        "solid": {"T": fieldFile("volScalarField", "T", "[0 0 0 1 0 0 0]", "uniform 0.12345678912", [
            ("walls", zg), ("solidLeft", zg), ("solidTop", zg)])},
        "rod": {"T": fieldFile("volScalarField", "T", "[0 0 0 1 0 0 0]", "uniform 320", [
            ("walls", zg), ("rodBottom", zg)])},
    }
    mapped = """
            patchFields
            {
                T
                {
                    type        fixedValue;
                    value       uniform 305;
                }
            }"""
    d = HEADER % "createNonConformalCouplesDict" + """fields yes;

nonConformalCouples
{
    inner
    {
        region          fluid;
        patches         (aRight bLeft);
    }

    fluidSolid
    {
        owner
        {
            region      fluid;
            patch       fluidRight;%s
        }

        neighbour
        {
            region      solid;
            patch       solidLeft;%s
        }
    }

    rodFluid
    {
        owner
        {
            region      rod;
            patch       rodBottom;%s
        }

        neighbour
        {
            region      fluid;
            patch       fluidTop;%s
        }
    }

    rodSolid
    {
        owner
        {
            region      rod;
            patch       rodBottom;%s
        }

        neighbour
        {
            region      solid;
            patch       solidTop;
            name        solidUnderRod;

            patchFields
            {
                $../../../rodFluid/neighbour/patchFields;
            }
        }
    }
}
""" % ((mapped,) * 5)
    return {"fluid": fluid, "solid": solid, "rod": rod}, "ascii", [], d, files


# decomposePar after createNonConformalCouples (hierarchical n).
DECOMPOSE = {"curved": (2, 2, 1), "dict": (2, 2, 1)}

# Then reconstructPar of a time 1 written into the processor directories
# (see time1).
RECONSTRUCT = {"curved"}

# Surface field types that are the patch's own (constraint) type.
CONSTRAINT = {"processor", "cyclic", "empty", "symmetryPlane", "wedge", "internal", "nonConformalCyclic",
              "nonConformalError", "nonConformalProcessorCyclic"}


def patchTypes(boundary):
    """(name, type) of each patch of an ASCII polyMesh/boundary file."""
    text = open(boundary).read()
    body = text[text.index("(", text.index("}")) + 1:text.rindex(")")]
    return re.findall(r"(\w+)\s*\{[^}]*?\btype\s+(\w+);", body)


def time1(case):
    """Time 1 in each processor directory: the time 0 fields, the mesh's
    points and polyFaces (a moving mesh's time) and a flux phi, uniform
    processor number + 1 everywhere, so the reconstruction shows which
    processor's value each face keeps and the neighbour side's sign flip."""
    procs = sorted(d for d in os.listdir(case) if d.startswith("processor"))
    for d in procs:
        pdir = os.path.join(case, d)
        t1 = os.path.join(pdir, "1")
        shutil.copytree(os.path.join(pdir, "0"), t1)
        for sub, f in (("polyMesh", "points"), ("fvMesh", "polyFaces")):
            os.makedirs(os.path.join(t1, sub), exist_ok=True)
            shutil.copy(os.path.join(pdir, "constant", sub, f), os.path.join(t1, sub, f))
        v = int(d[len("processor"):]) + 1
        bf = ""
        for name, t in patchTypes(os.path.join(pdir, "constant", "polyMesh", "boundary")):
            pt = t if t in CONSTRAINT else "calculated"
            value = "" if pt == "empty" else "        value           uniform %d;\n" % v
            bf += "    %s\n    {\n        type            %s;\n%s    }\n" % (name, pt, value)
        with open(os.path.join(t1, "phi"), "w") as f:
            f.write("FoamFile\n{\n    format      ascii;\n    class       surfaceScalarField;\n"
                    "    location    \"1\";\n    object      phi;\n}\n\ndimensions      [0 3 -1 0 0 0 0];\n\n"
                    "internalField   uniform %d;\n\nboundaryField\n{\n%s}\n" % (v, bf))

CASES = {"curved": curved, "slab2d": slab2d, "dict": dictCase, "rotational": rotational,
         "fields": fieldsCase, "regions": regionsCase, "cyclicSector": cyclicSector}


def main():
    if sys.argv[1] == "time1":
        time1(sys.argv[2])
        return
    out = sys.argv[1]
    shift = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
    for name, make in CASES.items():
        m, fmt, args, ncDict, *rest = make(shift)
        c = os.path.join(out, name)
        os.makedirs(os.path.join(c, "system"), exist_ok=True)
        os.makedirs(os.path.join(c, "constant"), exist_ok=True)
        with open(os.path.join(c, "system", "controlDict"), "w") as f:
            f.write(CONTROL % (fmt, 8 if name == "regions" else 6))
        if isinstance(m, dict):
            for region, rm in m.items():
                os.makedirs(os.path.join(c, "system", region), exist_ok=True)
                os.makedirs(os.path.join(c, "constant", region), exist_ok=True)
                with open(os.path.join(c, "system", region, "blockMeshDict"), "w") as f:
                    f.write(rm.text())
            with open(os.path.join(c, "regions"), "w") as f:
                f.write("".join(r + "\n" for r in m))
        else:
            with open(os.path.join(c, "system", "blockMeshDict"), "w") as f:
                f.write(m.text())
        if ncDict:
            with open(os.path.join(c, "system", "createNonConformalCouplesDict"), "w") as f:
                f.write(ncDict)
        for name0, text in (rest[0] if rest else {}).items():
            if isinstance(text, dict):  # a region's fields
                os.makedirs(os.path.join(c, "0", name0), exist_ok=True)
                for fname, ftext in text.items():
                    with open(os.path.join(c, "0", name0, fname), "w") as f:
                        f.write(ftext)
                continue
            if name0.startswith("system/"):  # a dictionary for a utility run afterwards
                with open(os.path.join(c, name0), "w") as f:
                    f.write(text)
                continue
            os.makedirs(os.path.join(c, "0"), exist_ok=True)
            with open(os.path.join(c, "0", name0), "w") as f:
                f.write(text)
        with open(os.path.join(c, "args"), "w") as f:
            f.write("".join(a + "\0" for a in args))
        if name in DECOMPOSE:
            n = DECOMPOSE[name]
            with open(os.path.join(c, "system", "decomposeParDict"), "w") as f:
                f.write(HEADER % "decomposeParDict" + "numberOfSubdomains %d;\n\nmethod          hierarchical;\n\n"
                        "hierarchicalCoeffs\n{\n    n               (%d %d %d);\n    order           xyz;\n}\n"
                        % (n[0] * n[1] * n[2], n[0], n[1], n[2]))
            open(os.path.join(c, "decompose"), "w").close()
        if name in RECONSTRUCT:
            open(os.path.join(c, "reconstruct"), "w").close()


if __name__ == "__main__":
    main()
