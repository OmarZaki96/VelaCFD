#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Writes the DSMC test cases of foundation_dsmc_validation.sh in the
# OpenFOAM 13 layout (legacy dsmcFoam: no `application` in the controlDict,
# function objects in system/functions with a bare fieldAverage field list):
#
#   box       3-D box: a FreeStream inlet, an open outlet and hot
#             MaxwellianThermal walls; argon and nitrogen
#             (Larsen-Borgnakke VHS: internal energy exchange)
#   slab      2-D slab (empty front and back): FreeStream inflow over a hot
#             wall, open top and outlet; nitrogen and oxygen. The parcels sit
#             on the mid-plane, so the collision sub-cells depend on the last
#             bit of every position.
#   periodic  a box periodic in x and y (cyclic), specular walls in z, no
#             inflow, VHS collisions
#
# Usage: foundation_dsmc_case.py <case> <out dir>
import os
import shutil
import sys

name, out = sys.argv[1:3]
shutil.rmtree(out, ignore_errors=True)
for d in ("0", "constant", "system"):
    os.makedirs(f"{out}/{d}")


def header(cls, obj):
    return f"FoamFile\n{{\n    format      ascii;\n    class       {cls};\n    object      {obj};\n}}\n\n"


def write(path, cls, obj, body):
    with open(f"{out}/{path}", "w") as f:
        f.write(header(cls, obj) + body)


# Case settings: mesh (vertices, cells, patch faces), gas, models, flow.
if name == "box":
    L, H, W = 0.06, 0.04, 0.04
    cells = (6, 4, 4)
    patches = [
        ("inlet", "patch", "(0 4 7 3)"),
        ("outlet", "patch", "(1 2 6 5)"),
        ("walls", "wall", "(0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)"),
    ]
    gas = {"Ar": (66.3e-27, 4.11e-10, 0, 0.81), "N2": (46.5e-27, 4.17e-10, 2, 0.74)}
    density = {"Ar": 0.6e20, "N2": 0.4e20}
    nEq, deltaT, steps = 6e12, 1e-6, 40
    wall, binary, inflow = "MaxwellianThermal", "LarsenBorgnakkeVariableHardSphere", "FreeStream"
    inletU, inletT, wallT, initT, initU = (1200, 0, 0), 290, 410, 290, (1200, 0, 0)
elif name == "slab":
    L, H, W = 0.1, 0.05, 0.005
    cells = (20, 10, 1)
    patches = [
        ("inlet", "patch", "(0 4 7 3)"),
        ("open", "patch", "(1 2 6 5) (3 7 6 2)"),
        ("plate", "wall", "(0 1 5 4)"),
        ("frontAndBack", "empty", "(0 3 2 1) (4 5 6 7)"),
    ]
    gas = {"N2": (46.5e-27, 4.17e-10, 2, 0.74), "O2": (53.12e-27, 4.07e-10, 2, 0.77)}
    density = {"N2": 0.62e20, "O2": 0.18e20}
    nEq, deltaT, steps = 1.4e12, 2e-6, 40
    wall, binary, inflow = "MaxwellianThermal", "LarsenBorgnakkeVariableHardSphere", "FreeStream"
    inletU, inletT, wallT, initT, initU = (1500, 0, 0), 260, 520, 260, (1500, 0, 0)
elif name == "periodic":
    L, H, W = 0.04, 0.04, 0.03
    cells = (4, 4, 3)
    patches = [
        ("x0", "cyclic", "(0 4 7 3)", "x1"),
        ("x1", "cyclic", "(1 2 6 5)", "x0"),
        ("y0", "cyclic", "(0 1 5 4)", "y1"),
        ("y1", "cyclic", "(3 7 6 2)", "y0"),
        ("walls", "wall", "(0 3 2 1) (4 5 6 7)"),
    ]
    gas = {"Ar": (66.3e-27, 4.11e-10, 0, 0.81)}
    density = {"Ar": 1.2e20}
    nEq, deltaT, steps = 4e12, 1e-6, 20
    wall, binary, inflow = "SpecularReflection", "VariableHardSphere", "none"
    inletU, inletT, wallT, initT, initU = (0, 0, 0), 300, 300, 330, (250, -120, 40)
else:
    sys.exit(f"unknown case {name}")

verts = [(0, 0, 0), (L, 0, 0), (L, H, 0), (0, H, 0), (0, 0, W), (L, 0, W), (L, H, W), (0, H, W)]
bnd = ""
for p in patches:
    extra = f" neighbourPatch {p[3]};" if p[1] == "cyclic" else ""
    bnd += f"    {p[0]} {{ type {p[1]};{extra} faces ({p[2]}); }}\n"
write("system/blockMeshDict", "dictionary", "blockMeshDict",
      "vertices (" + " ".join("(%g %g %g)" % v for v in verts) + ");\n"
      f"blocks ( hex (0 1 2 3 4 5 6 7) ({cells[0]} {cells[1]} {cells[2]}) simpleGrading (1 1 1) );\n"
      f"boundary\n(\n{bnd});\n")

write("system/controlDict", "dictionary", "controlDict",
      "startFrom latestTime;\nstartTime 0;\nstopAt endTime;\n"
      f"endTime {steps * deltaT!r};\ndeltaT {deltaT!r};\n"
      f"writeControl timeStep;\nwriteInterval {steps};\n"
      "purgeWrite 0;\nwriteFormat ascii;\nwritePrecision 17;\nwriteCompression off;\n"
      "timeFormat general;\ntimePrecision 6;\nrunTimeModifiable false;\nadjustTimeStep no;\n")
write("system/fvSchemes", "dictionary", "fvSchemes",
      "ddtSchemes { default none; }\ngradSchemes { default none; }\ndivSchemes { default none; }\n"
      "laplacianSchemes { default none; }\ninterpolationSchemes { default none; }\nsnGradSchemes { default none; }\n")
write("system/fvSolution", "dictionary", "fvSolution", "")
write("system/functions", "dictionary", "functions",
      "average\n{\n    #includeEtc \"caseDicts/functions/fields/fieldAverage.cfg\"\n"
      "    fields ( rhoN rhoM dsmcRhoN momentum linearKE internalE iDof q fD );\n}\n\n"
      "derived\n{\n    type dsmcFields;\n    libs (\"liblagrangianFunctionObjects.so\");\n    writeControl writeTime;\n}\n")

species = " ".join(gas)
molecules = "".join(
    f"    {k}\n    {{\n        mass {m!r};\n        diameter {d!r};\n        internalDegreesOfFreedom {i};\n"
    f"        omega {o!r};\n    }}\n" for k, (m, d, i, o) in gas.items())
dens = "".join(f"        {k} {v!r};\n" for k, v in density.items())
coeffs = ""
if binary == "LarsenBorgnakkeVariableHardSphere":
    coeffs = f"{binary}Coeffs\n{{\n    Tref 280;\n    relaxationCollisionNumber 4.5;\n}}\n"
else:
    coeffs = f"{binary}Coeffs\n{{\n    Tref 280;\n}}\n"
if inflow == "FreeStream":
    coeffs += f"FreeStreamCoeffs\n{{\n    numberDensities\n    {{\n{dens}    }};\n}}\n"
write("constant/dsmcProperties", "dictionary", "dsmcProperties",
      f"nEquivalentParticles {nEq!r};\nWallInteractionModel {wall};\nBinaryCollisionModel {binary};\n"
      f"InflowBoundaryModel {inflow};\n{coeffs}typeIdList ({species});\n"
      f"moleculeProperties\n{{\n{molecules}}}\n")
write("system/dsmcInitialiseDict", "dictionary", "dsmcInitialiseDict",
      f"numberDensities\n{{\n{dens}}};\ntemperature {initT};\nvelocity ({initU[0]} {initU[1]} {initU[2]});\n")


def field(obj, cls, dims, internal, rules):
    bf = ""
    for p in patches:
        n, t = p[0], p[1]
        if t in ("empty", "cyclic"):
            bf += f"    {n} {{ type {t}; }}\n"
        else:
            bf += f"    {n} {{ {rules(n, t)} }}\n"
    write(f"0/{obj}", cls, obj, f"dimensions {dims};\ninternalField uniform {internal};\nboundaryField\n{{\n{bf}}}\n")


vec = lambda v: "(%g %g %g)" % v
field("boundaryT", "volScalarField", "[0 0 0 1 0 0 0]", "0",
      lambda n, t: f"type fixedValue; value uniform {wallT if t == 'wall' else inletT};")
field("boundaryU", "volVectorField", "[0 1 -1 0 0 0 0]", "(0 0 0)",
      lambda n, t: "type noSlip;" if t == "wall" else f"type fixedValue; value uniform {vec(inletU)};")
for obj, cls, dims in (
        ("rhoN", "volScalarField", "[0 -3 0 0 0 0 0]"), ("rhoM", "volScalarField", "[1 -3 0 0 0 0 0]"),
        ("dsmcRhoN", "volScalarField", "[0 -3 0 0 0 0 0]"), ("linearKE", "volScalarField", "[1 -1 -2 0 0 0 0]"),
        ("internalE", "volScalarField", "[1 -1 -2 0 0 0 0]"), ("iDof", "volScalarField", "[0 -3 0 0 0 0 0]"),
        ("q", "volScalarField", "[1 0 -3 0 0 0 0]"), ("momentum", "volVectorField", "[1 -2 -1 0 0 0 0]"),
        ("fD", "volVectorField", "[1 -1 -2 0 0 0 0]")):
    zero = "(0 0 0)" if cls == "volVectorField" else "0"
    field(obj, cls, dims, zero,
          lambda n, t, zero=zero: f"type calculated; value uniform {zero};" if t == "wall" else "type zeroGradient;")
