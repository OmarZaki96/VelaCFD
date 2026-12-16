#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Synthetic multi-region OpenFOAM Foundation case for the foundationParRegions gate.

make_foundation_par_region_cases.py <dir> [solid cells in x] writes <dir>/case:
a fluid channel (regionSolvers fluid) over a solid slab (heater), each with
its own blockMeshDict (system/<region>/blockMeshDict), fields in 0/<region>
(an extrapolatedCalculated patch in each, as splitMeshRegions writes
cellToRegion) and a simple 3-processor decomposition.
"""
import os
import sys

HEAD = "FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    \"%s\";\n    object      %s;\n}\n\n"


def write(path, cls, loc, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEAD % (cls, loc, os.path.basename(path)) + text)


def field(cls, dims, internal, patches):
    s = "dimensions      %s;\n\ninternalField   %s;\n\nboundaryField\n{\n" % (dims, internal)
    for name, body in patches:
        s += "    %s\n    {\n%s    }\n" % (name, "".join("        %s;\n" % b for b in body))
    return s + "}\n"


def block(y0, y1, nx, ny, patches):
    return ("vertices\n(\n    (0 %s 0) (1 %s 0) (1.1 %s 0) (0 %s 0)\n"
            "    (0 %s 0.1) (1 %s 0.1) (1.1 %s 0.1) (0 %s 0.1)\n);\n\n"
            % (y0, y0, y1, y1, y0, y0, y1, y1)
            + "blocks\n(\n    hex (0 1 2 3 4 5 6 7) (%d %d 2) simpleGrading (1.3 1 1)\n);\n\n" % (nx, ny)
            + "boundary\n(\n" + "".join("    %s { type %s; faces (%s); }\n" % p for p in patches) + ");\n")


def main():
    root = os.path.join(sys.argv[1], "case")
    nxs = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    write(f"{root}/system/controlDict", "dictionary", "system",
          "application     foamMultiRun;\n\nregionSolvers\n{\n    fluid           fluid;\n"
          "    heater          solid;\n}\n\nstartFrom       startTime;\nstartTime       0;\n"
          "stopAt          endTime;\nendTime         1;\ndeltaT          0.5;\nwriteControl    timeStep;\n"
          "writeInterval   1;\nwriteFormat     ascii;\nwritePrecision  8;\nwriteCompression off;\n"
          "timeFormat      general;\ntimePrecision   6;\n")
    write(f"{root}/system/decomposeParDict", "dictionary", "system",
          "numberOfSubdomains 3;\n\nmethod          simple;\n\nsimpleCoeffs\n{\n    n               (3 1 1);\n}\n")
    for r in ("fluid", "heater"):
        write(f"{root}/system/{r}/fvSchemes", "dictionary", f"system/{r}", "")
        write(f"{root}/system/{r}/fvSolution", "dictionary", f"system/{r}", "")
    write(f"{root}/system/fluid/blockMeshDict", "dictionary", "system/fluid", block(
        0.2, 0.5, 12, 4,
        [("inlet", "patch", "(0 4 7 3)"), ("outlet", "patch", "(2 6 5 1)"), ("top", "wall", "(3 7 6 2)"),
         ("fluid_to_heater", "wall", "(1 5 4 0)"), ("sides", "patch", "(0 3 2 1) (4 5 6 7)")]))
    write(f"{root}/system/heater/blockMeshDict", "dictionary", "system/heater", block(
        0, 0.2, nxs, 3,
        [("heater_to_fluid", "wall", "(3 7 6 2)"), ("bottom", "wall", "(1 5 4 0)"),
         ("ends", "wall", "(0 4 7 3) (2 6 5 1)"), ("sides", "patch", "(0 3 2 1) (4 5 6 7)")]))
    fp = ["inlet", "outlet", "top", "fluid_to_heater", "sides"]
    write(f"{root}/0/fluid/T", "volScalarField", "0/fluid", field(
        "volScalarField", "[0 0 0 1 0 0 0]", "uniform 300",
        [("inlet", ["type fixedValue", "value uniform 290"]), ("outlet", ["type zeroGradient"]),
         ("top", ["type zeroGradient"]), ("fluid_to_heater", ["type calculated", "value uniform 300"]),
         ("sides", ["type zeroGradient"])]))
    write(f"{root}/0/fluid/U", "volVectorField", "0/fluid", field(
        "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (1 0 0)",
        [("inlet", ["type fixedValue", "value uniform (1 0 0)"]), ("outlet", ["type zeroGradient"]),
         ("top", ["type noSlip"]), ("fluid_to_heater", ["type noSlip"]), ("sides", ["type slip"])]))
    write(f"{root}/0/fluid/cellToRegion", "volScalarField", "0/fluid", field(
        "volScalarField", "[0 0 0 0 0 0 0]", "uniform 1",
        [(p, ["type extrapolatedCalculated", "value uniform 0"]) if p == "fluid_to_heater"
         else (p, ["type zeroGradient"]) for p in fp]))
    hp = ["heater_to_fluid", "bottom", "ends", "sides"]
    write(f"{root}/0/heater/T", "volScalarField", "0/heater", field(
        "volScalarField", "[0 0 0 1 0 0 0]", "uniform 350",
        [("heater_to_fluid", ["type calculated", "value uniform 340"]), ("bottom", ["type fixedValue",
         "value uniform 400"]), ("ends", ["type zeroGradient"]), ("sides", ["type zeroGradient"])]))
    write(f"{root}/0/heater/cellToRegion", "volScalarField", "0/heater", field(
        "volScalarField", "[0 0 0 0 0 0 0]", "uniform 2",
        [(p, ["type extrapolatedCalculated", "value uniform 0"]) if p == "heater_to_fluid"
         else (p, ["type zeroGradient"]) for p in hp]))


if __name__ == "__main__":
    main()
