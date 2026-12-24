#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""The synthetic OpenFOAM 13 case of the setAtmBoundaryLayer13 gate: a
graded, slightly tilted box (blockMesh) with an inlet (atmBoundaryLayerInlet
*), a ground wall, a stack inlet patch on the ground, an outlet and
symmetry sides and a top patch (stack-like inlets). U and epsilon are plain files, k only k.orig; the
inlet patches #include the setAtmBoundaryLayerDict as the stackPlume
tutorial does ("${${FOAM_CASE}/system/...") and as "$FOAM_CASE/system/...".
system/atmLowerDict is a second dictionary (-dict) with Ulower, kLower,
epsilonLower, a ground above the lowest cells and another flow direction.

Usage: make_set_atm_boundary_layer_case.py <out> [Uref]
"""
import os
import sys

HEADER = """FoamFile
{
    format      ascii;
    class       %s;
    location    "%s";
    object      %s;
}

"""


def main():
    out = sys.argv[1]
    uref = sys.argv[2] if len(sys.argv) > 2 else "5.0"
    for d in ("system", "0", "constant"):
        os.makedirs(os.path.join(out, d), exist_ok=True)
    files = {}
    files["system/controlDict"] = HEADER % ("dictionary", "system", "controlDict") + """solver          fluid;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         10;
deltaT          0.05;
writeControl    runTime;
writeInterval   1;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
"""
    files["system/blockMeshDict"] = HEADER % ("dictionary", "system", "blockMeshDict") + """convertToMeters 1;

vertices
(
    (0 -20 0) (100 -20 3) (100 20 3) (0 20 0)
    (0 -20 50) (100 -20 53) (100 20 53) (0 20 50)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (8 4 6) simpleGrading (1 1 4)
);

boundary
(
    inletWind { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    ground { type wall; faces ((0 3 2 1)); }
    sides { type symmetry; faces ((0 1 5 4) (3 7 6 2)); }
    top { type patch; faces ((4 5 6 7)); }
);
"""
    files["system/setAtmBoundaryLayerDict"] = HEADER % ("dictionary", "system", "setAtmBoundaryLayerDict") + """flowDir         (1 0 0);
zDir            (0 0 1);
Uref            %s;
Zref            5.0;
z0              uniform 0.01;
zGround         uniform 0.0;
""" % uref
    files["system/atmLowerDict"] = HEADER % ("dictionary", "system", "atmLowerDict") + """flowDir         (2 0.5 0);
zDir            (0.05 0 1);
kappa           0.4;
Cmu             0.085;
Uref            %s;
Zref            10;
z0              uniform 0.3;
zGround         uniform 4.5;
Ulower          0.25;
kLower          0.01;
epsilonLower    0.002;
""" % uref
    inc1 = '        #include        "${${FOAM_CASE}/system/setAtmBoundaryLayerDict"\n'
    inc2 = '        #include        "$FOAM_CASE/system/setAtmBoundaryLayerDict"\n'
    files["0/U"] = HEADER % ("volVectorField", "0", "U") + """dimensions      [0 1 -1 0 0 0 0];

internalField   uniform (5 0 0);

boundaryField
{
    inletWind
    {
        type            atmBoundaryLayerInletVelocity;
%s        value           uniform (5 0 0);
    }
    outlet
    {
        type            freestreamVelocity;
        freestreamValue uniform (0 0 0);
        value           $internalField;
    }
    ground
    {
        type            noSlip;
    }
    sides
    {
        type            symmetry;
    }
    top
    {
        type            flowRateInletVelocity;
        meanVelocity    constant 2;
        value           $internalField;
    }
}
""" % inc1
    files["0/k.orig"] = HEADER % ("volScalarField", "0", "k") + """kWind 0.375;

dimensions      [0 2 -2 0 0 0 0];

internalField   uniform $kWind;

boundaryField
{
    inletWind
    {
        type            atmBoundaryLayerInletK;
%s        value           uniform $kWind;
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform $kWind;
        value           uniform $kWind;
    }
    wall
    {
        type            kqRWallFunction;
        value           uniform $kWind;
    }
    sides
    {
        type            symmetry;
    }
    top
    {
        type            turbulentIntensityKineticEnergyInlet;
        intensity       0.05;
        value           uniform 1.5;
    }
}
""" % inc2
    files["0/epsilon"] = HEADER % ("volScalarField", "0", "epsilon") + """dimensions      [0 2 -3 0 0 0 0];

internalField   uniform 0.01;

boundaryField
{
    inletWind
    {
        type            atmBoundaryLayerInletEpsilon;
%s        value           uniform 0.01;
    }
    outlet
    {
        type            inletOutlet;
        inletValue      uniform 0.01;
        value           uniform 0.01;
    }
    ground
    {
        type            epsilonWallFunction;
        value           uniform 0.01;
    }
    sides
    {
        type            symmetry;
    }
    top
    {
        type            turbulentMixingLengthDissipationRateInlet;
        mixingLength    0.049;
        value           uniform 0.01;
    }
}
""" % inc1
    for name, text in files.items():
        with open(os.path.join(out, name), "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
