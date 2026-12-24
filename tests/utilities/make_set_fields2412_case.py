#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""A synthetic OpenFOAM v2412 case for setFields: two 2-D blocks joined by a
non-conformal cyclicAMI couple (7 faces against 4), fields alpha.water
(alphaContactAngle walls, read as a generic patch field, and inletOutlet),
p_rgh (fixedFluxPressure walls, totalPressure top), U and T (an #include'd
initial-conditions file), and a setFieldsDict with defaults, a box and a
sphere of cells and a box of faces that also catches internal faces.
`control` widens the sphere (the must-fail control).

Usage: make_set_fields2412_case.py <case> [control]
"""
import os, sys
case = sys.argv[1]
control = len(sys.argv) > 2 and sys.argv[2] == "control"
H = r"""/*--------------------------------*- C++ -*----------------------------------*\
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
    class       %s;
    object      %s;
}

"""
def w(path, cls, body):
    p = os.path.join(case, path); os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, "w").write(H % (cls, os.path.basename(path)) + body)
w("system/controlDict", "dictionary", """application interFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6;
""")
w("system/fvSchemes", "dictionary", "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n")
w("system/fvSolution", "dictionary", "solvers {}\n")
w("system/blockMeshDict", "dictionary", """scale 1;
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)
    (1 0 0) (2.2 0 0) (2.2 1 0) (1 1 0) (1 0 0.1) (2.2 0 0.1) (2.2 1 0.1) (1 1 0.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (6 7 1) simpleGrading (1 1.5 1)
    hex (8 9 10 11 12 13 14 15) (5 4 1) simpleGrading (1 1 1)
);
boundary
(
    walls { type wall; faces ((0 4 7 3) (0 1 5 4) (8 12 13 9) (9 13 14 10)); }
    top { type patch; faces ((3 7 6 2) (11 10 14 15)); }
    amiA { type cyclicAMI; neighbourPatch amiB; transform noOrdering; faces ((1 2 6 5)); }
    amiB { type cyclicAMI; neighbourPatch amiA; transform noOrdering; faces ((8 11 15 12)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 9 10 11) (12 15 14 13)); }
);
""")
w("system/setFieldsDict", "dictionary", ("""defaultFieldValues
(
    volScalarFieldValue alpha.water 0
    volVectorFieldValue U (0 0 0)
    volScalarFieldValue T 300
);
regions
(
    boxToCell
    {
        box (0.3 0 -1) (1.7 0.55 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 1
            volVectorFieldValue U (0.25 -0.5 0)
        );
    }
    sphereToCell
    {
        origin (1.1 0.5 0.05);
        radius %s;
        fieldValues ( volScalarFieldValue T 351.25 volScalarFieldValue p_rgh 1000 );
    }
    boxToFace
    {
        box (-1 -1 -1) (0.6 0.4 1);
        fieldValues ( volScalarFieldValue p_rgh 2500 );
    }
);
""") % ("0.45" if control else "0.35"))
B = """    walls
    {
        %s
    }
    top
    {
        %s
    }
    amiA
    {
        type            cyclicAMI;
    }
    amiB
    {
        type            cyclicAMI;
    }
    frontAndBack
    {
        type            empty;
    }
"""
w("0/alpha.water", "volScalarField", "dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n" + B % (
  "type alphaContactAngle;\n        thetaProperties ((water air) 90 0 0 0);\n        limit gradient;\n        value uniform 0;",
  "type inletOutlet;\n        inletValue uniform 0;\n        value uniform 0;") + "}\n")
w("0/p_rgh", "volScalarField", "dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n" + B % (
  "type fixedFluxPressure;\n        value uniform 0;", "type totalPressure;\n        p0 uniform 0;\n        value uniform 0;") + "}\n")
w("0/U", "volVectorField", "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n" + B % (
  "type noSlip;", "type pressureInletOutletVelocity;\n        value uniform (0 0 0);") + "}\n")
w("0/include/ic", "dictionary", "Tinit 300;\nTwall 310;\n")
w("0/T", "volScalarField", "#include \"include/ic\"\n\ndimensions [0 0 0 1 0 0 0];\ninternalField uniform $Tinit;\nboundaryField\n{\n" + B % (
  "type fixedValue;\n        value uniform $Twall;", "type zeroGradient;") + "}\n")
