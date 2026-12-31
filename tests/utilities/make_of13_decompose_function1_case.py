#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""The case of of13_decompose_function1_validation.sh: a 6x6 2-D channel in
OpenFOAM 13 layout (no controlDict libs) with the patch conditions of the
aeratedStirredTankMRF tutorial: U with flowRateInletVelocity whose
volumetricFlowRate is a scale Function1 (a linearRamp scale, a value with a
unit), MRFslip walls and a rotatingWallVelocity top (omega in rpm) without
values; U.b with MRFnoSlip walls; p_rgh with a prghPressure outlet; omega
with omegaWallFunction walls (generic in OpenFOAM 13's decomposePar, so
written as read). Usage: make_of13_decompose_function1_case.py <dir>
[value] [rpm] (the flow rate in m^3/min, default 1.12; omega in rpm,
default 500: the must-fail controls change them)."""
import sys, os, math
d = sys.argv[1]
q = sys.argv[2] if len(sys.argv) > 2 else '1.12'
rpm = sys.argv[3] if len(sys.argv) > 3 else '500'
B = '''/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  13
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
'''
def w(p, cls, obj, body, loc=None):
    os.makedirs(os.path.dirname(os.path.join(d, p)), exist_ok=True)
    open(os.path.join(d, p), 'w').write(B + 'FoamFile\n{\n    format      ascii;\n    class       %s;\n%s    object      %s;\n}\n\n' % (cls, '    location    "%s";\n' % loc if loc else '', obj) + body)
w('system/controlDict', 'dictionary', 'controlDict', 'application foamRun;\nsolver multiphaseEuler;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 17;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n')
w('system/fvSchemes', 'dictionary', 'fvSchemes', 'ddtSchemes{default Euler;}\ngradSchemes{default Gauss linear;}\ndivSchemes{default none;}\nlaplacianSchemes{default Gauss linear corrected;}\ninterpolationSchemes{default linear;}\nsnGradSchemes{default corrected;}\n')
w('system/fvSolution', 'dictionary', 'fvSolution', 'solvers{}\n')
w('system/decomposeParDict', 'dictionary', 'decomposeParDict', 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (1 2 1); }\n')
w('system/blockMeshDict', 'dictionary', 'blockMeshDict', '''vertices ((0 0 0) (1 0 0) (1.3 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1.3 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (6 6 1) simpleGrading (1 1 1));
boundary (
 inlet {type patch; faces ((0 4 7 3));}
 outlet {type patch; faces ((1 2 6 5));}
 top {type wall; faces ((3 7 6 2));}
 walls {type wall; faces ((0 1 5 4));}
 frontBack {type empty; faces ((0 3 2 1) (4 5 6 7));}
);
''')
vals = ['(%.17g %.17g %.17g)' % (math.sin(1.3 * k + 0.2), math.cos(0.9 * k), 0.01 * k) for k in range(36)]
vec = 'dimensions [0 1 -1 0 0 0 0];\n\ninternalField nonuniform List<vector> 36\n(\n%s\n)\n;\n\n' % '\n'.join(vals)
w('constant/rotatingZoneProperties', 'dictionary', 'rotatingZoneProperties', 'origin (0 0 0);\naxis (0 0 -1);\nomega %s [rpm];\n' % rpm)
w('0/U', 'volVectorField', 'U', vec + '''boundaryField
{
    inlet
    {
        type flowRateInletVelocity;
        volumetricFlowRate
        {
            type scale;
            scale { type linearRamp; start 0.5; duration 0.1; }
            value %s [m^3/min];
        }
        value uniform (0 0 0);
    }
    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }
    top
    {
        type rotatingWallVelocity;
        #include "$FOAM_CASE/constant/rotatingZoneProperties"
        value uniform (0 0 0);
    }
    walls { type MRFslip; }
    frontBack { type empty; }
}
''' % q, '0')
w('0/U.b', 'volVectorField', 'U.b', vec + '''boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    top { type MRFnoSlip; value uniform (0 0 0); }
    walls { type MRFnoSlip; }
    frontBack { type empty; }
}
''', '0')
sc = 'internalField nonuniform List<scalar> 36\n(\n%s\n)\n;\n\n' % '\n'.join('%.17g' % (1e5 + 3 * k) for k in range(36))
w('0/p_rgh', 'volScalarField', 'p_rgh', 'dimensions [1 -1 -2 0 0 0 0];\n\n' + sc + '''boundaryField
{
    inlet { type fixedFluxPressure; value uniform 1e5; }
    outlet { type prghPressure; p uniform 1e5; value uniform 1e5; }
    top { type fixedFluxPressure; }
    walls { type fixedFluxPressure; value uniform 1e5; }
    frontBack { type empty; }
}
''', '0')
om = 'internalField nonuniform List<scalar> 36\n(\n%s\n)\n;\n\n' % '\n'.join('%.17g' % (1 + 0.1 * k) for k in range(36))
w('0/omega', 'volScalarField', 'omega', 'dimensions [0 0 -1 0 0 0 0];\n\n' + om + '''boundaryField
{
    inlet { type fixedValue; value uniform 2; }
    outlet { type inletOutlet; inletValue uniform 1; value uniform 1; }
    top { type omegaWallFunction; value uniform 1; }
    walls { type omegaWallFunction; blended true; value uniform 1.5; }
    frontBack { type empty; }
}
''', '0')
