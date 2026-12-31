#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""The case of of14_decompose_forms_validation.sh: a 6x6 2-D channel in
OpenFOAM 14 layout whose U has pressureInletOutletVelocity patches without
a value (inflow and outflow faces), with and without tangentialVelocity, and
one with a value; omega (turbulentOmega inlet, omegaWallFunction walls
without beta1, written before type with the patch-internal value), alphat
(a patch type from a library named by `libs`, written with the list size)
and T (mappedValue of alphat with samePatch, written as neighbourRegion and
neighbourPatch). Usage: make_of14_decompose_forms_case.py <dir> [flip|run]
(flip: the internal x velocity reversed, the must-fail control; run: also
the files for two SIMPLE iterations of incompressibleFluid, laminar, with
the U and p of the decomposed case)."""
import sys, os, math
d=sys.argv[1]; flip=len(sys.argv)>2 and sys.argv[2]=='flip'; runnable=len(sys.argv)>2 and sys.argv[2]=='run'
B='''/*--------------------------------*- C++ -*----------------------------------*\\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | Website:  https://openfoam.org
    \\\\  /    A nd           | Version:  14
     \\\\/     M anipulation  |
\\*---------------------------------------------------------------------------*/
'''
def w(p,cls,obj,body,loc=None):
    os.makedirs(os.path.dirname(os.path.join(d,p)),exist_ok=True)
    open(os.path.join(d,p),'w').write(B+'FoamFile\n{\n    format      ascii;\n    class       %s;\n%s    object      %s;\n}\n\n'%(cls,'    location    "%s";\n'%loc if loc else '',obj)+body)
w('system/controlDict','dictionary','controlDict','application foamRun;\nsolver incompressibleFluid;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 17;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n')
w('system/fvSchemes','dictionary','fvSchemes','ddtSchemes{default steadyState;}\ngradSchemes{default Gauss linear;}\ndivSchemes{default none;}\nlaplacianSchemes{default Gauss linear corrected;}\ninterpolationSchemes{default linear;}\nsnGradSchemes{default corrected;}\n')
w('system/fvSolution','dictionary','fvSolution','solvers{}\n')
w('system/decomposeParDict','dictionary','decomposeParDict','numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n')
w('system/blockMeshDict','dictionary','blockMeshDict','''vertices ((0 0 0) (1 0 0) (1.3 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1.3 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (6 6 1) simpleGrading (1 1 1));
boundary (
 inlet {type patch; faces ((0 4 7 3));}
 outlet1 {type patch; faces ((1 2 6 5));}
 outlet2 {type patch; faces ((3 7 6 2));}
 walls {type wall; faces ((0 1 5 4));}
 frontBack {type empty; faces ((0 3 2 1) (4 5 6 7));}
);
''')
vals=[]
for j in range(6):
    for i in range(6):
        s=-1 if flip else 1
        vals.append((s*math.sin(1.3*i+0.7*j+0.2), math.cos(0.9*i-1.1*j)+0.05*j, 0.01*(i-j)))
body='dimensions [0 1 -1 0 0 0 0];\n\ninternalField nonuniform List<vector> %d\n(\n%s\n)\n;\n\n'%(len(vals),'\n'.join('(%.17g %.17g %.17g)'%v for v in vals))
body+='''boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet1 { type pressureInletOutletVelocity; }
    outlet2 { type pressureInletOutletVelocity; tangentialVelocity uniform (0.3 0.2 0.1); }
    walls { type pressureInletOutletVelocity; value uniform (0 0 0); }
    frontBack { type empty; }
}
'''
w('0/U','volVectorField','U',body,'0')

sc='dimensions [0 0 -1 0 0 0 0];\n\ninternalField nonuniform List<scalar> 36\n(\n%s\n)\n;\n\n'%'\n'.join('%.17g'%(1+0.1*k) for k in range(36))
w('0/omega','volScalarField','omega',sc+'''boundaryField
{
    inlet { type turbulentOmega; mixingLength 0.01; k k; value uniform 2; }
    outlet1 { type zeroGradient; }
    outlet2 { type zeroGradient; }
    walls { type omegaWallFunction; blended true; value uniform 0.5; }
    frontBack { type empty; }
}
''','0')
w('0/alphat','volScalarField','alphat','dimensions [1 -1 -1 0 0 0 0];\n\ninternalField uniform 0;\n\n'+'''boundaryField
{
    inlet { type calculated; value uniform 0; }
    outlet1 { type calculated; value uniform 0; }
    outlet2 { type calculated; value uniform 0; }
    walls { type alphatPhaseChangeWallFunction; libs ("libmultiphaseEulerFvModels.so"); value uniform 0; }
    frontBack { type empty; }
}
''','0')
w('0/T','volScalarField','T','dimensions [0 0 0 1 0 0 0];\n\ninternalField uniform 300;\n\n'+'''boundaryField
{
    inlet { type fixedValue; value uniform 300; }
    outlet1 { type zeroGradient; }
    outlet2 { type mappedValue; samePatch yes; field alphat; value uniform 300; }
    walls { type zeroGradient; }
    frontBack { type empty; }
}
''','0')

if runnable:
    w('system/controlDict','dictionary','controlDict','application foamRun;\nsolver incompressibleFluid;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 2;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 17;\nwriteCompression off;\ntimeFormat general;\ntimePrecision 6;\n')
    w('system/fvSchemes','dictionary','fvSchemes','ddtSchemes{default steadyState;}\ngradSchemes{default Gauss linear;}\ndivSchemes{default none; div(phi,U) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear;}\nlaplacianSchemes{default Gauss linear corrected;}\ninterpolationSchemes{default linear;}\nsnGradSchemes{default corrected;}\n')
    w('system/fvSolution','dictionary','fvSolution','solvers\n{\n    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }\n    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000; }\n}\nSIMPLE { nNonOrthogonalCorrectors 0; }\nrelaxationFactors { fields { p 0.3; } equations { U 0.7; } }\n')
    w('constant/physicalProperties','dictionary','physicalProperties','viscosityModel constant;\nnu 0.01;\n')
    w('constant/momentumTransport','dictionary','momentumTransport','simulationType laminar;\n')
    w('0/p','volScalarField','p','dimensions [0 2 -2 0 0 0 0];\n\ninternalField uniform 0;\n\nboundaryField\n{\n    inlet { type zeroGradient; }\n    outlet1 { type fixedValue; value uniform 0; }\n    outlet2 { type fixedValue; value uniform 0; }\n    walls { type fixedValue; value uniform 0; }\n    frontBack { type empty; }\n}\n','0')
    for f in ('omega','alphat','T'): os.remove(os.path.join(d,'0',f))
