#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# make_case.py <dir> <variant A|B|C> [f0]: the authored vibrationShell case of
# tests/finiteArea/vibration_shell_validation.sh (v2412 banner): a 10 x 8 x 5
# box, the plate on the z = 0 wall, a smooth initial displacement and a
# non-uniform plate load; [f0] overrides the damping (must-fail control).
import math, os, sys
d, var = sys.argv[1], sys.argv[2]
H = """/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
    object      %s;
}
"""
def w(path, cls, obj, body):
    p = os.path.join(d, path); os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, 'w').write(H % (cls, obj) + body)
# H: B's settings on a skewed box (a trapezoidal plate, non-orthogonal
# finite-area edges: the corrected laplacians with leastSquares lnGradCorr).
skew = var == 'H'
if skew: var = 'B'
nsub, f0, f1, f2, nno = {'A': (2, 0.04, 0, 0, 0), 'B': (1, 0.04, 50, 1e-6, 1), 'C': (3, 0, 0, 0, 0)}[var]
if len(sys.argv) > 3: f0 = float(sys.argv[3])
w('system/controlDict', 'dictionary', 'controlDict', """application acousticFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 2e-05; deltaT 1e-06;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 12; runTimeModifiable false;
""")
w('system/blockMeshDict', 'dictionary', 'blockMeshDict', """scale 1;
vertices ((0 0 0) (0.1 0 0) (%g 0.08 0) (0 0.08 0) (0 0 0.05) (0.1 0 0.05) (%g 0.08 0.05) (0 0.08 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (10 8 5) simpleGrading (1 1 1));
boundary
(
    window { type wall; faces ((0 3 2 1)); }
    box { type patch; faces ((4 5 6 7)); }
    wall { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
""" % ((0.125, 0.125) if skew else (0.1, 0.1)))
w('system/fvSchemes', 'dictionary', 'fvSchemes', """ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default leastSquares; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
""")
w('system/fvSolution', 'dictionary', 'fvSolution', """solvers
{
    pa { solver PCG; preconditioner DIC; tolerance 0; relTol 0; }
    paFinal { $pa; }
}
PIMPLE { nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0; }
""")
w('system/finite-area/faMeshDefinition', 'dictionary', 'faMeshDefinition', """polyMeshPatches ( window );
boundary { sealing { type patch; neighbourPolyPatch wall; } }
""")
w('system/finite-area/faSchemes', 'dictionary', 'faSchemes', """ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default leastSquares; grad(ws_vibrationShell) leastSquares; }
divSchemes { default Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
lnGradSchemes { default corrected; }
""")
w('system/finite-area/faSolution', 'dictionary', 'faSolution', """solvers
{
    ws_vibrationShell { solver diagonal; preconditioner DILU; tolerance 1e-08; relTol 0; }
}
nNonOrthCorr %d;
nSubCycles %d;
relaxationFactors { w_vibrationShell 1; }
""" % (nno, nsub))
w('constant/transportProperties', 'dictionary', 'transportProperties', "c0 340.;\nrho 1.2;\n")
w('0/pa', 'volScalarField', 'pa', """dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    box { type acousticWaveTransmissive; advectiveSpeed 340; value $internalField; }
    window
    {
        type vibrationShell; active true; p pa;
        solid { W 20; rho 2500; kappa 200; Cp 600; Hf 0; emissivity 0; E 7e10; nu 0.22; }
        region vibrationShell; vibrationShellModel KirchhoffShell;
        f0 %g; f1 %g; f2 %g;
        value $internalField;
    }
    wall { type zeroGradient; }
}
""" % (f0, f1, f2))
# area fields: 80 faces in blockMesh order on z=0 face (x fastest)
cs = [((i + 0.5) * 0.01, (j + 0.5) * 0.01) for j in range(8) for i in range(10)]
def lst(vals): return "nonuniform List<scalar>\n%d\n(\n%s\n)" % (len(vals), "\n".join("%.17g" % v for v in vals))
ws = [2e-6 * math.sin(math.pi * x / 0.1) * math.sin(math.pi * y / 0.08) for x, y in cs]
ps = [100 * (1 + x / 0.1) * math.cos(2 * y / 0.08) for x, y in cs]
w('0/finite-area/ws_vibrationShell', 'areaScalarField', 'ws_vibrationShell', """dimensions [0 1 0 0 0 0 0];
internalField %s;
boundaryField { sealing { type clampedPlate; value uniform 0; } }
""" % lst(ws))
w('0/finite-area/ps_vibrationShell', 'areaScalarField', 'ps_vibrationShell', """dimensions [1 -1 -2 0 0 0 0];
internalField %s;
boundaryField { ".*" { type zeroGradient; } }
""" % lst(ps))
w('0/finite-area/h_vibrationShell', 'areaScalarField', 'h_vibrationShell', """dimensions [0 1 0 0 0 0 0];
internalField uniform 0.005;
boundaryField { ".*" { type zeroGradient; } }
""")
