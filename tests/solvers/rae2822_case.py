#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Case files (0/, constant/, system/) for RAE 2822 case 9 on a mesh from
rae2822_mesh.py: AGARD AR-138 case 9 with the wind-tunnel corrections of the
data base (Mach 0.734, incidence 2.79 deg, Reynolds number 6.5e6 on a 1 m
chord, 255.56 K), k-omega SST, freestream far field.

usage: rae2822_case.py <case dir> <simple|lts> <iterations> [options]
  --upwind-p      upwind for the transonic pressure convection terms
                  (default limitedLinear 1)
  --relax R       SIMPLE: U, e, k, omega relaxation (default 0.3), consistent
  --maxco C       lts: Courant number of the local time step (default 0.5)
  --tight         linear solvers converged to 1e-14 (code comparisons)
  --write N       write interval (default: the last iteration only)"""
import argparse
import math
import os
import re

ap = argparse.ArgumentParser()
ap.add_argument('case'); ap.add_argument('mode', choices=['simple', 'lts']); ap.add_argument('iters', type=int)
ap.add_argument('--upwind-p', action='store_true'); ap.add_argument('--relax', default='0.3')
ap.add_argument('--maxco', default='0.5'); ap.add_argument('--tight', action='store_true')
ap.add_argument('--write', type=int, default=0)
a_ = ap.parse_args()
case, endT = a_.case, a_.iters
M, alpha, Re, T = 0.734, 2.79, 6.5e6, 255.56
W, Cp = 28.9, 1005.0
Rg = 8314.47 / W; gam = Cp / (Cp - Rg)
As, Ts = 1.458e-6, 110.4
mu = As * T ** 1.5 / (T + Ts)
a = math.sqrt(gam * Rg * T); Uinf = M * a
rho = Re * mu / Uinf; p = rho * Rg * T
ux, uy = Uinf * math.cos(math.radians(alpha)), Uinf * math.sin(math.radians(alpha))
Tu = 0.0005; k = 1.5 * (Tu * Uinf) ** 2; om = k / (mu / rho)   # nut/nu = 1
H = lambda cls, obj, loc: 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    location "%s";\n    object %s;\n}\n' % (cls, loc, obj)
def w(path, txt):
    os.makedirs(os.path.dirname(os.path.join(case, path)), exist_ok=True)
    open(os.path.join(case, path), 'w').write(txt)
def field(name, cls, dims, val, wall, far):
    w('0/' + name, H(cls, name, '0') + 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n'
      '    wall { %s }\n    farfield { %s }\n    frontAndBack { type empty; }\n}\n' % (dims, val, wall, far))
U = '(%.10g %.10g 0)' % (ux, uy)
field('U', 'volVectorField', '[0 1 -1 0 0 0 0]', U, 'type noSlip;', 'type freestreamVelocity; freestreamValue uniform %s; value uniform %s;' % (U, U))
field('p', 'volScalarField', '[1 -1 -2 0 0 0 0]', '%.10g' % p, 'type zeroGradient;', 'type freestreamPressure; freestreamValue uniform %.10g; value uniform %.10g;' % (p, p))
field('T', 'volScalarField', '[0 0 0 1 0 0 0]', '%.10g' % T, 'type zeroGradient;', 'type inletOutlet; inletValue uniform %.10g; value uniform %.10g;' % (T, T))
field('k', 'volScalarField', '[0 2 -2 0 0 0 0]', '%.10g' % k, 'type kqRWallFunction; value uniform %.10g;' % k, 'type inletOutlet; inletValue uniform %.10g; value uniform %.10g;' % (k, k))
field('omega', 'volScalarField', '[0 0 -1 0 0 0 0]', '%.10g' % om, 'type omegaWallFunction; value uniform %.10g;' % om, 'type inletOutlet; inletValue uniform %.10g; value uniform %.10g;' % (om, om))
field('nut', 'volScalarField', '[0 2 -1 0 0 0 0]', '0', 'type nutLowReWallFunction; value uniform 0;', 'type calculated; value uniform 0;')
field('alphat', 'volScalarField', '[1 -1 -1 0 0 0 0]', '0', 'type compressible::alphatWallFunction; value uniform 0;', 'type calculated; value uniform 0;')
w('constant/thermophysicalProperties', H('dictionary', 'thermophysicalProperties', 'constant') + '''
thermoType { type hePsiThermo; mixture pureMixture; transport sutherland; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleInternalEnergy; }
mixture
{
    specie { molWeight %g; }
    thermodynamics { Cp %g; Hf 0; }
    transport { As %g; Ts %g; }
}
''' % (W, Cp, As, Ts))
w('constant/turbulenceProperties', H('dictionary', 'turbulenceProperties', 'constant') + 'simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n')
w('system/controlDict', H('dictionary', 'controlDict', 'system') + '''
application rhoSimpleFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime %d; deltaT 1;
writeControl timeStep; writeInterval %d; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    forces
    {
        type forceCoeffs; libs ("libforces.so");
        writeControl timeStep; writeInterval 1;
        patches (wall); rho rhoInf; rhoInf %.10g; CofR (0.25 0 0);
        liftDir (%.12g %.12g 0); dragDir (%.12g %.12g 0); pitchAxis (0 0 1);
        magUInf %.10g; lRef 1; Aref %g;
    }
}
''' % (endT, a_.write or endT, rho, -math.sin(math.radians(alpha)), math.cos(math.radians(alpha)),
       math.cos(math.radians(alpha)), math.sin(math.radians(alpha)), Uinf, 0.1))
w('system/fvSchemes', H('dictionary', 'fvSchemes', 'system') + '''
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; grad(U) $limited; grad(k) $limited; grad(omega) $limited; grad(e) $limited; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind limited;
    div(phi,e) bounded Gauss linearUpwind limited;
    div(phi,K) bounded Gauss linearUpwind limited;
    div(phi,Ekp) bounded Gauss linearUpwind limited;
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div(phid,p) Gauss limitedLinear 1;
    div((phi|interpolate(rho)),p) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
''')
w('system/fvSolution', H('dictionary', 'fvSolution', 'system') + '''
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.01; }
    "(U|e|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0.1; }
}
SIMPLE
{
    transonic yes;
    consistent %s;
    nNonOrthogonalCorrectors 0;
    pMinFactor 0.1; pMaxFactor 2;
    residualControl { p 1e-7; U 1e-7; e 1e-7; "(k|omega)" 1e-7; }
}
relaxationFactors
{
    fields { p 1; rho 1; }
    equations { p 1; U %s; e %s; "(k|omega)" %s; }
}
''' % ('yes', a_.relax, a_.relax, a_.relax))
pass  # print('U %.4f p %.2f rho %.5f mu %.4e k %.4g omega %.4g gamma %.4f' % (Uinf, p, rho, mu, k, om, gam))

def edit(path, fn):
    p = os.path.join(case, path); s = open(p).read(); open(p, 'w').write(fn(s))
if a_.upwind_p:
    edit('system/fvSchemes', lambda s: s.replace('p) Gauss limitedLinear 1;', 'p) Gauss upwind;'))
if a_.mode == 'lts':
    co = a_.maxco
    s = open(case + '/system/controlDict').read()
    s = s.replace('application rhoSimpleFoam;', 'application rhoPimpleFoam;')
    s = s
    open(case + '/system/controlDict', 'w').write(s)
    s = open(case + '/system/fvSchemes').read()
    s = s.replace('default steadyState;', 'default localEuler;')
    s = s.replace('div(phi,k) bounded Gauss upwind', 'div(phi,k) Gauss upwind').replace('div(phi,omega) bounded Gauss upwind', 'div(phi,omega) Gauss upwind')
    s = s.replace('bounded Gauss linearUpwind', 'Gauss linearUpwind').replace('div(phid,p) Gauss limitedLinear 1;', 'div(phid,p) Gauss limitedLinear 1;\n    div(phiv,p) Gauss limitedLinear 1;').replace('div(phid,p) Gauss upwind;', 'div(phid,p) Gauss upwind;\n    div(phiv,p) Gauss upwind;')
    open(case + '/system/fvSchemes', 'w').write(s)
    s = open(case + '/system/fvSolution').read()
    s = s[:s.index('SIMPLE')] 
    s = s.replace('p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.01; }',
                  'p { solver GAMG; smoother GaussSeidel; tolerance 1e-10; relTol 0.01; }\n    pFinal { $p; relTol 0; tolerance 1e-8; }\n    "(U|e|k|omega)Final" { solver PBiCGStab; preconditioner DILU; tolerance 1e-10; relTol 0; }\n    "(rho|rhoFinal)" { solver diagonal; }')
    s += '''PIMPLE
{
    transonic yes;
    nOuterCorrectors %s;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
    maxCo %s;
    rDeltaTSmoothingCoeff 0.5;
    rDeltaTDampingCoeff 0.5;
    maxDeltaT 1;
    pMinFactor 0.1; pMaxFactor 2;
}
relaxationFactors { equations { ".*" 1; } }
''' % (1, co)
    open(case + '/system/fvSolution', 'w').write(s)

if a_.tight:
    edit('system/fvSolution', lambda s: re.sub(r'relTol [0-9.]+;', 'relTol 0;', re.sub(r'tolerance [0-9e.-]+;', 'tolerance 1e-14;', s)).replace('relTol 0; }', 'relTol 0; maxIter 2000; }'))
