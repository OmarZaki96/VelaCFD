#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Turns a prepared compressibleInterDyMFoam sphereDrop case (mesh made,
# 0.orig copied to 0) into the single-phase pimpleFoam layer gate:
#   sphere_drop_pimple.py <case>
# OpenFOAM v1912 cannot run sphereDrop itself (its thermo fails in step 1),
# so the gate keeps the tutorial's mesh, layered motion and layer
# addition/removal, and prescribes the sphere's displacement (a table
# moving it down at 3.77 m/s) on an incompressible laminar flow.
import os
import re
import sys

os.chdir(sys.argv[1])


def rd(p):
    with open(p) as f:
        return f.read()


def wr(p, s):
    with open(p, "w") as f:
        f.write(s)


s = rd("0/pointDisplacement")
i = s.index("    sphere\n")
# The sphere's entry ends at the next line closing at its indentation.
j = s.index("\n    }", i) + len("\n    }")
wr("0/pointDisplacement", s[:i] + """    sphere
    {
        type            uniformFixedValue;
        uniformValue    table ((0 (0 0 0)) (1 (0 -3.77 0)));
        value           uniform (0 0 0);
    }""" + s[j:])
s = rd("0/p_rgh")
s = s.replace("101325", "0").replace("[1 -1 -2 0 0 0 0]", "[0 2 -2 0 0 0 0]").replace("p_rgh;", "p;")
s = re.sub(r"type\s+fixedFluxPressure;\s*gradient\s+uniform 0;\s*value\s+uniform 0;", "type zeroGradient;", s)
wr("0/p", s)
for f in ["0/p_rgh", "0/T", "0/T.air", "0/T.water", "0/alpha.water", "constant/thermophysicalProperties",
          "constant/thermophysicalProperties.air", "constant/thermophysicalProperties.water", "constant/g"]:
    if os.path.exists(f):
        os.remove(f)
wr("constant/transportProperties", "FoamFile { version 2.0; format ascii; class dictionary; "
   "object transportProperties; }\ntransportModel Newtonian;\nnu 1e-5;\n")
wr("constant/turbulenceProperties", "FoamFile { version 2.0; format ascii; class dictionary; "
   "object turbulenceProperties; }\nsimulationType laminar;\n")
f = rd("system/fvSolution")
a = f.index("solvers")
wr("system/fvSolution", f[:a] + """solvers
{
    "(p|pcorr).*" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; correctPhi yes; }
""")
f = rd("system/fvSchemes")
a, b = f.index("divSchemes"), f.index("laplacianSchemes")
wr("system/fvSchemes", f[:a] + """divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
""" + f[b:])
c = rd("system/controlDict")
c = re.sub(r"application\s+\w+;", "application pimpleFoam;", c)
c = re.sub(r"adjustTimeStep\s+\w+;", "adjustTimeStep no;", c)
c = re.sub(r"writeControl\s+\w+;", "writeControl timeStep;", c)
c = re.sub(r"writePrecision\s+\w+;", "writePrecision 17;", c)
c = re.sub(r"maxAlphaCo\s+[^;]+;\n", "", c)
c = re.sub(r"libs\s*\([^)]*\);", "", c)
wr("system/controlDict", c)
