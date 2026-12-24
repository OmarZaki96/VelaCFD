#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes the chtMultiRegionFoam case of the implicitCouplingV2412 gate.

A 2-D box, 0.2 x 0.1 m: a steel-like solid (x < 0) beside a constant-density
gas (x > 0), coupled by compressible::turbulentTemperatureRadCoupledMixed
with useImplicit (OpenFOAM v2412's one energy matrix across the regions).
The gas is split by a cyclic baffle pair at x = 0.05. The solid's far wall
is held at 350 K, the gas's at 330 K, the rest starts at 300 K. 10 s steps,
so the heat crosses the interface within a few steps.

Usage: make_implicit_coupling_v2412_case.py <case-dir> [implicit|explicit]
Each region's mesh is made by `blockMesh -region <name>` afterwards.
"""

import os
import sys

case = sys.argv[1]
implicit = (sys.argv[2] if len(sys.argv) > 2 else "implicit") == "implicit"

BANNER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
"""


def write(rel, cls, body, location=None):
    path = os.path.join(case, rel)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    obj = os.path.basename(rel)
    loc = f'    location "{location}";\n' if location else ""
    with open(path, "w") as f:
        f.write(BANNER)
        f.write(f"FoamFile\n{{\n    version 2.0;\n    format ascii;\n    class {cls};\n{loc}    object {obj};\n}}\n")
        f.write(body)


write("system/controlDict", "dictionary", """
application chtMultiRegionFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 200;
deltaT 10;
writeControl timeStep;
writeInterval 10;
writeFormat ascii;
writePrecision 17;
writeCompression off;
timeFormat general;
timePrecision 8;
runTimeModifiable false;
adjustTimeStep no;
maxCo 1e6;
maxDi 1e6;
""")
write("system/fvSchemes", "dictionary", "ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {}\n")
write("system/fvSolution", "dictionary", "PIMPLE { nOuterCorrectors 1; }\n")
write("constant/regionProperties", "dictionary", "regions ( fluid (rightFluid) solid (leftSolid) );\n")
write("constant/g", "uniformDimensionedVectorField", "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n")

# Meshes. The interface faces of the two regions come in the same order
# (the same j-k walk on the solid's max-x and the gas's min-x block face).
SOLID_MESH = """
convertToMeters 0.01;
vertices ( (-10 0 0) (0 0 0) (0 10 0) (-10 10 0) (-10 0 1) (0 0 1) (0 10 1) (-10 10 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (8 6 1) simpleGrading (1 1 1) );
boundary
(
    minX { type wall; faces ((0 4 7 3)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    leftSolid_to_rightFluid
    {
        type mappedWall;
        sampleMode nearestPatchFace;
        sampleRegion rightFluid;
        samplePatch rightFluid_to_leftSolid;
        faces ((1 2 6 5));
    }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
"""
# Two gas blocks with their own vertices on x = 5 cm: not merged, the
# cyclic baffle pair joins them.
FLUID_MESH = """
convertToMeters 0.01;
vertices
(
    (0 0 0) (5 0 0) (5 10 0) (0 10 0) (0 0 1) (5 0 1) (5 10 1) (0 10 1)
    (5 0 0) (10 0 0) (10 10 0) (5 10 0) (5 0 1) (10 0 1) (10 10 1) (5 10 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 6 1) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (4 6 1) simpleGrading (1 1 1)
);
boundary
(
    maxX { type wall; faces ((9 10 14 13)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10)); }
    rightFluid_to_leftSolid
    {
        type mappedWall;
        sampleMode nearestPatchFace;
        sampleRegion leftSolid;
        samplePatch leftSolid_to_rightFluid;
        faces ((0 4 7 3));
    }
    porous_half0 { type cyclic; neighbourPatch porous_half1; faces ((1 2 6 5)); }
    porous_half1 { type cyclic; neighbourPatch porous_half0; faces ((8 12 15 11)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
);
"""
write("system/leftSolid/blockMeshDict", "dictionary", SOLID_MESH)
write("system/rightFluid/blockMeshDict", "dictionary", FLUID_MESH)

TIGHT = "tolerance 1e-14; relTol 0; maxIter 5000;"
write("system/leftSolid/fvSchemes", "dictionary", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default none; laplacian(alpha,h) Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
""")
write("system/leftSolid/fvSolution", "dictionary", f"""
solvers {{ "h|hFinal" {{ solver PCG; preconditioner DIC; {TIGHT} }} }}
PIMPLE {{ nNonOrthogonalCorrectors 0; }}
""")
write("system/rightFluid/fvSchemes", "dictionary", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind;
    div(phi,K) Gauss upwind;
    div(phi,h) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { p_rgh; }
""")
# The coupled solve uses the first fluid's (non-final) h controls.
write("system/rightFluid/fvSolution", "dictionary", f"""
solvers
{{
    "rho|rhoFinal" {{ solver PCG; preconditioner DIC; {TIGHT} }}
    "p_rgh|p_rghFinal" {{ solver PCG; preconditioner DIC; {TIGHT} }}
    "h|hFinal" {{ solver PBiCGStab; preconditioner DILU; {TIGHT} minIter 30; }}
    "U|UFinal" {{ solver PBiCGStab; preconditioner DILU; {TIGHT} }}
}}
PIMPLE {{ momentumPredictor no; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }}
relaxationFactors {{ equations {{ ".*" 1; }} }}
""")

write("constant/leftSolid/thermophysicalProperties", "dictionary", """
thermoType
{
    type heSolidThermo;
    mixture pureMixture;
    transport constIso;
    thermo hConst;
    equationOfState rhoConst;
    specie specie;
    energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 50; }
    transport { kappa 80; }
    thermodynamics { Hf 0; Cp 450; }
    equationOfState { rho 8000; }
}
""")
write("constant/rightFluid/thermophysicalProperties", "dictionary", """
thermoType
{
    type heRhoThermo;
    mixture pureMixture;
    transport const;
    thermo hConst;
    equationOfState rhoConst;
    specie specie;
    energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    equationOfState { rho 1.2; }
    thermodynamics { Cp 1000; Hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
""")
write("constant/rightFluid/turbulenceProperties", "dictionary", "simulationType laminar;\n")
for r in ("leftSolid", "rightFluid"):
    write(f"constant/{r}/radiationProperties", "dictionary", "radiation off;\nradiationModel none;\n")

flag = "true" if implicit else "false"


def coupled(kappa):
    return (f"type compressible::turbulentTemperatureRadCoupledMixed; Tnbr T; qrNbr none; qr none; "
            f"kappaMethod {kappa}; useImplicit {flag}; value uniform 300;")


write("0/leftSolid/T", "volScalarField", f"""
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{{
    minX {{ type fixedValue; value uniform 350; }}
    walls {{ type zeroGradient; }}
    leftSolid_to_rightFluid {{ {coupled("solidThermo")} }}
    frontAndBack {{ type empty; }}
}}
""", "0/leftSolid")
write("0/leftSolid/p", "volScalarField", """
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 100000;
boundaryField { ".*" { type calculated; value uniform 100000; } frontAndBack { type empty; } }
""", "0/leftSolid")

CYC = "porous_half0 { type cyclic; } porous_half1 { type cyclic; }"
write("0/rightFluid/T", "volScalarField", f"""
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{{
    maxX {{ type fixedValue; value uniform 330; }}
    walls {{ type zeroGradient; }}
    rightFluid_to_leftSolid {{ {coupled("fluidThermo")} }}
    {CYC}
    frontAndBack {{ type empty; }}
}}
""", "0/rightFluid")
write("0/rightFluid/U", "volVectorField", f"""
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{{
    "(maxX|walls|rightFluid_to_leftSolid)" {{ type noSlip; }}
    {CYC}
    frontAndBack {{ type empty; }}
}}
""", "0/rightFluid")
write("0/rightFluid/p", "volScalarField", f"""
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{{
    "(maxX|walls|rightFluid_to_leftSolid)" {{ type calculated; value uniform 0; }}
    {CYC}
    frontAndBack {{ type empty; }}
}}
""", "0/rightFluid")
write("0/rightFluid/p_rgh", "volScalarField", f"""
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{{
    "(maxX|walls|rightFluid_to_leftSolid)" {{ type fixedFluxPressure; value uniform 0; }}
    {CYC}
    frontAndBack {{ type empty; }}
}}
""", "0/rightFluid")
