#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""An OpenFOAM 13 incompressibleFluid case for foamPostProcess -solver.

Usage: make_foundation_post_process_solver_case.py <case> [inlet speed]

A 2-D duct (blockMesh, 24x8 cells, graded) with an inlet, an outlet, walls
and empty front/back, a laminar fluid (nu 1e-3) and a U field written as
a list (a parabolic profile with a cross-flow, so the face fluxes the solver
module computes from U are not trivial). The age function object then runs
on time 0 with the solver module's flux and viscosity.
"""
import os
import sys

HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
"""


def write(case, rel, cls, body):
    path = f"{case}/{rel}"
    os.makedirs(os.path.dirname(path), exist_ok=True)
    loc, obj = os.path.split(rel)
    with open(path, "w") as f:
        f.write(HEADER.format(cls=cls, loc=loc, obj=obj) + body)


def main():
    case = sys.argv[1]
    speed = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    nx, ny = 24, 8
    write(case, "system/controlDict", "dictionary",
          "solver incompressibleFluid;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n"
          "deltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\nwritePrecision 10;\nwriteFormat ascii;\n")
    write(case, "system/blockMeshDict", "dictionary",
          "vertices ((0 0 0) (3 0 0) (3 1 0) (0 1 0) (0 0 0.1) (3 0 0.1) (3 1 0.1) (0 1 0.1));\n"
          f"blocks (hex (0 1 2 3 4 5 6 7) ({nx} {ny} 1) simpleGrading (2 1 1));\n"
          "boundary (\n inlet { type patch; faces ((0 4 7 3)); }\n outlet { type patch; faces ((1 2 6 5)); }\n"
          " walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }\n"
          " frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }\n);\n")
    write(case, "system/fvSchemes", "dictionary",
          "ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\n"
          "divSchemes { default none; div(phi,age) bounded Gauss upwind; }\n"
          "laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n"
          "snGradSchemes { default corrected; }\n")
    write(case, "system/fvSolution", "dictionary",
          "solvers\n{\n    age { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }\n"
          "    p { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; }\n"
          "    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }\n}\n"
          "PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }\n")
    write(case, "constant/physicalProperties", "dictionary", "viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-3;\n")
    write(case, "constant/momentumTransport", "dictionary", "simulationType laminar;\n")
    vals = []
    for j in range(ny):
        for i in range(nx):
            y = (j + 0.5) / ny
            x = (i + 0.5) / nx
            vals.append("(%.8g %.8g 0)" % (speed * 6 * y * (1 - y) * (1 + 0.3 * x), 0.05 * speed * (x - 0.5) * y))
    write(case, "0/U", "volVectorField",
          "dimensions [0 1 -1 0 0 0 0];\n"
          f"internalField nonuniform List<vector>\n{len(vals)}\n(\n" + "\n".join(vals) + "\n);\n"
          "boundaryField\n{\n    inlet { type fixedValue; value uniform (1 0 0); }\n"
          "    outlet { type zeroGradient; }\n    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n")
    write(case, "0/p", "volScalarField",
          "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
          "boundaryField\n{\n    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"
          "    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n")


if __name__ == "__main__":
    main()
