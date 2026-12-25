#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn the box3d case of make_post_process_cases.py into a decomposed
incompressibleFluid run (3 processors stacked in y, one laminar step) whose
streamlines function object, executed at the start time, seeds a line
across the processors from the top one down. OpenFOAM 13 numbers its tracks
by processor, and a track that crosses a processor restarts its sub-cycle
there, so the tracks differ from a serial run's.

Usage: make_streamlines_parallel.py <case> (box3d, with make_streamlines_funcs.py's functions)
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
    loc, obj = os.path.split(rel)
    with open(os.path.join(case, rel), "w") as f:
        f.write(HEADER.format(cls=cls, loc=loc, obj=obj))
        f.write(body)


def main():
    case = sys.argv[1]
    s = open(os.path.join(case, "system", "streamlinesBoth")).read()
    for a, b in (("start   (0.2 0.1 0.43);", "start   (0.3 0.9 0.43);"),
                 ("end     (0.3 0.9 0.43);", "end     (0.2 0.1 0.43);")):
        assert a in s
        s = s.replace(a, "@" + b)
    open(os.path.join(case, "system", "streamlinesPar"), "w").write(s.replace("@", ""))
    p = os.path.join(case, "system", "controlDict")
    c = open(p).read()
    assert "application     foamPostProcess;" in c
    c = c.replace("application     foamPostProcess;", "solver          incompressibleFluid;")
    c += "\nfunctions\n{\n    streamlinesPar\n    {\n        #include \"streamlinesPar\"\n    }\n}\n"
    open(p, "w").write(c)
    write(case, "system/decomposeParDict", "dictionary",
          "numberOfSubdomains 3;\nmethod simple;\nsimpleCoeffs\n{\n    n (1 3 1);\n}\n")
    write(case, "system/fvSolution", "dictionary",
          "solvers\n{\n"
          "    \"(p|pFinal)\" { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }\n"
          "    \"(U|UFinal)\" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol 0; }\n"
          "}\nPIMPLE\n{\n    momentumPredictor no;\n    nCorrectors 1;\n    nNonOrthogonalCorrectors 0;\n"
          "    pRefCell 0;\n    pRefValue 0;\n}\n")
    write(case, "system/fvSchemes", "dictionary",
          "ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\n"
          "divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n"
          "laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n"
          "snGradSchemes { default corrected; }\n")
    write(case, "constant/momentumTransport", "dictionary", "simulationType laminar;\n")
    write(case, "constant/physicalProperties", "dictionary",
          "viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 0.01;\n")
    write(case, "0/p", "volScalarField",
          "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
          "    sym { type symmetryPlane; }\n    outlet { type fixedValue; value uniform 0; }\n"
          "    bottom { type zeroGradient; }\n    top { type zeroGradient; }\n"
          "    frontAndBack { type zeroGradient; }\n}\n")
    p = os.path.join(case, "0", "U")
    u = open(p).read()
    assert "dimensions      [0 0 0 0 0 0 0];" in u
    open(p, "w").write(u.replace("dimensions      [0 0 0 0 0 0 0];", "dimensions      [0 1 -1 0 0 0 0];", 1))


if __name__ == "__main__":
    main()
