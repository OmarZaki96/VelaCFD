#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes the synthetic OpenFOAM v2412 case of the decomposed energySpectrum
gate: a cyclic 16^3 box of side 2 pi / 5, a 0/U of a few Fourier modes
plus a deterministic pseudo-random part, pimpleFoam with energySpectrum,
and a decomposeParDict (simple (2 2 1)). "control" changes U by 1e-3 in
one cell.

Usage: make_energy_spectrum2412_case.py <dir> [control]"""
import math
import os
import sys

BANNER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
"""
N = 16
L = 2 * math.pi / 5


def header(obj, cls="dictionary", loc=None):
    l = '    location    "%s";\n' % loc if loc else ""
    return BANNER + "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n%s    object      %s;\n}\n\n" % (cls, l, obj)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def main():
    d = sys.argv[1]
    control = len(sys.argv) > 2 and sys.argv[2] == "control"
    write(d + "/system/controlDict", header("controlDict") + """application     pimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.001;
deltaT          0.001;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  12;
writeCompression off;
timeFormat      general;
timePrecision   6;

functions
{
    energySpectrum1
    {
        type            energySpectrum;
        libs            (randomProcessesFunctionObjects);
        writeControl    writeTime;
    }
}
""")
    write(d + "/system/blockMeshDict", header("blockMeshDict") + """scale %.12g;
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0)
    (0 0 1) (1 0 1) (1 1 1) (0 1 1)
);
blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );
edges ();
boundary
(
    x0 { type cyclic; neighbourPatch x1; faces ((0 4 7 3)); }
    x1 { type cyclic; neighbourPatch x0; faces ((1 2 6 5)); }
    y0 { type cyclic; neighbourPatch y1; faces ((0 1 5 4)); }
    y1 { type cyclic; neighbourPatch y0; faces ((3 7 6 2)); }
    z0 { type cyclic; neighbourPatch z1; faces ((0 3 2 1)); }
    z1 { type cyclic; neighbourPatch z0; faces ((4 5 6 7)); }
);
""" % (L, N, N, N))
    write(d + "/system/decomposeParDict", header("decomposeParDict") + """numberOfSubdomains 4;
method          simple;
coeffs
{
    n           (2 2 1);
}
""")
    write(d + "/system/fvSchemes", header("fvSchemes") + """ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div(phi,k) Gauss limitedLinear 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(d + "/system/fvSolution", header("fvSolution") + """solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; }
    pFinal { $p; }
    "(U|k)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }
    "(U|k)Final" { $U; }
}
PIMPLE
{
    nOuterCorrectors 1;
    nCorrectors     2;
    nNonOrthogonalCorrectors 0;
    pRefCell        0;
    pRefValue       0;
}
""")
    write(d + "/constant/transportProperties", header("transportProperties") + "transportModel  Newtonian;\nnu              0.001;\n")
    write(d + "/constant/turbulenceProperties", header("turbulenceProperties") + "simulationType  laminar;\n")
    cyc = "".join("    %s { type cyclic; }\n" % p for p in ("x0", "x1", "y0", "y1", "z0", "z1"))
    h = L / N
    vals = []
    seed = 12345
    for k in range(N):
        for j in range(N):
            for i in range(N):
                x, y, z = (i + 0.5) * h, (j + 0.5) * h, (k + 0.5) * h
                w = 2 * math.pi / L
                seed = (1103515245 * seed + 12345) % 2147483648
                r = seed / 2147483648.0 - 0.5
                u = math.sin(w * y) + 0.3 * math.cos(3 * w * z) + 0.05 * r
                v = math.sin(w * z) + 0.2 * math.sin(2 * w * x)
                ww = math.sin(w * x) + 0.1 * math.cos(5 * w * y) - 0.04 * r
                vals.append((u, v, ww))
    if control:
        u, v, ww = vals[1000]
        vals[1000] = (u + 1e-3, v, ww)
    body = "\n".join("(%.12g %.12g %.12g)" % t for t in vals)
    write(d + "/0/U", header("U", "volVectorField", "0") + "dimensions      [0 1 -1 0 0 0 0];\n\ninternalField   nonuniform List<vector>\n%d\n(\n%s\n)\n;\n\nboundaryField\n{\n%s}\n" % (len(vals), body, cyc))
    write(d + "/0/p", header("p", "volScalarField", "0") + "dimensions      [0 2 -2 0 0 0 0];\n\ninternalField   uniform 0;\n\nboundaryField\n{\n%s}\n" % cyc)


main()
