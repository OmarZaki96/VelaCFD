#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Write a small avalanche (faSavageHutterFoam) case for the avalanche gate.

Usage: make_case.py <dir> <variant> [rho]

The slope (slopeMesh SimpleSlope, 40 x 16 cells) and the release areas
(releaseAreaMapping: a polygon, a polygonlinear and a sphere region) are the
same in every variant; the variant picks the friction, entrainment and
deposition models and a few switches (see VARIANTS).
"""
import os
import sys

HEADER = """FoamFile
{
    version     2.0;
    format      ascii;
    class       %s;
    object      %s;
}
"""

# name: (friction, entrainment, deposition, ddt, extra transportProperties)
VARIANTS = {
    "A": ("MuI", "Erosionenergy", "depositionOff", "backward", ""),
    "B": ("Voellmy", "Ramms", "depositionOff", "backward", "pressureFeedback on;\n"),
    "C": ("kt", "Medina", "Stoppingprofile", "backward", ""),
    "D": ("ManningStrickler", "Front", "depositionOff", "backward", ""),
    "E": ("DarcyWeisbach", "entrainmentOff", "depositionOff", "Euler", ""),
    "F": ("PoliquenForterre", "Erosionenergy", "Stoppingprofile", "Euler", ""),
}

COEFFS = """
MuICoeffs
{
    d       d     [0 1 0 0 0 0 0]   0.004;
    rho_p   rho_p [1 -3 0 0 0 0 0]  2400;
    mu_s    mu_s  [0 0 0 0 0 0 0]   0.36;
    mu_2    mu_2  [0 0 0 0 0 0 0]   0.62;
    I_0     I_0   [0 0 0 0 0 0 0]   0.28;
}
VoellmyCoeffs
{
    mu      mu    [0 0 0 0 0 0 0]   0.32;
    xi      xi    [0 1 -2 0 0 0 0]  600;
}
ktCoeffs
{
    mu      mu    [0 0 0 0 0 0 0]   0.3;
    chi     chi   [0 -1 -2 0 0 0 0] 3000;
}
ManningStricklerCoeffs
{
    n       n     [0 -.333333333333333 1 0 0 0 0] 0.06;
    g       g     [0 1 -2 0 0 0 0]  9.81;
}
DarcyWeisbachCoeffs
{
    Cf      Cf    [0 -1 2 0 0 0 0]  0.08;
    g       g     [0 1 -2 0 0 0 0]  9.81;
}
PoliquenForterreCoeffs
{
    L       L     [0 1 0 0 0 0 0]   0.012;
    beta    beta  [0 0 0 0 0 0 0]   0.14;
    zeta1   zeta1 [0 0 0 0 0 0 0]   20;
    zeta2   zeta2 [0 0 0 0 0 0 0]   31;
    zeta3   zeta3 [0 0 0 0 0 0 0]   22;
    gamma   gamma [0 0 0 0 0 0 0]   0.002;
}
ErosionenergyCoeffs
{
    eb      eb    [0 2 -2 0 0 0 0]  150;
}
RammsCoeffs
{
    kappa   kappa [0 0 0 0 0 0 0]   0.002;
}
MedinaCoeffs
{
    tauc    tauc  [1 -1 -2 0 0 0 0] 80;
    mu      mu    [0 0 0 0 0 0 0]   0.4;
    relax   0.5;
}
FrontCoeffs
{
    htrigger htrigger [0 1 0 0 0 0 0] 0.03;
}
StoppingprofileCoeffs
{
    ud      ud    [0 1 -1 0 0 0 0]  0.6;
    ad      ad    [0 0 0 0 0 0 0]   0.7;
}
"""


def coeffs(*models):
    """The <model>Coeffs dictionaries of the selected models only (-strict)."""
    out, name, block = [], None, []
    for line in COEFFS.strip().split("\n"):
        if line.endswith("Coeffs"):
            name, block = line[:-len("Coeffs")], [line]
        else:
            block.append(line)
            if line == "}" and name in models:
                out.append("\n".join(block))
    return "\n".join(out) + "\n"


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def area_field(cls, name, dims, value):
    return HEADER % (cls, name) + """
dimensions      %s;
internalField   uniform %s;
boundaryField
{
    ".*"
    {
        type    fixedValue;
        value   uniform %s;
    }
}
""" % (dims, value, value)


def main():
    d, v = sys.argv[1], sys.argv[2]
    rho = sys.argv[3] if len(sys.argv) > 3 else "1450"
    fr, en, de, ddt, extra = VARIANTS[v]
    write(d + "/constant/slopeMeshDict", HEADER % ("dictionary", "slopeMeshDict") + """
minX 0;
maxX 20;
minY -4;
maxY 4;
h 1;
cellCountX 40;
cellCountY 16;
elevationModel SimpleSlope;
SimpleSlopeCoeffs
{
    alpha 32;
    alpha2 8;
    a 11;
    b 15;
}
""")
    bnd = "".join("""    %s
    {
        type                patch;
        ownerPolyPatch      slope;
        neighbourPolyPatch  %s;
    }
""" % (p, p) for p in ("minX", "maxX", "minY", "maxY"))
    write(d + "/constant/faMesh/faMeshDefinition", HEADER % ("dictionary", "faMeshDefinition") +
          "\npolyMeshPatches 1(slope);\n\nboundary\n{\n" + bnd + "}\n")
    write(d + "/constant/g", HEADER % ("uniformDimensionedVectorField", "g") +
          "\ndimensions [0 1 -2 0 0 0 0];\nvalue (0 0 -9.81);\n")
    write(d + "/constant/transportProperties", HEADER % ("dictionary", "transportProperties") + """
pressureFeedback off;
explicitDryAreas on;
xi      xi   [0 0 0 0 0 0 0] 1;
hmin    hmin [0 1 0 0 0 0 0] %s;
rho     rho  [1 -3 0 0 0 0 0] %s;
u0      u0   [0 1 -1 0 0 0 0] 1e-4;
h0      h0   [0 1 0 0 0 0 0] 1e-6;
frictionModel %s;
entrainmentModel %s;
depositionModel %s;
%s%s""" % ("1e-5" if v == "D" else "0", rho, fr, en, de, extra, coeffs(fr, en, de)))
    write(d + "/constant/releaseArea", HEADER % ("dictionary", "releaseArea") + """
fields
(
    h
    {
        default default [0 1 0 0 0 0 0] 0;
        regions
        (
            block
            {
                type polygon;
                offset (0 0 0);
                vertices ((3.2 -1.3 0) (3.4 1.4 0) (1.6 1.1 0) (1.4 -1.2 0));
                value 0.12;
            }
            wedge
            {
                type polygonlinear;
                offset (0 0 0);
                vertices ((5.5 -2.5 0) (6.5 -2.5 0) (6.5 -0.5 0) (5.5 -0.5 0));
                valueAtZero 0.05;
                x0 5.5;
                dfdx 0.04;
                dfdy 0.01;
            }
            mound
            {
                type sphere;
                center (2.5 2.6 0.3);
                r 0.9;
                scale 0.2;
            }
        );
    }
    hentrain
    {
        default default [0 1 0 0 0 0 0] 0.08;
        regions
        (
            bare
            {
                type polygon;
                offset (0 0 0);
                vertices ((4 -2 0) (4 2 0) (1 2 0) (1 -2 0));
                value 0;
            }
        );
    }
);
""")
    write(d + "/0/h", area_field("areaScalarField", "h", "[0 1 0 0 0 0 0]", "0"))
    write(d + "/0/hentrain", area_field("areaScalarField", "hentrain", "[0 1 0 0 0 0 0]", "0"))
    write(d + "/0/Us", area_field("areaVectorField", "Us", "[0 1 -1 0 0 0 0]", "(0 0 0)"))
    write(d + "/system/controlDict", HEADER % ("dictionary", "controlDict") + """
application faSavageHutterFoam;
startFrom latestTime;
startTime 0;
stopAt endTime;
endTime 0.6;
deltaT 0.05;
writeControl adjustableRunTime;
writeInterval 0.3;
purgeWrite 0;
writeFormat ascii;
writePrecision 17;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable no;
adjustTimeStep yes;
maxCo 0.8;
initDeltaT yes;
""")
    write(d + "/system/fvSchemes", HEADER % ("dictionary", "fvSchemes") + """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default none; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
    write(d + "/system/fvSolution", HEADER % ("dictionary", "fvSolution") + "\n")
    write(d + "/system/faSchemes", HEADER % ("dictionary", "faSchemes") + """
ddtSchemes
{
    ddt(hentrain) %s;
    ddt(h,Us) %s;
    ddt(h) %s;
}
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phis,h) Gauss upwind;
    div(phi2s,Us) Gauss upwind;
}
laplacianSchemes { default none; }
interpolationSchemes { default linear; }
fluxRequired { h; }
""" % (ddt, ddt, ddt))
    solver = """    %s
    {
        solver PBiCGStab;
        preconditioner DILU;
        tolerance 1e-15;
        relTol 0;
    }
"""
    write(d + "/system/faSolution", HEADER % ("dictionary", "faSolution") + "\nsolvers\n{\n" +
          "".join(solver % f for f in ("hentrain", "Us", "h")) + """}
nOuterCorrectors 5;
minCorrectors 2;
hResidualMax 1e-4;
UsResidualMax 1e-4;
relaxationFactors
{
    h 0.8;
    Us 0.8;
}
""")


if __name__ == "__main__":
    main()
