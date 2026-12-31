#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's XiFluid (ubRhoThermo: an unburnt and a
# burnt gas thermo mixed by the regress variable b) against stored
# OpenFOAM 14 results. The case: a 1-D laminar premixed flame in a tube,
# 80 cells over 40 mm, burnt gas (b = 0) on the outlet side, unburnt gas
# flowing in; uHomogeneous/bHomogeneous gases with hConst perfectGas,
# the unstrained constant laminar flame speed, uniformConstant Xi and
# bXiIgnited ignition; 6 steps of 10 us, compared to 1e-8 (U, p, T.u, T.b,
# b, rho). The b predictor is upwind on phi + phiSt with a MULES corrector
# (vanLeer), then h.u and h.b with their stabilisation where b or c is
# below bMin.
# Case "ras": the same flame with RAS kEpsilon (turbulence off: nut frozen at
# Cmu k^2/epsilon), each gas's unityLewisEddyDiffusivity alphat (alphat.u,
# alphat.b, Prt 0.9 for the unburnt gas) and the equilibrium Xi model
# (constant XiEq 3, linear profile), compared to the same tolerance (U, p,
# T.u, T.b, b, rho, alphat.u, alphat.b).
# Case "rasGulder": the ras flame with the equilibrium Xi model's Gulder XiEq
# (from k, epsilon and the unburnt gas's mu and rho) and a cubic profile,
# compared to the same tolerance (Xi is not written by OpenFOAM there).
# Case "kernel": a closed 2-D box (24 x 12 mm, written in mm) with a
# turbulent kernel: LaunderSharmaKE, transported Xi (Gulder XiEq, KTS, linear
# profile, strain reduction), the Gulder flame speed, janaf gases (heat of
# formation in the polynomial), constantbXiIgnition on a zonesGenerator
# cylinder and the cylindrical bXiKernelCorr; 8 steps of 4 us, two outer
# correctors, compared to 1e-8 (also Xi, k, epsilon, nut, alphat).
# Case "kernelRP": the same kernel with the RaviPetersen flame speed (own
# coefficients; PhiPoints, evaluated on cells and patches).
# Case "strat": the same kernel with stratified gases: uInhomogeneous (fu.u
# from a zonal internalField, rich below 4 mm) and bInhomogeneous (ft.b)
# janaf mixtures, the cell-by-cell heat of formation and equivalence ratio,
# and the fu.u and ft.b equations (ft.b = fu.u at ignition); also fu.u and
# ft.b compared.
# Case "moving": the kernel case as a 2-D engine on a moving mesh: the
# bottom is a multiValveEngine piston (crankConnectingRodMotion, 1500 rpm,
# at mid-stroke it moves about 0.1 mm over the 8 steps of 0.02 CAD), the
# right wall the sliding liner, isothermal walls (T fixed at 330 K) and the
# ignition kernel on the piston; compared like the kernel case. It checks
# the moving-mesh terms (Euler ddt with V0, the old level of fvc::ddt by
# V0/V, the mesh-flux pressure work) and that the energy equations keep
# ubRhoThermo's alpha.u/alpha.b of the last thermo correct on the walls.
# Case "egr": the kernel case with exhaust gas (uInhomogeneousEGR fu.u and
# egr.u, bInhomogeneous ft.b; the Gulder speed takes 1 - f egr), an open top
# (b meanInletOutlet), kOmegaSST, equilibrium Xi (Gulder XiEq, cubic
# profile), viscousHeating of both gases,
# limitTemperature of each gas that clamps it (T.u 331, T.b 1900) and a
# repeated ignition: combustionDuration ends with the reset (burnt gas back
# into fu.u, egr.u and h.u), the next period ignites again (the burnt
# fields keep their old levels); compared to 1e-8 (also omega, fu.u,
# egr.u, ft.b).
# writeObjects: every case writes U every 3 steps (writeObjects, between
# write times); the flame's U at 3e-05 is compared to OpenFOAM's, cells
# and patch types (the conditions of the start-time file).
# Must-fail control: the laminar run with the flame speed 0.40 m/s for 0.45.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/solvers/of14_xifluid_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_xifluid_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_xifluid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14XiFluid"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_OF14_XIFLUID_TOL:-1e-8}
END=6e-05
NAMES="U p T.u T.b b rho"
RASNAMES="alphat.u alphat.b"
# The flame's function objects: writeObjects(bSource) (written as
# tmp<bSource>) and bXiQdot, the heat release rate.
QNAMES="bXiQdot tmp<bSource>"
KEND=3.2e-05
KNAMES="U p T.u T.b b rho Xi k epsilon nut alphat.u alphat.b"
SNAMES="$KNAMES fu.u ft.b"
ENAMES="U p T.u T.b b rho k omega nut alphat.u alphat.b fu.u egr.u ft.b"
MEND=-89.84

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  14\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}
header() {
    banner
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

# scalar field: file object internalField inletValue
scalarField() {
    { header volScalarField "$2"
      cat <<END_OF_DICT
dimensions $3;
internalField $4;
boundaryField
{
    inlet { type fixedValue; value $5; }
    outlet { type zeroGradient; }
    sides { type empty; }
}
END_OF_DICT
    } > "$1/0/$2"
}

gas() {  # dir phase type mixture gasDict molWeight Cp hf
    { header dictionary "physicalProperties.$2"
      cat <<END_OF_DICT
thermoType
{
    type $3; mixture $4; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
stoichiometricAirFuelMassRatio 17.2;
Phi 0.9;
$5
{
    specie { molWeight $6; }
    thermodynamics { Cp $7; hf $8; }
    transport { mu 1.8e-5; Pr 0.9; }
}
END_OF_DICT
    } > "$1/constant/physicalProperties.$2"
}

setUp() {  # dir [control|ras|rasGulder]
    local c=$1 su=0.45 ras=0 gulder=0
    [ "${2:-}" = control ] && su=0.40
    [ "${2:-}" = ras ] && ras=1
    [ "${2:-}" = rasGulder ] && ras=1 && gulder=1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'END_OF_DICT'
vertices ( (0 0 0) (0.04 0 0) (0.04 0.001 0) (0 0.001 0) (0 0 0.001) (0.04 0 0.001) (0.04 0.001 0.001) (0 0.001 0.001) );
blocks ( hex (0 1 2 3 4 5 6 7) (80 1 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((1 2 6 5)); }
    outlet { type patch; faces ((0 4 7 3)); }
    sides { type empty; faces ((0 3 2 1) (4 5 6 7) (3 7 6 2) (0 1 5 4)); }
);
END_OF_DICT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<END_OF_DICT
solver XiFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-05;
writeControl timeStep; writeInterval 6; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
functions
{
    #includeFunc writeObjects(bSource)
    #includeFunc bXiQdot
    wo { type writeObjects; libs ("libutilityFunctionObjects.so"); objects (U); writeControl timeStep; writeInterval 3; }
}
END_OF_DICT
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'END_OF_DICT'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,b) Gauss vanLeer;
    div(alphaPhi,h) Gauss upwind;
    div(alphaPhi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
END_OF_DICT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'END_OF_DICT'
solvers
{
    "(p|rho).*" { solver PBiCGStab; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }
    "(U|b|h.u|h.b).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
END_OF_DICT
    } > "$c/system/fvSolution"
    gas "$c" u uRhoThermo uHomogeneous reactants 29.1 1050 1.6e6
    gas "$c" b bRhoThermo bHomogeneous products 28.4 1150 0
    { header dictionary combustionProperties
      cat <<END_OF_DICT
laminarFlameSpeed
{
    model unstrained;
    unstrainedLaminarFlameSpeed { model constant; Su $su [m/s]; }
}
END_OF_DICT
      if [ $gulder = 1 ]; then
          echo 'flameWrinkling { model equilibrium; eq { model Gulder; XiEqCoeff 0.62; } profile { model cubic; } }'
      elif [ $ras = 1 ]; then
          echo 'flameWrinkling { model equilibrium; eq { model constant; XiEq 3; } profile { model linear; } }'
      else
          echo 'flameWrinkling { model uniformConstant; Xi 1.2; }'
      fi
    } > "$c/constant/combustionProperties"
    { header dictionary fvModels; echo 'ignition { type bXiIgnited; }'; } > "$c/constant/fvModels"
    for f in momentumTransport momentumTransport.u momentumTransport.b; do
        { header dictionary $f
          if [ $ras = 1 ]; then echo 'simulationType RAS;'; else echo 'simulationType laminar;'; fi
          if [ $ras = 1 ] && [ $f = momentumTransport ]; then echo 'RAS { model kEpsilon; turbulence off; }'; fi
        } > "$c/constant/$f"
    done
    if [ $ras = 1 ]; then
        { header dictionary thermophysicalTransport.u; echo 'RAS { model unityLewisEddyDiffusivity; Prt 0.9; }'; } \
            > "$c/constant/thermophysicalTransport.u"
        scalarField "$c" k '[turbulentKineticEnergy]' 'uniform 1.5' 'uniform 1.5'
        scalarField "$c" epsilon '[turbulentEpsilon]' 'uniform 180' 'uniform 180'
        for f in nut alphat.u alphat.b; do
            { header volScalarField $f
              cat <<'END_OF_DICT'
dimensions [kinematicViscosity];
internalField uniform 0;
boundaryField
{
    inlet { type calculated; value uniform 0; }
    outlet { type zeroGradient; }
    sides { type empty; }
}
END_OF_DICT
            } > "$c/0/$f"
        done
        sed -i 's/\[kinematicViscosity\]/[0 2 -1 0 0]/' "$c/0/nut"
        sed -i 's/\[kinematicViscosity\]/[1 -1 -1 0 0]/' "$c/0/alphat.u" "$c/0/alphat.b"
        sed -i 's/div(alphaPhi,K) Gauss linear;/div(alphaPhi,K) Gauss linear;\n    div(phi,k) Gauss upwind;\n    div(phi,epsilon) Gauss upwind;/' \
            "$c/system/fvSchemes"
        sed -i 's/"(U|b|h.u|h.b).\*"/"(U|b|h.u|h.b|k|epsilon).*"/' "$c/system/fvSolution"
    fi
    local zone='zones { burnt { type box; box (-1 -1 -1) (0.015 1 1); value'
    scalarField "$c" b '[]' "{ type zonal; defaultValue 1; $zone 0; } } }" 'uniform 1'
    scalarField "$c" T.u '[temperature]' 'uniform 320' 'uniform 320'
    scalarField "$c" T.b '[temperature]' 'uniform 1900' 'uniform 1900'
    { header volVectorField U
      cat <<END_OF_DICT
dimensions [velocity];
internalField { type zonal; defaultValue (-0.45 0 0); $zone (-2.4 0 0); } } }
boundaryField
{
    inlet { type fixedValue; value uniform (-0.45 0 0); }
    outlet { type zeroGradient; }
    sides { type empty; }
}
END_OF_DICT
    } > "$c/0/U"
    { header volScalarField p
      cat <<'END_OF_DICT'
dimensions [pressure];
internalField uniform 1e5;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 1e5; }
    sides { type empty; }
}
END_OF_DICT
    } > "$c/0/p"
}

janafGas() {  # dir phase type mixture gasDict molWeight a5
    { header dictionary "physicalProperties.$2"
      cat <<END_OF_DICT
thermoType
{
    type $3; mixture $4; transport const; thermo janaf;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
stoichiometricAirFuelMassRatio 16.4;
Phi 0.95;
$5
{
    specie { molWeight $6; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.3 0.0012 -3e-07 4e-11 -2e-15 $7 4.1);
        lowCpCoeffs (3.4 0.0009 1e-07 -2e-10 6e-14 $7 3.9);
    }
    transport { mu 1.7e-5; Pr 0.85; }
}
END_OF_DICT
    } > "$1/constant/physicalProperties.$2"
}

janafMix() {  # dir phase type mixture then "gasDict molWeight a5" triples
    local c=$1 ph=$2 ty=$3 mx=$4
    shift 4
    { header dictionary "physicalProperties.$ph"
      cat <<END_OF_DICT
thermoType
{
    type $ty; mixture $mx; transport const; thermo janaf;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
stoichiometricAirFuelMassRatio 16.4;
END_OF_DICT
      while [ $# -ge 3 ]; do
          cat <<END_OF_DICT
$1
{
    specie { molWeight $2; }
    thermodynamics
    {
        Tlow 200; Thigh 5000; Tcommon 1000;
        highCpCoeffs (3.3 0.0012 -3e-07 4e-11 -2e-15 $3 4.1);
        lowCpCoeffs (3.4 0.0009 1e-07 -2e-10 6e-14 $3 3.9);
    }
    transport { mu 1.7e-5; Pr 0.85; }
}
END_OF_DICT
          shift 3
      done
    } > "$c/constant/physicalProperties.$ph"
}

# A closed 2-D bomb with a turbulent kernel: LaunderSharmaKE, transported Xi
# (Gulder XiEq, KTS generation, linear profile, strain reduction), the Gulder
# flame speed, janaf gases (heat of formation in the polynomial), a timed
# ignition zone from zonesGenerator and the cylindrical kernel correction.
# The mesh is written in millimetres (`units [mm];`).
setUpKernel() {  # dir [rp|strat]
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'END_OF_DICT'
units [mm];
vertices ( (0 0 0) (24 0 0) (24 12 0) (0 12 0) (0 0 1) (24 0 1) (24 12 1) (0 12 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 12 1) simpleGrading (1 1 1) );
boundary
(
    left { type symmetryPlane; faces ((0 4 7 3)); }
    bottom { type symmetryPlane; faces ((0 1 5 4)); }
    walls { type wall; faces ((1 2 6 5) (3 7 6 2)); }
    sides { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
END_OF_DICT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<END_OF_DICT
solver XiFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $KEND; deltaT 4e-06;
writeControl timeStep; writeInterval 8; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
END_OF_DICT
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'END_OF_DICT'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,b) Gauss vanLeer;
    div(phiXi,Xi) Gauss upwind;
    div(alphaPhi,h) Gauss upwind;
    div(alphaPhi,K) Gauss linear;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
END_OF_DICT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'END_OF_DICT'
solvers
{
    "(p|rho).*" { solver PBiCGStab; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }
    "(U|b|Xi|h.u|h.b|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-16; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
END_OF_DICT
    } > "$c/system/fvSolution"
    janafGas "$c" u uRhoThermo uHomogeneous reactants 28.6 -1100
    janafGas "$c" b bRhoThermo bHomogeneous products 27.9 -8300
    { header dictionary combustionProperties
      cat <<'END_OF_DICT'
laminarFlameSpeed
{
    model unstrained;
    unstrainedLaminarFlameSpeed
    {
        model Gulder;
        fuel testFuel;
        testFuel { W 0.43; eta 0.13; xi 4.9; alpha 1.8; beta -0.25; f 2.3; }
    }
}
flameWrinkling
{
    model transport;
    XiShapeCoeff 1.1;
    eq { model Gulder; XiEqCoeff 0.6; }
    profile { model linear; }
    generationRate { model KTS; GEtaCoeff 0.3; }
}
END_OF_DICT
    } > "$c/constant/combustionProperties"
    if [ "${2:-}" = rp ]; then
        python3 - "$c/constant/combustionProperties" <<'END_OF_PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index("        model Gulder;")
j = s.index("    }\n}\n", i)
rp = """        model RaviPetersen;
        fuel testFuel;
        testFuel
        {
            TRef 330;
            pPoints (5e4 1e5 2e5);
            PhiPoints (0.5 1.5);
            alpha (((0.1 0.32 -0.1) (0.09 0.3 -0.09) (0.08 0.27 -0.08)));
            beta (((1.6 0.2) (1.62 0.18) (1.5 0.22)));
        }
"""
open(p, "w").write(s[:i] + rp + s[j:])
END_OF_PY
    fi
    { header dictionary zonesGenerator
      echo 'spark { type cylinder; zoneType cell; moveUpdate false; point1 (0 0 -1); point2 (0 0 1); radius 0.0021; }'
    } > "$c/constant/zonesGenerator"
    { header dictionary fvModels
      cat <<'END_OF_DICT'
ignition { type constantbXiIgnition; cellZone spark; start 0; duration 2e-05; strength 1.5; }
correction
{
    type bXiKernelCorr; cellZone all; ignition ignition; duration 0.01;
    kernelShape { type cylindrical; thickness 0.001; cylinderFraction 0.25; }
}
END_OF_DICT
    } > "$c/constant/fvModels"
    for f in momentumTransport momentumTransport.u momentumTransport.b; do
        { header dictionary $f; echo 'simulationType RAS;'
          [ $f = momentumTransport ] && echo 'RAS { model LaunderSharmaKE; turbulence on; }'
        } > "$c/constant/$f"
    done
    kField() {  # name dims internal
        { header volScalarField "$1"
          cat <<END_OF_DICT
dimensions $2;
internalField $3;
boundaryField
{
    "(left|bottom)" { type symmetryPlane; }
    walls { type $4; value $3; }
    sides { type empty; }
}
END_OF_DICT
        } > "$c/0/$1"
    }
    kField k '[turbulentKineticEnergy]' 'uniform 1.2' zeroGradient
    kField epsilon '[turbulentEpsilon]' 'uniform 150' zeroGradient
    kField nut '[0 2 -1 0 0]' 'uniform 0' calculated
    kField alphat.u '[1 -1 -1 0 0]' 'uniform 0' calculated
    kField alphat.b '[1 -1 -1 0 0]' 'uniform 0' calculated
    kField b '[]' 'uniform 1' zeroGradient
    kField Xi '[]' 'uniform 1' zeroGradient
    kField T.u '[temperature]' 'uniform 330' zeroGradient
    kField T.b '[temperature]' 'uniform 330' zeroGradient
    kField p '[pressure]' 'uniform 1.1e5' zeroGradient
    { header volVectorField U
      cat <<'END_OF_DICT'
dimensions [velocity];
internalField uniform (0 0 0);
boundaryField
{
    "(left|bottom)" { type symmetryPlane; }
    walls { type noSlip; }
    sides { type empty; }
}
END_OF_DICT
    } > "$c/0/U"
    if [ "${2:-}" = strat ]; then
        # Stratified: uInhomogeneous (fu.u, rich below y = 4 mm, none
        # above) and bInhomogeneous (ft.b) gases.
        janafMix "$c" u uRhoThermo uInhomogeneous fuel 100.2 -27000 oxidant 28.85 -1000
        janafMix "$c" b bRhoThermo bInhomogeneous fuel 100.2 -27000 oxidant 28.85 -1000 products 28.4 -9800
        { header volScalarField fu.u
          cat <<'END_OF_DICT'
dimensions [];
internalField
{
    type zonal;
    defaultValue 0;
    zones { rich { type box; box (0 0 -1) (1 0.004 1); value 0.065; } }
}
boundaryField
{
    "(left|bottom)" { type symmetryPlane; }
    walls { type zeroGradient; }
    sides { type empty; }
}
END_OF_DICT
        } > "$c/0/fu.u"
        kField ft.b '[]' 'uniform 0' zeroGradient
        sed -i 's/    div(alphaPhi,K) Gauss linear;/    div(alphaPhi,K) Gauss linear;\n    div(alphaPhi,fu) Gauss linear;\n    div(alphaPhi,ft) Gauss upwind;/' "$c/system/fvSchemes"
        sed -i 's/"(U|b|Xi|h.u|h.b|k|epsilon).\*"/"(U|b|Xi|h.u|h.b|fu.u|ft.b|k|epsilon).*"/' "$c/system/fvSolution"
    fi
}

# The kernel case with exhaust gas: uInhomogeneousEGR unburnt gas (fu.u,
# egr.u) and bInhomogeneous burnt gas, the top an open outlet (b
# meanInletOutlet, inletOutlet gases), kOmegaSST, viscous heating of both
# gases, limitTemperature on each gas that clamps it, and a repeated
# ignition (period, combustionDuration) whose end resets the burnt gas
# into the unburnt one (the EGR reset) before igniting again. Xi is the
# equilibrium model with the Gulder XiEq and a cubic profile.
setUpEgr() {  # dir
    local c=$1
    setUpKernel "$c"
    janafMix "$c" u uRhoThermo uInhomogeneousEGR fuel 100.2 -27000 oxidant 28.85 -1000 products 28.4 -9800
    janafMix "$c" b bRhoThermo bInhomogeneous fuel 100.2 -27000 oxidant 28.85 -1000 products 28.4 -9800
    python3 - "$c" <<'END_OF_PY'
import sys

c = sys.argv[1]
p = c + "/system/blockMeshDict"
s = open(p).read()
s = s.replace("    walls { type wall; faces ((1 2 6 5) (3 7 6 2)); }",
              "    walls { type wall; faces ((1 2 6 5)); }\n    outlet { type patch; faces ((3 7 6 2)); }")
open(p, "w").write(s)
outlet = {
    "U": "outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }",
    "p": "outlet { type totalPressure; p0 uniform 1.1e5; value uniform 1.1e5; }",
    "b": "outlet { type meanInletOutlet; value uniform 1; }",
    "Xi": "outlet { type zeroGradient; }",
    "T.u": "outlet { type inletOutlet; inletValue uniform 330; value uniform 330; }",
    "T.b": "outlet { type inletOutlet; inletValue uniform 330; value uniform 330; }",
    "fu.u": "outlet { type inletOutlet; inletValue uniform 0.05; value uniform 0.05; }",
    "egr.u": "outlet { type inletOutlet; inletValue uniform 0.1; value uniform 0.1; }",
    "ft.b": "outlet { type zeroGradient; }",
    "k": "outlet { type inletOutlet; inletValue uniform 1.2; value uniform 1.2; }",
    "omega": "outlet { type inletOutlet; inletValue uniform 125; value uniform 125; }",
    "nut": "outlet { type calculated; value uniform 0; }",
    "alphat.u": "outlet { type calculated; value uniform 0; }",
    "alphat.b": "outlet { type calculated; value uniform 0; }",
}
def field(name, cls, dims, internal, walls):
    hdr = open(c + "/0/b").read().split("dimensions")[0].replace("object b;", "object %s;" % name)
    hdr = hdr.replace("class volScalarField;", "class %s;" % cls)
    return hdr + ("dimensions %s;\ninternalField %s;\nboundaryField\n{\n"
                  "    \"(left|bottom)\" { type symmetryPlane; }\n    walls { %s }\n    %s\n"
                  "    sides { type empty; }\n}\n") % (dims, internal, walls, outlet[name])
import os
os.remove(c + "/0/epsilon")
specs = {
    "fu.u": ("volScalarField", "[]", "uniform 0.05", "type zeroGradient;"),
    "egr.u": ("volScalarField", "[]", "uniform 0.1", "type zeroGradient;"),
    "ft.b": ("volScalarField", "[]", "uniform 0", "type zeroGradient;"),
    "omega": ("volScalarField", "[0 0 -1 0 0]", "uniform 125", "type zeroGradient;"),
}
for n, a in specs.items():
    open(c + "/0/" + n, "w").write(field(n, *a))
for n in ["U", "p", "b", "Xi", "T.u", "T.b", "k", "nut", "alphat.u", "alphat.b"]:
    q = c + "/0/" + n
    s = open(q).read()
    i = s.index("    sides { type empty; }")
    open(q, "w").write(s[:i] + "    " + outlet[n] + "\n" + s[i:])
p = c + "/constant/momentumTransport"
s = open(p).read()
open(p, "w").write(s.replace("LaunderSharmaKE", "kOmegaSST"))
p = c + "/system/fvSchemes"
s = open(p).read()
s = s.replace("    div(phi,epsilon) Gauss upwind;", "    div(phi,omega) Gauss upwind;")
s = s.replace("    div(alphaPhi,K) Gauss linear;",
              "    div(alphaPhi,K) Gauss linear;\n    div(alphaPhi,fu) Gauss linear;\n"
              "    div(alphaPhi,egr) Gauss linear;\n    div(alphaPhi,ft) Gauss upwind;")
s = s.replace("snGradSchemes { default corrected; }", "snGradSchemes { default corrected; }\nwallDist { method meshWave; }")
open(p, "w").write(s)
p = c + "/system/fvSolution"
s = open(p).read()
open(p, "w").write(s.replace('"(U|b|Xi|h.u|h.b|k|epsilon).*"', '"(U|b|Xi|h.u|h.b|fu.u|egr.u|ft.b|k|omega).*"'))
p = c + "/constant/fvModels"
s = open(p).read()
s = s.replace("start 0; duration 2e-05; strength 1.5;",
              "start 0; duration 1.2e-05; strength 1.5; period 2.4e-05; combustionDuration 1.2e-05;")
s += "viscousHeating.u { type viscousHeating; phase u; }\nviscousHeating.b { type viscousHeating; phase b; }\n"
open(p, "w").write(s)
p = c + "/constant/combustionProperties"
s = open(p).read()
i = s.index("flameWrinkling")
s = s[:i] + ("flameWrinkling\n{\n    model equilibrium;\n    eq { model Gulder; SuMin 0.001; }\n"
             "    profile { model cubic; }\n}\n")
open(p, "w").write(s)
hdr = open(c + "/constant/fvModels").read().split("ignition")[0].replace("object fvModels;", "object fvConstraints;")
open(c + "/system/fvConstraints", "w").write(hdr +
    "limitT.u { type limitTemperature; phase u; cellZone all; min 331; max 3000; }\n"
    "limitT.b { type limitTemperature; phase b; cellZone all; min 290; max 1900; }\n")
END_OF_PY
}

# The kernel case as a 2-D engine: piston (bottom), liner (right) and head
# (top) walls at 330 K, the mesh moved by multiValveEngine from -90 CAD.
setUpMoving() {  # dir
    local c=$1
    setUpKernel "$c"
    python3 - "$c" <<'END_OF_PY'
import re
import sys

c = sys.argv[1]
p = c + "/system/blockMeshDict"
s = open(p).read()
s = s.replace("""    bottom { type symmetryPlane; faces ((0 1 5 4)); }
    walls { type wall; faces ((1 2 6 5) (3 7 6 2)); }""",
              """    piston { type wall; faces ((0 1 5 4)); }
    liner { type wall; faces ((1 2 6 5)); }
    head { type wall; faces ((3 7 6 2)); }""")
open(p, "w").write(s)
p = c + "/system/controlDict"
s = open(p).read()
s = re.sub(r"startTime 0; stopAt endTime; endTime [^;]*; deltaT [^;]*;",
           "startTime -90; stopAt endTime; endTime -89.84; deltaT 0.02;", s)
s += "userTime { type engine; omega 1500 [rpm]; }\n"
open(p, "w").write(s)
p = c + "/system/fvSchemes"
s = open(p).read()
s = s.replace("    div(phi,k) Gauss upwind;",
              "    div(phi,k) Gauss upwind;\n    div(phi,(p|rho)) Gauss linear;\n    div(meshPhi,p) Gauss linear;")
open(p, "w").write(s)
for f in ["k", "epsilon", "nut", "alphat.u", "alphat.b", "b", "Xi", "T.u", "T.b", "p", "U"]:
    p = c + "/0/" + f
    s = open(p).read()
    s = s.replace('"(left|bottom)" { type symmetryPlane; }', "left { type symmetryPlane; }")
    s = s.replace("    walls { type", '    "(piston|liner|head)" { type')
    if f in ("T.u", "T.b"):
        s = s.replace('"(piston|liner|head)" { type zeroGradient;', '"(piston|liner|head)" { type fixedValue;')
    if f == "U":
        s = s.replace("type noSlip;", "type movingWallVelocity; value uniform (0 0 0);")
    open(p, "w").write(s)
p = c + "/constant/fvModels"
s = open(p).read()
s = s.replace("start 0; duration 2e-05;", "start -89.98; duration 0.06;").replace("duration 0.01;", "duration 1;")
open(p, "w").write(s)
p = c + "/constant/zonesGenerator"
s = open(p).read()
open(p, "w").write(s.replace("moveUpdate false", "moveUpdate true"))
END_OF_PY
    { header dictionary dynamicMeshDict
      cat <<'END_OF_DICT'
mover
{
    type multiValveEngine;
    libs ("libfvMeshMoversMultiValveEngine.so");
    slidingPatches (liner);
    linerPatches (liner);
    piston
    {
        patches (piston);
        axis (0 1 0);
        motion { type crankConnectingRodMotion; conRodLength 0.147; stroke 0.08; }
    }
}
END_OF_DICT
    } > "$c/constant/dynamicMeshDict"
    mv "$c/0" "$c/-90"
}

makeMovingReference() {
    setUpMoving "$WORK/refMoving"
    (cd "$WORK/refMoving" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refMoving/log.*; echo "OpenFOAM failed (moving)"; exit 1; }
    rm -rf "${DATA:?}/moving"; mkdir -p "$DATA/moving"
    for f in $KNAMES rhoUf; do gzip -9 -n -c "$WORK/refMoving/$MEND/$f" > "$DATA/moving/$f.gz"; done
}

makeEgrReference() {
    setUpEgr "$WORK/refEgr"
    (cd "$WORK/refEgr" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refEgr/log.*; echo "OpenFOAM failed (egr)"; exit 1; }
    rm -rf "${DATA:?}/egr"; mkdir -p "$DATA/egr"
    for f in $ENAMES; do gzip -9 -n -c "$WORK/refEgr/$KEND/$f" > "$DATA/egr/$f.gz"; done
}

# MAKE_REFERENCE=egr rewrites only the exhaust-gas case's reference.
if [ "${MAKE_REFERENCE:-}" = egr ]; then
    makeEgrReference
    echo "reference written to $DATA/egr ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

# MAKE_REFERENCE=moving rewrites only the moving-mesh case's reference.
if [ "${MAKE_REFERENCE:-}" = moving ]; then
    makeMovingReference
    echo "reference written to $DATA/moving ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES $QNAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    mkdir -p "$DATA/writeObjects"; gzip -9 -n -c "$WORK/ref/3e-05/U" > "$DATA/writeObjects/U.gz"
    setUp "$WORK/refRas" ras
    (cd "$WORK/refRas" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refRas/log.*; echo "OpenFOAM failed (ras)"; exit 1; }
    mkdir -p "$DATA/ras"
    for f in $NAMES $RASNAMES; do gzip -9 -n -c "$WORK/refRas/$END/$f" > "$DATA/ras/$f.gz"; done
    setUp "$WORK/refRasGulder" rasGulder
    (cd "$WORK/refRasGulder" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refRasGulder/log.*; echo "OpenFOAM failed (rasGulder)"; exit 1; }
    mkdir -p "$DATA/rasGulder"
    for f in $NAMES $RASNAMES; do gzip -9 -n -c "$WORK/refRasGulder/$END/$f" > "$DATA/rasGulder/$f.gz"; done
    setUpKernel "$WORK/refKernel"
    (cd "$WORK/refKernel" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refKernel/log.*; echo "OpenFOAM failed (kernel)"; exit 1; }
    mkdir -p "$DATA/kernel"
    for f in $KNAMES; do gzip -9 -n -c "$WORK/refKernel/$KEND/$f" > "$DATA/kernel/$f.gz"; done
    setUpKernel "$WORK/refKernelRP" rp
    (cd "$WORK/refKernelRP" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refKernelRP/log.*; echo "OpenFOAM failed (kernelRP)"; exit 1; }
    mkdir -p "$DATA/kernelRP"
    for f in $KNAMES; do gzip -9 -n -c "$WORK/refKernelRP/$KEND/$f" > "$DATA/kernelRP/$f.gz"; done
    setUpKernel "$WORK/refStrat" strat
    (cd "$WORK/refStrat" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (strat)"; exit 1; }
    mkdir -p "$DATA/strat"
    for f in $SNAMES; do gzip -9 -n -c "$WORK/refStrat/$KEND/$f" > "$DATA/strat/$f.gz"; done
    makeMovingReference
    makeEgrReference
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for f in $NAMES $QNAMES writeObjects/U; do [ -s "$DATA/$f.gz" ] || { echo "missing reference $DATA/$f.gz"; exit 1; }; done
for d in ras rasGulder; do
    for f in $NAMES $RASNAMES; do [ -s "$DATA/$d/$f.gz" ] || { echo "missing reference $DATA/$d/$f.gz"; exit 1; }; done
done
for f in $SNAMES; do [ -s "$DATA/strat/$f.gz" ] || { echo "missing reference $DATA/strat/$f.gz"; exit 1; }; done
for f in $ENAMES; do [ -s "$DATA/egr/$f.gz" ] || { echo "missing reference $DATA/egr/$f.gz"; exit 1; }; done
for d in kernel kernelRP moving; do
    for f in $KNAMES; do [ -s "$DATA/$d/$f.gz" ] || { echo "missing reference $DATA/$d/$f.gz"; exit 1; }; done
done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES $QNAMES; do gunzip -c "$DATA/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/flame"
runVela "$WORK/flame"
grep -q "OpenFOAM 14 XiFluid" "$WORK/flame/log.vela" || { echo "FAIL: not run as OpenFOAM 14 XiFluid"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/flame/$END" "$r" "$TOL" $NAMES $QNAMES; then echo "PASS flame"; else echo "FAIL flame"; fail=1; fi
rw="$WORK/referenceWriteObjects"; rm -rf "$rw"; mkdir -p "$rw"
gunzip -c "$DATA/writeObjects/U.gz" > "$rw/U"
patchTypes() { sed -n '/^boundaryField/,$p' "$1" | grep -oE '^ *type +[A-Za-z]+;' | tr -s ' '; }
if [ -f "$WORK/flame/3e-05/U" ] && python3 "$FIELDS" "$WORK/flame/3e-05" "$rw" "$TOL" U &&
    [ "$(patchTypes "$WORK/flame/3e-05/U")" = "$(patchTypes "$rw/U")" ]; then
    echo "PASS writeObjects (U between write times, with its patch types)"
else
    echo "FAIL writeObjects (U at 3e-05)"; fail=1
fi

rr="$WORK/referenceRas/$END"
rm -rf "$WORK/referenceRas"; mkdir -p "$rr"
for f in $NAMES $RASNAMES; do gunzip -c "$DATA/ras/$f.gz" > "$rr/$f"; done
setUp "$WORK/ras" ras
runVela "$WORK/ras"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/ras/$END" "$rr" "$TOL" $NAMES $RASNAMES; then echo "PASS ras"; else echo "FAIL ras"; fail=1; fi

rr="$WORK/referenceRasGulder/$END"
rm -rf "$WORK/referenceRasGulder"; mkdir -p "$rr"
for f in $NAMES $RASNAMES; do gunzip -c "$DATA/rasGulder/$f.gz" > "$rr/$f"; done
setUp "$WORK/rasGulder" rasGulder
runVela "$WORK/rasGulder"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/rasGulder/$END" "$rr" "$TOL" $NAMES $RASNAMES; then echo "PASS rasGulder"; else echo "FAIL rasGulder"; fail=1; fi

rk="$WORK/referenceKernel/$KEND"
rm -rf "$WORK/referenceKernel"; mkdir -p "$rk"
for f in $KNAMES; do gunzip -c "$DATA/kernel/$f.gz" > "$rk/$f"; done
setUpKernel "$WORK/kernel"
runVela "$WORK/kernel"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/kernel/$KEND" "$rk" "$TOL" $KNAMES; then echo "PASS kernel"; else echo "FAIL kernel"; fail=1; fi

rk="$WORK/referenceKernelRP/$KEND"
rm -rf "$WORK/referenceKernelRP"; mkdir -p "$rk"
for f in $KNAMES; do gunzip -c "$DATA/kernelRP/$f.gz" > "$rk/$f"; done
setUpKernel "$WORK/kernelRP" rp
runVela "$WORK/kernelRP"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/kernelRP/$KEND" "$rk" "$TOL" $KNAMES; then echo "PASS kernelRP"; else echo "FAIL kernelRP"; fail=1; fi

echo "== stratified kernel (uInhomogeneous fu.u, bInhomogeneous ft.b)"
rs="$WORK/refStrat"; rm -rf "$rs"; mkdir -p "$rs"
for f in $SNAMES; do gunzip -c "$DATA/strat/$f.gz" > "$rs/$f"; done
setUpKernel "$WORK/strat" strat
runVela "$WORK/strat"
if python3 "$FIELDS" "$WORK/strat/$KEND" "$rs" "$TOL" $SNAMES; then echo "PASS strat"; else echo "FAIL strat"; fail=1; fi

echo "== 2-D engine on a moving mesh (multiValveEngine piston, isothermal walls)"
rm=$WORK/refMovingData; rm -rf "$rm"; mkdir -p "$rm"
for f in $KNAMES; do gunzip -c "$DATA/moving/$f.gz" > "$rm/$f"; done
setUpMoving "$WORK/moving"
runVela "$WORK/moving"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/moving/$MEND" "$rm" "$TOL" $KNAMES; then echo "PASS moving"; else echo "FAIL moving"; fail=1; fi
# rhoUf on the piston: postSolve's correctRhoUf from thermo.rho() (the
# pressure corrector's rhoUf has the continuity equation's density there).
gunzip -c "$DATA/moving/rhoUf.gz" > "$rm/rhoUf"
if python3 - "$WORK/moving/$MEND/rhoUf" "$rm/rhoUf" "$TOL" <<'PY'
import re, sys
def piston(p):
    s = open(p).read()
    s = s[s.index("boundaryField"):]
    b = re.search(r"\n    piston\s*\{(.*?)\n    \}", s, re.S)[1]
    v = re.search(r"value\s+nonuniform\s+List<vector>\s*\d+\s*\((.*)\)\s*;", b, re.S)[1]
    return [float(x) for x in re.findall(r"[-+0-9.eE]+", v)]
a, r = piston(sys.argv[1]), piston(sys.argv[2])
m = max(map(abs, r))
d = max(abs(x - y) for x, y in zip(a, r)) / m if len(a) == len(r) else 1
print(f"  rhoUf on the piston: rel {d:.2e}")
sys.exit(0 if d <= float(sys.argv[3]) else 1)
PY
then echo "PASS moving rhoUf"; else echo "FAIL moving rhoUf"; fail=1; fi

echo "== exhaust gas (uInhomogeneousEGR, outlet with meanInletOutlet, kOmegaSST, viscous heating, limitTemperature, repeated ignition with the EGR reset)"
re=$WORK/refEgrData; rm -rf "$re"; mkdir -p "$re"
for f in $ENAMES; do gunzip -c "$DATA/egr/$f.gz" > "$re/$f"; done
setUpEgr "$WORK/egr"
runVela "$WORK/egr"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/egr/$KEND" "$re" "$TOL" $ENAMES; then echo "PASS egr"; else echo "FAIL egr"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the flame speed"; fail=1
else
    echo "PASS must-fail control (Su 0.40 m/s)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 XiFluid validation: PASS" ||
    { echo "== OpenFOAM 14 XiFluid validation: FAIL"; exit 1; }
