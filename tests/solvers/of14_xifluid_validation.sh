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

setUp() {  # dir [control|ras]
    local c=$1 su=0.45 ras=0
    [ "${2:-}" = control ] && su=0.40
    [ "${2:-}" = ras ] && ras=1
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
      if [ $ras = 1 ]; then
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

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    setUp "$WORK/refRas" ras
    (cd "$WORK/refRas" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/refRas/log.*; echo "OpenFOAM failed (ras)"; exit 1; }
    mkdir -p "$DATA/ras"
    for f in $NAMES $RASNAMES; do gzip -9 -n -c "$WORK/refRas/$END/$f" > "$DATA/ras/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for f in $NAMES; do [ -s "$DATA/$f.gz" ] || { echo "missing reference $DATA/$f.gz"; exit 1; }; done
for f in $NAMES $RASNAMES; do [ -s "$DATA/ras/$f.gz" ] || { echo "missing reference $DATA/ras/$f.gz"; exit 1; }; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/flame"
runVela "$WORK/flame"
grep -q "OpenFOAM 14 XiFluid" "$WORK/flame/log.vela" || { echo "FAIL: not run as OpenFOAM 14 XiFluid"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/flame/$END" "$r" "$TOL" $NAMES; then echo "PASS flame"; else echo "FAIL flame"; fail=1; fi

rr="$WORK/referenceRas/$END"
rm -rf "$WORK/referenceRas"; mkdir -p "$rr"
for f in $NAMES $RASNAMES; do gunzip -c "$DATA/ras/$f.gz" > "$rr/$f"; done
setUp "$WORK/ras" ras
runVela "$WORK/ras"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/ras/$END" "$rr" "$TOL" $NAMES $RASNAMES; then echo "PASS ras"; else echo "FAIL ras"; fail=1; fi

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
