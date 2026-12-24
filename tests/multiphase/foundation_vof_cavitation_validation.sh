#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's VoFCavitation fvModel in incompressibleVoF
# cases (`solver incompressibleVoF;`, constant/fvModels `type VoFCavitation;`,
# the form of the cavitatingBullet tutorial). OpenFOAM v1912, which CI
# installs, has no such solver: its interPhaseChangeFoam keeps the phase
# change in the mixture, while OpenFOAM 13 adds it as alpha sources of a
# divergent flow (alphaSuSp and divU in the MULES alpha predictor), a p_rgh
# source (sourceProxy of both phases) and a momentum source
# fvm::Sp(ddt(rho) + div(rhoPhi), U). The cases are compared with results
# OpenFOAM 13's foamRun computed for the same cases, stored gzipped in
# tests/multiphase/data/foundationVoFCavitation.
#
# Cases (2-D channel of water with 5% vapour, 40 x 8 cells, fed at 10 m/s
# against an outlet below the saturation pressure, so that the water
# vaporises; laminar, MULESCorr with 2 correctors, 20 steps):
#   SchnerrSauer  phases (water vapour): the liquid is phase 1
#   Kunz          phases (vapour water): the liquid is phase 2
#   Merkle        phases (vapour water), with interface compression
#                 (cAlpha 1)
# The SchnerrSauer and Kunz cases run without interface compression
# (interfaceCompression vanLeer 0): on the nearly uniform phase fraction
# of a vaporising liquid the compression flux follows round-off gradients,
# and OpenFOAM 13 itself moves alpha by 4e-9 after one step when the inlet
# velocity changes by 1e-14 (relative).
# Must-fail control: SchnerrSauer with Cv 1.01 (of 0.001) must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/foundation_vof_cavitation_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_cavitation_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_cavitation_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFCavitation"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_VOF_CAV_TOL:-1e-9}
END_TIME=2e-05

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

# makeCase dir model phase1 phase2 cAlpha
makeCase() {
    local c=$1 model=$2 p1=$3 p2=$4 cAlpha=$5
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ((0 0 -0.05) (20 0 -0.05) (20 4 -0.05) (0 4 -0.05) (0 0 0.05) (20 0 0.05) (20 4 0.05) (0 4 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (40 8 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    walls { type wall; faces ((3 7 6 2) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 1e-06;
writeControl timeStep; writeInterval 20;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
adjustTimeStep no; maxCo 5; maxAlphaCo 5;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss interfaceCompression vanLeer $cAlpha;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.$p1.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; MULES { nIter 5; }
        solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary fvModels
      cat <<EOF
cavitation
{
    type VoFCavitation;
    model $model;
    KunzCoeffs { liquid water; pSat 2300; UInf 20; tInf 0.005; Cc 1; Cv 1; }
    MerkleCoeffs { liquid water; pSat 2300; UInf 20; tInf 0.005; Cc 80; Cv 1e-03; }
    SchnerrSauerCoeffs { liquid water; pSat 2300; n 1.6e+13; dNuc 2.0e-06; Cc 0.001; Cv 0.001; }
}
EOF
    } > "$c/constant/fvModels"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties
      echo "phases ($p1 $p2); sigma 0.07;"
    } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water
      echo "viscosityModel constant; nu 9e-07; rho 1000;"
    } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.vapour
      echo "viscosityModel constant; nu 4.273e-04; rho 0.02308;"
    } > "$c/constant/physicalProperties.vapour"
    local fb='frontAndBack { type empty; }' a=0.95
    [ "$p1" = vapour ] && a=0.05
    { header volScalarField "alpha.$p1"
      echo "dimensions []; internalField uniform $a; boundaryField { inlet { type fixedValue; value uniform $a; }"
      echo "outlet { type inletOutlet; inletValue uniform $a; value uniform $a; } walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.$p1"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (10 0 0); boundaryField {"
      echo "inlet { type fixedValue; value uniform (10 0 0); }"
      echo "outlet { type pressureInletOutletVelocity; value uniform (10 0 0); } walls { type slip; } $fb }"
    } > "$c/0/U"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1500; boundaryField {"
      echo "inlet { type fixedFluxPressure; } outlet { type fixedValue; value uniform 1500; }"
      echo "walls { type fixedFluxPressure; } $fb }"
    } > "$c/0/p_rgh"
}

# The cases: model phase1 phase2 cAlpha
CASES=(
    "SchnerrSauer water vapour 0"
    "Kunz vapour water 0"
    "Merkle vapour water 1"
)
fieldsOf() {  # name
    local p1=water; [ "$1" = SchnerrSauer ] || p1=vapour
    echo "U p_rgh p alpha.$p1"
}

setUp() {  # name -> $WORK/<name>
    local model p1 p2 ca
    for spec in "${CASES[@]}"; do
        read -r model p1 p2 ca <<< "$spec"
        [ "$model" = "$1" ] || continue
        rm -rf "${WORK:?}/$model"
        makeCase "$WORK/$model" "$model" "$p1" "$p2" "$ca"
        return 0
    done
    return 1
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for name in SchnerrSauer Kunz Merkle; do
        setUp "$name"
        c=$WORK/$name
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $name"; exit 1; }
        mkdir -p "$REF/$name"
        for f in $(fieldsOf "$name"); do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$name/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # name
    local c=$WORK/$1
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $1"; tail -20 "$c/log.vela"; exit 1; }
}

refDir() {  # name -> an unpacked copy of the reference
    local d=$WORK/ref/$1
    rm -rf "$d"; mkdir -p "$d"
    for f in $(fieldsOf "$1"); do gunzip -c "$REF/$1/$f.gz" > "$d/$f"; done
    echo "$d"
}

fail=0
compare() {  # label vela-time-dir ref-name
    if python3 "$FIELDS" "$2" "$(refDir "$3")" "$TOL" $(fieldsOf "$3"); then
        echo "PASS $1"
    else
        echo "FAIL $1"; return 1
    fi
}

for name in SchnerrSauer Kunz Merkle; do
    setUp "$name"
    runVela "$name"
    compare "$name" "$WORK/$name/$END_TIME" "$name" || fail=1
done

# Must-fail control: the Schnerr-Sauer vaporisation coefficient Cv 1 -> 1.01
# must not match the reference.
rm -rf "$WORK/control"; cp -r "$WORK/SchnerrSauer" "$WORK/control"; rm -rf "${WORK:?}/control/$END_TIME"
sed -i 's/Cc 0.001; Cv 0.001; }/Cc 0.001; Cv 0.00101; }/' "$WORK/control/constant/fvModels"
(cd "$WORK/control" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for control"; exit 1; }
if compare "control (Cv 1.01)" "$WORK/control/$END_TIME" SchnerrSauer > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the cavitation rate"; fail=1
else
    echo "PASS must-fail control (cavitation Cv)"
fi

[ $fail = 0 ] && echo "foundationVoFCavitation: all cases passed" || { echo "foundationVoFCavitation: FAILED"; exit 1; }
