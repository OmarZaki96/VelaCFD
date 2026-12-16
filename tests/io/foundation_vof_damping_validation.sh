#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's VoFTurbulenceDamping fvModel
# (incompressibleVoF) against stored OpenFOAM 13 results: the explicit
# interface damping source in the epsilon (kEpsilon) or omega (kOmegaSST)
# equation, with OpenFOAM 13's interface fraction, and OpenFOAM 13's
# wall-function distance (the nearest wall polygon of any wall patch, which
# matters in the corner cells). VelaCFD's incompressibleVoF does not follow
# OpenFOAM 13's interface compression, so the interface is held still: a
# closed 2-D box, no gravity, no surface tension and no velocity, with an
# L-shaped water region, 5 time steps of k and epsilon/omega decay,
# diffusion and damping. The mesh points are OpenFOAM 13 blockMesh's
# (stored).
# Must-fail control: delta 1e-4 -> 1.001e-4 (kEpsilon).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_vof_damping_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_vof_damping_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_vof_damping_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationVoFDamping"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_VOF_DAMPING_TOL:-1e-10}
END=0.005
MODELS="kEpsilon kOmegaSST"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

names() {  # model
    if [ "$1" = kEpsilon ]; then echo "alpha.water k epsilon nut"; else echo "alpha.water k omega nut"; fi
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal wall-condition
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    frontAndBack { type empty; }\n}\n' "$5"
    } > "$1"
}

setUp() {  # dir model delta
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.1 0 0) (0.1 0.1 0) (0 0.1 0) (0 0 0.002) (0.1 0 0.002) (0.1 0.1 0.002) (0 0.1 0.002) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 20 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; }
zones
{
    low { type box; box (-1 -1 -1) (1 0.031 1); values { alpha.water 1; } }
    column { type box; box (-1 -1 -1) (0.042 0.072 1); values { alpha.water 1; } }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 5; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(phi,omega) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*" { nCorrectors 1; nSubCycles 1; MULESCorr no; MULES { nIter 1; } }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|k|epsilon|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
    pRefCell 0; pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 0 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model %s; turbulence on; }\n' "$2"
    } > "$c/constant/momentumTransport"
    { header dictionary fvModels
      printf 'turbulenceDamping { type VoFTurbulenceDamping; delta %s; }\n' "$3"
    } > "$c/constant/fvModels"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.1' 'type kqRWallFunction; value uniform 0.1;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.1' 'type epsilonWallFunction; value uniform 0.1;'
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 1' 'type omegaWallFunction; value uniform 1;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type nutkWallFunction; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for m in $MODELS; do
        mkdir -p "$REF/$m"
        setUp "$WORK/ref-$m" "$m" 1e-4
        (cd "$WORK/ref-$m" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
            foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($m)"; exit 1; }
        for f in $(names "$m"); do gzip -9 -n -c "$WORK/ref-$m/$END/$f" > "$REF/$m/$f.gz"; done
    done
    gzip -9 -n -c "$WORK/ref-kEpsilon/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" setFields > log.setFields 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for m in $MODELS; do
    r="$WORK/reference-$m/$END"
    rm -rf "$WORK/reference-$m"; mkdir -p "$r"
    for f in $(names "$m"); do gunzip -c "$REF/$m/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$m" "$m" 1e-4
    runVela "$WORK/case-$m"
    grep -q "running as interFoam" "$WORK/case-$m/log.vela" ||
        { echo "  incompressibleVoF was not mapped to interFoam"; fail=1; }
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$m/$END" "$r" "$TOL" $(names "$m"); then
        echo "PASS $m still interface with VoFTurbulenceDamping"
    else
        echo "FAIL $m still interface with VoFTurbulenceDamping"; fail=1
    fi
done

m=kEpsilon
setUp "$WORK/control" "$m" 1.001e-4
runVela "$WORK/control"
# shellcheck disable=SC2046
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference-$m/$END" "$TOL" $(names "$m") \
    > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see delta"; fail=1
else
    echo "PASS must-fail control (delta 1e-4 -> 1.001e-4)"
fi

[ "$fail" = 0 ] && echo "== foundation VoFTurbulenceDamping validation: PASS" ||
    { echo "== foundation VoFTurbulenceDamping validation: FAIL"; exit 1; }
