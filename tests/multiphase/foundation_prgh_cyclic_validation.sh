#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's prghCyclicPressure (p_rgh on a cyclic
# pair along gravity, as the incompressibleVoF trayedPipe tutorial uses)
# against stored OpenFOAM 13 results. Each side of the pair carries its own
# jump, recomputed from the pressure solution (phiHbyA, rAUf, ghf and the
# owner's rho and rhoInf) every time the p_rgh equation is built.
# The case: a 2-D vertical channel, periodic from bottom to top, walls at
# the sides, a water layer with a tilted column under air, 20 time steps.
# The interface compression coefficient is 0 (Gauss interfaceCompression
# vanLeer 0), the form VelaCFD runs as OpenFOAM 13 does. The mesh is
# OpenFOAM 13 blockMesh's (stored: its cyclic faces are numbered in another
# order than VelaCFD's blockMesh).
# Must-fail control: rhoInf 1 -> 1.001 (the jump's hydrostatic part).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_prgh_cyclic_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_prgh_cyclic_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_prgh_cyclic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPrghCyclic"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_PRGH_CYCLIC_TOL:-1e-10}
END=0.002
NAMES="p_rgh U alpha.water"
MESH_FILES="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal wall bottom top
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    sides { %s }\n    lower { %s }\n    upper { %s }\n    frontAndBack { type empty; }\n}\n' \
          "$5" "$6" "$7"
    } > "$1"
}

setUp() {  # dir rhoInf
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.025 0 0) (0.025 0.1 0) (0 0.1 0) (0 0 0.002) (0.025 0 0.002) (0.025 0.1 0.002) (0 0.1 0.002) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 32 1) simpleGrading (1 1 1) );
boundary
(
    sides { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    lower { type cyclic; neighbourPatch upper; faces ((1 5 4 0)); }
    upper { type cyclic; neighbourPatch lower; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; }
zones
{
    layer { type box; box (-1 -1 -1) (1 0.0372 1); values { alpha.water 1; } }
    column { type box; box (-1 -1 -1) (0.0081 0.0655 1); values { alpha.water 1; } }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.0001;
writeControl timeStep; writeInterval 20; purgeWrite 0;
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
    div(phi,alpha) Gauss interfaceCompression vanLeer 0;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*" { nCorrectors 1; nSubCycles 1; MULESCorr no; MULES { nIter 2; } }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
    pRefCell 0; pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' 'type cyclic;' 'type cyclic;'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
        "type prghCyclicPressure; patchType cyclic; rhoInf $2; value uniform 0;" \
        'type prghCyclicPressure; patchType cyclic; value uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type cyclic;' 'type cyclic;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    for f in $MESH_FILES; do gzip -9 -n -c "$WORK/ref/constant/polyMesh/$f" > "$REF/mesh.$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    mkdir -p "$1/constant/polyMesh"
    for f in $MESH_FILES; do gunzip -c "$REF/mesh.$f.gz" > "$1/constant/polyMesh/$f"; done
    (cd "$1" && "$BUILD/vela" setFields > log.setFields 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
setUp "$WORK/case" 1
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS periodic water column with prghCyclicPressure"
else
    echo "FAIL periodic water column with prghCyclicPressure"; fail=1
fi

setUp "$WORK/control" 1.001
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see rhoInf"; fail=1
else
    echo "PASS must-fail control (rhoInf 1 -> 1.001)"
fi

[ "$fail" = 0 ] && echo "== foundation prghCyclicPressure validation: PASS" ||
    { echo "== foundation prghCyclicPressure validation: FAIL"; exit 1; }
