#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13/14 financialFoam output: a 1-D option
# price case (Black-Scholes, 200 cells) run 3 steps in the Foundation
# dialect. OpenFOAM 13 and 14 write one raw set file per write time,
# postProcessing/financialFoam/<time>/financialFoam.xy, with the columns
# x V delta right-aligned in writePrecision + 7 characters (v1912 writes
# graphs/<time>/V.xy and delta.xy). The file must be byte-identical to the
# stored OpenFOAM 13 reference (natural-order DILU, as OpenFOAM's). The
# must-fail control changes sigma 0.2 -> 0.21.
#
# usage: foundation_financial_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: foundation_financial_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
REF="$HERE/data/foundationFinancial"
mkdir -p "$WORK"

setUp() {  # dir sigma
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    cat > "$c/system/controlDict" <<EOT
FoamFile { format ascii; class dictionary; object controlDict; }
startFrom startTime; startTime 0; stopAt endTime; endTime 0.006; deltaT 0.002;
writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 6;
timeFormat general; timePrecision 6; graphFormat raw;
EOT
    cat > "$c/system/blockMeshDict" <<'EOT'
FoamFile { format ascii; class dictionary; object blockMeshDict; }
convertToMeters 100;
vertices ((0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.1) (1 0 0.1) (1 0.1 0.1) (0 0.1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (200 1 1) simpleGrading (1 1 1));
defaultPatch { type empty; }
boundary
(
    low { type patch; faces ((0 4 7 3)); }
    high { type patch; faces ((2 6 5 1)); }
);
EOT
    cat > "$c/system/fvSchemes" <<'EOT'
FoamFile { format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,V) Gauss linear; }
laplacianSchemes { default none; laplacian(DV,V) Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOT
    cat > "$c/system/fvSolution" <<'EOT'
FoamFile { format ascii; class dictionary; object fvSolution; }
solvers { V { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; } }
EOT
    cat > "$c/constant/financialProperties" <<EOT
FoamFile { format ascii; class dictionary; object financialProperties; }
strike 30; r 0.05; sigma $2; s 0; xi 0.1; eta 0;
EOT
    cat > "$c/0/V" <<'EOT'
FoamFile { format ascii; class volScalarField; object V; }
dimensions [0 1 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    low { type fixedValue; value uniform 0; }
    high { type fixedGradient; gradient uniform 1; }
    defaultFaces { type empty; }
}
EOT
}

XY=postProcessing/financialFoam/0.006/financialFoam.xy
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref" 0.2
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && financialFoam > log.financialFoam 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    mkdir -p "$REF"; cp "$WORK/ref/$XY" "$REF/financialFoam.xy"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=1 "$BUILD/vela" -solver financialFoam > log.vela 2>&1) ||
        { tail -20 "$1"/log.*; echo "FAIL: Vela did not run"; exit 1; }
}
fail=0
setUp "$WORK/case" 0.2
runVela "$WORK/case"
if cmp -s "$WORK/case/$XY" "$REF/financialFoam.xy"; then
    echo "PASS financialFoam.xy (byte-identical to OpenFOAM 13)"
else
    echo "FAIL financialFoam.xy"; diff "$WORK/case/$XY" "$REF/financialFoam.xy" | head -5; fail=1
fi
setUp "$WORK/control" 0.21
runVela "$WORK/control"
if cmp -s "$WORK/control/$XY" "$REF/financialFoam.xy"; then
    echo "FAIL must-fail control (sigma 0.2 -> 0.21) matched"; fail=1
else
    echo "PASS must-fail control (sigma 0.2 -> 0.21)"
fi
[ $fail = 0 ] && echo "== foundation financialFoam validation: PASS" || echo "== foundation financialFoam validation: FAIL"
exit $fail
