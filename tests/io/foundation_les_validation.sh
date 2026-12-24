#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's LES models in Foundation cases
# (incompressibleFluid) against stored OpenFOAM 13 results (OpenFOAM v1912,
# which CI installs, computes these differently):
#   - `small` is DBL_EPSILON in OpenFOAM 13 (v1912 SMALL = 1e-15): WALE's
#     denominator guard, dynamicKEqn's KK bound and LESModel's kMin;
#   - turbulentInlet draws from randomGenerator, one 31-bit output per
#     component (v1912's Random::scalar01 combines two);
#   - nutkWallFunction takes the cell's distance to the nearest wall polygon
#     of any wall patch (nearWallDist), the same y on all of a corner cell's
#     wall faces, in LES as in RAS.
# A square duct (3-D, 1024 cells, walls on four sides) with a turbulentInlet
# inlet and a smooth non-uniform initial velocity, PIMPLE with backward time stepping, three steps with tight solver
# tolerances, with kEqn (nutkWallFunction walls), WALE and dynamicKEqn
# (PIMPLE names transportCorrectionFinal, which -strict must accept).
# Must-fail controls: kEqn Ck 0.094 -> 0.0941, WALE Cw 0.325 -> 0.3251,
# dynamicKEqn (which computes its coefficients) turbulentInlet alpha
# 0.1 -> 0.1001.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_les_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_les_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_les_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationLES"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_LES_TOL:-1e-9}
END=0.0003
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet wall
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n}\n' "$5" "$6" "$7"
    } > "$1"
}

names() {  # model
    if [ "$1" = WALE ]; then echo "U p nut"; else echo "U p k nut"; fi
}

initialU() {  # a smooth non-uniform start: in a uniform flow the dynamic KK is round-off
    awk 'BEGIN { printf "nonuniform List<vector> 1024 (";
        for (k = 0; k < 8; k++) for (j = 0; j < 8; j++) for (i = 0; i < 16; i++) {
            x = (i + 0.5) / 16; y = (j + 0.5) / 8; z = (k + 0.5) / 8;
            printf " (%.12g %.12g %.12g)", 10 + sin(6.283185307179586 * x) * cos(3.141592653589793 * (y - 0.5)),
                0.5 * sin(6.283185307179586 * z), 0.3 * cos(6.283185307179586 * (x + y)) }
        printf " )" }'
}

setUp() {  # dir model coefficient-entry [turbulentInlet alpha]
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOT'
convertToMeters 1;
vertices
(
    (0 0 0) (0.1 0 0) (0.1 0.02 0) (0 0.02 0)
    (0 0 0.02) (0.1 0 0.02) (0.1 0.02 0.02) (0 0.02 0.02)
);
blocks ( hex (0 1 2 3 4 5 6 7) (16 8 8) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOT
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.0001;
writeControl timeStep; writeInterval 3; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOT
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOT'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,k) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOT'
solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; transportCorrectionFinal yes; }
EOT
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-5;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType LES;\nLES\n{\n    model %s;\n    turbulence on;\n    delta cubeRootVol;\n' "$2"
      printf '    cubeRootVolCoeffs { deltaCoeff %s; }\n    %sCoeffs { filter simple; %s }\n}\n' 1 "$2" "$3"
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' "$(initialU)" \
        "type turbulentInlet; referenceField uniform (10 0 0); fluctuationScale (0.02 0.01 0.01); alpha ${4:-0.1}; value uniform (10 0 0);" \
        'type inletOutlet; inletValue uniform (0 0 0); value uniform (10 0 0);' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.02' 'type fixedValue; value uniform 0.02;' \
        'type inletOutlet; inletValue uniform 0.02; value uniform 0.02;' 'type kqRWallFunction; value uniform 0.02;'
    local nutWall='type nutkWallFunction; value uniform 0;'
    [ "$2" = WALE ] && nutWall='type zeroGradient;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' "$nutWall"
}

MODELS="kEqn WALE dynamicKEqn"
coeffs() {  # model control
    case "$1:$2" in
        kEqn:0) echo "Ck 0.094;" ;;
        kEqn:1) echo "Ck 0.0941;" ;;
        WALE:0) echo "Cw 0.325;" ;;
        WALE:1) echo "Cw 0.3251;" ;;
        dynamicKEqn:*) echo "" ;;
    esac
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for m in $MODELS; do
        mkdir -p "$REF/$m"
        setUp "$WORK/ref-$m" "$m" "$(coeffs "$m" 0)"
        (cd "$WORK/ref-$m" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed ($m)"; exit 1; }
        for f in $(names "$m"); do gzip -9 -c "$WORK/ref-$m/$END/$f" > "$REF/$m/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

fail=0
for m in $MODELS; do
    r="$WORK/reference-$m/$END"
    rm -rf "$WORK/reference-$m"; mkdir -p "$r"
    for f in $(names "$m"); do gunzip -c "$REF/$m/$f.gz" > "$r/$f"; done

    setUp "$WORK/case-$m" "$m" "$(coeffs "$m" 0)"
    runVela "$WORK/case-$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$m/$END" "$r" "$TOL" $(names "$m"); then
        echo "PASS $m square duct"
    else
        echo "FAIL $m square duct"; fail=1
    fi

    # dynamicKEqn computes its coefficients: its control changes the inlet.
    a=0.1; [ "$m" = dynamicKEqn ] && a=0.1001
    setUp "$WORK/control-$m" "$m" "$(coeffs "$m" 1)" "$a"
    runVela "$WORK/control-$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control-$m/$END" "$r" "$TOL" $(names "$m") > /dev/null 2>&1; then
        echo "FAIL $m must-fail control matched"; fail=1
    else
        echo "PASS $m must-fail control differs"
    fi
done
exit $fail
