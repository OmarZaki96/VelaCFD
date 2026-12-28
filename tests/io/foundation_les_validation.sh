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
# kEqnVanDriest: the vanDriest delta's wall distance is OpenFOAM 13's
# fvPatchDistWave::calculateAndCorrect<WallLocationYPlus>: the face-cell
# wave (stopping where y/y* reaches yPlusCutOff 500), then two layers of
# exact distances to the wall polygons carrying their y* (v1912 corrects
# the distance only, from the wall points).
# The *14 variants carry an OpenFOAM 14 banner and its coefficient layout
# (optionalTypeDict): `kEqn { }`, `cubeRootVol { deltaCoeff 1.3; }`,
# `vanDriest { cubeRootVol { } }` and an fvModel's coefficients in
# `semiImplicitSource { }` (a uniform momentum source); stored OpenFOAM 14
# results.
# Must-fail controls: kEqn Ck 0.094 -> 0.0941, WALE Cw 0.325 -> 0.3251,
# dynamicKEqn (which computes its coefficients) turbulentInlet alpha
# 0.1 -> 0.1001, vanDriest Cdelta 0.158 -> 0.1581 (0.2 -> 0.2001 in 14),
# kEqn14 deltaCoeff 1.3 -> 1.3001.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (MAKE_REFERENCE14=1 with OpenFOAM 14 sourced: the *14 variants).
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

names() {  # variant
    case "$1" in
        WALE) echo "U p nut" ;;
        SpalartAllmaras*) echo "U p nuTilda nut" ;;
        kOmegaSSTDES) echo "U p k omega nut" ;;
        *) echo "U p k nut" ;;
    esac
}

model() {  # variant
    case "$1" in kEqn*) echo kEqn ;; *) echo "$1" ;; esac
}

lesDict() {  # variant coefficient-entry control
    local m d=1.3 cd=0.158
    m=$(model "$1")
    case "$1" in
        *14)
            [ "$3" = 1 ] && [ "$1" = kEqn14 ] && d=1.3001
            cd=0.2; [ "$3" = 1 ] && cd=0.2001
            if [ "$1" = kEqnVanDriest14 ]; then
                printf '    delta vanDriest;
    vanDriest { delta cubeRootVol; cubeRootVol { deltaCoeff 1.2; } '
                printf 'Aplus 30; Cdelta %s; }
' "$cd"
            else
                printf '    delta cubeRootVol;
    cubeRootVol { deltaCoeff %s; }
' "$d"
            fi
            printf '    %s { %s }
' "$m" "$2" ;;
        SpalartAllmaras* | kOmegaSSTDES)
            local delta=cubeRootVol
            [ "$1" = SpalartAllmarasIDDES ] && delta=IDDESDelta
            printf '    delta %s;
    cubeRootVolCoeffs { deltaCoeff 1; }
' "$delta"
            printf '    IDDESDeltaCoeffs { hmax maxDeltaxyz; maxDeltaxyzCoeffs { deltaCoeff 1; } }
'
            printf '    %sCoeffs { %s }
' "$m" "$2" ;;
        kEqnVanDriest)
            [ "$3" = 1 ] && cd=0.1581
            printf '    delta vanDriest;
    vanDriestCoeffs { delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } '
            printf 'Aplus 26; Cdelta %s; }
' "$cd"
            printf '    %sCoeffs { %s }
' "$m" "$2" ;;
        *)
            printf '    delta cubeRootVol;
    cubeRootVolCoeffs { deltaCoeff %s; }
' 1
            printf '    %sCoeffs { filter simple; %s }
' "$m" "$2" ;;
    esac
}

initialU() {  # a smooth non-uniform start: in a uniform flow the dynamic KK is round-off
    awk 'BEGIN { printf "nonuniform List<vector> 1024 (";
        for (k = 0; k < 8; k++) for (j = 0; j < 8; j++) for (i = 0; i < 16; i++) {
            x = (i + 0.5) / 16; y = (j + 0.5) / 8; z = (k + 0.5) / 8;
            printf " (%.12g %.12g %.12g)", 10 + sin(6.283185307179586 * x) * cos(3.141592653589793 * (y - 0.5)),
                0.5 * sin(6.283185307179586 * z), 0.3 * cos(6.283185307179586 * (x + y)) }
        printf " )" }'
}

setUp() {  # dir variant coefficient-entry [turbulentInlet alpha] [control]
    local c=$1 m
    m=$(model "$2")
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    # The vanDriest variants contract the duct (two slanted walls) and grade
    # it towards the walls, so that the nearest wall face by face centre and
    # by polygon differ near the slanted walls.
    local verts='(0 0 0) (0.1 0 0) (0.1 0.02 0) (0 0.02 0) (0 0 0.02) (0.1 0 0.02) (0.1 0.02 0.02) (0 0.02 0.02)'
    local grading='simpleGrading (1 1 1)'
    if [[ "$2" == kEqnVanDriest* ]]; then
        verts='(0 0 0) (0.1 0 0) (0.1 0.012 0) (0 0.02 0) (0 0 0.02) (0.1 0 0.014) (0.1 0.012 0.014) (0 0.02 0.02)'
        grading='simpleGrading (1 ((0.5 0.5 20) (0.5 0.5 0.05)) ((0.5 0.5 20) (0.5 0.5 0.05)))'
    fi
    { header dictionary blockMeshDict
      cat <<EOT
convertToMeters 1;
vertices ( $verts );
blocks ( hex (0 1 2 3 4 5 6 7) (16 8 8) $grading );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOT
    } > "$c/system/blockMeshDict"
    { if [[ "$2" == *14 ]]; then
          printf '/* OpenFOAM: The Open Source CFD Toolbox | Website: https://openfoam.org | Version: 14 */\n'
      fi
      header dictionary controlDict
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
    div(phi,nuTilda) Gauss upwind;
    div(phi,omega) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
wallDist { method meshWave; }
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
    "(U|k|nuTilda|omega)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; transportCorrectionFinal yes; }
EOT
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-5;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType LES;\nLES\n{\n    model %s;\n    turbulence on;\n' "$m"
      lesDict "$2" "$3" "${5:-0}"
      printf '}\n'
    } > "$c/constant/momentumTransport"
    if [[ "$2" == *14 ]]; then
        { header dictionary fvModels
          printf 'momentumSource\n{\n    type semiImplicitSource;\n'
          printf '    semiImplicitSource\n    {\n        cellZone all;\n        volumeMode specific;\n'
          printf '        sources { U { explicit (50 0 0); implicit 0; } }\n    }\n}\n'
        } > "$c/constant/fvModels"
    fi
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' "$(initialU)" \
        "type turbulentInlet; referenceField uniform (10 0 0); fluctuationScale (0.02 0.01 0.01); alpha ${4:-0.1}; value uniform (10 0 0);" \
        'type inletOutlet; inletValue uniform (0 0 0); value uniform (10 0 0);' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.02' 'type fixedValue; value uniform 0.02;' \
        'type inletOutlet; inletValue uniform 0.02; value uniform 0.02;' 'type kqRWallFunction; value uniform 0.02;'
    field "$c/0/nuTilda" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 1e-4' 'type fixedValue; value uniform 1e-4;' \
        'type inletOutlet; inletValue uniform 1e-4; value uniform 1e-4;' 'type fixedValue; value uniform 0;'
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 100' 'type fixedValue; value uniform 100;' \
        'type inletOutlet; inletValue uniform 100; value uniform 100;' 'type omegaWallFunction; value uniform 100;'
    local nutWall='type nutkWallFunction; value uniform 0;'
    [ "$m" = WALE ] && nutWall='type zeroGradient;'
    [[ "$m" == SpalartAllmaras* ]] && nutWall='type nutUSpaldingWallFunction; value uniform 0;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' "$nutWall"
}

MODELS=${VELA_LES_MODELS:-"kEqn WALE dynamicKEqn kEqnVanDriest SpalartAllmarasDES SpalartAllmarasDDES SpalartAllmarasIDDES kOmegaSSTDES"}
MODELS14="kEqn14 kEqnVanDriest14"
coeffs() {  # variant control
    case "$(model "$1"):$2" in
        kEqn:0) echo "Ck 0.094;" ;;
        kEqn:1) echo "Ck 0.0941;" ;;
        WALE:0) echo "Cw 0.325;" ;;
        WALE:1) echo "Cw 0.3251;" ;;
        dynamicKEqn:*) echo "" ;;
        SpalartAllmaras*:0) echo "Cb1 0.1355;" ;;
        SpalartAllmaras*:1) echo "Cb1 0.1356;" ;;
        kOmegaSSTDES:0) echo "FSST 0; CDES 0.61;" ;;
        kOmegaSSTDES:1) echo "FSST 0; CDES 0.6101;" ;;
    esac
}

if [ "${MAKE_REFERENCE:-}" = 1 ] || [ "${MAKE_REFERENCE14:-}" = 1 ]; then
    if [ "${MAKE_REFERENCE14:-}" = 1 ]; then list=$MODELS14; else list=$MODELS; fi
    mkdir -p "$REF"
    for m in $list; do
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
for m in $MODELS $MODELS14; do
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

    # dynamicKEqn computes its coefficients: its control changes the inlet;
    # the vanDriest and *14 controls change Cdelta or deltaCoeff instead of Ck.
    a=0.1; [ "$m" = dynamicKEqn ] && a=0.1001
    ctl=1; [ "$m" != "$(model "$m")" ] && ctl=0
    setUp "$WORK/control-$m" "$m" "$(coeffs "$m" $ctl)" "$a" 1
    runVela "$WORK/control-$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control-$m/$END" "$r" "$TOL" $(names "$m") > /dev/null 2>&1; then
        echo "FAIL $m must-fail control matched"; fail=1
    else
        echo "PASS $m must-fail control differs"
    fi
done
exit $fail
