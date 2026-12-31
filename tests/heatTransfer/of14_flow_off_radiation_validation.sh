#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 14 `fluid` case with PIMPLE `flow off`
# (only the thermophysics is solved, on the fluid at rest) and fvDOM
# radiation between grey, partly reflecting walls, against stored
# OpenFOAM 14 results. The case: a 2-D square box, 0.4 m, 10 x 10 cells, a
# hot wall (700 K) facing a cold one (350 K), the other two walls at 450 K,
# all with emissivity 0.6; a participating gas (absorptivity and emissivity
# 0.4) with constant kappa (OpenFOAM 14's `kappa` in place of Pr), steady,
# 4 iterations with h relaxed by 0.7. The radiation fvModel is corrected
# before the energy equation, and each grey wall's incident flux is the sum
# of the rays' qin as each ray last set it (OpenFOAM 13/14). The case's
# controlDict ships only as system/controlDict.orig, which OpenFOAM 13/14
# read in place of a missing file. Compared to 1e-9: T, G and two rays.
# Must-fail control: the hot wall's emissivity 0.65 for 0.6.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/of14_flow_off_radiation_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_flow_off_radiation_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_flow_off_radiation_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of14FlowOffRadiation"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_FLOW_OFF_TOL:-1e-9}
END=4
NAMES="T G ILambda_0_0 ILambda_5_0"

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

# scalar field: dir name dimensions internal (hot cold walls boundary entries)
field() {
    { header volScalarField "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    hot { %s }\n    cold { %s }\n    walls { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6" "$7"
    } > "$1/0/$2"
}

setUp() {  # dir [control]
    local c=$1 eHot=0.6
    [ "${2:-}" = control ] && eHot=0.65
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'END_OF_DICT'
convertToMeters 0.4;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 1) simpleGrading (1 1 1));
boundary
(
    hot { type wall; faces ((0 4 7 3)); }
    cold { type wall; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
END_OF_DICT
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'END_OF_DICT'
solver fluid;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 4;
deltaT 1;
writeControl timeStep;
writeInterval 4;
writeFormat ascii;
writePrecision 17;
timeFormat general;
END_OF_DICT
    } > "$c/system/controlDict.orig"
    { header dictionary fvSchemes
      cat <<'END_OF_DICT'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,h) bounded Gauss upwind;
    div(phi,K) bounded Gauss upwind;
    div(Ji,Ii_h) bounded Gauss upwind;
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
    "Ii.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    h { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    flow off;
    momentumPredictor no;
}
relaxationFactors { equations { h 0.7; } }
END_OF_DICT
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      printf 'dimensions [acceleration];\nvalue (0 -9.81 0);\n'; } > "$c/constant/g"
    { header uniformDimensionedScalarField pRef
      printf 'dimensions [pressure];\nvalue 1e5;\n'; } > "$c/constant/pRef"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header dictionary thermophysicalTransport; printf 'laminar { model Fourier; }\n'; } \
        > "$c/constant/thermophysicalTransport"
    { header dictionary physicalProperties
      cat <<'END_OF_DICT'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; hf 0; }
    transport { mu 1.8e-5; kappa 0.026; }
}
END_OF_DICT
    } > "$c/constant/physicalProperties"
    { header dictionary fvModels
      printf 'radiation\n{\n    type radiation;\n    libs ("libradiationModels.so");\n}\n'; } > "$c/constant/fvModels"
    { header dictionary radiationProperties
      cat <<'END_OF_DICT'
radiationModel fvDOM;
fvDOM { nPhi 3; nTheta 1; tolerance 1e-3; maxIter 5; }
solverFreq 1;
absorptionEmissionModel constant;
constant { absorptivity 0.4; emissivity 0.4; E 0; }
scatterModel none;
sootModel none;
END_OF_DICT
    } > "$c/constant/radiationProperties"
    local fixed="type fixedValue; value uniform"
    field "$c" T "[temperature]" 450 "$fixed 700;" "$fixed 350;" "$fixed 450;"
    field "$c" p "[pressure]" 1e5 "type calculated; value uniform 1e5;" "type calculated; value uniform 1e5;" \
        "type calculated; value uniform 1e5;"
    field "$c" p_rgh "[pressure]" 1e5 "type fixedFluxPressure; value uniform 1e5;" \
        "type fixedFluxPressure; value uniform 1e5;" "type fixedFluxPressure; value uniform 1e5;"
    local grey="type greyDiffusiveRadiation; emissivityMode lookup;"
    field "$c" IDefault "[heatFluxDensity]" 0 "$grey emissivity uniform $eHot; value uniform 0;" \
        "$grey emissivity uniform 0.6; value uniform 0;" "$grey emissivity uniform 0.6; value uniform 0;"
    local marshak="type MarshakRadiation; emissivityMode lookup;"
    field "$c" G "[heatFluxDensity]" 0 "$marshak emissivity uniform $eHot; value uniform 0;" \
        "$marshak emissivity uniform 0.6; value uniform 0;" "$marshak emissivity uniform 0.6; value uniform 0;"
    { header volVectorField U
      printf 'dimensions [velocity];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    "(hot|cold|walls)" { type noSlip; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}"; mkdir -p "$DATA"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -n 20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$DATA/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
for f in $NAMES; do [ -s "$DATA/$f.gz" ] || { echo "missing reference $DATA/$f.gz"; exit 1; }; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$DATA/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/box"
runVela "$WORK/box"
grep -q "Evolving thermodynamics" "$WORK/box/log.vela" || { echo "FAIL box: not run as flow off"; fail=1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/box/$END" "$r" "$TOL" $NAMES; then echo "PASS box"; else echo "FAIL box"; fail=1; fi

setUp "$WORK/control" control
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the wall emissivity"; fail=1
else
    echo "PASS must-fail control (hot wall emissivity 0.65)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 flow off radiation validation: PASS" ||
    { echo "== OpenFOAM 14 flow off radiation validation: FAIL"; exit 1; }
