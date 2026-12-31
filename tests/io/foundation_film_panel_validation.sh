#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's film module in a foamMultiRun case
# (regionSolvers { film film; panel solid; }) against stored OpenFOAM 13
# results: a water film (liquid H2O, energy solved) running down an
# aluminium panel that starts at 330 K, the film's mappedFilmWall coupled to
# the panel's mappedWall by coupledTemperature on both sides; a fixed
# thickness inlet on part of the top edge, gravitational filmContactAngle
# walls, adjustable time steps (maxCo 0.2) for 0.006 s, i.e. before the
# film front first reaches cells at the wet/dry threshold, where round-off
# grows to 1e-9 within a few steps. Vela and OpenFOAM 13 agree to 2e-13;
# tolerance 1e-10 (T relative to its change from 300 K). Must-fail control:
# panel conductivity 200 -> 210 W/m/K.
#
# The meshes (panel blockMesh, film extruded from it by OpenFOAM 13's
# extrudeToRegionMesh) are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# A second run gives the film inlet a turbulentInlet thickness (OpenFOAM
# 13's random generator; the film's alpha inlet takes it every step).
# A third runs that case decomposed on 2 processes, the inlet split
# between them, against OpenFOAM 13's decomposed run: each process draws
# from its own generator, whose seed OpenFOAM 13 offsets by
# (UINT64_MAX/nProcs)*myProcNo.
#
# Usage: tests/io/foundation_film_panel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_film_panel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_film_panel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFilmPanel"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_TOL:-1e-10}
END=0.006
FILM_NAMES="delta alpha U phi alphaRhoPhi T@300"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 OMPI_MCA_rmaps_base_oversubscribe=1

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '}\n'
    } > "$f"
}

setUp() {  # dir [panel kappa] [inlet: fixed | turbulent]
    local c=$1 kappa=${2:-200} inlet=${3:-fixed} deltaInlet="inlet { type fixedValue; value uniform 1e-3; }"
    [ "$inlet" = turbulent ] && deltaInlet="inlet { type turbulentInlet; fluctuationScale 0.05; referenceField uniform 1e-3; alpha 0.1; value uniform 1e-3; }"
    rm -rf "$c"; mkdir -p "$c/0/film" "$c/0/panel" "$c/constant/film" "$c/constant/panel" \
        "$c/system/film" "$c/system/panel"
    # The panel: x side strip, inlet span, side strip; y down the panel;
    # z through the 2 mm plate (two cells), the film side at z = 0.002.
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices
(
    (0 0 0.002) (0.125 0 0.002) (0.625 0 0.002) (0.75 0 0.002)
    (0 1 0.002) (0.125 1 0.002) (0.625 1 0.002) (0.75 1 0.002)
    (0 0 0) (0.125 0 0) (0.625 0 0) (0.75 0 0)
    (0 1 0) (0.125 1 0) (0.625 1 0) (0.75 1 0)
);
blocks
(
    hex (0 1 9 8 4 5 13 12) (3 2 24) simpleGrading (1 1 1)
    hex (1 2 10 9 5 6 14 13) (12 2 24) simpleGrading (1 1 1)
    hex (2 3 11 10 6 7 15 14) (3 2 24) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((5 6 14 13)); }
    outlet { type patch; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10)); }
    sides { type patch; faces ((8 0 4 12) (15 7 3 11) (13 5 4 12) (15 7 6 14)); }
    extrudeWall { type wall; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6)); }
    insulatedWall { type wall; faces ((8 12 13 9) (9 13 14 10) (10 14 15 11)); }
);
EOF2
    } > "$c/system/panel/blockMeshDict"
    { header dictionary extrudeToRegionMeshDict
      cat <<'EOF2'
region film;
patches (extrudeWall);
adaptMesh yes;
patchTypes (mappedWall);
patchNames (wall);
regionPatchTypes (mappedFilmWall);
regionPatchNames (wall);
regionOppositePatchTypes (empty);
regionOppositePatchNames (empty);
extrudeModel { type linearNormal; nLayers 1; expansionRatio 1; thickness 0.01; }
EOF2
    } > "$c/system/extrudeToRegionMeshDict.film"
    field "$c/0/film/delta" volScalarField "[0 1 0 0 0 0 0]" "uniform 0" \
        "$deltaInlet" \
        "outlet { type zeroGradient; }" "sides { type zeroGradient; }" \
        "wall { type filmContactAngle; contactAngle { type gravitational; theta0 70; thetaAdv 90; thetaRec 50; gTheta 0.1; } value uniform 0; }" \
        "empty { type empty; }"
    field "$c/0/film/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "inlet { type fixedValue; value uniform (0 -0.075 0); }" \
        "outlet { type zeroGradient; }" "sides { type noSlip; }" "wall { type noSlip; }" \
        "empty { type empty; }"
    field "$c/0/film/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "inlet { type zeroGradient; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" "wall { type zeroGradient; }" "empty { type empty; }"
    field "$c/0/film/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "inlet { type fixedValue; value uniform 300; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" "wall { type coupledTemperature; value uniform 300; }" \
        "empty { type empty; }"
    field "$c/0/panel/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 330" \
        "\"(inlet|outlet|sides)\" { type zeroGradient; }" \
        "wall { type coupledTemperature; value uniform 330; }" \
        "insulatedWall { type zeroGradient; }"
    { header uniformDimensionedVectorField g
      printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'
    } > "$c/constant/film/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/film/momentumTransport"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy;
}
mixture { H2O; }
sigma { type constant; sigma 0.07; }
deltaWet 1e-8;
EOF2
    } > "$c/constant/film/physicalProperties"
    { header dictionary physicalProperties
      cat <<EOF2
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 27; }
    equationOfState { rho 2700; }
    transport { kappa $kappa; }
    thermodynamics { hf 0; Cv 900; }
}
EOF2
    } > "$c/constant/panel/physicalProperties"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default filmGauss linear; }
divSchemes
{
    default none; div(phid,alpha) Gauss upwind; div(alphaRhoPhi,U) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/film/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "alpha.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "(U|e).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/film/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/panel/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
EOF2
    } > "$c/system/panel/fvSolution"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header dictionary controlDict
      cat <<EOF2
regionSolvers { film film; panel solid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl adjustableRunTime; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep yes; maxCo 0.2; maxDeltaT 5e-3;
EOF2
    } > "$c/system/controlDict"
}

decomposeDict() {  # dir: 2 processes split across the inlet's span
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n'
    } > "$1/system/decomposeParDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF/film" "$REF/panel" "$REF/mesh/film" "$REF/mesh/panel"
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh -region panel > log.blockMesh 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDict.film -region panel > log.extrude 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/ref/$END/film/$f" > "$REF/film/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/$END/panel/T" > "$REF/panel/T.gz"
    for r in film panel; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    # The same case with a turbulentInlet film thickness (OpenFOAM 13's
    # random generator, one draw per face and step; rivuletPanel).
    mkdir -p "$REF/turbulent/film"
    setUp "$WORK/refTurb" 200 turbulent
    cp -r "$WORK/ref/constant/film/polyMesh" "$WORK/refTurb/constant/film/"
    cp -r "$WORK/ref/constant/panel/polyMesh" "$WORK/refTurb/constant/panel/"
    (cd "$WORK/refTurb" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK"/refTurb/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/refTurb/$END/film/$f" > "$REF/turbulent/film/$f.gz"; done
    # Decomposed on 2 processes.
    mkdir -p "$REF/turbulentPar/film"
    setUp "$WORK/refPar" 200 turbulent
    cp -r "$WORK/ref/constant/film/polyMesh" "$WORK/refPar/constant/film/"
    cp -r "$WORK/ref/constant/panel/polyMesh" "$WORK/refPar/constant/panel/"
    decomposeDict "$WORK/refPar"
    (cd "$WORK/refPar" && decomposePar -allRegions > log.decomposePar 2>&1 &&
        mpirun -np 2 foamMultiRun -parallel > log.foamMultiRun 2>&1 &&
        reconstructPar -allRegions > log.reconstructPar 2>&1) ||
        { tail -20 "$WORK"/refPar/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/refPar/$END/film/$f" > "$REF/turbulentPar/film/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    for r in film panel; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/film" "$WORK/reference/film" "$TOL" $FILM_NAMES &&
        python3 "$FIELDS" "$1/$END/panel" "$WORK/reference/panel" "$TOL" T@300
}

compareTurbulent() {  # dir [reference]
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/film" "$WORK/reference/${2:-turbulent}" "$TOL" $FILM_NAMES
}

rm -rf "$WORK/reference"; mkdir -p "$WORK/reference/film" "$WORK/reference/panel"
for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/film/$f.gz" > "$WORK/reference/film/$f"; done
gunzip -c "$REF/panel/T.gz" > "$WORK/reference/panel/T"
mkdir -p "$WORK/reference/turbulent"
for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/turbulent/film/$f.gz" > "$WORK/reference/turbulent/$f"; done
mkdir -p "$WORK/reference/turbulentPar"
for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/turbulentPar/film/$f.gz" > "$WORK/reference/turbulentPar/$f"; done
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS film panel"; else echo "FAIL film panel"; fail=1; fi
setUp "$WORK/control" 210
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (panel kappa 210)"
fi
setUp "$WORK/turbulent" 200 turbulent
runVela "$WORK/turbulent"
if compareTurbulent "$WORK/turbulent"; then echo "PASS film panel, turbulentInlet thickness"; else echo "FAIL film panel, turbulentInlet thickness"; fail=1; fi
# Must-fail control: the fixed-thickness run against the turbulentInlet
# reference (the comparison sees the inlet fluctuations).
if compareTurbulent "$WORK/case" > "$WORK/turbulent/control.log" 2>&1; then
    cat "$WORK/turbulent/control.log"
    echo "must-fail control PASSED: the comparison cannot see the inlet fluctuations"; fail=1
else
    echo "PASS must-fail control (fixed inlet against the turbulentInlet reference)"
fi
# Decomposed: per-process generators (OpenFOAM 13's seed offsets).
setUp "$WORK/parallel" 200 turbulent
for r in film panel; do
    mkdir -p "$WORK/parallel/constant/$r/polyMesh"
    for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$WORK/parallel/constant/$r/polyMesh/$f"; done
done
decomposeDict "$WORK/parallel"
(cd "$WORK/parallel" && "$BUILD/vela" decomposePar -allRegions > log.decomposePar 2>&1 &&
    mpirun -np 2 "$BUILD/vela" -strict -parallel > log.vela 2>&1 &&
    "$BUILD/vela" reconstructPar -allRegions > log.reconstructPar 2>&1) ||
    { tail -n 20 "$WORK"/parallel/log.*; exit 1; }
if compareTurbulent "$WORK/parallel" turbulentPar; then
    echo "PASS film panel, turbulentInlet thickness, 2 processes"
else
    echo "FAIL film panel, turbulentInlet thickness, 2 processes"; fail=1
fi
# Must-fail control: the serial run against the decomposed reference (the
# comparison sees the per-process seeds).
if compareTurbulent "$WORK/turbulent" turbulentPar > "$WORK/parallel/control.log" 2>&1; then
    cat "$WORK/parallel/control.log"
    echo "must-fail control PASSED: the comparison cannot see the per-process seeds"; fail=1
else
    echo "PASS must-fail control (serial run against the decomposed reference)"
fi
[ "$fail" = 0 ] && echo "== foundation film panel validation: PASS" ||
    { echo "== foundation film panel validation: FAIL"; exit 1; }
