#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's refiner topology changer in the `fluid`
# solver module (buoyant, p_rgh, kEpsilon with wall functions) against
# stored OpenFOAM 13 results: a closed room (20x12x8 cells) heated by a patch
# of its floor, refined on T every step (one level, one buffer layer), so
# that cells are refined and unrefined as the plume rises and spreads.
# OpenFOAM 13's fluid rules after a topology change: every registered field
# is mapped (children copy their parent), p_rgh too (it is not re-formed
# from p) and the buoyancy force field netForce; rhoUf is re-interpolated
# from the mapped rho*U on the faces the change touched; phi = Sf & rhoUf,
# then the compressible CorrectPhi with divrhoU of the mesh before the
# change; rhoUf is corrected after every step (fvc::correctRhoUf). CorrectPhi
# steps the PIMPLE control's non-orthogonal loop as a non-final iteration,
# so the predictors right after it take their non-Final solver settings.
# Fields (U, T, p_rgh) are compared cell by cell matched by position
# (compare_refined.py) after 10 steps.
# Must-fail controls: netForce recomputed on the new mesh
# (VELA_FLUID_REFINER_NETFORCE=recomputed) and Final predictors after the
# flux correction (VELA_CORRECTPHI_FINAL_PREDICTORS=1).
# A restart from VelaCFD's own files at 10 (one step, to 12) is compared with
# OpenFOAM 13's restart from its files: OpenFOAM 13 neither writes nor reads
# dpdt, so its restart starts with dp/dt = 0 (in this closed room the
# pressure level then moves by about 1.9 Pa); control
# VELA_FOUNDATION_READ_DPDT=1 (dpdt written and read, as Vela did up to
# 0.12.1).
# uniform/time must keep beginTime 0 after the mesh changes, as OpenFOAM 13
# writes it; control VELA_REBUILD_BEGIN_TIME=restart (the rebuilt solver
# restarted it at the change, so a restart wrote at shifted times).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_fluid_refiner_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_fluid_refiner_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_fluid_refiner_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFluidRefiner"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_FLUID_REFINER_TOL:-1e-9}
# (A restart from VelaCFD's own files: their last digits differ from
# OpenFOAM 13's by up to 1e-11 relative, which the tutorial-like solver
# tolerances carry to 1e-9 after one step.)
RESTART_TOL=${VELA_FLUID_REFINER_RESTART_TOL:-1e-8}
TIMES="10 20"
FIELDS="U T p_rgh"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal floor-condition walls-condition
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    floor { %s }\n    walls { %s }\n}\n' "$5" "$6"
    } > "$1"
}

setUp() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict; cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (10 0 0) (10 6 0) (0 6 0) (0 0 4) (10 0 4) (10 6 4) (0 6 4) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 12 8) simpleGrading (1 1 1) );
boundary
(
    floor { type wall; faces ((1 5 4 0)); }
    walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict; cat <<'EOF'
defaultValues { T 300; }
zones
{
    heater
    {
        type box; zoneType face;
        box (3.5 -1 1.5) (6.5 1e-5 2.5);
        values { T 600; }
    }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict; cat <<'EOF'
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime 20; deltaT 2;
writeControl timeStep; writeInterval 5; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind;
    div(phi,h) Gauss upwind;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'EOF'
solvers
{
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "rho.*" { solver PCG; preconditioner DIC; tolerance 0; relTol 0; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0.01; }
    p_rghFinal { $p_rgh; relTol 0; }
    "(U|h|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0.1; }
    "(U|h|k|epsilon)Final" { $U; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1000; hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; }\n'
    } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g
      printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'
    } > "$c/constant/g"
    { header uniformDimensionedScalarField pRef
      printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 1e5;\n'
    } > "$c/constant/pRef"
    { header dictionary dynamicMeshDict; cat <<'EOF'
topoChanger
{
    type refiner; libs ("libfvMeshTopoChangers.so");
    refineInterval 1; field T; lowerRefineLevel 300.5; upperRefineLevel 1000;
    unrefineLevel 10; nBufferLayers 1; maxRefinement 1; maxCells 200000;
    correctFluxes ((phi none) (nHatf none) (rhoPhi none) (ghf none));
    dumpLevel false;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    field "$c/0/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" "type noSlip;" "type noSlip;"
    field "$c/0/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" "type fixedValue; value uniform 300;" \
        "type zeroGradient;"
    field "$c/0/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type calculated; value \$internalField;" \
        "type calculated; value \$internalField;"
    field "$c/0/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "type fixedFluxPressure; value \$internalField;" "type fixedFluxPressure; value \$internalField;"
    field "$c/0/k" volScalarField "[0 2 -2 0 0 0 0]" "uniform 8e-2" "type kqRWallFunction; value \$internalField;" \
        "type kqRWallFunction; value \$internalField;"
    field "$c/0/epsilon" volScalarField "[0 2 -3 0 0 0 0]" "uniform 0.23" \
        "type epsilonWallFunction; value \$internalField;" "type epsilonWallFunction; value \$internalField;"
    field "$c/0/nut" volScalarField "[0 2 -1 0 0 0 0]" "uniform 0" "type nutkWallFunction; value uniform 0;" \
        "type nutkWallFunction; value uniform 0;"
    field "$c/0/alphat" volScalarField "[1 -1 -1 0 0 0 0]" "uniform 0" \
        "type compressible::alphatWallFunction; Prt 0.85; value uniform 0;" \
        "type compressible::alphatWallFunction; Prt 0.85; value uniform 0;"
}

prepare() {  # dir tool-prefix: the mesh and the heated floor faces
    (cd "$1" && $2 blockMesh > log.blockMesh 2>&1 && $2 setFields > log.setFields 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

restartDir() {  # run-dir restart-dir: a restart from the run's 10, one step to 12
    rm -rf "${2:?}"; mkdir -p "$2"
    cp -r "$1/constant" "$1/system" "$1/10" "$2/"
    sed -i 's/startFrom startTime;/startFrom latestTime;/; s/endTime [0-9]*;/endTime 12;/; s/writeInterval 5;/writeInterval 1;/' "$2/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref"
    prepare "$WORK/ref" ""
    (cd "$WORK/ref" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$REF/$t/polyMesh"
        for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
        for f in $MESH; do
            src="$WORK/ref/constant/polyMesh/$f"
            for s in $(ls "$WORK/ref" | grep -E '^[0-9.]+$' | sort -g); do  # the newest written at or before t
                [ "$(echo "$s <= $t" | bc)" = 1 ] && [ -f "$WORK/ref/$s/polyMesh/$f" ] && src="$WORK/ref/$s/polyMesh/$f"
            done
            gzip -9 -n -c "$src" > "$REF/$t/polyMesh/$f.gz"
        done
    done
    grep -E "^(Refined|Unrefined) " "$WORK/ref/log.foamRun" > "$REF/changes.txt"
    restartDir "$WORK/ref" "$WORK/ref-restart"
    (cd "$WORK/ref-restart" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM's restart failed"; exit 1; }
    mkdir -p "$REF/restart12/polyMesh"
    for f in $FIELDS; do gzip -9 -n -c "$WORK/ref-restart/12/$f" > "$REF/restart12/$f.gz"; done
    for f in $MESH; do gzip -9 -n -c "$WORK/ref-restart/12/polyMesh/$f" > "$REF/restart12/polyMesh/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference"
rm -rf "$r"; mkdir -p "$r/constant"
for t in $TIMES; do
    mkdir -p "$r/$t/polyMesh"
    for f in $FIELDS; do gunzip -c "$REF/$t/$f.gz" > "$r/$t/$f"; done
    for f in $MESH; do gunzip -c "$REF/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
done

mkdir -p "$r/12/polyMesh"
for f in $FIELDS; do gunzip -c "$REF/restart12/$f.gz" > "$r/12/$f"; done
for f in $MESH; do gunzip -c "$REF/restart12/polyMesh/$f.gz" > "$r/12/polyMesh/$f"; done

runCase() {  # dir [VAR=value]: VelaCFD's run, 0 when it matches the reference
    local c=$1 t ok=0
    setUp "$c"
    prepare "$c" "$BUILD/vela"
    (cd "$c" && env ${2:+"$2"} "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$c/log.vela"; exit 1; }
    grep -E "^(Refined|Unrefined) " "$c/log.vela" > "$c/changes.txt" || true
    if ! cmp -s "$REF/changes.txt" "$c/changes.txt"; then
        echo "  $(basename "$c"): refinement history differs from OpenFOAM 13's:"
        diff "$REF/changes.txt" "$c/changes.txt" | head -n 6
        ok=1
    fi
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$r" "$t" "$c" "$t" "$TOL" $FIELDS || ok=1
    done
    return $ok
}

fail=0
grep -q "Unrefined" "$REF/changes.txt" || { echo "  the reference has no unrefinement"; fail=1; }
if runCase "$WORK/case"; then
    echo "PASS fluid heated room with the refiner ($(wc -l < "$REF/changes.txt") mesh changes)"
else
    echo "FAIL fluid heated room with the refiner"; fail=1
fi
restartCase() {  # run-dir [VAR=value]: VelaCFD's restart from the run's 10, 0 when it matches
    restartDir "$1" "$1-restart"
    (cd "$1-restart" && env ${2:+"$2"} "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1-restart/log.vela"; exit 1; }
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$r" 12 "$1-restart" 12 "$RESTART_TOL" $FIELDS
}
if [ -e "$WORK/case/10/dpdt" ]; then
    echo "FAIL VelaCFD wrote dpdt (OpenFOAM 13 does not)"; fail=1
elif restartCase "$WORK/case"; then
    echo "PASS restart from VelaCFD's own files at 10"
else
    echo "FAIL restart from VelaCFD's own files at 10"; fail=1
fi
# The rebuilt solver keeps the run's begin time (OpenFOAM's Time lives on
# across a mesh change), so uniform/time says 0 as OpenFOAM 13 writes it; a
# begin time moved to the last change shifts a restart's write times.
beginOf() { sed -n 's/^beginTime *\([^;]*\);.*/\1/p' "$1/uniform/time"; }
if [ "$(beginOf "$WORK/case/10")" = 0 ] && [ "$(beginOf "$WORK/case/20")" = 0 ]; then
    echo "PASS beginTime 0 after the mesh changes"
else
    echo "FAIL beginTime $(beginOf "$WORK/case/10") at 10, $(beginOf "$WORK/case/20") at 20 (OpenFOAM 13: 0)"; fail=1
fi
c="$WORK/control-begin"
setUp "$c"
prepare "$c" "$BUILD/vela"
sed -i 's/endTime 20;/endTime 10;/' "$c/system/controlDict"
(cd "$c" && VELA_REBUILD_BEGIN_TIME=restart "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$c/log.vela"; exit 1; }
if [ "$(beginOf "$c/10")" = 0 ]; then
    echo "FAIL control VELA_REBUILD_BEGIN_TIME=restart wrote beginTime 0 (the gate cannot see it)"; fail=1
else
    echo "PASS control VELA_REBUILD_BEGIN_TIME=restart departs (beginTime $(beginOf "$c/10"))"
fi
c="$WORK/control-dpdt"
setUp "$c"
prepare "$c" "$BUILD/vela"
sed -i 's/endTime 20;/endTime 10;/' "$c/system/controlDict"
(cd "$c" && VELA_FOUNDATION_READ_DPDT=1 "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$c/log.vela"; exit 1; }
if restartCase "$c" VELA_FOUNDATION_READ_DPDT=1 > "$c.log" 2>&1; then
    echo "FAIL control VELA_FOUNDATION_READ_DPDT=1 matched (the gate cannot see it)"; fail=1
else
    echo "PASS control VELA_FOUNDATION_READ_DPDT=1 departs"
fi
for control in VELA_FLUID_REFINER_NETFORCE=recomputed VELA_CORRECTPHI_FINAL_PREDICTORS=1; do
    if runCase "$WORK/control-${control%%=*}" "$control" > "$WORK/control-${control%%=*}.log" 2>&1; then
        echo "FAIL control $control matched (the gate cannot see it)"; fail=1
    else
        echo "PASS control $control departs"
    fi
done

[ "$fail" = 0 ] && echo "== foundation fluid refiner validation: PASS" ||
    { echo "== foundation fluid refiner validation: FAIL"; exit 1; }
