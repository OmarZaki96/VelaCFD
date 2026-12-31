#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleFluid module with local time
# stepping (ddtSchemes default localEuler) against stored OpenFOAM 13
# results: the per-cell reciprocal time step rDeltaT from the local Courant
# number, clipped by maxDeltaT, smoothed (fvc::smooth) and damped, in the
# momentum ddt, the ddtCorr flux and the turbulence ddt.
# The case: a 2-D channel with a graded mesh, 60 x 20 cells, a uniform inlet
# into fluid at rest, kEpsilon, 6 steps.
# Case room: the fluid module with gravity (p_rgh): air in a closed box over a
# hot floor, 12 x 8 x 1 cells, kEpsilon, 12 steps, with minDeltaT, maxDeltaT,
# smoothing and damping.
# Must-fail control: rDeltaTSmoothingCoeff 1 (no smoothing).
# Decomposed: the same channel on 3 processors (simple, along the channel)
# against OpenFOAM 13's own 3-processor run (stored in par3/): the
# smoothing wave crosses the processor faces. Its control: no smoothing.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_lts_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_lts_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_lts_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationLts"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_LTS13_TOL:-1e-10}
END=6
NAMES="U p k epsilon nut rDeltaT"
ROOM_NAMES="U T p_rgh k epsilon rDeltaT"
ROOM_TOL=${VELA_LTS13_ROOM_TOL:-5e-7}
ROOM_END=12
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

scalarField() {  # dir name dimensions internal inlet outlet walls
    { header volScalarField "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n    frontAndBack { type empty; }\n}\n' \
          "$5" "$6" "$7"
    } > "$1/0/$2"
}

setUp() {  # dir smoothingCoeff
    local c=$1 smooth=$2
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ( (0 0 -1) (30 0 -1) (30 5 -1) (0 5 -1) (0 0 1) (30 0 1) (30 5 1) (0 5 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (60 20 1) simpleGrading (4 ((0.5 0.5 4) (0.5 0.5 0.25)) 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default localEuler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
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
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    nNonOrthogonalCorrectors 0; nCorrectors 2;
    maxCo 2; rDeltaTSmoothingCoeff $smooth; rDeltaTDampingCoeff 0.5; maxDeltaT 1;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-05;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; }\n'; } \
        > "$c/constant/momentumTransport"
    scalarField "$c" p '[0 2 -2 0 0 0 0]' 0 'type zeroGradient;' 'type fixedValue; value uniform 0;' \
        'type zeroGradient;'
    scalarField "$c" k '[0 2 -2 0 0 0 0]' 0.375 'type fixedValue; value uniform 0.375;' 'type zeroGradient;' \
        'type kqRWallFunction; value uniform 0.375;'
    scalarField "$c" epsilon '[0 2 -3 0 0 0 0]' 14.855 'type fixedValue; value uniform 14.855;' \
        'type zeroGradient;' 'type epsilonWallFunction; value uniform 14.855;'
    scalarField "$c" nut '[0 2 -1 0 0 0 0]' 0 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type nutkWallFunction; value uniform 0;'
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    inlet { type fixedValue; value uniform (10 0 0); }\n'
      printf '    outlet { type zeroGradient; }\n'
      printf '    walls { type noSlip; }\n'
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
}

MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
decomposeDict() {  # dir
    { header dictionary decomposeParDict
      echo "numberOfSubdomains 3; method simple; simpleCoeffs { n (3 1 1); }"
    } > "$1/system/decomposeParDict"
}

roomField() {  # dir name class dimensions internal floor other-walls
    { header "$3" "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$4" "$5"
      printf '    floor { %s }\n    walls { %s }\n    frontAndBack { type empty; }\n}\n' "$6" "$7"
    } > "$1/0/$2"
}

room() {  # dir
    local c=$1 w
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ( (0 0 0) (3 0 0) (3 2 0) (0 2 0) (0 0 1) (3 0 1) (3 2 1) (0 2 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (12 8 1) simpleGrading (2 1 1) );
boundary
(
    floor { type wall; faces ((0 1 5 4)); }
    walls { type wall; faces ((3 7 6 2) (0 4 7 3) (1 2 6 5)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $ROOM_END; deltaT 1;
writeControl timeStep; writeInterval $ROOM_END; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default localEuler; }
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
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|h|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes; nNonOrthogonalCorrectors 0; nCorrectors 2; pRefCell 0; pRefValue 1e5;
    maxCo 0.4; rDeltaTSmoothingCoeff 0.1; rDeltaTDampingCoeff 0.4; minDeltaT 1; maxDeltaT 2;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<'EOF'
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
    { header dictionary momentumTransport; printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; }\n'; } \
        > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    roomField "$c" T volScalarField '[0 0 0 1 0 0 0]' 300 'type fixedValue; value uniform 340;' \
        'type fixedValue; value uniform 300;'
    roomField "$c" U volVectorField '[0 1 -1 0 0 0 0]' '(0 0 0)' 'type noSlip;' 'type noSlip;'
    w='type calculated; value uniform 1e5;'
    roomField "$c" p volScalarField '[1 -1 -2 0 0 0 0]' 1e5 "$w" "$w"
    w='type fixedFluxPressure; value uniform 1e5;'
    roomField "$c" p_rgh volScalarField '[1 -1 -2 0 0 0 0]' 1e5 "$w" "$w"
    w='type kqRWallFunction; value uniform 0.01;'
    roomField "$c" k volScalarField '[0 2 -2 0 0 0 0]' 0.01 "$w" "$w"
    w='type epsilonWallFunction; value uniform 0.01;'
    roomField "$c" epsilon volScalarField '[0 2 -3 0 0 0 0]' 0.01 "$w" "$w"
    w='type nutkWallFunction; value uniform 0;'
    roomField "$c" nut volScalarField '[0 2 -1 0 0 0 0]' 0 "$w" "$w"
    w='type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0;'
    roomField "$c" alphat volScalarField '[1 -1 -1 0 0 0 0]' 0 "$w" "$w"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    mkdir -p "$REF/par3"
    setUp "$WORK/ref3" 0.1
    decomposeDict "$WORK/ref3"
    (cd "$WORK/ref3" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 3 foamRun -parallel > log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "OpenFOAM failed (3 processors)"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref3/$END/$f" > "$REF/par3/$f.gz"; done
    room "$WORK/refRoom"
    (cd "$WORK/refRoom" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed (room)"; exit 1; }
    mkdir -p "$REF/room"
    for f in $ROOM_NAMES; do gzip -9 -n -c "$WORK/refRoom/$ROOM_END/$f" > "$REF/room/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/lts" 0.1
runVela "$WORK/lts"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/lts/$END" "$r" "$TOL" $NAMES; then
    echo "PASS graded channel"
else
    echo "FAIL graded channel"; fail=1
fi

room "$WORK/room"
runVela "$WORK/room"
r2="$WORK/reference/room"
mkdir -p "$r2"
for f in $ROOM_NAMES; do gunzip -c "$REF/room/$f.gz" > "$r2/$f"; done
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/room/$ROOM_END" "$r2" "$ROOM_TOL" $ROOM_NAMES; then
    echo "PASS room"
else
    echo "FAIL room"; fail=1
fi

setUp "$WORK/control" 1
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the smoothing"; fail=1
else
    echo "PASS must-fail control (no smoothing)"
fi

r3="$WORK/reference3/$END"
rm -rf "$WORK/reference3"; mkdir -p "$r3"
for f in $NAMES; do gunzip -c "$REF/par3/$f.gz" > "$r3/$f"; done
for v in par3 par3-control; do
    c="$WORK/$v"
    if [ "$v" = par3 ]; then setUp "$c" 0.1; else setUp "$c" 1; fi
    decomposeDict "$c"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -strict -parallel > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) || { tail -n 20 "$c"/log.*; exit 1; }
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$c/$END" "$r3" "$TOL" $NAMES > "$c/compare.log" 2>&1; then
        if [ "$v" = par3 ]; then cat "$c/compare.log"; echo "PASS graded channel on 3 processors"; else
            cat "$c/compare.log"; echo "must-fail control PASSED on 3 processors"; fail=1; fi
    else
        if [ "$v" = par3 ]; then cat "$c/compare.log"; echo "FAIL graded channel on 3 processors"; fail=1; else
            echo "PASS must-fail control on 3 processors (no smoothing)"; fi
    fi
done

[ "$fail" = 0 ] && echo "== foundation local time stepping validation: PASS" ||
    { echo "== foundation local time stepping validation: FAIL"; exit 1; }
