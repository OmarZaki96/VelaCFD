#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's compressible `solver fluid` with internal
# energy against stored OpenFOAM 13 results: a coarse supersonic (Mach 1.9)
# 2-D channel past a prism, after OpenFOAM 13's fluid/prism tutorial
# (hePsiThermo, hConst, sensibleInternalEnergy, kEpsilon with wall functions
# on the prism, supersonicFreestream walls, waveTransmissive outlet,
# transonic PIMPLE with 2 outer correctors), 10 time steps. This checks the
# three OpenFOAM 13 forms a strongly compressible e case exposes:
#   - unityLewisEddyDiffusivity alphaEff = kappa/Cpv + alphat (OpenFOAM
#     v1912 scales alphat by Cp/Cv as well),
#   - correctPressure ends with the density from the continuity equation
#     (OpenFOAM v1912 resets it to the thermo density), and
#   - the turbulence model's laminar viscosity mu/(psi p) (thermo density).
# The tutorial's inletOutlet T/k/epsilon on the top and bottom walls switch
# on the round-off sign of the tangential flux there, so this case uses
# zeroGradient on those walls. Upwind schemes as in the tutorial; the mesh
# points are OpenFOAM 13 blockMesh's (stored).
# Must-fail control: Pr 0.7 -> 0.707.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_prism_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_prism_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_prism_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPrism"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_PRISM_TOL:-1e-9}
END=5e-06
NAMES="U p T rho phi k epsilon nut alphat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet walls prism
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n' "$5" "$6"
      printf '    "(bottom|top)Wall" { %s }\n    prismWall { %s }\n' "$7" "$8"
      printf '    defaultFaces { type empty; }\n}\n'
    } > "$1"
}

setUp() {  # dir Pr
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 0.01;
vertices
(
    (0 0 0) (24 0 0) (31 0 0) (100 0 0) (0 0.8 0) (24 0.8 0) (31 0.8 0) (100 0.8 0)
    (0 6 0) (27 6 0) (31 4 0) (100 4 0) (31 8 0) (100 8 0) (0 11.2 0) (24 11.2 0)
    (31 11.2 0) (100 11.2 0) (0 12 0) (24 12 0) (31 12 0) (100 12 0)
    (0 0 8) (24 0 8) (31 0 8) (100 0 8) (0 0.8 8) (24 0.8 8) (31 0.8 8) (100 0.8 8)
    (0 6 8) (27 6 8) (31 4 8) (100 4 8) (31 8 8) (100 8 8) (0 11.2 8) (24 11.2 8)
    (31 11.2 8) (100 11.2 8) (0 12 8) (24 12 8) (31 12 8) (100 12 8)
);
blocks
(
    hex (0 1 5 4 22 23 27 26) (8 4 1) simpleGrading (0.2 2.5 1)
    hex (4 5 9 8 26 27 31 30) (8 8 1) simpleGrading (0.2 1 1)
    hex (5 6 10 9 27 28 32 31) (8 8 1) simpleGrading (1 1 1)
    hex (1 2 6 5 23 24 28 27) (8 4 1) simpleGrading (1 2.5 1)
    hex (2 3 7 6 24 25 29 28) (30 4 1) simpleGrading (4 2.5 1)
    hex (6 7 11 10 28 29 33 32) (30 8 1) simpleGrading (4 1 1)
    hex (10 11 13 12 32 33 35 34) (30 10 1) simpleGrading (4 1 1)
    hex (12 13 17 16 34 35 39 38) (30 8 1) simpleGrading (4 1 1)
    hex (16 17 21 20 38 39 43 42) (30 4 1) simpleGrading (4 0.4 1)
    hex (15 16 20 19 37 38 42 41) (8 4 1) simpleGrading (1 0.4 1)
    hex (9 12 16 15 31 34 38 37) (8 8 1) simpleGrading (1 1 1)
    hex (8 9 15 14 30 31 37 36) (8 8 1) simpleGrading (0.2 1 1)
    hex (14 15 19 18 36 37 41 40) (8 4 1) simpleGrading (0.2 0.4 1)
);
defaultPatch { type empty; }
boundary
(
    inlet { type patch; faces ((0 22 26 4) (4 26 30 8) (8 30 36 14) (14 36 40 18)); }
    outlet { type patch; faces ((3 7 29 25) (7 11 33 29) (11 13 35 33) (13 17 39 35) (17 21 43 39)); }
    bottomWall { type patch; faces ((0 1 23 22) (1 2 24 23) (2 3 25 24)); }
    topWall { type patch; faces ((18 40 41 19) (19 41 42 20) (20 42 43 21)); }
    prismWall { type wall; faces ((12 10 32 34) (12 34 31 9) (9 31 32 10)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 5e-07;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind;
    div(phi,e) Gauss upwind;
    div(phid,p) Gauss upwind;
    div(phi,K) Gauss upwind;
    div(phi,(p|rho)) Gauss upwind;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "rho.*" { solver diagonal; }
    "(p|U|e|k|epsilon).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; transonic yes; }
EOF2
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<EOF2
thermoType
{
    type hePsiThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; hf 0; }
    transport { mu 1.8e-05; Pr $2; }
}
EOF2
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; }\n'
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (650 0 0)' \
        'type fixedValue; value uniform (650 0 0);' \
        'type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);' \
        'type supersonicFreestream; pInf 100000; TInf 300; UInf (650 0 0); gamma 1.28418; value uniform (650 0 0);' \
        'type noSlip;'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000' 'type fixedValue; value uniform 100000;' \
        'type waveTransmissive; field p; gamma 1.3; fieldInf 100000; lInf 1; value uniform 100000;' \
        'type zeroGradient;' 'type zeroGradient;'
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' 'type fixedValue; value uniform 300;' \
        'type inletOutlet; inletValue uniform 300; value uniform 300;' 'type zeroGradient;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 1000' 'type fixedValue; value uniform 1000;' \
        'type inletOutlet; inletValue uniform 1000; value uniform 1000;' 'type zeroGradient;' \
        'type kqRWallFunction; value uniform 1000;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 266000' 'type fixedValue; value uniform 266000;' \
        'type inletOutlet; inletValue uniform 266000; value uniform 266000;' 'type zeroGradient;' \
        'type epsilonWallFunction; value uniform 266000;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type calculated; value uniform 0;' \
        'type nutkWallFunction; value uniform 0;'
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' 'type calculated; value uniform 0;' \
        'type compressible::alphatWallFunction; value uniform 0;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.7
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
setUp "$WORK/case" 0.7
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS supersonic prism (fluid, internal energy, kEpsilon)"
else
    echo "FAIL supersonic prism (fluid, internal energy, kEpsilon)"; fail=1
fi

setUp "$WORK/control" 0.707
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see Pr"; fail=1
else
    echo "PASS must-fail control (Pr 0.7 -> 0.707)"
fi
[ "$fail" = 0 ] && echo "== foundation prism validation: PASS" ||
    { echo "== foundation prism validation: FAIL"; exit 1; }
