#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM's wall distance on a moving mesh (v1912 and
# v2412 wallDist):
# - updateInterval N in the distance's fvSchemes dictionary recomputes the
#   distance only in the mesh moves of the time steps whose index is a
#   multiple of N; in between its users keep the old one;
# - wallDist is one object per mesh, created by its first user. The
#   inverseDistance motion diffusivity, built with the mesh, creates it with
#   its own patches and the fvSchemes `patchDist` dictionary (patch type name
#   "patch"), so the turbulence model's distance is the distance to those
#   patches, and `wallDist { updateInterval N; }` is not read at all.
# OpenFOAM 13/14 have neither rule (their diffusivity computes its own
# distance every move).
#
# Case: a 10^3 box whose bottom wall (piston) oscillates, pimpleFoam with
# SpalartAllmaras (it uses the wall distance everywhere), displacementLaplacian
# with `diffusivity inverseDistance (piston)` while the side walls are walls
# too, converged linear solvers, 6 steps. cellDisplacement takes at least
# 200 PCG iterations: its residual, normalised by the piston's large
# source, reads 1e-15 after one iteration while the interior is still 80%
# off, so a solve stopped there depends on the preconditioner's cell order
# (OpenFOAM's too) and the GPU's order failed the gate. Every case has
# wallDist { method meshWave; updateInterval 3; }.
#   shared:     the shared object alone (OpenFOAM recomputes every step);
#   interval:   patchDist { updateInterval 3; } too;
#   turbulence: diffusivity uniform, so the turbulence model creates the
#               object and wallDist's updateInterval 3 applies.
# Fields at every step within 1e-9 of their largest value: OpenFOAM v1912
# (which CI installs) runs live; v2412 results are stored in
# tests/solvers/data/wallDistInterval2412 (17 digits).
# Must-fail control: Vela's run of the `shared` case compared with v1912's
# `interval` results must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/wall_dist_interval_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "wall_dist_interval_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: wall_dist_interval_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/wallDistInterval2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-9
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

CASES="shared interval turbulence"
FIELDS_LIST="U p nut nuTilda cellDisplacement"
TIMES="0.001 0.002 0.003 0.004 0.005 0.006"

# makeCase dir version kind
makeCase() {
    local c=$1 version=$2 kind=$3
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    hdr() {
        printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
    }
    {
        printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
        printf '| =========                 |                                                 |\n'
        printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
        printf '|  \\\\    /   O peration     | Version:  %-38s|\n' "$version"
        printf '\\*---------------------------------------------------------------------------*/\n'
        hdr dictionary controlDict
        cat <<'E'
application pimpleFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.006;
deltaT 0.001;
writeControl timeStep;
writeInterval 1;
purgeWrite 0;
writeFormat ascii;
writePrecision 17;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable false;
adjustTimeStep no;
E
    } > "$c/system/controlDict"
    { hdr dictionary blockMeshDict; cat <<'E'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 1 1));
boundary
(
    lid { type patch; faces ((4 5 6 7)); }
    piston { type wall; faces ((0 3 2 1)); }
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
E
    } > "$c/system/blockMeshDict"
    { hdr dictionary fvSchemes; cat <<E
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,nuTilda) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; updateInterval 3; }
E
    if [ "$kind" = interval ]; then echo 'patchDist { method meshWave; updateInterval 3; }' >> "$c/system/fvSchemes"; fi
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; cat <<'E'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "pcorr.*" { $p; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|nuTilda)Final" { $U; }
    cellDisplacement { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; minIter 200; maxIter 5000; }
    cellDisplacementFinal { $cellDisplacement; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
E
    } > "$c/system/fvSolution"
    { hdr dictionary dynamicMeshDict; cat <<'E'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
motionSolver displacementLaplacian;
displacementLaplacianCoeffs { diffusivity inverseDistance (piston); }
E
    } > "$c/constant/dynamicMeshDict"
    if [ "$kind" = turbulence ]; then sed -i 's/inverseDistance (piston)/uniform/' "$c/constant/dynamicMeshDict"; fi
    { hdr dictionary transportProperties; echo 'transportModel Newtonian;'; echo 'nu 1e-4;'; } \
        > "$c/constant/transportProperties"
    { hdr dictionary turbulenceProperties; cat <<'E'
simulationType RAS;
RAS { RASModel SpalartAllmaras; turbulence on; printCoeffs off; }
E
    } > "$c/constant/turbulenceProperties"
    { hdr pointVectorField pointDisplacement; cat <<'E'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    piston { type oscillatingDisplacement; amplitude (0 0 0.05); omega 50; value uniform (0 0 0); }
    lid { type fixedValue; value uniform (0 0 0); }
    walls { type slip; }
}
E
    } > "$c/0/pointDisplacement"
    { hdr volVectorField U; cat <<'E'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type pressureInletOutletVelocity; value uniform (0 0 0); }
    piston { type movingWallVelocity; value uniform (0 0 0); }
    walls { type noSlip; }
}
E
    } > "$c/0/U"
    { hdr volScalarField p; cat <<'E'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    lid { type fixedValue; value uniform 0; }
    piston { type zeroGradient; }
    walls { type zeroGradient; }
}
E
    } > "$c/0/p"
    { hdr volScalarField nuTilda; cat <<'E'
dimensions [0 2 -1 0 0 0 0];
internalField uniform 4e-4;
boundaryField
{
    lid { type inletOutlet; inletValue uniform 4e-4; value uniform 4e-4; }
    piston { type fixedValue; value uniform 0; }
    walls { type fixedValue; value uniform 0; }
}
E
    } > "$c/0/nuTilda"
    { hdr volScalarField nut; cat <<'E'
dimensions [0 2 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{
    lid { type calculated; value uniform 0; }
    piston { type fixedValue; value uniform 0; }
    walls { type fixedValue; value uniform 0; }
}
E
    } > "$c/0/nut"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    for k in $CASES; do
        makeCase "$WORK/ref-$k" v2412 "$k"
        (cd "$WORK/ref-$k" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref-$k/log.pimpleFoam"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$k/$t"
            for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref-$k/$t/$f" > "$REF/$k/$t/$f.gz"; done
        done
    done
    echo "reference written to $REF"
    exit 0
fi

# compare dir refdir: every time and field within TOL.
compare() {
    local ok=0 t
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$1/$t" "$2/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    return $ok
}

status=0
command -v pimpleFoam >/dev/null || { echo "OpenFOAM v1912 is not sourced (pimpleFoam not found)"; exit 1; }
for k in $CASES; do
    # v1912: OpenFOAM live.
    makeCase "$WORK/of-$k" v1912 "$k"
    (cd "$WORK/of-$k" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/of-$k/log.pimpleFoam"; exit 1; }
    makeCase "$WORK/v1912-$k" v1912 "$k"
    (cd "$WORK/v1912-$k" && "$BUILD/vela" -case . > log.vela 2>&1) || { tail -30 "$WORK/v1912-$k/log.vela"; exit 1; }
    echo "== $k, v1912 banner, against OpenFOAM v1912"
    compare "$WORK/v1912-$k" "$WORK/of-$k" || { echo "FAIL: $k v1912"; status=1; }
    # v2412: stored results.
    makeCase "$WORK/v2412-$k" v2412 "$k"
    (cd "$WORK/v2412-$k" && "$BUILD/vela" -case . > log.vela 2>&1) || { tail -30 "$WORK/v2412-$k/log.vela"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$WORK/ref-$k/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$k/$t/$f.gz" > "$WORK/ref-$k/$t/$f"; done
    done
    echo "== $k, v2412 banner, against OpenFOAM v2412"
    compare "$WORK/v2412-$k" "$WORK/ref-$k" || { echo "FAIL: $k v2412"; status=1; }
done
echo "== must-fail control: the shared case against OpenFOAM v1912's interval case"
if compare "$WORK/v1912-shared" "$WORK/of-interval" > "$WORK/control.log" 2>&1; then
    echo "FAIL: the must-fail control passed"
    status=1
fi
[ $status = 0 ] || exit 1
echo "PASS: wallDistInterval (and its must-fail control failed as it should)"
