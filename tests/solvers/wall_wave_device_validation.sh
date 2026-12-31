#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Identity gate of the device wall-distance wave (src/models/
# wall_distance_device.cpp, include/vela/mesh/ordered_wave.hpp): on meshes
# without coupled patches meshWave runs on the device in GPU builds (on the
# CPU backend with VELA_WAVE_DEVICE=1), with the host wave's result bit for
# bit. Each case runs twice, with VELA_WAVE_HOST=1 and with the device
# wave, and every written file must be byte-identical.
#
# Case: an N^3 box (N=16) whose bottom wall (piston) oscillates, pimpleFoam,
# displacementLaplacian with `diffusivity inverseDistance (piston walls)`
# (two wall patches: ties between equally near wall points are settled by
# the visiting order), 6 steps, ascii 17 digits:
#   ras: SpalartAllmaras (the motion's shared distance, no normals);
#   les: Smagorinsky with the vanDriest delta (the y+ wave with wall data and
#        a cut-off, every step);
# each with the v1912 and v2412 banners (v2412: combined wall patches).
# The device runs must report that the device wave ran (VELA_WAVE_STATS).
# Must-fail control: the ras case with `diffusivity inverseDistance
# (piston)` against the device run must differ.
#
# Usage: tests/solvers/wall_wave_device_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "wall_wave_device_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: wall_wave_device_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
N=${N:-16}
TIMES="0.001 0.002 0.003 0.004 0.005 0.006"

# makeCase dir version kind (ras | les)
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
    { hdr dictionary blockMeshDict; cat <<E
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) ($N $N $N) simpleGrading (1 1 1));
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
wallDist { method meshWave; }
E
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; cat <<'E'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "pcorr.*" { $p; }
    "(U|nuTilda)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|nuTilda)Final" { $U; }
    cellDisplacement { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    cellDisplacementFinal { $cellDisplacement; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
E
    } > "$c/system/fvSolution"
    { hdr dictionary dynamicMeshDict; cat <<'E'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
motionSolver displacementLaplacian;
displacementLaplacianCoeffs { diffusivity inverseDistance (piston walls); }
E
    } > "$c/constant/dynamicMeshDict"
    { hdr dictionary transportProperties; echo 'transportModel Newtonian;'; echo 'nu 1e-4;'; } \
        > "$c/constant/transportProperties"
    if [ "$kind" = ras ]; then
        { hdr dictionary turbulenceProperties; cat <<'E'
simulationType RAS;
RAS { RASModel SpalartAllmaras; turbulence on; printCoeffs off; }
E
        } > "$c/constant/turbulenceProperties"
    else
        # vanDriest: the y+ wave (wall data and a cut-off) every step.
        { hdr dictionary turbulenceProperties; cat <<'E'
simulationType LES;
LES
{
    LESModel Smagorinsky;
    turbulence on;
    printCoeffs off;
    delta vanDriest;
    vanDriestCoeffs { delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } Aplus 26; Cdelta 0.158; }
    cubeRootVolCoeffs { deltaCoeff 1; }
}
E
        } > "$c/constant/turbulenceProperties"
        sed -i 's/div(phi,nuTilda) Gauss upwind;/div(phi,k) Gauss upwind;/' "$c/system/fvSchemes"
    fi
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


# run dir mode (host | device)
run() {
    local c=$1 mode=$2
    if [ "$mode" = host ]; then
        (cd "$c" && VELA_WAVE_HOST=1 "$BUILD/vela" -case . > log.vela 2>&1) || { tail -30 "$c/log.vela"; exit 1; }
    else
        (cd "$c" && VELA_WAVE_DEVICE=1 VELA_WAVE_STATS=1 "$BUILD/vela" -case . > log.vela 2> log.wave) ||
            { tail -30 "$c/log.vela" "$c/log.wave"; exit 1; }
        grep -q '^wave: ' "$c/log.wave" || { echo "FAIL: $c: the device wave did not run"; exit 1; }
    fi
}

# runTime dir: the last ExecutionTime of the case's log.
runTime() { awk '/^ExecutionTime/{t = $3} END {print t}' "$1/log.vela"; }

# same a b: every written field file of every time identical.
same() {
    local ok=0 t f
    for t in $TIMES; do
        for f in "$1/$t"/*; do
            [ -f "$f" ] || continue
            cmp -s "$f" "$2/$t/$(basename "$f")" || { echo "  $t/$(basename "$f") differs"; ok=1; }
        done
    done
    return $ok
}

status=0
for kind in ras les; do
    for v in v1912 v2412; do
        makeCase "$WORK/$kind-$v-host" "$v" "$kind"
        run "$WORK/$kind-$v-host" host
        makeCase "$WORK/$kind-$v-device" "$v" "$kind"
        run "$WORK/$kind-$v-device" device
        echo "== $kind, $v banner: device wave against host wave ($(grep -c '^wave: ' "$WORK/$kind-$v-device/log.wave") device waves)"
        # Timings (run time of the whole case; device wave time from its own log).
        echo "   run time: host wave $(runTime "$WORK/$kind-$v-host") s, device wave $(runTime "$WORK/$kind-$v-device") s;" \
            "device waves $(awk '/^wave: /{for (i = 1; i <= NF; ++i) if ($i == "wave" && $(i+1) ~ /^[0-9.]+$/) s += $(i+1)} END {printf "%.3f", s}' \
                "$WORK/$kind-$v-device/log.wave") s"
        same "$WORK/$kind-$v-device" "$WORK/$kind-$v-host" || { echo "FAIL: $kind $v"; status=1; }
    done
done
echo "== must-fail control: one listed patch against the device run"
makeCase "$WORK/control" v1912 ras
sed -i 's/inverseDistance (piston walls)/inverseDistance (piston)/' "$WORK/control/constant/dynamicMeshDict"
run "$WORK/control" host
if same "$WORK/control" "$WORK/ras-v1912-device" > "$WORK/control.log" 2>&1; then
    echo "FAIL: the must-fail control passed"
    status=1
fi
[ $status = 0 ] || exit 1
echo "PASS: wallWaveDevice (and its must-fail control failed as it should)"
