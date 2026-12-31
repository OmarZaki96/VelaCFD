#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for interIsoFoam: VelaCFD (`vela`) against a real
# OpenFOAM v1912 interIsoFoam (isoAdvector phase-fraction advection).
#   damBreak             the tutorial (blockMesh, setFields, snapTol 1e-12,
#                        clipping), its adjustable time step to 0.15 s
#   damBreakSubCycles    3 alpha sub-cycles, to 0.1 s
#   damBreakOuter        2 outer correctors with the momentum predictor
#                        (alpha re-advected with the mean flow), to 0.05 s
#   damBreakNoClip       no snapping or clipping, isoFaceTol and surfCellTol
#                        1e-8, to 0.1 s
#   damBreakRAS          kEpsilon (k, epsilon, nut and wall functions of the
#                        interFoam RAS damBreak tutorial, upwind k/epsilon),
#                        to 0.05 s
#   damBreakRestart      damBreak restarted from OpenFOAM's own 0.05 s, to
#                        0.1 s
#   discInConstantFlow   the frozen-flow tutorial (setAlphaField disc in a
#                        uniform oblique flow), to 4 s
#   skewedSphere         a 3-D box with its interior points moved at random
#                        (non-planar faces, skewed cells), a setAlphaField
#                        sphere in a frozen uniform flow, 4 steps
#   damBreakGradAlpha    gradAlphaNormal (interface normals from grad(alpha)),
#                        to 0.1 s
#   skewedSphereGradAlpha  skewedSphere with gradAlphaNormal, 3 steps
#   discInConstantFlowCyclicBCs  the frozen-flow tutorial with cyclic
#                        patches, to 10 s
#   discCyclicGradAlpha  the same with gradAlphaNormal and the disc at a
#                        corner, to 1 s (tolerance 1e-7)
#   discInReversedVortexFlow  the setFlow vortex2D tutorial (refined mesh,
#                        cosine-scaled reversing vortex), to 1 s
#   notchedDiscInSolidBodyRotation  setFlow rotation, the flow reversed at
#                        0.1 s, to 0.2 s
#   sphereInReversedVortexFlow  setFlow vortex3D on 24^3 cells, to 0.1 s
#   sphereInReversedVortexFlowPar  the same decomposed into 4 processors
#                        (OpenFOAM's own alpha moves 1e-4 by 0.25 s when the
#                        flow scale changes by one ULP)
#   iobasin              the inlet/outlet basin tutorial (flowRateInletVelocity,
#                        flowRateOutletVelocity, rhoPhi flux function
#                        objects) at half resolution, to 0.2 s
#   sloshingTank2D       the moving-mesh tutorial (solidBody SDA), to 0.5 s
#   damBreakSqueezed     the damBreak tank with its right wall moving in
#                        (displacementLaplacian, correctPhi, 3 sub-cycles),
#                        to 0.05 s (tolerance 1e-7, see below)
#   damBreakWithObstacle the adaptive-refinement tutorial (serial), 25 steps
#   standingWave         the tutorial (blockMesh, two refineMesh passes,
#                        setAlphaField), Crank-Nicolson 0.5 momentum, its
#                        adjustable time step to 0.3 s
# The damBreak cases stop before the water hits the right wall: the splash
# that follows amplifies round-off in OpenFOAM itself (a 1e-14 change of the
# pressure tolerance moves alpha by 5e-11 at 0.18 s and more after). The
# isoAdvector is discontinuous in alpha (the isovalue bracketing jumps
# between cell points), so on the skewed 3-D mesh one ULP of U moves single
# cells of OpenFOAM's own alpha by 1e-5 after 5 steps; that case stops at 4.
# The pressure solvers use the diagonal preconditioner and every linear
# solver is converged to round-off. U, p_rgh, p, phi and alpha.water (and k,
# epsilon, nut) are compared to 1e-9 of their largest reference values.
# VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with rho of water raised by
# 0.1% (frozen-flow cases: the velocity raised by 0.1%; setFlow cases: the
# flow's amplitude or angular velocity) in the VelaCFD copy,
# and must FAIL. A determinism gate runs damBreak to 0.05 s twice with binary
# output and requires identical bytes; its control changes rho of water by
# one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/inter_iso_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_iso_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=interIsoFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
PERTURB="$HERE/../solvers/perturb_points.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/damBreak" ]; then TUT=$d/multiphase; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
RASTUT=$TUT/interFoam/RAS/damBreak/damBreak
[ -d "$RASTUT" ] || RASTUT=$TUT/interFoam/RAS/damBreak
echo "== OpenFOAM: $(command -v $APP), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }

# tutorialCase name dst: a tutorial's start (0.orig, blockMesh).
tutorialCase() {
    rm -rf "$2"
    cp -r "$TUT/$APP/$1" "$2"
    chmod -R u+w "$2"
    (
        cd "$2" && gunzip -f -r . 2>/dev/null
        rm -rf 0 && cp -r 0.orig 0
        fd -entry writeCompression -set off system/controlDict
        fd -entry writePrecision -set 17 system/controlDict
        fd -entry writeFormat -set ascii system/controlDict
        fd -entry functions -remove system/controlDict
        of blockMesh > log.blockMesh 2>&1
    ) || { echo "$1: blockMesh failed"; tail "$2"/log.*; exit 1; }
}
converged() {  # case: linear solvers converged to round-off
    local pcg='solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000;'
    local bicg='solver PBiCGStab; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 1000;'
    fd -entry 'solvers/"pcorr.*"' -set "{ $pcg }" "$1/system/fvSolution"
    fd -entry solvers/p_rgh -remove "$1/system/fvSolution"
    fd -entry solvers/p_rghFinal -remove "$1/system/fvSolution"
    fd -entry solvers/U -remove "$1/system/fvSolution"
    fd -entry 'solvers/"p_rgh.*"' -set "{ $pcg }" "$1/system/fvSolution"
    fd -entry 'solvers/"(U|k|epsilon).*"' -set "{ $bicg }" "$1/system/fvSolution"
}

# The damBreak start (blockMesh, setFields), made once.
BASE="$WORK/base"
tutorialCase damBreak "$BASE"
(
    cd "$BASE" && of setFields > log.setFields 2>&1
    # setRefCell reads no reference with the fixed-level atmosphere.
    fd -entry PIMPLE/pRefCell -remove system/fvSolution
    fd -entry PIMPLE/pRefValue -remove system/fvSolution
) || { echo "damBreak set-up failed"; tail "$BASE"/log.*; exit 1; }
converged "$BASE"
rm -f "$BASE"/log.*

# damBreakCase dst endTime: the tutorial written at endTime.
damBreakCase() {
    rm -rf "$1"
    cp -r "$BASE" "$1"
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry writeInterval -set "$2" "$1/system/controlDict"
}
iso() { echo "solvers/\"alpha.water.*\"/$1"; }

declare -A tol tolGpu aliased par
cases=()

c="$WORK/damBreak"
damBreakCase "$c" 0.15
cases+=("damBreak 0.15 laminar rho")

c="$WORK/damBreakSubCycles"
damBreakCase "$c" 0.1
fd -entry "$(iso nAlphaSubCycles)" -set 3 "$c/system/fvSolution"
cases+=("damBreakSubCycles 0.1 laminar rho")

c="$WORK/damBreakOuter"
damBreakCase "$c" 0.05
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
cases+=("damBreakOuter 0.05 laminar rho")

c="$WORK/damBreakNoClip"
damBreakCase "$c" 0.1
fd -entry "$(iso clip)" -set false "$c/system/fvSolution"
fd -entry "$(iso snapTol)" -set 0 "$c/system/fvSolution"
fd -entry "$(iso isoFaceTol)" -set 1e-8 "$c/system/fvSolution"
fd -entry "$(iso surfCellTol)" -set 1e-8 "$c/system/fvSolution"
cases+=("damBreakNoClip 0.1 laminar rho")

c="$WORK/damBreakRAS"
damBreakCase "$c" 0.05
for f in k epsilon nut; do
    if [ -f "$RASTUT/0/$f.gz" ]; then zcat "$RASTUT/0/$f.gz" > "$c/0/$f"; else cp "$RASTUT/0/$f" "$c/0/$f"; fi
done
if [ -f "$RASTUT/constant/turbulenceProperties.gz" ]; then
    zcat "$RASTUT/constant/turbulenceProperties.gz" > "$c/constant/turbulenceProperties"
else
    cp "$RASTUT/constant/turbulenceProperties" "$c/constant/turbulenceProperties"
fi
chmod u+w "$c"/0/* "$c/constant/turbulenceProperties"
fd -entry 'divSchemes/div(phi,k)' -set 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -set 'Gauss upwind' "$c/system/fvSchemes"
cases+=("damBreakRAS 0.05 RAS rho")

# The restart starts from OpenFOAM's own 0.05 s (alpha.water, U, p_rgh, phi).
c="$WORK/damBreakRestart"
damBreakCase "$c" 0.05
(cd "$c" && of $APP > log.prep 2>&1) || { echo "restart preparation failed"; tail "$c/log.prep"; exit 1; }
rm -f "$c/log.prep"
fd -entry endTime -set 0.1 "$c/system/controlDict"
cases+=("damBreakRestart 0.1 laminar rho")

# gradAlphaNormal: interface normals from grad(alpha) (normalised, smoothed
# through the points) instead of the point-interpolated alpha.
c="$WORK/damBreakGradAlpha"
damBreakCase "$c" 0.1
fd -entry "$(iso gradAlphaNormal)" -set yes "$c/system/fvSolution"
cases+=("damBreakGradAlpha 0.1 laminar rho")

c="$WORK/discInConstantFlow"
tutorialCase discInConstantFlow "$c"
(cd "$c" && of setAlphaField > log.setAlphaField 2>&1) || { echo "disc set-up failed"; exit 1; }
rm -f "$c"/log.*
fd -entry endTime -set 4 "$c/system/controlDict"
fd -entry writeInterval -set 4 "$c/system/controlDict"
cases+=("discInConstantFlow 4 frozen U:(1.001_0_0.5)")

c="$WORK/skewedSphere"
tutorialCase sphereInReversedVortexFlow "$c"
(
    cd "$c"
    sed -i 's/^nx .*;/nx 20;/; s/^ny .*;/ny 20;/; s/^nz .*;/nz 20;/' system/blockMeshDict
    of blockMesh > log.blockMesh 2>&1
    python3 "$PERTURB" . 0.01
    of setAlphaField > log.setAlphaField 2>&1
    fd -entry PIMPLE/pRefCell -remove system/fvSolution
    fd -entry PIMPLE/pRefValue -remove system/fvSolution
    fd -entry internalField -set "uniform (0.6 0.4 0.3)" 0/U
    fd -entry boundaryField/sides -set "{ type fixedValue; value uniform (0.6 0.4 0.3); }" 0/U
    fd -entry endTime -set 0.01 system/controlDict
    fd -entry writeInterval -set 0.01 system/controlDict
    rm -f log.*
) || { echo "skewedSphere set-up failed"; exit 1; }
cases+=("skewedSphere 0.01 frozen U:(0.6006_0.4004_0.3003)")
# The same with gradAlphaNormal, 3 steps: a one-ULP change of U moves
# OpenFOAM's own alpha by 2e-4 at the fourth step.
cp -r "$c" "$WORK/skewedSphereGradAlpha"
c="$WORK/skewedSphereGradAlpha"
fd -entry 'solvers/"alpha.*"/gradAlphaNormal' -set yes "$c/system/fvSolution"
fd -entry endTime -set 0.0075 "$c/system/controlDict"
fd -entry writeInterval -set 0.0075 "$c/system/controlDict"
cases+=("skewedSphereGradAlpha 0.0075 frozen U:(0.6006_0.4004_0.3003)")
# GPU builds compare this case at 1e-6: scaling the mesh points by
# 1+1e-13 moves OpenFOAM v1912's own alpha by 2.5e-3 at 0.0075 s, and an
# RTX 4090 run (2026-12-30) was 4.5e-7 off. CPU builds keep 1e-9.
tolGpu[skewedSphereGradAlpha]=1e-6

# discInConstantFlowCyclicBCs: the tutorial (a disc carried by a uniform
# frozen flow through a box with two pairs of cyclic patches) to 10 s; the
# disc crosses both pairs. OpenFOAM's isoAdvector does not exchange the
# isoface fluxes across cyclics (only across processor patches): each side
# takes its own outflow flux, the inflow side the upwind value; the point
# values add both sides of the cyclic.
c="$WORK/discInConstantFlowCyclicBCs"
tutorialCase discInConstantFlowCyclicBCs "$c"
(
    cd "$c"
    of setAlphaField > log.setAlphaField 2>&1
    fd -entry endTime -set 10 system/controlDict
    fd -entry writeInterval -set 10 system/controlDict
    # Frozen flow: OpenFOAM reads neither p_rgh's solver nor these.
    for k in nAlphaCorr MULESCorr nLimiterIter solver smoother tolerance relTol; do
        fd -entry "$(iso $k)" -remove system/fvSolution
    done
    fd -entry solvers/p_rgh -remove system/fvSolution
    rm -f log.*
) || { echo "discInConstantFlowCyclicBCs set-up failed"; exit 1; }
cases+=("discInConstantFlowCyclicBCs 10 frozen U:(-0.2002_0_-0.05005)")
# With gradAlphaNormal the disc starts at the corner (0.2, 0.2) so that it
# crosses both cyclic pairs within 1 s: OpenFOAM is round-off sensitive
# there (a one-ULP change of U moves its own alpha by 8e-9 at 1 s and by
# 4e-3 at 1.2 s in the tutorial), so the tolerance is 1e-7.
c="$WORK/discCyclicGradAlpha"
tutorialCase discInConstantFlowCyclicBCs "$c"
(
    cd "$c"
    fd -entry origin -set "(0.2 0 0.2)" system/setAlphaFieldDict
    of setAlphaField > log.setAlphaField 2>&1
    fd -entry endTime -set 1 system/controlDict
    fd -entry writeInterval -set 1 system/controlDict
    for k in nAlphaCorr MULESCorr nLimiterIter solver smoother tolerance relTol; do
        fd -entry "$(iso $k)" -remove system/fvSolution
    done
    fd -entry solvers/p_rgh -remove system/fvSolution
    fd -entry "$(iso gradAlphaNormal)" -set yes system/fvSolution
    rm -f log.*
) || { echo "discCyclicGradAlpha set-up failed"; exit 1; }
cases+=("discCyclicGradAlpha 1 frozen U:(-0.2002_0_-0.05005)")
tol[discCyclicGradAlpha]=1e-7

# setFlowCase name dst endTime [n]: a setFlow tutorial (U and phi set by
# the setFlow function object every step) on its own mesh (n cells per
# direction when given), with setAlphaField.
setFlowCase() {
    rm -rf "$2"
    cp -r "$TUT/$APP/$1" "$2"
    chmod -R u+w "$2"
    (
        cd "$2" && rm -rf 0 && cp -r 0.orig 0
        # sed, not foamDictionary: that rewrites every number with 6 digits
        # (setFlow's omega).
        sed -i "s/^\(writePrecision *\).*;/\117;/; s/^\(writeFormat *\).*;/\1ascii;/" system/controlDict
        sed -i "s/^\(endTime *\).*;/\1$3;/; s/^\(writeInterval *\).*;/\1$3;/" system/controlDict
        [ -n "${4:-}" ] && sed -i "s/^n\\([xyz]\\) .*;/n\\1 $4;/" system/blockMeshDict
        of blockMesh > log.blockMesh 2>&1
        if [ -f system/topoSetDict2 ]; then
            of topoSet > log.topoSet1 2>&1 && of refineMesh -overwrite > log.refineMesh1 2>&1 &&
                of topoSet -dict system/topoSetDict2 > log.topoSet2 2>&1 &&
                of refineMesh -overwrite > log.refineMesh2 2>&1
        fi
        of setAlphaField > log.setAlphaField 2>&1
        # Left-overs that OpenFOAM does not read either (-strict).
        fd -entry DT -remove constant/transportProperties
        fd -entry phase1 -remove constant/transportProperties
        fd -entry phase2 -remove constant/transportProperties
        rm -f log.*
    ) || { echo "$1: set-up failed"; tail "$2"/log.*; exit 1; }
}
# setFlow vortex2D (the tutorial: a disc in a reversing vortex, refined
# mesh, cosine-scaled flow), to 1 s.
c="$WORK/discInReversedVortexFlow"
setFlowCase discInReversedVortexFlow "$c" 1
cases+=("discInReversedVortexFlow 1 setFlow s/amplitude       1;/amplitude       1.001;/")
# setFlow rotation (the tutorial's slotted disc in solid-body rotation)
# with the flow reversed after 0.1 s, to 0.2 s.
c="$WORK/notchedDiscInSolidBodyRotation"
setFlowCase notchedDiscInSolidBodyRotation "$c" 0.2
sed -i "s/^\( *reverseTime *\)1;/\10.1;/" "$c/system/controlDict"
cases+=("notchedDiscInSolidBodyRotation 0.2 setFlow s/6.28318530718;/6.28946849249;/")
# setFlow vortex3D (the tutorial's sphere in a reversing 3-D deformation
# flow) on 24^3 cells, to 0.1 s: OpenFOAM's own alpha moves 1e-4 by 0.25 s
# when the flow scale changes by one ULP.
c="$WORK/sphereInReversedVortexFlow"
setFlowCase sphereInReversedVortexFlow "$c" 0.1 24
# p_rgh has a fixed level here: no reference cell is read.
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
cases+=("sphereInReversedVortexFlow 0.1 setFlow s/amplitude       1;/amplitude       1.001;/")
# The same decomposed into 4 (simple 2 2 1), both codes run with -parallel
# and reconstructPar: setFlow on the processor patches (U from the
# neighbour cells, phi from the raw face centres as other boundary faces).
cp -r "$c" "$WORK/sphereInReversedVortexFlowPar"
fd -entry numberOfSubdomains -set 4 "$WORK/sphereInReversedVortexFlowPar/system/decomposeParDict"
fd -entry coeffs/n -set "(2 2 1)" "$WORK/sphereInReversedVortexFlowPar/system/decomposeParDict"
cases+=("sphereInReversedVortexFlowPar 0.1 setFlow s/amplitude       1;/amplitude       1.001;/")
par[sphereInReversedVortexFlowPar]=1

# iobasin: the tutorial (a basin between an inlet duct with
# flowRateInletVelocity and an outlet duct with flowRateOutletVelocity, the
# flux function objects on rhoPhi) on half its resolution (20^3 basin,
# 6^3 ducts), to 0.2 s. The step that ends at 0.218 s is a knife-edge in
# OpenFOAM itself (a 1e-12 pressure tolerance moves its alpha by 7e-7).
c="$WORK/iobasin"
rm -rf "$c"
cp -r "$TUT/$APP/iobasin" "$c"
chmod -R u+w "$c"
(
    cd "$c" && rm -rf 0 && cp -r 0.orig 0
    sed -i 's/(40 40 40)/(20 20 20)/; s/(12 12 12)/(6 6 6)/g' system/blockMeshDict
    sed -i "s/^\(writePrecision *\).*;/\117;/; s/^\(writeFormat *\).*;/\1ascii;/" system/controlDict
    sed -i "s/^\(endTime *\).*;/\10.2;/; s/^\(writeInterval *\).*;/\10.2;/" system/controlDict
    of blockMesh > log.blockMesh 2>&1 && of createPatch -overwrite > log.createPatch 2>&1 &&
        of setFields > log.setFields 2>&1
    # The fixed-level atmosphere: no reference cell is read.
    fd -entry PIMPLE/pRefCell -remove system/fvSolution
    fd -entry PIMPLE/pRefValue -remove system/fvSolution
    rm -f log.*
) || { echo "iobasin set-up failed"; exit 1; }
converged "$c"
cases+=("iobasin 0.2 laminar rho")

# Moving meshes. sloshingTank2D: the tutorial (m4 blockMesh, solidBody SDA
# roll/heave/sway, 3 alpha sub-cycles, correctPhi off) to 0.5 s. The tilted
# cells make the Debian v1912 build's fvc::reconstruct defect act (in even
# cells here; see tests/multiphase/openfoam_validation.sh), so Vela repeats
# it.
c="$WORK/sloshingTank2D"
rm -rf "$c"
cp -r "$TUT/$APP/sloshingTank2D" "$c"
chmod -R u+w "$c"
(
    cd "$c" && gunzip -f -r . 2>/dev/null
    m4 system/blockMeshDict.m4 > system/blockMeshDict
    of blockMesh > log.blockMesh 2>&1
    gunzip -f -r constant 2>/dev/null
    cp 0/alpha.water.orig 0/alpha.water
    of setFields > log.setFields 2>&1
    sed -i '/^functions/,$d' system/controlDict
    fd -entry writeCompression -set off system/controlDict
    fd -entry writePrecision -set 17 system/controlDict
    fd -entry endTime -set 0.5 system/controlDict
    fd -entry writeInterval -set 0.5 system/controlDict
    # interIsoFoam reads no nAlphaCorr.
    fd -entry solvers/alpha.water/nAlphaCorr -remove system/fvSolution
    rm -f log.*
) || { echo "sloshingTank2D set-up failed"; exit 1; }
converged "$c"
cases+=("sloshingTank2D 0.5 laminar rho")
aliased[sloshingTank2D]=even

# damBreakSqueezed: the damBreak tank (32 x 32, no obstacle) whose right
# wall moves in at 0.2 m/s (displacementLaplacian, movingWallVelocity
# walls, slip top and bottom points), correctPhi on, 3 alpha sub-cycles: the
# cells deform, so alpha is scaled by Vsc0/Vsc of each sub-cycle. In the
# first step the flux through the atmosphere is round-off (U = 0, the top
# faces slide), so pressureInletOutletVelocity's inflow switch at the top
# left corner face follows the round-off (as in interFoam's
# damBreakStretched): U and phi agree to ~1e-8, compared to 1e-7.
c="$WORK/damBreakSqueezed"
damBreakCase "$c" 0.05
(
    cd "$c"
    cat > system/blockMeshDict <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.146;
vertices ((0 0 -0.05)(4 0 -0.05)(4 4 -0.05)(0 4 -0.05)(0 0 0.05)(4 0 0.05)(4 4 0.05)(0 4 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (32 32 1) simpleGrading (1 1 1));
boundary (
 leftWall { type wall; faces ((0 4 7 3)); }
 rightWall { type wall; faces ((2 6 5 1)); }
 lowerWall { type wall; faces ((1 5 4 0)); }
 atmosphere { type patch; faces ((3 7 6 2)); }
 defaultFaces { type empty; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF2
    rm -rf constant/polyMesh 0
    cp -r 0.orig 0
    of blockMesh > log.blockMesh 2>&1
    of setFields > log.setFields 2>&1
    sed -i 's/type *noSlip;/type movingWallVelocity; value uniform (0 0 0);/' 0/U
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }' \
        'dynamicFvMesh dynamicMotionSolverFvMesh;' 'motionSolverLibs (fvMotionSolvers);' \
        'motionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity uniform; }' \
        > constant/dynamicMeshDict
    cat > 0/pointDisplacement <<'EOF2'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    leftWall { type fixedValue; value uniform (0 0 0); }
    rightWall { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (-0.2 0 0))); }
    lowerWall { type slip; }
    atmosphere { type slip; }
    defaultFaces { type empty; }
}
EOF2
    fd -entry 'solvers/"cellDisplacement.*"' -set '{ solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000; }' system/fvSolution
    fd -entry "$(iso nAlphaSubCycles)" -set 3 system/fvSolution
    rm -f log.*
) || { echo "damBreakSqueezed set-up failed"; exit 1; }
cases+=("damBreakSqueezed 0.05 laminar rho")
tol[damBreakSqueezed]=1e-7

# damBreakWithObstacle: the adaptive-refinement tutorial (3-D, obstacle cut
# out by topoSet + subsetMesh, dynamicRefineFvMesh on alpha.water every
# step, up to 2 levels; correctPhi), serially, with a fixed deltaT 0.001 to
# 0.025 s (the mesh is refined from 4032 to 17080 cells in the first two
# steps). Later the water hits the obstacle and OpenFOAM's own results jump
# by 1e-6 when its time steps change by round-off.
c="$WORK/damBreakWithObstacle"
tutorialCase damBreakWithObstacle "$c"
(
    cd "$c"
    of topoSet > log.topoSet 2>&1
    of subsetMesh -overwrite c0 -patch walls > log.subsetMesh 2>&1
    of setFields > log.setFields 2>&1
    fd -entry startFrom -set startTime system/controlDict
    fd -entry adjustTimeStep -set no system/controlDict
    fd -entry deltaT -set 0.001 system/controlDict
    fd -entry endTime -set 0.025 system/controlDict
    fd -entry writeInterval -set 0.025 system/controlDict
    fd -entry PIMPLE/pRefPoint -remove system/fvSolution
    fd -entry PIMPLE/pRefValue -remove system/fvSolution
    fd -entry "$(iso nAlphaCorr)" -remove system/fvSolution
    rm -f log.*
) || { echo "damBreakWithObstacle set-up failed"; exit 1; }
converged "$c"
cases+=("damBreakWithObstacle 0.025 laminar rho")

# standingWave: the tutorial with its CrankNicolson 0.5 ddt scheme.
c="$WORK/standingWave"
tutorialCase standingWave "$c"
(
    cd "$c" && of topoSet -dict system/topoSetDict1 > log.topoSet1 2>&1 &&
        of refineMesh -dict system/refineMeshDict1 -overwrite > log.refineMesh1 2>&1 &&
        of topoSet -dict system/topoSetDict2 > log.topoSet2 2>&1 &&
        of refineMesh -dict system/refineMeshDict2 -overwrite > log.refineMesh2 2>&1 &&
        of setAlphaField > log.setAlphaField 2>&1
    grep -q "CrankNicolson 0.5" system/fvSchemes
    fd -entry endTime -set 0.3 system/controlDict
    rm -f log.*
) || { echo "standingWave set-up failed"; tail "$c"/log.*; exit 1; }
converged "$c"
cases+=("standingWave 0.3 laminar rho")
# The codes agree to 9e-10 in U at 0.3 s (the slosh grows round-off).
tol[standingWave]=1e-8

# The weirOverflow tutorial (kEpsilon, pressureInletOutletVelocity
# atmosphere, cells of very different sizes): 5 fixed steps of 1e-3 s from
# its setFields start. v1912's Debian build writes the symmTensor & vector
# product into the vector in odd cells (the aliasing defect, see
# tests/solvers/potential_check.py); without the emulation U differs by 2e-3
# in alternate air cells from step 1, with it the codes agree to 2e-12.
c="$WORK/weirOverflow"
rm -rf "${c:?}"
cp -r "$TUT/$APP/weirOverflow" "$c"
chmod -R u+w "$c"
(
    cd "$c" && rm -rf 0 && cp -r 0.orig 0 && of blockMesh > log.blockMesh 2>&1 &&
        cp 0/alpha.water.orig 0/alpha.water && of setFields > log.setFields 2>&1 && rm -f log.*
) || { echo "weirOverflow set-up failed"; exit 1; }
converged "$c"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry endTime -set 0.005 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
cases+=("weirOverflow 0.005 RAS rho")
aliased[weirOverflow]=1

# --- run and compare -----------------------------------------------------------
t=1e-9
fail=0
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
vela() {  # case-dir log-file
    local n
    n=$(basename "${1%_vela*}")
    if [ -n "${par[$n]:-}" ]; then
        (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            $MPIRUN -np 4 "$BUILD/vela" -strict -parallel > "$2" 2>&1 &&
            "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1)
        return
    fi
    VELA_EMULATE_V1912_ALIASING=${aliased[$n]:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd kind control <<<"$entry"
    t=${tol[$name]:-1e-9}
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    fields="U p_rgh p phi alpha.water"
    [ "$kind" = RAS ] && fields="$fields k epsilon nut"
    [ "$kind" = frozen ] && fields="phi alpha.water"
    [ "$kind" = setFlow ] && fields="U phi alpha.water"
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    if [ -n "${par[$name]:-}" ]; then
        (cd "$c" && of decomposePar > log.decomposePar 2>&1 &&
            LD_PRELOAD="$PRELOAD" $MPIRUN -np 4 -x LD_PRELOAD $APP -parallel > log.$APP 2>&1 &&
            of reconstructPar > log.reconstructPar 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    else
        (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    fi
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    grep -q "(cuda backend)" "$v/log.vela" && t=${tolGpu[$name]:-$t}
    echo "== $name (t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical ($(grep -c "^Time =" "$c/log.$APP"))"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: rho of water, or the frozen velocity, x 1.001.
    if [ "$control" = rho ]; then
        fd -entry water/rho -set 1001 "${v}_control/constant/transportProperties"
    elif [ "$kind" = setFlow ]; then
        sed -i "${control//_/ }" "${v}_control/system/controlDict"
        if cmp -s "${v}_control/system/controlDict" "$c/system/controlDict"; then
            echo "  must-fail control: the perturbation did not apply"; fail=1; continue
        fi
    else
        u=${control#U:}
        u=${u//_/ }
        fd -entry internalField -set "uniform $u" "${v}_control/0/U"
        if [[ $name == skewedSphere* ]]; then
            fd -entry boundaryField/sides/value -set "uniform $u" "${v}_control/0/U"
        fi
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the 0.1% change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in rho of water gives different bytes.
d="$WORK/damBreak_determinism"
for k in 1 2 ulp; do
    damBreakCase "$d$k" 0.05
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho *\[[^]]*\] *\)1000;/\11000.0000000000001;/' "${d}ulp/constant/transportProperties"
grep -q "1000.0000000000001" "${d}ulp/constant/transportProperties" || { echo "determinism: the ULP change did not apply"; exit 1; }
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (damBreak to 0.05 s, binary output)"
files="U p_rgh p phi alpha.water"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.05" && cat $files) <(cd "${d}2/0.05" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.05" && cat $files) <(cd "${d}ulp/0.05" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all $APP validation gates passed"
