#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for cavitatingFoam: VelaCFD (`vela`) against a real
# OpenFOAM v1912 cavitatingFoam on the throttle tutorials (blockMesh and
# three topoSet + refineMesh passes, as the tutorials' Allrun). The tutorial
# start (liquid at rest at 300 bar) has no vapour, and its inlet flux is
# round-off at the first step (its sign switches the inletOutlet-type
# turbulence inlets), so every case seeds a vapour cavity in and behind the
# throat (setFields: alpha.vapour 0.5 at the saturation pressure) and a
# uniform 20 m/s start velocity. The cavity collapses under the surrounding
# pressure, so the phase-change terms of the pressure equation, the
# barotropic compressibility and the rho clipping all act.
#   throttle            RAS kOmegaSST, linear compressibility model, the
#                       tutorial's 3 PISO correctors, 5 steps of 1e-9 s
#   throttleChung       Chung compressibility model
#   throttleWallis      Wallis compressibility model
#   throttlePimple      2 outer correctors (p from the PIMPLE loop, not from
#                       rho at the first corrector)
#   throttleRhoBC       rho at the inlet and outlet fixedPressureCompressible-
#                       Density
#   throttleMaxCo       adjustTimeStep with the tutorial's maxCo 0.5 and
#                       maxAcousticCo 0.5 (the tutorial's 50 would take the
#                       first step past the end), to 2e-8 s; the time-step
#                       sequence must be identical
#   throttleRestart     restarted from OpenFOAM's own 3e-9 s
#   throttleLES         the LES tutorial (kEqn, smooth delta,
#                       nutUSpaldingWallFunction, LUST)
#   throttleLESPar      throttleLES decomposed on 4 processors (OpenFOAM's
#                       decomposePar, simple 4 1 1; both codes run with
#                       mpirun and are reconstructed): the smooth delta's
#                       face-cell wave crosses the processor patches
#   throttle3D          the 3-D LES tutorial (walls front and back, 3-D
#                       refinement) on a 2-cell-deep, once-refined mesh
#   throttleDyM         cavitatingDyMFoam: the RAS case translating at
#                       (5 2 0) m/s (solidBody linearMotion), from the liquid
#                       start (no cavity: with one, the pressure next to its
#                       edges still differs, see docs/multiphase.md), 3 steps
#   throttleDyMLaminar  the same, laminar, 2 correctors, 2 steps
# The uniform start fields make the tutorials' limited schemes (limitedLinear,
# vanLeer) flip on round-off from the second step in OpenFOAM itself, so rho
# and U are convected with linear (LUST kept in the LES case). The linear
# solvers are converged to round-off (fixed sweep counts for the smoothers).
# U, p, rho, phi, alpha.vapour and the turbulence fields are compared to
# 1e-9 of their largest reference values; the codes agree to about 3e-13.
# The moving-mesh cases also compare meshPhi and Uf; there p agrees to
# ~2e-10 (rho's round-off divided by the liquid compressibility).
# VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with pSat raised by 0.1% in
# the VelaCFD copy (the moving-mesh cases: the mesh speed raised by 1%), and
# must FAIL. A determinism gate runs throttle twice
# with binary output and requires identical bytes; its control changes
# rholSat by one unit in the last place and requires different bytes (one
# ULP of pSat is below the round-off of the densities it enters).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/cavitating_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cavitating_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=cavitatingFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/RAS/throttle" ]; then TUT=$d/multiphase/$APP; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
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

# The mesh (the tutorials' Allrun steps; RAS and LES share it), made once.
MESH="$WORK/mesh"
rm -rf "$MESH"
cp -r "$TUT/RAS/throttle" "$MESH"
chmod -R u+w "$MESH"
(
    cd "$MESH" && of blockMesh > log.blockMesh 2>&1 &&
        for i in 1 2 3; do
            cp system/topoSetDict.$i system/topoSetDict
            of topoSet > log.topoSet.$i 2>&1
            of refineMesh -dict system/refineMeshDict -overwrite > log.refineMesh.$i 2>&1
        done
) || { echo "mesh generation failed"; tail "$MESH"/log.*; exit 1; }

# throttle3D: the 3-D LES tutorial's blocks with 2 cells (not 10) across
# the depth and only its first refinement zone (the full mesh has ~2.4M
# cells): 34k cells, walls front and back, 3-D refinement directions.
MESH3D="$WORK/mesh3D"
rm -rf "$MESH3D"
cp -r "$TUT/LES/throttle3D" "$MESH3D"
chmod -R u+w "$MESH3D"
sed -i 's/ 10) simpleGrading/ 2) simpleGrading/' "$MESH3D/system/blockMeshDict"
(
    cd "$MESH3D" && of blockMesh > log.blockMesh 2>&1 &&
        cp system/topoSetDict.1 system/topoSetDict &&
        of topoSet > log.topoSet.1 2>&1 &&
        of refineMesh -dict system/refineMeshDict -overwrite > log.refineMesh.1 2>&1
) || { echo "throttle3D mesh generation failed"; tail "$MESH3D"/log.*; exit 1; }

# makeCase dst tutorial endTime: the tutorial on the mesh, seeded, with the
# solvers converged to round-off and fixed 1e-9 s steps.
# A fifth argument noseed skips the seeded vapour box.
makeCase() {  # case tutorial endTime [mesh case, default $MESH] [noseed]
    local c=$1
    rm -rf "$c"
    mkdir -p "$c"
    cp -r "$TUT/$2/constant" "$TUT/$2/system" "$c/"
    if [ -d "$TUT/$2/0" ]; then cp -r "$TUT/$2/0" "$c/"; else cp -r "$TUT/$2/0.orig" "$c/0"; fi
    chmod -R u+w "$c"
    rm -rf "$c/constant/polyMesh"
    cp -r "${4:-$MESH}/constant/polyMesh" "$c/constant/"
    rm -f "$c"/system/topoSetDict* "$c/system/refineMeshDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry deltaT -set 1e-09 "$c/system/controlDict"
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    local smooth='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-30; relTol 0; maxIter 60; }'
    fd -entry solvers -set "{ \"rho.*\" $smooth; \"(U|k|omega).*\" $smooth;
        \"p.*\" { solver PCG; preconditioner DIC; tolerance 1e-30; relTol 0; maxIter 300; }
        \"pcorr.*\" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 20000; } }" \
        "$c/system/fvSolution"
    fd -entry 'divSchemes/div(phi,rho)' -set 'Gauss linear' "$c/system/fvSchemes"
    [ "$2" = RAS/throttle ] && for f in 'div(rhoPhi,U)' 'div(phi,k)' 'div(phi,omega)'; do
        fd -entry "divSchemes/$f" -set 'Gauss linear' "$c/system/fvSchemes"
    done
    fd -entry internalField -set 'uniform (20 0 0)' "$c/0/U"
    [ "${5:-}" = noseed ] && return 0
    cat > "$c/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( );
regions
(
    boxToCell
    {
        box (0.0058 -0.0004 -1) (0.0085 0.0004 1);
        fieldValues ( volScalarFieldValue alpha.vapour 0.5 volScalarFieldValue p 4500 );
    }
);
EOF
    (cd "$c" && of setFields > log.setFields 2>&1) || { echo "setFields failed"; tail "$c/log.setFields"; exit 1; }
    rm -f "$c/log.setFields"
}

cases=()

c="$WORK/throttle"
makeCase "$c" RAS/throttle 5e-09
cases+=("throttle 5e-09 RAS")

for m in Chung Wallis; do
    c="$WORK/throttle$m"
    makeCase "$c" RAS/throttle 3e-09
    fd -entry barotropicCompressibilityModel -set $m "$c/constant/thermodynamicProperties"
    cases+=("throttle$m 3e-09 RAS")
done

c="$WORK/throttlePimple"
makeCase "$c" RAS/throttle 3e-09
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("throttlePimple 3e-09 RAS")

# fixedPressureCompressibleDensity: rho at the inlet and the outlet from
# the patch pressure (rholSat + psil (p - pSat)) at every rho equation.
c="$WORK/throttleRhoBC"
makeCase "$c" RAS/throttle 3e-09
for b in inlet outlet; do
    fd -entry "boundaryField/$b" -set "{ type fixedPressureCompressibleDensity; p p; value uniform 845; }" "$c/0/rho"
done
cases+=("throttleRhoBC 3e-09 RAS")
c="$WORK/throttleMaxCo"
makeCase "$c" RAS/throttle 2e-08
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
# The tutorial's maxAcousticCo 50 would take the first step past the end.
fd -entry maxAcousticCo -set 0.5 "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 2e-08 "$c/system/controlDict"
cases+=("throttleMaxCo 2e-08 RAS")

# The restart starts from OpenFOAM's own 3e-9 (rho, alpha.vapour, phi and
# the turbulence fields read back).
c="$WORK/throttleRestart"
makeCase "$c" RAS/throttle 3e-09
(cd "$c" && of $APP > log.prep 2>&1) || { echo "restart preparation failed"; tail "$c/log.prep"; exit 1; }
rm -rf "$c/1e-09" "$c/2e-09" "$c/log.prep"
fd -entry startFrom -set latestTime "$c/system/controlDict"
fd -entry endTime -set 5e-09 "$c/system/controlDict"
cases+=("throttleRestart 5e-09 RAS")

c="$WORK/throttleLES"
makeCase "$c" LES/throttle 3e-09
cases+=("throttleLES 3e-09 LES")

c="$WORK/throttleLESPar"
makeCase "$c" LES/throttle 3e-09
printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (4 1 1); delta 0.001; }\n' \
    > "$c/system/decomposeParDict"
(cd "$c" && of decomposePar > log.decomposePar 2>&1) || { echo "throttleLESPar: decomposePar failed"; tail "$c/log.decomposePar"; exit 1; }
cases+=("throttleLESPar 3e-09 LES")

c="$WORK/throttle3D"
makeCase "$c" LES/throttle3D 3e-09 "$MESH3D"
cases+=("throttle3D 3e-09 LES")

# cavitatingDyMFoam: the whole mesh translating (solidBody linearMotion),
# from the liquid start (no cavity).
translate() {  # case-dir
    fd -entry application -set cavitatingDyMFoam "$1/system/controlDict"
    cat > "$1/constant/dynamicMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
solidBodyMotionFunction linearMotion;
velocity (5 2 0);
EOF
}
c="$WORK/throttleDyM"
makeCase "$c" RAS/throttle 3e-09 "$MESH" noseed
translate "$c"
cases+=("throttleDyM 3e-09 RAS cavitatingDyMFoam")

c="$WORK/throttleDyMLaminar"
makeCase "$c" RAS/throttle 2e-09 "$MESH" noseed
translate "$c"
fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
fd -entry PIMPLE/nCorrectors -set 2 "$c/system/fvSolution"
cases+=("throttleDyMLaminar 2e-09 laminar cavitatingDyMFoam")

# --- run and compare -----------------------------------------------------------
t=1e-9
fail=0
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
vela() {  # case-dir log-file
    if [ -d "$1/processor0" ]; then
        $MPIRUN -np 4 "$BUILD/vela" -strict -parallel -case "$1" > "$2" 2>&1 &&
            "$BUILD/vela" reconstructPar -case "$1" > "$2.reconstructPar" 2>&1
    else
        "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
    fi
}
ofRun() {  # case-dir app
    if [ -d "$1/processor0" ]; then
        (cd "$1" && of $MPIRUN -np 4 "$2" -parallel > "log.$2" 2>&1 && of reconstructPar > log.reconstructPar 2>&1)
    else
        (cd "$1" && of "$2" > "log.$2" 2>&1)
    fi
}
pSatUp='s/^pSat\( *\)4500;/pSat\14504.5;/'
for entry in "${cases[@]}"; do
    read -r name tEnd kind app tol <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    app=${app:-$APP}
    tol=${tol:-$t}
    fields="U p rho phi alpha.vapour"
    [ "$kind" != laminar ] && fields="$fields k nut"
    [ "$kind" = RAS ] && fields="$fields omega"
    [ "$app" != "$APP" ] && fields="$fields meshPhi Uf"
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    ofRun "$c" "$app" || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $tol)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$tol" $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$app" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical ($(grep -c "^Time =" "$c/log.$app"))"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: pSat x 1.001 (moving mesh: the mesh speed x 1.01,
    # since a liquid start hardly feels pSat).
    if [ "$app" = "$APP" ]; then
        what="a 0.1% pSat change"
        sed -i "$pSatUp" "${v}_control/constant/thermodynamicProperties"
        grep -q "4504.5" "${v}_control/constant/thermodynamicProperties" || what=""
    else
        what="a 1% mesh speed change"
        sed -i 's/^velocity (5 2 0);/velocity (5.05 2.02 0);/' "${v}_control/constant/dynamicMeshDict"
        grep -q "5.05 2.02" "${v}_control/constant/dynamicMeshDict" || what=""
    fi
    if [ -z "$what" ]; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see $what"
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
# output); one ULP in rholSat gives different bytes.
d="$WORK/throttle_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && mkdir -p "$d$k"
    cp -r "$WORK/throttle/0" "$WORK/throttle/constant" "$WORK/throttle/system" "$d$k/"
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 5e-09 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^rholSat\( *\)830;/rholSat\1830.00000000000011;/' "${d}ulp/constant/thermodynamicProperties"
grep -q "830.00000000000011" "${d}ulp/constant/thermodynamicProperties" || { echo "determinism: the ULP change did not apply"; exit 1; }
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (throttle, 5 steps, binary output)"
files="U p rho phi alpha.vapour k omega nut"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/5e-09" && cat $files) <(cd "${d}2/5e-09" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/5e-09" && cat $files) <(cd "${d}ulp/5e-09" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all $APP validation gates passed"
