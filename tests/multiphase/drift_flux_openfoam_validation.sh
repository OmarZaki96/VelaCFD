#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the drift-flux solver: VelaCFD (`vela`,
# driftFluxFoam cases) against a real OpenFOAM driftFluxFoam on the dahl
# tutorial (sludge settling in water; 2D, 8000 cells):
#   dahl             tutorial settings (BinghamPlastic mixture viscosity,
#                    simple relative velocity, buoyantKEpsilon, semi-implicit
#                    MULES, PIMPLE 3 correctors), fixed time step; k,
#                    epsilon, nut and Udm compared too
#   dahlAdjustable   adjustTimeStep with maxCo 5 to t = 40: the deltaT
#                    sequence must be identical
#   dahlKEpsilon     plain kEpsilon
#   dahlLaminar      laminar
#   dahlPlastic      plastic mixture viscosity, laminar
#   dahlSlurry       slurry mixture viscosity, laminar
#   dahlGeneral      general relative velocity model (a1, residualAlpha)
#   dahlExplicit     explicit MULES (MULESCorr no) with 3 alpha sub-cycles
#   dahlPredictor    momentum predictor, 2 outer correctors
#   tank3D           the 3-D tutorial (19166 cells, translatingWallVelocity;
#                    its polyMesh has internal faces whose neighbours are
#                    not sorted within an owner), its first two steps of
#                    0.5 s: the Debian v1912 build's fvc::reconstruct defect
#                    (see tests/multiphase/openfoam_validation.sh) makes the
#                    velocities blow up from the first step, so VelaCFD
#                    repeats it (VELA_EMULATE_V1912_ALIASING=tensor) and the
#                    run stops there
# The linear solvers are converged to 1e-13 so that the comparison checks
# the discretisation and the algorithm rather than solver iteration paths.
# Every written time must agree within 1e-8 of each field's largest
# reference value (alpha.sludge, p_rgh, p, U, phi, Udm); the codes agree to
# about 1e-10. VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with the sludge density
# raised by 0.1% in the VelaCFD copy, and that comparison must FAIL. A
# determinism gate runs dahl twice with binary output and requires
# identical bytes; its control changes the sludge density by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/drift_flux_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: drift_flux_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v driftFluxFoam >/dev/null || { echo "OpenFOAM is not sourced (driftFluxFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/driftFluxFoam/RAS/dahl" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v driftFluxFoam), tutorials: $TUT, work dir: $WORK"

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
tight='{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }'
tightPCG='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'

# dahlCase dst endTime
dahlCase() {
    local c=$1
    rm -rf "$c"
    cp -r "$TUT/multiphase/driftFluxFoam/RAS/dahl" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry 'solvers/"alpha.*"/tolerance' -set 1e-13 "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.*"/maxIter' -add 5000 "$c/system/fvSolution"
    fd -entry 'solvers/"alpha.*Diffusion"' -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rgh -set "$tightPCG" "$c/system/fvSolution"
    fd -entry solvers/p_rghFinal -set "$tightPCG" "$c/system/fvSolution"
    fd -entry 'solvers/"(U|k|epsilon)"' -set "$tight" "$c/system/fvSolution"
    fd -entry 'solvers/"(U|k|epsilon)Final"' -set "$tight" "$c/system/fvSolution"
}
laminar() { fd -entry simulationType -set laminar "$1/constant/turbulenceProperties"; }
tp() { echo "$1/constant/transportProperties"; }

# --- cases -------------------------------------------------------------------
cases=()
declare -A extraFields aliased
turb="k epsilon nut"

dahlCase "$WORK/dahl" 2
cases+=("dahl 2")
extraFields[dahl]=$turb

c="$WORK/dahlAdjustable"
dahlCase "$c" 40
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
cases+=("dahlAdjustable 40")
extraFields[dahlAdjustable]=$turb

c="$WORK/dahlKEpsilon"
dahlCase "$c" 2
fd -entry RAS/RASModel -set kEpsilon "$c/constant/turbulenceProperties"
cases+=("dahlKEpsilon 2")
extraFields[dahlKEpsilon]=$turb

c="$WORK/dahlLaminar"
dahlCase "$c" 2
laminar "$c"
cases+=("dahlLaminar 2")

c="$WORK/dahlPlastic"
dahlCase "$c" 2
laminar "$c"
fd -entry sludge/transportModel -set plastic "$(tp "$c")"
cases+=("dahlPlastic 2")

c="$WORK/dahlSlurry"
dahlCase "$c" 2
laminar "$c"
fd -entry sludge/transportModel -set slurry "$(tp "$c")"
cases+=("dahlSlurry 2")

c="$WORK/dahlGeneral"
dahlCase "$c" 2
fd -entry relativeVelocityModel -set general "$(tp "$c")"
sed -i 's/^\( *residualAlpha  *\)0;/\10.0005;/' "$(tp "$c")"
grep -q 'residualAlpha *0.0005;' "$(tp "$c")" || { echo "$c: residualAlpha not set"; exit 1; }
cases+=("dahlGeneral 2")
extraFields[dahlGeneral]=$turb

c="$WORK/dahlExplicit"
dahlCase "$c" 2
fd -entry 'solvers/"alpha.*"/MULESCorr' -set no "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/nAlphaSubCycles' -set 3 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/nAlphaCorr' -set 1 "$c/system/fvSolution"
cases+=("dahlExplicit 2")
extraFields[dahlExplicit]=$turb

c="$WORK/dahlPredictor"
dahlCase "$c" 2
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("dahlPredictor 2")
extraFields[dahlPredictor]=$turb

c="$WORK/tank3D"
rm -rf "$c"
cp -r "$TUT/multiphase/driftFluxFoam/RAS/tank3D" "$c"
chmod -R u+w "$c"
(cd "$c" && gunzip -f -r . 2>/dev/null; rm -rf log.*) || true
fd -entry endTime -set 1 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
# The blown-up first steps need every solver at round-off (diagonal
# preconditioning: the DIC/Gauss-Seidel paths differ between the codes).
diagPCG='{ solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000; }'
diagBiCG='solver PBiCGStab; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 2000;'
fd -entry 'solvers/"alpha.*"/solver' -set PBiCGStab "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/smoother' -remove "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/preconditioner' -add diagonal "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/tolerance' -set 1e-15 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*"/maxIter' -add 2000 "$c/system/fvSolution"
fd -entry 'solvers/"alpha.*Diffusion"' -set "$diagPCG" "$c/system/fvSolution"
fd -entry solvers/p_rgh -set "$diagPCG" "$c/system/fvSolution"
fd -entry solvers/p_rghFinal -set "$diagPCG" "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|epsilon)"' -set "{ $diagBiCG }" "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|epsilon)Final"' -set "{ $diagBiCG }" "$c/system/fvSolution"
grep -q translatingWallVelocity "$c/0/U" || { echo "tank3D: no translatingWallVelocity"; exit 1; }
cases+=("tank3D 1")
extraFields[tank3D]=$turb
aliased[tank3D]=tensor

# --- run and compare -----------------------------------------------------------
fields="alpha.sludge p_rgh p U phi Udm"
sludgeUp='/^sludge/,/^}/{s/^\( *rho  *\)1996;/\11997.996;/;s/^\( *rho  *\)1042;/\11043.042;/}'
fail=0
vela() {  # case-dir log-file
    VELA_EMULATE_V1912_ALIASING=${aliased[$(basename "${1%_vela*}")]:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of driftFluxFoam > log.driftFluxFoam 2>&1) ||
        { echo "$name: driftFluxFoam failed"; tail "$c/log.driftFluxFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (driftFluxFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run driftFluxFoam"; fail=1; }
    echo "== $name"
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [[ $t =~ ^[0-9.e+-]+$ ]] || continue
        [ "$t" = 0 ] && continue
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields ${extraFields[$name]:-} || fail=1
        else
            python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields ${extraFields[$name]:-} > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.driftFluxFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: sludge density x 1.001.
    sed -i "$sludgeUp" "$(tp "${v}_control")"
    if cmp -s "$(tp "${v}_control")" "$(tp "$c")"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" 1e-8 $fields ${extraFields[$name]:-} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% density change"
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
# output); one ULP in the sludge density gives different bytes.
d="$WORK/dahl_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/dahl_vela" "$d$k"
    find "$d$k" -maxdepth 1 -regex '.*/[0-9.e+-]+' ! -name 0 -exec rm -rf {} +
    rm -rf "$d$k"/log.* "$d$k"/compare_*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 2 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i '/^sludge/,/^}/s/^\( *rho  *\)1996;/\11996.0000000000002;/' "$(tp "${d}ulp")"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (dahl, 20 steps, binary output)"
files="alpha.sludge U p_rgh p phi Udm k epsilon nut"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/2" && cat $files) <(cd "${d}2/2" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/2" && cat $files) <(cd "${d}ulp/2" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all driftFluxFoam validation gates passed"
