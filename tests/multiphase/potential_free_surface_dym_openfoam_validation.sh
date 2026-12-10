#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for potentialFreeSurfaceDyMFoam: VelaCFD (`vela`) against
# a real OpenFOAM v1912 potentialFreeSurfaceDyMFoam on the oscillatingBox
# tutorial (blockMesh + topoSet + subsetMesh + createPatch: a box whose
# bottom oscillates vertically in a free-surface tank; the mesh follows by
# displacementLaplacian with inverseDistance diffusivity, the box sides and
# the left wall slide along fixedNormalSlip, the bottom moves by
# oscillatingDisplacement):
#   oscillatingBoxDyM          the tutorial's PISO (no momentum predictor,
#                              2 correctors) for 0.05 s at deltaT 1e-3
#   oscillatingBoxDyMPimple    momentum predictor, 2 outer correctors
#   oscillatingBoxDyMMaxCo     adjustTimeStep with the tutorial's maxCo 0.4
#                              and its forces and faceZone surfaceFieldValue
#                              function objects, to 0.1 s; the time-step
#                              sequence must be identical
#   oscillatingBoxDyMRestart   restarted from OpenFOAM's 0.025 (rAU, Uf,
#                              meshPhi, the moved points and zeta read back)
# The linear solvers are converged to round-off: PCG with a fixed number of
# iterations for p_gh, pcorr and cellDisplacement (inverseDistance makes the
# displacement equation's normalised residual meaningless, so a tolerance
# would stop the two codes at different iterations). p, U, phi, Uf, rAU,
# pointDisplacement and the moved points are compared to 1e-9 of their
# largest reference values, the wave height zeta on the free surface to
# 1e-9; the codes agree to about 1e-11. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the bottom's
# oscillation amplitude raised by 0.1% in the VelaCFD copy, and must FAIL.
# A determinism gate runs oscillatingBoxDyM twice with binary output and
# requires identical bytes; its control changes the amplitude by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/potential_free_surface_dym_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: potential_free_surface_dym_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v potentialFreeSurfaceDyMFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (potentialFreeSurfaceDyMFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
APP=potentialFreeSurfaceDyMFoam

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/$APP/oscillatingBox" ]; then TUT=$d; break; fi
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

# The mesh (the tutorial's Allrun steps), made once.
MESH="$WORK/mesh"
rm -rf "$MESH"
cp -r "$TUT/multiphase/$APP/oscillatingBox" "$MESH"
chmod -R u+w "$MESH"
(cd "$MESH" && of blockMesh > log.blockMesh 2>&1 && of topoSet > log.topoSet 2>&1 &&
    of subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1 &&
    of topoSet -dict system/topoSetDict-selectBottom > log.topoSet.selectBottom 2>&1 &&
    of createPatch -overwrite > log.createPatch 2>&1) ||
    { echo "mesh generation failed"; tail "$MESH"/log.*; exit 1; }

# makeCase dst endTime: the tutorial with the solvers converged to round-off.
makeCase() {
    local c=$1
    rm -rf "$c"
    mkdir -p "$c"
    cp -r "$MESH/constant" "$MESH/system" "$c/"
    cp -r "$MESH/0.orig" "$c/0"
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry deltaT -set 0.001 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 10 "$c/system/controlDict"
    # writeTotalArea is not a v1912 surfaceFieldValue keyword (writeArea is):
    # OpenFOAM ignores it, -strict would report it.
    fd -entry functions/poolHeight/writeTotalArea -remove "$c/system/controlDict"
    fd -entry 'solvers/"cellDisplacement.*"' -set \
        '{ solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 400; maxIter 400; }' "$c/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -set \
        '{ solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 300; maxIter 300; }' "$c/system/fvSolution"
    for k in p_gh p_ghFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 300; maxIter 300; }' \
            "$c/system/fvSolution"
    done
    # No momentum predictor: U is never solved, and OpenFOAM never reads its
    # solver entries (-strict would report them).
    fd -entry solvers/U -remove "$c/system/fvSolution"
    fd -entry solvers/UFinal -remove "$c/system/fvSolution"
}
fixedSteps() {  # case-dir
    fd -entry adjustTimeStep -set no "$1/system/controlDict"
    fd -entry writeControl -set timeStep "$1/system/controlDict"
    fd -entry writeInterval -set 25 "$1/system/controlDict"
    fd -entry functions -remove "$1/system/controlDict"
}
uSolver() {  # case-dir
    fd -entry 'solvers/"U.*"' -set \
        '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
        "$1/system/fvSolution"
}

cases=()

c="$WORK/oscillatingBoxDyM"
makeCase "$c" 0.05
fixedSteps "$c"
cases+=("oscillatingBoxDyM 0.05")

c="$WORK/oscillatingBoxDyMPimple"
makeCase "$c" 0.03
fixedSteps "$c"
fd -entry writeInterval -set 15 "$c/system/controlDict"
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
uSolver "$c"
cases+=("oscillatingBoxDyMPimple 0.03")

c="$WORK/oscillatingBoxDyMMaxCo"
makeCase "$c" 0.1
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
cases+=("oscillatingBoxDyMMaxCo 0.1")

# The restart starts from OpenFOAM's own 0.025 (written by the strict case's
# preparation run below).
c="$WORK/oscillatingBoxDyMRestart"
makeCase "$c" 0.05
fixedSteps "$c"
fd -entry startFrom -set latestTime "$c/system/controlDict"
(cd "$c" && of $APP > log.prep 2>&1) || { echo "restart preparation failed"; tail "$c/log.prep"; exit 1; }
rm -rf "$c/0.05" "$c/log.prep"
cases+=("oscillatingBoxDyMRestart 0.05")

# zeta on the free surface (boundary values; the internal field is zero).
zetaCompare() {  # vela-time-dir ref-time-dir tolerance
    python3 - "$1/zeta" "$2/zeta" "$3" <<'PY'
import re, sys
def patch(path, name="freeSurface"):
    s = open(path).read()
    i = s.index("\n    " + name + "\n")
    blk = s[i:s.index("\n    }", i)]
    m = re.search(r"value\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", blk)
    if not m:
        m = re.search(r"value\s+uniform\s+\(([^)]*)\)", blk)
        return [[float(x) for x in m.group(1).split()]]
    return [[float(x) for x in t.split()] for t in re.findall(r"\(([^()]*)\)", blk[m.end():])][: int(m.group(1))]
a, b, tol = patch(sys.argv[1]), patch(sys.argv[2]), float(sys.argv[3])
ref = max(max(abs(x) for x in v) for v in b)
d = max(max(abs(x - y) for x, y in zip(u, v)) for u, v in zip(a, b))
ok = len(a) == len(b) and d <= tol * ref
print(f"  zeta (freeSurface): max |diff| = {d:.3e} (max |ref| = {ref:.3e}, rel {d / ref if ref else 0:.2e})"
      + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}
# The moved points (relative to the largest coordinate).
pointsCompare() {  # vela-time-dir ref-time-dir tolerance
    python3 - "$1/polyMesh/points" "$2/polyMesh/points" "$3" <<'PY'
import re, sys
def pts(path):
    s = open(path).read()
    s = s[s.index("\n(", s.index("FoamFile")) + 2:]
    return [[float(x) for x in t.split()] for t in re.findall(r"\(([^()]*)\)", s)]
a, b, tol = pts(sys.argv[1]), pts(sys.argv[2]), float(sys.argv[3])
ref = max(max(abs(x) for x in v) for v in b)
d = max(max(abs(x - y) for x, y in zip(u, v)) for u, v in zip(a, b))
ok = len(a) == len(b) and d <= tol * ref
print(f"  points: max |diff| = {d:.3e} (max |ref| = {ref:.3e}, rel {d / ref:.2e})" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

# --- run and compare -----------------------------------------------------------
fields="p U phi Uf rAU pointDisplacement"
t=1e-9
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
amplitude='s/amplitude *(0 -0\.050*3* 0);/amplitude (0 -0.05005 0);/'
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" $fields || fail=1
    zetaCompare "$v/$tEnd" "$c/$tEnd" "$t" || fail=1
    pointsCompare "$v/$tEnd" "$c/$tEnd" "$t" || fail=1
    if [ -d "$c/postProcessing" ]; then
        # Function objects: the last line of each output file.
        for f in poolHeight/0/surfaceFieldValue.dat forces/0/force.dat forces/0/moment.dat; do
            python3 - "$v/postProcessing/$f" "$c/postProcessing/$f" "$t" <<'PY' || fail=1
import re, sys
def last(path):
    rows = [l for l in open(path) if l.strip() and not l.startswith("#")]
    return [float(x) for x in re.findall(r"[-+0-9.eE]+", rows[-1])], len(rows)
(a, na), (b, nb) = last(sys.argv[1]), last(sys.argv[2])
ref = max(abs(x) for x in b)
d = max(abs(x - y) for x, y in zip(a, b))
ok = na == nb and len(a) == len(b) and d <= float(sys.argv[3]) * ref
print(f"  {sys.argv[2].split('postProcessing/')[1]}: {nb} rows, last row max |diff| = {d:.3e} (rel {d / ref:.2e})"
      + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
        done
    fi
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: the bottom's amplitude x 1.001 (in the start time's
    # pointDisplacement).
    t0=$(foamDictionary -entry startFrom -value "$c/system/controlDict")
    src="${v}_control/0/pointDisplacement"
    [ "$t0" = "latestTime" ] && src="${v}_control/0.025/pointDisplacement"
    sed -i "$amplitude" "$src"
    if ! grep -q "0.05005" "$src"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% amplitude change"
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
# output); one ULP in the amplitude gives different bytes.
d="$WORK/oscillatingBoxDyM_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/oscillatingBoxDyM" "$d$k"
    rm -rf "$d$k"/0.0* "$d$k"/log.*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.05 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/amplitude *(0 -0\.050*3* 0);/amplitude (0 -0.050000000000000010 0);/' "${d}ulp/0/pointDisplacement"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (oscillatingBoxDyM, 50 steps, binary output)"
files="U p_gh p phi Uf rAU zeta pointDisplacement polyMesh/points"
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
