#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for wave generation in the VOF solvers: VelaCFD (`vela`)
# against a real OpenFOAM v1912 on coarsened copies of the wave tutorials
# (multiphase/interFoam/laminar/waves and interIsoFoam):
#   stokesI, stokesII, stokesV, cnoidal, streamFunction, solitary
#   (Boussinesq), solitaryGrimshaw, solitaryMcCowan, irregularMultiDirection
#                    waveVelocity/waveAlpha inlets with each wave theory,
#                    shallowWaterAbsorption outlets (active absorption)
#   waveMakerFlap, waveMakerPiston, waveMakerMultiPaddleFlap,
#   waveMakerMultiPaddlePiston, waveMakerSolitary
#                    the waveMaker point displacement (paddles moving the
#                    mesh, displacementLaplacian with inverseDistance)
#   mangroveInteraction
#                    kEpsilon with the multiphaseMangrovesSource and
#                    multiphaseMangrovesTurbulenceModel options; the
#                    vegetation zone is moved next to the wave maker (a
#                    topoSet box) so that the waves reach it within the run
#   waveExampleStreamFunction
#                    interIsoFoam with a stream-function wave
# Each case runs 5-10 steps with tight linear solvers (PCG/smoothSolver to
# 1e-15, relTol 0) and compares p_rgh, U, phi and alpha (and the moving-mesh
# and turbulence fields) to `tolerance` of their largest reference values;
# the codes agree to about 1e-11. VelaCFD runs with -strict.
#
# OpenFOAM v1912 needs two shims here: the dictionary::digest() one of the
# other gates, and a free() quarantine (frees are delayed by 4096 calls):
# solitaryWaveModel binds `const scalarField& x_` to a temporary and reads
# x0 = gMin(x_) after the temporary is gone, which crashes or reads freed
# memory depending on the allocator's state. With the quarantine it reads
# the intended values (x0 = the smallest face-centre x).
#
# The moving paddles deform the cells, which hits the Debian v1912
# tmp<tensorField> & tmp<vectorField> aliasing in fvc::reconstruct (see
# openfoam_validation.sh): the waveMaker cases run with
# VELA_EMULATE_V1912_ALIASING=3d. The displacement solver uses a fixed 400
# PCG iterations, because inverseDistance puts 1/SMALL on the paddle faces,
# which makes the normalised residual meaningless.
#
# Must-fail controls: each comparison is repeated with the wave height
# raised by 0.1% (the paddle's for waveMaker, Cd by 1% for the mangroves) in
# the VelaCFD copy, and must FAIL. A determinism gate runs stokesI twice with
# binary output and requires identical bytes; its control changes the wave
# height by one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/waves_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: waves_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interFoam >/dev/null || { echo "OpenFOAM is not sourced (interFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/waves/stokesI" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
WAVES="$TUT/multiphase/interFoam/laminar/waves"
echo "== OpenFOAM: $(command -v interFoam), tutorials: $TUT, work dir: $WORK"

mkdir -p "$WORK/shim"
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
cat > "$WORK/shim/quarantine.c" <<'C'
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stddef.h>
/* free() delayed by 4096 calls, so that memory read just after it was
   freed still holds its values (OpenFOAM is single-threaded here). */
static void (*real_free)(void*) = 0;
static void* ring[4096];
static unsigned head = 0;
static int busy = 0;
void free(void* p) {
    if (!p) return;
    if (!real_free) {
        if (busy) return;
        busy = 1;
        real_free = (void (*)(void*))dlsym(RTLD_NEXT, "free");
        busy = 0;
        if (!real_free) return;
    }
    void* old = ring[head];
    ring[head] = p;
    head = (head + 1) & 4095u;
    if (old) real_free(old);
}
C
cc -shared -fPIC -O2 -o "$WORK/shim/libquarantine.so" "$WORK/shim/quarantine.c" -ldl
PRELOAD="${PRELOAD:+$PRELOAD }$WORK/shim/libquarantine.so"
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }

# Tight linear solvers for every solver entry except the phase fraction's
# (regular-expression keys included), the displacement with a fixed
# iteration count; the unused alpha controls of the waveMaker and
# waveMakerSolitary tutorials removed (OpenFOAM does not read them either).
tightenSolvers() {
    python3 - "$1" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = re.search(r"\nsolvers\s*\{", s).end()
depth, j = 1, i
while depth:
    depth += {"{": 1, "}": -1}.get(s[j], 0)
    j += 1
body = s[i:j - 1]
out, k = [], 0
for m in re.finditer(r'\n(\s*)("[^"\n]*"|[A-Za-z_][\w.:()|*]*)\s*\{', body):
    if m.start() < k:
        continue
    d, e = 1, m.end()
    while d:
        d += {"{": 1, "}": -1}.get(body[e], 0)
        e += 1
    key = m.group(2).strip('"')
    if "alpha" in key:
        blk = body[m.end():e - 1]
        blk = re.sub(r"\n\s*alphaOuterCorrectors\s+[^;]*;", "", blk)
        new = blk
    elif "cellDisplacement" in key or "cellMotion" in key:
        new = " solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 400; maxIter 400; "
    elif "p_rgh" in key or "pcorr" in key or key in ("p", "pFinal"):
        new = " solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; "
    else:
        new = " solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; "
    out.append((m.end(), e - 1, new))
    k = e
for a, b, new in reversed(out):
    body = body[:a] + new + body[b:]
s = s[:i] + body + s[j - 1:]
open(p, "w").write(s)
PY
    for k in nAlphaCorr nAlphaSubCycles cAlpha; do fd -entry "PIMPLE/$k" -remove "$1" 2>/dev/null || true; done
}

# Coarsens every block of system/blockMeshDict by (fx fy fz).
coarsen() {
    python3 - "$1" "$2" "$3" "$4" <<'PY'
import re, sys
p, f = sys.argv[1], [float(x) for x in sys.argv[2:5]]
s = open(p).read()
def rep(m):
    n = [int(x) for x in m.group(1).split()]
    return "(%d %d %d) simpleGrading" % tuple(max(1, round(a / b)) for a, b in zip(n, f))
open(p, "w").write(re.sub(r"\((\d+\s+\d+\s+\d+)\)\s*simpleGrading", rep, s))
PY
}

# makeCase name tutorial-dir "fx fy fz" endTime deltaT writeInterval(steps)
makeCase() {
    local c="$WORK/$1"
    rm -rf "$c"
    cp -r "$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c/0" "$c"/[1-9]* "$c/postProcessing" "$c"/log.* "$c"/processor*
    cp -r "$c/0.orig" "$c/0"
    # shellcheck disable=SC2086
    coarsen "$c/system/blockMeshDict" $3
    (cd "$c" && of blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
    if [ -f "$c/system/setFieldsDict" ]; then
        (cd "$c" && of setFields > log.setFields 2>&1) || { echo "$1: setFields failed"; tail "$c/log.setFields"; exit 1; }
    fi
    fd -entry endTime -set "$4" "$c/system/controlDict"
    fd -entry deltaT -set "$5" "$c/system/controlDict"
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$6" "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 10 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" 2>/dev/null || true
    tightenSolvers "$c/system/fvSolution"
}

cases=()
declare -A extraFields=()
declare -A tol=()
declare -A alias=()
declare -A control=()

# Wave theories (static meshes): 10 steps of 0.01 s.
for spec in "stokesI 4 1 4" "stokesII 4 1 3" "stokesV 6 1 3" "cnoidal 6 1 3" "streamFunction 16 1 4" \
    "solitary 4 1 6" "solitaryGrimshaw 10 4 3" "solitaryMcCowan 10 4 3" "irregularMultiDirection 3 1 4"; do
    read -r name fx fy fz <<<"$spec"
    makeCase "$name" "$WAVES/$name" "$fx $fy $fz" 0.1 0.01 10
    cases+=("$name interFoam 0.1")
    control[$name]=waveProperties
done
# At t = 0.1 the velocities of these waves are still tiny (the ramp has barely
# started), so plain round-off is ~2e-8 of max |U| and max |phi|.
for name in stokesI stokesII stokesV cnoidal streamFunction solitaryMcCowan; do tol[$name]=1e-7; done
# The stream-function velocities come from Bjs/Ejs and uMean; waveHeight does
# not enter them.
control[streamFunction]=uMean

# Wave makers (moving meshes): 10 steps.
for spec in "waveMakerFlap 4 1 4 0.005 0.05" "waveMakerPiston 4 1 4 0.005 0.05" \
    "waveMakerMultiPaddleFlap 10 2 10 0.005 0.05" "waveMakerMultiPaddlePiston 10 2 10 0.005 0.05" \
    "waveMakerSolitary 5 1 2 0.01 0.1"; do
    read -r name fx fy fz dt tEnd <<<"$spec"
    makeCase "$name" "$WAVES/$name" "$fx $fy $fz" "$tEnd" "$dt" 10
    cases+=("$name interFoam $tEnd")
    extraFields[$name]="cellDisplacement pointDisplacement meshPhi"
    alias[$name]=3d
    control[$name]=waveMaker
done

# Mangroves (kEpsilon + the vegetation options), the zone next to the wave
# maker.
name=mangroveInteraction
makeCase "$name" "$WAVES/$name" "10 2 2" 0.05 0.005 10
cat > "$WORK/$name/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c0; type cellZoneSet; action new; source boxToCell; box (0 0 0) (1.2 0.55 0.5); }
);
DICT
(cd "$WORK/$name" && of topoSet > log.topoSet 2>&1) || { echo "$name: topoSet failed"; tail "$WORK/$name/log.topoSet"; exit 1; }
cases+=("$name interFoam 0.05")
extraFields[$name]="k epsilon nut"
control[$name]=mangroves

# interIsoFoam with a stream-function wave, once this build has interIsoFoam.
name=waveExampleStreamFunction
if "$BUILD/vela" -help 2>&1 | grep -w interIsoFoam >/dev/null; then
    makeCase "$name" "$TUT/multiphase/interIsoFoam/$name" "16 1 4" 0.05 0.005 10
    # Left-overs that OpenFOAM's interIsoFoam does not read either (-strict).
    for k in nAlphaCorr MULESCorr nLimiterIter solver smoother tolerance relTol; do
        fd -entry "solvers/\"alpha.water.*\"/$k" -remove "$WORK/$name/system/fvSolution"
    done
    cases+=("$name interIsoFoam 0.05")
    tol[$name]=1e-7
    control[$name]=uMean
else
    echo "$name: skipped (this build has no interIsoFoam)"
fi

# --- run and compare -----------------------------------------------------------
perturb() {  # case-dir kind
    python3 - "$1" "$2" <<'PY'
import re, sys
c, kind = sys.argv[1], sys.argv[2]
if kind == "waveProperties":
    p, pat, f = c + "/constant/waveProperties", r"(\n\s*waveHeights?\s+)(\(?[^;]*\)?);", 1.001
elif kind == "uMean":
    p, pat, f = c + "/constant/waveProperties", r"(\n\s*uMean\s+)([^;]*);", 1.001
elif kind == "waveMaker":
    p, pat, f = c + "/0/pointDisplacement", r"(\n\s*waveHeight\s+)([^;]*);", 1.001
else:
    p, pat, f = c + "/system/fvOptions", r"(\n\s*Cd\s+)([^;]*);", 1.01
s = open(p).read()
m = re.search(pat, s)
if not m:
    sys.exit("no entry to perturb in " + p)
# Every number except list sizes (an integer before "(").
g = m.group(2)
v = re.sub(r"[-+0-9.eE]+", lambda n: n.group(0) if re.match(r"\s*\(", g[n.end():])
           else repr(float(n.group(0)) * f), g)
open(p, "w").write(s[:m.start()] + m.group(1) + v + ";" + s[m.end():])
PY
}

fail=0
vela() {  # case-dir log-file [aliasing]
    VELA_EMULATE_V1912_ALIASING="${3:-}" "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name app tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    if [ -n "${VELA_SKIP_CASES:-}" ] && [[ $name =~ $VELA_SKIP_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    t=${tol[$name]:-1e-9}
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of "$app" > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" "${alias[$name]:-}" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name ($app, t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" p_rgh U phi alpha.water ${extraFields[$name]:-} || fail=1
    perturb "${v}_control" "${control[$name]}"
    vela "${v}_control" "${v}_control/log.vela" "${alias[$name]:-}" ||
        { echo "$name: control run failed"; tail -3 "${v}_control/log.vela"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" p_rgh U phi alpha.water ${extraFields[$name]:-} \
        > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ] || [ -n "${VELA_SKIP_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the wave height gives different bytes.
d="$WORK/stokesI_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/stokesI_vela" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 - "${d}ulp/constant/waveProperties" <<'PY'
import math, re, sys
p = sys.argv[1]
s = open(p).read()
m = re.search(r"(\n\s*waveHeight\s+)([^;]*);", s)
v = float(m.group(2))
open(p, "w").write(s[:m.start()] + m.group(1) + repr(math.nextafter(v, math.inf)) + ";" + s[m.end():])
PY
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (stokesI, 10 steps, binary output)"
files="U p_rgh alpha.water phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.1" && cat $files) <(cd "${d}2/0.1" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.1" && cat $files) <(cd "${d}ulp/0.1" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all wave validation gates passed"
