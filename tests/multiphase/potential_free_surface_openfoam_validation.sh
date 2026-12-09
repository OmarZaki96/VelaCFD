#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for potentialFreeSurfaceFoam: VelaCFD (`vela`) against a
# real OpenFOAM v1912 potentialFreeSurfaceFoam on the oscillatingBox
# tutorial (blockMesh + topoSet + subsetMesh: a box oscillating in a
# free-surface tank; waveSurfacePressure on p_gh, the
# pressureInletOutletParSlipVelocity free surface and the
# fixedNormalInletOutletVelocity box, driven by a scale(sine, linearRamp)
# Function1):
#   oscillatingBox            PISO as the tutorial (no momentum predictor,
#                             2 correctors), the ramp shortened to 0.05 s so
#                             that the box moves within the run
#   oscillatingBoxPimple      momentum predictor, 2 outer correctors
#   oscillatingBoxBackward    backward ddt (U and the wave height)
#   oscillatingBoxTangential  fixTangentialInflow yes
#   oscillatingBoxRAS         kEpsilon with wall functions
#   oscillatingBoxTutorial    the tutorial's own settings (GAMG, converged
#                             fully; maxCo 0.4 time-step control, the full
#                             10 s ramp, its forces and faceZone
#                             surfaceFieldValue function objects) for 0.5 s;
#                             the time-step sequence must be identical
# The strict cases tighten the linear solvers (PCG/smoothSolver to 1e-15,
# relTol 0) and compare p, U, phi (and the turbulence fields) to 1e-9 of
# their largest reference values, and the wave height zeta on the free
# surface to 1e-9; the codes agree to about 1e-12. p_gh is not compared on
# its own: it is p - g.C, solved from the hydrostatic start down to ~1e-6,
# so its round-off floor (~1e-13 absolute) is large relative to its own
# size. The tutorial case is held to 1e-8.
# VelaCFD runs with -strict.
#
# Must-fail controls: each strict comparison is repeated with the box's
# oscillation amplitude raised by 0.1% in the VelaCFD copy, and must FAIL.
# A determinism gate runs oscillatingBox twice with binary output and
# requires identical bytes; its control changes the amplitude by one unit in
# the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/potential_free_surface_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: potential_free_surface_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v potentialFreeSurfaceFoam >/dev/null || { echo "OpenFOAM is not sourced (potentialFreeSurfaceFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/potentialFreeSurfaceFoam/oscillatingBox" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v potentialFreeSurfaceFoam), tutorials: $TUT, work dir: $WORK"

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

# The mesh (blockMesh, topoSet, subsetMesh), made once.
MESH="$WORK/mesh"
rm -rf "$MESH"
cp -r "$TUT/multiphase/potentialFreeSurfaceFoam/oscillatingBox" "$MESH"
chmod -R u+w "$MESH"
(cd "$MESH" && of blockMesh > log.blockMesh 2>&1 && of topoSet > log.topoSet 2>&1 &&
    of subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1) ||
    { echo "mesh generation failed"; tail "$MESH"/log.*; exit 1; }

# strictCase dst endTime deltaT
strictCase() {
    local c=$1
    rm -rf "$c"
    mkdir -p "$c"
    cp -r "$MESH/constant" "$MESH/system" "$c/"
    cp -r "$MESH/0.orig" "$c/0"
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry deltaT -set "$3" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 10 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    for k in p_gh p_ghFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    for k in U UFinal; do
        fd -entry "solvers/$k" -set \
            '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
    done
    # The ramp of the box velocity: 0.05 s instead of 10 s.
    fd -entry boundaryField/floatingObject/normalVelocity/uniformValue/scale/duration -set 0.05 "$c/0/U"
}

cases=()
declare -A extraFields=()
declare -A tol=()

c="$WORK/oscillatingBox"
strictCase "$c" 0.05 0.001
cases+=("oscillatingBox 0.05")

c="$WORK/oscillatingBoxPimple"
strictCase "$c" 0.03 0.001
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=("oscillatingBoxPimple 0.03")

c="$WORK/oscillatingBoxBackward"
strictCase "$c" 0.03 0.001
fd -entry ddtSchemes/default -set backward "$c/system/fvSchemes"
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
cases+=("oscillatingBoxBackward 0.03")

# The box also moves sideways, so that every face of it has a clear inflow
# or outflow: with the tutorial's vertical motion the side faces carry
# round-off fluxes (+-1e-26) whose sign, which decides inflow, is chaotic.
c="$WORK/oscillatingBoxTangential"
strictCase "$c" 0.03 0.001
fd -entry boundaryField/floatingObject/fixTangentialInflow -set yes "$c/0/U"
fd -entry boundaryField/floatingObject/normalVelocity/uniformValue/value/scale -set "(0.5 1 0)" "$c/0/U"
cases+=("oscillatingBoxTangential 0.03")

c="$WORK/oscillatingBoxRAS"
strictCase "$c" 0.03 0.001
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
fd -entry RAS -add '{ RASModel kEpsilon; turbulence on; printCoeffs on; }' "$c/constant/turbulenceProperties"
turbField() {  # name dimensions internal wall-entry free-surface-entry
    cat > "$c/0/$1" <<FIELD
FoamFile { version 2.0; format ascii; class volScalarField; object $1; }
dimensions $2;
internalField uniform $3;
boundaryField
{
    freeSurface { $5 }
    walls { $4 }
    floatingObject { $4 }
    frontAndBack { type empty; }
}
FIELD
}
turbField k "[0 2 -2 0 0 0 0]" 1e-4 "type kqRWallFunction; value uniform 1e-4;" \
    "type inletOutlet; inletValue uniform 1e-4; value uniform 1e-4;"
turbField epsilon "[0 2 -3 0 0 0 0]" 1e-4 "type epsilonWallFunction; value uniform 1e-4;" \
    "type inletOutlet; inletValue uniform 1e-4; value uniform 1e-4;"
turbField nut "[0 2 -1 0 0 0 0]" 0 "type nutkWallFunction; value uniform 0;" "type calculated; value uniform 0;"
fd -entry 'divSchemes/div(phi,k)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -add 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'solvers/"(k|epsilon).*"' -add \
    '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=("oscillatingBoxRAS 0.03")
extraFields[oscillatingBoxRAS]="k epsilon nut"

# The tutorial's settings: GAMG (tightened to converge fully, so that the
# comparison does not depend on agglomeration paths), maxCo 0.4 time-step
# control, the full 10 s ramp, and its function objects (forces on the box,
# the faceZone average of zeta).
c="$WORK/oscillatingBoxTutorial"
rm -rf "$c"
mkdir -p "$c"
cp -r "$MESH/constant" "$MESH/system" "$c/"
cp -r "$MESH/0.orig" "$c/0"
fd -entry endTime -set 0.5 "$c/system/controlDict"
fd -entry writeInterval -set 0.1 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
# writeTotalArea is not a v1912 surfaceFieldValue keyword (writeArea is):
# OpenFOAM ignores it, -strict would report it.
fd -entry functions/poolHeight/writeTotalArea -remove "$c/system/controlDict"
for k in p_gh p_ghFinal; do
    fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 1000 "$c/system/fvSolution"
done
# No momentum predictor: U is never solved, and OpenFOAM never reads its
# solver entries (-strict would report them).
fd -entry solvers/U -remove "$c/system/fvSolution"
fd -entry solvers/UFinal -remove "$c/system/fvSolution"
cases+=("oscillatingBoxTutorial 0.5")
tol[oscillatingBoxTutorial]=1e-8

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

# --- run and compare -----------------------------------------------------------
fields="p U phi"
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
amplitude='s/amplitude   *0\.025;/amplitude 0.025025;/'
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    t=${tol[$name]:-1e-9}
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of potentialFreeSurfaceFoam > log.potentialFreeSurfaceFoam 2>&1) ||
        { echo "$name: potentialFreeSurfaceFoam failed"; tail "$c/log.potentialFreeSurfaceFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (potentialFreeSurfaceFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run potentialFreeSurfaceFoam"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" $fields ${extraFields[$name]:-} || fail=1
    zetaCompare "$v/$tEnd" "$c/$tEnd" "$t" || fail=1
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
    b=$(grep -E "^deltaT|^Time =" "$c/log.potentialFreeSurfaceFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: the box amplitude x 1.001.
    sed -i "$amplitude" "${v}_control/0/U"
    if cmp -s "${v}_control/0/U" "$c/0/U"; then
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
d="$WORK/oscillatingBox_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/oscillatingBox_vela" "$d$k"
    rm -rf "$d$k"/0.0* "$d$k"/log.*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.05 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/amplitude   *0\.025;/amplitude 0.025000000000000005;/' "${d}ulp/0/U"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (oscillatingBox, 50 steps, binary output)"
files="U p_gh p phi zeta"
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
echo "== all potentialFreeSurfaceFoam validation gates passed"
