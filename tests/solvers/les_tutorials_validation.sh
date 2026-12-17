#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for v1912 incompressible/pimpleFoam/LES tutorials that use
# SpalartAllmarasIDDES and the DEShybrid scheme, on coarser meshes.
#
# periodicHill (40 x 32 x 16 blocks instead of 200 x 160 x 80):
#   steadyState  simpleFoam, Spalart-Allmaras RAS, meanVelocityForce on a
#                topoSet cellZone, cyclic in x and z, 3 iterations;
#   transient    pimpleFoam, SpalartAllmarasIDDES (IDDESDelta with hmax
#                maxDeltaxyzCubeRoot) and the DEShybrid convection scheme
#                for U, 5 steps from OpenFOAM's steadyState result.
# The tutorial's limitedLinear on nuTilda branches on round-off from the
# uniform start (2.7e-2 apart after 3 iterations, neither code wrong), so
# steadyState runs nuTilda with upwind. On this coarse mesh the tutorial's
# DEShybrid coefficients give sigma = 1 everywhere (pure linearUpwind), so
# transient also runs with CDES 0.02, where sigma varies between 0 and 1 and
# the result differs by about 1e-2 from both pure schemes.
#
# Its blockMeshDict computes the edges with #codeStream, which OpenFOAM
# cannot compile here: Vela's blockMesh writes the mesh both codes use.
#
# surfaceMountedCube fullCase (19800 cells instead of 1.6M): OpenFOAM's
# initChannel (boundaryFoam, 2000 iterations) writes the inlet boundaryData
# as the Allrun does; then 5 pimpleFoam steps of the tutorial
# (turbulentDFSEMInlet U, timeVaryingMappedFixedValue nuTilda, leastSquares
# gradients, IDDES with DEShybrid). The tutorial's `nCOrrectors` typo
# (v1912 ignores it, so nCorrectors is 1) is removed for -strict. The inlet
# nuTilda starts from its `value` entry until the first update of its
# boundary coefficients, which v1912 makes before grad(nuTilda) and the
# diffusivity (the right-hand side of the equation is built first).
# Linear solvers are tightened (1e-12, relTol 0); each comparison has a
# must-fail control (viscosity x 1.001).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/les_tutorials_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: les_tutorials_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/LES/periodicHill" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
PH="$TUT/incompressible/pimpleFoam/LES/periodicHill"
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's OpenFOAM v1912 aborts in functionObjectList::read() on its SHA1
# stream: initChannel's surfaces function object needs a library returning
# a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

fd() { foamDictionary "$@" >/dev/null; }
tight() {  # case: every solver dictionary
    local c=$1 k
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
newCase() {  # src dst
    rm -rf "${2:?}"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
}
times() {  # case startTime endTime
    local c=$1
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry startTime -set "$2" "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry purgeWrite -set 0 "$c/system/controlDict"
    sed -i '/^functions/,$d' "$c/system/controlDict"
}

fail=0
compareCase() {  # name application time fields...
    local name=$1 app=$2 t=$3
    shift 3
    local c="$WORK/$name" v="$WORK/${name}_vela" k="$WORK/${name}_control"
    rm -rf "$v" "$k"
    cp -r "$c" "$v"
    cp -r "$c" "$k"
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    echo "== $name (vela as $app, t = $t)"
    if ! "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1; then
        echo "  vela failed"; tail "$v/log.vela"; fail=1; return
    fi
    python3 "$HERE/compare_fields.py" "$v/$t" "$c/$t" 1e-7 "$@" || fail=1
    local a b
    a=$(grep -E "^Time =" "$v/log.vela" || true)
    b=$(grep -E "^Time =" "$c/log.$app" || true)
    if [ "$a" = "$b" ]; then echo "  time steps: identical"; else echo "  time steps: DIFFER"; fail=1; fi
    python3 "$HERE/perturb_nu.py" "$k" 1.001
    if ! "$BUILD/vela" -strict -case "$k" > "$k/log.vela" 2>&1; then
        echo "  control run failed"; fail=1; return
    fi
    if python3 "$HERE/compare_fields.py" "$k/$t" "$c/$t" 1e-7 "$@" > "$k/compare.txt"; then
        echo "  must-fail control: PASSED the comparison"; cat "$k/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}

# --- steadyState ---------------------------------------------------------------
c="$WORK/steadyState"
newCase "$PH/steadyState" "$c"
sed -i 's/(200 160 80)/(40 32 16)/' "$c/system/blockMeshDict"
"$BUILD/vela" blockMesh -case "$c" > "$c/log.blockMesh" 2>&1 || { echo "vela blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
(cd "$c" && topoSet > log.topoSet 2>&1) || { echo "topoSet failed"; tail "$c/log.topoSet"; exit 1; }
times "$c" 0 3
sed -i 's/div(phi,nuTilda) Gauss limitedLinear 1;/div(phi,nuTilda) Gauss upwind;/' "$c/system/fvSchemes"
grep -q "div(phi,nuTilda) Gauss upwind;" "$c/system/fvSchemes" || { echo "steadyState: nuTilda scheme not found"; exit 1; }
tight "$c"
compareCase steadyState simpleFoam 3 U p phi nuTilda nut

# --- transient -----------------------------------------------------------------
# From OpenFOAM's steadyState iteration 3, 5 steps of 1e-4 s.
transient() {  # name CDES
    local c="$WORK/$1"
    newCase "$PH/transient" "$c"
    cp -r "$WORK/steadyState/constant/polyMesh" "$c/constant/"
    cp -r "$WORK/steadyState/3" "$c/3"
    rm -rf "$c/3/uniform"
    times "$c" 3 3.0005
    tight "$c"
    if [ "$2" != tutorial ]; then
        python3 - "$c/system/fvSchemes" "$2" <<'EOF'
import re
import sys
p, cdes = sys.argv[1], sys.argv[2]
s = open(p).read()
s, n = re.subn(r"(DEShybrid\s+linear\s+(?://[^\n]*)?\s*linearUpwind grad\(U\)\s+(?://[^\n]*)?\s*hmax\s+)0\.65", r"\g<1>" + cdes, s)
if n != 1:
    sys.exit("DEShybrid CDES not found")
open(p, "w").write(s)
EOF
    fi
}
transient transient tutorial
compareCase transient pimpleFoam 3.0005 U p phi nuTilda nut
transient transientBlended 0.02
compareCase transientBlended pimpleFoam 3.0005 U p phi nuTilda nut

# --- surfaceMountedCube --------------------------------------------------------
SMC="$TUT/incompressible/pimpleFoam/LES/surfaceMountedCube"
ch="$WORK/initChannel"
newCase "$SMC/initChannel" "$ch"
(cd "$ch" && blockMesh > log.blockMesh 2>&1 && LD_PRELOAD="$PRELOAD" boundaryFoam > log.boundaryFoam 2>&1) ||
    { echo "initChannel failed"; tail "$ch/log.boundaryFoam"; exit 1; }
c="$WORK/surfaceMountedCube"
newCase "$SMC/fullCase" "$c"
d="$ch/postProcessing/surfaces/inlet"
tc=$(foamListTimes -case "$ch" -latestTime)
mkdir -p "$c/constant/boundaryData/inlet/0"
cp "$d/points" "$c/constant/boundaryData/inlet/"
for f in turbulenceProperties:R turbulenceProperties:L turbulenceProperties:nuTilda U; do
    cp "$d/$tc/$f" "$c/constant/boundaryData/inlet/0/${f#turbulenceProperties:}"
done
sed -i -e 's/^nx1 .*/nx1         10;/' -e 's/^nx2 .*/nx2         10;/' -e 's/^nx3 .*/nx3         20;/' \
    -e 's/^ny1 .*/ny1         8;/' -e 's/^nz2 .*/nz2         10;/' "$c/system/blockMeshDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "surfaceMountedCube: blockMesh failed"; exit 1; }
grep -q nCOrrectors "$c/system/fvSolution" && sed -i '/nCOrrectors/d' "$c/system/fvSolution"
times "$c" 0 0.01
tight "$c"
compareCase surfaceMountedCube pimpleFoam 0.01 U p phi nuTilda nut

if [ $fail -ne 0 ]; then echo "LES tutorials validation: FAILED"; exit 1; fi
echo "LES tutorials validation: all cases match OpenFOAM"
