#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Function objects on the mass flux rhoPhi that the v1912 VOF solvers
# register (the waterChannel tutorial sums it on its inlet, outlet and
# atmosphere patches): surfaceFieldValue sumMag and max of rhoPhi (and
# phi; the plain sum is round-off, as the box is closed elsewhere) on the open atmosphere patch, against OpenFOAM v1912, on
#   damBreak         interFoam, laminar damBreak tutorial
#   damBreak4phase   multiphaseInterFoam, laminar damBreak4phase tutorial
#   damBreakRAS      interFoam, RAS (kEpsilon) damBreak tutorial
# and forces/forceCoeffs on lowerWall in the interFoam cases (p in Pa, the
# mixture rho*nuEff; rho rho and rho rhoInf).
# The postProcessing/ files are compared (1e-8 of the largest value in each
# row). Must-fail control: the VelaCFD copy of damBreak has water 0.1%
# heavier, and its comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/vof_function_objects_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: vof_function_objects_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interFoam >/dev/null || { echo "OpenFOAM is not sourced (interFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../functionObjects/compare_postprocessing.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ] &&
        [ -d "$d/multiphase/multiphaseInterFoam/laminar/damBreak4phase" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v interFoam), tutorials: $TUT, work dir: $WORK"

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

functions='{
    atmosphereSum { type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; log true;
        writeFields false; regionType patch; name atmosphere; operation sumMag; fields (rhoPhi phi); }
    atmosphereMax { type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep;
        writeFields false; regionType patch; name atmosphere; operation max; fields (rhoPhi); }
}'

# interFoam: also forces with the field rho and forceCoeffs with rhoInf.
interFunctions="${functions%\}}"'
    wallForces { type forces; libs (forces); patches (lowerWall); rho rho; CofR (0.1 0.05 0);
        writeControl timeStep; log on; }
    wallCoeffs { type forceCoeffs; libs (forces); patches (lowerWall); rho rhoInf; rhoInf 1000;
        CofR (0.1 0.05 0); liftDir (0 1 0); dragDir (1 0 0); pitchAxis (0 0 1); magUInf 1;
        lRef 0.5; Aref 0.01; pRef 1e5; writeControl timeStep; log on; }
}'

# tutorial dst [alpha field with a .orig copy...]: mesh, setFields, 20 steps of 1 ms, tight solvers.
makeCase() {
    local tut=$1 c=$2
    shift 2
    rm -rf "$c" "${c}_vela"
    cp -r "$TUT/multiphase/$tut" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    for a in "$@"; do cp "$c/0/$a.orig" "$c/0/$a"; done
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    sed -i '/#sinclude/d' "$c/system/controlDict"
    for kv in "endTime 0.02" "deltaT 0.001" "adjustTimeStep no" "writeControl timeStep" "writeInterval 20" \
        "writePrecision 12"; do
        fd -entry "${kv%% *}" -set "${kv#* }" "$c/system/controlDict"
    done
    local f=${FUNCS:-$functions}
    fd -entry functions -set "$f" "$c/system/controlDict" 2>/dev/null ||
        fd -entry functions -add "$f" "$c/system/controlDict"
    # The tutorials' solvers, converged.
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2>/dev/null); do
        fd -entry "solvers/$k/tolerance" -set 1e-13 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    cp -r "$c" "${c}_vela"
}

fail=0
run() {  # case solver
    local c=$1 solver=$2
    (cd "$c" && of "$solver" > "log.$solver" 2>&1) || { echo "$solver failed in $c"; tail "$c/log.$solver"; exit 1; }
    (cd "${c}_vela" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in ${c}_vela"; tail "${c}_vela/log.vela"; exit 1; }
    echo "== $(basename "$c") ($solver)"
    python3 "$COMPARE" "${c}_vela" "$c" 1e-8 || fail=1
}

c="$WORK/damBreak"
FUNCS=$interFunctions makeCase interFoam/laminar/damBreak/damBreak "$c" alpha.water
rm -rf "${c}_control" && cp -r "${c}_vela" "${c}_control"
sed -i 's/rho *\[1 -3 0 0 0 0 0\] *1000;/rho [1 -3 0 0 0 0 0] 1001;/; s/^\( *rho *\)1000;/\11001;/' \
    "${c}_control/constant/transportProperties"
run "$c" interFoam

c="$WORK/damBreakRAS"
FUNCS=$interFunctions makeCase interFoam/RAS/damBreak/damBreak "$c" alpha.water
run "$c" interFoam

c="$WORK/damBreak4phase"
makeCase multiphaseInterFoam/laminar/damBreak4phase "$c"
run "$c" multiphaseInterFoam

c="$WORK/damBreak"
(cd "${c}_control" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in ${c}_control"; exit 1; }
if python3 "$COMPARE" "${c}_control" "$c" 1e-8 > "${c}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see rhoPhi"
    cat "${c}_control/compare.txt"
    fail=1
else
    echo "  must-fail control: detected (as required)"
fi
if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== VOF function object validation passed"
