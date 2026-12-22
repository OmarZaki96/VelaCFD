#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# simpleFoam bump2D (v1912 tutorial) against OpenFOAM v1912:
#
#   bumpPhitF  kEpsilonPhitF with epsilonWallFunction lowReCorrection on
#              the bump (cells below yPlusLam take
#              epsilon = 2 k nu/y^2 and no wall production), 3 iterations;
#              the tutorial's pressure function object writes Cp (mode
#              staticCoeff with U UInf, which v1912 never reads)
#
# The mesh is made by `vela blockMesh` for both codes: the blockMeshDict
# computes its vertices with #codeStream, which OpenFOAM refuses to compile
# as root (CI containers).
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest value of the reference. The wall-cell epsilon
# (~1e7) sets the solvers' residual scale, so the interior epsilon, and phit
# and f with it, carry ~1e-9 solver differences that grow past 1e-8 after a
# few more iterations (also with lowReCorrection off): 3 iterations.
# Must-fail control: lowReCorrection off on the bump.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/bump2d_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: bump2d_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/bump2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

# The tutorial has a function object: Ubuntu's OpenFOAM v1912 aborts in
# functionObjectList::read() (dictionary::digest() fails on its SHA1
# stream), so simpleFoam preloads a library returning a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

c="$WORK/bumpPhitF"
v="${c}_vela"
rm -rf "${c:?}" "${v:?}" "${v:?}_control"
cp -r "$TUT/incompressible/simpleFoam/bump2D" "$c"
chmod -R u+w "$c"
rm -f "$c/Allrun" "$c/Allclean"
sed 's/RAS_MODEL/kEpsilonPhitF/' "$c/constant/turbulenceProperties.template" > "$c/constant/turbulenceProperties"
for e in "endTime 3" "writeInterval 3" "purgeWrite 0" "writePrecision 17" "runTimeModifiable false"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
# Every solver to 1e-14 (PCG for p).
fd -entry solvers/p -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|epsilon|omega|nuTilda|phit)"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
fd -entry solvers/f -set '{ solver PBiCGStab; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
foamDictionary -entry SIMPLE/residualControl -remove "$c/system/fvSolution" >/dev/null 2>&1 || true
"$BUILD/vela" blockMesh -case "$c" > "$c/log.blockMesh" 2>&1 || { echo "vela blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
fd -entry boundaryField/bump/lowReCorrection -set off "${v}_control/0/epsilon"

(cd "$c" && LD_PRELOAD="$PRELOAD" simpleFoam > log.simpleFoam 2>&1) || { echo "simpleFoam failed"; tail -40 "$c/log.simpleFoam"; exit 1; }
fields="U p k epsilon phit f nut Cp"
fail=0
"$BUILD/vela" -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
echo "== bumpPhitF (simpleFoam kEpsilonPhitF, iteration 3)"
python3 "$COMPARE" "$v/3" "$c/3" 1e-8 $fields || fail=1
"$BUILD/vela" -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$COMPARE" "${v}_control/3" "$c/3" 1e-8 $fields > "${v}_control/compare.txt" 2>&1; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see lowReCorrection"
    cat "${v}_control/compare.txt"
    fail=1
elif grep -q FAILED "${v}_control/compare.txt"; then
    echo "  must-fail control (lowReCorrection off on the bump): detected (as required)"
else
    echo "  must-fail control: the comparison did not run"
    cat "${v}_control/compare.txt"
    fail=1
fi
if [ "$fail" = 0 ]; then echo "== bump2D passed"; else echo "== FAILED"; exit 1; fi
