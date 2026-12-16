#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# pimpleFoam LES vortexShed (v1912 tutorial) against OpenFOAM v1912: flow
# past a cylinder with SpalartAllmarasDDES (vanDriest delta), and the
# tutorial's function objects run from the first step:
#
#   fieldMinMax, Curle (backward ddt of the cylinder force), surfaces
#   (cuttingPlane, ensight binary, collated), forces with writeFields and
#   patchProbes of p, forces:force and Curle on the cylinder
#
# The tutorial is run unchanged (-strict) except: 3 steps written every
# step, the function objects start at 0, ascii fields with 17 digits and
# every linear solver converged to 1e-13/1e-14. Fields of every step agree
# to 1e-8; the postProcessing tables (forces, minMax, probes, including the
# Curle probe file that v1912 opens in 1e-05/ when the field first appears),
# the boundary values of forces:force, forces:moment and Curle to 1e-8;
# the EnSight surface to 1e-6 (Float32 values).
# Must-fail control: nu changed by 0.1%.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/vortex_shed_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: vortex_shed_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/LES/vortexShed" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

# The function objects make Ubuntu's OpenFOAM v1912 abort in
# functionObjectList::read() (dictionary::digest() fails on its SHA1
# stream), so pimpleFoam preloads a library returning a fixed digest.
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

c="$WORK/vortexShed"
v="${c}_vela"
rm -rf "${c:?}" "${v:?}" "${v:?}_control"
cp -r "$TUT/incompressible/pimpleFoam/LES/vortexShed" "$c"
chmod -R u+w "$c"
rm -f "$c/Allrun" "$c/Allclean"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
cp -r "$c/0.orig" "$c/0"
for e in "endTime 3e-5" "writeInterval 1" "writeFormat ascii" "writePrecision 17" "runTimeModifiable false"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
sed -i 's/timeStart *0\.1;/timeStart 0;/' "$c/system/controlDict"
grep -q "timeStart 0;" "$c/system/controlDict" || { echo "timeStart not found in the tutorial's controlDict"; exit 1; }
for s in p pFinal; do
    fd -entry "solvers/$s" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
done
for s in '"(U|nuTilda)"' '"(U|nuTilda)Final"'; do
    fd -entry "solvers/$s" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
done
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
fd -entry nu -set 2.002e-05 "${v}_control/constant/transportProperties"

(cd "$c" && LD_PRELOAD="$PRELOAD" pimpleFoam > log.pimpleFoam 2>&1) ||
    { echo "pimpleFoam failed"; tail -40 "$c/log.pimpleFoam"; exit 1; }
"$BUILD/vela" -case "$v" -strict > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }

fields="U p nuTilda nut phi Curle forces:force forces:moment"
check() {  # <vela case>
    local ok=0
    # Curle at the first step is zero (p's old times are copies): v1912
    # writes round-off around 1e-35, VelaCFD a uniform 0.
    python3 "$COMPARE" "$1/1e-05" "$c/1e-05" 1e-8 ${fields/Curle /} || ok=1
    for t in 2e-05 3e-05; do
        python3 "$COMPARE" "$1/$t" "$c/$t" 1e-8 $fields || ok=1
    done
    python3 "$HERE/compare_postprocessing.py" "$1" "$c" 1e-8 --time 3e-05 \
        --patch-fields forces:force forces:moment Curle || ok=1
    python3 "$HERE/compare_ensight.py" "$1/postProcessing/cuttingPlane" "$c/postProcessing/cuttingPlane" 1e-6 || ok=1
    return $ok
}

fail=0
echo "== vortexShed (pimpleFoam SpalartAllmarasDDES, 3 steps, function objects)"
check "$v" || fail=1

"$BUILD/vela" -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if check "${v}_control" > "${v}_control/compare.txt" 2>&1; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see nu"
    fail=1
elif grep -q FAILED "${v}_control/compare.txt"; then
    echo "  must-fail control: detected (as required)"
else
    echo "  must-fail control: the comparison crashed"
    cat "${v}_control/compare.txt"
    fail=1
fi

if [ "$fail" -ne 0 ]; then
    echo "FAILED"
    exit 1
fi
echo "vortexShed matches OpenFOAM"
