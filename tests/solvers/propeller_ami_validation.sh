#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of cyclicAMI on a snapped mesh: VelaCFD (the `vela`
# command) against a real OpenFOAM installation on the tutorial
# incompressible/pimpleFoam/RAS/propeller (copied at run time). The rotating
# zone's cylinder (sides and end caps) is snapped, so the two AMI sides
# have gaps and sharp edges: v1912's advancing-front walk decides which
# face pairs overlap (it counts some faces twice after its restart of
# poorly covered faces), and its face-area intersection works on its own
# face triangulation.
#
# Mesh: the tutorial's blockMesh/surfaceFeatureExtract/snappyHexMesh/
# renumberMesh/topoSet/createPatch run with OpenFOAM, every snappy level
# lowered by 2 (18,504 cells, AMI sides of 1,405 and 1,412 faces).
#
# Compared:
# - AMIWeights (-postProcess at time 0): the .dat (min/max/average weight
#   sums and neighbour counts of both sides) must be identical.
# - pimpleFoam with the rotating zone: 5 fixed steps of 2e-5 s, every
#   linear solver converged to 1e-14 (PCG/DIC for p and pcorr,
#   PBiCGStab/DILU otherwise), ASCII output with 17 digits; U, p, k,
#   epsilon, nut to 1e-8.
#
# Must-fail control: omega 158.1 instead of 158 in the VelaCFD copy.
#
# Also the rotatingFanInRoom tutorial (fan zone in a snapped room), one step.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/propeller_ami_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: propeller_ami_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS_CMP="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/RAS/propeller" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

# The Ubuntu/Debian v1912 package aborts whenever controlDict has
# `functions` (dictionary::digest); a preloaded stub returns a fixed digest.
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
c="$WORK/propeller"
rm -rf "${c:?}"
cp -r "$TUT/incompressible/pimpleFoam/RAS/propeller" "$c"
chmod -R u+w "$c"
mkdir -p "$c/constant/triSurface"
cp "$TUT/resources/geometry/propellerTip.obj.gz" "$c/constant/triSurface/"
python3 - "$c/system/snappyHexMeshDict" <<'PY'
import sys
f = sys.argv[1]
s = open(f).read()
for a, b in (("level       4;", "level       2;"), ("level       (4 4);", "level       (2 2);"),
             ("level       (4 5);", "level       (2 3);"), ("levels      ((1E15 3));", "levels      ((1E15 1));"),
             ("levels      ((1E15 4));", "levels      ((1E15 2));")):
    if a not in s:
        sys.exit("snappyHexMeshDict: '%s' not found" % a)
    s = s.replace(a, b)
open(f, "w").write(s)
PY
(
    cd "$c"
    blockMesh > log.blockMesh 2>&1
    surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
    renumberMesh -overwrite > log.renumberMesh 2>&1
    rm -rf 0
    topoSet -dict system/createInletOutletSets.topoSetDict > log.topoSet 2>&1
    createPatch -overwrite > log.createPatch 2>&1
    cp -r 0.orig 0
) || { echo "meshing failed"; exit 1; }
# v1912 (Debian) has no #includeFunc; the tutorial's other function
# objects are not part of this gate.
sed -i '/#includeFunc/d; /#include "surfaces"/d; /#include "forces"/d' "$c/system/controlDict"

fail=0
# 1. AMI weights at time 0.
a="$WORK/propeller_weights"
rm -rf "${a:?}" "${a}_vela"
cp -r "$c" "$a"
cp -r "$c" "${a}_vela"
(cd "$a" && LD_PRELOAD="$PRELOAD" pimpleFoam -postProcess -time 0 > log.of 2>&1) ||
    { echo "OpenFOAM AMIWeights failed"; tail "$a/log.of"; exit 1; }
"$BUILD/vela" -strict -postProcess -time 0 -case "${a}_vela" > "${a}_vela/log.vela" 2>&1 ||
    { echo "vela AMIWeights failed"; tail -20 "${a}_vela/log.vela"; exit 1; }
wa="$a/postProcessing/AMIWeights/0/AMIWeights.dat"
wb="${a}_vela/postProcessing/AMIWeights/0/AMIWeights.dat"
if [ -s "$wa" ] && cmp -s "$wa" "$wb"; then
    echo "  AMIWeights.dat: identical ($(tail -1 "$wa" | cut -f4-9 | tr '\t' ' '))"
else
    echo "  AMIWeights.dat: DIFFERS"
    diff "$wa" "$wb" || true
    fail=1
fi

# 2. Five steps of the rotating case.
cd_=$c/system/controlDict
sed -i '/#include "AMIWeights"/d' "$cd_"
fd -entry deltaT -set 2e-5 "$cd_"
fd -entry endTime -set 1e-4 "$cd_"
fd -entry adjustTimeStep -set no "$cd_"
fd -entry writeControl -set timeStep "$cd_"
fd -entry writeInterval -set 5 "$cd_"
fd -entry writeFormat -set ascii "$cd_"
fd -entry writePrecision -set 17 "$cd_"
fv=$c/system/fvSolution
tight="tolerance 1e-14; relTol 0; maxIter 5000;"
fd -entry 'solvers/"pcorr.*"' -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry solvers/pFinal -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry 'solvers/"(U|k|epsilon)"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry 'solvers/"(U|k|epsilon)Final"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
v="$WORK/propeller_vela"
rm -rf "${v:?}" "${v}_control"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
fd -entry omega -set 158.1 "${v}_control/constant/dynamicMeshDict"
(cd "$c" && pimpleFoam > log.of 2>&1) || { echo "pimpleFoam failed"; tail "$c/log.of"; exit 1; }
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail -20 "$v/log.vela"; exit 1; }
echo "-- t = 0.0001"
python3 "$FIELDS_CMP" "$v/0.0001" "$c/0.0001" 1e-8 U p k epsilon nut || fail=1

"$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$FIELDS_CMP" "${v}_control/0.0001" "$c/0.0001" 1e-8 U p > "${v}_control/compare.txt" 2>&1; then
    echo "  must-fail control (omega 158.1): PASSED the comparison, so the gate cannot see the change"
    cat "${v}_control/compare.txt"
    fail=1
else
    echo "  must-fail control (omega 158.1): detected (as required)"
fi

# 3. rotatingFanInRoom (pimpleFoam/RAS): kOmegaSST, a fan zone rotating
# inside a snapped room (cyclicAMI between them), the tutorial's own mesh
# (Allrun.pre with OpenFOAM, 134,820 cells). One fixed step of 2e-4 s,
# solvers to 1e-11 (GAMG stalls near 2e-13 on this mesh), U, p, k, omega,
# nut, phi to 1e-7 (omega is bounded in some cells; ~1e-8 observed).
# Must-fail control: omega 10.01 instead of 10.
r="$WORK/rotatingFanInRoom"
rm -rf "${r:?}" "${r}_vela" "${r}_vela_control"
cp -r "$TUT/incompressible/pimpleFoam/RAS/rotatingFanInRoom" "$r"
chmod -R u+w "$r"
(
    cd "$r"
    surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1
    blockMesh > log.blockMesh 2>&1
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1
    rm -rf 0
    renumberMesh -overwrite > log.renumberMesh 2>&1
    createPatch -overwrite > log.createPatch 2>&1
    cp -r 0.orig 0
) || { echo "rotatingFanInRoom meshing failed"; exit 1; }
rc=$r/system/controlDict
fd -entry endTime -set 2e-4 "$rc"
fd -entry adjustTimeStep -set no "$rc"
fd -entry writeControl -set timeStep "$rc"
fd -entry writeInterval -set 1 "$rc"
fd -entry writeFormat -set ascii "$rc"
fd -entry writePrecision -set 17 "$rc"
sed -i -E 's/(tolerance\s+)[^;]+;/\11e-11;/g; s/(relTol\s+)[^;]+;/\10;/g' "$r/system/fvSolution"
cp -r "$r" "${r}_vela"
cp -r "$r" "${r}_vela_control"
fd -entry omega -set 10.01 "${r}_vela_control/constant/dynamicMeshDict"
(cd "$r" && pimpleFoam > log.of 2>&1) || { echo "pimpleFoam (rotatingFanInRoom) failed"; tail "$r/log.of"; exit 1; }
"$BUILD/vela" -strict -case "${r}_vela" > "${r}_vela/log.vela" 2>&1 ||
    { echo "vela (rotatingFanInRoom) failed"; tail -20 "${r}_vela/log.vela"; exit 1; }
echo "-- rotatingFanInRoom, t = 0.0002"
python3 "$FIELDS_CMP" "${r}_vela/0.0002" "$r/0.0002" 1e-7 U p k omega nut phi || fail=1
"$BUILD/vela" -strict -case "${r}_vela_control" > "${r}_vela_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
if python3 "$FIELDS_CMP" "${r}_vela_control/0.0002" "$r/0.0002" 1e-7 U p > "${r}_vela_control/compare.txt" 2>&1; then
    echo "  must-fail control (omega 10.01): PASSED the comparison, so the gate cannot see the change"
    cat "${r}_vela_control/compare.txt"
    fail=1
else
    echo "  must-fail control (omega 10.01): detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "propeller cyclicAMI validation: FAILED"
    exit 1
fi
echo "propeller cyclicAMI validation: PASSED"
