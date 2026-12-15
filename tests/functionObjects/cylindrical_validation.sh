#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Function objects in cylindrical coordinates against OpenFOAM v1912, on the
# simpleFoam pipeCyclic tutorial (a 90-degree pipe sector, cyclicAMI sides,
# a swirling inlet, k-epsilon):
#   fieldCoordinateSystemTransform with a cylindrical coordinate system (U
#   in radial, tangential and axial components, a rotation per cell centre
#   and boundary face centre), momentum with `cylindrical true` (angular
#   momentum, executed every 10 iterations; writePosition writes the
#   momentum:cyl_r/theta/z fields) and timeInfo with perTimeStep.
#
#   pipeCyclic      the tutorial's function objects, 20 iterations (upwind
#                   convection)
#   pipeCyclicAxes  origin (0 0.02 0.01), axes rotation (e3 and e1) for the
#                   transform, and momentum with rhoRef 2
#
# The tutorial's inlet is a codedFixedValue (OpenFOAM refuses dynamic code
# when run as root): it is replaced by the same values, computed from the
# face centres. The mesh is OpenFOAM's (blockMesh, topoSet, refineHexMesh).
# All linear solves converge to 1e-14. The momentum file (both rows, header
# with origin and axis), the transformed U, cyl_r, cyl_theta and cyl_z
# (internal and boundary values) must agree to 1e-9; timeInfo's header
# must be the same. Must-fail controls: nu changed by 0.1% (pipeCyclic);
# the transform's origin moved by 1e-4 (pipeCyclicAxes).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/cylindrical_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cylindrical_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pipeCyclic" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

# OpenFOAM v1912 on Ubuntu 24.04 needs the digest shim for function objects
# (see tests/functionObjects/openfoam_validation.sh).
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

base="$WORK/pipeCyclic"
rm -rf "$base" && cp -r "$TUT/incompressible/simpleFoam/pipeCyclic" "$base" && chmod -R u+w "$base"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    refineHexMesh c0 -overwrite > log.refineHexMesh 2>&1) || { echo "pipeCyclic: meshing failed"; exit 1; }
rm -rf "$base/0" && cp -r "$base/0.orig" "$base/0"
fd -entry writePrecision -set 17 "$base/system/controlDict"
fd -entry endTime -set 20 "$base/system/controlDict"
fd -entry writeInterval -set 20 "$base/system/controlDict"
fd -entry boundaryField/inlet -set '{ type fixedValue; value uniform (1 0 0); }' "$base/0/U"
# The swirl of the coded inlet: U = (1, 2 Cf.z, -2 Cf.y) = 2 Cf ^ (1 0 0) with x = 1.
(cd "$base" && of postProcess -func writeCellCentres -time 0 > log.centres 2>&1) || { echo "writeCellCentres failed"; exit 1; }
python3 - "$base/0/C" > "$WORK/inletU" <<'EOF'
import re, sys
t = open(sys.argv[1]).read()
s = t[t.index("inlet"):]
m = re.search(r"value\s+nonuniform\s+List<vector>\s*(\d+)\s*\((.*?)\n\)\s*;", s, re.S)
pts = [tuple(map(float, p.split())) for p in re.findall(r"\(([^()]*)\)", m.group(2))]
print("nonuniform List<vector> %d\n(\n%s\n)" % (len(pts), "\n".join("(1 %r %r)" % (2.0 * z, -2.0 * y) for _, y, z in pts)))
EOF
rm -f "$base"/0/C "$base"/0/Cx "$base"/0/Cy "$base"/0/Cz
fd -entry boundaryField/inlet/value -set "$(cat "$WORK/inletU")" "$base/0/U"
# Upwind convection: from the uniform start the TVD limiters see
# near-uniform fields, where their ratio flips on round-off (the codes then
# drift apart by 1e-4; see docs/numerics.md).
for e in 'div(phi,U)' 'div(phi,k)' 'div(phi,epsilon)'; do
    fd -entry "divSchemes/$e" -set "bounded Gauss upwind" "$base/system/fvSchemes"
done
fsol="$base/system/fvSolution"
fd -entry solvers/p -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' "$fsol"
fd -entry 'solvers/"(U|k|epsilon|omega|R|nuTilda)"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$fsol"

axes="$WORK/pipeCyclicAxes"
rm -rf "$axes" && cp -r "$base" "$axes" && rm -rf "$axes"/log.*
fd -entry functions/coordinateTransform/coordinateSystem/origin -set '(0 0.02 0.01)' "$axes/system/controlDict"
fd -entry functions/coordinateTransform/coordinateSystem/rotation -set '{ type axes; e3 (1 0 0); e1 (0 1 0); }' \
    "$axes/system/controlDict"
fd -entry functions/momentum/rhoRef -add 2 "$axes/system/controlDict"
fd -entry functions/momentum/origin -set '(0 -0.01 0.02)' "$axes/system/controlDict"
grep -q 'rhoRef' "$axes/system/controlDict" && grep -q 'type *axes;' "$axes/system/controlDict" ||
    { echo "pipeCyclicAxes: controlDict edits did not apply"; exit 1; }

fail=0
for name in pipeCyclic pipeCyclicAxes; do
    c="$WORK/$name"
    v="${c}_vela"
    k="${c}_control"
    rm -rf "$v" "$k"
    cp -r "$c" "$v"
    cp -r "$c" "$k"
    (cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "$name: simpleFoam failed"; tail "$c/log.simpleFoam"; exit 1; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name"
    head -1 "$c/postProcessing/time/0/timeInfo.dat" > "$WORK/h_of"
    head -1 "$v/postProcessing/time/0/timeInfo.dat" > "$WORK/h_vela"
    if cmp -s "$WORK/h_of" "$WORK/h_vela"; then echo "  timeInfo header: OK"; else echo "  timeInfo header differs"; fail=1; fi
    # The timing table is not comparable: compare the rest.
    cmpPP() {  # vela-case
        rm -rf "$1.cmp" "$c.cmp" && mkdir -p "$1.cmp/postProcessing" "$c.cmp/postProcessing"
        cp -r "$1/postProcessing/momentum" "$1.cmp/postProcessing/" && cp -r "$c/postProcessing/momentum" "$c.cmp/postProcessing/"
        cp -r "$1/20" "$1.cmp/" && cp -r "$c/20" "$c.cmp/"
        python3 "$HERE/compare_postprocessing.py" "$1.cmp" "$c.cmp" 1e-9 --time 20 --patch-fields \
            U:Transformed momentum:cyl_r momentum:cyl_theta momentum:cyl_z &&
            python3 "$HERE/../solvers/compare_fields.py" "$1/20" "$c/20" 1e-9 U U:Transformed \
                momentum:cyl_r momentum:cyl_theta momentum:cyl_z
    }
    cmpPP "$v" || fail=1
    if [ "$name" = pipeCyclic ]; then
        python3 "$HERE/../solvers/perturb_nu.py" "$k" 1.001
    else
        fd -entry functions/coordinateTransform/coordinateSystem/origin -set '(0 0.0201 0.01)' "$k/system/controlDict"
        echo "  control: transform origin moved by 1e-4"
    fi
    "$BUILD/vela" -strict -case "$k" > "$k/log.vela" 2>&1 || { echo "$name: control run failed"; fail=1; continue; }
    if cmpPP "$k" > "$k/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison"; cat "$k/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== cylindrical function-object validation passed"
