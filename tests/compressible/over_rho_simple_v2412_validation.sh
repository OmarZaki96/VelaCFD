#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of overRhoSimpleFoam as OpenFOAM v2412 runs it, against
# stored v2412 results: the tutorial hotCylinder (kEpsilon, heRhoThermo,
# inverseDistance stencil), five SIMPLE iterations with the density relaxed
# by 0.5. v2412 interpolates every step of rho = rho0 + a*(rho - rho0) at the
# acceptor cells, which v1912 (gate overRho) does not. No OpenFOAM is needed,
# so it also runs on GPU machines: VelaCFD's utilities make the mesh, and the
# tutorial comes from Ubuntu's openfoam-examples package when it is not
# installed.
# Must-fail controls: a density relaxation of 0.501, and the case run as
# v1912.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results.
#
# Usage: tests/compressible/over_rho_simple_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "over_rho_simple_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: over_rho_simple_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=${VELA_SOLVER_SELECTION:-exact}
REF="$HERE/data/v2412OverRhoSimple"
FIELDS="U p@1e5 T@300 rho k epsilon"

TUT=""
findTutorial() {
    local d
    for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples \
        /usr/share/openfoam/tutorials "$WORK/examples/usr/share/doc/openfoam-examples/examples"; do
        if [ -n "$d" ] && [ -d "$d/compressible/overRhoSimpleFoam/hotCylinder" ]; then
            TUT="$d/compressible/overRhoSimpleFoam/hotCylinder"
            return
        fi
    done
}
findTutorial
if [ -z "$TUT" ]; then
    mkdir -p "$WORK/examples"
    (cd "$WORK/examples" && apt-get download openfoam-examples > log.apt 2>&1 && dpkg-deb -x openfoam-examples*.deb .) ||
        { cat "$WORK/examples/log.apt"; exit 1; }
    findTutorial
fi
[ -n "$TUT" ] || { echo "tutorial hotCylinder not found (set FOAM_TUTORIALS)"; exit 1; }

util() {  # case utility args...
    local c=$1 u=$2
    shift 2
    (cd "$c" && "$BUILD/vela" "$u" "$@" > "log.$u" 2>&1) || { echo "$u failed"; tail "$c/log.$u"; exit 1; }
}
T="$WORK/tutorial"
rm -rf "${WORK:?}/tutorial" && cp -r "$TUT" "$T" && chmod -R u+w "$T"
find "$T" -name '*.gz' -exec gunzip {} +
C="$T/cylinderAndBackground"
# Typos of the tutorial: a missing ';' and `diffusivity uniform 1`.
sed -i 's/^\( *inletValue *\$internalField\)$/\1;/' "$C/0.orig/epsilon"
sed -i 's/^\( *diffusivity *uniform\) .*/\1;/' "$C/constant/dynamicMeshDict"
util "$T/cylinderMesh" extrudeMesh
util "$T/cylinderMesh" createPatch -overwrite
util "$C" blockMesh
util "$C" mergeMeshes . ../cylinderMesh -overwrite
util "$C" topoSet
rm -rf "$C/0" && cp -r "$C/0.orig" "$C/0"
util "$C" setFields
sed -i 's/\(tolerance *\)[^;]*;/\11e-14;/; s/\(relTol *\)[^;]*;/\10;/; s/^\( *rho  *\)1;/\10.5;/' "$C/system/fvSolution"
grep -q 'rho  *0.5;' "$C/system/fvSolution" || { echo "density relaxation not set"; exit 1; }
sed -i '/^libs/d; s/^endTime .*/endTime 5;/; s/^writeInterval .*/writeInterval 5;/; s/^writePrecision .*/writePrecision 14;/' \
    "$C/system/controlDict"

copy() {  # name [version]
    rm -rf "${WORK:?}/${1:?}" && cp -r "$C" "$WORK/$1"
    sed -i "s/Version:  v1912/Version:  ${2:-v2412}/" "$WORK/$1/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    copy reference
    # OpenFOAM needs its overset libraries named.
    echo 'libs (overset fvMotionSolvers);' >> "$WORK/reference/system/controlDict"
    (cd "$WORK/reference" && overRhoSimpleFoam > log.of 2>&1) || { tail "$WORK/reference/log.of"; exit 1; }
    mkdir -p "$REF"
    for f in $FIELDS; do gzip -9n -c "$WORK/reference/5/${f%@*}" > "$REF/${f%@*}.gz"; done
    echo "v2412 reference written to $REF"
    exit 0
fi

r="$WORK/stored"
mkdir -p "$r"
for f in $FIELDS; do gunzip -c "$REF/${f%@*}.gz" > "$r/${f%@*}"; done
run() {  # name
    (cd "$WORK/$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -20 "$WORK/$1/log.vela"; exit 1; }
}
fail=0
copy case
run case
echo "== hotCylinder as a v2412 case"
# shellcheck disable=SC2086
python3 "$HERE/../solvers/compare_fields.py" "$WORK/case/5" "$r" 1e-8 $FIELDS || fail=1
copy relaxation
sed -i 's/^\( *rho  *\)0.5;/\10.501;/' "$WORK/relaxation/system/fvSolution"
copy dialect v1912
for k in relaxation dialect; do
    run $k
    # shellcheck disable=SC2086
    if python3 "$HERE/../solvers/compare_fields.py" "$WORK/$k/5" "$r" 1e-8 $FIELDS > "$WORK/$k/compare.txt" 2>&1; then
        cat "$WORK/$k/compare.txt"
        echo "  must-fail control ($k): PASSED the comparison, so the gate cannot see the change"; fail=1
    elif grep -q FAILED "$WORK/$k/compare.txt"; then
        echo "  must-fail control ($k): detected (as required)"
    else
        cat "$WORK/$k/compare.txt"
        echo "  must-fail control ($k): the comparison did not run"; fail=1
    fi
done
if [ "$fail" -ne 0 ]; then echo "overRhoSimpleFoam v2412 validation: FAILED"; exit 1; fi
echo "overRhoSimpleFoam v2412 validation passed"
