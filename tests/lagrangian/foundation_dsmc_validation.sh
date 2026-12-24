#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the direct simulation Monte Carlo solver in the
# OpenFOAM 13 (Foundation) form: `vela -solver dsmcInitialise` and
# `vela -solver dsmcFoam` on OpenFOAM 13 legacy cases (no `application` in
# the controlDict, function objects in system/functions with a bare
# fieldAverage field list). OpenFOAM v1912, which CI installs, is not
# OpenFOAM 13, so the runs are compared with results OpenFOAM 13 computed,
# stored gzipped in tests/lagrangian/data/foundationDsmc.
#
# OpenFOAM 13 draws from its own generator (one 31-bit output per scalar,
# seeds 149382906 for dsmcFoam and 971501 for dsmcInitialise), samples the
# normal distribution on a child generator by inverting an approximate
# error function, picks collision candidates with sample() % n, draws
# barycentric points in argument order, locates new parcels tet by tet from
# the cell centre, reads numbers with strtod, skips track hits below
# |det A| machine epsilon and uses the smallest normal double as vSmall; it
# writes the barycentric coordinates as `positions`. The comparisons are
# exact: the cloud files and the fields must be identical at the written
# 17 digits.
#
# Cases (foundation_dsmc_case.py):
#   box       3-D box: FreeStream inlet, open outlet, hot MaxwellianThermal
#             walls; argon and nitrogen with Larsen-Borgnakke VHS; 40 steps
#   slab      2-D slab (empty front and back) with FreeStream inflow over a
#             hot plate; the parcels sit on the mid-plane, so the collision
#             sub-cells depend on the last bit of each position; 40 steps
#   periodic  a box periodic in x and y (cyclic), specular walls, VHS, no
#             inflow; 20 steps. OpenFOAM 13's blockMesh numbers the faces
#             of cyclic patches its own way, so this case uses the stored
#             OpenFOAM 13 mesh.
# Each case runs dsmcInitialise (compared with OpenFOAM 13's initial state)
# and then dsmcFoam from it; the cloud and the fields at the end, those of
# the fieldAverage and dsmcFields function objects included, are compared.
# Must-fail control: the slab case with the N2 mass changed by 1e-6
# relative in the VelaCFD copy must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, dsmcInitialise,
# dsmcFoam) rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation_dsmc_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_dsmc_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_dsmc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationDsmc"
CASE="python3 $HERE/foundation_dsmc_case.py"
CLOUD="python3 $HERE/compare_dsmc.py"
FIELDS="python3 $HERE/../solvers/compare_fields.py"
CASES="box slab periodic"
CLOUD_FILES="positions U Ei typeId origId"
INIT_FIELDS="dsmcSigmaTcRMax rhoN rhoM dsmcRhoN momentum linearKE internalE iDof"
END_FIELDS="rhoN rhoM dsmcRhoN momentum linearKE internalE iDof q fD dsmcSigmaTcRMax rhoNMean momentumMean internalEMean UMean translationalT internalT overallT p"
MESH_FILES="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

endTime() {  # the case's last time directory name
    case $1 in box) echo 4e-05 ;; slab) echo 8e-05 ;; periodic) echo 2e-05 ;; esac
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v dsmcFoam >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for c in $CASES; do
        d="$WORK/ref_$c"
        $CASE "$c" "$d"
        (cd "$d" && blockMesh > log.blockMesh 2>&1 && dsmcInitialise > log.dsmcInitialise 2>&1 &&
            dsmcFoam > log.dsmcFoam 2>&1)
        t=$(endTime "$c")
        for f in $CLOUD_FILES; do
            gzip -9 -n -c "$d/0/lagrangian/dsmc/$f" > "$REF/$c.0.$f.gz"
            gzip -9 -n -c "$d/$t/lagrangian/dsmc/$f" > "$REF/$c.end.$f.gz"
        done
        for f in $INIT_FIELDS; do gzip -9 -n -c "$d/0/$f" > "$REF/$c.0.$f.gz"; done
        for f in $END_FIELDS; do gzip -9 -n -c "$d/$t/$f" > "$REF/$c.end.$f.gz"; done
        if [ "$c" = periodic ]; then
            for f in $MESH_FILES; do gzip -9 -n -c "$d/constant/polyMesh/$f" > "$REF/$c.mesh.$f.gz"; done
        fi
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# unpack <case> <0|end> <dir>: the stored cloud and fields of a time.
unpack() {
    local list
    mkdir -p "$3/lagrangian/dsmc"
    for f in $CLOUD_FILES; do gunzip -c "$REF/$1.$2.$f.gz" > "$3/lagrangian/dsmc/$f"; done
    if [ "$2" = 0 ]; then list=$INIT_FIELDS; else list=$END_FIELDS; fi
    for f in $list; do gunzip -c "$REF/$1.$2.$f.gz" > "$3/$f"; done
}

# compare <label> <reference time dir> <vela time dir> <field list>
FAILED=""
compare() {
    echo "-- $1"
    if $CLOUD "$2/lagrangian/dsmc" "$3/lagrangian/dsmc" && $FIELDS "$3" "$2" 0 $4; then
        echo "   $1: PASS"
    else
        echo "   $1: FAILED"
        FAILED="$FAILED $1"
    fi
}

# run <case> <dir> [N2 mass]: sets up the case and runs VelaCFD.
run() {
    $CASE "$1" "$2"
    if [ "$1" = periodic ]; then
        mkdir -p "$2/constant/polyMesh"
        for f in $MESH_FILES; do gunzip -c "$REF/$1.mesh.$f.gz" > "$2/constant/polyMesh/$f"; done
    else
        (cd "$2" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    fi
    if [ -n "${3:-}" ]; then
        python3 - "$2/constant/dsmcProperties" "$3" <<'PY'
import re, sys
p, m = sys.argv[1], sys.argv[2]
s = open(p).read()
s = re.sub(r"(N2\s*\{\s*mass )[^;]*", lambda x: x.group(1) + m, s, count=1)
open(p, "w").write(s)
PY
    fi
    (cd "$2" && "$BUILD/vela" -solver dsmcInitialise > log.dsmcInitialise 2>&1 &&
        "$BUILD/vela" -solver dsmcFoam > log.dsmcFoam 2>&1) || {
        echo "   $1: vela failed (see $2/log.*)"
        tail -5 "$2"/log.dsmc* || true
        return 1
    }
}

echo "== reference: $REF, work dir: $WORK"
for c in $CASES; do
    t=$(endTime "$c")
    unpack "$c" 0 "$WORK/ref_$c/0"
    unpack "$c" end "$WORK/ref_$c/$t"
    run "$c" "$WORK/vela_$c" || { FAILED="$FAILED $c"; continue; }
    compare "$c dsmcInitialise" "$WORK/ref_$c/0" "$WORK/vela_$c/0" "$INIT_FIELDS"
    compare "$c dsmcFoam" "$WORK/ref_$c/$t" "$WORK/vela_$c/$t" "$END_FIELDS"
done

echo "-- control: slab with the N2 mass 46.5e-27 -> 46.5000465e-27 (must FAIL)"
run slab "$WORK/control_slab" 46.5000465e-27
if $CLOUD "$WORK/ref_slab/$(endTime slab)/lagrangian/dsmc" "$WORK/control_slab/$(endTime slab)/lagrangian/dsmc" \
    > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with a changed mass"
    FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

if [ -n "$FAILED" ]; then
    echo "== foundation DSMC validation: FAILED:$FAILED"
    exit 1
fi
echo "== foundation DSMC validation: PASS"
