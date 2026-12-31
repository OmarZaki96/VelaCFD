#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's createBaffles (its log: the fields per class, zone
# indices, "already exists" lines, the baffle patches and the warning for
# patches that were empty; fan and fanPressure patch fields in v2412's
# written form) against the files and logs v2412 wrote for the same
# synthetic case (stored gzipped in tests/utilities/data/createBaffles2412;
# CI has no v2412). The case is make_decompose_par2412_cases.py's "cyclic"
# (cyclics, a cellZone, v2412 patch types), meshed by `vela blockMesh`,
# with faceZones from `vela topoSet` and a fanPressure inlet:
#   pairs    a wall pair with patchFields, and a cyclic pair with a fan
#            (polynomial jumpTable), internalFacesOnly
#   existing baffles into the existing patches bottom and front
#   acmi     a cyclicACMI baffle (scale table) with its non-overlap wall
#            patches as master2/slave2 (as the damBreakLeakage tutorial):
#            two faces per side, the ACMI's AMI log, its fields' zero value
#   bflip    a faceZone of internal faces and part of the "top" wall,
#            turned round by `flip true`, internalFacesOnly false: the
#            boundary faces go to the slave patch, a warning for the patch
#            they leave, and no "Removing zero-sized patches" heading (no
#            patch is left empty)
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the case with one
# vertex of "cyclic" moved by 0.01 must FAIL; bflip with
# VELA_CREATE_BAFFLES_BOUNDARY_MASTER=1 (boundary faces to the master patch
# whatever the flip) and with VELA_CREATE_BAFFLES_OLD_PATCH_FILTER=1 (the
# heading even when no patch goes) must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference.
#
# Usage: tests/utilities/create_baffles2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_baffles2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_baffles2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createBaffles2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

BAFFLES=("$BUILD/vela" createBaffles)
[ "${MAKE_REFERENCE:-}" = 1 ] && BAFFLES=(createBaffles)

STEPS="pairs existing acmi bflip"

dictOf() {  # step -> createBafflesDict
    echo 'FoamFile { version 2.0; format ascii; class dictionary; object createBafflesDict; }'
    case $1 in
        pairs) cat << 'EOF'
internalFacesOnly true;
baffles
{
    plate
    {
        type faceZone; zoneName zPlate;
        patchPairs
        {
            type wall;
            patchFields { T { type fixedValue; value uniform 400; } }
        }
    }
    fanFaces
    {
        type faceZone; zoneName zFan;
        patchPairs
        {
            type cyclic;
            patchFields
            {
                p { type fan; patchType cyclic; jump uniform 0; value uniform 0; jumpTable polynomial 2((100 0) (-5 1)); }
            }
        }
    }
}
EOF
        ;;
        acmi) cat << 'EOF'
internalFacesOnly true;
baffles
{
    plate
    {
        type faceZone; zoneName zPlate;
        patches
        {
            master
            {
                name acmiA; type cyclicACMI; neighbourPatch acmiB; nonOverlapPatch blockA;
                scale table ((0 0) (1 1));
            }
            slave { name acmiB; type cyclicACMI; neighbourPatch acmiA; nonOverlapPatch blockB; }
            master2 { name blockA; type wall; }
            slave2 { name blockB; type wall; }
        }
    }
}
EOF
        ;;
        bflip) cat << 'EOF'
internalFacesOnly false;
baffles
{
    zBnd
    {
        type faceZone; zoneName zBnd; flip true;
        patches
        {
            master { name bndA; type wall; }
            slave { name bndB; type wall; }
        }
    }
}
EOF
        ;;
        existing) cat << 'EOF'
internalFacesOnly true;
baffles
{
    zFan
    {
        type faceZone; zoneName zFan;
        patches
        {
            master { name bottom; type wall; }
            slave { name front; type patch; }
        }
    }
}
EOF
        ;;
    esac
}

prepare() {  # generated cases dir, copy, step -> meshed copy with zones
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    rm -rf "$c/0/finite-area" "$c/system/finite-area" "$c/args" "$c/faMesh" "$c/post.py"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name fPlate; type faceSet; action new; source boxToFace; box (2.49 -1 -1) (2.51 2 2); }
    { name zPlate; type faceZoneSet; action new; source setToFaceZone; faceSet fPlate; }
    { name fFan; type faceSet; action new; source boxToFace; box (-1 -1 0.19) (2.4 2 0.21); }
    { name zFan; type faceZoneSet; action new; source setToFaceZone; faceSet fFan; }
);
EOF
    if [ "$3" = bflip ]; then
        sed -i '$d' "$c/system/topoSetDict"
        cat >> "$c/system/topoSetDict" << 'EOF'
    { name fBnd; type faceSet; action new; source boxToFace; box (2.49 -1 -1) (2.51 2 2); }
    { name fBnd; type faceSet; action add; source boxToFace; box (-1 1.49 -1) (1.2 1.51 2); }
    { name zBnd; type faceZoneSet; action new; source setToFaceZone; faceSet fBnd; }
);
EOF
    fi
    mkdir -p "$c/constant"
    printf '(\n    (0 10)\n    (1 8)\n    (2 3)\n)\n' > "$c/constant/fanCurve.dat"
    # (v2412 writes its own permeable types in their library form: refused
    # by vela createBaffles, so not in this case.)
    sed -i 's|^    back .*|    back { type zeroGradient; }|' "$c/0/U" "$c/0/p"
    sed -i 's|^    top .*|    top { type fanPressure; direction in; fanCurve { type table; file "<constant>/fanCurve.dat"; } p0 uniform 0; value uniform 0; }|' "$c/0/p"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c"/log.*
    dictOf "$3" > "$c/system/createBafflesDict"
}

logBody() {  # log -> the log from "Create time" on
    sed -n '/^Create time/,$p' "$1"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s"
        (cd "$c" && "${BAFFLES[@]}" -overwrite > log.createBaffles 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.createBaffles" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createBaffles > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.createBaffles; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

# A field that #includes a file from <constant> (annularThermalMixer's
# caseSettings) is read with the case directory: same files as without it.
echo "== field with #include \"<constant>/...\""
for v in plain include; do
    c=$WORK/inc-$v.case
    prepare "$WORK/cases" "$c" pairs
    if [ $v = include ]; then
        echo 'unusedSetting 1;' > "$c/constant/settings"
        sed -i '0,/^dimensions/s|^dimensions|#include "<constant>/settings"\n\ndimensions|' "$c/0/U"
        grep -q '^#include "<constant>/settings"' "$c/0/U" || { echo "FAIL include: test setup"; fail=1; }
    fi
    (cd "$c" && "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1) || { echo "FAIL include: vela failed ($v): $(grep -A1 FATAL "$c/log.createBaffles" | tail -1)"; fail=1; }
    python3 "$HERE/case_bundle.py" "$c" "$WORK/inc-$v" . > /dev/null 2>&1 || true
done
if cmp -s <(grep -vi setting "$WORK/inc-plain" | grep -v "inc-plain" | grep -v "^$") <(grep -vi setting "$WORK/inc-include" | grep -v "inc-include" | grep -v "^$"); then echo "PASS include"; else echo "FAIL include: files differ"; fail=1; fi

# bflip with the old boundary-face patch and the old patch filter.
for ctl in VELA_CREATE_BAFFLES_BOUNDARY_MASTER VELA_CREATE_BAFFLES_OLD_PATCH_FILTER; do
    echo "== must-fail control ($ctl=1)"
    c=$WORK/ctl-$ctl.case
    prepare "$WORK/cases" "$c" bflip
    (cd "$c" && env "$ctl=1" "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1) || true
    python3 "$HERE/case_bundle.py" "$c" "$WORK/ctl-$ctl" . > /dev/null 2>&1 || true
    logBody "$c/log.createBaffles" > "$WORK/ctl-$ctl.log"
    if cmp -s <(gunzip -c "$REF/bflip.gz") "$WORK/ctl-$ctl" && cmp -s <(gunzip -c "$REF/bflip.log.gz") "$WORK/ctl-$ctl.log"; then
        echo "must-fail control PASSED: $ctl changes nothing"; fail=1
    else
        echo "PASS must-fail control"
    fi
done

if [ "$fail" = 0 ]; then echo "== createBaffles2412 validation: PASS"; else echo "== createBaffles2412 validation: FAIL"; exit 1; fi
