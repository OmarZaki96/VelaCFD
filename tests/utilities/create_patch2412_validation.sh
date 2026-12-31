#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's createPatch (its log: the patchSet warnings, "Adding
# patches to mesh", the new patch dictionaries with nFaces/startFace,
# "Repatching mesh", "Removed zero-sized patch", "Writing repatched mesh";
# patch names matched through groups, every empty patch removed, a
# repatched face kept in only the first of its faceZones, zones sorted, the
# mesh written with at least 10 digits) against the files and logs v2412
# wrote for the same synthetic case (stored gzipped in
# tests/utilities/data/createPatch2412; CI has no v2412). The case is
# make_decompose_par2412_cases.py's "cyclic", meshed by `vela blockMesh`,
# with a faceSet and two overlapping faceZones from `vela topoSet`:
#   overwrite  a wall patch from the group "wall" and an unmatched pattern
#              (warning), a patch from a set of back faces, an existing
#              patch given more faces, a patch that stays empty; -overwrite
#   time       the same without -overwrite (the mesh in a new time)
#   acmi       faces named by two patch sources (v2412 adds each again as a
#              duplicate face, warning once): a cyclicACMI pair top/part of
#              bottom with their blockage walls from the same faces (the
#              AMI and ACMI coverage logged twice), duplicates of faces in
#              two faceZones
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on must be identical. Must-fail control: the case with one
# vertex of "cyclic" moved by 0.01 must FAIL. MAKE_REFERENCE=1 with v2412
# sourced rewrites the reference.
#
# Usage: tests/utilities/create_patch2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_patch2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_patch2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createPatch2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

PATCH=("$BUILD/vela" createPatch)
[ "${MAKE_REFERENCE:-}" = 1 ] && PATCH=(createPatch)

STEPS="overwrite time acmi"

dictOf() {  # step -> createPatchDict
    if [ "$1" = acmi ]; then
        cat << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name cTop; patchInfo { type cyclicACMI; neighbourPatch cBot; nonOverlapPatch bTop;
      transform translational; separationVector (0 -1.5 0); }
      constructFrom patches; patches (top); }
    { name bTop; patchInfo { type wall; } constructFrom patches; patches (top); }
    { name cBot; patchInfo { type cyclicACMI; neighbourPatch cTop; nonOverlapPatch bBot;
      transform translational; separationVector (0 1.5 0); }
      constructFrom set; set fBot; }
    { name bBot; patchInfo { type wall; } constructFrom set; set fBot; }
    { name backPart; patchInfo { type patch; } constructFrom set; set fBack; }
    { name backAll; patchInfo { type wall; } constructFrom set; set fAll; }
);
EOF
        return
    fi
    cat << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name walls; patchInfo { type wall; } constructFrom patches; patches (wall "missing.*"); }
    { name backPart; patchInfo { type patch; } constructFrom set; set fBack; }
    { name front; patchInfo { type patch; } constructFrom set; set fFront; }
    { name nothing; patchInfo { type patch; } constructFrom patches; patches (none); }
);
EOF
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
    { name fBack; type faceSet; action new; source patchToFace; patch back; }
    { name fBack; type faceSet; action subset; source boxToFace; box (-1 -1 -1) (1.7 2 2); }
    { name fFront; type faceSet; action new; source patchToFace; patch back; }
    { name fFront; type faceSet; action subset; source boxToFace; box (2.6 -1 -1) (9 2 2); }
    { name fAll; type faceSet; action new; source patchToFace; patch back; }
    { name fTop; type faceSet; action new; source patchToFace; patch top; }
    { name fBot; type faceSet; action new; source patchToFace; patch bottom; }
    { name fBot; type faceSet; action subset; source boxToFace; box (-1 -1 -1) (1.7 2 2); }
    { name zA; type faceZoneSet; action new; source setToFaceZone; faceSet fAll; }
    { name zB; type faceZoneSet; action new; source setToFaceZone; faceSet fAll; }
    { name zB; type faceZoneSet; action add; source setToFaceZone; faceSet fTop; }
);
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    rm -f "$c"/log.*
    dictOf "$3" > "$c/system/createPatchDict"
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
        local opt=""
        [ "$s" = overwrite ] && opt=-overwrite
        # shellcheck disable=SC2086
        (cd "$c" && "${PATCH[@]}" $opt > log.createPatch 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.createPatch" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createPatch > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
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
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.createPatch; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== createPatch2412 validation: PASS"; else echo "== createPatch2412 validation: FAIL"; exit 1; fi
