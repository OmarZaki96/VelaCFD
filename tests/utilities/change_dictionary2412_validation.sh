#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's changeDictionary (its log: the replacements, the
# boundary's patches and patch groups, "Loading/Loaded/Merging" per field,
# the merged boundary printed as "fieldDict:"; files written in v2412's
# spaced form with the controlDict's compression) against the files and
# logs v2412 wrote for the same synthetic case (stored gzipped in
# tests/utilities/data/changeDictionary2412; CI has no v2412). The case is
# make_decompose_par2412_cases.py's "cyclic" (cyclics, v2412 patch types),
# meshed by `vela blockMesh`:
#   fields   boundary + T/U/p changes by patch name, regex and patch group
#   noGroups the same with -disablePatchGroups
#   constant -constant -dict system/boundaryDict (boundary only)
#   missing  a dictionary naming a field the case lacks (warning)
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on (the case path written as CASE) must be identical.
# Must-fail control: the same steps with the bottom value of 0/T changed
# from 310 to 311 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/change_dictionary2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "change_dictionary2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: change_dictionary2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/changeDictionary2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CHANGE=("$BUILD/vela" changeDictionary)
[ "${MAKE_REFERENCE:-}" = 1 ] && CHANGE=(changeDictionary)

STEPS="fields noGroups constant missing"

prepare() {  # generated cases dir, copy, control (1/0) -> meshed copy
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
    if [ "$3" = 1 ]; then sed -i 's/uniform 310;/uniform 311;/' "$c/0/T"; fi
    cat > "$c/system/changeDictionaryDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object changeDictionaryDict; }
boundary
{
    front { type wall; inGroups 1(frontWall); }
    top { type patch; }
}
T
{
    boundaryField
    {
        wall { type fixedValue; value uniform 400; }
        "(front|back)" { type fixedValue; value uniform 350; }
    }
}
U
{
    internalField uniform (1 0 0);
    boundaryField
    {
        bottom { type slip; }
    }
}
p
{
    boundaryField
    {
        top { value uniform 5; }
    }
}
EOF
    cat > "$c/system/boundaryDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object boundaryDict; }
boundary
{
    "(left|right)" { matchTolerance 0.001; }
    wall { inGroups 2(wall heated); }
}
EOF
    cat > "$c/system/missingDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object missingDict; }
k
{
    boundaryField { bottom { type zeroGradient; } }
}
T
{
    boundaryField { top { inletValue uniform 280; } }
}
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    rm -f "$c"/log.*
}

logBody() {  # log, case dir -> the log from "Create time" on, the case's
    # absolute path written as CASE
    sed -n '/^Create time/,$p' "$1" | sed "s|$2|CASE|g"
}

run() {  # generated cases dir, out dir, control
    local g=$1 o=$2 s c args
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$3"
        case $s in
            fields) args=() ;;
            noGroups) args=(-disablePatchGroups) ;;
            constant) args=(-constant -dict system/boundaryDict) ;;
            missing) args=(-dict system/missingDict) ;;
        esac
        (cd "$c" && "${CHANGE[@]}" "${args[@]}" > log.changeDictionary 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.changeDictionary" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v changeDictionary > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out" 0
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
run "$WORK/cases" "$WORK/out" 0 || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.changeDictionary; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (bottom value of 0/T 310 -> 311)"
run "$WORK/cases" "$WORK/out-control" 1 > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the changed value"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== changeDictionary2412 validation: PASS"; else echo "== changeDictionary2412 validation: FAIL"; exit 1; fi
