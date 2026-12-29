#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's setExprFields and
# setExprBoundaryFields, which differ from v1912's: readFields preloads
# fields (patch values as their conditions construct them: fixedValue,
# zeroGradient, noSlip, slip transformed), `fieldMask` and `dimensions`
# (unit names), the v2412 log, setField assigning only the cells (and
# coupled patches: the other patches keep their created or read values),
# no dimension checks; setExprBoundaryFields reading fields from the time's
# files and writing the field dictionary in the case's writeFormat
# (binary too). The logs (from "Create mesh") and every written file
# (after the banner) must equal what OpenFOAM v2412 wrote, stored in
# tests/utilities/data/setExprFields2412, for an ascii and a binary case.
# Must-fail control: a changed expression constant must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/utilities/set_expr_fields2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "set_expr_fields2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: set_expr_fields2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setExprFields2412"

hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <ascii|binary> <rho>
    local c=$1 fmt=$2 rho=$3
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { hdr dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0 0) (1 0.6 0) (0 0.6 0) (0 0 0.4) (1 0 0.4) (1 0.6 0.4) (0 0.6 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (5 3 2) simpleGrading (1.5 1 0.7));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (0 3 2 1)); }
    top { type patch; faces ((3 7 6 2) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary controlDict; cat <<X
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat $fmt; writePrecision 12;
X
    } > "$c/system/controlDict"
    { hdr dictionary fvSchemes; echo "ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {}"; } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; echo "solvers {}"; } > "$c/system/fvSolution"
    { hdr volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (2 0.5 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    top { type slip; }
}
X
    } > "$c/0/U"
    { hdr dictionary setExprFieldsDict; cat <<X
readFields ( U );
expressions
(
    U
    {
        field U;
        expression #{ vector(1 + pos().x()*pos().y(), 0.3*pos().z() - pos().x(), pos().y()) #};
    }
    wpd
    {
        field windPowerDensity; create yes;
        variables ( "rho=$rho" );
        expression #{ 0.5*rho*pow(mag(U),3) #};
        dimensions [ kg s^-3 ];
    }
    wpdMasked
    {
        field windPowerDensity;
        fieldMask #{ pos().x() > 0.5 #};
        expression #{ 2*pos().x() + mag(U) #};
    }
);
X
    } > "$c/system/setExprFieldsDict"
    { hdr dictionary setExprBoundaryFieldsDict; cat <<X
readFields ( U );
updateBCs
{
    field windPowerDensity;
    _v { target value; variables ( "rho=$rho" ); expression #{ 0.5*rho*pow(mag(U),3) #}; }
    expressions ( { \$_v; patch inlet; } { \$_v; patch outlet; } { \$_v; patch top; } { \$_v; patch walls; } );
}
X
    } > "$c/system/setExprBoundaryFieldsDict"
}

# <dir> <runner prefix>: blockMesh, setExprFields twice (the second run
# modifies the U the first wrote), setExprBoundaryFields.
steps() {
    local c=$1 run=$2
    (cd "$c" && $run blockMesh > log.blockMesh 2>&1 &&
        $run setExprFields > log.setExprFields 2>&1 &&
        $run setExprBoundaryFields > log.setExprBoundaryFields 2>&1)
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for fmt in ascii binary; do
        of=$WORK/of_$fmt
        makeCase "$of" $fmt 1.2
        steps "$of" "" || { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
        mkdir -p "$REF/$fmt"
        cp "$of/0/U" "$of/0/windPowerDensity" "$of/log.setExprFields" "$of/log.setExprBoundaryFields" "$REF/$fmt/"
    done
    echo "references written to $REF"
    exit 0
fi

# Files from "FoamFile" on (the banners differ), logs from "Create mesh"
# on with the case directory replaced.
same() {  # <vela dir> <reference dir>
    python3 - "$1" "$2" <<'PY'
import sys
from pathlib import Path
v, r = Path(sys.argv[1]), Path(sys.argv[2])
bad = 0
for rf in sorted(r.iterdir()):
    vf = v / ("0/" + rf.name if not rf.name.startswith("log.") else rf.name)
    if not vf.exists():
        print(f"  {rf.name}: missing"); bad = 1; continue
    a, b = vf.read_bytes(), rf.read_bytes()
    if rf.name.startswith("log."):
        a = a[a.find(b"Create mesh"):].replace(str(v).encode(), b"CASE")
        b = b[b.find(b"Create mesh"):]
        b = b.replace(b[b.find(b'Write "') + 7:b.find(b'/0/windPowerDensity"')], b"CASE") if b'Write "' in b else b
    else:
        a, b = a[a.find(b"FoamFile"):], b[b.find(b"FoamFile"):]
    ok = a == b
    print(f"  {rf.name}: " + ("identical" if ok else "DIFFERS"))
    bad |= not ok
sys.exit(bad)
PY
}

fail=0
for fmt in ascii binary; do
    c=$WORK/$fmt
    makeCase "$c" $fmt 1.2
    if steps "$c" "$BUILD/vela"; then
        echo "-- $fmt"
        same "$c" "$REF/$fmt" || fail=1
    else
        echo "vela failed in $c"; tail -5 "$c"/log.* ; fail=1
    fi
done
ctl=$WORK/control
makeCase "$ctl" ascii 1.25
if steps "$ctl" "$BUILD/vela" && same "$ctl" "$REF/ascii" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control (rho 1.2 -> 1.25) PASSED: the comparison cannot see it"
    fail=1
else
    echo "must-fail control (rho 1.2 -> 1.25): FAIL as required"
fi
if [ $fail = 0 ]; then
    echo "setExprFields2412 validation: PASS"
else
    echo "setExprFields2412 validation: FAIL"
    exit 1
fi
