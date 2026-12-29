#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela decomposePar` on OpenFOAM v2412 cases against the log and processor
# directories v2412's decomposePar wrote for the same synthetic cases,
# stored gzipped in tests/utilities/data/decomposePar2412 (CI has no
# v2412). The cases come from make_decompose_par2412_cases.py
# (hierarchical with top-level coefficients, preservePatches on cyclics,
# refinementHistory without a history, preserveFaceZones, simple, order
# zyx, -cellDist, -region, a linked uniform/ directory, DebugSwitches,
# ASCII and binary, a lagrangian cloud, a finite-area mesh on a wall with
# area fields, an expression uniformValue, scale, sine, square and ramp Function1s); the meshes are made by `vela blockMesh` (and `vela
# makeFaMesh`).
#
# The log from "Create time" on (the decomposition time masked) and every
# file under processor*/ (from the FoamFile line; links by their target)
# must be identical, and -cellDist's 0/cellDist and
# constant/cellDecomposition too.
# Must-fail control: one vertex of "cyclic" moved by 0.01 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/decompose_par2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "decompose_par2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: decompose_par2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/decomposePar2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="cyclic zones region regions collated coded expr func1 timeMesh"
rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51
# "coded": "region" with U's front patch a codedFixedValue.
cp -r "$WORK/cases/region" "$WORK/cases/coded"
python3 - "$WORK/cases/coded/0/fluid/U" << 'EOF'
import re, sys
u = open(sys.argv[1]).read()
u, n = re.subn(r"    front \{ type fixedValue; value uniform \(1 0 0\); \}\n",
               "    front\n    {\n        type codedFixedValue;\n        value uniform (1 0 0);\n"
               "        name frontU;\n        code #{ operator==(vector(1, 0, 0)); #};\n    }\n", u)
assert n == 1
open(sys.argv[1], "w").write(u)
EOF

# "expr": "cyclic" with T's bottom a uniformFixedValue whose uniformValue
# is an expression with variables and functions (squareBendLiq's walls):
# written as read, token by token, and the value mapped.
cp -r "$WORK/cases/cyclic" "$WORK/cases/expr"
python3 - "$WORK/cases/expr/0/T" << 'EOF'
import sys
t = open(sys.argv[1]).read()
old = "    bottom { type fixedValue; value uniform 310; }\n"
assert old in t
t = t.replace(old, """    bottom
    {
        type uniformFixedValue;
        uniformValue
        {
            type expression;
            functions<scalar> { trigger { type functionObjectTrigger; triggers (2 4); defaultValue true; } }
            variables ( "Tcrit = 500" "par1 = mag(internalField(U))/snGrad(T)" );
            expression #{ Tcrit + par1*internalField(T)*max((Tcrit-T)/(Tcrit)*deltaT()/time(),0) #};
        }
        value uniform 350;
    }
""")
open(sys.argv[1], "w").write(t)
EOF

# "func1": "cyclic" with U's front a uniformFixedValue scale (a sine scaled
# by a linear ramp, the oscillatingBox tutorial's floatingObject) and T's
# bottom a square wave scaled by a quarterSineRamp: each Function1 written
# as "key type;" and keyCoeffs, nested ones too. U's bottom is a
# rotatingWallVelocity without a value (the mixerVesselAMI tutorial's shaft):
# the constructor evaluates it, omega a table read at the start time.
cp -r "$WORK/cases/cyclic" "$WORK/cases/func1"
python3 - "$WORK/cases/func1/0" << 'EOF'
import sys
for name, old, new in (
        ("U", "front { type fixedValue; value uniform (1 0 0); }",
         "front { type uniformFixedValue; uniformValue { type scale; value { type sine; frequency 1; "
         "amplitude 0.025; scale (0 1 0); level (0 0 0); } scale { type linearRamp; duration 10; } } }"),
        ("U", "bottom { type noSlip; }",
         "bottom { type rotatingWallVelocity; origin (0.3 -0.2 0.1); axis (0.2 0.1 1); "
         "omega table ((0 -5) (1 -7)); }"),
        ("T", "    bottom { type fixedValue; value uniform 310; }",
         "    bottom { type uniformFixedValue; uniformValue { type scale; scale { type quarterSineRamp; "
         "start 0.5; duration 2; } value { type square; t0 0.25; mark 2; period 4; scale 20; level 300; } } }")):
    p = sys.argv[1] + "/" + name
    t = open(p).read()
    assert old in t, (name, old)
    open(p, "w").write(t.replace(old, new))
EOF

# "timeMesh": "cyclic" without its cloud and finite-area mesh, the mesh
# also in 0/polyMesh (its points stretched in x, a cellSet in its sets), as
# PDRMesh leaves a case: the processors get that mesh, in their 0/polyMesh.
cp -r "$WORK/cases/cyclic" "$WORK/cases/timeMesh"
rm -f "$WORK/cases/timeMesh/faMesh"
cat > "$WORK/cases/timeMesh/post.py" << 'PYEOF'
import os
import re
import shutil

shutil.copytree("constant/polyMesh", "0/polyMesh")
src = open("0/polyMesh/points").read()
m = re.search(r"\n(\d+)\n\(\n", src)
n = int(m.group(1))
lines = src[m.end():].split("\n")
pts = []
for line in lines[:n]:
    x, y, z = (float(v) for v in line.strip("()").split())
    pts.append("(%.10g %.10g %.10g)" % (1.5 * x, y, z))
head = src[:m.start()].replace('"constant/polyMesh"', '"0/polyMesh"')
open("0/polyMesh/points", "w").write(head + "\n%d\n(\n" % n + "\n".join(pts) + "\n" + "\n".join(lines[n:]))
os.makedirs("0/polyMesh/sets", exist_ok=True)
open("0/polyMesh/sets/someCells", "w").write(
    "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       cellSet;\n"
    "    location    \"0/polyMesh/sets\";\n    object      someCells;\n}\n\n5\n(\n0\n3\n7\n12\n20\n)\n")
PYEOF

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    BLOCK=(blockMesh); DECOMPOSE=(decomposePar); FAMESH=(makeFaMesh)
else
    BLOCK=("$BUILD/vela" blockMesh); DECOMPOSE=("$BUILD/vela" decomposePar); FAMESH=("$BUILD/vela" makeFaMesh)
fi
# The coded library compiled (v2412: by a first run, which says so) or,
# for Vela, there.
codedLib() {  # args...
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        "${DECOMPOSE[@]}" "$@" > log.compile 2>&1 && rm -rf processor*
    else
        mkdir -p dynamicCode/platforms/linux64GccDPInt32Opt/lib &&
            : > dynamicCode/platforms/linux64GccDPInt32Opt/lib/libfrontU_0.so
    fi
}
run() {  # case dir
    local args blockArgs=()
    read -r -a args < "$1/args" || true
    [ -f "$1/blockArgs" ] && read -r -a blockArgs < "$1/blockArgs"
    local regions=()
    [ -f "$1/blockRegions" ] && read -r -a regions < "$1/blockRegions"
    (cd "$1" && if [ ${#regions[@]} -gt 0 ]; then
        for r in "${regions[@]}"; do "${BLOCK[@]}" -region "$r" >> log.blockMesh 2>&1 || exit 1; done
    else
        "${BLOCK[@]}" "${blockArgs[@]}" > log.blockMesh 2>&1
    fi &&
        { [ ! -d extra ] || cp -r extra/. constant/polyMesh/; } &&
        { [ ! -f faMesh ] || "${FAMESH[@]}" > log.makeFaMesh 2>&1; } &&
        { [ ! -f post.py ] || python3 post.py; } &&
        { [ "$(basename "$PWD")" != coded ] || codedLib "${args[@]}"; } &&
        "${DECOMPOSE[@]}" "${args[@]}" > log.decomposePar 2>&1)
}

# Every output file (sorted), as "=== path" and its body from the FoamFile
# line; links as their target.
files() {  # case dir
    (cd "$1" && { find processor* 0/cellDist constant/cellDecomposition \( -type f -o -type l \) 2>/dev/null || true; } |
        LC_ALL=C sort |
        while read -r f; do
            echo "=== $f"
            if [ -L "$f" ]; then readlink "$f"; else sed -n '/^FoamFile/,$p' "$f"; fi
        done)
}
# (Absolute paths of the case are written as <case>.)
logBody() {  # case dir
    sed -n '/^Create time/,$p' "$1/log.decomposePar" |
        sed -e 's/^Finished decomposition in .* s$/Finished decomposition in T s/' -e "s|$1|<case>|g"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
        mkdir -p "$REF/$c"
        run "$d" || { echo "OpenFOAM failed for $c"; tail -5 "$d"/log.*; exit 1; }
        logBody "$d" | gzip -9n > "$REF/$c/log.gz"
        files "$d" | gzip -9n > "$REF/$c/files.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the log and files match
    local r=0
    if ! cmp -s <(gunzip -c "$REF/$1/files.gz") <(files "$2"); then
        echo "  processor files differ:"
        diff <(gunzip -c "$REF/$1/files.gz" | grep -a '^===') <(files "$2" | grep -a '^===') | head -4 || true
        diff -a <(gunzip -c "$REF/$1/files.gz") <(files "$2") | head -6 || true
        r=1
    fi
    if ! cmp -s <(gunzip -c "$REF/$1/log.gz") <(logBody "$2"); then
        echo "  log differs:"; diff <(gunzip -c "$REF/$1/log.gz") <(logBody "$2") | head -6 || true
        r=1
    fi
    return $r
}

fail=0
for c in $CASES; do
    if run "$WORK/cases/$c" && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -n 3 "$WORK/cases/$c"/log.*; fail=1
    fi
done

if run "$WORK/control/cyclic" && compare cyclic "$WORK/control/cyclic" > /dev/null; then
    echo "control (moved vertex) unexpectedly PASSED"; fail=1
else
    echo "control (moved vertex) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "decomposePar2412 validation PASSED"; else echo "decomposePar2412 validation FAILED"; exit 1; fi
