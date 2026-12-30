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
# "overset": an overset back patch (libs overset, a pointMesh/boundary).
# "flux": binary, fixedFluxPressure patches, a 0/cellDist field. "random":
# method random. "ami": cyclicAMI patches whose fields take their
# entries from v2412's caseDicts/setConstraintTypes (value: the internal
# field).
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

CASES="cyclic zones region regions collated coded overset flux random ami expr func1 timeMesh"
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

# "overset": "cyclic" (no cloud, no area mesh) with its back patch an
# overset patch (first, as overset wants) and libs (overset), -cellDist,
# and a constant/polyMesh/pointMesh/boundary of the mesh's own patches:
# v2412 writes no processor pointMesh/boundary for it, and its overset
# patch fields keep a given value (else the cells' values).
ov="$WORK/cases/overset"
cp -r "$WORK/cases/cyclic" "$ov"
rm -rf "$ov/post.py" "$ov/faMesh" "$ov/system/finite-area" "$ov/0/finite-area"
echo "-cellDist" > "$ov/args"
printf '\nlibs (overset);\n' >> "$ov/system/controlDict"
python3 - "$ov" << 'EOF'
import re, sys, os
d = sys.argv[1]
b = open(d + "/system/blockMeshDict").read()
line = re.search(r"\n    back \{ type patch;[^\n]*\n", b).group(0)
b = b.replace(line, "\n", 1).replace("\n    left {", line.replace("type patch;", "type overset;") + "    left {", 1)
open(d + "/system/blockMeshDict", "w").write(b)
for name, new in (("T", "back { type overset; }"), ("U", "back { type overset; }"),
                  ("p", "back { type overset; value uniform 0; }")):
    t = open(d + "/0/" + name).read()
    t, n = re.subn(r"    back \{ type [^\n]*\n", "    " + new + "\n", t)
    assert n == 1
    open(d + "/0/" + name, "w").write(t)
os.makedirs(d + "/extra/pointMesh")
with open(d + "/extra/pointMesh/boundary", "w") as f:
    f.write("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       pointBoundaryMesh;\n"
            "    location    \"constant/polyMesh/pointMesh\";\n    object      boundary;\n}\n\n6\n(\n")
    for n, t, g in (("back", "patch", "overset"), ("left", "cyclic", "cyclic"), ("right", "cyclic", "cyclic"),
                    ("bottom", "wall", "wall"), ("top", "wall", "wall"), ("front", "patch", "")):
        f.write("    %s\n    {\n        type            %s;\n" % (n, t))
        if g:
            f.write("        inGroups        1(%s);\n" % g)
        f.write("    }\n")
    f.write(")\n")
EOF

# "flux": "zones" (binary) without -cellDist and with a 0/cellDist field
# (v2412 leaves it out), p's bottom a fixedFluxPressure with only a value
# (written back as the cells' values with a zero gradient) and its front
# one with a nonuniform gradient and value (kept as they are).
fx="$WORK/cases/flux"
cp -r "$WORK/cases/zones" "$fx"
: > "$fx/args"
cat > "$fx/post.py" << 'EOF'
import re
b = open("constant/polyMesh/boundary").read()
n = int(re.search(r"\n    front\n    \{[^}]*nFaces\s+(\d+);", b).group(1))
p = open("0/p").read()
grad = "nonuniform List<scalar> %d(%s)" % (n, " ".join("%g" % (0.1 * i - 0.3) for i in range(n)))
val = "nonuniform List<scalar> %d(%s)" % (n, " ".join("%g" % (1.5 + 0.01 * i) for i in range(n)))
p, k1 = re.subn(r"    bottom \{ type zeroGradient; \}", "    bottom { type fixedFluxPressure; value uniform 0; }", p)
p, k2 = re.subn(r"    front \{ type zeroGradient; \}",
                "    front { type fixedFluxPressure; gradient %s; value %s; }" % (grad, val), p)
assert k1 == 1 and k2 == 1
open("0/p", "w").write(p)
open("0/cellDist", "w").write(re.sub(r"object\s+p;", "object      cellDist;", open("0/p").read()))
EOF

# "random": "cyclic" with method random (agglom 2) on 3 processors and no
# constraints (its cyclics split into processorCyclic patches).
rd="$WORK/cases/random"
cp -r "$WORK/cases/cyclic" "$rd"
python3 - "$rd/system/decomposeParDict" << 'EOF'
import sys
t = open(sys.argv[1]).read()
k = t.index("numberOfSubdomains")
open(sys.argv[1], "w").write(t[:k] + "numberOfSubdomains 3;\nmethod          random;\nrandomCoeffs { agglom 2; }\n")
EOF

# "ami": "cyclic" (no cloud, no area mesh) with its cyclics as cyclicAMI
# patches and the fields' coupled patches from #includeEtc
# "caseDicts/setConstraintTypes": v2412's copy gives cyclicAMI the
# internal field as its value (no AMI evaluation). Vela reads its own
# built-in copy (no OpenFOAM etc directory). Its U's bottom is a
# rotatingWallVelocity without a value (the constructor evaluates the
# wall velocity).
am="$WORK/cases/ami"
cp -r "$WORK/cases/cyclic" "$am"
rm -rf "$am/post.py" "$am/faMesh" "$am/system/finite-area" "$am/0/finite-area"
: > "$am/args"
python3 - "$am" << 'EOF'
import re, sys
d = sys.argv[1]
b = open(d + "/system/blockMeshDict").read()
b, n = re.subn(r"type cyclic; neighbourPatch (\w+);",
               lambda m: "type cyclicAMI; neighbourPatch %s; transform translational; separationVector (%s 0 0);"
               % (m.group(1), "3.4" if m.group(1) == "right" else "-3.4"), b)
assert n == 2
open(d + "/system/blockMeshDict", "w").write(b)
for name in ("T", "U", "p"):
    t = open(d + "/0/" + name).read()
    t, n = re.subn(r"    left \{ type cyclic; \}\n    right \{ type cyclic; \}\n",
                   "    #includeEtc \"caseDicts/setConstraintTypes\"\n", t)
    assert n == 1
    # (v2412 cannot expand $internalField from a nonuniform list there)
    t = re.sub(r"internalField\s+nonuniform List<scalar> \d+\s*\([^)]*\)\s*;", "internalField   uniform 0.5;", t)
    if name == "U":
        # (a rotating wall without a value: the constructor evaluates it)
        t, n = re.subn(r"    bottom \{ type noSlip; \}\n",
                       "    bottom { type rotatingWallVelocity; origin (0.3 -0.2 0.1); axis (0.2 0.1 1); omega 7.5; }\n", t)
        assert n == 1
    open(d + "/0/" + name, "w").write(t)
t = open(d + "/system/decomposeParDict").read()
open(d + "/system/decomposeParDict", "w").write(t[:t.index("numberOfSubdomains")] +
                                                "numberOfSubdomains 4;\nmethod          simple;\ncoeffs { n (2 2 1); }\n")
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
        if [ "$(basename "$PWD")" = ami ] && [ "${MAKE_REFERENCE:-}" != 1 ]; then
            env -u FOAM_ETC -u WM_PROJECT_DIR "${DECOMPOSE[@]}" "${args[@]}" > log.decomposePar 2>&1
        else
            "${DECOMPOSE[@]}" "${args[@]}" > log.decomposePar 2>&1
        fi)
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
