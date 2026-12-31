#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela reconstructPar` on OpenFOAM v2412 cases against the log and the
# reconstructed time directory v2412's reconstructPar wrote, stored gzipped
# in tests/utilities/data/reconstructPar2412 (CI has no v2412). The cases
# are make_decompose_par2412_cases.py's "cyclic" (with its cloud and its
# finite-area mesh and fields, an edge field among them, see edgeField()), "region" (-region fluid, a uniform/ directory),
# "regions" (-allRegions over fluid and solid, uniform/ in both places) and
# "collated" (decomposed with -fileHandler collated: read from processors4/),
# "coded" ("region" with coded and expression patch fields, see coded()),
# "collisions" ("cyclic" with collision records in its cloud), "moved"
# ("cyclic" with each processor's points at 0.25 moved, see moved()) and
# "regionsNew" ("regions" reconstructed with -allRegions -newTimes
# -noFunctionObjects, its
# processor files as a solver writes them, see solverWritten()):
# meshed and decomposed (vela, or v2412 for the reference), each
# processor's 0/ copied to 0.25/ (one value per processor changed), then
# reconstructed with -time 0.25 ("regionsNew": every new time, 0.5 being
# there already).
#
# The log from "Create time" on (the case path masked) and every file under
# 0.25/ (from the FoamFile line) must be identical.
# Must-fail control: "cyclic" with one more value changed on processor1
# must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/reconstruct_par2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "reconstruct_par2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reconstruct_par2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/reconstructPar2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES=${RECONSTRUCT_PAR2412_CASES:-"cyclic region regions collated coded regionsNew collisions moved timeMesh"}
rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases"
mkdir -p "$WORK/control"
cp -r "$WORK/cases/cyclic" "$WORK/control/cyclic"
cp -r "$WORK/cases/region" "$WORK/cases/coded"
# "collisions": "cyclic" whose cloud also has collision records, lists of
# lists per particle (labelFieldField, vectorFieldField; empty, one and
# several entries, components written as -0).
cp -r "$WORK/cases/cyclic" "$WORK/cases/collisions"
cp -r "$WORK/cases/cyclic" "$WORK/cases/moved"
# "timeMesh": "cyclic" without its cloud and finite-area mesh, the mesh in
# 0/polyMesh too (its points stretched in x), as PDRMesh leaves a case: the
# processors' meshes are only in their 0/polyMesh.
cp -r "$WORK/cases/cyclic" "$WORK/cases/timeMesh"
rm -f "$WORK/cases/timeMesh/faMesh"
cat > "$WORK/cases/timeMesh/post.py" << 'PYEOF'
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
PYEOF
cat >> "$WORK/cases/collisions/post.py" << 'PYEOF'


def lists(name, cls, item):
    items = []
    for i in range(len(parts)):
        m = (i * 7) % 4
        e = [item(i, j) for j in range(m)]
        items.append("%d(%s)" % (m, " ".join(e)))
    write(name, cls, items)


lists("collisionRecordsPairAccessed", "labelFieldField", lambda i, j: str((i + j) % 2))
lists("collisionRecordsPairData", "vectorFieldField",
      lambda i, j: "(%s 1.25e-%d %.9g)" % ("-0" if (i + j) % 3 == 0 else "0.5", 3 + j, 0.003 * (i + 1)))
PYEOF
cp -r "$WORK/cases/regions" "$WORK/cases/regionsNew"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    BLOCK=(blockMesh); DECOMPOSE=(decomposePar); RECONSTRUCT=(reconstructPar); FAMESH=(makeFaMesh)
else
    BLOCK=("$BUILD/vela" blockMesh); DECOMPOSE=("$BUILD/vela" decomposePar); RECONSTRUCT=("$BUILD/vela" reconstructPar)
    FAMESH=("$BUILD/vela" makeFaMesh)
fi

# Each processor's 0/ as 0.25/, its first internal value of p (the
# processor number added to it) changed, so that the reconstruction is
# seen to put every processor's values in place.
later() {  # case dir, extra shift
    local p
    # (A collated case's blocks are copied as they are.)
    for p in "$1"/processors*; do
        [ -d "$p" ] && cp -r "$p/0" "$p/0.25"
    done
    for p in "$1"/processor[0-9]*; do
        [ -d "$p" ] || continue
        local n=${p##*processor}
        cp -r "$p/0" "$p/0.25"
        local f
        f=$(find "$p/0.25" -name p -type f | head -1)
        python3 - "$f" "$n" "$2" << 'EOF'
import re, sys
path, n, extra = sys.argv[1], int(sys.argv[2]), float(sys.argv[3] or 0)
text = open(path).read()
m = re.search(r"internalField\s+nonuniform List<scalar>\s*\n(\d+)\n\(\n([^\n]+)\n", text)
if m:
    v = float(m.group(2)) + n + 0.5 + (extra if n == 1 else 0)
    text = text[:m.start(2)] + repr(v) + text[m.end(2):]
    open(path, "w").write(text)
EOF
    done
}

# "cyclic": an edge field (finite-area edgeScalarField phis) in each
# processor's 0.25/finite-area, as a film solver writes it: one value per
# edge from its undecomposed edge (edgeProcAddressing), processor patches
# and constraint patches as their type, the others calculated (empty ones
# empty).
edgeField() {  # case dir
    local p
    for p in "$1"/processor[0-9]*; do
        python3 - "$p" << 'EOF'
import os, re, sys
p = sys.argv[1]
fa = os.path.join(p, "constant/finite-area/faMesh")
txt = open(os.path.join(fa, "edgeProcAddressing")).read()
m = re.search(r"\n(\d+)\s*\(", txt[txt.index("}"):])
body = txt[txt.index("}"):][m.end():]
addr = [int(v) for v in body.replace(")", " ").split()[:int(m.group(1))]]
b = open(os.path.join(fa, "faBoundary")).read()
patches = [(n, t, int(c)) for n, t, c in re.findall(
    r"\n    (\w+)\n    \{\n        type\s+(\w+);[^}]*?edgeLabels\s+List<label>\s+(\d+)", b)]
n_int = len(addr) - sum(c for _, _, c in patches)
val = lambda i: "%.9g" % (1 + 0.001 * addr[i] + 0.0001 * i)
out = ["FoamFile { version 2.0; format ascii; arch \"LSB;label=32;scalar=64\"; class edgeScalarField; "
       "location \"0.25/finite-area\"; object phis; }",
       "dimensions      [0 3 -1 0 0 0 0];", "",
       "internalField   nonuniform List<scalar> %d(%s);" % (n_int, " ".join(val(i) for i in range(n_int))), "",
       "boundaryField", "{"]
start = n_int
for n, t, c in patches:
    if t == "empty":
        out.append("    %s { type empty; value nonuniform List<scalar> 0(); }" % n)
    else:
        ty = t if t in ("processor", "symmetry", "wedge") else "calculated"
        out.append("    %s { type %s; value nonuniform List<scalar> %d(%s); }" % (
            n, ty, c, " ".join(val(start + i) for i in range(c))))
    start += c
out.append("}")
os.makedirs(os.path.join(p, "0.25/finite-area"), exist_ok=True)
open(os.path.join(p, "0.25/finite-area/phis"), "w").write("\n".join(out) + "\n")
EOF
    done
}

run() {  # case dir, extra shift
    local args=() blockArgs=() regions=() recArgs=()
    read -r -a args < "$1/args" || true
    [ -f "$1/blockArgs" ] && read -r -a blockArgs < "$1/blockArgs"
    [ -f "$1/blockRegions" ] && read -r -a regions < "$1/blockRegions"
    recArgs=("${blockArgs[@]}")
    [ ${#regions[@]} -gt 0 ] && recArgs=(-allRegions)
    # (reconstructPar builds an fvMesh: it reads fvSchemes and fvSolution.)
    local d
    for d in "$1/system" "$1/system/fluid" "$1/system/solid"; do
        [ -d "$d" ] || continue
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }' \
            'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
            'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
            'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }' > "$d/fvSchemes"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' > "$d/fvSolution"
    done
    (cd "$1" && if [ ${#regions[@]} -gt 0 ]; then
        for r in "${regions[@]}"; do "${BLOCK[@]}" -region "$r" >> log.blockMesh 2>&1 || exit 1; done
    else
        "${BLOCK[@]}" "${blockArgs[@]}" > log.blockMesh 2>&1
    fi && { [ ! -f post.py ] || python3 post.py; } &&
        { [ ! -f faMesh ] || "${FAMESH[@]}" > log.makeFaMesh 2>&1; } &&
        "${DECOMPOSE[@]}" "${args[@]}" > log.decomposePar 2>&1) || return 1
    later "$1" "$2"
    [ "$(basename "$1")" != cyclic ] || edgeField "$1"
    [ "$(basename "$1")" != moved ] || moved "$1"
    [ "$(basename "$1")" != timeMesh ] || rm -rf "$1"/processor*/0.25/polyMesh
    if [ "$(basename "$1")" = coded ]; then
        coded "$1"
        if [ "${MAKE_REFERENCE:-}" = 1 ]; then
            # (The first run compiles the library and says so.)
            (cd "$1" && "${RECONSTRUCT[@]}" -time 0.25 "${recArgs[@]}" > log.compile 2>&1) || return 1
            rm -rf "$1/0.25"
        else
            mkdir -p "$1/dynamicCode/platforms/linux64GccDPInt32Opt/lib"
            : > "$1/dynamicCode/platforms/linux64GccDPInt32Opt/lib/libfrontU_0.so"
            : > "$1/dynamicCode/platforms/linux64GccDPInt32Opt/lib/libfrontDisp_0.so"
        fi
    fi
    if [ "$(basename "$1")" = regionsNew ]; then
        solverWritten "$1"
        (cd "$1" && "${RECONSTRUCT[@]}" -allRegions -newTimes -noFunctionObjects > log.reconstructPar 2>&1)
        return
    fi
    (cd "$1" && "${RECONSTRUCT[@]}" -time 0.25 "${recArgs[@]}" > log.reconstructPar 2>&1)
}

# "regionsNew": the solid's top patch field (a thermoTools type, generic to
# reconstructPar) as the solver writes it: list entries with equal values
# and its value before other entries; one internal value of p under
# VSMALL (read as 0). Then 0.25/ copied to 0.5/ on every processor, and an
# empty 0.5/ in the case, so that -newTimes reconstructs 0.25 only, for
# both regions.
solverWritten() {  # case dir
    python3 - "$1"/processor[0-9]* << 'EOF'
import re, sys
for d in sys.argv[1:]:
    b = open(d + "/constant/solid/polyMesh/boundary").read()
    n = int(re.search(r"\btop\s*\{[^}]*nFaces\s+(\d+);", b).group(1))
    lst = lambda v: "nonuniform List<scalar> %d\n(\n%s)\n" % (n, "".join("%s\n" % v for _ in range(n)))
    f = d + "/0.25/solid/T"
    t = open(f).read()
    top = ("    top\n    {\n        type            compressible::turbulentTemperatureRadCoupledMixed;\n"
           "        refValue        " + lst("301.5") + ";\n        refGradient     uniform 0;\n"
           "        valueFraction   " + lst("0.015384615") + ";\n        source          uniform 0;\n"
           "        value           " + lst("301.25") + ";\n        Tnbr            T;\n"
           "        logInterval     -1;\n        kappaMethod     solidThermo;\n"
           "        thicknessLayers ( 0.001 );\n        kappaLayers     ( 0.0005 );\n    }\n")
    t, k = re.subn(r"    top\n    \{\n.*?\n    \}\n", lambda m: top, t, count=1, flags=re.S)
    assert k == 1, f
    open(f, "w").write(t)
    f = d + "/0.25/fluid/p"
    t = open(f).read()
    m = re.search(r"internalField\s+nonuniform List<scalar>\s*\n(\d+)\n\(\n[^\n]+\n([^\n]+)\n", t)
    assert m, f
    t = t[:m.start(2)] + "1.25e-310" + t[m.end(2):]
    open(f, "w").write(t)
EOF
    local p
    for p in "$1"/processor[0-9]*; do cp -r "$p/0.25" "$p/0.5"; done
    mkdir -p "$1/0.5"
}

# "moved": every processor's points at 0.25 (polyMesh/points) its constant
# ones stretched in y and shifted in z, as a moving mesh writes them: the
# complete points are reconstructed and the cloud's positions are those in
# the moved mesh (its barycentric coordinates as they are).
moved() {  # case dir
    python3 - "$1"/processor[0-9]* << 'EOF'
import os, re, sys
for d in sys.argv[1:]:
    src = open(d + "/constant/polyMesh/points").read()
    m = re.search(r"\n(\d+)\n\(\n", src)
    n = int(m.group(1))
    lines = src[m.end():].split("\n")
    pts = []
    for line in lines[:n]:
        x, y, z = (float(v) for v in line.strip("()").split())
        pts.append("(%r %r %r)" % (x, y * 1.03125, z + 0.0625))
    head = src[:m.start()].replace('location    "constant/polyMesh";', 'location    "0.25/polyMesh";')
    os.makedirs(d + "/0.25/polyMesh", exist_ok=True)
    open(d + "/0.25/polyMesh/points", "w").write(head + "\n%d\n(\n" % n + "\n".join(pts) + "\n" + "\n".join(lines[n:]))
EOF
}

# "coded": U's and pointDisplacement's front patches a codedFixedValue, T's bottom patch a
# uniformFixedValue of an expression PatchFunction1, in every processor's
# 0.25/fluid.
coded() {  # case dir
    python3 - "$1"/processor*/0.25/fluid << 'EOF'
import re, sys
for d in sys.argv[1:]:
    # (The same line numbers whichever decomposePar wrote the file.)
    u = "// reconstructPar2412 gate\n" * 7 + "FoamFile" + open(d + "/U").read().split("FoamFile", 1)[1]
    u = re.sub(r"(    front\n    \{\n)        type            fixedValue;\n",
               "\\1        type            codedFixedValue;\n        name            frontU;\n"
               "        code            #{\n            operator==(vector(1, 0, 0));\n        #};\n", u)
    open(d + "/U", "w").write(u)
    t = open(d + "/T").read()
    t = re.sub(r"(    bottom\n    \{\n)        type            fixedValue;\n",
               "\\1        type            uniformFixedValue;\n        uniformValue\n        {\n"
               "            type            expression;\n            variables       ( \"a = 300\" );\n"
               "            expression      #{ a + 10 #};\n        }\n", t)
    open(d + "/T", "w").write(t)
    # A point field with a codedFixedValue patch (the XiDyMFoam
    # oscillatingCylinder form).
    pv = ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       pointVectorField;\n"
          "    object      pointDisplacement;\n}\n\ndimensions      [0 1 0 0 0 0 0];\n\n"
          "internalField   uniform (0 0 0);\n\nboundaryField\n{\n"
          "    \"(left|right)\"\n    {\n        type            cyclic;\n    }\n"
          "    \"(bottom|top|back)\"\n    {\n        type            fixedValue;\n        value           uniform (0 0 0);\n    }\n"
          "    front\n    {\n        type            codedFixedValue;\n        value           uniform (0 0.001 0);\n"
          "        name            frontDisp;\n        code            #{\n"
          "            operator==(vector(0, 0.001, 0));\n        #};\n    }\n"
          "    \"procBoundary.*\"\n    {\n        type            processor;\n    }\n}\n")
    open(d + "/pointDisplacement", "w").write(pv)
EOF
}

files() {  # case dir
    (cd "$1" && find 0.25 \( -type f -o -type l \) | LC_ALL=C sort | while read -r f; do
        echo "=== $f"
        if [ -L "$f" ]; then readlink "$f"; else sed -n '/^FoamFile/,$p' "$f"; fi
    done)
}
logBody() {  # case dir
    sed -n '/^Create time/,$p' "$1/log.reconstructPar" | sed -e "s|$1|<case>|g"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reconstructPar >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    for c in $CASES; do
        d="$WORK/cases/$c"
        rm -rf "${REF:?}/$c"
        mkdir -p "$REF/$c"
        run "$d" 0 || { echo "OpenFOAM failed for $c"; tail -5 "$d"/log.*; exit 1; }
        logBody "$d" | gzip -9n > "$REF/$c/log.gz"
        files "$d" | gzip -9n > "$REF/$c/files.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir -> 0 when the log and files match
    local r=0
    if ! cmp -s <(gunzip -c "$REF/$1/files.gz") <(files "$2"); then
        echo "  reconstructed files differ:"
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
    if run "$WORK/cases/$c" 0 && compare "$c" "$WORK/cases/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -n 3 "$WORK/cases/$c"/log.*; fail=1
    fi
done

if run "$WORK/control/cyclic" 0.125 && compare cyclic "$WORK/control/cyclic" > /dev/null; then
    echo "control (changed value) unexpectedly PASSED"; fail=1
else
    echo "control (changed value) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "reconstructPar2412 validation PASSED"; else echo "reconstructPar2412 validation FAILED"; exit 1; fi
