#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela reconstructPar` on OpenFOAM v2412 cases against the log and the
# reconstructed time directory v2412's reconstructPar wrote, stored gzipped
# in tests/utilities/data/reconstructPar2412 (CI has no v2412). The cases
# are make_decompose_par2412_cases.py's "cyclic" (with its cloud and its
# finite-area mesh and fields), "region" (-region fluid, a uniform/ directory),
# "regions" (-allRegions over fluid and solid, uniform/ in both places) and
# "collated" (decomposed with -fileHandler collated: read from processors4/),
# "coded" ("region" with coded and expression patch fields, see coded())
# and "regionsNew" ("regions" reconstructed with -allRegions -newTimes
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

CASES="cyclic region regions collated coded regionsNew"
rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases"
mkdir -p "$WORK/control"
cp -r "$WORK/cases/cyclic" "$WORK/control/cyclic"
cp -r "$WORK/cases/region" "$WORK/cases/coded"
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
    if [ "$(basename "$1")" = coded ]; then
        coded "$1"
        if [ "${MAKE_REFERENCE:-}" = 1 ]; then
            # (The first run compiles the library and says so.)
            (cd "$1" && "${RECONSTRUCT[@]}" -time 0.25 "${recArgs[@]}" > log.compile 2>&1) || return 1
            rm -rf "$1/0.25"
        else
            mkdir -p "$1/dynamicCode/platforms/linux64GccDPInt32Opt/lib"
            : > "$1/dynamicCode/platforms/linux64GccDPInt32Opt/lib/libfrontU_0.so"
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

# "coded": U's front patch a codedFixedValue, T's bottom patch a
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
    rm -rf "${REF:?}"
    for c in $CASES; do
        d="$WORK/cases/$c"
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
