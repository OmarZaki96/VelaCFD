#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the finite-area layer: VelaCFD (the `vela` command)
# against a real OpenFOAM v1912 installation, on the three finiteArea
# tutorials.
#   - makeFaMesh / checkFaMesh on planeTransport, sphereTransport and
#     cylinder: constant/faMesh/{faceLabels,faBoundary} byte-identical after
#     the banner, checkFaMesh's report identical line by line;
#   - planeTransport (surfactantFoam) and sphereTransport
#     (sphereSurfactantFoam): the tutorials' 60 steps with Cs solved to
#     1e-15, compared at 1e-10 at two times;
#   - cylinder (liquidFilmFoam): 50 steps with h and Us solved to 1e-30,
#     compared at 1e-5 (h, Us, ps, phis, phi2s). The film is nearly flat,
#     so the surface-tension term amplifies last-bit differences of h:
#     OpenFOAM against itself with PBiCG instead of PBiCGStab differs by
#     about 1e-6 here, as VelaCFD does;
#   - cylinderTutorial: the tutorial's own solver settings for 200 steps,
#     compared at 1e-4 at t = 0.02 and 0.04 (after about 0.05 s the
#     tutorial is so sensitive that OpenFOAM's two Krylov solvers disagree
#     by 10% in ps).
# VelaCFD runs with -strict, so the entries OpenFOAM does not read either
# (faSchemes snGradSchemes, faSolution PISO/SIMPLE, unused grad entries)
# are removed from the cases, and the planeTransport areaWrite function
# object is dropped.
#
# Must-fail controls: each comparison is repeated with a property changed
# by 0.1% in the VelaCFD copy (sphereTransport: the mesh scaled by 1.001),
# and that comparison must FAIL; makeFaMesh's control swaps two boundary
# entries of faMeshDefinition. A determinism gate runs 10 cylinder steps
# twice with binary output and requires identical bytes; its control
# changes rhol by one unit in the last place. Two refusal checks: the
# planeTransport tutorial as given (areaWrite function object) and a
# cylinder with an unsupported convection scheme must stop with an
# "unsupported" error.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/finiteArea/finite_area_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism and refusal gates).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: finite_area_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v liquidFilmFoam >/dev/null || { echo "OpenFOAM is not sourced (liquidFilmFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/finiteArea/liquidFilmFoam/cylinder" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/finiteArea"
echo "== OpenFOAM: $(command -v liquidFilmFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
fdRemove() {  # file entry...: removes the entries that exist
    local f=$1 e
    shift
    for e in "$@"; do
        if foamDictionary -entry "$e" "$f" >/dev/null 2>&1; then fd -entry "$e" -remove "$f"; fi
    done
}
copyTutorial() {  # dst tutorial
    rm -rf "$1"
    cp -r "$TUT/$2" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/[1-9]* "$1"/0.[0-9]* "$1"/log.* "$1"/Allrun* "$1"/Allclean
    if [ -f "$1/system/blockMeshDict" ]; then
        (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    fi
}
# Entries v1912 does not read either (vela -strict reports them).
trimUnread() {  # case
    fdRemove "$1/system/faSchemes" snGradSchemes "gradSchemes/grad(p)"
    fdRemove "$1/system/faSolution" PISO SIMPLE
}
newCase() {  # dst tutorial: a tutorial copy with its area mesh, ready to run
    copyTutorial "$1" "$2"
    (cd "$1" && makeFaMesh > log.makeFaMesh 2>&1) || { echo "$1: makeFaMesh failed"; exit 1; }
    local C="$1/system/controlDict"
    for e in "writeFormat ascii" "writePrecision 17" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$C"
    done
    trimUnread "$1"
}
tight() {  # case tolerance field...
    local c=$1 tol=$2 f
    shift 2
    for f in "$@"; do
        fd -entry "solvers/$f" -set "{ solver PBiCGStab; preconditioner DILU; tolerance $tol; relTol 0; maxIter 200; }" \
            "$c/system/faSolution"
    done
}
perturb() {  # file keyword factor|ulp: the value of "keyword name [dims] value;" or "keyword value;"
    python3 - "$1" "$2" "$3" <<'PY'
import math, re, sys
p, key, how = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(p).read()
m = re.compile(r"^(\s*" + re.escape(key) + r"\b[^;]*?)([-+0-9.eE]+)\s*;", re.M).search(s)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: {key} {old!r} -> {new!r}")
PY
}
fail=0

# --- makeFaMesh / checkFaMesh ------------------------------------------------------
afterBanner() { sed -n '/^\/\/ \* \* \*/,$p' "$1"; }
report() { sed -n '/^Time = /,$p' "$1" | grep -v '^ExecutionTime\|^End$'; }
meshCase() {  # name tutorial
    local name=$1 c="$WORK/mesh_$1" f
    if [ -n "${VELA_CASES:-}" ] && ! [[ mesh_$name =~ $VELA_CASES ]]; then return 0; fi
    copyTutorial "$c" "$2"
    rm -rf "${c}_vela" "${c}_control"
    cp -r "$c" "${c}_vela"
    cp -r "$c" "${c}_control"
    (cd "$c" && makeFaMesh > log.makeFaMesh 2>&1 && checkFaMesh > log.checkFaMesh 2>&1) ||
        { echo "mesh_$name: OpenFOAM makeFaMesh/checkFaMesh failed"; exit 1; }
    echo "== mesh_$name (makeFaMesh, checkFaMesh)"
    if ! (cd "${c}_vela" && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 && "$BUILD/vela" checkFaMesh > log.checkFaMesh 2>&1); then
        echo "  vela makeFaMesh/checkFaMesh failed"; tail -3 "${c}_vela"/log.*FaMesh; fail=1; return 0
    fi
    for f in faceLabels faBoundary; do
        if diff <(afterBanner "$c/constant/faMesh/$f") <(afterBanner "${c}_vela/constant/faMesh/$f") > /dev/null; then
            echo "  $f: identical"
        else
            echo "  $f: DIFFERENT"; fail=1
        fi
    done
    if diff <(report "$c/log.checkFaMesh") <(report "${c}_vela/log.checkFaMesh") > "${c}_vela/checkFaMesh.diff"; then
        echo "  checkFaMesh report: identical"
    else
        echo "  checkFaMesh report: DIFFERENT"; head -20 "${c}_vela/checkFaMesh.diff"; fail=1
    fi
    # Controls: checkFaMesh on the mesh scaled by 1.001 must report
    # differently; with two or more boundary entries, swapping the first two
    # in faMeshDefinition must change faBoundary.
    (cd "${c}_control" && transformPoints -scale '(1.001 1.001 1.001)' > log.transformPoints 2>&1 &&
        "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 && "$BUILD/vela" checkFaMesh > log.checkFaMesh 2>&1) ||
        { echo "  control run failed"; fail=1; return 0; }
    if diff <(report "$c/log.checkFaMesh") <(report "${c}_control/log.checkFaMesh") > /dev/null; then
        echo "  must-fail control (mesh scaled by 1.001): checkFaMesh report still identical"; fail=1
    else
        echo "  must-fail control (mesh scaled by 1.001): detected (as required)"
    fi
    if [ "$(grep -c ownerPolyPatch "$c/constant/faMesh/faMeshDefinition")" -lt 2 ]; then return 0; fi
    python3 - "${c}_control/constant/faMesh/faMeshDefinition" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index("boundary")
body = s[i:]
blocks = list(re.finditer(r"\n(\s*)(\w+)\s*\n\s*\{[^{}]*\}", body))
a, b = blocks[0], blocks[1]
body = body[: a.start()] + b.group(0) + body[a.end(): b.start()] + a.group(0) + body[b.end():]
open(p, "w").write(s[:i] + body)
print(f"  control: boundary entries {a.group(2)} and {b.group(2)} swapped")
PY
    (cd "${c}_control" && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1) || { echo "  control run failed"; fail=1; return 0; }
    if diff <(afterBanner "$c/constant/faMesh/faBoundary") <(afterBanner "${c}_control/constant/faMesh/faBoundary") > /dev/null; then
        echo "  must-fail control: faBoundary still identical, so the gate cannot see the change"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
meshCase planeTransport surfactantFoam/planeTransport
meshCase sphereTransport sphereSurfactantFoam/sphereTransport
meshCase cylinder liquidFilmFoam/cylinder

# --- solver cases ------------------------------------------------------------------
# name tolerance control-file control-keyword times fields
cases=()

c="$WORK/planeTransport"
newCase "$c" surfactantFoam/planeTransport
fdRemove "$c/system/controlDict" functions
tight "$c" 1e-15 Cs
cases+=("planeTransport 1e-10 constant/transportProperties Ds 3,6 Cs")

c="$WORK/sphereTransport"
newCase "$c" sphereSurfactantFoam/sphereTransport
tight "$c" 1e-15 Cs
cases+=("sphereTransport 1e-10 scale 1.001 3,6 Cs")

c="$WORK/cylinder"
newCase "$c" liquidFilmFoam/cylinder
cp -r "$c" "$WORK/cylinderTutorial"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 25 "$c/system/controlDict"
tight "$c" 1e-30 Us h
cases+=("cylinder 1e-5 constant/transportProperties rhol 0.005,0.01 h,Us,ps,phis,phi2s")

c="$WORK/cylinderTutorial"
fd -entry endTime -set 0.04 "$c/system/controlDict"
cases+=("cylinderTutorial 1e-4 constant/transportProperties sigma 0.02,0.04 h,Us,ps")

vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
app() { foamDictionary -entry application -value "$1/system/controlDict"; }
compareTimes() {  # vela-dir openfoam-dir tolerance times fields
    local v=$1 o=$2 tol=$3 rc=0 t
    for t in ${4//,/ }; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$v/$t" "$o/$t" "$tol" ${5//,/ } || rc=1
    done
    return $rc
}
for entry in "${cases[@]}"; do
    read -r name tol cfile ckey times fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    a=$(app "$c")
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && "$a" > "log.$a" 2>&1) || { echo "$name: $a failed"; tail "$c/log.$a"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    echo "== $name ($a, t = $times)"
    compareTimes "$v" "$c" "$tol" "$times" "$fields" || fail=1
    if [ "$cfile" = scale ]; then
        (cd "${v}_control" && transformPoints -scale "($ckey $ckey $ckey)" > log.transformPoints 2>&1) ||
            { echo "$name: transformPoints failed"; fail=1; continue; }
        echo "  control: mesh scaled by $ckey"
    else
        perturb "${v}_control/$cfile" "$ckey" 1.001
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if compareTimes "${v}_control" "$c" "$tol" "$times" "$fields" > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# --- determinism -------------------------------------------------------------------
# The same run twice gives identical bytes (binary output); one ULP in rhol
# gives different bytes.
d="$WORK/cylinder_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/cylinder" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.liquidFilmFoam
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
    fd -entry endTime -set 0.002 "$d$k/system/controlDict"
    fd -entry writeInterval -set 10 "$d$k/system/controlDict"
done
perturb "${d}ulp/constant/transportProperties" rhol ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (cylinder, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.002" "${d}2/0.002" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.002" "${d}ulp/0.002" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

# --- refusals ----------------------------------------------------------------------
refused() {  # name case-dir: vela must stop with an "unsupported" error
    if "$BUILD/vela" -case "$2" > "$2/log.vela" 2>&1; then
        echo "  $1: ran, but must be refused"; fail=1
    elif grep -q "unsupported" "$2/log.vela"; then
        echo "  $1: refused (as required)"
    else
        echo "  $1: failed without an \"unsupported\" error"; tail -3 "$2/log.vela"; fail=1
    fi
}
echo "== refusals"
r="$WORK/refuse_areaWrite"
copyTutorial "$r" surfactantFoam/planeTransport
(cd "$r" && makeFaMesh > log.makeFaMesh 2>&1)
refused "planeTransport tutorial (areaWrite function object)" "$r"
r="$WORK/refuse_vanLeer"
rm -rf "$r" && cp -r "$WORK/cylinder" "$r"
rm -rf "$r"/0.[0-9]*
fd -entry "divSchemes/div(phis,h)" -set "Gauss vanLeer" "$r/system/faSchemes"
refused "cylinder with div(phis,h) Gauss vanLeer" "$r"

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all finite-area gates passed"
