#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the tutorial compressible/rhoSimpleFoam/gasMixing/
# injectorPipe (copied at run time): VelaCFD (the `vela` command) against a
# real OpenFOAM installation. The case's function objects sample three
# triangulated planes (sampledTriSurfaceMesh, source cells, stored on the
# registry) and use them: fluxSummary (mode functionObjectSurface, phi
# rhoU), surfaceFieldValue (regionType functionObjectSurface,
# weightedAreaIntegrate of tracer0 weighted by rhoU) and fieldAverage
# (subRegion <surface>: means written to <time>/functionObjectObjects/).
# Its ddtSchemes is Euler although the solver is steady: v1912's turbulence
# models and scalarTransport keep their time derivative (deltaT 1).
#
# Mesh: the tutorial's surfaceFeatureExtract/blockMesh/snappyHexMesh run
# serially with OpenFOAM (74,650 cells).
#
# Case changes (both codes): ASCII output with 12 digits; linear solvers
# converged to 1e-13 (PCG/DIC for p); SIMPLE rhoMin/rhoMax as plain numbers.
# 1) The tutorial's schemes, one iteration: U, p, T, rho, k, epsilon, nut,
#    alphat, phi to 1e-8.
# 2) Upwind convection, four iterations: the fields to 1e-8, and the
#    function objects' output (fluxSummary and surfaceFieldValue .dat,
#    fieldAverage surface means) to 1e-8. (With limitedLinear, round-off in
#    the nearly uniform energy and velocity regions flips limiters from the
#    second iteration, in OpenFOAM against itself too.)
#
# 3) Decomposed (hierarchical 2 2 1, mpirun -np 4, upwind, four
#    iterations): each sampled triangle on the processor with the nearest
#    cell; the function objects' .dat output and each processor's surface
#    means to 1e-8. Skipped without mpirun or a VelaCFD built with MPI.
#
# Must-fail control: plane-0.25.stl moved by 2 mm along x in the VelaCFD
# copy (other cells sampled).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/injector_pipe_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: injector_pipe_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS_CMP="$HERE/compare_fields.py"
export VELA_SOLVER_SELECTION=exact

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoSimpleFoam/gasMixing/injectorPipe" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
SRC=$TUT/compressible/rhoSimpleFoam/gasMixing/injectorPipe
echo "== OpenFOAM: $(command -v rhoSimpleFoam), tutorial: $SRC, work dir: $WORK"

# The Ubuntu/Debian v1912 package aborts whenever controlDict has
# `functions` (dictionary::digest); a preloaded stub returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

# --- mesh ----------------------------------------------------------------------
m="$WORK/mesh"
rm -rf "${m:?}"
cp -r "$SRC" "$m"
chmod -R u+w "$m"
(cd "$m" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 && blockMesh > log.blockMesh 2>&1 &&
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) || { echo "meshing failed"; tail "$m"/log.*; exit 1; }

# setup <dir> <iterations> <upwind 0|1>
setup() {
    local d=$1 n=$2 up=$3
    rm -rf "${d:?}"
    mkdir -p "$d"
    cp -r "$m/constant" "$m/system" "$d/"
    cp -r "$SRC/0.orig" "$d/0"
    chmod -R u+w "$d"
    python3 - "$d/system" "$n" "$up" <<'PY'
import re, sys
d, n, up = sys.argv[1], sys.argv[2], sys.argv[3] == "1"
def edit(name, pairs, regex=()):
    p = d + "/" + name
    s = open(p).read()
    for a, b in pairs:
        if a not in s:
            sys.exit("%s: '%s' not found" % (name, a))
        s = s.replace(a, b)
    for a, b in regex:
        s, k = re.subn(a, b, s, flags=re.M)
        if k == 0:
            sys.exit("%s: /%s/ not found" % (name, a))
    open(p, "w").write(s)
edit("controlDict", [("endTime         1200;", "endTime         %s;" % n),
                     ("writeInterval   100;", "writeInterval   %s;" % n)],
     [(r"^writeFormat\s+binary;", "writeFormat     ascii;"), (r"^writePrecision\s+6;", "writePrecision  12;")])
edit("fvSolution",
     [("solver          GAMG;", "solver          PCG; preconditioner DIC; maxIter 20000;"),
      ("tolerance       1e-08;\n        relTol          0.05;", "tolerance       1e-13;\n        relTol          0;"),
      ("tolerance       1e-06;\n        relTol          0.1;", "tolerance       1e-13;\n        relTol          0; maxIter 2000;"),
      ("tolerance       1e-06;\n        relTol          0;", "tolerance       1e-13;\n        relTol          0;"),
      ("tolerance       1e-05;", "tolerance       1e-13;")],
     # VelaCFD reads the dimensioned form in a later version.
     [(r"(rho(Min|Max))\s+\1\s+\[[^\]]*\]\s+", r"\1 ")])
if up:
    edit("fvSchemes", [], [(r"Gauss limitedLinearV? 1;", "Gauss upwind;")])
PY
}

fail=0
runPair() {  # <name> <iterations> <upwind>
    local o="$WORK/$1" v="$WORK/$1_vela"
    setup "$o" "$2" "$3"
    setup "$v" "$2" "$3"
    (cd "$o" && LD_PRELOAD="$PRELOAD" rhoSimpleFoam > log.rhoSimpleFoam 2>&1) ||
        { echo "rhoSimpleFoam failed"; tail "$o/log.rhoSimpleFoam"; exit 1; }
    (cd "$v" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$v/log.vela"; exit 1; }
}

# numbers <vela-file> <openfoam-file>: same layout, numbers to 1e-8.
numbers() {
    python3 - "$1" "$2" <<'PY'
import re, sys
num = re.compile(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?")
a, b = (open(p).read() for p in sys.argv[1:3])
if "FoamFile" in b:  # field files: compare from the dimensions on
    a, b = a[a.index("dimensions"):], b[b.index("dimensions"):]
ta, tb = num.split(a), num.split(b)
na, nb = [m.group(0) for m in num.finditer(a)], [m.group(0) for m in num.finditer(b)]
if len(na) != len(nb):
    print("  %s: %d numbers, OpenFOAM %d" % (sys.argv[1], len(na), len(nb))); sys.exit(1)
scale = max([abs(float(x)) for x in nb] + [1e-30])
worst = 0.0
for x, y in zip(na, nb):
    worst = max(worst, abs(float(x) - float(y)) / scale)
name = "/".join(sys.argv[1].split("/")[-3:])
print("  %s: max diff %.2e of the largest value%s" % (name, worst, "  FAILED" if worst > 1e-8 else ""))
sys.exit(1 if worst > 1e-8 else 0)
PY
}

echo "== 1) the tutorial's schemes, 1 iteration"
runPair schemes 1 0
python3 "$FIELDS_CMP" "$WORK/schemes_vela/1" "$WORK/schemes/1" 1e-8 U p T rho k epsilon nut alphat phi || fail=1

echo "== 2) upwind, 4 iterations, function objects"
runPair upwind 4 1
python3 "$FIELDS_CMP" "$WORK/upwind_vela/4" "$WORK/upwind/4" 1e-8 U p T rho k epsilon nut alphat phi tracer0 || fail=1
compareFOs() {  # <vela-case>
    local ok=0 f r
    for f in "$WORK"/upwind/postProcessing/*/0/*.dat "$WORK"/upwind/4/functionObjectObjects/*/*; do
        r=${f#"$WORK"/upwind/}
        [ -f "$1/$r" ] || { echo "  $r: missing"; ok=1; continue; }
        numbers "$1/$r" "$f" || ok=1
    done
    return $ok
}
compareFOs "$WORK/upwind_vela" || fail=1

echo "== 3) decomposed, upwind, 4 iterations, function objects"
MPIRUN="mpirun --oversubscribe"
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
if ! command -v mpirun > /dev/null; then
    echo "  SKIPPED (mpirun not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "  SKIPPED (VelaCFD built without MPI)"
else
    o="$WORK/decomposed" v="$WORK/decomposed_vela"
    setup "$o" 4 1
    cat > "$o/system/decomposeParDict" << 'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}
numberOfSubdomains 4;
method          hierarchical;
coeffs
{
    n           (2 2 1);
}
EOF
    (cd "$o" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed"; tail "$o/log.decomposePar"; exit 1; }
    rm -rf "${v:?}"
    cp -r "$o" "$v"
    (cd "$o" && LD_PRELOAD="$PRELOAD" $MPIRUN -np 4 -x LD_PRELOAD rhoSimpleFoam -parallel > log.rhoSimpleFoam 2>&1) ||
        { echo "rhoSimpleFoam -parallel failed"; tail "$o/log.rhoSimpleFoam"; exit 1; }
    (cd "$v" && $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
        { echo "vela -parallel failed"; tail -20 "$v/log.vela"; exit 1; }
    for f in "$o"/postProcessing/*/0/*.dat "$o"/processor*/4/functionObjectObjects/*/*; do
        r=${f#"$o"/}
        [ -f "$v/$r" ] || { echo "  $r: missing"; fail=1; continue; }
        numbers "$v/$r" "$f" || fail=1
        # (an empty surface field: the written form)
        if grep -q "^value *nonuniform 0()" "$f" && ! cmp -s <(grep "^value" "$f") <(grep "^value" "$v/$r"); then
            echo "  $r: empty field written as $(grep "^value" "$v/$r")  FAILED"; fail=1
        fi
    done
fi

c="$WORK/upwind_control"
setup "$c" 4 1
surfaceTransformPoints -translate '(0.002 0 0)' "$SRC/constant/triSurface/plane-0.25.stl" \
    "$c/constant/triSurface/plane-0.25.stl" > "$c/log.transform" 2>&1 || { echo "surfaceTransformPoints failed"; exit 1; }
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "control: vela failed"; tail "$c/log.vela"; exit 1; }
if compareFOs "$c" > "$c/compare.txt" 2>&1; then
    echo "  must-fail control (plane moved): PASSED the comparison"; cat "$c/compare.txt"; fail=1
else
    echo "  must-fail control (plane moved): detected (as required)"
fi

[ $fail = 0 ] && echo "injectorPipe gate: PASS" || echo "injectorPipe gate: FAIL"
exit $fail
