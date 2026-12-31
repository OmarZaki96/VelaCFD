#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the interfaceHeight function object (OpenFOAM v2006 and
# later; v1912, which CI installs, does not have it): the height of the
# interface along a line through each location, from a midPointAndFace
# sample set of alpha, written to height.dat (hB, hL) and position.dat.
#
# Case: interFoam laminar damBreak as CI installs it (v1912) with the v2412
# banner, converged linear solvers and 10 steps of 1e-3 s. Two objects:
# three vertical lines along gravity (cellPoint; the one at x = 0.3 ends on
# the obstacle), every second step; one horizontal line (direction (1 0 0))
# through the obstacle (two segments), liquid false, interpolationScheme
# cell. The files are compared with what OpenFOAM v2412 wrote for the same
# case, stored in tests/functionObjects/data/interfaceHeightV2412: the same
# layout and numbers within 1e-10.
# The case is also run decomposed on 4 processors, against the same files.
# Must-fail control: liquid false in the first object must differ.
#
# MAKE_REFERENCE=1 (with INTERFOAM set to a command that runs OpenFOAM
# v2412's interFoam in the current directory, default interFoam, and
# INTERFOAM_PAR to one that decomposes the case and runs it on 4
# processors) rewrites the stored reference. FOAM_TUTORIALS must point at the v1912 tutorials.
#
# Usage: tests/functionObjects/interface_height_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "interface_height_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: interface_height_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/interfaceHeightV2412"
FILES="ih1/0/height.dat ih1/0/position.dat ih2/0/height.dat ih2/0/position.dat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ] &&
        { TUT="$d/multiphase/interFoam/laminar/damBreak/damBreak"; break; }
done
[ -n "$TUT" ] || { echo "SKIP: no damBreak tutorial (set FOAM_TUTORIALS)"; exit 0; }

# makeCase dir liquid1
makeCase() {
    local c=$1 liquid=$2
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$c/"
    rm -f "$c/0/alpha.water.orig" "$c/system/sampling"
    cp "$TUT/0/alpha.water.orig" "$c/0/alpha.water"
    python3 - "$c" "$liquid" <<'PY'
import re, sys
c, liquid = sys.argv[1:3]
banner = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "| Version:  v2412                                                            |\n"
          "\\*---------------------------------------------------------------------------*/\n")
p = c + "/system/controlDict"
s = open(p).read()
s = s[s.index("FoamFile"):]
for k, v in (("endTime", "0.01"), ("deltaT", "0.001"), ("writeControl", "timeStep"), ("writeInterval", "10"),
             ("writePrecision", "15"), ("adjustTimeStep", "no")):
    s = re.sub(r"(?m)^%s\s+[^;]*;" % k, "%s %s;" % (k, v), s)
s = s.rstrip()
assert "functions" not in s
s += """

functions
{
    ih1
    {
        type            interfaceHeight;
        libs            (fieldFunctionObjects);
        locations       ((0.1 0.5 0.0073) (0.3 0.5 0.0073) (0.45 0.5 0.0073));
        alpha           alpha.water;
        liquid          %s;
        writeControl    timeStep;
        writeInterval   2;
    }
    ih2
    {
        type            interfaceHeight;
        libs            (fieldFunctionObjects);
        locations       ((0.05 0.02 0.0073));
        alpha           alpha.water;
        direction       (1 0 0);
        liquid          false;
        interpolationScheme cell;
    }
}
""" % liquid
open(p, "w").write(banner + s)
p = c + "/system/fvSolution"
s = open(p).read()
s = re.sub(r"tolerance\s+[0-9.eE+-]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[0-9.eE+-]+;", "relTol 0;", s)
open(p, "w").write(s)
PY
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    makeCase "$WORK/ref" true
    (cd "$WORK/ref" && ${INTERFOAM:-interFoam} > log.interFoam 2>&1) || { tail -20 "$WORK/ref/log.interFoam"; exit 1; }
    makeCase "$WORK/refpar" true
    (cd "$WORK/refpar" && ${INTERFOAM_PAR:?} > log.interFoam 2>&1) || { tail -20 "$WORK/refpar/log.interFoam"; exit 1; }
    rm -rf "${REF:?}"
    for f in $FILES; do
        mkdir -p "$REF/$(dirname "$f")" "$REF/par/$(dirname "$f")"
        cp "$WORK/ref/postProcessing/$f" "$REF/$f"
        cp "$WORK/refpar/postProcessing/$f" "$REF/par/$f"
    done
    echo "reference written to $REF"
    exit 0
fi

# compare <case> [reference]: layout identical, numbers within 1e-10
compare() {
    python3 - "$1/postProcessing" "${2:-$REF}" $FILES <<'PY'
import re, sys
got, ref = sys.argv[1:3]
num = re.compile(r"-?\d+\.\d+e[+-]\d+")
bad = 0
for f in sys.argv[3:]:
    try:
        a = open("%s/%s" % (got, f)).read()
    except OSError:
        print("  %s: missing" % f); bad = 1; continue
    b = open("%s/%s" % (ref, f)).read()
    if num.sub("#", a) != num.sub("#", b):
        print("  %s: layout differs" % f); bad = 1; continue
    x = [float(v) for v in num.findall(a)]; y = [float(v) for v in num.findall(b)]
    d = max(abs(p - q) for p, q in zip(x, y)) if x else 0.0
    print("  %s: %d numbers, max |diff| %.3e" % (f, len(x), d))
    if d > 1e-10: bad = 1
sys.exit(bad)
PY
}

fail=0
echo "== interfaceHeight: Vela against the stored OpenFOAM v2412 files"
makeCase "$WORK/case" true
if (cd "$WORK/case" && "$BUILD/vela" -strict > log.vela 2>&1); then
    compare "$WORK/case" || { echo "  FAILED"; fail=1; }
else
    echo "vela failed"; tail -20 "$WORK/case/log.vela"; fail=1
fi

echo "== interfaceHeight decomposed on 4 processors (the lines cross processor boundaries)"
makeCase "$WORK/par" true
cat > "$WORK/par/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 4;
method simple;
coeffs { n (2 2 1); }
DICT
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
if (cd "$WORK/par" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
    compare "$WORK/par" || { echo "  FAILED"; fail=1; }
else
    echo "decomposed vela failed"; tail -20 "$WORK/par/log.vela"; fail=1
fi

echo "== must-fail control: liquid false in ih1"
makeCase "$WORK/control" false
if (cd "$WORK/control" && "$BUILD/vela" -strict > log.vela 2>&1); then
    if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"; echo "  control matches the reference  FAILED"; fail=1
    else
        echo "  control differs, as it must"
    fi
else
    echo "vela failed (control)"; tail -20 "$WORK/control/log.vela"; fail=1
fi

[ $fail = 0 ] && echo "PASS: interfaceHeightV2412" || { echo "FAIL: interfaceHeightV2412"; exit 1; }
