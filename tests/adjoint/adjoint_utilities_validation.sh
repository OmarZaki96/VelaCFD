#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the adjointOptimisation utilities (`vela
# writeMorpherCPs`, `vela writeActiveDesignVariables`, `vela
# computeSensitivities`) against a real OpenFOAM installation (v1912):
#
# - writeMorpherCPs on the turbulent sbend tutorial that runs it
#   (primalAdjointFullSetup, compressed output), and with a second morphing
#   box: the control-point dictionaries and CSV files must be identical.
# - writeActiveDesignVariables on the laminar BFGS sbend tutorial, and with
#   the steepestDescent and SQP update methods: the rewritten
#   optimisationDict, its .org back-up, the control points and the
#   parametric coordinates (to 1e-9 relative). Run a second time on its own
#   output (activeDesignVariables replaced in place, parametric coordinates
#   read back) it must give the same files again.
# - computeSensitivities on the state that adjointOptimisationFoam leaves
#   after 40 primal and 40 adjoint iterations of the laminar sbend
#   sensitivity-map tutorial (tight linear solvers), with the tutorial's
#   surfacePoints sensitivities and with volumetricBSplines ones: the
#   objective files, the objective mean-value dictionary, ma and the
#   sensitivities (1e-9 relative).
#
# Must-fail controls: a moved box corner (control points), a different
# confinement (active design variables) and nu changed by 1e-6 relative
# (sensitivities) must each make the comparison FAIL. Determinism: the
# VelaCFD sensitivities are computed twice and must be identical.
# Refusals: other meshMovement types, -region.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/adjoint/adjoint_utilities_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_utilities_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM is not sourced (adjointOptimisationFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="python3 $HERE/../solvers/compare_fields.py"
RTOL=1e-9

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/sensitivityMaps/sbend" ]; then
        TUT=$d/incompressible/adjointOptimisationFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v adjointOptimisationFoam), tutorials: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

# copyCase <tutorial dir> <dest>: a writable copy with the sbend mesh.
copyCase() {
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -f "$2"/log.* "$2"/Allrun "$2"/Allclean
    cp -r "$TUT/resources/meshes/sbend/polyMesh" "$2/constant/"
    chmod -R u+w "$2"
}

runOF() {  # <dir> <app>
    (cd "$1" && "$2" > "log.$2" 2>&1) || { echo "$2 failed in $1"; tail -20 "$1/log.$2"; exit 1; }
}
runVela() {  # <dir> <app> [options]
    local d=$1 app=$2
    shift 2
    "$BUILD/vela" "$app" -case "$d" "$@" > "$d/log.vela.$app" 2>&1 ||
        { echo "vela $app failed in $d"; tail -20 "$d/log.vela.$app"; exit 1; }
}

# The file text from the FoamFile header on (banners differ; VelaCFD writes
# the arch entry in every header), compressed or not.
body() { zcat -f "$1" | sed -n '/^FoamFile/,$p' | grep -v '^ *arch '; }

# sameFiles <a> <b> <file>...: each file (or file.gz) has the same body.
sameFiles() {
    local a=$1 b=$2 ok=0 f fa fb
    shift 2
    for f in "$@"; do
        fa=$a/$f fb=$b/$f
        [ -e "$fa" ] || fa=$fa.gz
        [ -e "$fb" ] || fb=$fb.gz
        if [ ! -e "$fa" ] || [ ! -e "$fb" ]; then
            echo "  $f: missing ($(ls "$fa" "$fb" 2>&1 | tr '\n' ' '))  FAILED"
            ok=1
        elif [[ $f == *.csv ]] && cmp -s "$fa" "$fb"; then
            echo "  $f: identical"
        elif [[ $f != *.csv ]] && cmp -s <(body "$fa") <(body "$fb"); then
            echo "  $f: identical"
        else
            echo "  $f: differs  FAILED"
            diff <(zcat -f "$fa") <(zcat -f "$fb") | head -6 | sed 's/^/    /'
            ok=1
        fi
    done
    return $ok
}

# pointFields <a> <b> <time> <field>...: unpacked copies, then compare_fields.
pointFields() {
    local a=$1 b=$2 t=$3 f
    shift 3
    rm -rf "$a.pf" "$b.pf"
    mkdir -p "$a.pf" "$b.pf"
    for f in "$@"; do
        zcat -f "$a/$t/$f"* > "$a.pf/$f"
        zcat -f "$b/$t/$f"* > "$b.pf/$f"
    done
    $FIELDS "$a.pf" "$b.pf" $RTOL "$@"
}

fail=0

# -- writeMorpherCPs ---------------------------------------------------------
mbase="$WORK/morpher.base"
copyCase "$TUT/shapeOptimisation/sbend/turbulent/primalAdjointFullSetup" "$mbase"
cp "$TUT"/resources/param/sbend/* "$mbase/0/"
mbox2="$WORK/morpher2.base"
rm -rf "$mbox2"
cp -r "$mbase" "$mbox2"
# A second, smaller box (6 x 4 x 3 control points) after the first.
edit "$mbox2/constant/dynamicMeshDict" "re.sub(r'(volumetricBSplinesMotionSolverCoeffs\s*\{)', r'''\1
    inner
    {
        type        cartesian;
        nCPsU       6;
        nCPsV       4;
        nCPsW       3;
        degreeU     3;
        degreeV     3;
        degreeW     2;
        controlPointsDefinition axisAligned;
        lowerCpBounds  (-0.5 -0.1 -0.05);
        upperCpBounds  ( 0.5  0.3  0.15);
        confineX1movement false;
        confineX2movement false;
        confineX3movement true;
        confineBoundaryControlPoints true;
        boundUMinCPs ( (true true true) );
        boundUMaxCPs ( (true true true) );
        boundVMinCPs ( (true true true) );
        boundVMaxCPs ( (true true true) );
    }
''', s, count=1)"
for c in morpher morpher2; do
    for side in of vela; do
        rm -rf "$WORK/$c.$side"
        cp -r "$WORK/$c.base" "$WORK/$c.$side"
    done
    runOF "$WORK/$c.of" writeMorpherCPs
    runVela "$WORK/$c.vela" writeMorpherCPs
    echo "-- writeMorpherCPs ($c)"
    files=$(cd "$WORK/$c.of" && find constant/controlPoints optimisation -type f | sed 's/\.gz$//' | sort)
    [ -n "$files" ] || { echo "  OpenFOAM wrote no control points  FAILED"; fail=1; }
    sameFiles "$WORK/$c.of" "$WORK/$c.vela" $files || fail=1
done
ctl="$WORK/morpher.control"
rm -rf "$ctl"
cp -r "$mbase" "$ctl"
edit "$ctl/constant/dynamicMeshDict" "s.replace('-1.1', '-1.1001', 1)"
runVela "$ctl" writeMorpherCPs
echo "-- writeMorpherCPs must-fail control (a box corner moved by 1e-4)"
if sameFiles "$WORK/morpher.of" "$ctl" constant/controlPoints/ductcpsBsplines0 > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

# -- writeActiveDesignVariables ------------------------------------------------
abase="$WORK/active.base"
copyCase "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" "$abase"
avariant() {  # <name> <python edit of optimisationDict or empty>
    local d="$WORK/active.$1.base"
    rm -rf "$d"
    cp -r "$abase" "$d"
    [ -z "$2" ] || edit "$d/system/optimisationDict" "$2"
}
avariant BFGS ""
avariant SD "s.replace('method    BFGS;', 'method    steepestDescent;')"
avariant SQP "s.replace('method    BFGS;', 'method    SQP;')"
activeFiles="system/optimisationDict system/optimisationDict.org constant/controlPoints/ductcpsBsplines0 optimisation/controlPoints/ductcpsBsplines0.csv"
for c in BFGS SD SQP; do
    for side in of vela; do
        rm -rf "$WORK/active.$c.$side"
        cp -r "$WORK/active.$c.base" "$WORK/active.$c.$side"
    done
    runOF "$WORK/active.$c.of" writeActiveDesignVariables
    runVela "$WORK/active.$c.vela" writeActiveDesignVariables
    echo "-- writeActiveDesignVariables ($c)"
    sameFiles "$WORK/active.$c.of" "$WORK/active.$c.vela" $activeFiles || fail=1
    [ -d "$WORK/active.$c.vela/optimisation/correction" ] || { echo "  no optimisation/correction  FAILED"; fail=1; }
    pointFields "$WORK/active.$c.of" "$WORK/active.$c.vela" 0 parametricCoordinatesduct || fail=1
done
# Again on its own output: the entry is replaced, the coordinates read back.
for side in of vela; do
    rm -rf "$WORK/active.again.$side"
    cp -r "$WORK/active.BFGS.$side" "$WORK/active.again.$side"
done
runOF "$WORK/active.again.of" writeActiveDesignVariables
runVela "$WORK/active.again.vela" writeActiveDesignVariables
echo "-- writeActiveDesignVariables on its own output"
sameFiles "$WORK/active.again.of" "$WORK/active.again.vela" $activeFiles || fail=1
pointFields "$WORK/active.again.of" "$WORK/active.again.vela" 0 parametricCoordinatesduct || fail=1
ctl="$WORK/active.control"
rm -rf "$ctl"
cp -r "$WORK/active.BFGS.base" "$ctl"
edit "$ctl/constant/dynamicMeshDict" "re.sub(r'confineX3movement\s+true;', 'confineX3movement false;', s, count=1)"
runVela "$ctl" writeActiveDesignVariables
echo "-- writeActiveDesignVariables must-fail control (X3 movement freed)"
if sameFiles "$WORK/active.BFGS.of" "$ctl" system/optimisationDict > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

# -- computeSensitivities ----------------------------------------------------
sbase="$WORK/sens.base"
copyCase "$TUT/sensitivityMaps/sbend/laminar" "$sbase"
cp "$TUT"/resources/param/sbend/* "$sbase/0/"
edit "$sbase/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
edit "$sbase/system/optimisationDict" "s.replace('nIters 3000;', 'nIters 40;')"
edit "$sbase/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'writeInterval\s+[^;]*;', 'writeInterval 100000;', s))"
srun="$WORK/sens.run"
rm -rf "$srun"
cp -r "$sbase" "$srun"
runOF "$srun" adjointOptimisationFoam
T=80
[ -d "$srun/$T" ] || { echo "adjointOptimisationFoam wrote no time $T"; exit 1; }
# The inputs of computeSensitivities: the run's state at T (sensitivity
# outputs removed), then startFrom latestTime.
sstate="$WORK/sens.state"
rm -rf "$sstate"
cp -r "$sbase" "$sstate"
cp -r "$srun/$T" "$srun/optimisation" "$sstate/"
rm -f "$sstate/$T"/pointSens* "$sstate/$T/uniform"/objectiveDict*
edit "$sstate/system/controlDict" "re.sub(r'startFrom\s+[^;]*;', 'startFrom latestTime;', s)"
svariant() {  # <name> <sensitivity type>
    local d="$WORK/sens.$1.base"
    rm -rf "$d"
    cp -r "$sstate" "$d"
    if [ "$2" != surfacePoints ]; then
        cp "$TUT/shapeOptimisation/sbend/laminar/primalAdjoint/constant/dynamicMeshDict" "$d/constant/"
        chmod u+w "$d/constant/dynamicMeshDict"
        edit "$d/system/optimisationDict" "re.sub(r'type\s+surfacePoints;', 'type $2;', s)"
    fi
}
svariant points surfacePoints
svariant volB volumetricBSplines
for c in points volB; do
    for side in of vela; do
        rm -rf "$WORK/sens.$c.$side"
        cp -r "$WORK/sens.$c.base" "$WORK/sens.$c.$side"
    done
    runOF "$WORK/sens.$c.of" computeSensitivities
    runVela "$WORK/sens.$c.vela" computeSensitivities -strict
    echo "-- computeSensitivities ($c)"
    of=$WORK/sens.$c.of
    vela=$WORK/sens.$c.vela
    # Every file OpenFOAM wrote or changed must be there.
    new=""
    for f in $(cd "$of" && find . -type f ! -name 'log.*' | sed 's|^\./||' | sort); do
        cmp -s "$of/$f" "$WORK/sens.$c.base/$f" || new="$new $f"
    done
    for f in $new; do [ -e "$vela/$f" ] || { echo "  $f: not written by VelaCFD  FAILED"; fail=1; }; done
    $FIELDS "$of/$T" "$vela/$T" $RTOL ma || fail=1
    for f in $(cd "$of/$T" && ls pointSens* 2>/dev/null); do $FIELDS "$of/$T" "$vela/$T" $RTOL "$f" || fail=1; done
    for f in $(cd "$of/$T" && ls parametricCoordinates* 2>/dev/null); do
        pointFields "$of" "$vela" $T "$f" || fail=1
    done
    sameFiles "$of" "$vela" $(printf '%s\n' $new | grep -E "^(constant/controlPoints/|$T/uniform/objectiveDict)" | sed 's/\.gz$//') ||
        fail=1
    python3 - "$of" "$vela" $RTOL $new <<'PY' || fail=1
import sys
a, b, rtol, files = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
ok = True
# Objective rows and sensitivity text files: same rows, numbers to rtol of
# the column maximum.
for f in files:
    if not f.startswith("optimisation/"):
        continue
    ra = [l.split() for l in open(f"{a}/{f}") if l.strip()]
    rb = [l.split() for l in open(f"{b}/{f}") if l.strip()]
    good = len(ra) == len(rb) and all(len(x) == len(y) for x, y in zip(ra, rb))
    worst = 0.0
    if good:
        cols = max((len(r) for r in ra), default=0)
        for c in range(cols):
            try:
                col = [(float(x[c]), float(y[c])) for x, y in zip(ra, rb) if len(x) > c and not x[0].startswith("#")]
            except ValueError:
                good = good and all(x[c] == y[c] for x, y in zip(ra, rb) if len(x) > c)
                continue
            scale = max([abs(p) for p, _ in col] + [1e-300])
            worst = max([worst] + [abs(p - q) / scale for p, q in col])
    good = good and worst <= rtol
    ok = ok and good
    print(f"  {f}: {len(ra)} rows, largest difference {worst:.2e}" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
done
echo "-- computeSensitivities determinism"
again="$WORK/sens.again"
rm -rf "$again"
cp -r "$WORK/sens.points.base" "$again"
runVela "$again" computeSensitivities -strict
for f in ma pointSensNormalas1ESI uniform/objectiveDictlosses; do
    cmp -s "$WORK/sens.points.vela/$T/$f" "$again/$T/$f" || { echo "  $f differs between two runs  FAILED"; fail=1; }
done
ctl="$WORK/sens.control"
rm -rf "$ctl"
cp -r "$WORK/sens.points.base" "$ctl"
edit "$ctl/constant/transportProperties" "s.replace('1.5e-05', '1.5000015e-05', 1)"
runVela "$ctl" computeSensitivities
echo "-- computeSensitivities must-fail control (nu changed by 1e-6)"
if $FIELDS "$WORK/sens.points.of/$T" "$ctl/$T" $RTOL pointSensNormalas1ESI > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

# -- refusals ----------------------------------------------------------------
echo "-- refusals"
refused() {  # <label> <dir> <app> [options]
    local label=$1 d=$2 app=$3 rc=0
    shift 3
    "$BUILD/vela" "$app" -case "$d" "$@" > "$d/log.refused" 2>&1 || rc=$?
    if [ $rc -eq 2 ] && grep -q "unsupported" "$d/log.refused"; then
        echo "  $label: refused"
    else
        echo "  $label: not refused (exit $rc)  FAILED"
        tail -3 "$d/log.refused" | sed 's/^/    /'
        fail=1
    fi
}
ref="$WORK/refuse.bezier"
rm -rf "$ref"
cp -r "$WORK/active.BFGS.base" "$ref"
edit "$ref/system/optimisationDict" "re.sub(r'type\s+volumetricBSplines;', 'type            Bezier;', s, count=1)"
refused "meshMovement Bezier" "$ref" writeActiveDesignVariables
refused "-region" "$WORK/morpher.base" writeMorpherCPs -region other

if [ $fail -ne 0 ]; then
    echo "== adjoint utilities validation FAILED"
    exit 1
fi
echo "== adjoint utilities validation passed"
