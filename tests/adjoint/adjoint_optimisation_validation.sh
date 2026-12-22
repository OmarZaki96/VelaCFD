#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of adjointOptimisationFoam (singleRun sensitivity maps,
# then the steadyOptimisation shape optimisation loop):
# VelaCFD (the `vela` command) against a real OpenFOAM installation on the
# laminar sbend sensitivity-map tutorial: the primal flow (SIMPLE), the
# PtLosses objective, the adjoint flow (adjointSimple with the adjoint wall,
# inlet and outlet conditions and the standard ATC), the adjoint mesh
# movement field ma and the surface-point sensitivities. Then the laminar
# naca0012 tutorial with the drag (force) and moment objectives, then two
# turbulent (adjoint Spalart-Allmaras) tutorials: sbend (volumetric B-splines
# sensitivities) and naca0012 lift with wall functions, and the constrained
# sbend tutorial run once with its two adjoint solvers (losses and
# partialVolume). Last, three cycles of the sbend shape optimisation (BFGS,
# B-spline mesh movement), laminar and turbulent, and
# four laminar cycles with each of conjugateGradient, LBFGS, DBFGS and SR1,
# and three with an Armijo line search (bisection and quadratic steps), and
# the constrained SQP (also with a line search) and constraintProjection
# updates.
#
# Both codes run with tight linear solvers (tolerance 1e-14, relTol 0), so
# they follow the same iterations and every field must agree to 1e-9
# relative: 40 primal iterations from the tutorial's initial state, then 40
# adjoint iterations (neither residualControl is met, which also exercises
# the "reached max. number of iterations" path), then the sensitivities.
# With the tutorial's own solver settings the converged sensitivities of
# the two codes agree to about 1e-5 (their linear solvers differ).
#
# Must-fail control (sbend): the run is repeated with nu changed by 1e-6 relative
# in the VelaCFD copy, and the comparison must FAIL.
# Determinism (sbend): the run is repeated and must give the same files.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/adjoint/adjoint_optimisation_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_optimisation_validation.sh <build-dir> [work-dir]}" && pwd)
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

runOF() {  # <dir>
    (cd "$1" && adjointOptimisationFoam > log.adjointOptimisationFoam 2>&1) ||
        { echo "adjointOptimisationFoam failed in $1"; tail -20 "$1/log.adjointOptimisationFoam"; exit 1; }
}
runVela() {  # <dir>
    "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

# -- the case: tutorial files, tight solvers, 40 + 40 iterations --------------
base="$WORK/sbend.base"
rm -rf "$base"
cp -r "$TUT/sensitivityMaps/sbend/laminar" "$base"
chmod -R u+w "$base"
rm -f "$base"/log.*
cp "$TUT"/resources/param/sbend/* "$base/0/"
cp -r "$TUT/resources/meshes/sbend/polyMesh" "$base/constant/"
chmod -R u+w "$base"
edit "$base/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
edit "$base/system/optimisationDict" "s.replace('nIters 3000;', 'nIters 40;')"
edit "$base/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'writeInterval\s+[^;]*;', 'writeInterval 100000;', s))"

of="$WORK/sbend.of"
vela="$WORK/sbend.vela"
for d in "$of" "$vela"; do rm -rf "$d"; cp -r "$base" "$d"; done
runOF "$of"
runVela "$vela"

fail=0
T=80
echo "-- primal, adjoint and mesh movement fields at $T"
$FIELDS "$of/$T" "$vela/$T" $RTOL U p phi Ua pa phia ma || fail=1
echo "-- surface-point sensitivities"
$FIELDS "$of/$T" "$vela/$T" $RTOL pointSensNormalas1ESI || fail=1
echo "-- PtLosses objective (every primal iteration and the final value)"
python3 - "$of/optimisation/objective/0" "$vela/optimisation/objective/0" $RTOL <<'PY' || fail=1
import sys
a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
ok = True
for name in ("lossesInstantas1", "lossesas1"):
    ra = [l.split() for l in open(f"{a}/{name}") if l.strip() and not l.lstrip().startswith("#")]
    rb = [l.split() for l in open(f"{b}/{name}") if l.strip() and not l.lstrip().startswith("#")]
    if len(ra) != len(rb) or any(len(x) != len(y) for x, y in zip(ra, rb)):
        print(f"  {name}: {len(ra)} vs {len(rb)} rows  FAILED")
        ok = False
        continue
    # Each column is scaled by its largest magnitude: the first primal
    # iterations give losses near zero, where a relative test only measures
    # round-off in the printed digits.
    worst = 0.0
    for c in range(len(ra[0])):
        scale = max(max(abs(float(r[c])) for r in ra), 1e-300)
        worst = max([worst] + [abs(float(p[c]) - float(q[c])) / scale for p, q in zip(ra, rb)])
    good = worst <= rtol
    ok = ok and good
    print(f"  {name}: {len(ra)} rows, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY

# -- determinism -------------------------------------------------------------
again="$WORK/sbend.again"
rm -rf "$again"
cp -r "$base" "$again"
runVela "$again"
echo "-- determinism"
for f in Ua pa ma pointSensNormalas1ESI; do
    cmp -s "$vela/$T/$f" "$again/$T/$f" || { echo "  $f differs between two runs  FAILED"; fail=1; }
done

# -- must-fail control -------------------------------------------------------
ctl="$WORK/sbend.control"
rm -rf "$ctl"
cp -r "$base" "$ctl"
edit "$ctl/constant/transportProperties" "s.replace('1.5e-05', '1.5000015e-05', 1)"
runVela "$ctl"
echo "-- must-fail control (nu changed by 1e-6)"
if $FIELDS "$of/$T" "$ctl/$T" $RTOL pointSensNormalas1ESI > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM: the comparison cannot detect a change  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

# -- naca0012 laminar: force (drag, lift) and moment objectives ---------------
# The far-field adjoint conditions (adjointFarFieldVelocity/Pressure, which
# switch between inflow and outflow with the primal flux), the adjoint wall
# velocity from dJ/dp, the objectives' d(Sf)/dx multipliers and the
# moment's direct dx/dx multiplier. The case creates ma itself (no 0/ma).
NACA="$TUT/sensitivityMaps/naca0012/laminar"
nbase="$WORK/naca.base"
rm -rf "$nbase"
cp -r "$NACA/drag" "$nbase"
chmod -R u+w "$nbase"
rm -f "$nbase"/Allrun "$nbase"/Allclean "$nbase"/log.*
cp -r "$TUT/resources/meshes/naca0012/polyMesh" "$nbase/constant/"
chmod -R u+w "$nbase"
edit "$nbase/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
edit "$nbase/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'writeInterval\s+[^;]*;', 'writeInterval 100000;', s))"
for obj in drag moment lift; do
    cp "$NACA/$obj/system/optimisationDict" "$nbase/system/"
    chmod u+w "$nbase/system/optimisationDict"
    edit "$nbase/system/optimisationDict" "s.replace('nIters 3000;', 'nIters 40;')"
    nof="$WORK/naca.$obj.of"
    nvela="$WORK/naca.$obj.vela"
    for d in "$nof" "$nvela"; do rm -rf "$d"; cp -r "$nbase" "$d"; done
    runOF "$nof"
    runVela "$nvela"
    echo "-- naca0012 $obj: fields and sensitivities at $T"
    $FIELDS "$nof/$T" "$nvela/$T" $RTOL U p phi Ua pa phia ma pointSensNormaladjS1ESI || fail=1
    echo "-- naca0012 $obj: objective (every primal iteration and the final value)"
    python3 - "$nof/optimisation/objective/0" "$nvela/optimisation/objective/0" $RTOL "$obj" <<'PY' || fail=1
import sys
a, b, rtol, obj = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
ok = True
for name in (obj + "InstantadjS1", obj + "adjS1"):
    ra = [[float(x) for x in l.split()] for l in open(f"{a}/{name}") if l.strip()]
    rb = [[float(x) for x in l.split()] for l in open(f"{b}/{name}") if l.strip()]
    if len(ra) != len(rb) or any(len(x) != 2 or len(y) != 2 or x[0] != y[0] for x, y in zip(ra, rb)):
        print(f"  {name}: rows or times differ  FAILED")
        ok = False
        continue
    scale = max(abs(r[1]) for r in ra)
    worst = max(abs(x[1] - y[1]) / scale for x, y in zip(ra, rb))
    good = worst <= rtol
    ok = ok and good
    print(f"  {name}: {len(ra)} rows, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
done

# -- naca0012 shape-optimisation moment case: Bezier, BezierFI and surface ---
# The tutorial's sensitivities (multiple: two Bezier, BezierFI and the
# face-based surface type with the objective's point-based d(Sf)/dx term),
# with its dxidXj_<i> parameterisation.
sm="$WORK/naca.shapeMoment"
rm -rf "$sm.base"
cp -r "$TUT/shapeOptimisation/naca0012/moment/primalAdjoint" "$sm.base"
chmod -R u+w "$sm.base"
rm -f "$sm.base"/Allrun "$sm.base"/Allclean "$sm.base"/log.*
cp "$TUT"/resources/param/naca0012/* "$sm.base/0/"
cp -r "$TUT/resources/meshes/naca0012/polyMesh" "$sm.base/constant/"
chmod -R u+w "$sm.base"
edit "$sm.base/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
edit "$sm.base/system/optimisationDict" "re.sub(r'nIters\s+\d+;', 'nIters 40;', s)"
edit "$sm.base/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'writeInterval\s+[^;]*;', 'writeInterval 100000;', s))"
for d in "$sm.of" "$sm.vela"; do rm -rf "$d"; cp -r "$sm.base" "$d"; done
runOF "$sm.of"
runVela "$sm.vela"
echo "-- naca0012 shape moment: fields, face sensitivities and Bezier derivatives at $T"
$FIELDS "$sm.of/$T" "$sm.vela/$T" $RTOL U p phi Ua pa phia ma dxidXj_3 || fail=1
python3 - "$sm.of" "$sm.vela" $RTOL <<'PY' || fail=1
import os, re, sys
a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
ok = True
def patches(p):
    s = open(p).read()
    s = s[s.index("boundaryField"):]
    out = {}
    for m in re.finditer(r"\n    (\w+)\n    \{(.*?)\n    \}", s, re.S):
        mm = re.search(r"value\s+nonuniform List<scalar>\s*(\d+)\s*\((.*?)\)\s*;", m.group(2), re.S)
        if mm:
            out[m.group(1)] = [float(x) for x in mm.group(2).split()]
    return out
for name in ("faceSensNormaladjS1ESI",):
    pa, pb = patches(f"{a}/80/{name}"), patches(f"{b}/80/{name}")
    if not pa or pa.keys() != pb.keys():
        print(f"  {name}: patches differ  FAILED")
        ok = False
        continue
    for k in sorted(pa):
        scale = max(abs(x) for x in pa[k]) or 1.0
        worst = max(abs(x - y) for x, y in zip(pa[k], pb[k])) / scale
        good = len(pa[k]) == len(pb[k]) and worst <= rtol
        ok = ok and good
        print(f"  {name} {k}: {len(pa[k])} faces, largest difference {worst:.2e} of the patch maximum" + ("" if good else "  FAILED"))
def rows(p):
    r = {}
    for l in open(p):
        if l.strip() and not l.startswith("#"):
            t = l.split()
            r[int(t[0])] = [float(x) for x in t[1:]]
    return r
for d in sorted(x for x in os.listdir(f"{a}/optimisation") if x.endswith("Derivatives")):
    for f in sorted(os.listdir(f"{a}/optimisation/{d}")):
        ra = rows(f"{a}/optimisation/{d}/{f}")
        rb = rows(f"{b}/optimisation/{d}/{f}") if os.path.exists(f"{b}/optimisation/{d}/{f}") else {}
        if not ra or ra.keys() != rb.keys():
            print(f"  {d}/{f}: design variables differ  FAILED")
            ok = False
            continue
        worst = 0.0
        for c in range(len(next(iter(ra.values())))):
            scale = max(abs(r[c]) for r in ra.values()) or 1.0
            worst = max(worst, max(abs(ra[k][c] - rb[k][c]) for k in ra) / scale)
        good = worst <= rtol
        ok = ok and good
        print(f"  {d}/{f}: {len(ra)} design variables, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY

# -- turbulent (adjoint Spalart-Allmaras) ---------------------------------------
# The primal Spalart-Allmaras with the advectionDiffusion wall distance, the
# adjoint nuaTilda equation and its conditions, the adjoint eikonal equation
# (da) for the distance sensitivities, and the turbulence terms of the
# adjoint momentum equation and of the sensitivities.
#  - sbend primalAdjointFullSetup: PtLosses, walls resolved (no wall
#    functions), the volumetric B-splines sensitivities (volumetricBSplinesFI,
#    and volumetricBSplines with and without the adjoint mesh movement, all
#    with the distance terms) of the morphing box of dynamicMeshDict, and
#    the Bezier sensitivities (BezierFI with its dx/db Laplace solves, and
#    Bezier with and without the adjoint mesh movement);
#  - naca0012 liftFullSetup: the force objective with
#    nutUSpaldingWallFunction walls (the adjoint wall-function terms) and
#    writeAllSurfaceFiles (point sensitivity vectors as well).
turbulent() {  # <name> <tutorial dir> <mesh> <suffix> <objective file prefix> [optimisationDict edit] [ma tolerance]
    local name=$1 src=$2 mesh=$3 suf=$4 obj=$5 optEdit=${6:-} maTol=${7:-}
    local tb="$WORK/$name.base" tof="$WORK/$name.of" tvela="$WORK/$name.vela"
    rm -rf "$tb"
    cp -r "$src" "$tb"
    chmod -R u+w "$tb"
    rm -f "$tb"/Allrun "$tb"/Allclean "$tb"/log.*
    cp -r "$TUT/resources/meshes/$mesh/polyMesh" "$tb/constant/"
    chmod -R u+w "$tb"
    edit "$tb/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
    edit "$tb/system/optimisationDict" "s.replace('nIters 3000;', 'nIters 40;')"
    [ -n "$optEdit" ] && edit "$tb/system/optimisationDict" "$optEdit"
    edit "$tb/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'writeInterval\s+[^;]*;', 'writeInterval 100000;', s))"
    # The Bezier parameterisation (sensitivity types Bezier and BezierFI):
    # its dxidXj_<i> point fields.
    if grep -q Bezier "$tb/system/optimisationDict"; then
        cp "$TUT/resources/param/$mesh"/* "$tb/0/"
        chmod -R u+w "$tb/0"
    fi
    for d in "$tof" "$tvela"; do rm -rf "$d"; cp -r "$tb" "$d"; done
    runOF "$tof"
    runVela "$tvela"
    local extra
    extra=$(cd "$tof/$T" && for f in pointSens*; do [ -e "$f" ] && [ "$f" != "pointSensNormal$suf" ] && printf '%s ' "$f"; done; true)
    echo "-- $name: fields and sensitivities at $T"
    [ -n "$suf" ] && extra="pointSensNormal$suf $extra"
    # Averaged primal fields (<name>Mean), when the case averages.
    local f
    for f in UMean pMean phiMean nutMean nuTildaMean; do [ -e "$tof/$T/$f" ] && extra="$extra $f"; done
    # The fields OpenFOAM wrote (laminar cases have no turbulence fields,
    # cases without mesh-movement sensitivities no ma).
    local fields=""
    for f in U p phi nut nuTilda Ua pa phia nuaTilda da; do [ -e "$tof/$T/$f" ] && fields="$fields $f"; done
    if [ -n "$maTol" ]; then
        $FIELDS "$tof/$T" "$tvela/$T" $RTOL $fields $extra || fail=1
        $FIELDS "$tof/$T" "$tvela/$T" "$maTol" ma || fail=1
    else
        [ -e "$tof/$T/ma" ] && fields="$fields ma"
        $FIELDS "$tof/$T" "$tvela/$T" $RTOL $fields $extra || fail=1
    fi
    if ls -d "$tof"/optimisation/*Derivatives > /dev/null 2>&1; then
        echo "-- $name: morphing box (parametric coordinates, control points) and control-point sensitivities"
        # The volumetric B-splines box (sbend); naca0012 has Bezier only.
        if [ -e "$tof/0/parametricCoordinatesduct" ]; then
            $FIELDS "$tof/0" "$tvela/0" 0 parametricCoordinatesduct || fail=1
            $FIELDS "$tof/$T" "$tvela/$T" 0 parametricCoordinatesduct || fail=1
            cmp -s "$tof/optimisation/controlPoints/ductcpsBsplines0.csv" "$tvela/optimisation/controlPoints/ductcpsBsplines0.csv" ||
                { echo "  control point CSV differs  FAILED"; fail=1; }
        fi
        python3 - "$tof/optimisation" "$tvela/optimisation" $RTOL <<'PY' || fail=1
import os, sys
a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def rows(p):
    r = {}
    for l in open(p):
        if l.strip() and not l.startswith("#"):
            t = l.split()
            r[int(t[0])] = [float(x) for x in t[1:]]
    return r
ok = True
for d in sorted(x for x in os.listdir(a) if x.endswith("Derivatives")):
    for f in sorted(os.listdir(f"{a}/{d}")):
        ra = rows(f"{a}/{d}/{f}")
        rb = rows(f"{b}/{d}/{f}") if os.path.exists(f"{b}/{d}/{f}") else {}
        if ra.keys() != rb.keys():
            print(f"  {d}/{f}: control points differ  FAILED")
            ok = False
            continue
        worst = 0.0
        for c in range(len(next(iter(ra.values())))):
            scale = max(abs(r[c]) for r in ra.values()) or 1.0
            worst = max(worst, max(abs(ra[k][c] - rb[k][c]) for k in ra) / scale)
        good = worst <= rtol
        ok = ok and good
        print(f"  {d}/{f}: {len(ra)} control points, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
    fi
    echo "-- $name: objective"
    python3 - "$tof/optimisation/objective/0" "$tvela/optimisation/objective/0" $RTOL "$obj" <<'PY' || fail=1
import os, sys
a, b, rtol, obj = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
ok = True
for name in sorted(f for f in os.listdir(a) if f.startswith(obj)):
    ra = [l.split() for l in open(f"{a}/{name}") if l.strip() and not l.lstrip().startswith("#")]
    rb = [l.split() for l in open(f"{b}/{name}") if l.strip() and not l.lstrip().startswith("#")] if os.path.exists(f"{b}/{name}") else []
    if len(ra) != len(rb) or any(len(x) != len(y) or x[0] != y[0] for x, y in zip(ra, rb)):
        print(f"  {name}: rows or times differ  FAILED")
        ok = False
        continue
    worst = 0.0
    for c in range(1, len(ra[0])):
        scale = max(max(abs(float(r[c])) for r in ra), 1e-300)
        worst = max([worst] + [abs(float(p[c]) - float(q[c])) / scale for p, q in zip(ra, rb)])
    good = worst <= rtol
    ok = ok and good
    print(f"  {name}: {len(ra)} rows, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}
turbulent sbend.volBSplines "$TUT/shapeOptimisation/sbend/turbulent/primalAdjointFullSetup" sbend "" losses
turbulent naca.lift "$TUT/sensitivityMaps/naca0012/turbulent/liftFullSetup" naca0012 adjS1ESI lift
# The same with averaged primal fields (solutionControls averaging, as the
# motorBike tutorials): the means of the last 16 primal iterations feed the
# adjoint and the sensitivities, the objective prints its mean, and v1912's
# scheme names follow the mean field names (div(-phiMean,Ua) falls back to
# the default scheme). The adjoint mesh movement field ma is solved from a
# 1e-7 initial residual there, so its linear-solver round-off shows at 1e-7.
turbulent naca.liftAveraged "$TUT/sensitivityMaps/naca0012/turbulent/liftFullSetup" naca0012 adjS1ESI lift \
    "s.replace('solutionControls\n        {\n', 'solutionControls\n        {\n            averaging { average true; startIter 25; }\n', 1)" 1e-6

# -- further v1912 tutorials, as they stand --------------------------------------
turbulent sbend.highRe "$TUT/sensitivityMaps/sbend/turbulent/highRe" sbend "" losses
turbulent sbend.lowReSinglePoint "$TUT/sensitivityMaps/sbend/turbulent/lowRe/singlePoint" sbend "" losses
turbulent naca.liftMinimumSetup "$TUT/sensitivityMaps/naca0012/turbulent/liftMinimumSetup" naca0012 "" lift
turbulent sbend.primalAdjointTurbulent "$TUT/shapeOptimisation/sbend/turbulent/primalAdjoint" sbend "" losses
# The laminar shape-optimisation primalAdjoint tutorials go through the same
# function: it compares the fields OpenFOAM wrote.
turbulent naca.dragPrimalAdjoint "$TUT/shapeOptimisation/naca0012/drag/primalAdjoint" naca0012 "" drag
turbulent sbend.primalAdjointLaminar "$TUT/shapeOptimisation/sbend/laminar/primalAdjoint" sbend "" losses

# -- several adjoint solvers (losses + partialVolume) ----------------------------
# The constrained sbend tutorial as a singleRun: two adjoint solvers with
# useSolverNameForFields (fields Uaas1, Uavol, ...), the partialVolume
# objective (no flow dependence, so its adjoint fields stay zero but its
# geometric sensitivities are not) and one derivatives file per solver.
mbase="$WORK/sbend.multi.base"
rm -rf "$mbase"
cp -r "$TUT/shapeOptimisation/sbend/laminar/opt/constrained/SQP" "$mbase"
chmod -R u+w "$mbase"
rm -f "$mbase"/Allrun "$mbase"/Allclean "$mbase"/log.*
cp -r "$TUT/resources/meshes/sbend/polyMesh" "$mbase/constant/"
chmod -R u+w "$mbase"
edit "$mbase/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
edit "$mbase/system/controlDict" "re.sub(r'endTime\s+[^;]*;', 'endTime 1;', re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', s))"
# singleRun: drop the optimisation-loop entries (vela -strict reports unused keys).
edit "$mbase/system/optimisationDict" "re.sub(r'\n    (optimisationType|updateMethod|meshMovement)\n    \{(?:[^{}]|\{[^{}]*\})*\}\n', '\n', s.replace('steadyOptimisation;', 'singleRun;').replace('nIters 3000;', 'nIters 30;').replace('isConstraint           true;', 'isConstraint           false;'))"
mof="$WORK/sbend.multi.of"
mvela="$WORK/sbend.multi.vela"
for d in "$mof" "$mvela"; do rm -rf "$d"; cp -r "$mbase" "$d"; done
runOF "$mof"
runVela "$mvela"
for t in 30 61; do
    echo "-- several adjoint solvers: fields at $t"
    $FIELDS "$mof/$t" "$mvela/$t" $RTOL U p phi Uaas1 paas1 phiaas1 Uavol pavol phiavol || fail=1
done
echo "-- several adjoint solvers: objectives and control-point derivatives"
python3 - "$mof/optimisation" "$mvela/optimisation" $RTOL <<'PY' || fail=1
import os, sys
a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
ok = True
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.lstrip().startswith("#")]
for f in ("objective/0/lossesInstantas1", "objective/0/lossesas1", "objective/0/volInstantvol",
          "objective/0/volvol", "volumetricBSplinesFIDerivatives/volumetricBSplinesFIas161",
          "volumetricBSplinesFIDerivatives/volumetricBSplinesFIvol61"):
    if not os.path.exists(f"{b}/{f}"):
        print(f"  {f}: missing  FAILED"); ok = False; continue
    ra, rb = rows(f"{a}/{f}"), rows(f"{b}/{f}")
    if len(ra) != len(rb) or any(len(p) != len(q) for p, q in zip(ra, rb)):
        print(f"  {f}: {len(ra)} vs {len(rb)} rows  FAILED"); ok = False; continue
    worst = 0.0
    for c in range(len(ra[0])):
        scale = max(max(abs(r[c]) for r in ra), 1e-300)
        worst = max([worst] + [abs(p[c] - q[c]) / scale for p, q in zip(ra, rb)])
    good = worst <= rtol
    ok = ok and good
    print(f"  {f}: {len(ra)} rows, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY

# -- shape optimisation loop (steadyOptimisation) ------------------------------
# Three optimisation cycles: primal and adjoint solves sub-cycled in each
# cycle's time step, the volumetricBSplinesFI sensitivities, the BFGS update
# (steepest descent with the step that moves the boundary by
# maxAllowedDisplacement in cycle 2, the inverse-Hessian update in cycle 3)
# and the B-spline mesh movement. Compared: the fields of the last cycle, the
# moved points, the control points, the corrections and the control-point
# sensitivities of every cycle, and the objective of every iteration.
#  - sbend laminar BFGS;
#  - sbend turbulent BFGS (Spalart-Allmaras with the advectionDiffusion wall
#    distance, which after a move iterates on from the last distance). Its
#    stopping test (tolerance 1e-6) is met at round-off level on the moved
#    meshes, where both codes stop at different iterations; the gate uses
#    15 iterations every time (tolerance 1e-12).
optloop() {  # <name> <tutorial dir> <turbulent 0|1> [updateMethod block] [endTime] [mesh] [fields] [optimisationDict edit]
    local name=$1 src=$2 turb=$3 method=${4:-} endT=${5:-3} mesh=${6:-sbend} fieldsOverride=${7:-} optEdit=${8:-}
    local rtol=${9:-$RTOL}
    local ob="$WORK/$name.base" oof="$WORK/$name.of" ovela="$WORK/$name.vela"
    rm -rf "$ob"
    cp -r "$src" "$ob"
    chmod -R u+w "$ob"
    rm -f "$ob"/Allrun "$ob"/Allclean "$ob"/log.*
    cp -r "$TUT/resources/meshes/$mesh/polyMesh" "$ob/constant/"
    chmod -R u+w "$ob"
    edit "$ob/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
    edit "$ob/system/optimisationDict" "re.sub(r'nIters\s+\d+;', 'nIters 40;', s)"
    edit "$ob/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'endTime\s+[^;]*;', 'endTime $endT;', s))"
    if [ -n "$method" ]; then
        # Replace the tutorial's updateMethod method and coefficients.
        edit "$ob/system/optimisationDict" "re.sub(r'method\s+(\w+);\s*\1\s*\{[^}]*\}', lambda m: '$method', s)"
        grep -q "$(echo "$method" | sed 's/;.*//')" "$ob/system/optimisationDict" || { echo "$name: updateMethod not replaced"; exit 1; }
    fi
    [ -n "$optEdit" ] && edit "$ob/system/optimisationDict" "$optEdit"
    [ "$turb" = 1 ] && edit "$ob/system/fvSchemes" "re.sub(r'maxIter\s+\d+;', 'maxIter 15;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-12;', s))"
    for d in "$oof" "$ovela"; do rm -rf "$d"; cp -r "$ob" "$d"; done
    runOF "$oof"
    runVela "$ovela"
    local fields="U p phi Ua pa phia"
    [ "$turb" = 1 ] && fields="$fields nut nuTilda nuaTilda da"
    [ -n "$fieldsOverride" ] && fields=$fieldsOverride
    echo "-- $name: fields at $endT"
    $FIELDS "$oof/$endT" "$ovela/$endT" $rtol $fields || fail=1
    echo "-- $name: moved points, control points, corrections, sensitivities and objective of every cycle"
    python3 - "$oof" "$ovela" $rtol "$endT" <<'PY' || fail=1
import os, re, sys
a, b, rtol = sys.argv[1], sys.argv[2], float(sys.argv[3])
moved = [str(t) for t in range(2, int(sys.argv[4]) + 1)]
ok = True
def report(what, worst, n):
    global ok
    good = worst <= rtol
    ok = ok and good
    print(f"  {what}: {n} values, largest difference {worst:.2e}" + ("" if good else "  FAILED"))
def colworst(ra, rb):  # rows of numbers, difference relative to each column's maximum
    worst = 0.0
    for c in range(len(ra[0])):
        scale = max(abs(r[c]) for r in ra) or 1.0
        worst = max(worst, max(abs(p[c] - q[c]) for p, q in zip(ra, rb)) / scale)
    return worst
def points(p):
    s = open(p).read()
    s = s[s.index("(", s.index("\n", s.index("}"))) + 1:]
    return [[float(x) for x in m] for m in re.findall(r"\(([^()\s]+) ([^()\s]+) ([^()\s]+)\)", s)]
for t in moved:
    pa, pb = points(f"{a}/{t}/polyMesh/points"), points(f"{b}/{t}/polyMesh/points")
    if len(pa) != len(pb):
        print(f"  {t}/polyMesh/points: {len(pa)} vs {len(pb)} points  FAILED"); ok = False; continue
    report(f"{t}/polyMesh/points (relative to the largest coordinate)", colworst(pa, pb), len(pa))
boxes = sorted(set(re.sub(r"cpsBsplines\d+\.csv$", "", f) for f in os.listdir(f"{a}/optimisation/controlPoints")))
for t, box in [(t, box) for t in ["0"] + moved for box in boxes]:
    f = f"optimisation/controlPoints/{box}cpsBsplines{t}.csv"
    ra = [[float(x) for x in l.split(",")] for l in open(f"{a}/{f}").readlines()[1:]]
    rb = [[float(x) for x in l.split(",")] for l in open(f"{b}/{f}").readlines()[1:]] if os.path.exists(f"{b}/{f}") else []
    if len(ra) != len(rb):
        print(f"  {f}: missing or different size  FAILED"); ok = False; continue
    report(f, colworst(ra, rb), len(ra))
# Corrections relative to the largest of all cycles: once a constrained
# method has nearly met its constraint, a cycle's correction can be 1e-5 of
# the first one and its own scale only measures round-off.
corrScale = {}
for k in ("correction", "cumulativeCorrection"):
    corrScale[k] = max(abs(float(l.split()[1])) for t in moved for l in open(f"{a}/optimisation/correction/{k}{t}") if l.strip()) or 1.0
for t in moved:
    for k in ("correction", "cumulativeCorrection"):
        f = f"optimisation/correction/{k}{t}"
        ra = [[float(x) for x in l.split()] for l in open(f"{a}/{f}") if l.strip()]
        rb = [[float(x) for x in l.split()] for l in open(f"{b}/{f}") if l.strip()] if os.path.exists(f"{b}/{f}") else []
        if len(ra) != len(rb) or any(p[0] != q[0] for p, q in zip(ra, rb)):
            print(f"  {f}: missing or different size  FAILED"); ok = False; continue
        report(f + " (relative to the largest correction)", max(abs(p[1] - q[1]) for p, q in zip(ra, rb)) / corrScale[k], len(ra))
for t in moved:  # line search state (prevMeritDeriv, iter)
    f = f"{t}/uniform/lineSearch"
    if not os.path.exists(f"{a}/{f}"):
        continue
    ent = lambda p: {m[0]: float(m[1]) for m in re.findall(r"^(prevMeritDeriv|iter)\s+([^;]+);", open(p).read(), re.M)}
    ea = ent(f"{a}/{f}")
    eb = ent(f"{b}/{f}") if os.path.exists(f"{b}/{f}") else {}
    if ea.keys() != eb.keys() or ea["iter"] != eb["iter"]:
        print(f"  {f}: {ea} vs {eb}  FAILED"); ok = False; continue
    # SQP's derivative is dominated by mu |c| with c the cancelling partialVolume
    # constraint (see the objective files below): judged against 10x the tolerance.
    sqp = os.path.exists(f"{a}/optimisation/objective/0/meritFunction")
    report(f + (" (/10, SQP)" if sqp else ""),
           abs(ea["prevMeritDeriv"] - eb["prevMeritDeriv"]) / (abs(ea["prevMeritDeriv"]) or 1.0) / (10 if sqp else 1), 2)
def rows(p):
    r = {}
    for l in open(p):
        if l.strip() and not l.startswith("#"):
            t = l.split()
            r[int(t[0])] = [float(x) for x in t[1:]]
    return r
d = "optimisation/volumetricBSplinesFIDerivatives"
for f in sorted(os.listdir(f"{a}/{d}")):
    ra = rows(f"{a}/{d}/{f}")
    rb = rows(f"{b}/{d}/{f}") if os.path.exists(f"{b}/{d}/{f}") else {}
    if ra.keys() != rb.keys():
        print(f"  {d}/{f}: control points differ  FAILED"); ok = False; continue
    keys = sorted(ra)
    report(f"{d}/{f}", colworst([ra[k] for k in keys], [rb[k] for k in keys]), len(keys))
od = "optimisation/objective/0"
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def objrows(p):  # (the SQP meritFunction rows hold parenthesised lists)
    return [[float(x) for x in num.findall(l)] for l in open(p) if l.strip() and not l.lstrip().startswith("#")]
for f in sorted(os.listdir(f"{a}/{od}")):
    ra = objrows(f"{a}/{od}/{f}")
    rb = objrows(f"{b}/{od}/{f}") if os.path.exists(f"{b}/{od}/{f}") else []
    if len(ra) != len(rb) or any(abs(p[0] - q[0]) > 1e-9 * max(abs(p[0]), 1) for p, q in zip(ra, rb)):
        print(f"  {od}/{f}: rows or times differ  FAILED"); ok = False; continue
    if f.startswith("vol") or f == "meritFunction":
        # partialVolume (V - V0)/V0 (also in the SQP merit file) cancels:
        # the volumes agree to round-off, so its difference is judged
        # against 1e-5 (of the volume) at least.
        ra = [r[:1] + [x / 1e-5 for x in r[1:]] for r in ra]
        rb = [r[:1] + [x / 1e-5 for x in r[1:]] for r in rb]
        report(f"{od}/{f} (volume terms against at least 1e-5)",
               max(max(abs(p - q) / max(max(abs(r[c]) for r in ra), 1.0) for c, (p, q) in enumerate(zip(x[1:], y[1:]), 1))
                   for x, y in zip(ra, rb)), len(ra))
        continue
    report(f"{od}/{f}", colworst([r[1:] for r in ra], [r[1:] for r in rb]), len(ra))
sys.exit(0 if ok else 1)
PY
}
optloop sbend.optLaminar "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0
# The other update methods (v1912 conjugateGradient, LBFGS, DBFGS, SR1) on
# the laminar case, four cycles so that the history-based updates act twice.
optloop sbend.optLaminarCG "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method conjugateGradient; conjugateGradient { betaType PolakRibiereRestarted; }" 4
optloop sbend.optLaminarLBFGS "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method LBFGS; LBFGS { etaHessian 0.8; nPrevSteps 1; }" 4
optloop sbend.optLaminarDBFGS "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method DBFGS; DBFGS { etaHessian 0.8; }" 4
optloop sbend.optLaminarSR1 "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method SR1; SR1 { etaHessian 0.8; }" 4
# Armijo line search (v1912 steadyOptimisation::lineSearchUpdate): the
# default bisection, and a quadratic step update whose strict c1 forces
# rejected trials (mesh and control points reset, primal re-solved).
optloop sbend.optLaminarArmijo "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method conjugateGradient; lineSearch { type ArmijoConditions; }" 3
optloop sbend.optLaminarArmijoQuadratic "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method BFGS; BFGS { etaHessian 0.8; } lineSearch { type ArmijoConditions; stepUpdateType quadratic; maxIters 2; extrapolateInitialStep true; ArmijoConditionsCoeffs { c1 5; } }" 3
optloop sbend.optTurbulent "$TUT/shapeOptimisation/sbend/turbulent/opt/BFGS/op1" 1
# Operating point 2 (4.95 m/s) amplifies round-off: its adjoint SA
# nuaTilda/da and late FI derivatives land at 1-3e-9 on the CI runners,
# so it is judged at 1e-8 (as the multi-point gate judges point 2).
optloop sbend.optTurbulentOp2 "$TUT/shapeOptimisation/sbend/turbulent/opt/BFGS/op2" 1 "" 3 sbend "" "" 1e-8
optloop sbend.optLaminarSD "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/SD" 0
# Constrained optimisation: the losses objective with the partialVolume
# solver as a constraint (isConstraint). SQP (the sbend tutorial, then with
# an Armijo line search on its merit function J + mu |c|) and
# constraintProjection (the naca0012 lift tutorial).
MF="U p phi Uaas1 paas1 phiaas1 Uavol pavol phiavol"
optloop sbend.optSQP "$TUT/shapeOptimisation/sbend/laminar/opt/constrained/SQP" 0 "" 4 sbend "$MF"
optloop sbend.optSQPArmijo "$TUT/shapeOptimisation/sbend/laminar/opt/constrained/SQP" 0 \
    "method SQP; SQP { etaHessian 0.8; } lineSearch { type ArmijoConditions; }" 3 sbend "$MF"
# Averaged primal fields in the optimisation loop with a line search (as the
# motorBike shapeOptimisation tutorial): every primal solve resets and
# re-accumulates the means, the merit is the mean objective; and the ATC
# limiter zeroed on every cell touching a wall point (maskType pointCells),
# smoothed once (nSmooth 1).
optloop sbend.optLaminarAveraged "$TUT/shapeOptimisation/sbend/laminar/opt/unconstrained/BFGS" 0 \
    "method conjugateGradient; lineSearch { type ArmijoConditions; }" 3 sbend "U p phi Ua pa phia UMean pMean phiMean" \
    "s.replace('solutionControls\n        {\n', 'solutionControls\n        {\n            averaging { average true; startIter 25; }\n', 1).replace('ATCModel        standard;', 'ATCModel        standard;\n                    nSmooth 1;\n                    zeroATCPatchTypes (wall);\n                    maskType pointCells;', 1)"
optloop naca.optConstraintProjection "$TUT/shapeOptimisation/naca0012/lift/opt/constraintProjection" 0 "" 4 \
    naca0012 "$MF"

if [ "$fail" -ne 0 ]; then
    echo "ADJOINT OPTIMISATION VALIDATION FAILED"
    exit 1
fi
echo "ADJOINT OPTIMISATION VALIDATION PASSED"
