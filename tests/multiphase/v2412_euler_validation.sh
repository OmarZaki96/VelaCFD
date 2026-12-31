#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's reactingEulerFoam forms, used for cases
# whose controlDict banner names v2412 (io::v2412Dialect()): the phase
# fractions are clamped to [SMALL, 1 - SMALL] (v1912: [0, 1]); the pressure
# work of an internal-energy phase is div(alphaPhi, p) + (ddt(alpha) -
# contErr/rho) p (v1912: + p ddt(alpha)); and each phase keeps its kinetic
# energy K, built at its first use and then reset (cells and boundary) at
# each corrector, with the previous step's K as its old level (v1912
# rebuilds K at every use, so its old level is K itself). twoPhaseEulerFoam: the second phase's internal
# energy carries p ddt(alpha2) (v1912: p ddt(alpha1) in both phases).
# multiphaseEulerFoam: the phase pairs follow v2412's pair hash, which sets
# which drag coefficient the pressure equation pairs with which phase pair
# (damBreak4phase, 2 steps: every phase velocity and p_rgh, at TOL).
# Three cases check v2412 forms the settings sweep found: bubbleColumnMoraga
# (reactingTwoPhaseEulerFoam bubbleColumn with Moraga lift, 4 steps, at
# 1e-8): v2412 clamps Re and Sr to their ranges (v1912's min then max pins
# them to the upper bounds); bubbleColumnCN (twoPhaseEulerFoam bubbleColumn
# with Crank-Nicolson 0.9, 3 steps): v2412's alpha sub-cycle restores the
# old-old level of alpha.air too, so it is that of an ordinary field;
# bubbleColumnMultiphase (reactingMultiphaseEulerFoam bubbleColumn, 1 step):
# with alpha sub-cycles and several outer correctors, the first sub-cycle of
# a later corrector starts from the previous corrector's solution before the
# clamp, so most cells without air end the step at SMALL exactly (where
# v2412 holds alpha.air at 1e-15, VelaCFD must be within 1e-6 of it; cells
# near the column, at 1.0x 1e-15, carry round-off).
#
# The cases are the reactingTwoPhaseEulerFoam laminar bubbleColumn tutorial
# and the twoPhaseEulerFoam laminar bubbleColumnIATE tutorial, 2 steps
# each, and the reactingTwoPhaseEulerFoam laminar bubbleColumnEvaporating
# tutorial, 1 step (5 outer correctors; the gas leaves through the outlet,
# whose K boundary values enter the energy equation, so T.gas and U.gas
# there show a K boundary left at its first value). Where a phase is absent (alpha = SMALL) its temperature and velocity
# are left to round-off (T.water 1e-2 K, U.water 2e-6 there, 1e-10 where
# water is present), which also reaches T.air and U.air in the air above the
# column, so alpha.air and p_rgh are compared (bubbleColumnIATE also
# T.water, the field the phase-2 energy fix moves), at TOL 1e-6. OpenFOAM v1912,
# which CI installs, has no v2412, so the fields are compared with what
# OpenFOAM v2412 computed for the same cases, stored gzipped in
# tests/multiphase/data/v2412Euler (15 digits), every linear solver
# converged to 1e-12. Checks: the log names the v2412 forms; the same cases
# with a v1912 banner must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the cases CI runs).
#
# Usage: tests/compressible/v2412_euler_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_euler_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_euler_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Euler"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumn" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

CASES="bubbleColumn bubbleColumnEvaporating bubbleColumnIATE damBreak4phase bubbleColumnMoraga bubbleColumnCN
       bubbleColumnMultiphase"
declare -A SRC=([bubbleColumn]=multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumn
                [bubbleColumnEvaporating]=multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumnEvaporating
                [bubbleColumnIATE]=multiphase/twoPhaseEulerFoam/laminar/bubbleColumnIATE
                [damBreak4phase]=multiphase/multiphaseEulerFoam/damBreak4phase
                [bubbleColumnMoraga]=multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumn
                [bubbleColumnCN]=multiphase/twoPhaseEulerFoam/laminar/bubbleColumn
                [bubbleColumnMultiphase]=multiphase/reactingMultiphaseEulerFoam/laminar/bubbleColumn)
declare -A STEPS=([bubbleColumn]=2 [bubbleColumnEvaporating]=1 [bubbleColumnIATE]=2 [damBreak4phase]=2
                  [bubbleColumnMoraga]=4 [bubbleColumnCN]=3 [bubbleColumnMultiphase]=1)
declare -A CASETOL=([bubbleColumnMoraga]=1e-8)
# Cases run with every solver converged to 1e-18 (GAMG and smoothSolver
# become PCG/DIC and PBiCGStab/DILU) and upwind convection: with the
# tutorial's limited schemes, bubbleColumnEvaporating's gas region is
# chaotic (OpenFOAM v2412 itself moves 2e-5 in U.gas for a 1e-11 change in
# the mesh points).
declare -A TIGHT=([bubbleColumnEvaporating]=1)
declare -A CMP=([bubbleColumn]="alpha.air p_rgh" [bubbleColumnEvaporating]="T.gas U.gas p_rgh"
                [bubbleColumnIATE]="alpha.air p_rgh T.water"
                [damBreak4phase]="U.air U.water U.oil U.mercury p_rgh"
                [bubbleColumnMoraga]="alpha.air p_rgh" [bubbleColumnCN]="alpha.air p_rgh"
                [bubbleColumnMultiphase]="alpha.air p_rgh")

# makeCase <name> <dir> <release>: copies the tutorial, sets the banner, the
# run length, ascii output and converged solvers, and meshes it with the
# OpenFOAM utilities (also used by the VelaCFD runs).
makeCase() {
    local name=$1 c=$2
    rm -rf "${c:?}"
    cp -r "$TUT/${SRC[$name]}" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    # v2412 names the multiphaseEulerFoam contact-angle condition
    # multiphaseEuler::alphaContactAngle (VelaCFD reads either name).
    sed -i 's/type\( *\)alphaContactAngle;/type\1multiphaseEuler::alphaContactAngle;/' "$c"/0/alpha.*
    python3 - "$c" "$name" "$3" "${STEPS[$name]}" "${TIGHT[$name]:-0}" <<'PY'
import re, sys
c, name, release, steps = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
tight = sys.argv[5] == "1"
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, count=1, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
def control(s):
    s = re.sub(r"Version:  v[0-9]+", "Version:  " + release, s, count=1)
    dt = re.search(r"^\s*deltaT\s+([^;]+);", s, re.M).group(1).strip()
    end = repr(float(dt) * steps)
    for k, v in (("endTime", end), ("writeControl", "timeStep"), ("writeInterval", str(steps)),
                 ("adjustTimeStep", "no"), ("writeFormat", "ascii"), ("writePrecision", "15"),
                 ("writeCompression", "off")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    if tight:
        t = re.sub(r"^\s*smoother\s+[^;]+;\n", "", t, flags=re.M)
        t = re.sub(r"\bsolver\s+GAMG;", "solver PCG; preconditioner DIC;", t)
        t = re.sub(r"\bsolver\s+smoothSolver;", "solver PBiCGStab; preconditioner DILU;", t)
        t = re.sub(r"^\s*maxIter\s+[^;]+;\n", "", t, flags=re.M)
        return re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-18; maxIter 5000;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
if name == "bubbleColumnMoraga":
    edit(c + "/constant/phaseProperties",
         lambda t: re.sub(r"(\blift\s*\()\s*\);", r"\1\n    (air in water) { type Moraga; }\n);", t, count=1))
if name == "bubbleColumnCN":
    edit(c + "/system/fvSchemes",
         lambda t: re.sub(r"(ddtSchemes\s*\{\s*default\s+)\w+;", r"\1CrankNicolson 0.9;", t))
if tight:
    edit(c + "/system/fvSchemes",
         lambda t: re.sub(r"Gauss (vanLeer|limitedLinearV? 1)", "Gauss upwind", t))
PY
    grep -q "Version:  $3 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    if [ -f "$c/system/setFieldsDict" ]; then
        [ -f "$c/0/alpha.air.orig" ] && cp "$c/0/alpha.air.orig" "$c/0/alpha.air"
        (cd "$c" && setFields > log.setFields 2>&1) || { echo "setFields failed in $c"; exit 1; }
    fi
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    # MAKE_REFERENCE_CASES: only these cases (the others' references stay).
    [ -n "${MAKE_REFERENCE_CASES:-}" ] || rm -rf "${REF:?}"
    for n in ${MAKE_REFERENCE_CASES:-$CASES}; do
        c="$WORK/$n.of"
        makeCase "$n" "$c" v2412
        app=$(sed -n 's/^ *application *\([A-Za-z0-9_]*\);.*/\1/p' "$c/system/controlDict")
        # v2412's twoPhaseEulerFoam with Crank-Nicolson aborts on exit
        # ("corrupted double-linked list") after writing the last step.
        (cd "$c" && $app > log.$app 2>&1) || grep -q "^End" "$c/log.$app" || { echo "$app failed in $c"; exit 1; }
        t=$(endTime "$c")
        mkdir -p "$REF/$n"
        for f in ${CMP[$n]}; do gzip -9 -c "$c/$t/$f" > "$REF/$n/$f.gz"; done
    done
    echo "references written to $REF"
    exit 0
fi

fail=0
for n in $CASES; do
    ref="$WORK/$n.ref"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in ${CMP[$n]}; do gunzip -c "$REF/$n/$f.gz" > "$ref/$f"; done
    for rel in v2412 v1912; do
        c="$WORK/$n.$rel"
        makeCase "$n" "$c" $rel
        (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
        t=$(endTime "$c")
        if [ $rel = v2412 ]; then
            echo "== $n, v2412 banner: fields at $t against OpenFOAM v2412"
            grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
                { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
            python3 "$FIELDS" "$c/$t" "$ref" "${CASETOL[$n]:-$TOL}" ${CMP[$n]} || fail=1
            if [ $n = bubbleColumnMultiphase ]; then
                python3 - "$c/$t/alpha.air" "$ref/alpha.air" <<'PY' || fail=1
import re, sys
def cells(p):
    t = open(p).read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", t)
    return [float(x) for x in t[m.end():t.index(")", m.end())].split()]
v, r = cells(sys.argv[1]), cells(sys.argv[2])
small = [i for i in range(len(r)) if r[i] == 1e-15]
bad = [i for i in small if abs(v[i] - r[i]) > 1e-6 * r[i]]
print("  alpha.air in the %d cells held at SMALL: %d differ by more than 1e-6%s"
      % (len(small), len(bad), "  FAILED" if bad or not small else ""))
sys.exit(1 if bad or not small else 0)
PY
            fi
        elif python3 "$FIELDS" "$c/$t" "$ref" "${CASETOL[$n]:-$TOL}" ${CMP[$n]} > /dev/null; then
            echo "  $n, v1912 banner: the fields match the v2412 reference  FAILED"; fail=1
        else
            echo "  $n, v1912 banner: the fields differ from the v2412 reference, as they should"
        fi
    done
done

[ $fail -eq 0 ] && echo "v2412 reactingEulerFoam, twoPhaseEulerFoam and multiphaseEulerFoam forms: match OpenFOAM v2412" || { echo "v2412 reactingEulerFoam, twoPhaseEulerFoam and multiphaseEulerFoam forms: FAILED"; exit 1; }
