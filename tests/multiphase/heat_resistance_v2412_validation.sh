#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's interfaceHeatResistance phase-change
# model of interCondensatingEvaporatingFoam (v2412 only; its StefanProblem
# tutorials use it):
# - interfaceArea = |isoface area| / V in the cells cut by the 0.5
#   isosurface of the point-interpolated alpha1 (cutCellIso), else 0;
# - mDotc = interfaceArea R max(TSat - T, 0)/L, mDote = interfaceArea R
#   max(T - TSat, 0)/L, L = |Hf2 - Hf1|, from the current T, before each
#   outer iteration's phase fraction (and once at start-up);
# - alpha sources (mDotc/rho1)/(alpha2 + SMALL), -(mDote/rho1)/(alpha1 +
#   SMALL); the latent heat fvm::Sp(interfaceArea R, T) - interfaceArea R
#   TSat;
# - the pressure source (1/rho1 - 1/rho2) times the rates spread by
#   fvc::spreadSource (solve s - laplacian(D, s) = mDot, D = spread /
#   sqr(gAverage(nonOrthDeltaCoeffs)), then rescaled into the pure phases)
#   whenever a rate exceeds 1e-3 (kept from before otherwise);
# - interfaceArea, mDotc and mDote written.
#
# The case is the v1912 condensatingVessel tutorial with a v2412 banner and
# the model switched to interfaceHeatResistance (R 1e4, spread 3), 2 steps,
# every linear solver converged (T with DILU PBiCGStab, as in the
# v2412Condensating gate, and the combined wall patch off for the same
# reason). OpenFOAM v1912, which CI installs, has no v2412, so the fields are
# compared with what OpenFOAM v2412 computed for the same case, stored
# gzipped in tests/multiphase/data/heatResistanceV2412 (15 digits). Checks:
# the log names the v2412 forms and the model; the same case with R doubled
# must FAIL; with a v1912 banner the model is refused.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the cases CI runs);
# OFRUN="<runner>" runs each OpenFOAM command as `<runner> <case dir> <cmd>`.
#
# Usage: tests/multiphase/heat_resistance_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "heat_resistance_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: heat_resistance_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/heatResistanceV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
CMP="T p_rgh U alpha.liquid interfaceArea mDotc mDote"
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interCondensatingEvaporatingFoam/condensatingVessel" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

ofrun() {  # <case dir> <command...>
    local c=$1
    shift
    if [ -n "$OFRUN" ]; then $OFRUN "$c" "$@"; else (cd "$c" && "$@"); fi
}

# makeCase <dir> <release> <R>: copies the tutorial, sets the banner, the
# model, the run length, ascii output and converged solvers, and meshes it.
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interCondensatingEvaporatingFoam/condensatingVessel" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    python3 - "$c" "$2" "$3" <<'PY'
import re, sys
c, release, R = sys.argv[1], sys.argv[2], sys.argv[3]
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
    for k, v in (("endTime", repr(float(dt) * 2)), ("writeControl", "timeStep"), ("writeInterval", "2"),
                 ("adjustTimeStep", "no"), ("maxAlphaCo", "1"), ("writeFormat", "ascii"), ("writePrecision", "15"),
                 ("writeCompression", "off")):
        s = setk(s, k, v)
    return s + "\nOptimisationSwitches { useCombinedWallPatch 0; }\n"
edit(c + "/system/controlDict", control)
def model(s):
    s = re.sub(r"phaseChangeTwoPhaseModel\s+constant;", "phaseChangeTwoPhaseModel interfaceHeatResistance;", s)
    return re.sub(r"constantCoeffs\s*\{[^}]*\}", "interfaceHeatResistanceCoeffs\n{\n    R " + R + ";\n    spread 3;\n}", s)
edit(c + "/constant/phaseChangeProperties", model)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    t = re.sub(r'("T\.\*"\s*\{)[^}]*\}', r"\1 solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 2000; }", t)
    t = re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
    smear = "solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000;"
    return re.sub(r"(\bsolvers\s*\{)", r"\1\n    mDotSmear { " + smear + " }\n    mDotSmearFinal { " + smear + " }\n", t, count=1)
edit(c + "/system/fvSolution", solution)
# A liquid layer (setAlphaField below) under vapour 1 K below TSat, so the
# interface condenses from the first step.
edit(c + "/0/T", lambda s: re.sub(r"internalField\s+uniform\s+[^;]+;", "internalField   uniform 365;", s, count=1))
open(c + "/system/setAlphaFieldDict", "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object setAlphaFieldDict; }\n"
    "field \"alpha.liquid\";\ntype plane;\norigin (0 0.00307 0);\nnormal (0 1 0);\n")
PY
    grep -q "Version:  $2 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    # A runner under another user writes into the case.
    [ -z "$OFRUN" ] || chmod -R a+rwX "$c"
    ofrun "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    # setAlphaField is v2412's (VelaCFD's own in CI, gate setAlphaField2412);
    # the v1912-banner case takes the v2412 case's field.
    if [ "$2" = v1912 ]; then
        cp "$WORK/vessel.v2412/0/alpha.liquid" "$c/0/alpha.liquid"
    elif [ -n "$MAKE_REFERENCE" ]; then
        ofrun "$c" setAlphaField > "$c/log.setAlphaField" 2>&1 || { echo "setAlphaField failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" setAlphaField > log.setAlphaField 2>&1) || { echo "setAlphaField failed in $c"; exit 1; }
    fi
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/vessel.of"
    makeCase "$c" v2412 1e4
    ofrun "$c" interCondensatingEvaporatingFoam > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; exit 1; }
    grep -q "Solving for mDotSmear" "$c/log.run" || { echo "the rates were never spread in $c"; exit 1; }
    t=$(endTime "$c")
    mkdir -p "$REF"
    for f in $CMP; do gzip -9 -n -c "$c/$t/$f" > "$REF/$f.gz"; done
    echo "references written to $REF"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
fail=0

c="$WORK/vessel.v2412"
makeCase "$c" v2412 1e4
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
t=$(endTime "$c")
echo "== condensatingVessel, interfaceHeatResistance, v2412 banner: fields at $t against OpenFOAM v2412"
grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
    { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
grep -q "^Selecting phaseChange model interfaceHeatResistance" "$c/log.vela" ||
    { echo "  log does not name the model  FAILED"; fail=1; }
grep -q "Solving for mDotSmear" "$c/log.vela" || { echo "  the rates were never spread  FAILED"; fail=1; }
python3 "$FIELDS" "$c/$t" "$ref" $TOL $CMP || fail=1

c="$WORK/vessel.r2"
makeCase "$c" v2412 2e4
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
if python3 "$FIELDS" "$c/$t" "$ref" $TOL $CMP > /dev/null; then
    echo "  R doubled: the fields match the reference  FAILED"; fail=1
else
    echo "  R doubled: the fields differ from the reference, as they should"
fi

c="$WORK/vessel.v1912"
makeCase "$c" v1912 1e4
if (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "  v1912 banner: the model ran  FAILED"; fail=1
elif grep -q "phase change model interfaceHeatResistance is not implemented" "$c/log.vela"; then
    echo "  v1912 banner: the model is refused, as it should be (v1912 has no interfaceHeatResistance)"
else
    echo "  v1912 banner: vela failed for another reason  FAILED"; tail -5 "$c/log.vela"; fail=1
fi

[ $fail -eq 0 ] && echo "v2412 interfaceHeatResistance: matches OpenFOAM v2412" || { echo "v2412 interfaceHeatResistance: FAILED"; exit 1; }
