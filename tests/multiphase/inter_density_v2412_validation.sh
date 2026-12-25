#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412 interFoam with `density variable` in
# turbulenceProperties (incompressibleInterPhaseTransportModel): the
# momentum transport model is the phase form with alpha = rho, the
# mixture density, convected by rhoPhi, so k-epsilon is density-weighted
# (ddt(rho,k), div(rhoPhi,k), laplacian(rho*DkEff,k), rho*G, ...), and
# v2412 never validates that model, so the first step's momentum sees nut
# as read from 0/nut (zero here) rather than Cmu k^2/epsilon.
#
# Case: the damBreak RAS tutorial as CI installs it (v1912), with the v2412
# banner, `density variable;`, the k/epsilon convection keys renamed to
# rhoPhi and converged linear solvers; 5 steps of 1e-3 s, fixed time step.
# Compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/multiphase/data/interDensityV2412 (17 digits).
# Must-fail control: `density uniform` (v1912's incompressible model on
# phi) must differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced (and FOAM_TUTORIALS pointing
# at the v1912 tutorials) rewrites the stored reference.
#
# Usage: tests/multiphase/inter_density_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "inter_density_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_density_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/interDensityV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
T_END=0.005
COMPARED="U p_rgh alpha.water k epsilon nut"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -d "$d/multiphase/interFoam/RAS/damBreak/damBreak" ] &&
        { TUT="$d/multiphase/interFoam/RAS/damBreak/damBreak"; break; }
done
[ -n "$TUT" ] || { echo "SKIP: no damBreak RAS tutorial (set FOAM_TUTORIALS)"; exit 0; }

# makeCase dir density
makeCase() {
    local c=$1 density=$2
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$c/"
    rm -f "$c/0/alpha.water.orig"
    cp "$TUT/0/alpha.water.orig" "$c/0/alpha.water"
    python3 - "$c" "$density" "$T_END" <<'PY'
import re, sys
c, density, tEnd = sys.argv[1:4]
banner = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "| Version:  v2412                                                            |\n"
          "\\*---------------------------------------------------------------------------*/\n")
p = c + "/system/controlDict"
s = open(p).read()
s = s[s.index("FoamFile"):]
for k, v in (("endTime", tEnd), ("deltaT", "0.001"), ("writeControl", "timeStep"), ("writeInterval", "5"),
             ("writePrecision", "17"), ("adjustTimeStep", "no")):
    s = re.sub(r"(?m)^%s\s+[^;]*;" % k, "%s %s;" % (k, v), s)
open(p, "w").write(banner + s)
p = c + "/system/fvSolution"
s = open(p).read()
s = re.sub(r"tolerance\s+[0-9.eE+-]+;", "tolerance 1e-14;", s)
s = re.sub(r"relTol\s+[0-9.eE+-]+;", "relTol 0;", s)
# U, k and epsilon: a converged solver (the tutorial's smoothSolver stops at
# its iteration limit, in OpenFOAM too).
s = re.sub(r'"\(U\|k\|epsilon\)\.\*"\s*\{[^}]*\}', '"(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; '
           'tolerance 1e-14; relTol 0; maxIter 5000; }', s)
open(p, "w").write(s)
if density == "variable":
    p = c + "/system/fvSchemes"
    s = open(p).read()
    s = s.replace("div(phi,k)", "div(rhoPhi,k)").replace("div(phi,epsilon)", "div(rhoPhi,epsilon)")
    open(p, "w").write(s)
p = c + "/constant/turbulenceProperties"
s = open(p).read()
s = re.sub(r"(?m)^simulationType\s+RAS;", "simulationType RAS;\ndensity %s;" % density, s)
open(p, "w").write(s)
PY
    grep -q '"(U|k|epsilon)\.\*" { solver PBiCGStab' "$c/system/fvSolution" ||
        { echo "$c: U/k/epsilon solver not replaced"; exit 1; }
    grep -q "^density $density;" "$c/constant/turbulenceProperties" || { echo "$c: density not set"; exit 1; }
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    makeCase "$WORK/ref" variable
    (cd "$WORK/ref" && interFoam > log.interFoam 2>&1) || { tail -20 "$WORK/ref/log.interFoam"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $COMPARED; do cp "$WORK/ref/$T_END/$f" "$REF/"; done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
runVela() {
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^OpenFOAM v2412 forms (controlDict header)" "$1/log.vela" ||
        { echo "$1: the log does not name the v2412 forms"; return 1; }
}

echo "== density variable: Vela against the stored OpenFOAM v2412 results"
makeCase "$WORK/variable" variable
if runVela "$WORK/variable"; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/variable/$T_END" "$REF" "$TOL" $COMPARED || { echo "  FAILED"; fail=1; }
else
    fail=1
fi

echo "== must-fail control: density uniform"
makeCase "$WORK/uniform" uniform
if runVela "$WORK/uniform"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/uniform/$T_END" "$REF" "$TOL" $COMPARED > "$WORK/uniform/compare.log" 2>&1; then
        cat "$WORK/uniform/compare.log"; echo "  control matches the reference  FAILED"; fail=1
    else
        echo "  control differs, as it must"
    fi
else
    fail=1
fi

[ $fail = 0 ] && echo "PASS: interDensityV2412" || { echo "FAIL: interDensityV2412"; exit 1; }
