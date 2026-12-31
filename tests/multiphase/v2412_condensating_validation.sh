#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's interCondensatingEvaporatingFoam forms,
# used for cases whose controlDict banner names v2412 (io::v2412Dialect()):
# the phase change uses the current temperature (v1912: the start-of-step
# one); the latent heat is the implicit mixture TSource, Sp(Vcoeff + Ccoeff,
# T) - (Vcoeff + Ccoeff) TSat (v1912: explicit hc (mDotv - mDotc)); rhoCpPhi =
# rhoPhi (Cp1 - Cp2) + phi rho2 Cp2 (v1912: interpolate(cp) rhoPhi); rho stays
# alpha1 rho1 + alpha2 rho2 (v1912 solves a rho equation); the interface
# curvature is corrected after the phase fraction (v1912 never corrects it);
# and mDotC/mDotE are written.
#
# The case is the condensatingVessel tutorial, 2 steps. The tutorial's
# symGaussSeidel T solve does not converge in 1000 sweeps (in OpenFOAM too),
# which leaves T to the solver's round-off, so T is solved with DILU
# PBiCGStab, and the combined wall patch of v2412's wall distance is switched
# off (OptimisationSwitches useCombinedWallPatch 0); v2412 also needs
# maxAlphaCo, which the v1912 tutorial lacks. OpenFOAM v1912, which CI
# installs, has no v2412, so the fields are compared with what OpenFOAM v2412
# computed for the same case, stored gzipped in
# tests/multiphase/data/v2412Condensating (15 digits), every linear solver
# converged to 1e-12. Checks: the log names the v2412 forms; the same case
# with a v1912 banner must FAIL.
#
# condensatingVesselRestart: the same case run one step, then restarted from
# the written time for the second. v2412 builds the solver on a dynamic mesh
# and runs initCorrectPhi.H, which makes the read flux divergence free once
# (CorrectPhi, rAUf = 1): on a restart that flux carries the phase-change
# divergence, so the restart differs from the uninterrupted run. Compared
# with OpenFOAM v2412 restarting the same way; the stored uninterrupted
# result must differ from the restart reference (else the case would not
# test the start-up correction).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the cases CI runs).
#
# Usage: tests/multiphase/v2412_condensating_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_condensating_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_condensating_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Condensating"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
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

declare -A SRC=([condensatingVessel]=multiphase/interCondensatingEvaporatingFoam/condensatingVessel
    [condensatingVesselRestart]=multiphase/interCondensatingEvaporatingFoam/condensatingVessel)
declare -A STEPS=([condensatingVessel]=2 [condensatingVesselRestart]=2)
declare -A CMP=([condensatingVessel]="T p_rgh U alpha.liquid mDotC mDotE"
    [condensatingVesselRestart]="T p_rgh U alpha.liquid phi mDotC mDotE")
CASES="condensatingVessel condensatingVesselRestart"

# run <name> <case dir> <command...>: runs the case; a restart case runs its
# first step, then restarts from that time for the rest.
run() {
    local name=$1 c=$2
    shift 2
    if [[ $name == *Restart ]]; then
        local end dt
        end=$(sed -n 's/^ *endTime *\([^;]*\);.*/\1/p' "$c/system/controlDict")
        dt=$(sed -n 's/^ *deltaT *\([^;]*\);.*/\1/p' "$c/system/controlDict")
        sed -i -E "s/^( *endTime +)[^;]+;/\1$dt;/; s/^( *writeInterval +)[^;]+;/\11;/" "$c/system/controlDict"
        (cd "$c" && "$@" > log.run1 2>&1) || return 1
        sed -i -E "s/^( *endTime +)[^;]+;/\1$end;/; s/^( *startFrom +)[^;]+;/\1latestTime;/" "$c/system/controlDict"
    fi
    (cd "$c" && "$@" > log.run 2>&1)
}

# makeCase <name> <dir> <release>: copies the tutorial, sets the banner, the
# run length, ascii output and converged solvers, and meshes it with the
# OpenFOAM utilities (also used by the VelaCFD runs).
makeCase() {
    local name=$1 c=$2
    rm -rf "${c:?}"
    cp -r "$TUT/${SRC[$name]}" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    python3 - "$c" "$name" "$3" "${STEPS[$name]}" <<'PY'
import re, sys
c, name, release, steps = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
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
                 ("adjustTimeStep", "no"), ("maxAlphaCo", "1"), ("writeFormat", "ascii"), ("writePrecision", "15"),
                 ("writeCompression", "off")):
        s = setk(s, k, v)
    return s + "\nOptimisationSwitches { useCombinedWallPatch 0; }\n"
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    t = re.sub(r'("T\.\*"\s*\{)[^}]*\}', r"\1 solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 2000; }", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
PY
    grep -q "Version:  $3 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    for n in $CASES; do
        c="$WORK/$n.of"
        makeCase "$n" "$c" v2412
        app=$(sed -n 's/^ *application *\([A-Za-z0-9_]*\);.*/\1/p' "$c/system/controlDict")
        run "$n" "$c" "$app" || { echo "$app failed in $c"; exit 1; }
        t=$(endTime "$c")
        mkdir -p "$REF/$n"
        for f in ${CMP[$n]}; do gzip -9 -c "$c/$t/$f" > "$REF/$n/$f.gz"; done
    done
    echo "references written to $REF"
    exit 0
fi

fail=0
# The restart must change the result (else its case tests nothing).
d="$WORK/restart.check"
rm -rf "${d:?}"
mkdir -p "$d/a" "$d/b"
for f in T U alpha.liquid; do
    gunzip -c "$REF/condensatingVessel/$f.gz" > "$d/a/$f"
    gunzip -c "$REF/condensatingVesselRestart/$f.gz" > "$d/b/$f"
done
if python3 "$FIELDS" "$d/a" "$d/b" $TOL T U alpha.liquid > /dev/null; then
    echo "  the restart reference equals the uninterrupted one: the restart case tests nothing  FAILED"
    fail=1
else
    echo "  the restart reference differs from the uninterrupted one, as it should"
fi
for n in $CASES; do
    ref="$WORK/$n.ref"
    rm -rf "${ref:?}"
    mkdir -p "$ref"
    for f in ${CMP[$n]}; do gunzip -c "$REF/$n/$f.gz" > "$ref/$f"; done
    for rel in v2412 v1912; do
        c="$WORK/$n.$rel"
        makeCase "$n" "$c" $rel
        run "$n" "$c" "$BUILD/vela" -strict || { echo "vela failed in $c"; tail -5 "$c/log.run"; exit 1; }
        t=$(endTime "$c")
        if [ $rel = v2412 ]; then
            echo "== $n, v2412 banner: fields at $t against OpenFOAM v2412"
            grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.run" ||
                { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
            python3 "$FIELDS" "$c/$t" "$ref" $TOL ${CMP[$n]} || fail=1
        elif python3 "$FIELDS" "$c/$t" "$ref" $TOL ${CMP[$n]// mDotC mDotE/} > /dev/null; then
            echo "  $n, v1912 banner: the fields match the v2412 reference  FAILED"; fail=1
        else
            echo "  $n, v1912 banner: the fields differ from the v2412 reference, as they should"
        fi
    done
done

[ $fail -eq 0 ] && echo "v2412 interCondensatingEvaporatingFoam forms: match OpenFOAM v2412" || { echo "v2412 interCondensatingEvaporatingFoam forms: FAILED"; exit 1; }
