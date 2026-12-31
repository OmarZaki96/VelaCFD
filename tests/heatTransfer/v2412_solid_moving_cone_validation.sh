#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's solidFoam on a moving mesh, its
# heatTransfer/solidFoam/movingCone tutorial: a wedge of a solid cone heated
# at its tip, its points moved by velocityComponentLaplacian (x, directional
# diffusivity) from the cone's moving walls (dynamicMotionSolverFvMesh). The
# energy's time derivative takes the old level on the old cell volumes and,
# with PIMPLE meshFluxCorrection, the equation subtracts
# div(interpolate(rho h) meshPhi). OpenFOAM v1912, which CI installs, has no
# solidFoam, so the results are compared with what OpenFOAM v2412 computed
# for the same case, stored in tests/heatTransfer/data/v2412SolidMovingCone/
# ref (time 2e-4, 17 digits).
#
# The case (data/.../case) is the tutorial for 40 steps of 5e-6 s instead
# of 600, with tight linear solvers; the mesh is built with Vela's blockMesh.
# T, the motion fields (pointMotionUx, cellMotionUx), the mesh flux meshPhi
# and the moved points must agree within 1e-10 of their largest magnitude
# (T relative to its largest change from 300 K); they agree to ~1e-13.
# Must-fail controls: meshFluxCorrection false and the solid's Cp 454.5
# instead of 450. Determinism: a second run writes identical bytes.
# Restart: the run restarted from its own time 1e-4 reaches the same result
# (within 1e-7; the 0.11 build was 5e-3 off in T).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2412_solid_moving_cone_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_solid_moving_cone_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_solid_moving_cone_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412SolidMovingCone"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.0002
TOL=${VELA_MC_TOL:-1e-10}
OUT="T pointMotionUx cellMotionUx meshPhi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && solidFoam > log.run 2>&1)
    rm -rf "$DATA/ref"
    mkdir -p "$DATA/ref"
    for f in $OUT; do cp "$c/$END/$f" "$DATA/ref/"; done
    cp "$c/$END/polyMesh/points" "$DATA/ref/points"
    echo "reference written to $DATA/ref"
    exit 0
fi

runVela() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

# points file -> a pointField-like file compare_fields.py reads
pointsAsField() {
    python3 - "$1" "$2" <<'EOF'
import re, sys
s = open(sys.argv[1]).read()
body = s[s.index("}", s.index("FoamFile")) + 1 :]
m = re.search(r"(\d+)\s*\(", body)
n = int(m.group(1))
pts = re.findall(r"\(([^()]*)\)", body[m.end() :])[:n]
with open(sys.argv[2], "w") as f:
    f.write("FoamFile { class volVectorField; object points; }\n")
    f.write("internalField nonuniform List<vector> %d\n(\n" % n)
    for p in pts:
        f.write("(%s)\n" % p.strip())
    f.write(")\n;\nboundaryField {}\n")
EOF
}

compareRun() {
    local d=$1 ok=0 r="$WORK/refpts"
    mkdir -p "$r" "$d/cmp"
    for f in pointMotionUx cellMotionUx meshPhi; do cp "$DATA/ref/$f" "$r/"; cp "$d/$END/$f" "$d/cmp/"; done
    cp "$DATA/ref/T" "$r/"
    cp "$d/$END/T" "$d/cmp/"
    pointsAsField "$DATA/ref/points" "$r/points"
    pointsAsField "$d/$END/polyMesh/points" "$d/cmp/points"
    python3 "$FIELDS" "$d/cmp" "$r" "$TOL" T@300 pointMotionUx cellMotionUx meshPhi points || ok=1
    return $ok
}

fail=0
c="$WORK/vela"
fresh "$c"
runVela "$c" || { echo "Vela run failed"; exit 1; }
echo "== movingCone, time $END"
compareRun "$c" || fail=1

c2="$WORK/vela2"
fresh "$c2"
runVela "$c2" || { echo "second Vela run failed"; exit 1; }
for f in $OUT polyMesh/points; do
    cmp -s "$c/$END/$f" "$c2/$END/$f" || { echo "determinism: $f differs between runs"; fail=1; }
done

# Restart: Vela runs to step 20 (1e-4), restarts from its own written time
# and must reach the stored v2412 result within RTOL (OpenFOAM v2412's own
# restart is ~5e-9 off its uninterrupted run in meshPhi). The restarted
# mesh, motion solve and energy equation start from the written points
# (Vela built the solid's geometry from constant/polyMesh: T 5e-3 off).
RTOL=${VELA_MC_RESTART_TOL:-1e-7}
cr="$WORK/restart"
fresh "$cr"
sed -i 's/^writeInterval .*/writeInterval   20;/' "$cr/system/controlDict"
(cd "$cr" && "$VELA" blockMesh > log.blockMesh 2>&1 && sed -i 's/^endTime .*/endTime         0.0001;/' system/controlDict &&
    "$VELA" -strict > log.vela1 2>&1 && sed -i 's/^endTime .*/endTime         0.0002;/; s/^startFrom .*/startFrom       latestTime;/' system/controlDict &&
    "$VELA" -strict > log.vela2 2>&1) || { echo "restart runs failed"; tail -20 "$cr"/log.vela*; exit 1; }
echo "== movingCone restarted at 1e-4, time $END"
TOL_SAVE=$TOL
TOL=$RTOL
compareRun "$cr" || fail=1
TOL=$TOL_SAVE

# control label sed-expression file: must FAIL against the reference
control() {
    local label=$1 expr=$2 f=$3 ctl="$WORK/control"
    fresh "$ctl"
    sed -i "$expr" "$ctl/$f"
    if cmp -s "$ctl/$f" "$DATA/case/$f"; then
        echo "must-fail control ($label): the edit changed nothing in $f"
        fail=1
        return
    fi
    runVela "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compareRun "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control ($label) fails as required"
    fi
}
control "meshFluxCorrection false" 's/meshFluxCorrection  true;/meshFluxCorrection  false;/' system/fvSolution
control "Cp 454.5" 's/Cp      450;/Cp      454.5;/' constant/thermophysicalProperties

if [ $fail = 0 ]; then echo "v2412 solidFoam movingCone validation PASSED"; else echo "v2412 solidFoam movingCone validation FAILED"; fi
exit $fail
