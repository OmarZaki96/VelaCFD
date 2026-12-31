#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's XiFluid engine2Valve2D tutorial run
# decomposed (4 processors) against a stored OpenFOAM 13 run: the
# multiValveEngine mover (valve and piston distances over the whole mesh),
# the meshToMesh topology changer (the mesh of crank angle 0 swapped in at
# the first step: every processor's new mesh from decomposePar -mesh 0, the
# fields mapped on the undecomposed meshes, the non-conformal couples across
# processors stitched again), the flowRateInletVelocity turbulentBL profile
# (wall distance over the whole patch), the zonesGenerator ignition zone of
# the case's constant directory, and the uniformTotalPressure table of
# crank-angle time as decomposePar writes it (no units: arguments in the
# user time). Two steps of 0.001 CAD (stored case: the tutorial's meshes
# after Allmesh, decomposed by OpenFOAM 13, the tutorial's function objects
# left out).
# Must-fail control: engine speed 500 -> 550 rpm.
#
# Usage: tests/io/foundation_xi_engine_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_xi_engine_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_xi_engine_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationXiEngineParallel"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_XI_ENGINE_PAR_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

ref() {  # dir: the stored reference fields, unpacked
    for p in 0 1 2 3; do
        mkdir -p "$1/processor$p"
        for g in "$DATA/ref/processor$p"/*.gz; do
            gunzip -c "$g" > "$1/processor$p/$(basename "$g" .gz)"
        done
    done
}

run() {  # dir [rpm]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tgz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/omega           500 \[rpm\];/omega           $2 [rpm];/" "$1/system/controlDict"
        grep -q "omega           $2 \[rpm\];" "$1/system/controlDict" || { echo "no omega"; exit 1; }
    fi
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; echo "FAIL: vela -parallel ($1)"; exit 1; }
    grep -q '^End' "$1/log.vela" || { echo "FAIL: no End ($1)"; exit 1; }
}

compare() {  # dir: 0 when every processor's fields match
    local ok=0
    for p in 0 1 2 3; do
        python3 "$FIELDS" "$1/processor$p/0.002" "$WORK/ref/processor$p" "$TOL" U p T k omega phi || ok=1
    done
    return $ok
}

ref "$WORK/ref"
run "$WORK/case"
compare "$WORK/case" || { echo "FAIL: decomposed engine2Valve2D differs from OpenFOAM 13"; exit 1; }
echo "PASS: decomposed engine2Valve2D (4 processors, mesh swap) matches OpenFOAM 13 (rtol $TOL)"

# Serial case: 1.4 CAD (34 adjustable steps, tight solvers), the mesh of crank
# angle 0 swapped in at the first step. Cells beside the non-conformal
# couples sum their Gauss gradient faces in OpenFOAM's fvMesh patch order
# (couple faces at their own patch's place, after the original patch's
# remainder faces): on the uniform b field that order sets the sign of the
# gradient's round-off, which the shared multivariate limiter turns into
# linear or upwind at the exhaust valve gap. The swap onto the identical
# time-0 mesh maps fields unchanged (OpenFOAM's weights are exactly 1).
# Control: VELA_COUPLED_FACE_ORDER_POLY=1 (old order: fields 4e-5 to 1.5e-4 off at 1.4 CAD, fixed 4e-10).
serial() {  # dir [env...]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tgz" -C "$1" --exclude="processor*"
    python3 - "$1" <<'PY'
import re, sys
d = sys.argv[1]
p = d + '/system/fvSolution'; s = open(p).read()
s = re.sub(r'(tolerance\s+)[^;]+;', r'\g<1>1e-15;', s)
s = re.sub(r'(relTol\s+)[^;]+;', r'\g<1>0;', s)
s = s.replace('solver          PBiCGStab;\n        preconditioner  DIC;',
              'solver          PCG;\n        preconditioner  DIC;', 1)
s = re.sub(r'(MeshPhi\s*\{[^}]*?)tolerance\s+[^;]+;', r'\g<1>tolerance 1e-300; maxIter 200;', s)
open(p, 'w').write(s)
p = d + '/system/controlDict'; s = open(p).read()
for k, v in [('endTime', '1.4'), ('writeControl', 'adjustableRunTime'), ('writeInterval', '1.4'),
             ('writePrecision', '17'), ('adjustTimeStep', 'yes')]:
    s, n = re.subn(r'\n%s\s+[^;]+;' % k, '\n%s %s;' % (k, v), s)
    assert n == 1, k
open(p, 'w').write(s)
PY
    local dir=$1; shift
    (cd "$dir" && env "$@" OMP_NUM_THREADS=2 "$BUILD/vela" > log.vela 2>&1) ||
        { tail -20 "$dir/log.vela"; echo "FAIL: vela serial ($dir)"; exit 1; }
    grep -q '^End' "$dir/log.vela" || { echo "FAIL: no End ($dir)"; exit 1; }
}
mkdir -p "$WORK/serialRef"
for f in U p T; do gunzip -c "$DATA/serial/$f.gz" > "$WORK/serialRef/$f"; done
STOL=${VELA_XI_ENGINE_SERIAL_TOL:-2e-9}
serial "$WORK/serial" VELA_SOLVER_SELECTION=exact
python3 "$FIELDS" "$WORK/serial/1.4" "$WORK/serialRef" "$STOL" U p T ||
    { echo "FAIL: serial engine2Valve2D (1.4 CAD) differs from OpenFOAM 13"; exit 1; }
echo "PASS: serial engine2Valve2D to 1.4 CAD matches OpenFOAM 13 (rtol $STOL)"
serial "$WORK/serialControl" VELA_SOLVER_SELECTION=exact VELA_COUPLED_FACE_ORDER_POLY=1
if python3 "$FIELDS" "$WORK/serialControl/1.4" "$WORK/serialRef" "$STOL" U p T > /dev/null; then
    echo "FAIL: control (old couple face order) matched OpenFOAM 13"
    exit 1
fi
echo "PASS: control (old couple face order) differs"

run "$WORK/control" 550
if compare "$WORK/control" > /dev/null; then
    echo "FAIL: control (550 rpm) matched the 500 rpm reference"
    exit 1
fi
echo "PASS: control (550 rpm) differs"
