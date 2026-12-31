#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a restart with a contact angle that limits alpha
# ("limit alpha"). OpenFOAM's dictionary constructor sets the face values of
# the condition from the stored gradient (or the cell values) without the
# [0, 1] clip that every later evaluation applies, so the first step of a
# restart sees unclipped face values. VelaCFD clipped them at once, and a
# restart was 1e-4 off after one step with no warning (OpenFOAM v1912, v2412
# and 13 construct the condition the same way).
#
# The case: OpenFOAM 13's incompressibleVoF capillaryRise with theta0 45 and
# limit alpha, every linear solver converged to 1e-12 (the OpenFOAM 13 VoF
# settings-sweep base), restarted from OpenFOAM 13's own fields at 4e-05 for
# 4 steps of 1e-05. OpenFOAM 13 (build 13-18870c24d21c) ran the same restart;
# its fields at 8e-05 are stored gzipped in
# tests/multiphase/data/of13ContactAngleRestart with the case (mesh from
# blockMesh). Fields to 1e-7 (a converged run from 0 gives 1e-9).
# Must-fail control: the same restart with "limit none" must differ.
#
# The written wall gradient is compared too (to 1e-7 of its largest value).
# Where the clip acts, OpenFOAM's gradient of alpha takes its wall-normal part
# from the stored gradient (fixedGradient's snGrad), not from the clipped face
# value, and the next stored gradient follows from it. VelaCFD used the face
# value, so the gradient it wrote at the contact line was a third too small
# (8512 against 5680) and its own restarts differed by 2e-4.
#
# Usage: tests/multiphase/of13_contact_angle_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_contact_angle_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_contact_angle_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13ContactAngleRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_CONTACT_RESTART_TOL:-1e-7}
NAMES="U p_rgh alpha.water"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1

runCase() {  # <dir> [control]
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c"
    tar -xzf "$REF/case.tar.gz" -C "$c" --strip-components=1
    if [ "${2:-}" = control ]; then
        sed -i -E 's/^( *limit +)alpha;/\1none;/' "$c/4e-05/alpha.water"
        grep -q "limit *none;" "$c/4e-05/alpha.water" || { echo "control edit failed"; exit 1; }
    fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$c"/log.*; exit 1; }
}

ref="$WORK/reference"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done

wallGradient() {  # <vela alpha.water> <reference alpha.water>
    python3 - "$1" "$2" "$TOL" << 'PY'
import re, sys
def grad(p):
    s = open(p).read()
    s = s[s.index("walls"):]
    m = re.search(r"gradient\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", s)
    return [float(x) for x in s[m.end():].split(")")[0].split()]
a, b, tol = grad(sys.argv[1]), grad(sys.argv[2]), float(sys.argv[3])
sc = max(abs(x) for x in b) or 1
d = max(abs(x - y) for x, y in zip(a, b)) / sc
print("  walls gradient  max rel %.2e  %s" % (d, "ok" if d <= tol and len(a) == len(b) else "FAILED"))
sys.exit(0 if d <= tol and len(a) == len(b) else 1)
PY
}

fail=0
runCase "$WORK/restart"
echo "== restart from OpenFOAM 13's 4e-05 fields, compared at 8e-05"
# shellcheck disable=SC2086
python3 "$FIELDS" "$WORK/restart/8e-05" "$ref" "$TOL" $NAMES || fail=1
wallGradient "$WORK/restart/8e-05/alpha.water" "$ref/alpha.water" || fail=1

runCase "$WORK/control" control
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/8e-05" "$ref" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "  must-fail control (limit none) matches  FAILED"
    fail=1
else
    echo "  PASS must-fail control (limit none)"
fi

[ $fail -eq 0 ] && echo "OpenFOAM 13 contact-angle restart: matches OpenFOAM 13" || {
    echo "OpenFOAM 13 contact-angle restart: FAILED"
    exit 1
}
