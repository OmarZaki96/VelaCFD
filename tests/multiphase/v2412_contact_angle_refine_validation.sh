#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a contact-angle wall on a refining mesh. OpenFOAM maps
# the condition's stored gradient with the fields when dynamicRefineFvMesh
# splits the wall faces, and recomputes it only at the next interface
# correction, where the gradient of alpha takes its wall-normal part from
# that mapped gradient. VelaCFD's solver, rebuilt on the refined mesh,
# corrected the interface on the new mesh in its set-up and kept that
# gradient: U was 1e-2 off after one step with no warning (v1912 and v2412).
#
# The case: v2412 interFoam capillaryRise (theta0 45, limit gradient) with
# dynamicRefineFvMesh on alpha.water (maxRefinement 1, refineInterval 1),
# every linear solver converged to 1e-12 (the VOF settings-sweep base), one
# step of 1e-05 from the setFields start. OpenFOAM v2412 ran the same case
# (mesh from blockMesh); its fields at 1e-05 are stored gzipped in
# tests/multiphase/data/v2412ContactAngleRefine with the case. Fields to 1e-8
# (VelaCFD gives 3e-11), and the written wall gradient to 1e-8 of its largest
# value. Must-fail control: the same case with theta0 44 must differ.
#
# Usage: tests/multiphase/v2412_contact_angle_refine_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_contact_angle_refine_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_contact_angle_refine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412ContactAngleRefine"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_V2412_CONTACT_REFINE_TOL:-1e-8}
NAMES="U p_rgh alpha.water"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1

runCase() {  # <dir> [control]
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c"
    tar -xzf "$REF/case.tar.gz" -C "$c" --strip-components=1
    if [ "${2:-}" = control ]; then
        sed -i -E 's/^( *theta0 +)45;/\144;/' "$c/0/alpha.water"
        grep -q "theta0 *44;" "$c/0/alpha.water" || { echo "control edit failed"; exit 1; }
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
    s = s[s.index("walls", s.index("boundaryField")):]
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
runCase "$WORK/refine"
echo "== capillaryRise with dynamicRefineFvMesh, compared at 1e-05"
grep -q "Refined from 8000 to 8280 cells" "$WORK/refine/log.vela" ||
    { echo "  the mesh was not refined  FAILED"; fail=1; }
# shellcheck disable=SC2086
python3 "$FIELDS" "$WORK/refine/1e-05" "$ref" "$TOL" $NAMES || fail=1
wallGradient "$WORK/refine/1e-05/alpha.water" "$ref/alpha.water" || fail=1

runCase "$WORK/control" control
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/1e-05" "$ref" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "  must-fail control (theta0 44) matches  FAILED"
    fail=1
else
    echo "  PASS must-fail control (theta0 44)"
fi

[ $fail -eq 0 ] && echo "v2412 contact angle on a refining mesh: matches OpenFOAM v2412" || {
    echo "v2412 contact angle on a refining mesh: FAILED"
    exit 1
}
