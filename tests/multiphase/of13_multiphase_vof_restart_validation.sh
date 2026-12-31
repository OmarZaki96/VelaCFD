#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a restart of OpenFOAM 13/14 incompressibleMultiphaseVoF.
# The mixture density's old time is first requested in ddt(rho,U), after the
# first phase-fraction solve of a run has already reassigned rho, so OpenFOAM
# 13/14's first step of every run takes the updated density as its old-time
# value. From a still start (time 0) that changes nothing; on a restart of a
# moving flow it does: OpenFOAM's restart differs from its continuous run by
# 3e-2 in U. VelaCFD used the start-of-step density, matched OpenFOAM's
# continuous run instead of its restart, and gave no warning.
#
# The case: damBreak4phase (OpenFOAM 13's incompressibleMultiphaseVoF
# damBreak4phaseLaminar with every linear solver converged to 1e-12, the
# OpenFOAM 13 VoF settings-sweep base) restarted from OpenFOAM 13's own fields
# at 0.004 for 4 steps of 1e-3. OpenFOAM 13 (build 13-18870c24d21c) ran the
# same restart; its fields at 0.008 are stored gzipped in
# tests/multiphase/data/of13MultiphaseVoFRestart with the case (mesh from
# blockMesh), and so are the fields of its continuous run from 0.
# Fields to 1e-8. Must-fail control: the restarted fields compared with
# OpenFOAM 13's continuous run must differ (the start-of-step density).
#
# Usage: tests/multiphase/of13_multiphase_vof_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_multiphase_vof_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_multiphase_vof_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13MultiphaseVoFRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_MULTIPHASE_RESTART_TOL:-1e-8}
NAMES="U p_rgh alpha.water alpha.oil alpha.mercury"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1

for tag in restart continuous; do
    r="$WORK/reference/$tag"
    rm -rf "${r:?}"
    mkdir -p "$r"
    for f in $NAMES; do gunzip -c "$REF/$tag.$f.gz" > "$r/$f"; done
done

c="$WORK/case"
rm -rf "${c:?}"
mkdir -p "$c"
tar -xzf "$REF/case.tar.gz" -C "$c" --strip-components=1
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { tail -n 20 "$c"/log.*; exit 1; }

fail=0
echo "== restart from OpenFOAM 13's 0.004 fields, compared at 0.008 with OpenFOAM 13's restart"
# shellcheck disable=SC2086
python3 "$FIELDS" "$c/0.008" "$WORK/reference/restart" "$TOL" $NAMES || fail=1
# shellcheck disable=SC2086
if python3 "$FIELDS" "$c/0.008" "$WORK/reference/continuous" "$TOL" $NAMES > "$WORK/control.log" 2>&1; then
    cat "$WORK/control.log"
    echo "  must-fail control (OpenFOAM 13's continuous run) matches  FAILED"
    fail=1
else
    echo "  PASS must-fail control (OpenFOAM 13's continuous run differs)"
fi

[ $fail -eq 0 ] && echo "OpenFOAM 13 multiphase VoF restart: matches OpenFOAM 13" || {
    echo "OpenFOAM 13 multiphase VoF restart: FAILED"
    exit 1
}
