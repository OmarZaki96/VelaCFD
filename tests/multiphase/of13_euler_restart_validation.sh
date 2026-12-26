#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13 multiphaseEuler restarted from a written time, against
# OpenFOAM 13's own restarted runs (the same restart: n-1 steps, then the
# last step from the latest time). Cases: the bubbleColumn and
# mixerVessel2DMRF tutorials, tight solvers and upwind convection, 3 steps.
# What a restart must do as OpenFOAM does:
#   - bubbleColumn (mixtureKEpsilon): epsilonm is written with its walls as
#     epsilonmWallFunction, so that the restart reads them back as the wall
#     function (written as fixedValue, OpenFOAM's restart differs by 19% in
#     epsilon); fieldAverage continues the stored averages (totalIter and
#     totalTime in <time>/uniform/<name>Properties, the means read back);
#   - mixerVessel2DMRF: with MRF zones each moving phase keeps Uf.<phase>,
#     read at the restart (ddtCorr uses its old time), and its normal part
#     follows the absolute flux.
# OpenFOAM 13 is not in CI, so the fields of its restarted runs are stored
# gzipped in tests/multiphase/data/of13EulerRestart with the cases and
# their meshes.
# Tolerance 1e-8 (Vela matches to 4e-10). Must-fail controls: bubbleColumn
# run straight through (no restart) and mixerVessel2DMRF restarted without
# its Uf fields must each FAIL against the restart reference.
#
# Usage: tests/multiphase/of13_euler_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_euler_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
TOL=1e-8
export VELA_SOLVER_SELECTION=exact

declare -A STORE END DT
STORE[bubbleColumn]="U.air U.water alpha.air p_rgh k.water epsilon.water nut.water Ct2 epsilonm km pMean"
STORE[mixerVessel2DMRF]="U.air U.water U.oil U.mercury alpha.air alpha.water alpha.oil p_rgh"
END[bubbleColumn]=0.015
DT[bubbleColumn]=0.005
END[mixerVessel2DMRF]=0.0003
DT[mixerVessel2DMRF]=0.0001

mk() {  # mk <case> <dir>
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$REF/$1.tar.gz" -C "$2"
}
setEnd() {  # setEnd <dir> <endTime> [latestTime]
    sed -i "s/^endTime .*/endTime         $2;/" "$1/system/controlDict"
    [ -z "${3:-}" ] || sed -i "s/^startFrom .*/startFrom       latestTime;/" "$1/system/controlDict"
}
# restart <case> <dir> [hook]: n-1 steps, the hook, then the last step from
# the latest time.
restart() {
    local c=$1 d=$2 e1
    e1=$(python3 -c "print(round(${END[$c]} - ${DT[$c]}, 12))")
    mk "$c" "$d"
    setEnd "$d" "$e1"
    (cd "$d" && "$VELA" -strict > log.vela1 2>&1) || { echo "vela failed ($c, first run)"; tail -20 "$d/log.vela1"; exit 1; }
    [ -z "${3:-}" ] || (cd "$d" && eval "$3")
    setEnd "$d" "${END[$c]}" latest
    (cd "$d" && "$VELA" -strict > log.vela 2>&1) || { echo "vela failed ($c, restart)"; tail -20 "$d/log.vela"; exit 1; }
}
compare() {  # compare <case> <dir>: 0 if it matches the reference
    local refDir=$WORK/ref_$1 f
    rm -rf "${refDir:?}"
    mkdir -p "$refDir"
    for f in ${STORE[$1]}; do gunzip -c "$REF/$1.$f.gz" > "$refDir/$f"; done
    python3 "$FIELDS" "$2/${END[$1]}" "$refDir" "$TOL" ${STORE[$1]}
}
control() {  # control <label> <case> <dir>: the run must FAIL
    if compare "$2" "$3" > "$3/compare.log" 2>&1; then
        cat "$3/compare.log"
        echo "must-fail control PASSED: $1 matches the restart reference"
        fail=1
    else
        echo "PASS must-fail control ($1)"
    fi
}

fail=0
for c in bubbleColumn mixerVessel2DMRF; do
    echo "== $c restarted at $(python3 -c "print(round(${END[$c]} - ${DT[$c]}, 12))")"
    restart "$c" "$WORK/$c"
    if compare "$c" "$WORK/$c"; then echo "PASS $c restart"; else
        echo "FAIL $c restart"
        fail=1
    fi
done
grep -q "Restarting averaging for fields" "$WORK/bubbleColumn/log.vela" || {
    echo "FAIL bubbleColumn: fieldAverage did not continue the stored averages"
    fail=1
}

straight=$WORK/bubbleColumn_straight
mk bubbleColumn "$straight"
(cd "$straight" && "$VELA" -strict > log.vela 2>&1) || { echo "vela failed (bubbleColumn straight)"; exit 1; }
control "bubbleColumn without a restart" bubbleColumn "$straight"
noUf=$WORK/mixerVessel2DMRF_noUf
restart mixerVessel2DMRF "$noUf" 'rm -f "$(ls -d 0.0002)"/Uf.*'
control "mixerVessel2DMRF restarted without Uf" mixerVessel2DMRF "$noUf"
exit $fail
