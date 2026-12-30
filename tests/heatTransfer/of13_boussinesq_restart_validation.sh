#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 transient buoyant `solver fluid` restart
# with an incompressible thermo, against OpenFOAM 13's own restart: a coarse
# hotRoom (heRhoThermo, Boussinesq, eConst, sensibleInternalEnergy,
# kEpsilon) restarted at t = 6 s from OpenFOAM 13's written fields and run
# 3 steps. OpenFOAM 13's fluid module keeps the file's p (it only sets
# p_rgh = p - rho gh - pRef and the reference cell); VelaCFD shifted p to
# pRefValue at the reference cell as v1912's buoyantPimpleFoam does, and the
# first step's pressure work div(phi, p/rho) was off (T 1.2e-4 off, OpenFOAM's
# own spread 7e-12).
# Must-fail control: the restart with the written p raised by 1 Pa (which
# OpenFOAM 13 sees in its energy equation).
#
# Stage backward (2 ranks): ddt backward, restarted at t = 10 from OpenFOAM
# 13's own backward run (data/.../backward10, with U_0, k_0, ...), one step
# on 2 processors (simple 2 1 1) against OpenFOAM 13's decomposed run
# (refBackward; its serial run agrees to 6e-14). OpenFOAM 13 takes backward
# weights for a field with two old levels whatever the time index; VelaCFD
# went by the time index, which its decomposed start did not have, and took
# Euler weights there (T 1.6e-5 off). Must-fail control: the start without
# the _0 files.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored results.
#
# Usage: tests/heatTransfer/of13_boussinesq_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_boussinesq_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_boussinesq_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13BoussinesqRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_BRESTART_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

setUp() {  # dir control(0|1)
    local c=$1
    rm -rf "$c"; cp -r "$DATA/case" "$c"
    for f in "$c"/6/*.gz; do gunzip "$f"; done
    if [ "$2" = 1 ]; then
        python3 - "$c/6/p" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('internalField'); j = s.index('(', i); k = s.index(')', j)
vals = [repr(float(v) + 1.0) for v in s[j + 1:k].split()]
open(p, 'w').write(s[:j + 1] + '\n' + '\n'.join(vals) + '\n' + s[k:])
PY
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    setUp "$WORK/ref" 0
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; tail -20 "$WORK/ref/log.foamRun"; exit 1; }
    for f in T U p_rgh; do gzip -9 -n -c "$WORK/ref/12/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; return 1; }
}

r="$WORK/reference/12"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in T U p_rgh; do gunzip -c "$DATA/ref/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" 0
if runVela "$WORK/case" && python3 "$FIELDS" "$WORK/case/12" "$r" "$TOL" T@300 U p_rgh@1e5; then
    echo "PASS restart"
else
    echo "FAIL restart"; fail=1
fi
setUp "$WORK/control" 1
runVela "$WORK/control" || { echo "FAIL: control did not run"; exit 1; }
if python3 "$FIELDS" "$WORK/control/12" "$r" "$TOL" T@300 U p_rgh@1e5 > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see p + 1 Pa"; fail=1
else
    echo "PASS must-fail control"
fi

setUpBackward() {  # dir control(0|1)
    local c=$1
    rm -rf "$c"; cp -r "$DATA/case" "$c"
    rm -rf "${c:?}/6"; cp -r "$DATA/backward10" "$c/10"
    for f in "$c"/10/*.gz; do gunzip "$f"; done
    [ "$2" = 1 ] && rm "$c"/10/*_0
    sed -i 's/default *Euler;/default backward;/' "$c/system/fvSchemes"
    sed -i 's/^endTime .*/endTime 12;/; s/^writeInterval .*/writeInterval 1;/' "$c/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$c/system/decomposeParDict"
}
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
mkdir -p "$WORK/none"
if ! command -v mpirun > /dev/null; then
    echo "== backward (2 ranks): SKIPPED (mpirun not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== backward (2 ranks): SKIPPED (VelaCFD built without MPI)"
else
    rb="$WORK/referenceBackward/12"
    rm -rf "$WORK/referenceBackward"; mkdir -p "$rb"
    for f in T U p_rgh; do gunzip -c "$DATA/refBackward/$f.gz" > "$rb/$f"; done
    for k in 0 1; do
        c="$WORK/backward$k"
        setUpBackward "$c" "$k"
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 20 "$c"/log.*; echo "FAIL backward$k (run)"; fail=1; continue; }
    done
    if python3 "$FIELDS" "$WORK/backward0/12" "$rb" "$TOL" T@300 U p_rgh@1e5; then
        echo "PASS backward (2 ranks)"
    else
        echo "FAIL backward (2 ranks)"; fail=1
    fi
    if python3 "$FIELDS" "$WORK/backward1/12" "$rb" "$TOL" T@300 U p_rgh@1e5 > "$WORK/backward1/compare.log" 2>&1; then
        cat "$WORK/backward1/compare.log"; echo "must-fail control PASSED: the comparison cannot see U_0"; fail=1
    else
        echo "PASS must-fail control (backward without _0 files)"
    fi
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 Boussinesq restart validation: PASS" ||
    { echo "== OpenFOAM 13 Boussinesq restart validation: FAIL"; exit 1; }
