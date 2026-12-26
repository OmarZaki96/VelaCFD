#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 planeChannel LES inlets on a
# decomposed case (the cases of turbulent_inflow2412_validation.sh,
# decomposed with Vela's decomposePar and run on 4 processors):
#   - turbulentDigitalFilterInlet (vector U and scalar T): the box random
#     numbers drawn on the master and the same on every processor, the
#     bounding box, gAverage and flow-rate sums over all processors (OF
#     tree order), the AMI per local face; T also with nearestFaceAMI;
#   - turbulentDFSEMInlet: eddies seeded on the processor owning the drawn
#     inlet area, eddy counts and volumes summed, the velocity from every
#     processor's eddies;
#   - decomposePar's v2412 written forms of both conditions and of the
#     mappedFile/constant PatchFunction1s, read back by the processor runs.
# OpenFOAM v1912, which CI installs, has none of these, so the results are
# compared with what OpenFOAM v2412 computed on the same decomposition
# (reconstructed), stored in tests/solvers/data/turbulentInflow2412/par
# (17 digits).
#
# Layout (2 2 1) splits the inlet between 2 processors and keeps the
# periodic sides whole: OpenFOAM's decomposePar writes processorCyclic
# patch values as the own cell values and uses them until the first
# boundary update, which Vela does not copy. T starts non-uniform (a
# uniform field makes limitedLinear's limiter decisions depend on the sign
# of round-off). Layout (1 2 2), DFSEM only, spreads the inlet over all 4
# processors; there the periodic sides are split, so T is left out.
# U, p, nut and T at the last step (3 steps of 2e-3 s) must agree within
# 1e-8 of their largest reference value.
# Must-fail control: the DFM case with the first row of the inlet's L
# changed.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/turbulent_inflow2412_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "turbulent_inflow2412_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: turbulent_inflow2412_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/turbulentInflow2412"
REF="$DATA/par"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
T=0.006
# name:setup:layout
CASES="DFM:DFM:221 FSM:FSM:221 DFSEM:DFSEM:221 DFMnf:DFMnf:221 DFSEM4:DFSEM:122"
command -v mpirun > /dev/null || { echo "mpirun not found"; exit 1; }
MPI=(mpirun --oversubscribe -np 4)
export OMP_NUM_THREADS=1
export FIXED_TIME=1700000000

# The time() shim (both codes seed the digital filter from time(0)).
cat > "$WORK/fixtime.c" <<'EOC'
#include <stdlib.h>
#include <time.h>
time_t time(time_t* t) {
    const char* e = getenv("FIXED_TIME");
    time_t v = e ? (time_t)atoll(e) : (time_t)1700000000;
    if (t) *t = v;
    return v;
}
EOC
cc -shared -fPIC -O2 -o "$WORK/libfixtime.so" "$WORK/fixtime.c"
SHIM="$WORK/libfixtime.so"

vars() { [ "$1" = 122 ] && echo "U p nut" || echo "U p nut T"; }

# makeCase dir setup layout: the decomposed case's input.
makeCase() {
    local s=$2
    rm -rf "$1"
    cp -r "$DATA/case" "$1"
    [ "$s" = DFMnf ] && s=DFM
    mv "$1/0/U.$s" "$1/0/U"
    mv "$1/0/T.$s" "$1/0/T"
    rm -f "$1"/0/U.* "$1"/0/T.*
    # (v2412's decomposePar refuses $internalField from a non-uniform list.)
    sed -i 's/\$internalField/uniform 300/' "$1/0/T"
    if [ "$2" = DFMnf ]; then
        sed -i '0,/type            turbulentDigitalFilterInlet;/s//&\n        AMIMethod       nearestFaceAMI;/' "$1/0/T"
    fi
    if [ "$3" = 221 ]; then
        python3 - "$1/0/T" <<'EOP'
import math, re, sys
n = 4 * 32 * 35
v = "\n".join("%.17g" % (300 + 0.3 * math.sin(0.37 * i) + 0.1 * math.cos(0.011 * i * i % 97)) for i in range(n))
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"internalField\s+uniform\s+[^;]*;", "internalField   nonuniform List<scalar>\n%d\n(\n%s\n)\n;" % (n, v), s, count=1)
open(p, "w").write(s)
EOP
    fi
    local lay="(${3:0:1} ${3:1:1} ${3:2:1})"
    sed -n '1,/^FoamFile/p' "$1/system/controlDict" > "$1/system/decomposeParDict"
    printf '{ version 2.0; format ascii; class dictionary; object decomposeParDict; }\n' >> "$1/system/decomposeParDict"
    printf 'numberOfSubdomains 4;\nmethod hierarchical;\ncoeffs { n %s; }\n' "$lay" >> "$1/system/decomposeParDict"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pisoFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    for c in $CASES; do
        IFS=: read -r n s l <<< "$c"
        makeCase "$WORK/ref_$n" "$s" "$l"
        (cd "$WORK/ref_$n" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
            LD_PRELOAD="$SHIM" "${MPI[@]}" pisoFoam -parallel > log.pisoFoam 2>&1 &&
            reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 30 "$WORK/ref_$n"/log.*; exit 1; }
        mkdir -p "$REF/$n"
        for f in $(vars "$l"); do gzip -9n -c "$WORK/ref_$n/$T/$f" > "$REF/$n/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run dir setup layout [sed expression for 0/U]: Vela's decomposePar, the
# decomposed run and reconstructPar.
run() {
    makeCase "$WORK/$1" "$2" "$3"
    [ -z "$4" ] || sed -i "$4" "$WORK/$1/0/U"
    (cd "$WORK/$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        LD_PRELOAD="$SHIM" VELA_NATURAL_DIC=1 "${MPI[@]}" "$BUILD/vela" -parallel > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { tail -n 30 "$WORK/$1"/log.*; return 1; }
}

compare() {  # dir reference layout
    mkdir -p "$WORK/ref/$2"
    local f vs
    vs=$(vars "$3")
    for f in $vs; do gunzip -c "$REF/$2/$f.gz" > "$WORK/ref/$2/$f"; done
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$WORK/$1/$T" "$WORK/ref/$2" "$TOL" $vs
}

for c in $CASES; do
    IFS=: read -r n s l <<< "$c"
    run "$n" "$s" "$l" || { echo "FAIL: turbulentInflow2412Parallel ($n) did not run"; exit 1; }
    echo "== $n, layout $l (must PASS)"
    compare "$n" "$n" "$l" || { echo "FAIL: turbulentInflow2412Parallel ($n)"; exit 1; }
done
# The DFSEM eddy log line (summed over the processors).
grep -qx "Turbulent DFSEM patch: inlet seeded 61 eddies with total volume 5.2301387753791309" "$WORK/DFSEM4/log.vela" || { echo "FAIL: no DFSEM log line"; exit 1; }

echo "== DFM with the inlet's L changed (must FAIL)"
run dfmL DFM 221 's/0.04446467692 0.01771245128/0.05 0.01771245128/' || { echo "FAIL: the control did not run"; exit 1; }
if compare dfmL DFM 221; then
    echo "FAIL: the must-fail control (L) passed"
    exit 1
fi
echo "PASS: turbulentInflow2412Parallel (and its must-fail control failed as it should)"
