#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of function-object settings found by the settings sweep,
# against stored OpenFOAM 13 and v2412 results on the pitzDaily mesh (four
# steps, written every two):
#   OpenFOAM 13 (incompressibleFluid): yPlus writes its start-time row and
#   0/yPlus; surfaces reads `cuttingPlane` as cutPlane; volFieldValue CoV
#   divides as OpenFOAM 13's protectedDivide (0/0 at the start row);
#   surfaceFieldValue's window is startTime/endTime (OpenFOAM 13 ignores
#   timeStart/timeEnd); fieldAverage restartOnOutput with an object-level
#   window and windowName (pMean_w); surfaceFieldValue areaNormalAverage and
#   UI; sets in csv (lineUniform, ordered and unordered points sets).
#   v2412 (simpleFoam): forces and forceCoeffs writeFields write force,
#   moment, forceCoeff and momentCoeff without the "<name>:" prefix
#   (useNamePrefix false); fieldAverage periodicRestart with an approximate
#   window (pMean_w); surfaceFieldValue sumDirection; sets in csv.
#   OpenFOAM 13 decomposed on 2 processors: sets (lineCellFace with
#   cellPointFace, ordered and unordered points) sampled as OpenFOAM 13 does,
#   on the master, with processor faces taking the value across the face;
#   an isoSurface empty at the start time on both processors is not
#   written, and a cutPlane crossing both processors (legacy vtk).
#   v2412 decomposed on 2 processors and restarted from the middle time:
#   forces writeFields (each processor's force and moment fields) and
#   fieldAverage, which each processor restarts from its own
#   uniform/functionObjects/functionObjectProperties (the means at the end
#   time); a face set keeping both processors' samples at a processor
#   face; patch, cuttingPlane and isoSurface surfaces (ascii vtp, point
#   values) with the processors' points merged.
# Every stored postProcessing file and field must exist in VelaCFD's run with
# the same words and numbers within VELA_FO_SETTINGS_TOL of the column (or
# row) magnitude.
# Must-fail control: the OpenFOAM 13 window endTime 0.0003 -> 0.0004.
#
# MAKE_REFERENCE=13|2412 with that OpenFOAM sourced rewrites a stored reference.
#
# Usage: tests/functionObjects/fo_settings_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "fo_settings_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fo_settings_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foSettings"
TOL=${VELA_FO_SETTINGS_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

unpack() {  # tree dir
    rm -rf "${2:?}"; mkdir -p "$2"
    tar -C "$2" -xzf "$DATA/case$1.tar.gz"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    t=$MAKE_REFERENCE
    unpack "$t" "$WORK/ref$t"
    app=foamRun; [ "$t" = 2412 ] && app=simpleFoam
    if [ "$t" = 2412p ]; then
        (cd "$WORK/ref$t" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
            sed -i 's/^endTime 4;/endTime 2;/' system/controlDict && mpirun -np 2 simpleFoam -parallel > log.run1 2>&1 &&
            sed -i 's/^endTime 2;/endTime 4;/; s/^startFrom startTime;/startFrom latestTime;/' system/controlDict &&
            mpirun -np 2 simpleFoam -parallel > log.run2 2>&1 &&
            tar -czf "$DATA/ref2412p.tar.gz" postProcessing processor1/4/force processor1/4/UMean processor1/4/pMean)
        echo "reference $t rewritten"
        exit 0
    fi
    (cd "$WORK/ref$t" && blockMesh > log.blockMesh 2>&1 && $app > log.run 2>&1)
    if [ "$t" = 13 ]; then
        (cd "$WORK/ref$t" && tar -czf "$DATA/ref13.tar.gz" postProcessing 0/yPlus 0.0004/yPlus 0.0004/pMean_w)
    else
        (cd "$WORK/ref$t" && tar -czf "$DATA/ref2412.tar.gz" postProcessing \
            4/force 4/moment 4/forceCoeff 4/momentCoeff 4/pMean_w)
    fi
    echo "reference $t rewritten"
    exit 0
fi

MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}

runVela() {  # tree dir
    if [ "$1" = 13p ]; then
        # The reference case was decomposed at writePrecision 6 (processor
        # points at 10 digits) and run at 15.
        sed -i 's/^writePrecision 15;/writePrecision 6;/' "$2/system/controlDict"
        (cd "$2" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            sed -i 's/^writePrecision 6;/writePrecision 15;/' system/controlDict &&
            $MPIRUN -np 2 "$BUILD/vela" -parallel > log.vela 2>&1) \
            || { tail -n 20 "$2/log.vela" "$2/log.decomposePar" "$2/log.blockMesh" 2>/dev/null; return 1; }
        return 0
    fi
    if [ "$1" = 2412p ]; then
        (cd "$2" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            sed -i 's/^endTime 4;/endTime 2;/' system/controlDict && $MPIRUN -np 2 "$BUILD/vela" -parallel > log.vela 2>&1 &&
            sed -i 's/^endTime 2;/endTime 4;/; s/^startFrom startTime;/startFrom latestTime;/' system/controlDict &&
            $MPIRUN -np 2 "$BUILD/vela" -parallel > log.vela2 2>&1) \
            || { tail -n 20 "$2/log.vela2" "$2/log.vela" "$2/log.decomposePar" 2>/dev/null; return 1; }
        return 0
    fi
    (cd "$2" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) \
        || { tail -n 20 "$2/log.vela" "$2/log.blockMesh" 2>/dev/null; return 1; }
}

compare() {  # tree dir -> 0 when every reference file matches
    local ref="$WORK/expected$1"
    rm -rf "$ref"; mkdir -p "$ref"
    tar -C "$ref" -xzf "$DATA/ref$1.tar.gz"
    # the decomposed run's flow differs from OpenFOAM 13's by ~1e-9 (solver
    # round-off across processors), far below a sampling mistake
    local tol=$TOL; [ "$1" = 13p ] || [ "$1" = 2412p ] && tol=1e-8
    python3 - "$ref" "$2" "$tol" <<'EOF'
import os, re, sys
ref, case, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
NUM = re.compile(r'^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$')
def lines(p):
    t = open(p).read()
    if t.startswith('/*'):
        t = t[t.find('*/') + 2:]
    return [l for l in t.splitlines() if not l.startswith('//')]
def toks(l):
    return re.findall(r'[^\s(),]+|[(),]', l)
bad = 0
for root, _, files in os.walk(ref):
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), ref)
        mine = os.path.join(case, rel)
        if not os.path.exists(mine):
            print('missing in VelaCFD:', rel); bad += 1; continue
        a, b = lines(os.path.join(root, f)), lines(mine)
        if rel.endswith('.xy'):
            # v2412 decomposed face sets: the two processors' samples at a
            # processor face share a distance and their order follows each
            # processor's tracking round-off; pairs with the same distance
            # text are compared in sorted order.
            def tied(ls):
                out, i = [], 0
                while i < len(ls):
                    j = i
                    while j + 1 < len(ls) and ls[j + 1].split()[:1] == ls[i].split()[:1]: j += 1
                    out += sorted(ls[i:j + 1]); i = j + 1
                return out
            a, b = tied(a), tied(b)
        if len(a) != len(b):
            print('%s: %d lines, OpenFOAM %d' % (rel, len(b), len(a))); bad += 1; continue
        rows = [(toks(x), toks(y)) for x, y in zip(a, b)]
        col = {}
        for ta, _ in rows:
            for i, s in enumerate(ta):
                if NUM.match(s): col[i] = max(col.get(i, 0.0), abs(float(s)))
        # round-off of a coordinate that is zero (1e-19 m) is judged against
        # the file's largest number
        whole = max(col.values() or [0.0])
        worst = 0.0
        for ta, tb in rows:
            if len(ta) != len(tb):
                print('%s: "%s" vs OpenFOAM "%s"' % (rel, ' '.join(tb)[:100], ' '.join(ta)[:100])); bad += 1; break
            row = max([abs(float(s)) for s in ta[1:] if NUM.match(s)] or [0.0])
            ok = True
            for i, (s, t) in enumerate(zip(ta, tb)):
                if NUM.match(s) and NUM.match(t):
                    d = abs(float(s) - float(t)) / max(col.get(i, 0.0), 1e-4 * row, 1e-12 * whole, 1e-300)
                    worst = max(worst, d)
                    if d > tol: ok = False
                elif s != t:
                    ok = False
            if not ok:
                print('%s: "%s" vs OpenFOAM "%s"' % (rel, ' '.join(tb)[:100], ' '.join(ta)[:100])); bad += 1; break
        else:
            print('%-45s max rel %.1e' % (rel, worst))
sys.exit(1 if bad else 0)
EOF
}

status=0
trees="13 2412"
if command -v mpirun > /dev/null; then trees="13 2412 13p 2412p"; else echo "== decomposed runs skipped (no mpirun)"; fi
for t in $trees; do
    unpack "$t" "$WORK/v$t"
    runVela "$t" "$WORK/v$t"
    if compare "$t" "$WORK/v$t"; then
        echo "PASS: OpenFOAM $t function-object settings match"
    else
        echo "FAIL: OpenFOAM $t function-object settings differ"; status=1
    fi
done

# Must-fail control: a different window must show up in surfaceFieldValue.dat.
unpack 13 "$WORK/control"
sed -i 's/endTime 0.0003;/endTime 0.0004;/' "$WORK/control/system/controlDict"
grep -q 'endTime 0.0004; }' "$WORK/control/system/controlDict" || { echo "FAIL: control edit"; exit 1; }
runVela 13 "$WORK/control"
if compare 13 "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "FAILED: must-fail control (window endTime 0.0004) passed"; status=1
else
    echo "PASS: must-fail control (window endTime 0.0004) fails"
fi
exit $status
