#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's windshieldCondensation dictionaries
# (chtMultiRegionFoam, humidityTemperatureCoupledMixed on the cabin's wall
# to the glass, water vapour H2O carried by the scalarTransport function
# object of region cabin) on a 2-D box: a cold windshield (10 x 3 cells,
# 260 K, exterior convective wall) under a cabin (10 x 9 cells) of humid air
# blown in from the left, with a thin film (1e-7 m) on the glass from the
# start. 50 steps of 0.01 s with tight linear solvers. Five function
# objects of one region (probes, volFieldValue and fieldMinMax, in the
# cabin and in the windshield) write tables every 5 steps.
#
# What v2412 does differently from v1912 here: its scalarTransport writes
# H2O itself after it solves (v1912 writes it with the solver's fields,
# before), so the written H2O holds the step's transport; and the case's
# controlDict banner reads "Version: 2412" (v2412's foamDictionary rewrote
# it), which must still select v2412's rules. A function object with
# `region` runs on that region; v2412 writes probes under
# postProcessing/<name>/<region>/0 with left-aligned columns (H2O's too,
# though H2O appears after the start) and other tables under
# postProcessing/<region>/<name>/0. OpenFOAM v1912, which CI
# installs, has neither, so the results are compared with what OpenFOAM
# v2412 computed for the same case, stored in
# tests/heatTransfer/data/v2412Humidity/ref (time 0.5, 17 digits, and
# the postProcessing tables).
#
# Tolerances: H2O and the film thickness within 1e-8 of their largest
# value (they agree to ~3e-10), the temperatures within 1e-6 of their
# largest change (~5e-8), the flow within 1e-5 (~1e-7). Tables: every
# non-number the same, numbers within 1e-6 relative plus 1e-9 (~7e-9
# relative, 4e-11 in the smallest velocity component).
# Must-fail controls: the initial film 1.001e-7 m instead of 1e-7 m and
# the cabin's initial H2O 0.01001 instead of 0.01, and the windshield's
# fieldMinMax given region cabin. Determinism:
# a second run writes identical bytes.
# Decomposed (2 processors split across the humid wall, and 4) against
# the same stored results, with a decomposed must-fail control.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2412_humidity_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_humidity_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_humidity_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412Humidity"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.5
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir: a copy of the stored case
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# mesh dir tool...: blockMesh, the two regions, 0/ from 0.orig
mesh() {
    local d=$1
    shift
    (
        cd "$d"
        "$@" blockMesh > log.blockMesh 2>&1
        "$@" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1
        mkdir -p 0
        cp -r 0.orig/* 0/
    )
}

# runVela dir: mesh, solve
runVela() {
    mesh "$1" "$VELA" || { echo "meshing failed in $1"; return 1; }
    (cd "$1" && OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

FILES="cabin/H2O cabin/H2OThickness cabin/T cabin/U windshield/T"
TABLES="fluidProbes/cabin/0/T fluidProbes/cabin/0/U fluidProbes/cabin/0/H2O solidProbes/windshield/0/T
cabin/fluidAvg/0/volFieldValue.dat windshield/solidAvg/0/volFieldValue.dat windshield/solidMinMax/0/fieldMinMax.dat"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    fresh "$c"
    mesh "$c" env
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    mkdir -p "$DATA/ref/cabin" "$DATA/ref/windshield"
    for f in $FILES; do gzip -9c "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    for f in $TABLES; do
        mkdir -p "$DATA/ref/tables/$(dirname "$f")"
        gzip -9nc "$c/postProcessing/$f" > "$DATA/ref/tables/$f.gz"
    done
    echo "reference written to $DATA/ref"
    exit 0
fi

ref="$WORK/ref"
rm -rf "$ref"
mkdir -p "$ref/cabin" "$ref/windshield"
for f in $FILES; do gunzip -c "$DATA/ref/$f.gz" > "$ref/$f"; done
for f in $TABLES; do
    mkdir -p "$ref/postProcessing/$(dirname "$f")"
    gunzip -c "$DATA/ref/tables/$f.gz" > "$ref/postProcessing/$f"
done

# tables case-dir: every postProcessing table as v2412's, numbers within
# 1e-6 relative plus 1e-9, everything else character for character
tables() {
    python3 - "$1/postProcessing" "$ref/postProcessing" $TABLES << 'EOF'
import re, sys
got, want, names = sys.argv[1], sys.argv[2], sys.argv[3:]
num = re.compile(r"[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")
ok, worst = True, 0.0
for n in names:
    try:
        a = open(got + "/" + n).read().splitlines()
    except OSError:
        print("  missing table", n)
        ok = False
        continue
    b = open(want + "/" + n).read().splitlines()
    if len(a) != len(b):
        print("  %s: %d lines, v2412 %d" % (n, len(a), len(b)))
        ok = False
        continue
    for i, (x, y) in enumerate(zip(a, b)):
        tx, ty = re.split(r"([\s()]+)", x), re.split(r"([\s()]+)", y)
        same = len(tx) == len(ty)
        for p, q in zip(tx, ty) if same else []:
            if num.match(p) and num.match(q) and not x.startswith("#"):
                d = abs(float(p) - float(q))
                if abs(float(q)) > 1e-9:  # not round-off noise such as U_z
                    worst = max(worst, d / abs(float(q)))
                same = same and d <= 1e-6 * max(abs(float(p)), abs(float(q))) + 1e-9
            else:
                # padding after a number depends on its digits
                same = same and (p == q or (not x.startswith("#") and p.strip() == q.strip()))
        if not same:
            print("  %s line %d:\n    vela  %s\n    v2412 %s" % (n, i + 1, x, y))
            ok = False
            break
print("  postProcessing tables: %d files, largest relative difference %.2g" % (len(names), worst))
sys.exit(0 if ok else 1)
EOF
}

compare() {  # case-dir
    local ok=0
    python3 "$FIELDS" "$1/$END/cabin" "$ref/cabin" 1e-8 H2O H2OThickness || ok=1
    python3 "$FIELDS" "$1/$END/cabin" "$ref/cabin" 1e-6 T@300 || ok=1
    python3 "$FIELDS" "$1/$END/windshield" "$ref/windshield" 1e-6 T@300 || ok=1
    python3 "$FIELDS" "$1/$END/cabin" "$ref/cabin" 1e-5 U || ok=1
    tables "$1" || ok=1
    return $ok
}

fail=0
echo "== v2412 windshieldCondensation dictionaries on a 2-D box, 50 steps, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for f in $FILES; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
for f in $TABLES; do cmp -s "$c/postProcessing/$f" "$d/postProcessing/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file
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
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "film 1.001e-7 m" 's/thickness       uniform 1e-07;/thickness       uniform 1.001e-07;/' 0.orig/cabin/T
control "initial H2O 0.01001" 's/^internalField   uniform 0.01;/internalField   uniform 0.01001;/' 0.orig/cabin/H2O
control "solidMinMax in region cabin" 's/region windshield; fields (T); }/region cabin; fields (T); }/' system/controlDict

# Decomposed runs: the case on 2 processors split across the wall (the
# cabin's side of the humid wall on one processor, the glass's on the
# other) and on 4, against the same stored v2412 results (v2412's own
# decomposed run gives its serial results to 4e-10 in H2O). OpenFOAM
# v1912's decomposePar cannot read the v2412 fields, so it copies 0/
# (-copyZero) and the processor patches are added to each field;
# gather_processor_fields.py assembles the internal fields. Must-fail
# control: the film 1.001e-7 m, decomposed on 2.
# runDecomposed dir split np [sed-expression file]
runDecomposed() {
    local d=$1 split=$2 np=$3
    fresh "$d"
    [ -n "${4:-}" ] && sed -i "$4" "$d/$5"
    mesh "$d" "$VELA" || { echo "meshing failed in $d"; return 1; }
    for s in system system/cabin system/windshield; do
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s); delta 0.001; }\n' \
            "$np" "$split" > "$d/$s/decomposeParDict"
    done
    (cd "$d" && decomposePar -allRegions -copyZero > log.decomposePar 2>&1) || { echo "decomposePar failed in $d"; return 1; }
    for f in "$d"/processor*/0/*/*; do
        [ -f "$f" ] || continue
        python3 - "$f" << 'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.rindex("}")
open(p, "w").write(s[:i] + '    "procBoundary.*" { type processor; value $internalField; }\n' + s[i:])
EOF
    done
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$d" && OMP_NUM_THREADS=1 $MPIRUN -np "$np" "$VELA" -parallel -strict > log.vela 2>&1) ||
        { tail -20 "$d/log.vela"; return 1; }
    python3 "$HERE/../cht/gather_processor_fields.py" "$d" cabin "$END" "$d/$END/cabin" H2O H2OThickness T U &&
        python3 "$HERE/../cht/gather_processor_fields.py" "$d" windshield "$END" "$d/$END/windshield" T
}
# compareFields case-dir: compare without the tables (not reconstructed)
compareFields() {
    local ok=0
    python3 "$FIELDS" "$1/$END/cabin" "$ref/cabin" 1e-8 H2O H2OThickness || ok=1
    python3 "$FIELDS" "$1/$END/cabin" "$ref/cabin" 1e-6 T@300 || ok=1
    python3 "$FIELDS" "$1/$END/windshield" "$ref/windshield" 1e-6 T@300 || ok=1
    python3 "$FIELDS" "$1/$END/cabin" "$ref/cabin" 1e-5 U || ok=1
    return $ok
}
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
if ! command -v mpirun > /dev/null || ! command -v decomposePar > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun or decomposePar not found)"
else
    for spec in "1_2_1 2" "2_2_1 4"; do
        read -r split np <<< "$spec"
        echo "== decomposed on $np processors (simple ${split//_/ })"
        d="$WORK/par$np"
        if runDecomposed "$d" "${split//_/ }" "$np"; then
            compareFields "$d" || { echo "FAILED"; fail=1; }
        else
            echo "  decomposed run failed"
            fail=1
        fi
    done
    d="$WORK/parControl"
    if runDecomposed "$d" "1 2 1" 2 's/thickness       uniform 1e-07;/thickness       uniform 1.001e-07;/' 0.orig/cabin/T &&
        ! compareFields "$d" > "$d/compare.log" 2>&1; then
        echo "  must-fail control (decomposed, film 1.001e-7 m): fails as required"
    else
        echo "  must-fail control (decomposed, film 1.001e-7 m) PASSED or did not run"
        fail=1
    fi
fi

if [ $fail = 0 ]; then
    echo "== v2412 humidity validation: PASS"
else
    echo "== v2412 humidity validation: FAIL"
    exit 1
fi
