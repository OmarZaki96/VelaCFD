#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela noise` in the OpenFOAM v2412 dialect (the vortexShed tutorial's
# `runParallel noise -dict system/noiseDict-point` and
# `... noiseDict-surface`), against v2412's own noise run on the same
# files, stored in tests/utilities/data/noise2412 (CI has no v2412).
# The case: a controlDict with the v2412 banner, four Curle-style probe
# files with 11 samples (t = 100 .. 101), and an ascii EnSight case
# (as the Curle function object writes it, values over two lines, then
# "# end") naming pCurle with 11 times.
# Each step is run serially and with -parallel on 4 processors; v2412
# logs the dictionary file name, the frequency bounds and weighting, and
# stops in windowModel::validate when N exceeds the samples (as the
# tutorial does with its N 4096 and 11 samples). Steps:
#   point          pointNoise, N 4096: "Block size N = 4096 is larger ..."
#   pointOne       pointNoise with startTime 101 (one sample): "Unable to
#                  create FFT with 0 or 1 values"
#   surface        surfaceNoise, N 4096: the EnSight case read, then the
#                  window error
#   surfaceStart   surfaceNoise with startTime 100.35 and N 8: 7 times left
#   surfaceNoP     the case names pOther only: "Unable to find pressure
#                  field name pCurle ..."
#   surfaceMissing no EnSight case: "Cannot read file ..."
#   surfaceFits    N 4: the window fits (Windowing block logged); v2412
#                  goes on to read the surfaces, which Vela refuses (exit 2)
# Compared: stdout of the master, and the master's error block on stderr
# (the "[0] " lines in parallel; other processors' copies interleave at
# random in OpenFOAM's own runs and are not compared).
# Must-fail control: the point step with the v1912 banner in the
# controlDict must FAIL (v1912 log form, and -parallel is refused).
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/noise2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "noise2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: noise2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/noise2412"
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

banner() {  # version
    printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        '| =========                 |                                                 |' \
        '| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |' \
        "|  \\\\    /   O peration     | Version:  $1                                 |" \
        '|   \\  /    A nd           | Website:  www.openfoam.com                      |' \
        '|    \\/     M anipulation  |                                                 |' \
        '\*---------------------------------------------------------------------------*/'
}

header() {  # version object
    banner "$1"
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       dictionary;\n'
    printf '    object      %s;\n}\n\n' "$2"
}

# noiseDict: model, N, extra coefficient lines
noise_dict() {
    local model=$1 n=$2 extra=$3
    header v2412 noiseDict
    printf 'noiseModel      %s;\n\n%sCoeffs\n{\n' "$model" "$model"
    printf '    windowModel Hanning;\n    HanningCoeffs\n    {\n        overlapPercent 50;\n'
    printf '        symmetric yes;\n        extended yes;\n    }\n'
    if [ "$model" = pointNoise ]; then
        printf '    files\n    (\n'
        for i in 0 1 2 3; do printf '        "postProcessing/curlePoint/0/observer%s.dat"\n' $i; done
        printf '    );\n    nHeaderLine 6;\n    refColumn 0;\n    componentColumns (1);\n'
        printf '    mergeSeparators yes;\n    separator " ";\n'
    else
        printf '    file "postProcessing/curleSurface/surface/surface.case";\n    areaAverage yes;\n'
        printf '    reader ensight;\n    writer ensight;\n'
        printf '    writeOptions\n    {\n        ensight\n        {\n            collateTimes 1;\n'
        printf '            format binary;\n        }\n    }\n    p pCurle;\n'
    fi
    printf '    N %s;\n    rhoRef 1;\n%s}\n' "$n" "$extra"
}

make_case() {  # dir version
    local d=$1 v=${2:-v2412}
    rm -rf "$d"
    mkdir -p "$d/system" "$d/postProcessing/curlePoint/0" "$d/postProcessing/curleSurface/surface"
    for p in 0 1 2 3; do mkdir -p "$d/processor$p"; done
    { header "$v" controlDict
      printf '%s\n' 'application pimpleFoam;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 0.1;' 'writeControl timeStep;' 'writeInterval 1;' 'writeFormat ascii;' \
          'writePrecision 6;' 'timeFormat general;' 'timePrecision 6;'; } > "$d/system/controlDict"
    for i in 0 1 2 3; do
        { printf '# Curle\n# observer %s\n#\n#\n#\n# Time p\n' $i
          awk -v i=$i 'BEGIN { for (k = 0; k <= 10; k++) printf "%.1f %.6g\n", 100 + 0.1 * k, 1e-4 * (i + 1) * sin(0.7 * k + i) }'
        } > "$d/postProcessing/curlePoint/0/observer$i.dat"
    done
    cat > "$d/postProcessing/curleSurface/surface/surface.case" << 'EOF'
FORMAT
type: ensight gold

GEOMETRY
model:  1    data/********/geometry

VARIABLE
scalar per element:  1  pCurle  data/********/pCurle

TIME
time set:             1
number of steps:      11
filename start number: 0
filename increment:   1
time values:
100 100.1 100.2 100.3 100.4 100.5 100.6 100.7 100.8 100.9
101

# end
EOF
}

# Each step: its case and system/noiseDict-<step>.
setup() {
    local s=$1 d="$WORK/$1"
    make_case "$d"
    case $s in
        point) noise_dict pointNoise 4096 '' ;;
        pointOne) noise_dict pointNoise 4096 '    startTime 101;
' ;;
        surface) noise_dict surfaceNoise 4096 '' ;;
        surfaceStart) noise_dict surfaceNoise 8 '    startTime 100.35;
' ;;
        surfaceNoP)
            noise_dict surfaceNoise 4096 ''
            sed -i 's/ pCurle / pOther /' "$d/postProcessing/curleSurface/surface/surface.case" ;;
        surfaceMissing)
            noise_dict surfaceNoise 4096 ''
            rm -rf "$d/postProcessing/curleSurface" ;;
        surfaceFits) noise_dict surfaceNoise 4 '' ;;
    esac > "$d/system/noiseDict-$s"
}

STEPS="point pointOne surface surfaceStart surfaceNoP surfaceMissing surfaceFits"

# Normalise a log: from "Create time" on (stdout), the case path as <case>,
# the v2412 build tag of the fatal header dropped; stderr: the master's
# error block without its "[0] " tags.
norm_out() { sed -n '/^Create time/,$p' "$1" | sed "s#$2#<case>#g"; }
norm_err() {
    local t
    t=$(sed -e 's/ (openfoam-2412 patch=[0-9]*)//' -e "s#$2#<case>#g" "$1")
    if grep -q '^\[0\]' <<< "$t"; then
        # The other processors' tags can land inside the master's lines.
        sed -n 's/^\[0\] \{0,1\}//p' <<< "$t" | sed 's/\[[1-9][0-9]*\] \{0,1\}//g'
    else
        sed -n '/--> FOAM FATAL ERROR/,/^FOAM exiting/p' <<< "$t"
    fi | sed 's/ *$//'
}

run_noise() {  # step mode(ps|pp) -> out/err files; prints rc
    local s=$1 m=$2 d="$WORK/$1" rc=0
    if [ "$m" = pp ]; then
        (cd "$d" && $MPIRUN -np 4 "${NOISE[@]}" -dict "system/noiseDict-$s" -parallel \
            > "$WORK/$s.$m.out" 2> "$WORK/$s.$m.err") || rc=$?
    else
        (cd "$d" && "${NOISE[@]}" -dict "system/noiseDict-$s" > "$WORK/$s.$m.out" 2> "$WORK/$s.$m.err") || rc=$?
    fi
    echo $rc
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v noise > /dev/null || { echo "MAKE_REFERENCE needs v2412 sourced"; exit 1; }
    NOISE=(noise)
    mkdir -p "$REF"
    for s in $STEPS; do
        setup "$s"
        for m in ps pp; do
            run_noise "$s" $m > /dev/null
            norm_out "$WORK/$s.$m.out" "$WORK/$s" > "$REF/$s.$m.out"
            norm_err "$WORK/$s.$m.err" "$WORK/$s" > "$REF/$s.$m.err"
        done
    done
    echo "reference written to $REF"
    exit 0
fi

NOISE=("$BUILD/vela" noise)
fail=0
for s in $STEPS; do
    setup "$s"
    for m in ps pp; do
        rc=$(run_noise "$s" $m)
        norm_out "$WORK/$s.$m.out" "$WORK/$s" > "$WORK/$s.$m.out.n"
        if [ "$s" = surfaceFits ]; then
            # v2412 goes on to read the surfaces: Vela refuses there.
            [ "$rc" = 2 ] || { echo "FAIL $s $m: expected the refusal (exit 2), got $rc"; fail=1; }
            grep -q 'v2412 surfaceNoise processing' "$WORK/$s.$m.err" ||
                { echo "FAIL $s $m: no refusal message"; fail=1; }
        else
            [ "$rc" = 1 ] || { echo "FAIL $s $m: expected exit 1, got $rc"; fail=1; }
            norm_err "$WORK/$s.$m.err" "$WORK/$s" > "$WORK/$s.$m.err.n"
            if ! diff -u "$REF/$s.$m.err" "$WORK/$s.$m.err.n"; then
                echo "FAIL $s $m: error message differs"
                fail=1
            fi
        fi
        if diff -u "$REF/$s.$m.out" "$WORK/$s.$m.out.n"; then
            echo "ok   $s $m"
        else
            echo "FAIL $s $m: log differs"
            fail=1
        fi
    done
done

# Must-fail control: the v1912 dialect logs differently and refuses -parallel.
make_case "$WORK/control" v1912
setup point > /dev/null
cp "$WORK/point/system/noiseDict-point" "$WORK/control/system/"
rc=0
(cd "$WORK/control" && "$BUILD/vela" noise -dict system/noiseDict-point > "$WORK/control.out" 2> "$WORK/control.err") ||
    rc=$?
norm_out "$WORK/control.out" "$WORK/control" > "$WORK/control.out.n"
if diff -q "$REF/point.ps.out" "$WORK/control.out.n" > /dev/null; then
    echo "FAIL control: the v1912 log matched v2412's"
    fail=1
else
    echo "ok   control (v1912 log differs, as it must)"
fi
rc=0
(cd "$WORK/control" && $MPIRUN -np 2 "$BUILD/vela" noise -dict system/noiseDict-point -parallel \
    > "$WORK/control.pp.out" 2>&1) || rc=$?
if [ "$rc" = 0 ] || ! grep -q -- '-parallel outside the OpenFOAM v2412 dialect' "$WORK/control.pp.out"; then
    echo "FAIL control: -parallel not refused in the v1912 dialect"
    fail=1
else
    echo "ok   control (-parallel refused in the v1912 dialect)"
fi

[ $fail = 0 ] && echo "noise2412: all comparisons passed"
exit $fail
