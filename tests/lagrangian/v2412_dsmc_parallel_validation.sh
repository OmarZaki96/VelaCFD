#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of decomposed dsmcInitialise and dsmcFoam runs in cases whose
# controlDict banner names OpenFOAM v2412. In a decomposed run v2412 seeds
# each processor's random generator with its number, molecules that reach a
# processor face go to the neighbour (Cloud::move: kept ones stay in order,
# received ones are appended in the order of the neighbour processors and
# move on), the fields' processor patches take the neighbour's cells, the
# log sums the processors over OpenFOAM's reduction tree, and every processor
# writes the particleCount of all of them and the same
# functionObjectProperties (fieldAverage's totalIter and totalTime).
#
# The case is the supersonicCorner tutorial on 4 processors (method simple),
# with 100 times fewer, heavier molecules (nEquivalentParticles x100), run
# for 10 steps. OpenFOAM v1912, which CI installs, has no v2412, so the
# results are compared with what OpenFOAM v2412 wrote for the same case
# (decomposed with v2412's decomposePar), stored in
# tests/lagrangian/data/v2412DsmcParallel: the SHA-256 of each file every
# processor wrote at the end time (fields, clouds and uniform files, after
# the FoamFile header), and the log from "Starting time loop" on without
# timings. DSMC is exact (TOL 0). Must-fail control: the same case
# with a v1912 banner (one random stream order) must differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs).
#
# Usage: tests/lagrangian/v2412_dsmc_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_dsmc_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_dsmc_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412DsmcParallel"
END=1e-05
NP=4
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v mpirun > /dev/null || { echo "mpirun not found"; exit 1; }
export OMP_NUM_THREADS=1
MPI=(mpirun --oversubscribe -np $NP)

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/discreteMethods/dsmcFoam/supersonicCorner" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/discreteMethods/dsmcFoam/supersonicCorner"

makeCase() {  # <dir> <release>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$c/"
    chmod -R u+w "$c"
    rm -rf "$c/constant/polyMesh" "$c/0/lagrangian" "$c/0/uniform" "$c/0/dsmcSigmaTcRMax"
    python3 - "$c" "$2" "$END" <<'PY'
import re, sys
c, release, end = sys.argv[1:4]
p = c + "/system/controlDict"
s = open(p).read()
# The banner names the release.
s = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
     "| =========                 |                                                 |\n"
     "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n"
     "|  \\\\    /   O peration     | Version:  %s                                 |\n"
     "\\*---------------------------------------------------------------------------*/\n" % release) + s
for key, val in (("endTime", end), ("writeInterval", end)):
    s2 = re.sub(r"\n" + key + r"\s+[^;]*;", "\n" + key + " " + val + ";", s)
    if s2 == s:
        sys.exit("no " + key + " in " + p)
    s = s2
open(p, "w").write(s)
p = c + "/constant/dsmcProperties"
s = open(p).read()
s2 = re.sub(r"\nnEquivalentParticles\s+[^;]*;", "\nnEquivalentParticles 1.2e14;", s)
if s2 == s:
    sys.exit("no nEquivalentParticles in " + p)
open(p, "w").write(s2)
PY
}

logBody() {  # log -> from "Starting time loop" on, without timings and run trailers
    sed -n '/^Starting time loop/,$p' "$1" |
        grep -v -E '^(ExecutionTime|End$|Finalising parallel run|Timing \(wall clock\)|Notices:|--> VelaCFD notice)' |
        sed -e '/^$/N;/^\n$/D'
}

initLogBody() {  # dsmcInitialise log -> from "Create time" on, without timings and run trailers
    sed -n '/^Create time/,$p' "$1" |
        grep -v -E '^(ExecutionTime|End$|Finalising parallel run|Notices:|--> VelaCFD notice)' |
        sed -e '/^$/N;/^\n$/D'
}

# The per-processor results at the end time: the SHA-256 of every file after
# its FoamFile header (fields, clouds, uniform files), and both logs.
collect() {  # <case dir> <out dir>
    local c=$1 o=$2 p f
    rm -rf "${o:?}"
    mkdir -p "$o"
    for p in $(cd "$c" && ls -d processor* | sort); do
        (cd "$c/$p/$END" && find . -type f | sort) | while read -r f; do
            echo "$p $f $(awk 'BEGIN{h=0} /^FoamFile/{h=1} h==1 && /^}/{h=2; next} h==2' "$c/$p/$END/$f" |
                sha256sum | cut -c1-64)"
        done
    done > "$o/files.sha256"
    logBody "$c/log.dsmcFoam" > "$o/log.dsmcFoam"
    initLogBody "$c/log.dsmcInitialise" > "$o/log.dsmcInitialise"
}

c="$WORK/v2412"
makeCase "$c" v2412
if [ -n "$MAKE_REFERENCE" ]; then
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        "${MPI[@]}" dsmcInitialise -parallel > log.dsmcInitialise 2>&1 &&
        "${MPI[@]}" dsmcFoam -parallel > log.dsmcFoam 2>&1)
    rm -rf "${REF:?}"
    collect "$c" "$WORK/ref"
    mkdir -p "$REF"
    cp "$WORK/ref/files.sha256" "$WORK/ref/log.dsmcFoam" "$WORK/ref/log.dsmcInitialise" "$REF/"
    echo "reference written to $REF"
    exit 0
fi

run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        "${MPI[@]}" "$BUILD/vela" dsmcInitialise -parallel -strict > log.dsmcInitialise 2>&1 &&
        "${MPI[@]}" "$BUILD/vela" -solver dsmcFoam -parallel -strict > log.dsmcFoam 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1"/log.*; exit 1; }
}

rm -rf "$WORK/ref"
mkdir -p "$WORK/ref"
cp "$REF/files.sha256" "$REF/log.dsmcFoam" "$REF/log.dsmcInitialise" "$WORK/ref/"

fail=0
run "$c"
collect "$c" "$WORK/out"
echo "== v2412 banner, $NP processors: results at $END against OpenFOAM v2412"
if diff -r "$WORK/ref" "$WORK/out" > "$WORK/diff.log"; then
    echo "  every processor's fields, clouds, uniform files and both logs identical"
else
    echo "  differs from OpenFOAM v2412  FAILED"
    head -n 20 "$WORK/diff.log"
    fail=1
fi

echo "== control: v1912 banner (must fail)"
o="$WORK/v1912"
makeCase "$o" v1912
run "$o"
collect "$o" "$WORK/out1912"
if cmp -s "$WORK/ref/files.sha256" "$WORK/out1912/files.sha256"; then
    echo "  v1912 banner: the results match the v2412 reference  FAILED"; fail=1
else
    echo "  v1912 banner: the results differ from the v2412 reference, as it should"
fi

[ $fail -eq 0 ] && echo "v2412 decomposed dsmcFoam: matches OpenFOAM v2412" ||
    { echo "v2412 decomposed dsmcFoam: FAILED"; exit 1; }
