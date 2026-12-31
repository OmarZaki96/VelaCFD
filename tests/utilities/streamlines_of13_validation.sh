#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13 `streamlines` function object run by `vela foamPostProcess`
# against the tracks OpenFOAM 13 wrote for the same cases, stored gzipped
# in tests/utilities/data/streamlinesOF13 (CI installs OpenFOAM v1912,
# whose streamLine is a different function). The cases are the warped 3-D
# hex mesh and 2-D slab of make_post_process_cases.py (symmetryPlane, wall,
# patch and empty patches; tracks end on walls and patches), at two times,
# with the functions of make_streamlines_funcs.py: both directions joined
# at the seeds, a fixed track length with cell values, and backward tracks
# that run out of life.
#
# Every tracks.vtk must be identical (VTK floats), and the log from
# "Create time" on (ExecutionTime lines and the source location of
# OpenFOAM's warnings dropped), with the "Track got stuck" warnings of the
# fixed-length tracks that stall between two cells of opposite flow.
#
# Must-fail control: box3d streamlinesBoth with 8 seeds instead of 7 must
# FAIL against the reference.
#
# Per-processor tracking: box3d on 4 scotch processors, its tracks and log
# equal to the undecomposed-mesh tracking's, without reading the
# undecomposed mesh.
#
# Decomposed run: box3d as a 3-processor incompressibleFluid run
# (make_streamlines_parallel.py, needs mpirun), its start-time tracks
# identical to OpenFOAM 13's decomposed ones; a serial run must differ. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the reference.
#
# Usage: tests/utilities/streamlines_of13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "streamlines_of13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: streamlines_of13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/streamlinesOF13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

CASES="box3d slab2d"
FUNCS="streamlinesBoth streamlinesLength streamlinesBack streamlinesRandom"
rm -rf "$WORK/cases"
python3 "$HERE/make_post_process_cases.py" "$WORK/cases"
python3 "$HERE/make_streamlines_funcs.py" "$WORK/cases/box3d" 0.43
python3 "$HERE/make_streamlines_funcs.py" "$WORK/cases/slab2d" 0.05

outputs() {  # case dir -> postProcessing files, relative
    (cd "$1" && find postProcessing -type f | sort)
}
refPath() {  # case, postProcessing/<path> -> stored file (files/<path>.gz: git ignores postProcessing/)
    echo "$REF/$1/files/${2#postProcessing/}.gz"
}
logBody() {  # log -> from "Create time" on
    sed -n '/^Create time/,$p' | grep -av '^ExecutionTime'
}
logNorm() {  # stored or Vela log body -> without the source location of OpenFOAM's warnings
    grep -av '^    From function \|^    in file '
}

MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
PAR="$WORK/par"
parCase() {  # the decomposed case in $PAR and a serial copy in $WORK/parSerial
    rm -rf "$PAR" "$WORK/parSerial" && cp -r "$WORK/cases/box3d" "$PAR"
    rm -rf "$PAR/postProcessing" "$PAR/1" "$PAR"/log.*
    python3 "$HERE/make_streamlines_parallel.py" "$PAR"
    cp -r "$PAR" "$WORK/parSerial"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamPostProcess >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for c in $CASES; do
        mkdir -p "$REF/$c"
        for fn in $FUNCS; do
            (cd "$WORK/cases/$c" && foamPostProcess -func "$fn" > "log.$fn" 2>&1) ||
                { echo "OpenFOAM failed for $c $fn"; exit 1; }
            logBody < "$WORK/cases/$c/log.$fn" | gzip -9n > "$REF/$c/log.$fn.gz"
        done
        for f in $(outputs "$WORK/cases/$c"); do
            r=$(refPath "$c" "$f")
            mkdir -p "$(dirname "$r")"
            gzip -9n < "$WORK/cases/$c/$f" > "$r"
        done
    done
    parCase
    (cd "$PAR" && decomposePar > log.decomposePar 2>&1 && $MPIRUN -np 3 foamRun -parallel > log.run 2>&1) ||
        { echo "OpenFOAM failed for the decomposed run"; exit 1; }
    mkdir -p "$REF/par"
    gzip -9n < "$PAR/postProcessing/streamlinesPar/0/tracks.vtk" > "$REF/par/tracks.vtk.gz"
    grep -a '^    Seeded \|^    Sampled ' "$PAR/log.run" | gzip -9n > "$REF/par/log.gz"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # reference case, case dir, functions -> 0 when every output matches
    local r=0 f fn
    for f in $( (cd "$REF/$1/files" && find . -name '*.gz' | sed 's|^\./|postProcessing/|; s/\.gz$//'; outputs "$2") | sort -u); do
        local func=${f#postProcessing/}; func=${func%%/*}
        case " $3 " in *" $func "*) ;; *) continue ;; esac
        if [ ! -f "$(refPath "$1" "$f")" ]; then echo "  $f written (OpenFOAM 13 writes none)"; r=1; continue; fi
        if [ ! -f "$2/$f" ]; then echo "  $f missing"; r=1; continue; fi
        if ! cmp -s <(gunzip -c "$(refPath "$1" "$f")") "$2/$f"; then
            echo "  $f differs:"; diff <(gunzip -c "$(refPath "$1" "$f")") "$2/$f" | head -4 || true
            r=1
        fi
    done
    for fn in $3; do
        if ! cmp -s <(gunzip -c "$REF/$1/log.$fn.gz" | logNorm) <(logBody < "$2/log.$fn" | logNorm); then
            echo "  log.$fn differs:"
            diff <(gunzip -c "$REF/$1/log.$fn.gz" | logNorm) <(logBody < "$2/log.$fn" | logNorm) | head -6 || true
            r=1
        fi
    done
    return $r
}

fail=0
for c in $CASES; do
    ok=1
    for fn in $FUNCS; do
        (cd "$WORK/cases/$c" && "$BUILD/vela" foamPostProcess -func "$fn" > "log.$fn" 2>&1) ||
            { echo "FAIL $c: vela foamPostProcess -func $fn failed"; tail -3 "$WORK/cases/$c/log.$fn"; ok=0; }
    done
    if [ $ok = 1 ] && compare "$c" "$WORK/cases/$c" "$FUNCS"; then echo "PASS $c"; else echo "FAIL $c"; fail=1; fi
done

echo "== must-fail control (box3d streamlinesBoth, 8 seeds)"
rm -rf "$WORK/control" && cp -r "$WORK/cases/box3d" "$WORK/control"
rm -rf "$WORK/control/postProcessing"
python3 - "$WORK/control/system/streamlinesBoth" <<'EOF2'
import sys
p = sys.argv[1]
s = open(p).read()
assert "nPoints 7;" in s
open(p, "w").write(s.replace("nPoints 7;", "nPoints 8;", 1))
EOF2
(cd "$WORK/control" && "$BUILD/vela" foamPostProcess -func streamlinesBoth > log.streamlinesBoth 2>&1) ||
    { echo "vela failed for the control"; exit 1; }
if compare box3d "$WORK/control" streamlinesBoth > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the changed seeds"; fail=1
else
    echo "PASS must-fail control"
fi

echo "== decomposed run (box3d, 3 processors in y, seeds from the top processor down)"
# OpenFOAM 13 numbers the tracks by processor and restarts a track's
# sub-cycle at a processor face: its tracks differ from a serial run's.
# The stored tracks are OpenFOAM 13's at the start time of a decomposed
# incompressibleFluid run (mpirun -np 3 foamRun -parallel), with its
# Seeded/Sampled log lines; a serial Vela run must differ (control).
parCase
(cd "$PAR" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -parallel > log.run 2>&1) ||
    { echo "FAIL decomposed run"; tail -3 "$PAR/log.run" 2>/dev/null; fail=1; }
if cmp -s <(gunzip -c "$REF/par/tracks.vtk.gz") "$PAR/postProcessing/streamlinesPar/0/tracks.vtk" &&
    cmp -s <(gunzip -c "$REF/par/log.gz") <(grep -a '^    Seeded \|^    Sampled ' "$PAR/log.run"); then
    echo "PASS decomposed run"
else
    echo "FAIL decomposed run: tracks or log lines differ from OpenFOAM 13's"; fail=1
fi
(cd "$WORK/parSerial" && OMP_NUM_THREADS=1 "$BUILD/vela" > log.run 2>&1) || { echo "vela failed for the serial control"; exit 1; }
if cmp -s <(gunzip -c "$REF/par/tracks.vtk.gz") "$WORK/parSerial/postProcessing/streamlinesPar/0/tracks.vtk"; then
    echo "must-fail control PASSED: the serial tracks equal the decomposed ones"; fail=1
else
    echo "PASS must-fail control (serial tracks)"
fi

echo "== decomposed run tracked per processor (box3d, 4 scotch processors, stuck fixed-length tracks)"
# Each processor tracks on its own cells and the cells around their
# points, laid out as the undecomposed mesh, and hands a particle on to
# the processor of the cell it enters. Its tracks and log (with the
# "Track got stuck" warnings, in the order a single tracking writes them)
# must equal the undecomposed-mesh tracking's (VELA_STREAMLINES_WHOLE_MESH=1)
# byte for byte. The per-processor run has no undecomposed
# constant/polyMesh/faces, so it cannot have read the whole mesh.
P4="$WORK/par4"
rm -rf "$P4"
mkdir -p "$P4"
cp -r "$PAR/0" "$PAR/constant" "$PAR/system" "$P4/"
sed -e 's/object      streamlinesLength;/object      streamlinesPar;/' -e 's/nPoints 5;/nPoints 9;/' \
    -e 's/start   (0.5 0.2 0.43);/start   (0.1 0.1 0.43);/' -e 's/end     (1.5 0.8 0.43);/end     (1.9 0.9 0.43);/' \
    "$WORK/cases/box3d/system/streamlinesLength" > "$P4/system/streamlinesPar"
printf 'FoamFile { format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod scotch;\n' \
    > "$P4/system/decomposeParDict"
logTracks() { grep -av 'ExecutionTime\|^Timing\|VelaCFD notice' "$1"; }
(cd "$P4" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    VELA_STREAMLINES_WHOLE_MESH=1 OMP_NUM_THREADS=1 $MPIRUN -np 4 -x VELA_STREAMLINES_WHOLE_MESH "$BUILD/vela" -parallel \
        > log.whole 2>&1 && mv postProcessing whole &&
    mv constant/polyMesh/faces constant/polyMesh/faces.away &&
    OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel > log.parts 2>&1) ||
    { echo "FAIL per-processor run"; tail -3 "$P4/log.parts" 2>/dev/null; fail=1; }
nStuck=$(grep -c 'Track got stuck' "$P4/log.parts" || true)
if [ "$nStuck" -gt 0 ] && cmp -s "$P4/whole/streamlinesPar/0/tracks.vtk" "$P4/postProcessing/streamlinesPar/0/tracks.vtk" &&
    cmp -s "$P4/whole/streamlinesPar/1/tracks.vtk" "$P4/postProcessing/streamlinesPar/1/tracks.vtk" &&
    cmp -s <(logTracks "$P4/log.whole") <(logTracks "$P4/log.parts"); then
    echo "PASS per-processor tracking ($nStuck stuck warnings)"
else
    echo "FAIL per-processor tracking: tracks or log differ from the undecomposed-mesh tracking"; fail=1
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 streamlines validation: PASS" || { echo "== OpenFOAM 13 streamlines validation: FAIL"; exit 1; }
