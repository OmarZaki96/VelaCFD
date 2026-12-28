#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela checkMesh -parallel -allTopology -allGeometry` on a decomposed
# OpenFOAM v2606 case, collated (-fileHandler collated, processors4/) and
# uncollated (processor<N>/), against the sets v2606 wrote, stored in
# tests/utilities/data/checkMeshParallel2606 (CI has no v2606). The mesh:
# two blocks along x, the right one graded so that its first cells are
# about a hundredth of the left ones, with one interface vertex moved
# (warped faces, concave cells); simple (2 2 1) cuts it at the interface,
# so the low-weight and low-volume-ratio faces are processor faces (their
# cell across is on the other processor), and four processors meet along
# the cut. Every set file must be identical from its FoamFile line on
# (collated: the banner of the decomposedBlockData file aside); the
# reports are processor 0's (an approximated notice says so) and are not
# compared ("graded").
# "cube" (make_check_mesh_parallel2606_cases.py): snappyHexMesh around a
# rotated cube kept as an internal faceZone, on four processors: the
# zone's non-manifold edges are summed over the processors, and the
# nonManifoldPoints sets take OpenFOAM's parallel insertion order.
# "multi": two cells sharing two faces, serial: "multiple inbetween faces"
# in the upper triangular check (log from "Checking topology" on, sets).
# "slit": a hand-decomposed 2x3 block with a wall slit whose points are
# doubled: the slit's edge copies at one position sit on processor faces of
# processors not coupled there (edge faces are summed only over coupled
# copies), and processor 0's two cells meet only through other processors
# (one region: no region sets, no cellToRegion).
# Must-fail control: the graded case with the grading 2000 -> 1000 must FAIL.
# MAKE_REFERENCE=1 with v2606 sourced rewrites the reference.
#
# Usage: tests/utilities/check_mesh_parallel2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "check_mesh_parallel2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: check_mesh_parallel2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/checkMeshParallel2606"
MAKE="$HERE/make_check_mesh_parallel2606_cases.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
command -v mpirun > /dev/null || { echo "mpirun not found"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

makeCase() {  # dir grading
    local c=$1
    rm -rf "$c" "$c.unc"
    mkdir -p "$c/system" "$c/constant"
    cat > "$c/system/controlDict" << END
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2606                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     simpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  6;
END
    cat > "$c/system/fvSchemes" << 'END'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}
END
    cat > "$c/system/fvSolution" << 'END'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
END
    cat > "$c/system/decomposeParDict" << 'END'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 4;
method simple;
coeffs { n (2 2 1); }
END
    cat > "$c/system/blockMeshDict" << END
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices
(
    (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1.08 0 1.05) (1 1 1) (0 1 1)
    (2 0 0) (2 1 0) (2 0 1) (2 1 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (6 4 2) simpleGrading (1 1 1)
    hex (1 8 9 2 5 10 11 6) (6 4 2) simpleGrading ($2 1 1)
);
boundary
(
    walls { type wall; faces ((0 4 7 3) (8 9 11 10) (0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9)); }
    ends { type patch; faces ((0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
END
}

run() {  # case dir: collated and uncollated copies, checked in parallel
    local c=$1
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    cp -r "$c" "$c.unc"
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$c" && "${V[@]}" decomposePar -fileHandler collated > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 4 "${V[@]}" checkMesh -parallel -allTopology -allGeometry \
            -fileHandler collated > log.checkMesh 2>&1 < /dev/null)
    # shellcheck disable=SC2086
    (cd "$c.unc" && "${V[@]}" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 4 "${V[@]}" checkMesh -parallel -allTopology -allGeometry \
            > log.checkMesh 2>&1 < /dev/null)
}
# The set files: collated <c>/processors4/..., uncollated <c>.unc/processor<N>/...
setFiles() {  # case dir
    (cd "$1" && find processors4/constant/polyMesh/sets -type f | sort)
    (cd "$1.unc" && find processor*/constant/polyMesh/sets -type f | sort)
}
body() { python3 -c "import sys; d=open(sys.argv[1],'rb').read(); sys.stdout.buffer.write(d[d.index(b'FoamFile'):])" "$1"; }
fileOf() {  # case dir, relative set file
    case $2 in processors4/*) echo "$1/$2" ;; *) echo "$1.unc/$2" ;; esac
}

runCube() {  # case dir
    # shellcheck disable=SC2086
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1 && "${V[@]}" surfaceFeatureExtract > log.features 2>&1 &&
        "${V[@]}" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 && "${V[@]}" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 4 "${V[@]}" checkMesh -parallel -allTopology > log.checkMesh 2>&1 < /dev/null)
}
runSlit() {  # case dir
    # shellcheck disable=SC2086
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "${V[@]}" checkMesh -parallel -allTopology -allGeometry \
        > log.checkMesh 2>&1 < /dev/null)
}
slitFiles() { (cd "$1" && find processor* constant -path '*/sets/*' -type f -o -name cellToRegion 2> /dev/null | sort); }
runMulti() { (cd "$1" && "${V[@]}" checkMesh -allTopology -allGeometry > log.checkMesh 2>&1); }
cubeFiles() { (cd "$1" && find processor*/constant/polyMesh/sets -type f | sort); }
multiFiles() { (cd "$1" && find constant/polyMesh/sets -type f | sort); }
topologyLog() { sed -n '/^Checking topology/,$p' "$1" | grep -v '^End$\|^ExecutionTime\|^Finalising'; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v checkMesh > /dev/null || { echo "OpenFOAM v2606 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    makeCase "$WORK/case" 2000
    run "$WORK/case" || { echo "OpenFOAM failed (graded)"; exit 1; }
    for f in $(setFiles "$WORK/case"); do
        mkdir -p "$REF/graded/$(dirname "$f")"
        body "$(fileOf "$WORK/case" "$f")" > "$REF/graded/$f"
    done
    rm -rf "$WORK/cube" "$WORK/multi"
    python3 "$MAKE" cube "$WORK/cube"
    runCube "$WORK/cube" || { echo "OpenFOAM failed (cube)"; exit 1; }
    for f in $(cubeFiles "$WORK/cube"); do
        mkdir -p "$REF/cube/$(dirname "$f")"
        body "$WORK/cube/$f" > "$REF/cube/$f"
    done
    python3 "$MAKE" multi "$WORK/multi"
    runMulti "$WORK/multi" || { echo "OpenFOAM failed (multi)"; exit 1; }
    for f in $(multiFiles "$WORK/multi"); do
        mkdir -p "$REF/multi/$(dirname "$f")"
        body "$WORK/multi/$f" > "$REF/multi/$f"
    done
    topologyLog "$WORK/multi/log.checkMesh" > "$REF/multi/log"
    rm -rf "$WORK/slit"
    python3 "$MAKE" slit "$WORK/slit"
    runSlit "$WORK/slit" || { echo "OpenFOAM failed (slit)"; exit 1; }
    for f in $(slitFiles "$WORK/slit"); do
        mkdir -p "$REF/slit/$(dirname "$f")"
        body "$WORK/slit/$f" > "$REF/slit/$f"
    done
    echo "reference written to $REF"
    exit 0
fi

compareFiles() {  # reference dir, listing (one file per line), file-of command, case dir
    local r=0 f ref=$1 list=$2 of=$3 c=$4
    [ "$(cd "$ref" && find . -type f ! -name log | sed 's|^\./||' | sort)" = "$(echo "$list" | sort)" ] ||
        { echo "  set file list differs"; r=1; }
    for f in $(cd "$ref" && find . -type f ! -name log | sed 's|^\./||'); do
        local g
        g=$($of "$c" "$f")
        [ -f "$g" ] && cmp -s "$ref/$f" <(body "$g") || { echo "  $f differs"; r=1; }
    done
    return $r
}
plainOf() { echo "$1/$2"; }
compare() { compareFiles "$REF/graded" "$(setFiles "$1")" fileOf "$1"; }

fail=0
makeCase "$WORK/case" 2000
if run "$WORK/case" && compare "$WORK/case"; then
    echo "PASS checkMesh -parallel (collated and uncollated)"
else
    echo "FAIL checkMesh -parallel"; tail -n 20 "$WORK/case/log.checkMesh" "$WORK/case.unc/log.checkMesh"; fail=1
fi
grep -q 'approximated.*report above is processor 0' "$WORK/case/log.checkMesh" ||
    { echo "FAIL: no approximated notice for the report"; fail=1; }
rm -rf "$WORK/cube" "$WORK/multi"
python3 "$MAKE" cube "$WORK/cube"
if runCube "$WORK/cube" && compareFiles "$REF/cube" "$(cubeFiles "$WORK/cube")" plainOf "$WORK/cube"; then
    echo "PASS cube (non-manifold zone across processors)"
else
    echo "FAIL cube"; tail -n 20 "$WORK/cube"/log.*; fail=1
fi
python3 "$MAKE" multi "$WORK/multi"
if runMulti "$WORK/multi" && compareFiles "$REF/multi" "$(multiFiles "$WORK/multi")" plainOf "$WORK/multi" &&
    cmp -s "$REF/multi/log" <(topologyLog "$WORK/multi/log.checkMesh"); then
    echo "PASS multi (two faces between two cells)"
else
    echo "FAIL multi"; diff "$REF/multi/log" <(topologyLog "$WORK/multi/log.checkMesh") | head -20; fail=1
fi
rm -rf "$WORK/slit"
python3 "$MAKE" slit "$WORK/slit"
if runSlit "$WORK/slit" && compareFiles "$REF/slit" "$(slitFiles "$WORK/slit")" plainOf "$WORK/slit"; then
    echo "PASS slit (coupled edge copies, regions across processors)"
else
    echo "FAIL slit"; tail -n 20 "$WORK/slit/log.checkMesh"; fail=1
fi
makeCase "$WORK/control" 1000
if ! run "$WORK/control"; then
    echo "control: vela failed"; fail=1
elif compare "$WORK/control" > "$WORK/control.log"; then
    echo "must-fail control (grading 2000 -> 1000) PASSED: the comparison cannot see it"; fail=1
else
    echo "must-fail control (grading 2000 -> 1000): FAIL as required"
fi
[ $fail = 0 ] && echo "checkMesh -parallel v2606 validation: PASS" ||
    { echo "checkMesh -parallel v2606 validation: FAIL"; exit 1; }
