#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 14's createNonConformalCouples -parallel and createZones
# -parallel on decomposed meshes, against the files and logs OpenFOAM 14
# wrote (stored gzipped in tests/utilities/data/foundation14ParallelMesh;
# CI has no OpenFOAM 14):
#  - createNonConformalCouples -parallel on the curved (two-patch form) and
#    dict (two couples from createNonConformalCouplesDict) cases of
#    make_create_non_conformal_couples13_cases.py, given OpenFOAM 14's
#    banner and decomposed on 4 processors before the couples are made:
#    each processor's boundary (its patches, the couples' sides and error
#    patches, its processor patches, then its nonConformalProcessorCyclic
#    patches), polyFaces and mesh files, and the log.
#  - createZones -parallel on a decomposed box (a box cell zone, a sphere's
#    faces as a face zone, a cylinder's points as a point zone): each
#    processor's zone files and the log.
#  - reconstructPar of processor meshes that OpenFOAM 14's refineMesh
#    -parallel (hexRef8, a box zone) left without the complete mesh and its
#    addressing (stored as levels.input.tar.gz, refinementHistory removed):
#    the rebuilt mesh with its cellLevel, pointLevel and level0Edge, the
#    decomposition, and the log.
#  - decomposePar and renumberMesh -parallel of a mesh with cell, face and
#    point sets (OpenFOAM 14's topoSet output, stored as sets.input.tar.gz):
#    the processor sets (labelHashSets in table order) and meshes, and both
#    logs; Vela's own topoSet must write the same sets and log.
# From their FoamFile line on, the files must be identical, and so must the
# logs from "Create time" on (the intersection's cpu time cut, and the
# openness statistics, which OpenFOAM 14 sums differently in parallel).
# Must-fail control: the curved case with the right side shifted 0.15
# instead of 0.1 must FAIL. MAKE_REFERENCE=1 with OpenFOAM 14 sourced
# rewrites the reference.
#
# Usage: tests/utilities/foundation14_parallel_mesh_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation14_parallel_mesh_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation14_parallel_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundation14ParallelMesh"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  14
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/'

header() {  # object
    printf '%s\nFoamFile\n{\n    format      ascii;\n    class       dictionary;\n    location    "system";\n    object      %s;\n}\n\n' "$BANNER" "$1"
}

nccCase() {  # case dir: the 13 maker's case made OpenFOAM 14's, on 4 processors
    local c=$1 f
    f=$(cat "$c/system/controlDict")
    { printf '%s\n' "$BANNER"; printf '%s\n' "$f"; } > "$c/system/controlDict"
    { header decomposeParDict
      printf 'numberOfSubdomains 4;\n\ndecomposer      hierarchical;\n\nhierarchicalCoeffs\n{\n    n               (2 2 1);\n    order           xyz;\n}\n'
    } > "$c/system/decomposeParDict"
    rm -rf "$c/0"
}

zonesCase() {  # case dir
    local c=$1
    mkdir -p "$c/system" "$c/constant"
    { header controlDict
      printf 'application     foamRun;\nsolver          incompressibleFluid;\nstartFrom       startTime;\nstartTime       0;\nstopAt          endTime;\nendTime         1;\ndeltaT          1;\nwriteControl    timeStep;\nwriteInterval   1;\nwriteFormat     ascii;\nwritePrecision  6;\n'
    } > "$c/system/controlDict"
    { header blockMeshDict
      printf 'vertices\n(\n    (0 0 0) (1 0 0) (1 1 0) (0 1 0)\n    (0 0 0.5) (1 0 0.5) (1 1 0.5) (0 1 0.5)\n);\n\nblocks\n(\n    hex (0 1 2 3 4 5 6 7) (12 10 6) simpleGrading (1 1 1)\n);\n\nboundary\n(\n    walls\n    {\n        type wall;\n        faces\n        (\n            (0 3 2 1) (4 5 6 7) (0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)\n        );\n    }\n);\n'
    } > "$c/system/blockMeshDict"
    { header decomposeParDict
      printf 'numberOfSubdomains 3;\n\ndecomposer      hierarchical;\n\nhierarchicalCoeffs\n{\n    n               (3 1 1);\n    order           xyz;\n}\n'
    } > "$c/system/decomposeParDict"
    { header createZonesDict
      printf 'box\n{\n    type        box;\n    zoneType    cell;\n    box         (0.2 0.1 0) (0.75 0.6 0.3);\n}\n\nball\n{\n    type        sphere;\n    zoneType    face;\n    centre      (0.5 0.5 0.25);\n    radius      0.3;\n}\n\nrod\n{\n    type        cylinder;\n    zoneType    point;\n    point1      (0.1 0.5 0);\n    point2      (0.9 0.5 0.5);\n    radius      0.2;\n}\n'
    } > "$c/system/createZonesDict"
}

run() {  # case dir, out dir, kind (ncc|zones)
    local c=$1 o=$2 k=$3 args=() n
    [ "$k" = levels ] && { runLevels "$c" "$o"; return; }
    [ "$k" = sets ] && { runSets "$c" "$o"; return; }
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1 < /dev/null)
    (cd "$c" && "${V[@]}" decomposePar > log.decomposePar 2>&1 < /dev/null)
    n=$(ls -d "$c"/processor* | wc -l)
    if [ "$k" = ncc ]; then
        while IFS= read -r -d '' a; do args+=("$a"); done < "$c/args"
        (cd "$c" && $MPIRUN -np "$n" "${V[@]}" createNonConformalCouples -parallel "${args[@]}" > log.run 2>&1 < /dev/null)
    else
        (cd "$c" && $MPIRUN -np "$n" "${V[@]}" createZones -parallel > log.run 2>&1 < /dev/null)
    fi
    python3 "$HERE/case_bundle.py" "$c" "$o/files" $(cd "$c" && ls -d processor*)
    # (Vela's own notices, on stderr, are not OpenFOAM's log. The
    # intersection's openness/error/depth/angle and the stitcher's cell
    # openness and volume fraction lines are left out: OpenFOAM 14 sums
    # them per processor in parallel, and its values differ from its own
    # serial run's, which Vela's equal; the couplings and coverage stay.)
    sed -n '/^Create time/,$p' "$c/log.run" | grep -v '^--> VelaCFD notice' |
        grep -v -e 'openness/error/depth/angle = ' -e 'Cell min/average/max ' |
        sed 's/ couplings calculated in .*/ couplings calculated/' > "$o/log"
}

make() {  # out dir, curved shift
    rm -rf "$1"
    python3 "$HERE/make_create_non_conformal_couples13_cases.py" "$1/ncc" "$2"
    mv "$1/ncc/curved" "$1/curved"
    mv "$1/ncc/dict" "$1/dict"
    rm -rf "$1/ncc"
    nccCase "$1/curved"
    nccCase "$1/dict"
    zonesCase "$1/zones"
    levelsCase "$1/levels"
    setsCase "$1/sets"
}

levelsCase() {  # case dir: a box for hexRef8 refinement on 2 processors
    local c=$1
    mkdir -p "$c/system" "$c/constant"
    { header controlDict
      printf 'application     foamRun;\nsolver          incompressibleFluid;\nstartFrom       startTime;\nstartTime       0;\nstopAt          endTime;\nendTime         1;\ndeltaT          1;\nwriteControl    timeStep;\nwriteInterval   1;\nwriteFormat     ascii;\nwritePrecision  6;\n'
    } > "$c/system/controlDict"
    { header blockMeshDict
      printf 'vertices\n(\n    (0 0 0) (1 0 0) (1 1 0) (0 1 0)\n    (0 0 0.25) (1 0 0.25) (1 1 0.25) (0 1 0.25)\n);\n\nblocks\n(\n    hex (0 1 2 3 4 5 6 7) (8 8 2) simpleGrading (1 1 1)\n);\n\nboundary\n(\n    walls\n    {\n        type wall;\n        faces\n        (\n            (0 3 2 1) (4 5 6 7) (0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)\n        );\n    }\n);\n'
    } > "$c/system/blockMeshDict"
    { header decomposeParDict
      printf 'numberOfSubdomains 2;\n\ndecomposer      simple;\n\nsimpleCoeffs\n{\n    n               (2 1 1);\n}\n'
    } > "$c/system/decomposeParDict"
    { header refineMeshDict
      printf 'hexRef8 yes;\n\nzones\n{\n    a\n    {\n        type    box;\n        box     (0.3 0.2 -1) (0.7 0.6 1);\n    }\n}\n'
    } > "$c/system/refineMeshDict"
}

runLevels() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && decomposePar -noFields > log.decomposePar 2>&1 &&
            rm -rf constant/polyMesh &&
            $MPIRUN -np 2 refineMesh -parallel -overwrite > log.refineMesh 2>&1 &&
            rm -f processor*/constant/polyMesh/refinementHistory &&
            tar czf "$REF/levels.input.tar.gz" --owner=0 --group=0 --mtime=@0 --sort=name processor0 processor1)
    else
        (cd "$c" && tar xzf "$REF/levels.input.tar.gz")
    fi
    (cd "$c" && "${V[@]}" reconstructPar > log.run 2>&1 < /dev/null)
    python3 "$HERE/case_bundle.py" "$c" "$o/files" constant/polyMesh
    sed -n '/^Create time/,$p' "$c/log.run" | grep -v '^--> VelaCFD notice' > "$o/log"
}

setsCase() {  # case dir: the levels box, finer, with a topoSetDict
    levelsCase "$1"
    sed -i 's/(8 8 2)/(14 12 3)/' "$1/system/blockMeshDict"
    rm -f "$1/system/refineMeshDict"
    { header topoSetDict
      printf 'actions\n(\n    { name c1; type cellSet; action new; source boxToCell; box (0.2 0.1 -1) (0.65 0.7 1); }\n    { name f1; type faceSet; action new; source cellToFace; set c1; option all; }\n    { name p1; type pointSet; action new; source cellToPoint; set c1; option all; }\n    { name c2; type cellSet; action new; source boxToCell; box (0.9 0.9 -1) (1 1 1); }\n);\n'
    } > "$1/system/topoSetDict"
}

runSets() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1 < /dev/null)
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        (cd "$c" && topoSet > log.topoSet 2>&1 &&
            tar czf "$REF/sets.input.tar.gz" --owner=0 --group=0 --mtime=@0 --sort=name constant/polyMesh/sets)
    else
        # Vela's own topoSet makes the same sets (labelHashSet order) and log
        rm -rf "$c.ts" && cp -r "$c" "$c.ts"
        (cd "$c.ts" && "${V[@]}" topoSet > log.topoSet 2>&1 < /dev/null)
        (cd "$c" && tar xzf "$REF/sets.input.tar.gz")
        local same=1 f
        for f in "$c"/constant/polyMesh/sets/*; do  # (from FoamFile on: banners differ)
            cmp -s <(sed -n '/^FoamFile/,$p' "$f") \
                   <(sed -n '/^FoamFile/,$p' "$c.ts/constant/polyMesh/sets/${f##*/}" 2>/dev/null) || same=0
        done
        if [ "$same" = 1 ]; then
            echo "topoSet sets identical" > "$o/topoSet"
        else
            echo "topoSet sets differ" > "$o/topoSet"
        fi
    fi
    local tsLog="$c.ts/log.topoSet"
    if [ "${MAKE_REFERENCE:-}" = 1 ]; then
        echo "topoSet sets identical" > "$o/topoSet"
        tsLog="$c/log.topoSet"
    fi
    sed -n '/^Create time/,$p' "$tsLog" >> "$o/topoSet"
    (cd "$c" && "${V[@]}" decomposePar -noFields > log.decomposePar 2>&1 < /dev/null)
    (cd "$c" && $MPIRUN -np 2 "${V[@]}" renumberMesh -parallel -noFields -overwrite > log.run 2>&1 < /dev/null)
    python3 "$HERE/case_bundle.py" "$c" "$o/files" processor0 processor1
    { sed -n '/^Create time/,$p' "$c/log.decomposePar" | grep -v '^Finished decomposition in '
      sed -n '/^Create time/,$p' "$c/log.run"
      cat "$o/topoSet"; } | grep -v '^--> VelaCFD notice' > "$o/log"
}

CASES="curved:ncc dict:ncc zones:zones levels:levels sets:sets"
make "$WORK/cases" 0.1

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createNonConformalCouples >/dev/null || { echo "OpenFOAM 14 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for ck in $CASES; do
        run "$WORK/cases/${ck%%:*}" "$WORK/out/${ck%%:*}" "${ck##*:}"
        gzip -9n -c "$WORK/out/${ck%%:*}/files" > "$REF/${ck%%:*}.files.gz"
        gzip -9n -c "$WORK/out/${ck%%:*}/log" > "$REF/${ck%%:*}.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir, case -> 0 when files and log match
    local r=0 s
    for s in files log; do
        if cmp -s <(gunzip -c "$REF/$2.$s.gz") "$1/$s"; then
            echo "  $2 $s identical"
        else
            echo "  $2 $s differs from OpenFOAM 14's"; r=1
            [ "$s" = log ] && diff <(gunzip -c "$REF/$2.$s.gz") "$1/$s" | head -20
        fi
    done
    return $r
}

fail=0
for ck in $CASES; do
    k=${ck%%:*}
    run "$WORK/cases/$k" "$WORK/out/$k" "${ck##*:}" || { echo "vela failed on $k"; tail -n 5 "$WORK/cases/$k"/log.*; exit 1; }
    if compare "$WORK/out/$k" "$k"; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

echo "== must-fail control (curved case, right side shifted 0.15)"
make "$WORK/control" 0.15
run "$WORK/control/curved" "$WORK/out-control" ncc > /dev/null 2>&1 || true
if compare "$WORK/out-control" curved > "$WORK/control.log"; then
    echo "FAIL: the shifted case matched OpenFOAM 14's reference"; fail=1
else
    echo "PASS control (differs, as it must)"
fi
exit $fail
