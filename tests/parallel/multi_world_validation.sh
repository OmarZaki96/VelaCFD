#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of multi-world runs (OpenFOAM v2412's -world option and
# its mappedMixedField condition with sampleWorld): several laplacianFoam
# cases started together by `mpirun -app`, one process per world, coupled
# through patches whose faces do not match (face-area-weighted AMI).
# OpenFOAM v1912, which CI installs, has neither, so the results are compared
# with what OpenFOAM v2412 computed for the same cases, stored in
# tests/parallel/data/multiWorld/<case>/<world> (17 digits).
#
# Cases (2-D, Euler time steps of 1 s, nNonOrthogonalCorrectors 2, so three
# exchanges per step):
#   pair  left (0..0.5 x 0..1, 3 x 3 cells, T = 1 at x = 0) and right
#         (0.5..1 x 0..1, 2 x 2 cells, T = 0 at x = 1) coupled at x = 0.5;
#         DT 0.004, 5 steps
#   trio  slab1 (0..0.05 x 0..0.1, 2 x 2, T = 1 at x = 0), slab2
#         (0.05..0.1 x 0..0.1, 3 x 3, T = 0 at x = 0.1) and top
#         (0..0.1 x 0.1..0.12, 10 x 2, T = 0.5 on its top), each slab
#         coupled to the other and to its half of the top's bottom;
#         DT 1e-4, 20 steps
#   pairdb, triodb  the same with sampleDatabase true on every coupling and
#         the syncObjects function object in each world (v2412's loose
#         coupling through the database: each side sees the neighbour's
#         values of the previous time step, its own before the first
#         exchange)
# T, gradTx, gradTy (trio) and flux must agree within 1e-8 of their largest
# reference value; they agree to ~1e-15.
# Must-fail controls: pair with the right world's DT changed by 1%, trio
# with the top's lid temperature 0.505 instead of 0.5 (seen by the slabs
# only through the couplings), and pairdb without its syncObjects function
# objects (no exchange: each side keeps its own values), must FAIL against
# the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
# MPIRUN overrides the launcher (default: mpirun --oversubscribe, plus
# --allow-run-as-root when running as root).
#
# Usage: tests/parallel/multi_world_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "multi_world_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: multi_world_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/multiWorld"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MW_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# One host thread per process (the worlds wait for each other).
export OMP_NUM_THREADS=1

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# The mappedMixedField entry of a coupled patch: world, patch (DB=1: through
# the database).
mapped() {
    printf '{ type mappedMixedField; sampleMode nearestPatchFaceAMI; sampleWorld %s; sampleRegion region0; ' "$1"
    if [ "${DB:-}" = 1 ]; then printf 'sampleDatabase true; '; fi
    printf 'samplePatch %s; offset (0 0 0); value uniform 0.5; ' "$2"
    printf 'refValue uniform 0.5; refGradient uniform 0; valueFraction uniform 1; }'
}

# makeWorld dir DT endTime: the controls of one world (mesh and T written by
# the caller).
makeWorld() {
    local c=$1 dt=$2 tEnd=$3
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary controlDict
      cat <<EOF
application laplacianFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $tEnd; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 6;
EOF
      if [ "${DB:-}" = 1 ]; then
          echo "functions { syncObjects { type syncObjects; libs (utilityFunctionObjects); } }"
      fi
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default none; laplacian(DT,T) Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers { T { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 1000; } }
SIMPLE { nNonOrthogonalCorrectors 2; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties
      echo "DT $dt;"
    } > "$c/constant/transportProperties"
}

# blockMesh of one rectangle x0..x1 x y0..y1 (thickness z), nx x ny cells;
# patches xlo xhi ylo yhi named by the arguments.
boxMesh() {
    local c=$1 x0=$2 x1=$3 y0=$4 y1=$5 z=$6 nx=$7 ny=$8 xlo=$9 xhi=${10} ylo=${11} yhi=${12}
    { header dictionary blockMeshDict
      cat <<EOF
vertices (($x0 $y0 0) ($x1 $y0 0) ($x1 $y1 0) ($x0 $y1 0) ($x0 $y0 $z) ($x1 $y0 $z) ($x1 $y1 $z) ($x0 $y1 $z));
blocks (hex (0 1 2 3 4 5 6 7) ($nx $ny 1) simpleGrading (1 1 1));
boundary
(
    $xlo { type wall; faces ((0 4 7 3)); }
    $xhi { type wall; faces ((2 6 5 1)); }
    $ylo { type wall; faces ((1 5 4 0)); }
    $yhi { type wall; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
}

# writeT dir "patch entry" ...: T with internal value 0.5.
writeT() {
    local c=$1
    shift
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 0.5;"
      echo "boundaryField {"
      for e in "$@"; do echo "    $e"; done
      echo "    frontAndBack { type empty; }"
      echo "}"
    } > "$c/0/T"
}

meshWorld() {
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
}

makePair() {
    local d=$1
    makeWorld "$d/left" 0.004 5
    boxMesh "$d/left" 0 0.5 0 1 0.1 3 3 hot coupled bottom top
    writeT "$d/left" "hot { type fixedValue; value uniform 1; }" "coupled $(mapped right coupled)" \
        "bottom { type zeroGradient; }" "top { type zeroGradient; }"
    makeWorld "$d/right" 0.004 5
    boxMesh "$d/right" 0.5 1 0 1 0.1 2 2 coupled cold bottom top
    writeT "$d/right" "cold { type fixedValue; value uniform 0; }" "coupled $(mapped left coupled)" \
        "bottom { type zeroGradient; }" "top { type zeroGradient; }"
    meshWorld "$d/left"
    meshWorld "$d/right"
}

makeTrio() {
    local d=$1
    makeWorld "$d/slab1" 1e-4 20
    boxMesh "$d/slab1" 0 0.05 0 0.1 0.01 2 2 hot s1_to_2 bottom s1_to_top
    writeT "$d/slab1" "hot { type fixedValue; value uniform 1; }" "s1_to_2 $(mapped slab2 s2_to_1)" \
        "bottom { type zeroGradient; }" "s1_to_top $(mapped top top_to_1)"
    makeWorld "$d/slab2" 1e-4 20
    boxMesh "$d/slab2" 0.05 0.1 0 0.1 0.01 3 3 s2_to_1 cold bottom s2_to_top
    writeT "$d/slab2" "cold { type fixedValue; value uniform 0; }" "s2_to_1 $(mapped slab1 s1_to_2)" \
        "bottom { type zeroGradient; }" "s2_to_top $(mapped top top_to_2)"
    # The top: two blocks sharing the face at x = 0.05, one coupling patch
    # under each.
    makeWorld "$d/top" 1e-4 20
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0.1 0) (0.05 0.1 0) (0.1 0.1 0) (0.1 0.12 0) (0.05 0.12 0) (0 0.12 0)
    (0 0.1 0.01) (0.05 0.1 0.01) (0.1 0.1 0.01) (0.1 0.12 0.01) (0.05 0.12 0.01) (0 0.12 0.01)
);
blocks
(
    hex (0 1 4 5 6 7 10 11) (5 2 1) simpleGrading (1 1 1)
    hex (1 2 3 4 7 8 9 10) (5 2 1) simpleGrading (1 1 1)
);
boundary
(
    top_to_1 { type wall; faces ((1 7 6 0)); }
    top_to_2 { type wall; faces ((2 8 7 1)); }
    sides { type wall; faces ((0 6 11 5) (3 9 8 2)); }
    lid { type wall; faces ((5 11 10 4) (4 10 9 3)); }
    frontAndBack { type empty; faces ((0 5 4 1) (1 4 3 2) (6 7 10 11) (7 8 9 10)); }
);
EOF
    } > "$d/top/system/blockMeshDict"
    writeT "$d/top" "top_to_1 $(mapped slab1 s1_to_top)" "top_to_2 $(mapped slab2 s2_to_top)" \
        "sides { type zeroGradient; }" "lid { type fixedValue; value uniform 0.5; }"
    meshWorld "$d/slab1"
    meshWorld "$d/slab2"
    meshWorld "$d/top"
}

worldsOf() { case $1 in pair*) echo "left right" ;; *) echo "slab1 slab2 top" ;; esac; }
endOf() { case $1 in pair*) echo 5 ;; *) echo 20 ;; esac; }
# The pair is uniform in y (gradTy is round-off): its y gradient is left out.
fieldsOf() { case $1 in pair*) echo "T gradTx flux" ;; *) echo "T gradTx gradTy flux" ;; esac; }
CASES="pair trio pairdb triodb"

# run case-dir app...: every world of the case at once (mpirun -app).
runWorlds() {
    local d=$1 name=$2
    shift 2
    : > "$d/app.schema"
    for w in $(worldsOf "$name"); do
        echo "-np 1 $* -case $d/$w -world $w" >> "$d/app.schema"
    done
    # shellcheck disable=SC2086
    timeout 600 $MPIRUN -app "$d/app.schema" > "$d/log.run" 2>&1 ||
        { echo "$d: the multi-world run failed"; tail -30 "$d/log.run"; return 1; }
}

for name in $CASES; do
    rm -rf "${WORK:?}/$name"
    mkdir -p "$WORK/$name"
    db=""
    case $name in *db) db=1 ;; esac
    case $name in
        pair*) DB=$db makePair "$WORK/$name" ;;
        *) DB=$db makeTrio "$WORK/$name" ;;
    esac
done

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v laplacianFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    rm -rf "${REF:?}"
    for name in $CASES; do
        of="$WORK/${name}_v2412"
        rm -rf "${of:?}"
        cp -r "$WORK/$name" "$of"
        runWorlds "$of" "$name" "$(command -v laplacianFoam)"
        for w in $(worldsOf "$name"); do
            mkdir -p "$REF/$name/$w"
            for f in $(fieldsOf "$name"); do cp "$of/$w/$(endOf "$name")/$f" "$REF/$name/$w/"; done
        done
    done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
compareCase() {  # label case-dir name
    local label=$1 d=$2 name=$3 ok=0
    echo "-- $label"
    for w in $(worldsOf "$name"); do
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$d/$w/$(endOf "$name")" "$REF/$name/$w" "$TOL" $(fieldsOf "$name") || ok=1
    done
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}

for name in $CASES; do
    runWorlds "$WORK/$name" "$name" "$BUILD/vela" -strict || { fail=1; continue; }
    grep -q "World  : $(worldsOf "$name" | cut -d' ' -f1)" "$WORK/$name/log.run" ||
        { echo "$name: no world banner in the log"; fail=1; }
    compareCase "$name" "$WORK/$name" "$name" || fail=1
done

# must-fail controls: name file sed-expression label [second file, same edit]
control() {
    local name=$1 file=$2 expr=$3 label=$4 file2=${5:-}
    local ctl=$WORK/${name}_control
    rm -rf "${ctl:?}"
    cp -r "$WORK/$name" "$ctl"
    for w in $(worldsOf "$name"); do rm -rf "${ctl:?}/$w"/[1-9]*; done
    cp "$ctl/$file" "$ctl/$file.orig"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$ctl/$file.orig"; then
        echo "must-fail control ($label): the perturbation did not apply"; fail=1; return
    fi
    rm -f "$ctl/$file.orig"
    if [ -n "$file2" ]; then sed -i "$expr" "$ctl/$file2"; fi
    runWorlds "$ctl" "$name" "$BUILD/vela" || { fail=1; return; }
    if compareCase "control ($label)" "$ctl" "$name" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($label) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($label): FAIL as required"
    fi
}
control pair right/constant/transportProperties 's/^DT 0.004;/DT 0.00404;/' "right DT x 1.01"
control trio top/0/T 's/lid { type fixedValue; value uniform 0.5; }/lid { type fixedValue; value uniform 0.505; }/' \
    "top lid T 0.5 -> 0.505"
control pairdb left/system/controlDict '/syncObjects/d' "pairdb without syncObjects" right/system/controlDict

[ $fail = 0 ] && echo "multi-world (v2412 mappedMixedField) validation: PASS" ||
    { echo "multi-world (v2412 mappedMixedField) validation: FAIL"; exit 1; }
