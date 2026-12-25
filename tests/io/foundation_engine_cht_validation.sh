#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 multiRegion/CHT/engine2Valve2D: a fluid
# region whose mesh comes from its meshToMesh topology changer
# (constant/meshes/0/fluid, swapped in at the start) and moves with the
# multiValveEngine mover, its valve couples (nonConformalCyclic between
# parts of the fluid) and its couples to the moving solid regions
# (nonConformalMappedWall) stitched again at every move, against stored
# OpenFOAM 13 results.
# The fluid's swap meshes move with constant/fluid/dynamicMeshDict: the
# valve couples are restitched as moving couples, which carry the face
# fields across the new stitch and, with the meshToMesh changer running,
# re-interpolate rho*U onto the couple faces (fvMeshStitcher
# postUnconformVolFields: isothermalFluid keeps a rhoU field when the mesh
# topo-changes). Before this, the valve couples were stitched as static ones
# and the second step's U differed by 7.5e-5 of the flow (OpenFOAM 13's own
# round-off spread: 7.5e-9).
# The case is the tutorial after its Allmesh (OpenFOAM 13), only the first
# swap mesh kept (constant/fluid/meshTimes 0), solvers to 1e-15 with no
# relTol, ascii output; 2 steps of 0.05 CAD. Tolerance 1e-7 (U relative
# to the largest velocity; the fluid p and T to their change from the
# start), 1e-12 for the solid temperatures (relative to their values).
# Must-fail control: 60 -> 66 rpm.
#
# OpenFOAM 14 cases (the same case with a version 14 banner): the solid
# regions follow the fluid's piston and valves with OpenFOAM 14's
# multiValveEnginePistonMotion and multiValveEngineValveMotion (solidBody
# movers that read the fluid region's multiValveEngine). of14 compares as
# above plus the solid points (1e-14 m); of14open shifts both valve timings
# by 150 CAD so that the valves are open (lift 0.11 m, the solid valves
# move 1e-4 m a step) and compares the solids only: the fluid mesh still
# starts with its closed-valve geometry, so the flow there is not the
# tutorial's. Must-fail controls: the piston given a valve's motion (it stays
# put), and in of14open the exhaust valve given the piston's motion.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (from the stored case); MAKE_REFERENCE14=1 with OpenFOAM 14 sourced the
# OpenFOAM 14 ones.
#
# Usage: tests/io/foundation_engine_cht_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_engine_cht_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_engine_cht_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationEngineCht"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ENGINE_CHT_TOL:-1e-7}
TOL_SOLID=${VELA_ENGINE_CHT_SOLID_TOL:-1e-12}
END=0.1
FLUID_NAMES="U p@100000 T@473.15"
SOLIDS="piston liner cylinderHead intakeValve exhaustValve"
unset VELA_V1912_FORMS
# OpenFOAM's natural-order DILU/DIC (Vela's default multicolour one takes
# other iteration counts).
export VELA_NATURAL_DIC=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

setUp() {  # dir [rpm]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/omega           60 \[rpm\];/omega           $2 [rpm];/" "$1/system/controlDict"
        grep -q "omega           $2 \[rpm\];" "$1/system/controlDict" || { echo "setUp: no omega"; exit 1; }
    fi
}

# The OpenFOAM 14 form of the case: dir [open] [piston-function] [exhaust-valve-function]
setUp14() {
    setUp "$1"
    sed -i 's/| Version:  13/| Version:  14/' "$1/system/controlDict"
    grep -q "Version:  14" "$1/system/controlDict" || { echo "setUp14: no banner"; exit 1; }
    if [ "${2:-}" = open ]; then
        sed -i '74s/start   0;/start   -150;/; 110s/start   240; /start   -150;/' "$1/constant/fluid/dynamicMeshDict"
        [ "$(grep -c "start   -150;" "$1/constant/fluid/dynamicMeshDict")" = 2 ] ||
            { echo "setUp14: valve timings not found"; exit 1; }
    fi
    local r fn f
    for r in piston exhaustValve intakeValve; do
        case $r in
            piston) fn=${3:-"multiValveEnginePistonMotion;"} ;;
            exhaustValve) fn=${4:-"multiValveEngineValveMotion; valve ev;"} ;;
            intakeValve) fn="multiValveEngineValveMotion; valve iv;" ;;
        esac
        f="$1/constant/$r/dynamicMeshDict"
        sed -i '/^mover/,$d' "$f"
        printf 'mover\n{\n    type solidBody;\n    cellZone all;\n    fluidRegion fluid;\n    solidBodyMotionFunction %s\n}\n' \
            "$fn" >> "$f"
    done
}
MOVED="piston exhaustValve intakeValve"

if [ "${MAKE_REFERENCE14:-}" = 1 ]; then
    for v in of14 of14open; do
        rm -rf "${DATA:?}/$v"
        setUp14 "$WORK/ref-$v" "$([ $v = of14open ] && echo open)"
        (cd "$WORK/ref-$v" && foamMultiRun > log.foamMultiRun 2>&1) ||
            { tail -n 20 "$WORK/ref-$v/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
        mkdir -p "$DATA/$v/fluid"
        [ $v = of14 ] && for f in U p T; do gzip -9 -n -c "$WORK/ref-$v/$END/fluid/$f" > "$DATA/$v/fluid/$f.gz"; done
        for r in $SOLIDS; do mkdir -p "$DATA/$v/$r" && gzip -9 -n -c "$WORK/ref-$v/$END/$r/T" > "$DATA/$v/$r/T.gz"; done
        for r in $MOVED; do gzip -9 -n -c "$WORK/ref-$v/$END/$r/polyMesh/points" > "$DATA/$v/$r/points.gz"; done
    done
    echo "OpenFOAM 14 references written to $DATA (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}/fluid" "$DATA"/piston "$DATA"/liner "$DATA"/cylinderHead "$DATA"/intakeValve "$DATA"/exhaustValve
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -n 20 "$WORK/ref/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    mkdir -p "$DATA/fluid"
    for f in U p T; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$DATA/fluid/$f.gz"; done
    for r in $SOLIDS; do mkdir -p "$DATA/$r" && gzip -9 -n -c "$WORK/ref/$END/$r/T" > "$DATA/$r/T.gz"; done
    echo "reference written to $DATA (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "$WORK/reference"
mkdir -p "$WORK/reference/fluid"
for f in U p T; do gunzip -c "$DATA/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
for r in $SOLIDS; do mkdir -p "$WORK/reference/$r" && gunzip -c "$DATA/$r/T.gz" > "$WORK/reference/$r/T"; done
for v in of14 of14open; do
    mkdir -p "$WORK/reference/$v/fluid"
    [ $v = of14 ] && for f in U p T; do gunzip -c "$DATA/$v/fluid/$f.gz" > "$WORK/reference/$v/fluid/$f"; done
    for r in $SOLIDS; do mkdir -p "$WORK/reference/$v/$r" && gunzip -c "$DATA/$v/$r/T.gz" > "$WORK/reference/$v/$r/T"; done
    for r in $MOVED; do gunzip -c "$DATA/$v/$r/points.gz" > "$WORK/reference/$v/$r/points"; done
done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
    if grep -q "unsupported \[" "$1/log.vela"; then grep "unsupported \[" "$1/log.vela"; exit 1; fi
}

compare() {  # dir [reference subdirectory] [nofluid]
    local ref="$WORK/reference${2:+/$2}"
    if [ "${3:-}" != nofluid ]; then
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$1/$END/fluid" "$ref/fluid" "$TOL" $FLUID_NAMES || return 1
    fi
    for r in $SOLIDS; do python3 "$FIELDS" "$1/$END/$r" "$ref/$r" "$TOL_SOLID" T || return 1; done
    [ -n "${2:-}" ] || return 0
    for r in $MOVED; do comparePoints "$1/$END/$r/polyMesh/points" "$ref/$r/points" || return 1; done
}

comparePoints() {  # points reference
    python3 - "$1" "$2" <<'EOF'
import re, sys
def read(path):
    text = open(path).read()
    body = text[text.index("(", text.index("}")):]
    return [float(x) for x in re.findall(r"[-+0-9.eE]+", body.split("\n", 1)[1])]
a, b = read(sys.argv[1]), read(sys.argv[2])
d = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) else float("inf")
print(f"  {sys.argv[1]}: max |diff| = {d:.3e} m" + ("" if d <= 1e-14 else "  FAILED"))
sys.exit(0 if d <= 1e-14 else 1)
EOF
}

fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS engine2Valve2D moving valve couples"; else
    echo "FAIL engine2Valve2D moving valve couples"; fail=1; fi
setUp "$WORK/control" 66
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (60 -> 66 rpm)"
fi
for v in of14 of14open; do
    setUp14 "$WORK/$v" "$([ $v = of14open ] && echo open)"
    runVela "$WORK/$v"
    if compare "$WORK/$v" $v "$([ $v = of14open ] && echo nofluid)"; then echo "PASS $v solids follow the engine";
    else echo "FAIL $v solids follow the engine"; fail=1; fi
done
for c in "of14 piston" "of14open exhaustValve"; do
    set -- $c
    if [ "$2" = piston ]; then setUp14 "$WORK/control-$1" "" "multiValveEngineValveMotion; valve ev;"
    else setUp14 "$WORK/control-$1" open "" "multiValveEnginePistonMotion;"; fi
    runVela "$WORK/control-$1"
    if compare "$WORK/control-$1" "$1" nofluid > "$WORK/control-$1/compare.log" 2>&1; then
        cat "$WORK/control-$1/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the $2 motion"; fail=1
    else
        echo "PASS must-fail control ($1, $2 motion swapped)"
    fi
done
[ "$fail" = 0 ] && echo "== foundation engine CHT validation: PASS" ||
    { echo "== foundation engine CHT validation: FAIL"; exit 1; }
