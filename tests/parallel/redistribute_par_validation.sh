#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the v1912 tutorial mesh/parallel/cavity: its Allrun
# step by step, VelaCFD (vela redistributePar, renumberMesh and the icoFoam
# solver, each under mpirun -parallel) against a real OpenFOAM installation:
#   1. redistributePar -decompose (2 processors)
#   2. renumberMesh -overwrite (CuthillMcKee); 3. icoFoam
#   4. renumberMesh -overwrite -dict system/renumberMeshDict-random
#      (random, writeMaps: cellMap, faceMap, pointMap, cellID, origCellID);
#   5. icoFoam
#   6. controlDict-latestTime; redistributePar -decomposeParDict
#      system/decomposeParDict-5 -cellDist (2 -> 5 processors, written to the
#      next time)
#   7. icoFoam on 5 processors
#   8. redistributePar -reconstruct (5 processors)
# Changed for the gate: decomposition method simple (the tutorial's scotch
# is not in every OpenFOAM build), writePrecision 17, linear solvers to
# 1e-14, the runs shortened (0.1 s, then 0.105 -> 0.205 s).
# Compared after each stage: the processor meshes, addressing and
# renumbered fields file by file (1e-10); the solution fields 1e-8 of each
# field's largest value. VelaCFD's redistributed processor meshes are
# decomposePar's with v1912's cell order (cells as they arrive from the old
# processors), its reconstructed mesh the undecomposed one: there the
# fields are matched by cell and face centre (face values signed by the
# face orientation).
# Must-fail control: nu x1.001 in a VelaCFD copy (the final fields).
#
# Usage: source <OpenFOAM>/etc/bashrc;
#        tests/parallel/redistribute_par_validation.sh <build-dir> [work-dir]
# MPIRUN overrides the launcher (default: mpirun --oversubscribe, plus
# --allow-run-as-root when running as root).
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: $0 <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "no $VELA"; exit 1; }
command -v icoFoam > /dev/null || { echo "OpenFOAM is not sourced"; exit 1; }
TUT=${FOAM_TUTORIALS:-$WM_PROJECT_DIR/tutorials}
[ -d "$TUT/mesh/parallel/cavity" ] || TUT=/usr/share/doc/openfoam-examples/examples
SRC="$TUT/mesh/parallel/cavity"
[ -d "$SRC" ] || { echo "no tutorial mesh/parallel/cavity"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
TREES="$HERE/../utilities/compare_trees.py"
BYPOS="$HERE/compare_by_position.py"
mkdir -p "$WORK"

setup() {  # <dst> [nu factor]
    rm -rf "${1:?}"
    cp -r "$SRC" "$1"
    chmod -R u+w "$1"
    python3 - "$1" "${2:-1}" << 'PY'
import re, sys
c, nuf = sys.argv[1], float(sys.argv[2])
def sub(p, f):
    s = open(c + "/" + p).read()
    s2 = f(s)
    assert s2 != s, p
    open(c + "/" + p, "w").write(s2)
for d, n in (("system/decomposeParDict", "(2 1 1)"), ("system/decomposeParDict-5", "(5 1 1)")):
    sub(d, lambda s: re.sub(r"method\s+\w+;", "method simple;\nsimpleCoeffs { n %s; delta 0.001; }" % n, s))
for d in ("system/controlDict", "system/controlDict-latestTime"):
    sub(d, lambda s: re.sub(r"writePrecision\s+\d+;", "writePrecision 17;", s))
sub("system/controlDict", lambda s: re.sub(r"\nendTime\s+[^;]+;", "\nendTime 0.1;", s))
sub("system/controlDict-latestTime", lambda s: re.sub(r"\nendTime\s+[^;]+;", "\nendTime 0.205;", s))
sub("system/fvSolution", lambda s: re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;",
    re.sub(r"smoother\s+\w+;", "", s.replace("smoothSolver;", "PBiCGStab; preconditioner DILU;"))))
if nuf != 1:
    sub("constant/transportProperties",
        lambda s: re.sub(r"(nu\s+(?:\[[^\]]*\]\s*)?)([0-9.eE+-]+);", lambda m: m.group(1) + repr(float(m.group(2)) * nuf) + ";", s))
PY
    (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; exit 1; }
}

# chain <of|vela> <case>: the Allrun steps, the processor directories kept
# after each (snap_<stage>).
chain() {
    local code=$1 c=$2 tool solver dict5
    run() {  # <np> <stage> <utility|solver> args...
        local np=$1 stage=$2 app=$3
        shift 3
        if [ "$code" = of ]; then
            (cd "$c" && $MPIRUN -np "$np" "$app" "$@" -parallel > "log.$stage" 2>&1)
        elif [ "$app" = icoFoam ]; then
            (cd "$c" && $MPIRUN -np "$np" "$VELA" -parallel > "log.$stage" 2>&1)
        else
            (cd "$c" && $MPIRUN -np "$np" "$VELA" "$app" "$@" -parallel > "log.$stage" 2>&1)
        fi || { echo "$code: $app ($stage) failed in $c"; tail -20 "$c/log.$stage"; return 1; }
        rm -rf "$c/snap_$stage"
        mkdir "$c/snap_$stage"
        cp -r "$c"/processor* "$c/snap_$stage/"
    }
    dict5="-decomposeParDict system/decomposeParDict-5"
    run 2 dec redistributePar -decompose
    run 2 ren1 renumberMesh -overwrite
    run 2 ico1 icoFoam
    run 2 ren2 renumberMesh -overwrite -dict system/renumberMeshDict-random
    run 2 ico2 icoFoam
    cp "$c/system/controlDict-latestTime" "$c/system/controlDict"
    run 5 red5 redistributePar $dict5 -cellDist
    if [ "$code" = of ]; then run 5 ico5 icoFoam $dict5; else run 5 ico5 icoFoam; fi
    run 5 rec redistributePar -reconstruct
}

fail=0
of="$WORK/cavity.of" vela="$WORK/cavity.vela" ctl="$WORK/cavity.control"
setup "$of"
setup "$vela"
setup "$ctl" 1.001
echo "== OpenFOAM"
chain of "$of"
echo "== VelaCFD"
chain vela "$vela"

trees() {  # <stage> [extra skipped paths]: processor trees, uniform/ left out
    local s=$1 out
    shift
    local skip=()
    for d in "$of/snap_$s"/processor*/[0-9]*/uniform; do skip+=("${d#"$of/snap_$s/"}"); done
    for d in "$vela/snap_$s"/processor*/[0-9]*/uniform; do skip+=("${d#"$vela/snap_$s/"}"); done
    if out=$(python3 "$TREES" "$of/snap_$s" "$vela/snap_$s" "${skip[@]}" "$@" 2>&1); then
        echo "  $s: processor directories identical"
    else
        echo "$out" | head -20 | sed 's/^/  /'
        echo "  $s: processor directories differ  FAILED"
        fail=1
    fi
}
fields() {  # <stage> <nProcs> <time> fields...: per processor, matched by position
    local s=$1 n=$2 t=$3 p
    shift 3
    for ((p = 0; p < n; ++p)); do
        echo "  $s processor$p:"
        python3 "$BYPOS" "$vela/snap_$s/processor$p" "$of/snap_$s/processor$p" 1e-8 "$t" "$@" | sed 's/^/  /' || fail=1
    done
}
echo "-- decomposition, renumbering (CuthillMcKee), icoFoam"
trees dec
trees ren1
fields ico1 2 0.1 U p phi
echo "-- random renumbering with writeMaps, icoFoam"
trees ren2 processor0/0.1 processor1/0.1
fields ico2 2 0.1 U p phi
echo "-- redistribution 2 -> 5 processors (-cellDist), icoFoam on 5"
for p in 0 1; do
    python3 "$BYPOS" "$vela/snap_red5/processor$p" "$of/snap_red5/processor$p" 0 0.1 cellDist | sed 's/^/  /' || fail=1
done
fields red5 5 0.105 U p phi
fields ico5 5 0.205 U p phi
echo "-- reconstruction (5 processors)"
for t in 0.1 0.105 0.205; do
    python3 "$BYPOS" "$vela" "$of" 1e-8 "$t" U p phi | sed 's/^/  /' || fail=1
done
echo "-- must-fail control (nu x1.001)"
if chain vela "$ctl" > /dev/null && python3 "$BYPOS" "$ctl" "$of" 1e-8 0.205 U p > /dev/null; then
    echo "  control passed: the comparison does not detect a changed nu  FAILED"
    fail=1
else
    echo "  detected (as required)"
fi
if [ "$fail" = 0 ]; then echo "== PASSED"; else echo "== FAILED"; fi
exit $fail
