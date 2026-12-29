#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's dynamicRefineFvMesh with a `solvers`
# motion list in a decomposed interFoam run, and of what the run writes and
# the reconstruction utilities make of it (the v2412 oscillatingBox
# tutorial's Allrun: decomposePar, interFoam -parallel, reconstructParMesh,
# reconstructPar).
#
# The case is v2412_refine_motion_validation.sh's (a 1 m box of 10^3 cells,
# water up to y = 0.2, refined twice around the interface, moved whole by a
# solidBody oscillatingLinearMotion, 6 steps, converged solvers) with two
# alpha sub-cycles, a write every 3 steps and 4 processors (simple 2 2 1:
# the upper two hold no interface and are not refined). Each processor
# refines the cells the whole mesh selects, maps points0 (the bounding
# boxes are those of the whole mesh), then moves. Compared with what
# OpenFOAM v2412 computed, stored in tests/multiphase/data/
# v2412RefineMotionParallel:
#   - per processor at the end, cells matched by centre and points by
#     position (Vela numbers a refined processor mesh's faces and points
#     differently): points0 to 1e-12 and U, p_rgh, alpha.water and
#     alpha.water_0 (the step's starting alpha, which v2412 writes once alpha
#     has sub-cycled) to TOL 1e-9;
#   - the hexRef8 files of every processor at the end (cellLevel,
#     pointLevel, level0Edge and refinementHistory, the processor's clone of
#     the history, compacted) exactly;
#   - the files of every write time: v2412 writes the whole mesh, empty zone
#     files and the hexRef8 data at every write after a topology change, on
#     every processor;
#   - reconstructParMesh then reconstructPar: the reconstructPar log from
#     "Reconstructing fields" on (the fields of the changed meshes, the
#     hexRef8 data read twice per processor) and the reconstructed hexRef8
#     files exactly.
# Control (must FAIL): the same case with a v1912 banner (refined, not
# moved, no alpha.water_0) against the reference tables.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored
# references (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case
# CI runs).
#
# Usage: tests/multiphase/v2412_refine_motion_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_refine_motion_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_refine_motion_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412RefineMotionParallel"
TABLES="$HERE/refine_parallel_tables.py"
TOL=1e-9
CMP="U p_rgh alpha.water alpha.water_0"
STEPS=6
NP=4
HEX="cellLevel pointLevel level0Edge refinementHistory"
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
if [ -n "$MAKE_REFERENCE" ]; then DECOMPOSE=decomposePar; else DECOMPOSE="$BUILD/vela decomposePar"; fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

# makeCase <dir> <release>: the damBreak tutorial's constant and system files
# with a 3-D box mesh, its own initial fields, the banner, the run length,
# ascii output, converged solvers, two alpha sub-cycles, the refining,
# moving mesh and 4 processors; meshed with the OpenFOAM utilities and
# decomposed (VelaCFD's decomposePar for the VelaCFD runs).
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c/0"
    python3 - "$c" "$2" "$STEPS" <<'PY'
import os, re, sys
c, release, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, count=1, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
def control(s):
    s = re.sub(r"Version:  v[0-9]+", "Version:  " + release, s, count=1)
    for k, v in (("deltaT", "1e-05"), ("endTime", "%g" % (1e-5 * steps)), ("writeControl", "timeStep"),
                 ("writeInterval", str(steps // 2)), ("adjustTimeStep", "no"), ("writeFormat", "ascii"),
                 ("writePrecision", "15"), ("writeCompression", "off")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    # The MULES predictor's one symGaussSeidel sweep would leave the alpha
    # solve to the smoother's cell order (VelaCFD's is multicolour): converge it.
    t = re.sub(r"(MULESCorr\s+yes;)", r"\g<1>\n        minIter         10;", t)
    # Two alpha sub-cycles: v2412 then writes alpha.water_0.
    t = re.sub(r"(nAlphaSubCycles\s+)[^;]+;", r"\g<1>2;", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
head = lambda cls, obj: ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
                         "    object      %s;\n}\n\n" % (cls, obj))
open(c + "/system/blockMeshDict", "w").write(head("dictionary", "blockMeshDict") + """\
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 1 1));
boundary
(
    atmosphere { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }
);
""")
open(c + "/system/decomposeParDict", "w").write(head("dictionary", "decomposeParDict") +
                                                "numberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n")
open(c + "/system/setFieldsDict", "w").write(head("dictionary", "setFieldsDict") + """\
defaultFieldValues (volScalarFieldValue alpha.water 0);
regions (boxToCell { box (0 0 0) (1 0.2 1); fieldValues (volScalarFieldValue alpha.water 1); });
""")
os.makedirs(c + "/0")
open(c + "/0/U", "w").write(head("volVectorField", "U") + """\
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }
    walls { type movingWallVelocity; value uniform (0 0 0); }
}
""")
open(c + "/0/p_rgh", "w").write(head("volScalarField", "p_rgh") + """\
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    atmosphere { type totalPressure; p0 uniform 0; }
    walls { type fixedFluxPressure; value uniform 0; }
}
""")
open(c + "/0/alpha.water", "w").write(head("volScalarField", "alpha.water") + """\
dimensions      [0 0 0 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }
    walls { type zeroGradient; }
}
""")
open(c + "/constant/dynamicMeshDict", "w").write(head("dictionary", "dynamicMeshDict") + """\
dynamicFvMesh   dynamicRefineFvMesh;
solvers
{
    box
    {
        motionSolver            solidBody;
        solidBodyMotionFunction oscillatingLinearMotion;
        amplitude               (0.1 0.02 0);
        omega                   6.283185307179586;
    }
}
refineInterval  1;
field           alpha.water;
lowerRefineLevel 0.001;
upperRefineLevel 0.999;
unrefineLevel   10;
nBufferLayers   1;
maxRefinement   2;
maxCells        200000;
dumpLevel       false;
correctFluxes   ((phi none) (nHatf none) (rhoPhi none) (alphaPhi0.water none) (ghf none) (alphaPhiUn none));
""")
PY
    grep -q "Version:  $2 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 && $DECOMPOSE > log.decomposePar 2>&1) ||
        { echo "meshing failed in $c"; exit 1; }
}


endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

# body <file>: a file after its header (the line of stars).
body() { awk 'f; /^\/\/ \* \* \*/ {f = 1}' "$1"; }

# listing <case>: every processor's write times and their files.
listing() {
    (cd "$1" && for d in processor*/[0-9]* processor*/[0-9]*/polyMesh; do
        [ -d "$d" ] || continue
        case "$d" in processor*/0 | processor*/0/*) continue ;; esac
        echo "$d: $(ls "$d" | tr '\n' ' ')"
    done)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/box.of"
    makeCase "$c" v2412
    (cd "$c" && $MPIRUN -np $NP interFoam -parallel > log.interFoam 2>&1) || { echo "interFoam failed in $c"; exit 1; }
    mkdir -p "$REF"
    listing "$c" > "$REF/files"
    (cd "$c" && reconstructParMesh > log.reconstructParMesh 2>&1 && reconstructPar > log.reconstructPar 2>&1) ||
        { echo "reconstruction failed in $c"; exit 1; }
    t=$(endTime "$c/processor0")
    for p in $(seq 0 $((NP - 1))); do
        python3 "$TABLES" dump "$c/processor$p" "$t" "$REF/processor$p.gz" $CMP
        for f in $HEX; do body "$c/processor$p/$t/polyMesh/$f" | gzip -9 > "$REF/processor$p.$f.gz"; done
    done
    for f in $HEX; do body "$c/$t/polyMesh/$f" | gzip -9 > "$REF/reconstructed.$f.gz"; done
    sed -n '/^Reconstructing fields/,$p' "$c/log.reconstructPar" > "$REF/log.reconstructPar"
    echo "references written to $REF"
    exit 0
fi

fail=0
for rel in v2412 v1912; do
    c="$WORK/box.$rel"
    makeCase "$c" $rel
    # (v1912 does not read the solvers dictionary: not -strict.)
    strict=-strict
    [ $rel = v1912 ] && strict=
    (cd "$c" && $MPIRUN -np $NP "$BUILD/vela" -parallel $strict > log.vela 2>&1) ||
        { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    t=$(endTime "$c/processor0")
    if [ $rel = v1912 ]; then
        if python3 "$TABLES" check "$c/processor0" "$t" "$REF/processor0.gz" $TOL U p_rgh alpha.water > "$c/log.check" 2>&1; then
            echo "  v1912 banner: processor0 matches the v2412 reference  FAILED"; fail=1
        else
            echo "  v1912 banner: processor0 differs from the v2412 reference, as it should"
        fi
        continue
    fi
    echo "== decomposed refining, moving box, v2412 banner: processors at $t against OpenFOAM v2412"
    grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
        { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
    n=$(grep -c "^Refined from" "$c/log.vela" || true)
    [ "$n" = 2 ] || { echo "  $n refinements, expected 2  FAILED"; fail=1; }
    for p in $(seq 0 $((NP - 1))); do
        echo " processor$p"
        python3 "$TABLES" check "$c/processor$p" "$t" "$REF/processor$p.gz" $TOL $CMP || fail=1
        for f in $HEX; do
            cmp -s <(body "$c/processor$p/$t/polyMesh/$f") <(gunzip -c "$REF/processor$p.$f.gz") ||
                { echo "  $f differs from v2412's  FAILED"; fail=1; }
        done
    done
    if diff <(listing "$c") "$REF/files" > "$c/files.diff"; then
        echo "  files of every write time: as v2412 writes them"
    else
        echo "  files of the write times differ from v2412's  FAILED"; head -5 "$c/files.diff"; fail=1
    fi
    echo "== reconstructParMesh, reconstructPar"
    (cd "$c" && "$BUILD/vela" reconstructParMesh > log.reconstructParMesh 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { echo "  reconstruction failed in $c  FAILED"; tail -3 "$c/log.reconstructPar"; fail=1; }
    if diff <(sed -n '/^Reconstructing fields/,$p' "$c/log.reconstructPar") "$REF/log.reconstructPar" > "$c/log.diff"; then
        echo "  reconstructPar log: as v2412's"
    else
        echo "  reconstructPar log differs from v2412's  FAILED"; head -5 "$c/log.diff"; fail=1
    fi
    for f in $HEX; do
        cmp -s <(body "$c/$t/polyMesh/$f") <(gunzip -c "$REF/reconstructed.$f.gz") ||
            { echo "  reconstructed $f differs from v2412's  FAILED"; fail=1; }
    done
done

[ $fail -eq 0 ] && echo "v2412 decomposed dynamicRefineFvMesh with motion: matches OpenFOAM v2412" ||
    { echo "v2412 decomposed refine + motion: FAILED"; exit 1; }
