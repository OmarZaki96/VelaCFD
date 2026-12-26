#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The OpenFOAM 13 forms tutorial Allrun scripts use around the solver
# (cases from make_of13_allrun_forms_cases.py), against what OpenFOAM 13
# wrote for the same cases, stored gzipped in
# tests/utilities/data/of13AllrunForms (CI has no OpenFOAM 13):
#
#   quiet     foamDictionary -entry ... -quiet: no output, exit code 0 for
#             a present entry and non-zero for a missing one
#   split     splitMeshRegions -cellZones overwrites by default: region
#             meshes and fields in constant/ and 0/
#   splitnew  -noOverwrite: meshes and fields in the next time (0.01)
#   splitold  -overwrite: OpenFOAM 13's deprecation line, files as split
#   project   blockMesh projecting onto a `type triSurface` geometry read
#             from constant/geometry/ball.obj.gz (OpenFOAM 13's face
#             projection stops after the j residual, not before it)
#   post      foamPostProcess -func written over several lines
#             (patchSurface raw output) with a controlDict holding
#             `#includeFunc removeObjects(...)`
#   coded     codedFixedValue with transform, Rx/Ry/Rz and Field::append
#   table     decomposed foamRun (2 processors) with a CSV table inlet
#             read from "constant/inlet.csv" (relative to the case, not
#             to processorN)
#
# Mesh files must hold the same tokens; fields and samples must agree to
# 1e-9 of each file's largest value. Must-fail controls: the CSV inlet
# with 1.1 replaced by 1.11 and the coded rotation Rz(0.1) by Rz(0.11)
# must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the
# reference.
#
# Usage: tests/utilities/of13_allrun_forms_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_allrun_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_allrun_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13AllrunForms"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

MESHF="boundary faces owner neighbour points"
# case: files compared (relative to the case)
files() {
    local r
    case $1 in
        quiet) echo q1.out q2.out ;;
        split | splitold | mapint)
            for r in left right; do
                for f in $MESHF; do echo "constant/$r/polyMesh/$f"; done
                echo "0/$r/T"
            done
            [ "$1" = mapint ] && echo postProcessing/left/g/0/line.xy ;;
        splitnew)
            for r in left right; do
                for f in $MESHF; do echo "0.01/$r/polyMesh/$f"; done
                echo "0.01/$r/T"
            done ;;
        project | projectmm) echo constant/polyMesh/points constant/polyMesh/faces ;;
        merge) for f in $MESHF; do echo "constant/polyMesh/$f"; done ;;
        post) echo postProcessing/ps/0.02/patch.xy ;;
        coded) echo 0.02/U 0.02/p ;;
        table) echo 0.03/U 0.03/p ;;
    esac
}
CASES="quiet split splitnew splitold mapint project projectmm merge post coded table"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    U=() SOLVER=(foamRun) MPI=(mpirun -np 2)
else
    U=("$BUILD/vela") SOLVER=("$BUILD/vela") MPI=(mpirun --allow-run-as-root --oversubscribe -np 2)
fi

FUNC='
    patchSurface
    (
        name=ps,
        patch=walls,
        surfaceFormat=raw,
        interpolate=false,
        fields=(p U)
    )'

runCase() {  # case dir name
    local c=$1 d=$2
    case $c in
        quiet)
            (cd "$d" && "${U[@]}" blockMesh > log.blockMesh 2>&1)
            (cd "$d" && { "${U[@]}" foamDictionary -entry application -quiet system/controlDict > q1.out 2>&1 &&
                echo "rc=0" >> q1.out || echo "rc=nonzero" >> q1.out; })
            (cd "$d" && { "${U[@]}" foamDictionary -entry missingEntry -quiet system/controlDict > q2.out 2>&1 &&
                echo "rc=0" >> q2.out || echo "rc=nonzero" >> q2.out; }) ;;
        split | splitnew | splitold | mapint)
            local opt=()
            [ "$c" = splitnew ] && opt=(-noOverwrite)
            [ "$c" = splitold ] && opt=(-overwrite)
            (cd "$d" && "${U[@]}" blockMesh > log.blockMesh 2>&1 &&
                "${U[@]}" splitMeshRegions -cellZones "${opt[@]}" > log.splitMeshRegions 2>&1) || return 1
            # mapint: foamPostProcess on a region (postProcessing/<region>/...).
            if [ "$c" = mapint ]; then
                (cd "$d" && "${U[@]}" foamPostProcess -region left -latestTime -func \
                    "graphCell(name=g, start=(0.01 0.5 0.25), end=(0.99 0.5 0.25), fields=(T))" > log.foamPostProcess 2>&1)
            fi ;;
        project | projectmm | merge) (cd "$d" && "${U[@]}" blockMesh > log.blockMesh 2>&1) ;;
        post)
            (cd "$d" && "${U[@]}" blockMesh > log.blockMesh 2>&1 && "${SOLVER[@]}" > log.foamRun 2>&1 &&
                "${U[@]}" foamPostProcess -latestTime -func "$FUNC" > log.foamPostProcess 2>&1) ;;
        coded) (cd "$d" && "${U[@]}" blockMesh > log.blockMesh 2>&1 && "${SOLVER[@]}" > log.foamRun 2>&1) ;;
        table)
            (cd "$d" && "${U[@]}" blockMesh > log.blockMesh 2>&1 && "${U[@]}" decomposePar > log.decomposePar 2>&1 &&
                "${MPI[@]}" "${SOLVER[@]}" -parallel > log.foamRun 2>&1 &&
                "${U[@]}" reconstructPar > log.reconstructPar 2>&1) ;;
    esac
}

body() { if head -c 4096 "$1" | grep -q '^FoamFile'; then sed -n '/^FoamFile/,$p' "$1" | sed '1,/^}/d'; else cat "$1"; fi; }

rm -rf "$WORK/cases"
python3 "$HERE/make_of13_allrun_forms_cases.py" "$WORK/cases"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for c in $CASES; do
        runCase "$c" "$WORK/cases/$c" || { echo "OpenFOAM failed for $c"; exit 1; }
        for f in $(files "$c"); do
            mkdir -p "$REF/$c/$(dirname "$f")"
            body "$WORK/cases/$c/$f" | gzip -9n > "$REF/$c/$f.gz"
        done
    done
    grep '^Deprecated' "$WORK/cases/splitold/log.splitMeshRegions" | gzip -9n > "$REF/splitold/deprecated.gz"
    echo "reference written to $REF"
    exit 0
fi

# Mesh files and command outputs: the same tokens. Fields and samples: the
# same words, numbers within 1e-9 of the file's largest magnitude.
compareFile() {  # reference .gz, file [relative tolerance, default 1e-9]
    python3 - "$1" "$2" "${3:-1e-9}" <<'PY'
import gzip, re, sys
ref = gzip.open(sys.argv[1], "rt").read()
with open(sys.argv[2]) as f:
    t = f.read()
if "FoamFile" in t[:4096]:
    t = t[t.index("FoamFile"):]
    t = t[t.index("}") + 1:]
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def split(s):
    toks = re.findall(r"[^\s()]+|[()]", s)
    words, nums = [], []
    for k in toks:
        if num.fullmatch(k):
            nums.append(float(k)); words.append("#")
        else:
            words.append(k)
    return words, nums
wa, na = split(ref)
wb, nb = split(t)
if wa != wb or len(na) != len(nb):
    print("  different words or number count"); sys.exit(1)
scale = max([abs(x) for x in na] + [1e-300])
d = max([abs(x - y) for x, y in zip(na, nb)] + [0.0])
if d > float(sys.argv[3]) * scale:
    print("  max |diff| %.3e (scale %.3e)" % (d, scale)); sys.exit(1)
PY
}

# A merged mesh: OpenFOAM 13 numbers the merged patch points in an order of
# its intersection engine that Vela does not follow. The geometry must be the
# same to the last digit: the same set of points, and every face the same
# sequence of point coordinates (which fixes face centres and areas).
compareMerge() {  # reference dir, case dir
    python3 - "$1" "$2" <<'PY'
import gzip, re, sys
def body(path, gz):
    t = (gzip.open(path, "rt") if gz else open(path)).read()
    if "FoamFile" in t[:4096]:
        t = t[t.index("FoamFile"):]
        t = t[t.index("}") + 1:]
    m = re.search(r"(\d+)\s*\(", t)
    return int(m.group(1)), t[m.end():]
def points(path, gz):
    n, b = body(path, gz)
    return [tuple(float(x) for x in v.split()) for v in re.findall(r"\(([^()]*)\)", b)[:n]]
def faces(path, gz):
    n, b = body(path, gz)
    return [[int(x) for x in v.split()] for v in re.findall(r"\d+\(([^()]*)\)", b)[:n]]
r, c = sys.argv[1], sys.argv[2]
pr, pc = points(r + "/points.gz", True), points(c + "/points", False)
fr, fc = faces(r + "/faces.gz", True), faces(c + "/faces", False)
if sorted(pr) != sorted(pc):
    print("  different points"); sys.exit(1)
if len(fr) != len(fc):
    print("  different number of faces"); sys.exit(1)
bad = [i for i in range(len(fr)) if [pr[k] for k in fr[i]] != [pc[k] for k in fc[i]]]
if bad:
    print("  %d faces with other point coordinates (first %d)" % (len(bad), bad[0])); sys.exit(1)
PY
}

checkCase() {  # case dir -> 0 when all files agree
    local c=$1 d=$2 r=0 f
    for f in $(files "$c"); do
        if [ ! -f "$d/$f" ]; then echo "  $f missing"; r=1; continue; fi
        local tol=1e-9
        [ "$c" = merge ] && tol=0  # merged meshes: the same numbers to the last digit
        # (points and faces of a merge: compareMerge below)
        [ "$c" = merge ] && { [ "$f" = constant/polyMesh/points ] || [ "$f" = constant/polyMesh/faces ]; } && continue
        compareFile "$REF/$c/$f.gz" "$d/$f" "$tol" > "$WORK/cmp.out" 2>&1 || { echo "  $f:"; cat "$WORK/cmp.out"; r=1; }
    done
    if [ "$c" = splitold ] && ! cmp -s <(gunzip -c "$REF/splitold/deprecated.gz") <(grep '^Deprecated' "$d/log.splitMeshRegions"); then
        echo "  no deprecation line"; r=1
    fi
    if [ "$c" = merge ] && ! compareMerge "$REF/merge/constant/polyMesh" "$d/constant/polyMesh"; then r=1; fi
    if [ "$c" = splitnew ] && [ -d "$d/constant/left" ]; then echo "  -noOverwrite wrote constant/left"; r=1; fi
    return $r
}

fail=0
for c in $CASES; do
    echo "== $c"
    if ! runCase "$c" "$WORK/cases/$c"; then
        echo "FAIL $c (vela failed)"; tail -n 5 "$WORK/cases/$c"/log.* 2>/dev/null || true; fail=1; continue
    fi
    if checkCase "$c" "$WORK/cases/$c"; then echo "PASS $c"; else echo "FAIL $c"; fail=1; fi
done

echo "== must-fail control (CSV inlet 1.1 -> 1.11)"
sed -i 's/^0.015,1.1,/0.015,1.11,/' "$WORK/cases/table/constant/inlet.csv"
rm -rf "$WORK/cases/table/processor"* "$WORK/cases/table/0.0"[1-9]*
if runCase table "$WORK/cases/table" && checkCase table "$WORK/cases/table" > /dev/null; then
    echo "FAIL must-fail control passed"; fail=1
else
    echo "PASS must-fail control (table)"
fi
echo "== must-fail control (coded Rz(0.1) -> Rz(0.11))"
sed -i 's/Rz(0.1)/Rz(0.11)/' "$WORK/cases/coded/0/U"
rm -rf "$WORK/cases/coded/0.0"[1-9]*
if runCase coded "$WORK/cases/coded" && checkCase coded "$WORK/cases/coded" > /dev/null; then
    echo "FAIL must-fail control passed"; fail=1
else
    echo "PASS must-fail control (coded)"
fi
echo "== must-fail control (merge without mergePatchPairs)"
sed -i 's/^mergePatchPairs .*/mergePatchPairs ();/' "$WORK/cases/merge/system/blockMeshDict"
if runCase merge "$WORK/cases/merge" && checkCase merge "$WORK/cases/merge" > /dev/null; then
    echo "FAIL must-fail control passed"; fail=1
else
    echo "PASS must-fail control (merge)"
fi
echo "== mergePatchPairs whose faces do not coincide: refused"
if (cd "$WORK/cases/mergeoff" && "${U[@]}" blockMesh > log.blockMesh 2>&1); then
    echo "FAIL non-coinciding merge ran"; fail=1
elif grep -q "faces do not coincide" "$WORK/cases/mergeoff/log.blockMesh"; then
    echo "PASS non-coinciding merge refused"
else
    echo "FAIL non-coinciding merge: no refusal"; tail -n 3 "$WORK/cases/mergeoff/log.blockMesh"; fail=1
fi

if [ "$fail" = 0 ]; then echo "== OpenFOAM 13 Allrun forms validation: PASS"; else echo "== OpenFOAM 13 Allrun forms validation: FAIL"; exit 1; fi
