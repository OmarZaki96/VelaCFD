#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the hotBoxes tutorial of reactingParcelFoam: VelaCFD
# (the `vela` command) against a real OpenFOAM installation. Water sprayed
# from two cones (coneInjection) falls on four hot boxes standing on a
# floor; the parcels that hit them feed a thermoSingleLayer film with two
# coupled patches (the boxes' faces and the floor's), whose upper surface
# exchanges heat with the gas through mappedConvectiveHeatTransfer (the
# gas's htcConv field with convectiveHeatTransfer on the film patches); the
# gas's T and U on those patches are `mapped` from the film region's Tsf
# and Usf; the film evaporates (standardPhaseChange) and drips back into
# the cloud (curvatureSeparation, drippingInjection). The mesh is made with
# OpenFOAM as the tutorial's Allrun.pre does (blockMesh, topoSet,
# subsetMesh, setSet, extrudeToRegionMesh, changeDictionary), with
# blockMesh's (80 80 120) cells made (20 20 30): 11.7k cells, the boxes
# still on cell faces, the film 784 cells. OpenFOAM runs the tutorial as it
# is to 0.5 s (the film has formed; parcels land from 0.3 s), then both
# restart from that output with every linear solver to 1e-14 (GAMG ->
# PCG) for 40 steps to 0.578 s, through the first drips (0.566 s). Written
# at 0.538 and 0.578.
#
# Ubuntu's OpenFOAM v1912 build computes fvc::reconstruct with an aliasing
# defect (`tensorField & vectorField` writes the result while reading the
# vector): the film's velocity on the boxes' edges, whose faces are not
# aligned with the axes, depends on it, so VelaCFD runs with
# VELA_EMULATE_V1912_ALIASING=3d (docs/validation.md).
#
# Compared: the gas fields (U, T, p, H2O, k, epsilon) and the film fields
# (Uf, deltaf, Tf) to 1e-8 of their largest value (seen ~1e-11), htcConv on
# the film patches to 1e-8, the parcels (matched by origId: position, U, d,
# T, nParticle) to 1e-8, the cloud and film summaries of every step (parcel
# counts exactly; masses, the film's injected mass included, to 1e-8) and
# the time steps.
#
# Must-fail controls (VelaCFD copy only): the convectiveHeatTransfer length
# L of htcConv 1 -> 1.01 (the film's heat transfer; Tf), and the gas T on
# the boxes' film patch sampled from Tsf with setAverage (to the mean 300 K)
# instead of as it is; both must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/film/hot_boxes_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: hot_boxes_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/../lagrangian/compare_cloud.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/hotBoxes" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v reactingParcelFoam), tutorials: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

# The tutorial's Allrun.pre with a coarser blockMesh.
case0=$WORK/of0
rm -rf "${case0:?}"
cp -r "$TUT/lagrangian/reactingParcelFoam/hotBoxes" "$case0"
chmod -R u+w "$case0"
(
    cd "$case0"
    edit system/blockMeshDict 's.replace("(80 80 120)", "(20 20 30)")'
    rm -rf 0
    cp -r 0.orig 0
    blockMesh > log.blockMesh 2>&1
    topoSet > log.topoSet 2>&1
    subsetMesh c0 -patch wallFilm -overwrite > log.subsetMesh 2>&1
    ./patchifyObstacles > log.patchifyObstacles 2>&1
    extrudeToRegionMesh -overwrite > log.extrudeToRegionMesh 2>&1
    changeDictionary > log.changeDictionary 2>&1
    rm -rf system/wallFilmRegion
    cp -r system/wallFilmRegion.orig system/wallFilmRegion
    find ./0 -maxdepth 1 -type f -exec sed -i -e 's/wallFilm/"(region0_to.*)"/g' {} \;
    # (the tutorial misspells startFrom: OpenFOAM starts at startTime)
    edit system/controlDict 're.sub(r"\nendTime\s+[^;]+;", "\nendTime 0.5;", s)'
    edit system/controlDict 're.sub(r"\nwriteInterval\s+[^;]+;", "\nwriteInterval 0.5;", s)'
) || { echo "mesh preparation failed"; tail "$case0"/log.*; exit 1; }
echo "== OpenFOAM 0 -> 0.5 s"
(cd "$case0" && reactingParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed"; tail "$case0/log.of"; exit 1; }
[ -d "$case0/0.5/wallFilmRegion" ] || { echo "OpenFOAM wrote no 0.5"; exit 1; }

# The restart cases: 0.5 s, every linear solver to 1e-14.
mkRestart() {  # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$case0/constant" "$case0/system" "$case0/0.5" "$1/"
    (
        cd "$1"
        edit system/controlDict 're.sub(r"\nstartForm\s+[^;]+;", "\nstartFrom startTime;", s)'
        edit system/controlDict 're.sub(r"\nstartTime\s+[^;]+;", "\nstartTime 0.5;", s)'
        edit system/controlDict 're.sub(r"\nendTime\s+[^;]+;", "\nendTime 0.578;", s)'
        edit system/controlDict 're.sub(r"\nwriteControl\s+[^;]+;", "\nwriteControl timeStep;", s)'
        edit system/controlDict 're.sub(r"\nwriteInterval\s+[^;]+;", "\nwriteInterval 20;", s)'
        edit system/controlDict 're.sub(r"\nwritePrecision\s+[^;]+;", "\nwritePrecision 17;", s)'
        edit system/fvSolution 're.sub(r"relTol\s+[^;]+;", "relTol 0;", re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;", s))'
        edit system/fvSolution 's.replace("solver           GAMG;", "solver PCG; preconditioner DIC;").replace("smoother         DICGaussSeidel;", "").replace("maxIter          100;", "maxIter 5000;")'
        edit system/wallFilmRegion/fvSolution 're.sub(r"tolerance\s+[^;]+;", "tolerance 1e-15;", s).replace("maxIter         100;", "maxIter 5000;")'
    )
}
of=$WORK/of
vela=$WORK/vela
mkRestart "$of"
mkRestart "$vela"
echo "== OpenFOAM 0.5 -> 0.578 s"
(cd "$of" && reactingParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed"; tail "$of/log.of"; exit 1; }
runVela() {
    (cd "$1" && VELA_EMULATE_V1912_ALIASING=3d "$BUILD/vela" -case . > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

# The summaries of every step: parcel counts exactly, the rest to a
# relative tolerance of the largest value of each line kind.
compareSummary() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
exact = ("Current number of parcels", "parcels added", "parcels absorbed")
close = ("injected mass", "Current mass in system", "Linear momentum", "mass introduced", "added mass",
         "current mass", "min/max(delta)", "coverage", "min/mean/max(T)", "mass phase change")
num = re.compile(r"-?\d+\.?\d*(?:[eE][-+]?\d+)?")
def read(p):
    out = {k: [] for k in exact + close}
    for line in open(p):
        t = line.strip().lstrip("-").strip()
        for k in exact + close:
            if t.startswith(k):
                rest = t.split("=", 1)[1] if "=" in t else t.rsplit(":", 1)[1]
                out[k].append([float(x) for x in num.findall(rest)])
                break
    return out
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
ok = True
for k in exact + close:
    if len(a[k]) != len(b[k]) or not a[k]:
        print(f"  summary {k}: {len(a[k])} vs {len(b[k])} lines  FAILED")
        ok = False
        continue
    if k in exact:
        bad = a[k] != b[k]
        print(f"  summary {k}: {'identical' if not bad else 'differs'} (last {a[k][-1]} vs {b[k][-1]})"
              f"{'  FAILED' if bad else ''}")
    else:
        scale = max(max(abs(x) for x in r) for r in a[k]) or 1.0
        d = max(abs(x - y) for r, q in zip(a[k], b[k]) for x, y in zip(r, q))
        bad = d > tol * scale
        print(f"  summary {k}: max |diff| = {d:.3e} (scale {scale:.3e}, rel {d / scale:.2e})"
              f"{'  FAILED' if bad else ''}")
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
}
# A field's values on the film patches (htcConv: computed on them only).
comparePatches() {  # of-file vela-file tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def read(p):
    s = open(p).read()
    out = {}
    for name, body in re.findall(r"\n    (region0_to\w+)\s*\{(.*?)\n    \}", s, re.S):
        m = re.search(r"value\s+nonuniform\s+List<scalar>\s*\n?\d+\s*\n?\((.*?)\)\s*;", body, re.S)
        out[name] = [float(x) for x in m.group(1).split()] if m else None
    return out
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
ok = bool(a) and a.keys() == b.keys()
for k in sorted(a):
    x, y = a[k], b.get(k)
    if x is None or y is None or len(x) != len(y):
        print(f"  {sys.argv[1].rsplit('/', 1)[1]} {k}: missing or different size  FAILED")
        ok = False
        continue
    scale = max(abs(v) for v in x) or 1.0
    d = max(abs(p - q) for p, q in zip(x, y))
    bad = d > tol * scale
    print(f"  {sys.argv[1].rsplit('/', 1)[1]} {k}: max |diff| = {d:.3e} (scale {scale:.3e}, rel {d / scale:.2e})"
          + ("  FAILED" if bad else ""))
    ok = ok and not bad
sys.exit(0 if ok else 1)
PY
}
compareTimes() {  # of-case vela-case
    local d1 d2
    d1=$(grep -c "^deltaT = " "$1/log.of")
    d2=$(grep -c "^deltaT = " "$2/log.vela")
    [ "$d1" = "$d2" ] || { echo "  number of time steps differs: $d1 vs $d2  FAILED"; return 1; }
    paste <(grep "^deltaT = " "$1/log.of" | awk '{print $3}') <(grep "^deltaT = " "$2/log.vela" | awk '{print $3}') |
        awk '{ d = $1 - $2; if (d < 0) d = -d; if (d > 1e-8 * $1) { bad = 1 } } END { exit bad }' ||
        { echo "  time steps differ  FAILED"; return 1; }
    echo "  time steps: $d1"
}
compareCase() {  # of-case vela-case
    local a=$1 b=$2 ok=1 t
    for t in 0.538 0.578; do
        [ -d "$b/$t" ] || { echo "  VelaCFD wrote no $t  FAILED"; ok=0; continue; }
        python3 "$FIELDS" "$b/$t" "$a/$t" 1e-8 U T p H2O k epsilon || ok=0
        python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-8 Uf deltaf Tf || ok=0
        comparePatches "$a/$t/htcConv" "$b/$t/htcConv" 1e-8 || ok=0
        python3 "$CLOUD" "$a/$t/lagrangian/reactingCloud1" "$b/$t/lagrangian/reactingCloud1" 1e-8 \
            "positions,U,d,T,nParticle" || ok=0
    done
    compareTimes "$a" "$b" || ok=0
    compareSummary "$a/log.of" "$b/log.vela" 1e-8 || ok=0
    [ $ok = 1 ]
}

fail=0
echo "== VelaCFD 0.5 -> 0.578 s"
runVela "$vela"
grep -q "injected mass      = [1-9]" "$of/log.of" || { echo "  no film injection in the run  FAILED"; fail=1; }
compareCase "$of" "$vela" || fail=1

control() {  # name python-edit-file python-expression
    local c=$WORK/control_$1
    mkRestart "$c"
    edit "$c/$2" "$3"
    runVela "$c"
    if compareCase "$of" "$c" > "$c/compare.log" 2>&1; then
        echo "  control $1: NOT detected  FAILED"
        fail=1
    else
        echo "  control $1: detected"
    fi
}
echo "== must-fail controls"
control L 0.5/htcConv 're.sub(r"\n(\s*)L(\s+)1;", r"\n\1L\g<2>1.01;", s)'
control setAverage 0.5/T 's.replace("field           Tsf;", "field           Tsf;\n        setAverage      yes;\n        average         300;", 1)'

if [ $fail = 0 ]; then
    echo "hotBoxes validation: PASS"
else
    echo "hotBoxes validation: FAIL"
    exit 1
fi
