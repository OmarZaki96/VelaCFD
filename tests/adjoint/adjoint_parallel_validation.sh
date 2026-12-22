#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of decomposed adjointOptimisationFoam and of the v1912
# shape-optimisation restart: VelaCFD (the `vela` command) against a real
# OpenFOAM installation on the v1912 tutorial
# shapeOptimisation/sbend/turbulent/opt/BFGS-continuation, run as its
# Allrun does on 4 processors (hierarchical 4 1 1):
#  - phase 1: three BFGS cycles (time 0 to 3) with adjoint Spalart-Allmaras,
#    volumetric B-splines morphing, the advectionDiffusion wall distance;
#  - phase 2 (continuation): endTime raised to 5 and the control points read
#    from file. Both codes restart from time 3: the mesh points, parametric
#    coordinates and BFGS state (<time>/uniform/updateMethodDict on every
#    processor) are read; the first cycle takes the objective and
#    sensitivities of the fields read and updates the design.
# Then both outputs go through OpenFOAM's reconstructPar.
#
# Both codes run with tight linear solvers (tolerance 1e-14, relTol 0), 40
# iterations per solver and 15 wall-distance iterations. The control
# points, corrections, derivative files, BFGS state and objectives must
# agree to 1e-9 relative, the fields of every time to 5e-9 relative to
# their largest value (nuTilda, of order 1e-4, ends 1.3e-9 apart after the
# five cycles).
#
# Must-fail control: the derivativesOld that VelaCFD's phase 2 reads are
# scaled by 1.001 in every processor; its cycle-4 correction must then
# differ.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/adjoint/adjoint_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM is not sourced (adjointOptimisationFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="python3 $HERE/../solvers/compare_fields.py"
RTOL=1e-9
FTOL=5e-9
NP=4
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/shapeOptimisation/sbend/turbulent/opt/BFGS-continuation" ]; then
        TUT=$d/incompressible/adjointOptimisationFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v adjointOptimisationFoam), tutorials: $TUT, work dir: $WORK"

edit() {  # <file> <python expression on s>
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
run() {  # <case> <log> <command...>
    local c=$1 log=$2
    shift 2
    (cd "$c" && "$@" > "$log" 2>&1) || { echo "$* failed in $c"; tail -20 "$c/$log"; exit 1; }
}
phase() {  # <case> <of|vela> <log>
    if [ "$2" = of ]; then
        run "$1" "$3" $MPIRUN -np $NP adjointOptimisationFoam -parallel
    else
        run "$1" "$3" $MPIRUN -np $NP "$BUILD/vela" -parallel -strict
    fi
}
continuation() {  # <case>: the tutorial's edits between the two phases
    edit "$1/system/controlDict" "re.sub(r'endTime\s+[^;]*;', 'endTime 5;', s)"
    edit "$1/constant/dynamicMeshDict" "s.replace('axisAligned', 'fromFile')"
}

base="$WORK/base"
rm -rf "$base"
cp -r "$TUT/shapeOptimisation/sbend/turbulent/opt/BFGS-continuation" "$base"
chmod -R u+w "$base"
rm -f "$base"/Allrun "$base"/Allclean "$base"/log.*
cp -r "$TUT/resources/meshes/sbend/polyMesh" "$base/constant/"
chmod -R u+w "$base"
edit "$base/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
edit "$base/system/optimisationDict" "re.sub(r'nIters\s+\d+;', 'nIters 40;', s)"
edit "$base/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'endTime\s+[^;]*;', 'endTime 3;', s))"
edit "$base/system/fvSchemes" "re.sub(r'maxIter\s+\d+;', 'maxIter 15;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-12;', s))"
grep -q "numberOfSubdomains *$NP;" "$base/system/decomposeParDict" || { echo "the tutorial no longer decomposes into $NP"; exit 1; }
run "$base" log.decomposePar decomposePar

of="$WORK/of"
vela="$WORK/vela"
for d in "$of" "$vela"; do rm -rf "$d"; cp -r "$base" "$d"; done
for who in of vela; do
    c="$WORK/$who"
    phase "$c" $who log.phase1
    cp -r "$c" "$WORK/$who.phase1"
    continuation "$c"
    phase "$c" $who log.phase2
    run "$c" log.reconstructPar reconstructPar
done

fail=0
echo "-- fields (reconstructed by OpenFOAM's reconstructPar)"
for t in 1 2 3 4 5; do
    echo "  time $t"
    $FIELDS "$of/$t" "$vela/$t" $FTOL U p phi nut nuTilda Ua pa phia nuaTilda da || fail=1
done
echo "-- optimisation files and the BFGS state of every processor"
python3 - "$of" "$vela" $RTOL $NP <<'PY' || fail=1
import os, re, sys
of, vela, rtol, nproc = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def numbers(p):
    s = open(p).read()
    if "FoamFile" in s:
        s = s[s.index("}", s.index("FoamFile")) + 1:]
        s = re.sub(r"//.*", "", s)
    return [float(x) for x in num.findall(s)]
files = []
for d in ("optimisation/controlPoints", "optimisation/correction", "optimisation/volumetricBSplinesFIDerivatives"):
    files += [f"{d}/{f}" for f in sorted(os.listdir(os.path.join(of, d)))]
files += [f"processor{p}/{t}/uniform/updateMethodDict" for p in range(nproc) for t in (2, 3, 4, 5)]
ok = True
for f in files:
    a, b = os.path.join(of, f), os.path.join(vela, f)
    if not os.path.exists(b):
        print(f"  {f}: missing  FAILED")
        ok = False
        continue
    x, y = numbers(a), numbers(b)
    if len(x) != len(y):
        print(f"  {f}: {len(x)} vs {len(y)} numbers  FAILED")
        ok = False
        continue
    scale = max(max((abs(v) for v in x), default=0), 1e-300)
    worst = max((abs(p - q) for p, q in zip(x, y)), default=0) / scale
    good = worst <= rtol
    ok = ok and good
    print(f"  {f}: {len(x)} numbers, largest difference {worst:.2e} of the largest" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
echo "-- objective of every cycle (log)"
python3 - "$of" "$vela" $RTOL <<'PY' || fail=1
import re, sys
def objectives(c):
    return [float(v) for log in ("log.phase1", "log.phase2")
            for v in re.findall(r"^PtLosses : (\S+)$", open(f"{c}/{log}").read(), re.M)]
a, b, rtol = objectives(sys.argv[1]), objectives(sys.argv[2]), float(sys.argv[3])
worst = max((abs(p - q) / abs(p) for p, q in zip(a, b)), default=1)
ok = len(a) == len(b) and len(a) >= 5 and worst <= rtol
print(f"  {len(a)} vs {len(b)} values, largest relative difference {worst:.2e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY

# -- must-fail control: phase 2 from a perturbed BFGS state ----------------------
ctl="$WORK/control"
rm -rf "$ctl"
cp -r "$WORK/vela.phase1" "$ctl"
continuation "$ctl"
for p in $(seq 0 $((NP - 1))); do
    python3 - "$ctl/processor$p/3/uniform/updateMethodDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
m = re.search(r"(derivativesOld\s+\d+\s*\()(.*?)(\)\s*;)", s, re.S)
vals = " ".join(repr(float(v) * 1.001) for v in m.group(2).split())
open(p, "w").write(s[:m.start(2)] + " " + vals + " " + s[m.end(2):])
PY
done
phase "$ctl" vela log.phase2
echo "-- must-fail control (derivativesOld read by the restart scaled by 1.001)"
python3 - "$of/optimisation/correction/correction4" "$ctl/optimisation/correction/correction4" $RTOL <<'PY' && ctlok=1 || ctlok=0
import sys
x = [float(l.split()[1]) for l in open(sys.argv[1]) if l.strip()]
y = [float(l.split()[1]) for l in open(sys.argv[2]) if l.strip()]
worst = max(abs(p - q) for p, q in zip(x, y)) / max(abs(v) for v in x)
print(f"  correction4: largest difference {worst:.2e} of the largest")
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
if [ $ctlok = 1 ]; then
    echo "  the control matched OpenFOAM: the restart does not use the BFGS state read  FAILED"
    fail=1
else
    echo "  the control differs, as it must"
fi

if [ $fail != 0 ]; then
    echo "adjoint parallel validation: FAILED"
    exit 1
fi
echo "adjoint parallel validation: PASSED"
