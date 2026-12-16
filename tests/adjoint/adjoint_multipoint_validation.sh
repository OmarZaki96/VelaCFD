#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of multi-point adjointOptimisationFoam (several primal
# solvers, one per operating point, each with its adjoint manager and
# operatingPointWeight): VelaCFD (the `vela` command) against a real
# OpenFOAM installation on the two v1912 multiPoint tutorials, run serially:
#  - sensitivityMaps/sbend/turbulent/lowRe/multiPoint (singleRun): primal
#    solvers p1 (0.3 m/s inlet) and p2 (4.95 m/s, from 0/Up2) with
#    useSolverNameForFields (fields Up1, nuTildap1, ...), adjoint
#    Spalart-Allmaras solvers as1 and as2, surface-point sensitivities;
#  - shapeOptimisation/sbend/turbulent/opt/BFGS/multiPoint: three BFGS cycles
#    on the sensitivities summed with the operating-point weights (1 and
#    300), volumetric B-splines mesh movement.
#
# Both codes run with tight linear solvers (tolerance 1e-14, relTol 0) and
# 40 iterations per solver. Operating point 1 must agree to 1e-9 relative.
# Operating point 2 (high Reynolds number, losses swinging from 40 to -22 in
# its first iterations) amplifies round-off: VelaCFD differs from itself by
# about 5e-9 between 1 and 4 OpenMP threads, so its fields and
# sensitivities are compared at 5e-8.
#
# Must-fail control (singleRun): nu changed by 1e-6 relative in the VelaCFD
# copy; the comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/adjoint/adjoint_multipoint_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: adjoint_multipoint_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v adjointOptimisationFoam >/dev/null || { echo "OpenFOAM is not sourced (adjointOptimisationFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS="python3 $HERE/../solvers/compare_fields.py"
RTOL1=1e-9
RTOL2=5e-8

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/adjointOptimisationFoam/sensitivityMaps/sbend/turbulent/lowRe/multiPoint" ]; then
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
runOF() {
    (cd "$1" && adjointOptimisationFoam > log.adjointOptimisationFoam 2>&1) ||
        { echo "adjointOptimisationFoam failed in $1"; tail -20 "$1/log.adjointOptimisationFoam"; exit 1; }
}
runVela() {
    "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
prepare() {  # <tutorial dir> <base dir>
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -f "$2"/Allrun "$2"/Allclean "$2"/log.*
    cp -r "$TUT/resources/meshes/sbend/polyMesh" "$2/constant/"
    chmod -R u+w "$2"
    edit "$2/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)).replace('PBiCGStab;', 'PBiCGStab; maxIter 5000;').replace('PCG;', 'PCG; maxIter 5000;')"
    edit "$2/system/optimisationDict" "re.sub(r'nIters\s+\d+;', 'nIters 40;', s)"
}

OP1="Up1 pp1 phip1 nuTildap1 nutp1 Uaas1 paas1 phiaas1 nuaTildaas1"
OP2="Up2 pp2 phip2 nuTildap2 nutp2 Uaas2 paas2 phiaas2 nuaTildaas2"
fail=0

# -- singleRun: sensitivity maps of both operating points ----------------------
# Time runs 0-40 (p1), 40-80 (p2), 80-120 (as1), 120-160 (as2); every
# solver writes all fields when it ends.
base="$WORK/maps.base"
prepare "$TUT/sensitivityMaps/sbend/turbulent/lowRe/multiPoint" "$base"
edit "$base/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'writeInterval\s+[^;]*;', 'writeInterval 100000;', s))"
of="$WORK/maps.of"
vela="$WORK/maps.vela"
for d in "$of" "$vela"; do rm -rf "$d"; cp -r "$base" "$d"; done
runOF "$of"
runVela "$vela"
echo "-- singleRun: written files"
for t in 40 80 120 160; do
    if ! diff <(ls "$of/$t" | grep -v '^uniform$') <(ls "$vela/$t" | grep -v '^uniform$'); then
        echo "  $t: different files  FAILED"
        fail=1
    fi
done
echo "-- singleRun: p2 not solved yet (its model's nut as read) and the dummy base turbulence fields at 40"
$FIELDS "$of/40" "$vela/40" $RTOL1 $OP2 nuTilda nut da || fail=1
echo "-- singleRun: operating point 1 at 160"
$FIELDS "$of/160" "$vela/160" $RTOL1 $OP1 pointSensNormalas1ESI || fail=1
echo "-- singleRun: operating point 2 at 160 (ma and da are the last solver's)"
$FIELDS "$of/160" "$vela/160" $RTOL2 $OP2 pointSensNormalas2ESI ma da || fail=1
echo "-- singleRun: objectives (every primal iteration and the final values)"
python3 - "$of/optimisation/objective/0" "$vela/optimisation/objective/0" $RTOL1 $RTOL2 <<'PY' || fail=1
import sys
a, b, r1, r2 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
ok = True
for name in ("lossesInstantas1", "lossesas1", "lossesInstantas2", "lossesas2"):
    rtol = r1 if name.endswith("1") else r2
    ra = [l.split() for l in open(f"{a}/{name}") if l.strip() and not l.lstrip().startswith("#")]
    rb = [l.split() for l in open(f"{b}/{name}") if l.strip() and not l.lstrip().startswith("#")]
    if len(ra) != len(rb) or any(len(x) != len(y) or x[0] != y[0] for x, y in zip(ra, rb)):
        print(f"  {name}: rows or times differ  FAILED")
        ok = False
        continue
    worst = 0.0
    for c in range(1, len(ra[0])):
        scale = max(max(abs(float(r[c])) for r in ra), 1e-300)
        worst = max([worst] + [abs(float(p[c]) - float(q[c])) / scale for p, q in zip(ra, rb)])
    good = worst <= rtol
    ok = ok and good
    print(f"  {name}: {len(ra)} rows, largest difference {worst:.2e} of the column maximum" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY

# -- must-fail control ---------------------------------------------------------
ctl="$WORK/maps.control"
rm -rf "$ctl"
cp -r "$base" "$ctl"
edit "$ctl/constant/transportProperties" "s.replace('1.5e-05', '1.5000015e-05', 1)"
runVela "$ctl"
echo "-- must-fail control (nu changed by 1e-6)"
if $FIELDS "$of/160" "$ctl/160" $RTOL1 pointSensNormalas1ESI > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM: the comparison cannot detect a change  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

# -- steadyOptimisation: three BFGS cycles on the weighted sensitivities ---------
# As the single-point turbulent gate, the advectionDiffusion wall distance
# runs 15 iterations every time (its 1e-6 stopping test is met at round-off
# level on the moved meshes).
ob="$WORK/bfgs.base"
prepare "$TUT/shapeOptimisation/sbend/turbulent/opt/BFGS/multiPoint" "$ob"
edit "$ob/system/controlDict" "re.sub(r'writeCompression\s+[^;]*;', 'writeCompression off;', re.sub(r'endTime\s+[^;]*;', 'endTime 3;', s))"
edit "$ob/system/fvSchemes" "re.sub(r'maxIter\s+\d+;', 'maxIter 15;', re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-12;', s))"
oof="$WORK/bfgs.of"
ovela="$WORK/bfgs.vela"
for d in "$oof" "$ovela"; do rm -rf "$d"; cp -r "$ob" "$d"; done
runOF "$oof"
runVela "$ovela"
echo "-- BFGS: operating point 1 at 3"
$FIELDS "$oof/3" "$ovela/3" $RTOL1 $OP1 || fail=1
echo "-- BFGS: operating point 2 at 3"
$FIELDS "$oof/3" "$ovela/3" $RTOL2 $OP2 da || fail=1
echo "-- BFGS: moved points, control points, corrections, derivatives and objectives of every cycle"
python3 - "$oof" "$ovela" $RTOL1 $RTOL2 <<'PY' || fail=1
import os, re, sys
a, b, r1, r2 = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
ok = True
def report(what, worst, n, rtol):
    global ok
    good = worst <= rtol
    ok = ok and good
    print(f"  {what}: {n} values, largest difference {worst:.2e}" + ("" if good else "  FAILED"))
def colworst(ra, rb):
    worst = 0.0
    for c in range(len(ra[0])):
        scale = max(abs(r[c]) for r in ra) or 1.0
        worst = max(worst, max(abs(p[c] - q[c]) for p, q in zip(ra, rb)) / scale)
    return worst
def points(p):
    s = open(p).read()
    s = s[s.index("(", s.index("\n", s.index("}"))) + 1:]
    return [[float(x) for x in m] for m in re.findall(r"\(([^()\s]+) ([^()\s]+) ([^()\s]+)\)", s)]
# The design follows the weighted sum, dominated by operating point 2.
for t in ("2", "3"):
    pa, pb = points(f"{a}/{t}/polyMesh/points"), points(f"{b}/{t}/polyMesh/points")
    if len(pa) != len(pb):
        print(f"  {t}/polyMesh/points: sizes differ  FAILED"); ok = False; continue
    report(f"{t}/polyMesh/points (relative to the largest coordinate)", colworst(pa, pb), len(pa), r2)
    f = f"optimisation/controlPoints/ductcpsBsplines{t}.csv"
    ra = [[float(x) for x in l.split(",")] for l in open(f"{a}/{f}").readlines()[1:]]
    rb = [[float(x) for x in l.split(",")] for l in open(f"{b}/{f}").readlines()[1:]] if os.path.exists(f"{b}/{f}") else []
    if len(ra) != len(rb):
        print(f"  {f}: missing or different size  FAILED"); ok = False; continue
    report(f, colworst(ra, rb), len(ra), r2)
    for k in ("correction", "cumulativeCorrection"):
        f = f"optimisation/correction/{k}{t}"
        ra = [[float(x) for x in l.split()] for l in open(f"{a}/{f}") if l.strip()]
        rb = [[float(x) for x in l.split()] for l in open(f"{b}/{f}") if l.strip()] if os.path.exists(f"{b}/{f}") else []
        if len(ra) != len(rb) or any(p[0] != q[0] for p, q in zip(ra, rb)):
            print(f"  {f}: missing or different size  FAILED"); ok = False; continue
        scale = max(abs(r[1]) for r in ra) or 1.0
        report(f + " (relative to the largest)", max(abs(p[1] - q[1]) for p, q in zip(ra, rb)) / scale, len(ra), r2)
def rows(p):
    r = {}
    for l in open(p):
        if l.strip() and not l.startswith("#"):
            t = l.split()
            r[int(t[0])] = [float(x) for x in t[1:]]
    return r
d = "optimisation/volumetricBSplinesFIDerivatives"
for f in sorted(os.listdir(f"{a}/{d}")):
    ra = rows(f"{a}/{d}/{f}")
    rb = rows(f"{b}/{d}/{f}") if os.path.exists(f"{b}/{d}/{f}") else {}
    if ra.keys() != rb.keys():
        print(f"  {d}/{f}: control points differ  FAILED"); ok = False; continue
    keys = sorted(ra)
    report(f"{d}/{f}", colworst([ra[k] for k in keys], [rb[k] for k in keys]), len(keys),
           r1 if f.startswith("volumetricBSplinesFIas1") else r2)
od = "optimisation/objective/0"
for f in sorted(os.listdir(f"{a}/{od}")):
    ra = [[float(x) for x in l.split()] for l in open(f"{a}/{od}/{f}") if l.strip() and not l.lstrip().startswith("#")]
    rb = [[float(x) for x in l.split()] for l in open(f"{b}/{od}/{f}") if l.strip() and not l.lstrip().startswith("#")] \
        if os.path.exists(f"{b}/{od}/{f}") else []
    if len(ra) != len(rb) or any(abs(p[0] - q[0]) > 1e-9 * max(abs(p[0]), 1) for p, q in zip(ra, rb)):
        print(f"  {od}/{f}: rows or times differ  FAILED"); ok = False; continue
    report(f"{od}/{f}", colworst([r[1:] for r in ra], [r[1:] for r in rb]), len(ra), r1 if f.endswith("1") else r2)
sys.exit(0 if ok else 1)
PY

if [ "$fail" -ne 0 ]; then
    echo "ADJOINT MULTI-POINT VALIDATION FAILED"
    exit 1
fi
echo "ADJOINT MULTI-POINT VALIDATION PASSED"
