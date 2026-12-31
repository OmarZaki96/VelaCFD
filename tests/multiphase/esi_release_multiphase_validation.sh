#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the multiphase rules of the ESI releases between v1912
# and v2412. VelaCFD runs such a case with v1912's rules except where a rule
# changed in an earlier release than v2412; each such rule is switched on
# from the release that changed it (io::esiSince). Every case below was run
# by that release's own OpenFOAM (stored results in
# tests/multiphase/data/esiReleaseMultiphase), with tight solvers, from
# v2412's tutorials with the release's banner. Each has a must-fail control
# run with the banner of a release on the other side of the rule.
#
# Case reactingBubbleColumn2106: reactingTwoPhaseEulerFoam laminar
#   bubbleColumn, 5 steps of 0.005, OpenFOAM v2106. From v2106 the phases
#   update K in place (MovingPhaseModel) and the pressure work is
#   (ddt(alpha) - contErr/rho) p (AnisothermalPhaseModel). T to 1e-4.
#   Control: a v2012 banner must FAIL (T 1e-3, U 6e-2 off).
# Case bubbleColumn2406: twoPhaseEulerFoam laminar bubbleColumn, 5 steps,
#   OpenFOAM v2406. Up to v2406 both phases' energy equations take
#   p ddt(alpha1) (EEqns.H); only v2412 gives the second phase its own.
#   T to 1e-5. Control: a v2412 banner must FAIL (T 3e-4 off).
# Case damBreakCN2212: interFoam damBreak with CrankNicolson 0.9, 5 steps of
#   0.001, OpenFOAM v2212. From v2112 VoF/alphaEqn.H takes the flux with phi
#   and alpha1 (before: phiCN and the blended alpha). U, alpha.water and
#   p_rgh to 1e-9. Control: a v2106 banner must FAIL (U 0.2 off).
# Case condensatingVessel2212: interCondensatingEvaporatingFoam, 5 steps of
#   1e-5, OpenFOAM v2212. The solver has its v2412 form since v2006. U,
#   alpha.liquid and T to 1e-9. Control: a v1912 banner must FAIL (0.1 off).
# Case depthCharge2212: compressibleInterFoam laminar depthCharge2D, 3 steps
#   of 1e-5, OpenFOAM v2212. From v2012 the temperature equation drops the
#   contErr/rho p term. U, T and p_rgh to 1e-9 (OpenFOAM's own 1e-12 mesh
#   nudge moves them by 3e-13). Control: a v2006 banner must FAIL (U 5e-2
#   off; a v2006 run matches v2006's own OpenFOAM to 1e-13).
# Case alpha0: the damBreakCN2212 case under Euler with nAlphaSubCycles 2,
#   2 steps: from v2012 (subCycleField keeps the old-old level) OpenFOAM
#   writes alpha.water_0; v2006 does not (checked by running both).
# restartRho2412: depthCharge2D (40x80) with kOmegaSST restarted at 3e-5
#   from a written state whose rho is 1.001 times alpha1 rho1 + alpha2 rho2.
#   Every ESI release reads rho when the start time has it (READ_IF_PRESENT)
#   and the first step's old density comes from it; one step, U, T, p_rgh
#   and k to 1e-9 (Vela 3e-16). Control: the same start without the rho
#   file must FAIL (1e-7 off).
# restartRhoInter2412: interFoam damBreak restarted at 0.003 with a uniform
#   rho file of 800. interFoam (and interIso, multiphaseInter,
#   interPhaseChange, MPPICInter) also read rho READ_IF_PRESENT and store
#   its old time at once; two steps to 1e-9. Control: without the file.
#
# Usage: tests/multiphase/esi_release_multiphase_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_multiphase_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DATA=$HERE/data/esiReleaseMultiphase
BUILD=$(cd "${1:?usage: esi_release_multiphase_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

unpack() { # case dst
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$DATA/$1/case.tar.gz" -C "$2" --strip-components=1
}
banner() { # dir version
    find "$1/system" "$1/constant" "$1/0" -type f -exec sed -i -E "s/(Version: *)v[0-9]+/\1$2/" {} +
}
run() { # dir
    (cd "$1" && OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 "$BUILD/vela" > log.vela 2>&1) ||
        { echo "   vela failed:"; tail -n 5 "$1/log.vela"* | tail -n 5; return 1; }
}
compare() { # case result-time-dir tol fields...
    python3 - "$DATA/$1" "$2" "$3" "${@:4}" <<'PY'
import gzip, re, sys
ref, d, tol, fields = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def values(s):
    i = s.index("internalField")
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s[i:])
    body = s[i + m.end():]
    return [float(v) for v in re.findall(num, body[:body.index("\n)")])]
ok = True
for f in fields:
    a = values(gzip.open(f"{ref}/{f}.gz", "rt").read())
    b = values(open(f"{d}/{f}").read())
    if len(a) != len(b):
        print(f"   {f}: size {len(b)} vs {len(a)}"); ok = False; continue
    m = max(abs(x) for x in a) or 1.0
    e = max(abs(x - y) for x, y in zip(a, b)) / m
    print(f"   {f}: max rel diff {e:.3e} (tol {tol:g})")
    ok = ok and e <= tol
sys.exit(0 if ok else 1)
PY
}

fail=0
check() { # name case time tol control-banner fields...
    local name=$1 c=$2 t=$3 tol=$4 ctl=$5
    shift 5
    echo "== case $name"
    unpack "$c" "$WORK/$name"
    if run "$WORK/$name" && compare "$c" "$WORK/$name/$t" "$tol" "$@"; then
        echo "   PASS"
    else
        echo "   FAIL"
        fail=1
    fi
    echo "== control $name with a $ctl banner (must FAIL)"
    unpack "$c" "$WORK/$name-control"
    banner "$WORK/$name-control" "$ctl"
    if run "$WORK/$name-control" && compare "$c" "$WORK/$name-control/$t" "$tol" "$@" > "$WORK/$name-control.txt"; then
        cat "$WORK/$name-control.txt"
        echo "   control PASSED (the release rule is not exercised)"
        fail=1
    else
        cat "$WORK/$name-control.txt" 2>/dev/null || true
        echo "   control failed as it must"
    fi
}

check reactingBubbleColumn2106 reactingBubbleColumn2106 0.025 1e-4 v2012 T.air T.water
check bubbleColumn2406 bubbleColumn2406 0.025 1e-5 v2412 T.air T.water
check damBreakCN2212 damBreakCN2212 0.005 1e-9 v2106 U alpha.water p_rgh
check condensatingVessel2212 condensatingVessel2212 5e-05 1e-9 v1912 U alpha.liquid T
check depthCharge2212 depthCharge2212 3e-05 1e-9 v2006 U T p_rgh

restartRho() { # case start-time result-time fields...
    local c=$1 t0=$2 t=$3
    shift 3
    echo "== case $c: a restart takes the written rho"
    unpack "$c" "$WORK/$c"
    if run "$WORK/$c" && compare "$c" "$WORK/$c/$t" 1e-9 "$@"; then
        echo "   PASS"
    else
        echo "   FAIL"
        fail=1
    fi
    echo "== control $c without the rho file (must FAIL)"
    unpack "$c" "$WORK/$c-control"
    rm -f "$WORK/$c-control/$t0/rho"
    if run "$WORK/$c-control" && compare "$c" "$WORK/$c-control/$t" 1e-9 "$@" > "$WORK/$c-control.txt"; then
        cat "$WORK/$c-control.txt"
        echo "   control PASSED (the written rho is not used)"
        fail=1
    else
        cat "$WORK/$c-control.txt" 2>/dev/null || true
        echo "   control failed as it must"
    fi
}
restartRho restartRho2412 3e-05 4e-05 U T p_rgh k
restartRho restartRhoInter2412 0.003 0.005 U alpha.water p_rgh

alpha0() { # dir banner -> 0 if alpha.water_0 was written
    unpack damBreakCN2212 "$1"
    banner "$1" "$2"
    sed -i 's/CrankNicolson 0.9;/Euler;/' "$1/system/fvSchemes"
    sed -i 's/nAlphaSubCycles 1;/nAlphaSubCycles 2;/' "$1/system/fvSolution"
    sed -i -E 's/^endTime .*/endTime 0.002;/; s/^writeInterval .*/writeInterval 0.002;/' "$1/system/controlDict"
    run "$1" > /dev/null
    [ -f "$1/0.002/alpha.water_0" ]
}
echo "== case alpha0: v2012 with alpha sub-cycles writes alpha.water_0"
if alpha0 "$WORK/alpha0" v2012; then echo "   PASS"; else echo "   FAIL"; fail=1; fi
echo "== control alpha0: v2006 must not write it"
if alpha0 "$WORK/alpha0-control" v2006; then echo "   control wrote alpha.water_0 (FAIL)"; fail=1; else echo "   control failed as it must"; fi

if [ "$fail" = 0 ]; then
    echo "== ESI release multiphase rules validation: PASS"
else
    echo "== ESI release multiphase rules validation: FAILED"
    exit 1
fi
