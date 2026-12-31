#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of coalChemistryFoam: VelaCFD (the `vela` command)
# against a real OpenFOAM installation on the simplifiedSiwek tutorial (a
# 2-D duct, compressible transonic PIMPLE carrier with kEpsilon, PaSR
# combustion with the tutorial's CH4/H2 mechanism, P1 radiation with
# binaryAbsorptionEmission and cloud absorption/emission). Two clouds: coal
# (reactingMultiphase: liquidEvaporation, constantRateDevolatilisation,
# COxidationKineticDiffusionLimitedRate, parcel radiation,
# stochasticDispersionRAS, cellValueSourceCorrection, semi-implicit
# sources) and limestone (basicThermoCloud). Every linear solver converges
# to 1e-14 with PBiCGStab DILU (VelaCFD's DIC and Gauss-Seidel are
# multicolour, so the tutorial's GAMG iteration counts differ), and the
# time step is fixed at 2e-5 s for 200 steps.
#
#   ignition  the fixedTemperatureConstraint (2000 K in ignitionCells)
#             active from t = 0 instead of 0.1 s, so the gas ignites, the
#             coal devolatilises and the chemistry runs. Carrier fields to
#             1e-7 of their largest value (Qdot and the species 1e-4: the
#             seulex step control (eps 0.05) can turn a 1e-11 difference
#             of a cell's state into 1e-5 of its reaction rate), cloud source fields (both clouds,
#             including the radiation sums) to 1e-6 per cell, parcels of
#             both clouds to 1e-7, the cloud summaries and T gas min/max to
#             1e-7. (Typical: 1e-10; Qdot and species up to 1e-6.)
#             A particleTracks cloud function on both clouds, to 1e-7.
#   burnout   as ignition with devolatilisation rates of 5000 1/s, so the
#             char burns (surface reaction) from 1.1 ms. The surface rate
#             goes as exp(-E/(R Tc)) (E/(R Tc) ~ 16) and the chemistry's
#             round-off reaches it at 1e-8: everything to 1e-5 (Qdot and
#             the species 1e-4).
#   restart   burnout restarted at 2 ms from OpenFOAM's output, to 4 ms.
#   lts       ignition with local time stepping (localEuler) and steady
#             cloud tracking, 10 iterations (see below).
#
# Must-fail controls (VelaCFD copies): limestone Cp0 900 -> 900.9 against
# ignition, and the surface reaction's C2 0.002 -> 0.00201 against burnout.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/coal_validation.sh <build-dir> [work-dir]

set -eo pipefail

# Multicolour DIC/DILU (VELA_NATURAL_DIC=0) is pinned here; a caller can still
# override it. These clouds are chaotic in round-off: when a parcel's step
# fraction ends one ulp short of 1, a ~4e-19 s extra sub-step follows, and after
# a sub-step longer than the eddy time stochasticDispersionRAS draws a new eddy
# on it, which shifts the cloud's random stream. OpenFOAM v1912 itself flips
# this way: changing only the initial T from 400 to 400.00000000000k (k = 1..20)
# changes its own lts coal sources by up to 0.43 at iteration 4 in 10 of 20
# runs. Vela's multicolour order lands on v1912's realisation, OpenFOAM's own
# sequential order on another one, so the order is pinned to keep these
# comparisons exact.
: "${VELA_NATURAL_DIC:=0}"
export VELA_NATURAL_DIC

BUILD=$(cd "${1:?usage: coal_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
HERE=$(cd "$(dirname "$0")" && pwd)
command -v coalChemistryFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (coalChemistryFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/coalChemistryFoam/simplifiedSiwek" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/coalChemistryFoam/simplifiedSiwek"
echo "== OpenFOAM: $(command -v coalChemistryFoam), tutorial: $TUT, work dir: $WORK"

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

base="$WORK/siwek"
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base/constant/polyMesh"
[ -d "$base/0.orig" ] && { rm -rf "${base:?}/0"; cp -r "$base/0.orig" "$base/0"; }
# 200 steps of 2e-5 s, written every 50, full precision, no function
# objects and no cloud function objects (post-processing only).
cd_=$base/system/controlDict
edit "$cd_" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.004;', s)"
edit "$cd_" "re.sub(r'\ndeltaT\s+[^;]*;', '\ndeltaT 2e-5;', s)"
edit "$cd_" "re.sub(r'\nwriteControl\s+[^;]*;', '\nwriteControl timeStep;', s)"
edit "$cd_" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 50;', s)"
edit "$cd_" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
edit "$cd_" "re.sub(r'\nadjustTimeStep\s+[^;]*;', '\nadjustTimeStep no;', s)"
edit "$cd_" "re.sub(r'\nfunctions\s*\{.*', '\n', s, flags=re.S)"
for c in coalCloud1 limestoneCloud1; do
    edit "$base/constant/${c}Properties" \
        "re.sub(r'\ncloudFunctions\s*\{.*', '\ncloudFunctions\n{\n}\n', s, flags=re.S)"
done
fs=$base/system/fvSolution
edit "$fs" "re.sub(r'solver\s+(GAMG|smoothSolver);', 'solver PBiCGStab; preconditioner DILU;', s)"
edit "$fs" "re.sub(r'smoother\s+\w+;', '', s)"
edit "$fs" "re.sub(r'tolerance\s+[^;]+;', 'tolerance 1e-14;', s)"
edit "$fs" "re.sub(r'relTol\s+[^;]+;', 'relTol 0;', s)"
edit "$base/constant/fvOptions" "re.sub(r'(\n\s*timeStart\s+)0\.1;', r'\g<1>0;', s)"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
(cd "$base" && topoSet > log.topoSet 2>&1) || { echo "topoSet failed"; exit 1; }

mk() {  # name source: copies a case (without results)
    rm -rf "${WORK:?}/$1"
    mkdir "$WORK/$1"
    cp -r "$2/0" "$2/constant" "$2/system" "$WORK/$1/"
}
mk ignition "$base"
mk burnout "$base"
edit "$WORK/burnout/constant/coalCloud1Properties" \
    "re.sub(r'(\((?:CH4|H2|CO2)\s+)12\)', r'\g<1>5000)', s)"

runOF() {
    (cd "$1" && coalChemistryFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

# The cloud summaries and the T gas min/max lines of every step, to a
# tolerance relative to each number.
compareLog() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
num = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
def lines(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: ") and "injector" not in line:
            on = True
            continue
        if line.startswith(("ExecutionTime", "DILU", "time step", "Time =", "PIMPLE", "Solving", "diagonal")):
            on = False
        if line.startswith("T gas min/max") or (on and "=" in line):
            out.append((line.split("=")[0].strip(), [float(x) for x in re.findall(num, line.split("=", 1)[-1])]))
    return out
a, b = lines(sys.argv[1]), lines(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("logs differ in length: %d vs %d lines" % (len(a), len(b)))
worst, where, nCloud = 0.0, "", 0
for (la, x), (lb, y) in zip(a, b):
    if la != lb or len(x) != len(y):
        sys.exit("log lines differ: %s %s vs %s %s" % (la, x, lb, y))
    nCloud += la.startswith("Current number of parcels")
    for u, v in zip(x, y):
        d = abs(u - v) / max(abs(u), abs(v), 1e-300)
        if d > worst:
            worst, where = d, la
print("  log: %d lines (%d cloud summaries), max relative difference %.3e (%s)" % (len(a), nCloud, worst, where))
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
# Every field file of a time directory (internal values), each to a
# tolerance relative to its largest magnitude: carrier fields to carrier-tol
# (Qdot and the species mass fractions, which the chemistry sets, to
# chem-tol), cloud source fields to source-tol.
compareFields() {  # of-time-dir vela-time-dir carrier-tol chem-tol source-tol
    python3 - "$@" <<'PY'
import os, re, sys
num = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
A, B, tc, tq, ts = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:6])
def read(p):
    s = open(p).read()
    key = "internalField" if "internalField" in s else "value"
    s = s[s.index(key):]
    m = re.match(key + r"\s+uniform\s+\(?([^;()]+)\)?;", s)
    if m:
        return [float(x) for x in m.group(1).split()], True
    j = s.index("(")
    k = s.index("\n)", j)
    return [float(x) for x in re.findall(num, s[j + 1:k])], False
worst, n, wname, wd = 0.0, 0, "-", 0.0
for name in sorted(os.listdir(A)):
    if os.path.isdir(os.path.join(A, name)):
        continue
    if not os.path.exists(os.path.join(B, name)):
        sys.exit("  %s: missing in %s" % (name, B))
    (a, ua), (b, ub) = read(os.path.join(A, name)), read(os.path.join(B, name))
    if ua and not ub:
        a = a * (len(b) // len(a))
    if ub and not ua:
        b = b * (len(a) // len(b))
    if len(a) != len(b):
        sys.exit("  %s: %d vs %d values" % (name, len(a), len(b)))
    scale = max([abs(x) for x in a] + [1e-300])
    d = max([abs(x - y) for x, y in zip(a, b)] + [0.0]) / scale
    chem = name == "Qdot" or os.path.exists(os.path.join(A, "coalCloud1:rhoTrans_" + name))
    tol = ts if ":" in name and "kappa" not in name else (tq if chem else tc)
    if d / tol > worst:
        worst, wname, wd = d / tol, name, d
    n += 1
print("  %d fields, worst %s: %.3e of its largest value (%.2f of its tolerance)" % (n, wname, wd, worst))
sys.exit(0 if worst <= 1 else 1)
PY
}
compareParcels() {  # of-time-dir vela-time-dir tol
    python3 "$HERE/compare_cloud.py" "$1/lagrangian/coalCloud1" "$2/lagrangian/coalCloud1" "$3" \
        "T,Cp,d,U,rho,mass0,nParticle,age,Ygas,Yliquid,Ysolid,YCH4(g),YH2(g),YCO2(g),YH2O(l),YC(s),Yash(s)" |
        tail -1 | sed 's/^/  coalCloud1 parcels: /' | grep -q PASS || { echo "  coalCloud1 parcels differ"; return 1; }
    python3 "$HERE/compare_cloud.py" "$1/lagrangian/limestoneCloud1" "$2/lagrangian/limestoneCloud1" "$3" "T,Cp,d,U,rho" |
        tail -1 | grep -q PASS || { echo "  limestoneCloud1 parcels differ"; return 1; }
    echo "  parcels of both clouds within $3"
}
fail=0
compareCase() {  # name carrier-tol chem-tol source-tol parcel-tol log-tol
    local name=$1 ok=1 t
    for t in 0.001 0.002 0.003 0.004; do
        [ -d "$WORK/$name/$t" ] || continue
        echo "-- $name, t = $t"
        compareFields "$WORK/$name/$t" "$WORK/${name}_vela/$t" "$2" "$3" "$4" || ok=0
        compareParcels "$WORK/$name/$t" "$WORK/${name}_vela/$t" "$5" || ok=0
    done
    compareLog "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" "$6" || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

# particleTracks on both clouds of the ignition case (reactingMultiphase
# and thermo parcels: every fifth face crossing, at most 3 samples).
for cl in coalCloud1 limestoneCloud1; do
    edit "$WORK/ignition/constant/${cl}Properties" "re.sub(r'\ncloudFunctions\n\{\n\}\n', '\ncloudFunctions\n{\n    tracks { type particleTracks; trackInterval 5; maxSamples 3; resetOnWrite no; }\n}\n', s)"
done
for c in ignition burnout; do
    mk "${c}_vela" "$WORK/$c"
done
mk control_Cp0 "$WORK/ignition"
edit "$WORK/control_Cp0/constant/limestoneCloud1Properties" "re.sub(r'(\n\s*Cp0\s+)900;', r'\g<1>900.9;', s)"
mk control_C2 "$WORK/burnout"
edit "$WORK/control_C2/constant/coalCloud1Properties" "re.sub(r'(\n\s*C2\s+)0\.002;', r'\g<1>0.00201;', s)"

runOF "$WORK/ignition"
runOF "$WORK/burnout"
for c in ignition burnout; do
    runVela "$WORK/${c}_vela"
done
grep -q "^VelaCFD .* vela (coalChemistryFoam)" "$WORK/ignition_vela/log.vela" ||
    { echo "vela did not run coalChemistryFoam"; fail=1; }
nonzero() {  # log label: the last value of a cloud summary line is non-zero
    grep "$2" "$1" | tail -1 | grep -qE "= +[0.]*[1-9]" || { echo "$1: $2 is zero (the case does not test it)"; fail=1; }
}
nonzero "$WORK/ignition/log.of" "Mass transfer devolatilisation"
nonzero "$WORK/burnout/log.of" "Mass transfer surface reaction"
compareCase ignition 1e-7 1e-4 1e-6 1e-7 1e-7
python3 "$HERE/compare_post.py" "$WORK/ignition" "$WORK/ignition_vela" 1e-7 || fail=1
compareCase burnout 1e-5 1e-4 1e-5 1e-5 1e-5

# Restart of burnout from OpenFOAM's 2 ms.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/burnout/0" "$WORK/burnout/0.002" "$WORK/burnout/constant" "$WORK/burnout/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart 1e-5 1e-4 1e-5 1e-5 1e-5

# Local time stepping (ddtSchemes localEuler, coalChemistryFoam's
# setRDeltaT.H: flow scale with maxCo 1 and maxDeltaT 1e-4, temperature
# scale from Qdot and both clouds' hsTrans, smoothing 0.1, damping 0.2):
# the ignition case with steady cloud tracking (forced by LTS;
# calcFrequency 1, maxTrackTime 4 ms so the coal devolatilises, steady
# injection 1e-4 kg/s), the ignition source on throughout, 10 iterations.
# Parcels reach the symmetry plane (reflected). Later iterations are not
# compared: from the 12th a threshold event in a parcel (VelaCFD alone
# moves devolatilisation 1% there for a 2.5e-11 change of the initial T)
# makes the codes part. Steady clouds keep no parcels, so the carrier
# fields (rDeltaT included), the cloud sources, the cloud summaries and
# the "Time scales" lines are compared, to 1e-9 (typical 1e-12), and a
# patchPostProcessing cloud function on every patch of both clouds (steady
# clouds: the samples of the write iteration's evolve only).
mk lts "$base"
edit "$WORK/lts/system/fvSchemes" "re.sub(r'(ddtSchemes\s*\{\s*default\s+)\w+;', r'\g<1>localEuler;', s)"
edit "$WORK/lts/system/fvSolution" "re.sub(r'(\nPIMPLE\s*\{)', r'\1\n    maxCo 1;\n    maxDeltaT 1e-4;', s)"
cd_=$WORK/lts/system/controlDict
edit "$cd_" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 10;', s)"
edit "$cd_" "re.sub(r'\ndeltaT\s+[^;]*;', '\ndeltaT 1;', s)"
edit "$cd_" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 5;', s)"
edit "$WORK/lts/constant/fvOptions" "re.sub(r'(\n\s*duration\s+)0\.4;', r'\g<1>1e6;', s)"
for c in coalCloud1 limestoneCloud1; do
    p=$WORK/lts/constant/${c}Properties
    edit "$p" "re.sub(r'(\n\s*sourceTerms\s*\{)', r'\n    calcFrequency 1;\n    maxTrackTime 4e-3;\1\n        resetOnStartup false;', s, count=1)"
    edit "$p" "re.sub(r'(\n\s*parcelBasisType\s+mass;)', r'\1\n            massFlowRate constant 1e-4;', s)"
    edit "$p" "re.sub(r'\ncloudFunctions\n\{\n\}\n', '\ncloudFunctions\n{\n    pp { type patchPostProcessing; maxStoredParcels 30; patches ( \".*\" ); }\n}\n', s)"
done
mk lts_vela "$WORK/lts"
mk control_lts "$WORK/lts"
edit "$WORK/control_lts/constant/limestoneCloud1Properties" "re.sub(r'(\n\s*Cp0\s+)900;', r'\g<1>900.9;', s)"
runOF "$WORK/lts"
runVela "$WORK/lts_vela"
runVela "$WORK/control_lts"
nonzero "$WORK/lts/log.of" "Mass transfer devolatilisation"
timeScales() {  # of-log vela-log tol: the Flow/Temperature/Overall lines of every iteration
    python3 - "$@" <<'PY2'
import re, sys
num = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
def lines(p):
    # The Temperature maximum comes from cells with Qdot near zero (1e-120):
    # only its minimum is compared.
    out = []
    for l in open(p):
        m = re.match(r"\s+(Flow|Temperature|Overall)\s+=", l)
        if m:
            x = [float(v) for v in re.findall(num, l.split("=", 1)[1])]
            out.append(x[:1] if m.group(1) == "Temperature" else x)
    return out
a, b = lines(sys.argv[1]), lines(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("  time scales: %d vs %d lines" % (len(a), len(b)))
w = max(abs(u - v) / max(abs(u), 1e-300) for x, y in zip(a, b) for u, v in zip(x, y))
print("  time scales: %d lines, max relative difference %.3e" % (len(a), w))
sys.exit(0 if w <= float(sys.argv[3]) else 1)
PY2
}
ok=1
for t in 5 10; do
    echo "-- lts, iteration $t"
    compareFields "$WORK/lts/$t" "$WORK/lts_vela/$t" 1e-9 1e-9 1e-9 || ok=0
done
compareLog "$WORK/lts/log.of" "$WORK/lts_vela/log.vela" 1e-9 || ok=0
timeScales "$WORK/lts/log.of" "$WORK/lts_vela/log.vela" 1e-9 || ok=0
# The same on 2 processors, 3 iterations and a restart for 3 more: the
# manual injectors' positions lie on one processor each, and the restart's
# start time exists only in the processor directories.
ltsParallel() {  # dir command...
    local c=$1 cd_=$1/system/controlDict; shift
    { printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n'
      printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (1 2 1); delta 0.001; }\n'
    } > "$c/system/decomposeParDict"
    printf '\nendTime 3;\nwriteInterval 3;\n' >> "$cd_"
    (cd "$c" && decomposePar > log.decomposePar 2>&1 && "$@" > log.first 2>&1 < /dev/null) || return 1
    printf '\nstartFrom startTime;\nstartTime 3;\nendTime 6;\n' >> "$cd_"
    (cd "$c" && "$@" > log.second 2>&1 < /dev/null && reconstructPar -latestTime > log.reconstructPar 2>&1)
}
# (Not "$([ root ] && echo ...)": as a non-root user that substitution
# fails, and under set -e the assignment then ends the script silently.)
asRoot=""
if [ "$(id -u)" = 0 ]; then asRoot=" --allow-run-as-root"; fi
MPIRUN=${MPIRUN:-"mpirun --oversubscribe$asRoot"}
mk lts_par "$WORK/lts"
mk lts_par_vela "$WORK/lts"
ltsParallel "$WORK/lts_par" $MPIRUN -np 2 coalChemistryFoam -parallel ||
    { echo "OpenFOAM failed in lts_par"; tail "$WORK"/lts_par/log.*; exit 1; }
ltsParallel "$WORK/lts_par_vela" $MPIRUN -np 2 "$BUILD/vela" -parallel -case "$WORK/lts_par_vela" ||
    { echo "vela failed in lts_par_vela"; tail -20 "$WORK"/lts_par_vela/log.*; exit 1; }
echo "-- lts on 2 processors, restarted at 3, iteration 6"
compareFields "$WORK/lts_par/6" "$WORK/lts_par_vela/6" 1e-9 1e-9 1e-9 || ok=0
python3 "$HERE/compare_post.py" "$WORK/lts" "$WORK/lts_vela" 1e-9 3 || ok=0
[ "$ok" = 1 ] && echo "== lts: PASS" || { echo "== lts: FAIL"; fail=1; }
echo "-- control_lts (VelaCFD), must FAIL"
if compareFields "$WORK/lts/10" "$WORK/control_lts/10" 1e-9 1e-9 1e-9 >/dev/null &&
    compareLog "$WORK/lts/log.of" "$WORK/control_lts/log.vela" 1e-9 >/dev/null; then
    echo "== control_lts: the comparison did not detect the change"
    fail=1
else
    echo "== control_lts: detected (PASS)"
fi

for c in control_Cp0:ignition control_C2:burnout; do
    ctl=${c%%:*} ref=${c#*:}
    runVela "$WORK/$ctl"
    echo "-- $ctl (VelaCFD), must FAIL"
    tc=1e-7
    [ "$ref" = burnout ] && tc=1e-5
    if compareFields "$WORK/$ref/0.004" "$WORK/$ctl/0.004" "$tc" 1e-5 "$tc" >/dev/null &&
        compareLog "$WORK/$ref/log.of" "$WORK/$ctl/log.vela" "$tc" >/dev/null; then
        echo "== $ctl: the comparison did not detect the change"
        fail=1
    else
        echo "== $ctl: detected (PASS)"
    fi
done

[ "$fail" = 0 ] && echo "== coalChemistryFoam validation: PASS" || echo "== coalChemistryFoam validation: FAIL"
exit "$fail"
