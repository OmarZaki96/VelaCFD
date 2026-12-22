#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of reactingHeterogenousParcelFoam (reactingParcelFoam with
# a ReactingHeterogeneousCloud: solid parcels reacting with the carrier's O2
# through MUCSheterogeneousRate): VelaCFD (the `vela` command) against a
# real OpenFOAM installation, on the rectangularDuct tutorial (magnetite
# parcels oxidising to hematite in hot air, kOmegaSST, gradientDispersionRAS,
# patch injection) copied at run time. The mesh is coarsened (30x8x4 cells),
# the time step is fixed (0.02 s) and the linear solvers converge to 1e-14,
# so both codes see the same carrier.
#
# Compared: every parcel (matched by origId: position, velocity, diameter,
# density, temperature, Cp, mass0, the progress variable F0, the solid mass
# fractions, the dispersion state), the carrier fields, the cloud's source
# fields, the cloud summaries of every step (with the surface reaction mass)
# and the reaction mass in the cloud's OutputProperties.
#
# Cases:
#   full      the tutorial's cloud (constant volume parcels, no heat
#             retention), 50 steps
#   shrink    constantVolume false (the diameter shrinks or grows) and
#             hRetentionCoeff 0.5 (half the reaction heat stays in the
#             parcel), 50 steps
#   parallel  full on 2 processors (split across the inlet), against
#             OpenFOAM -parallel (each processor's parcels, the reconstructed
#             fields and the summaries); its control changes D12 by 0.1%
#   restart   full, restarted from OpenFOAM's 0.5 s output
#
# Must-fail control: full with the diffusivity D12 changed by 0.1% in the
# VelaCFD copy; it must FAIL. (Not the activation energy: at these parcel
# temperatures the rate is diffusion-limited, and Ea + 0.1% moves the
# parcels by only 4e-10.)
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/heterogeneous_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: heterogeneous_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingHeterogenousParcelFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (reactingHeterogenousParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CLOUD_TOL:-1e-9}
CLOUD=reactingCloud1
PARCEL_FIELDS=T,Cp,mass0,F0,YFe3O4,YFe2O3,rho,UTurb,tTurb,nParticle

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingHeterogenousParcelFoam/rectangularDuct" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/reactingHeterogenousParcelFoam/rectangularDuct"
echo "== OpenFOAM: $(command -v reactingHeterogenousParcelFoam), tutorial: $TUT, work dir: $WORK"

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

base=$WORK/base
rm -rf "${base:?}"
mkdir "$base"
cp -r "$TUT/0" "$TUT/constant" "$TUT/system" "$base/"
chmod -R u+w "$base"
edit "$base/system/blockMeshDict" "s.replace('(100 40 10)', '(30 8 4)')"
cd_=$base/system/controlDict
edit "$cd_" "re.sub(r'\nendTime\s+[^;]+;', '\nendTime 1;', s)"
edit "$cd_" "re.sub(r'\ndeltaT\s+[^;]+;', '\ndeltaT 0.02;', s)"
edit "$cd_" "re.sub(r'\nwriteControl\s+[^;]+;', '\nwriteControl timeStep;', s)"
edit "$cd_" "re.sub(r'\nwriteInterval\s+[^;]+;', '\nwriteInterval 25;', s)"
edit "$cd_" "re.sub(r'\nwriteFormat\s+[^;]+;', '\nwriteFormat ascii;', s)"
edit "$cd_" "re.sub(r'\nwritePrecision\s+[^;]+;', '\nwritePrecision 15;', s)"
edit "$cd_" "re.sub(r'\nadjustTimeStep\s+[^;]+;', '\nadjustTimeStep no;', s)"
fs=$base/system/fvSolution
edit "$fs" "re.sub(r'solver\s+GAMG;', 'solver PCG; preconditioner DIC;', s)"
edit "$fs" "re.sub(r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU;', s)"
edit "$fs" "re.sub(r'smoother\s+\w+;', '', s)"
edit "$fs" "re.sub(r'tolerance\s+[^;]+;', 'tolerance 1e-14;', s)"
edit "$fs" "re.sub(r'relTol\s+[^;]+;', 'relTol 0;', s)"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }

copyCase() {  # from-dir to-name
    rm -rf "${WORK:?}/${2:?}"
    mkdir "$WORK/$2"
    cp -r "$1/0" "$1/constant" "$1/system" "$WORK/$2/"
}
copyCase "$base" full
copyCase "$base" shrink
props=$WORK/shrink/constant/${CLOUD}Properties
edit "$props" "re.sub(r'(\n\s*constantVolume\s+)true;', r'\g<1>false;', s)"
edit "$props" "re.sub(r'(\n\s*hRetentionCoeff\s+)0;', r'\g<1>0.5;', s)"
for c in full shrink; do
    copyCase "$WORK/$c" "${c}_vela"
done
copyCase "$WORK/full" control
edit "$WORK/control/constant/${CLOUD}Properties" "re.sub(r'(\n\s*D12\s+)2.724e-4;', r'\g<1>2.726724e-4;', s)"

fail=0
runOF() {
    (cd "$1" && reactingHeterogenousParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# Cloud source fields (UTrans, UCoeff, hsTrans, hsCoeff, rhoTrans_<specie>),
# each to a tolerance relative to its largest value.
compareSources() {  # of-time-dir vela-time-dir tol
    python3 - "$1" "$2" "$3" "$CLOUD" <<'PY'
import glob, os, re, sys
def read(p):
    s = open(p).read()
    s = s[s.index("value"):]
    m = re.match(r"value\s+uniform\s+\(?([^;()]+)\)?;", s)
    if m:
        return [float(x) for x in m.group(1).split()], True
    body = s[s.index("(") + 1:s.rindex(")")]
    return [float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", body)], False
names = sorted(os.path.basename(p) for p in glob.glob(sys.argv[1] + "/" + sys.argv[4] + ":*"))
worst = 0.0
for n in names:
    (a, ua), (b, ub) = read(sys.argv[1] + "/" + n), read(sys.argv[2] + "/" + n)
    if ua and not ub:
        a = a * (len(b) // len(a))
    if ub and not ua:
        b = b * (len(a) // len(b))
    if len(a) != len(b):
        sys.exit("%s: %d vs %d values" % (n, len(a), len(b)))
    scale = max([abs(x) for x in a] + [1e-300])
    d = max(abs(x - y) for x, y in zip(a, b)) / scale
    tol = float(sys.argv[3])
    print("source %-28s max difference %.3e of its largest value %.3e (tolerance %g)" % (n, d, scale, tol))
    worst = max(worst, d / tol)
if not names:
    sys.exit("no cloud source fields in " + sys.argv[1])
sys.exit(0 if worst <= 1 else 1)
PY
}
# The surface reaction mass of the cloud's OutputProperties.
compareReactionMass() {  # of-time-dir vela-time-dir tol
    python3 - "$1/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties" \
        "$2/uniform/lagrangian/$CLOUD/${CLOUD}OutputProperties" "$3" <<'PY'
import re, sys
def mass(p):
    m = re.search(r"heterogeneousReactionModel\s*\{\s*mass\s+([^;]+);", open(p).read())
    if not m:
        sys.exit(p + ": no heterogeneousReactionModel mass")
    return float(m.group(1))
a, b = mass(sys.argv[1]), mass(sys.argv[2])
d = abs(a - b) / max(abs(a), 1e-300)
print("heterogeneousReactionModel mass %.15g vs %.15g (relative %.3e)" % (a, b, d))
sys.exit(0 if d <= float(sys.argv[3]) else 1)
PY
}
compareCase() {  # name of-name times...
    local name=$1 of=$2 ok=1 t
    shift 2
    for t in "$@"; do
        echo "-- $name, t = $t"
        local A=$WORK/$of/$t B=$WORK/${name}_vela/$t
        python3 "$COMPARE" "$A/lagrangian/$CLOUD" "$B/lagrangian/$CLOUD" "$TOL" || ok=0
        python3 "$COMPARE" "$A/lagrangian/$CLOUD" "$B/lagrangian/$CLOUD" "$TOL" "$PARCEL_FIELDS" || ok=0
        python3 "$FIELDS" "$A" "$B" 1e-9 U T p p_rgh rho phi O2 N2 k omega nut alphat || ok=0
        compareSources "$A" "$B" 1e-8 || ok=0
        compareReactionMass "$A" "$B" 1e-12 || ok=0
    done
    python3 "$HERE/compare_cloud_log.py" "$WORK/$of/log.of" "$WORK/${name}_vela/log.vela" --tol 1e-9 || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

for c in full shrink; do
    runOF "$WORK/$c"
    runVela "$WORK/${c}_vela"
done
grep -q "^VelaCFD .* vela (reactingHeterogenousParcelFoam)" "$WORK/full_vela/log.vela" ||
    { echo "vela did not run reactingHeterogenousParcelFoam"; fail=1; }
grep -q "Mass transfer surface reaction  = -" "$WORK/full/log.of" ||
    { echo "full case: the parcels did not react in OpenFOAM"; fail=1; }
runVela "$WORK/control"

compareCase full full 0.5 1
compareCase shrink shrink 0.5 1

# Decomposed: the duct split across its inlet (patch injection and parcels
# crossing between the processors), compared with OpenFOAM -parallel parcel
# by parcel on each processor and in the reconstructed fields.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
for c in parallel parallel_vela control_parallel; do
    copyCase "$WORK/full" "$c"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (1 2 1); delta 0.001; }\n' \
        > "$WORK/$c/system/decomposeParDict"
    (cd "$WORK/$c" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed in $c"; exit 1; }
done
edit "$WORK/control_parallel/constant/${CLOUD}Properties" "re.sub(r'(\n\s*D12\s+)2.724e-4;', r'\g<1>2.726724e-4;', s)"
(cd "$WORK/parallel" && $MPIRUN -np 2 reactingHeterogenousParcelFoam -parallel > log.of 2>&1 < /dev/null &&
    reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed"; tail "$WORK/parallel/log.of"; exit 1; }
for c in parallel_vela control_parallel; do
    ($MPIRUN -np 2 "$BUILD/vela" -parallel -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 < /dev/null &&
        cd "$WORK/$c" && reconstructPar > log.reconstructPar 2>&1) ||
        { echo "vela -parallel failed in $c"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
grep -q "^nProcs : 2" "$WORK/parallel_vela/log.vela" || { echo "vela did not run on 2 processes"; fail=1; }
for p in 0 1; do
    echo "-- parallel, processor$p, t = 1"
    python3 "$COMPARE" "$WORK/parallel/processor$p/1/lagrangian/$CLOUD" \
        "$WORK/parallel_vela/processor$p/1/lagrangian/$CLOUD" "$TOL" "$PARCEL_FIELDS" || fail=1
done
compareCase parallel parallel 0.5 1
echo "-- control_parallel (D12 changed by 0.1%), must FAIL"
if python3 "$COMPARE" "$WORK/parallel/processor0/1/lagrangian/$CLOUD" \
    "$WORK/control_parallel/processor0/1/lagrangian/$CLOUD" "$TOL" "$PARCEL_FIELDS" >/dev/null &&
    python3 "$COMPARE" "$WORK/parallel/processor1/1/lagrangian/$CLOUD" \
        "$WORK/control_parallel/processor1/1/lagrangian/$CLOUD" "$TOL" "$PARCEL_FIELDS" >/dev/null; then
    echo "== control_parallel: the perturbed run PASSED the comparison: FAIL"
    fail=1
else
    echo "== control_parallel: detected (as it must be)"
fi

# Restart from OpenFOAM's 0.5 s output.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/${c:?}"
    mkdir "$WORK/$c"
    cp -r "$WORK/full/0" "$WORK/full/0.5" "$WORK/full/constant" "$WORK/full/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart restart 1

echo "-- must-fail control (D12 changed by 0.1%)"
if python3 "$COMPARE" "$WORK/full/1/lagrangian/$CLOUD" "$WORK/control/1/lagrangian/$CLOUD" "$TOL" \
    "$PARCEL_FIELDS" >/dev/null; then
    echo "== control: the perturbed run PASSED the comparison (the gate cannot detect a change): FAIL"
    fail=1
else
    echo "== control: detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== reactingHeterogenousParcelFoam validation: PASS" ||
    { echo "== reactingHeterogenousParcelFoam validation: FAIL"; exit 1; }
