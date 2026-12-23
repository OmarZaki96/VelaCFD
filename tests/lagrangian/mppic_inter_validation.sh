#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of MPPICInterFoam (VOF water/air carrying an MPPIC
# cloud): VelaCFD (the `vela` command) against a real OpenFOAM
# installation, on the twoPhasePachuka tutorial's physics: its fluids,
# kEpsilon phase model, cloud (WenYuDrag, gravity, the interface force,
# patchInjection through the inlet, localInteraction, implicit packing,
# relaxation damping, stochastic isotropy, dual averaging) and boundary
# conditions. The tutorial's curved mesh diverges in OpenFOAM v1912 itself
# within two steps, so the case is built on an axis-aligned box of the
# same size (22 x 22 x 66 cm, 11 x 11 x 33 cells; base and side walls,
# outlet on top, the inlet made from one base face by the tutorial's
# topoSet and createPatch). Every linear solver converges to 1e-14 and the
# time step is fixed at 1 ms.
#
#   level      the tutorial's water level (0.58 m), 50 steps: the cloud
#              summary of every step to 1e-8, every parcel (matched by
#              origId) to 1e-8 and the carrier fields (U, p_rgh, p,
#              alpha.water, phi, k, epsilon, nut, alphac) to 1e-7
#   interface  water only up to 0.025 m, so the parcels cross the interface
#              and feel the interface force, 200 steps: the same
#              comparisons (cloud summary to 1e-7)
#   restart    the interface case restarted from OpenFOAM's 0.1 s output in
#              both codes, to 0.2 s (the time index continues from
#              uniform/time, which decides when alphac's old level is
#              refreshed)
#   parallel   the interface case on 2 processors (split across y, parcels
#              on both), against OpenFOAM -parallel: summaries, each
#              processor's parcels and the reconstructed fields
# (Typical: 1e-9 in the fields, 1e-15 in the parcels.)
#
# Must-fail controls (VelaCFD copies): the interface force coefficient
# C -10 -> -10.01 on the interface case and the parcel density 1200 -> 1201
# on the level case; their field comparisons must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/mppic_inter_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: mppic_inter_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v MPPICInterFoam >/dev/null || { echo "OpenFOAM is not sourced (MPPICInterFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/MPPICInterFoam/twoPhasePachuka" ]; then
        TUT=$d/multiphase/MPPICInterFoam/twoPhasePachuka
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v MPPICInterFoam), tutorial: $TUT, work dir: $WORK"

edit() {  # edit <file> <python expression of s>
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s = eval(expr)
open(p, "w").write(s)
PY
}

# mk <dir> <endTime> <writeInterval> <water level>: the box case.
mk() {
    local d="$WORK/$1"
    rm -rf "${d:?}"
    cp -r "$TUT" "$d"
    chmod -R u+w "$d"
    rm -rf "${d:?}"/log.* "$d/constant/polyMesh"
    cat > "$d/system/blockMeshDict" <<'BM'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.01;
vertices ( (-11 -11 0) (11 -11 0) (11 11 0) (-11 11 0) (-11 -11 66) (11 -11 66) (11 11 66) (-11 11 66) );
blocks ( hex (0 1 2 3 4 5 6 7) (11 11 33) simpleGrading (1 1 1) );
boundary
(
    base { type wall; faces ((0 3 2 1)); }
    outlet { type patch; faces ((4 5 6 7)); }
    walls { type wall; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)); }
);
BM
    python3 - "$d" "$2" "$3" "$4" <<'PY'
import re, sys
d, end, wi, level = sys.argv[1:5]
p = d + "/system/controlDict"; s = open(p).read()
for k, v in (("endTime", end), ("deltaT", "0.001"), ("writeInterval", wi), ("writeControl", "runTime"),
             ("adjustTimeStep", "no"), ("writePrecision", "17")):
    s = re.sub(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
s = re.sub(r"\nfunctions\s*\{.*", "\n", s, flags=re.S)
open(p, "w").write(s)
p = d + "/system/fvSolution"; s = open(p).read()
s = s[:s.index("solvers")] + """solvers
{
    "alpha.water.*"
    {
        nAlphaCorr 2; nAlphaSubCycles 2; cAlpha 1; MULESCorr yes; nLimiterIter 10;
        solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000;
    }
    "(U|k|epsilon).*"
    {
        solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000;
    }
    // After "(U|k|epsilon).*", which matches kinematicCloud:alpha too (the
    // last matching pattern wins).
    "(pcorr.*|p_rgh.*|kinematicCloud:alpha)"
    {
        solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000;
    }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
}
relaxationFactors { equations { ".*" 1; } }
"""
open(p, "w").write(s)
p = d + "/system/setFieldsDict"; s = open(p).read()
s = s.replace("(1 1 0.58)", "(1 1 %s)" % level)
open(p, "w").write(s)
PY
    (
        cd "$d"
        blockMesh > log.blockMesh 2>&1
        cp 0/alpha.water.orig 0/alpha.water
        topoSet > log.topoSet 2>&1
        createPatch -overwrite > log.createPatch 2>&1
        setFields > log.setFields 2>&1
    ) || { echo "case set-up failed ($1)"; tail "$d"/log.*; exit 1; }
}

copy() {  # copy <from> <to> [time]: a VelaCFD copy of a prepared case
    rm -rf "${WORK:?}/${2:?}"
    mkdir "$WORK/$2"
    cp -r "$WORK/$1/constant" "$WORK/$1/system" "$WORK/$1/${3:-0}" "$WORK/$2/"
}

mk of_level 0.05 0.05 0.58
mk of_iface 0.2 0.1 0.025
copy of_level vela_level
copy of_iface vela_iface
copy of_level vela_ctl_rho
copy of_iface vela_ctl_c
edit "$WORK/vela_ctl_rho/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)1200;', r'rho0\g<1>1201;', s)"
edit "$WORK/vela_ctl_c/constant/kinematicCloudProperties" "re.sub(r'\n(\s+)C(\s+)-10;', r'\n\g<1>C\g<2>-10.01;', s)"
grep -q "1201;" "$WORK/vela_ctl_rho/constant/kinematicCloudProperties" || { echo "control edit failed"; exit 1; }
grep -q "\-10.01;" "$WORK/vela_ctl_c/constant/kinematicCloudProperties" || { echo "control edit failed"; exit 1; }

pids=()
for c in of_level of_iface; do
    (cd "$WORK/$c" && MPPICInterFoam > log.of 2>&1) &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "OpenFOAM failed"; tail "$WORK"/of*/log.of; exit 1; }; done
for c in of_restart vela_restart; do
    copy of_iface "$c" 0.1
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
(cd "$WORK/of_restart" && MPPICInterFoam > log.of 2>&1) ||
    { echo "OpenFOAM restart failed"; tail "$WORK/of_restart/log.of"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
for c in vela_level vela_iface vela_restart vela_ctl_rho vela_ctl_c; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 ||
        { echo "vela failed ($c)"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
grep Timing "$WORK/vela_iface/log.vela" || true

FIELDS="U p_rgh p alpha.water phi k epsilon nut alphac"
fail=0
check() {  # check <of> <vela> <time> <steps> <summary tol>
    python3 "$HERE/compare_cloud_log.py" "$WORK/$1/log.of" "$WORK/$2/log.vela" --min-steps "$4" --tol "$5" || fail=1
    python3 "$HERE/compare_cloud.py" "$WORK/$1/$3/lagrangian/kinematicCloud" \
        "$WORK/$2/$3/lagrangian/kinematicCloud" 1e-8 || fail=1
    # shellcheck disable=SC2086
    python3 "$SOLVERS/compare_fields.py" "$WORK/$2/$3" "$WORK/$1/$3" 1e-7 $FIELDS || fail=1
}
echo "-- level: 50 steps at the tutorial's water level"
check of_level vela_level 0.05 50 1e-8
echo "-- interface: 200 steps, the parcels crossing the interface"
check of_iface vela_iface 0.2 200 1e-7
echo "-- restart: both codes continue OpenFOAM's 0.1 s output to 0.2 s"
check of_restart vela_restart 0.2 100 1e-7

# Decomposed: the interface case on 2 processors split across y (parcels
# on both and crossing between them), against OpenFOAM -parallel.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
copy of_iface of_par
copy of_iface vela_par
copy of_iface vela_ctl_par
edit "$WORK/vela_ctl_par/constant/kinematicCloudProperties" "re.sub(r'\n(\s+)C(\s+)-10;', r'\n\g<1>C\g<2>-10.01;', s)"
for c in of_par vela_par vela_ctl_par; do
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (1 2 1); delta 0.001; }\n' \
        > "$WORK/$c/system/decomposeParDict"
    (cd "$WORK/$c" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed in $c"; exit 1; }
done
(cd "$WORK/of_par" && OMP_NUM_THREADS=1 $MPIRUN -np 2 MPPICInterFoam -parallel > log.of 2>&1 < /dev/null &&
    reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed"; tail "$WORK/of_par/log.of"; exit 1; }
for c in vela_par vela_ctl_par; do
    (OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 < /dev/null &&
        cd "$WORK/$c" && reconstructPar > log.reconstructPar 2>&1) ||
        { echo "vela -parallel failed ($c)"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
grep -q "^nProcs : 2" "$WORK/vela_par/log.vela" || { echo "vela did not run on 2 processes"; fail=1; }
echo "-- parallel: the interface case on 2 processors, against OpenFOAM -parallel"
python3 "$HERE/compare_cloud_log.py" "$WORK/of_par/log.of" "$WORK/vela_par/log.vela" --min-steps 200 --tol 1e-7 || fail=1
for p in 0 1; do
    [ -f "$WORK/of_par/processor$p/0.2/lagrangian/kinematicCloud/origId" ] ||
        { echo "processor$p has no parcels at 0.2 s"; fail=1; }
    python3 "$HERE/compare_cloud.py" "$WORK/of_par/processor$p/0.2/lagrangian/kinematicCloud" \
        "$WORK/vela_par/processor$p/0.2/lagrangian/kinematicCloud" 1e-8 || fail=1
done
# shellcheck disable=SC2086
python3 "$SOLVERS/compare_fields.py" "$WORK/vela_par/0.2" "$WORK/of_par/0.2" 1e-7 $FIELDS || fail=1

control() {  # control <of> <vela> <time> <what>
    # shellcheck disable=SC2086
    if python3 "$SOLVERS/compare_fields.py" "$WORK/$2/$3" "$WORK/$1/$3" 1e-7 $FIELDS > "$WORK/$2.txt"; then
        echo "== control ($4): the perturbed run PASSED (the gate cannot detect a change): FAIL"
        fail=1
    else
        echo "== control ($4): detected (as it must be)"
    fi
}
control of_iface vela_ctl_c 0.2 "interface force C -10 -> -10.01"
control of_level vela_ctl_rho 0.05 "parcel density 1200 -> 1201"
control of_par vela_ctl_par 0.2 "decomposed, interface force C -10 -> -10.01"

[ "$fail" = 0 ] && echo "== MPPICInterFoam validation: PASS" || { echo "== MPPICInterFoam validation: FAIL"; exit 1; }
