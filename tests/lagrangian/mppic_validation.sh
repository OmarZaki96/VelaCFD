#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of MPPICFoam: VelaCFD against a real OpenFOAM installation
# on two MPPICFoam tutorials:
#   Goldschmidt  24750 glass beads fluidised by air: coupled cloud, dual
#                averaging, explicit packing with HarrisCrighton stress and
#                absolute correction limiting, stochastic isotropy,
#                PlessisMasliyahDrag, local rebound on every patch
#   column       2891 parcels settling in a column: implicit packing (the
#                volume-fraction equation, with gravity and limiting),
#                stochastic isotropy, ErgunWenYuDrag, symmetry sides
#
# The linear solvers are tightened in both codes, as in dpm_validation.sh.
# Everything else is the tutorials as they are. VelaCFD draws the isotropy
# model's random numbers from OpenFOAM's generator in OpenFOAM's order, so
# the runs can be compared parcel by parcel; but the MPPIC corrections are
# discontinuous (the packing model acts only where a parcel moves up the
# volume-fraction gradient, the limiter and the random draws switch), so a
# round-off difference eventually flips one of them: OpenFOAM's own runs
# with the particle density changed by 1e-9 differ by 1e-4 in single parcel
# velocities after 6 steps. Hence:
#
#   exact        6 steps (to 0.0012 s): the cloud summary of every step to
#                1e-9 and, at 0.0012 s, every parcel (matched by origId) to
#                1e-8 and the fields U.air, p, alpha.air and phi.air to 1e-9
#   restart      OpenFOAM and VelaCFD both continue VelaCFD's 0.0006 s output
#                (carrier, parcels and UCorrect; the random stream restarts
#                from its seed in both) to 0.0012 s and must agree to 1e-9
#   column       exact for 1250 steps (to 0.25 s; the corrections do not
#                switch there): the cloud summary of every step to 1e-9 and,
#                at 0.25 s, every parcel and the carrier fields to 1e-9; and
#                a restart from VelaCFD's 0.125 s output in both codes (the
#                packing equation's old volume fraction restarts from zero in
#                both)
#   injection    the column with two patchInjection models added on its top
#                (normal and fixed sizes, one starting late) and
#                cellValueSourceCorrection on: the injectors draw from the
#                cloud's random stream in OpenFOAM's order and the parcels
#                move one after the other, so this too is exact for 1250
#                steps (summary, parcel counts and masses per injector,
#                every parcel and the carrier at 0.25 s), and on restart
#                from VelaCFD's 0.125 s output
#   statistical  at 0.05 ... 0.25 s, bulk statistics of the cloud (heights
#                along z) within 3x OpenFOAM's own scatter (two more
#                OpenFOAM runs with the particle density changed by 1e-9)
#                plus a tenth of compare_cloud_stats.py's default floor; one of the
#                16 statistics per time may overrun its band, since the
#                scatter comes from only two runs
# Must-fail control: VelaCFD with the air viscosity raised by 20% must fall
# outside the statistical bands.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/mppic_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: mppic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v MPPICFoam >/dev/null || { echo "OpenFOAM is not sourced (MPPICFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/MPPICFoam/Goldschmidt" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/MPPICFoam"
echo "== OpenFOAM: $(command -v MPPICFoam), tutorials: $TUT, work dir: $WORK"

edit() {  # file python-expression-on-s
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

prepare() {  # tutorial -> $WORK/<tutorial>, meshed, ascii output, tight solvers
    local b="$WORK/$1"
    rm -rf "${b:?}"
    cp -r "$TUT/$1" "$b"
    chmod -R u+w "$b"
    rm -rf "$b"/log.* "$b"/[1-9]* "$b"/0.[0-9]* "$b/constant/polyMesh"
    (cd "$b" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
    edit "$b/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
    edit "$b/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
    edit "$b/system/fvSolution" "re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-14;', s)"
    edit "$b/system/fvSolution" "re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)"
    edit "$b/system/fvSolution" "s.replace('solver          GAMG;', 'solver          PCG;').replace('smoother        GaussSeidel;', 'preconditioner  DIC;\n        maxIter         2000;')"
}
uses() {  # case text...
    local c=$1
    shift
    for m in "$@"; do
        grep -q "$m" "$WORK/$c/constant/kinematicCloudProperties" || { echo "the $c tutorial does not use $m"; exit 1; }
    done
}
prepare Goldschmidt
prepare column
base="$WORK/Goldschmidt"
uses Goldschmidt "packingModel explicit;" "isotropyModel stochastic;" "averagingMethod dual;" "PlessisMasliyahDrag" \
    "type HarrisCrighton;" "type absolute;"
uses column "packingModel implicit;" "applyGravity true;" "applyLimiting true;" "isotropyModel stochastic;"
grep -q "^nu  *1.568e-05;" "$base/constant/transportProperties" || { echo "unexpected air viscosity"; exit 1; }

mk() {  # name endTime writeInterval [tutorial]
    rm -rf "${WORK:?}/${1:?}"
    cp -r "$WORK/${4:-Goldschmidt}" "$WORK/$1"
    edit "$WORK/$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$WORK/$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $3;', s)"
}
STATS="0.05 0.1 0.15 0.2 0.25"
mk of_exact 0.0012 0.0006
mk vela_exact 0.0012 0.0006
mk of 0.25 0.05
mk of_up 0.25 0.05
mk of_down 0.25 0.05
mk vela 0.25 0.05
mk vela_control 0.25 0.05
mk of_col 0.25 0.125 column
mk vela_col 0.25 0.125 column
# The column with two patch injectors, cellValueSourceCorrection and a
# kEqn LES carrier (the phase model: alpha-weighted k equation, divU from
# phi.air, nut in the stress, wall functions on top and bottom).
rm -rf "${WORK:?}/colinj"
cp -r "$WORK/column" "$WORK/colinj"
cat > "$WORK/colinj/constant/turbulenceProperties.air" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; location "constant"; object turbulenceProperties.air; }
simulationType LES;
LES { LESModel kEqn; turbulence on; printCoeffs on; delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }
EOF2
for f in k nut; do
    if [ $f = k ]; then dim="[0 2 -2 0 0 0 0]"; v=1e-3; wall=kqRWallFunction; else dim="[0 2 -1 0 0 0 0]"; v=0; wall=nutkWallFunction; fi
    cat > "$WORK/colinj/0/$f.air" <<EOF2
FoamFile { version 2.0; format ascii; class volScalarField; object $f.air; }
dimensions $dim;
internalField uniform $v;
boundaryField
{
    sides { type symmetry; }
    "(top|bottom)" { type $wall; value uniform $v; }
}
EOF2
done
edit "$WORK/colinj/system/fvSchemes" "s.replace('div(phiGByA,kinematicCloud:alpha) Gauss linear;', \
    'div(phiGByA,kinematicCloud:alpha) Gauss linear;\n    div(alphaPhi.air,k.air) Gauss limitedLinear 1;')"
edit "$WORK/colinj/system/fvSolution" "re.sub(r'\n    U\.air(Final)?\n', lambda m: '\n    \"(U|k).air' + (m.group(1) or '') + '\"\n', s)"
edit "$WORK/colinj/constant/kinematicCloudProperties" \
    "s.replace('cellValueSourceCorrection off;', 'cellValueSourceCorrection on;')"
python3 - "$WORK/colinj/constant/kinematicCloudProperties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
def injector(name, U0, nParticle, rate, size, soi):
    return f"""
        {name}
        {{
            type            patchInjection;
            parcelBasisType fixed;
            patch           top;
            U0              {U0};
            nParticle       {nParticle};
            parcelsPerSecond {rate};
            sizeDistribution
            {{
{size}
            }}
            flowRateProfile constant 1;
            massTotal       0;
            SOI             {soi};
            duration        0.5;
        }}
"""
normal = """                type        normal;
                normalDistribution
                {
                    expectation 300e-6;
                    variance    25e-6;
                    minValue    250e-6;
                    maxValue    350e-6;
                }"""
fixed = """                type        fixedValue;
                fixedValueDistribution
                {
                    value   0.0002;
                }"""
extra = injector("model2", "(0 0 -0.2)", 40, 21234.5, normal, 0.001) + \
    injector("model3", "(0.01 0 -0.1)", 25, 7777, fixed, 0)
key = "    injectionModels\n    {\n"
i = s.index(key) + len(key)
depth, j = 1, i
while depth:  # the end of injectionModels
    depth += {"{": 1, "}": -1}.get(s[j], 0)
    j += 1
s = s[:j - 1] + extra.lstrip("\n").replace("        model2", "\n        model2", 1) + "    " + s[j - 1:]
open(p, "w").write(s)
PY
mk of_inj 0.25 0.125 colinj
mk vela_inj 0.25 0.125 colinj
# The column with 3 outer correctors and relaxation (the tutorial has none):
# UcEqn.relax() takes the cloud's implicit drag in its diagonal, p.relax()
# blends p from the outer corrector's start, and Uc is reconstructed from
# pEqn.flux() evaluated again with the RELAXED p.
for c in of_rlx vela_rlx; do
    mk $c 0.002 0.002 column
    edit "$WORK/$c/system/fvSolution" "re.sub(r'nOuterCorrectors\s+1;', 'nOuterCorrectors 3;', s)"
    edit "$WORK/$c/system/fvSolution" "re.sub(r'relaxationFactors\s*\{\s*\}', 'relaxationFactors { fields { p 0.7; } equations { U.air 0.7; } }', s)"
done
edit "$WORK/of_up/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)2526;', r'rho0\g<1>2526.0000025;', s)"
edit "$WORK/of_down/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)2526;', r'rho0\g<1>2525.9999975;', s)"
edit "$WORK/vela_control/constant/transportProperties" "re.sub(r'\nnu(\s+)1.568e-05;', r'\nnu\g<1>1.8816e-05;', s)"

# OpenFOAM runs in parallel, then VelaCFD's (two at a time, two threads
# each, so the CPU backend's threads are not oversubscribed).
pids=()
for c in of_exact of of_up of_down of_col of_inj of_rlx; do
    (cd "$WORK/$c" && MPPICFoam > log.of 2>&1) &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "OpenFOAM failed"; tail "$WORK"/of*/log.of; exit 1; }; done
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
for c in vela_exact vela_col vela_inj vela_rlx; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 ||
        { echo "vela failed"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
pids=()
for c in vela vela_control; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p" || { echo "vela failed"; tail -20 "$WORK"/vela*/log.vela; exit 1; }; done
grep Timing "$WORK/vela/log.vela" || true

fail=0
echo "-- exact part: cloud summary of every step to 0.0012 s"
python3 "$HERE/compare_cloud_log.py" "$WORK/of_exact/log.of" "$WORK/vela_exact/log.vela" --min-steps 6 || fail=1
echo "-- exact part: every parcel and the carrier at 0.0012 s"
python3 "$HERE/compare_cloud.py" "$WORK/of_exact/0.0012/lagrangian/kinematicCloud" \
    "$WORK/vela_exact/0.0012/lagrangian/kinematicCloud" 1e-8 || fail=1
python3 "$SOLVERS/compare_fields.py" "$WORK/vela_exact/0.0012" "$WORK/of_exact/0.0012" 1e-9 \
    U.air p alpha.air phi.air || fail=1

echo "-- column with outer correctors and relaxation: every parcel and the carrier at 0.002 s"
python3 "$HERE/compare_cloud.py" "$WORK/of_rlx/0.002/lagrangian/kinematicCloud" \
    "$WORK/vela_rlx/0.002/lagrangian/kinematicCloud" 1e-9 || fail=1
python3 "$SOLVERS/compare_fields.py" "$WORK/vela_rlx/0.002" "$WORK/of_rlx/0.002" 1e-9 U.air p alpha.air || fail=1

echo "-- restart: OpenFOAM and VelaCFD continue VelaCFD's 0.0006 s output to 0.0012 s"
for c in of_restart vela_restart; do
    rm -rf "${WORK:?}/${c:?}"
    mkdir "$WORK/$c"
    cp -r "$WORK/vela_exact/0" "$WORK/vela_exact/0.0006" "$WORK/vela_exact/constant" "$WORK/vela_exact/system" \
        "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
(cd "$WORK/of_restart" && MPPICFoam > log.of 2>&1) || { echo "OpenFOAM restart failed"; tail "$WORK/of_restart/log.of"; exit 1; }
"$BUILD/vela" -strict -case "$WORK/vela_restart" > "$WORK/vela_restart/log.vela" 2>&1 ||
    { echo "vela restart failed"; tail -20 "$WORK/vela_restart/log.vela"; exit 1; }
python3 "$HERE/compare_cloud_log.py" "$WORK/of_restart/log.of" "$WORK/vela_restart/log.vela" --min-steps 3 || fail=1

echo "-- column: cloud summary of every step to 0.25 s, every parcel and the carrier at 0.25 s"
python3 "$HERE/compare_cloud_log.py" "$WORK/of_col/log.of" "$WORK/vela_col/log.vela" --min-steps 1250 || fail=1
python3 "$HERE/compare_cloud.py" "$WORK/of_col/0.25/lagrangian/kinematicCloud" \
    "$WORK/vela_col/0.25/lagrangian/kinematicCloud" 1e-9 || fail=1
python3 "$SOLVERS/compare_fields.py" "$WORK/vela_col/0.25" "$WORK/of_col/0.25" 1e-9 U.air p alpha.air phi.air || fail=1
echo "-- column restart: OpenFOAM and VelaCFD continue VelaCFD's 0.125 s output to 0.25 s"
for c in of_col_restart vela_col_restart; do
    rm -rf "${WORK:?}/${c:?}"
    mkdir "$WORK/$c"
    cp -r "$WORK/vela_col/0" "$WORK/vela_col/0.125" "$WORK/vela_col/constant" "$WORK/vela_col/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
(cd "$WORK/of_col_restart" && MPPICFoam > log.of 2>&1) ||
    { echo "OpenFOAM restart failed"; tail "$WORK/of_col_restart/log.of"; exit 1; }
"$BUILD/vela" -strict -case "$WORK/vela_col_restart" > "$WORK/vela_col_restart/log.vela" 2>&1 ||
    { echo "vela restart failed"; tail -20 "$WORK/vela_col_restart/log.vela"; exit 1; }
python3 "$HERE/compare_cloud_log.py" "$WORK/of_col_restart/log.of" "$WORK/vela_col_restart/log.vela" \
    --min-steps 625 || fail=1

echo "-- patch injection: cloud summary of every step to 0.25 s, every parcel and the carrier at 0.25 s"
python3 "$HERE/compare_cloud_log.py" "$WORK/of_inj/log.of" "$WORK/vela_inj/log.vela" --min-steps 1250 || fail=1
python3 "$HERE/compare_cloud.py" "$WORK/of_inj/0.25/lagrangian/kinematicCloud" \
    "$WORK/vela_inj/0.25/lagrangian/kinematicCloud" 1e-9 || fail=1
python3 "$SOLVERS/compare_fields.py" "$WORK/vela_inj/0.25" "$WORK/of_inj/0.25" 1e-9 U.air p alpha.air phi.air \
    k.air nut.air || fail=1
echo "-- patch injection restart: OpenFOAM and VelaCFD continue VelaCFD's 0.125 s output to 0.25 s"
for c in of_inj_restart vela_inj_restart; do
    rm -rf "${WORK:?}/${c:?}"
    mkdir "$WORK/$c"
    cp -r "$WORK/vela_inj/0" "$WORK/vela_inj/0.125" "$WORK/vela_inj/constant" "$WORK/vela_inj/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
(cd "$WORK/of_inj_restart" && MPPICFoam > log.of 2>&1) ||
    { echo "OpenFOAM restart failed"; tail "$WORK/of_inj_restart/log.of"; exit 1; }
"$BUILD/vela" -strict -case "$WORK/vela_inj_restart" > "$WORK/vela_inj_restart/log.vela" 2>&1 ||
    { echo "vela restart failed"; tail -20 "$WORK/vela_inj_restart/log.vela"; exit 1; }
python3 "$HERE/compare_cloud_log.py" "$WORK/of_inj_restart/log.of" "$WORK/vela_inj_restart/log.vela" \
    --min-steps 625 || fail=1

for t in $STATS; do
    echo "-- statistical part, t = $t"
    python3 "$HERE/compare_cloud_stats.py" "$WORK/vela/$t/lagrangian/kinematicCloud" \
        "$WORK/of/$t/lagrangian/kinematicCloud" "$WORK/of_up/$t/lagrangian/kinematicCloud" \
        "$WORK/of_down/$t/lagrangian/kinematicCloud" --up z --floor 0.1 --allow-outside 1 || fail=1
done

echo "-- must-fail control (air viscosity 1.568e-5 -> 1.8816e-5)"
detected=0
for t in $STATS; do
    if ! python3 "$HERE/compare_cloud_stats.py" "$WORK/vela_control/$t/lagrangian/kinematicCloud" \
        "$WORK/of/$t/lagrangian/kinematicCloud" "$WORK/of_up/$t/lagrangian/kinematicCloud" \
        "$WORK/of_down/$t/lagrangian/kinematicCloud" --up z --floor 0.1 --allow-outside 1 > "$WORK/control_$t.txt"; then
        echo "t = $t: outside the bands: $(grep -c OUTSIDE "$WORK/control_$t.txt") statistics"
        detected=1
    fi
done
if [ "$detected" = 1 ]; then
    echo "== control: detected (as it must be)"
else
    echo "== control: the perturbed run PASSED every statistical comparison (the gate cannot detect a change): FAIL"
    fail=1
fi

[ "$fail" = 0 ] && echo "== MPPICFoam validation: PASS" || { echo "== MPPICFoam validation: FAIL"; exit 1; }
