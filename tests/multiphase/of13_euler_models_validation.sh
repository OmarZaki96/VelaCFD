#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13 multiphaseEuler interfacial models found by a one-setting
# sweep, against OpenFOAM 13's own runs (tight solvers, upwind convection,
# 3 steps):
#   A bubbleColumnLaminar: TomiyamaKataokaZunSakaguchi drag (OpenFOAM 13's
#     form, no residualRe or residualEo) with the Tomiyama swarm
#     correction, Lamb virtual mass (Cvm from the
#     aspect ratio), spherical heat transfer (the dispersed phase's kappa),
#     hyperbolic blending, and nAlphaCorr 2 beside nCorrectors 1 (OpenFOAM
#     13 takes nCorrectors);
#   B Grossetete: Moraga lift, Frank wall lubrication, Gosman turbulent
#     dispersion (Ki nut_c/sigma alpha_d);
#   C fluidisedBedLaminar: Tenneti drag (no residualRe);
#   D B with MULESCorr (MULESCorrRelax 0.3, nCorrectors 2): the implicit
#     upwind predictor and its limited corrections, 2 steps; the relaxation
#     leaves the mapped inlet and inletOutlet outlet values alone, as
#     OpenFOAM's fixedValue and mixed patch fields ignore +=;
#   E A with faceMomentum and no virtual mass: the face-based momentum
#     corrector with blended drag (the hyperbolic blending's coefficients
#     interpolated to the faces), ending with p_rgh's conditions evaluated
#     on the final p_rgh, so the gas inlet's fixedFluxPressure value follows
#     the density update;
#   F A with local time stepping (localEuler; maxCo 0.002, maxDeltaT
#     0.02, minDeltaT 1e-4 clipping a third of the cells,
#     rDeltaTSmoothingCoeff 0.1) and nAlphaSubCycles 2: the cells' rDeltaT
#     (times 2 in the alpha sub-cycles) in MULES, the momentum and energy
#     equations, and interpolate(rDeltaT) in ddtCorr; rDeltaT itself is
#     compared too;
#   G B with faceMomentum: constant virtual mass, Moraga lift, Frank wall
#     lubrication and Gosman dispersion in the face corrector (the virtual
#     mass and force fluxes take the wedge patches' transformed values, and
#     the first old phase fraction takes the inletOutlet outlet's evaluated
#     values, as OpenFOAM 13 creates alpha's old level at the first
#     phase-fraction solution);
#   H E with A's Lamb virtual mass in the face corrector;
#   I mixerVessel2DMRF with faceMomentum: the MRF zone in the face
#     corrector (the old absolute fluxes in phiH and the virtual mass, U
#     from the absolute flux, Uf corrected);
#   J an OpenFOAM 14 bubbleColumnLaminar with Lain drag (OpenFOAM 14 adds
#     1.86e-15 Re^5.756 for 80 <= Re < 1500) and Gunn heat transfer
#     (OpenFOAM 13 and 14), against OpenFOAM 14's own run;
#   K an OpenFOAM 14 bubbleColumn with LaheyKEpsilon (the water; OpenFOAM
#     13/14 name the bubble epsilon coefficient C4, defaulting to C2) and
#     continuousGasKEpsilon (the air; nuEff's rhoEff from the pair's
#     virtual mass Cvm), against OpenFOAM 14's own run;
#   L an OpenFOAM 14 bubbleColumnLaminar with MULESCorr (nAlphaCorr 2) and
#     referencePhase water: the water's flux is zeroFixedValue on the
#     zero-velocity inlet, so OpenFOAM 14's alphaPhi = phi_ - ... leaves it
#     at its old value there, and limitCorr's *= leaves the corrections set
#     by == on those faces;
#   M an OpenFOAM 13 bubbleColumnLaminar with the backward ddt scheme
#     (nSubCycles 2, virtual mass with VmDdtCorrection), 4 steps: every
#     time derivative takes Euler weights while its field has a single old
#     level (OpenFOAM creates the old levels at the first ddt of the run, so
#     the first momentum and energy equations are Euler and the pressure
#     corrector's ddtCorr already backward), and the alpha sub-cycles set
#     the fractions' old-old level to their old one;
#   N M restarted at 0.01 from OpenFOAM 13's written fields: U_0, alpha_0,
#     p_rgh_0 (and p_0) give the old-old levels from the first step, the
#     densities, energies, kinetic energies and phase fluxes get theirs again
#     in the first step (phi.<phase>_0 is not read back); the written _0
#     fields are compared too.
# Each of these used to drop to the v1912 algorithm (and stop on its
# scheme names) or differ from OpenFOAM 13.
# OpenFOAM 13 is not in CI, so its fields are stored gzipped in
# tests/multiphase/data/of13EulerModels with the cases and meshes.
# Tolerance 1e-8 (Vela matches to 3e-9; OpenFOAM's own spread, a 1e-12
# mesh nudge, is 8e-10 for A and 1.4e-9 for C).
# Must-fail controls: A with the Lamb aspect ratio 0.7, B with Burns in
# place of Gosman, D with MULESCorrRelax 0.5, E with faceMomentum off and
# F with maxCo 0.0021, G with Cvm 0.55, H with the Lamb aspect ratio 0.7 and
# I with the zone turning at 66 rpm, J read as an OpenFOAM 13 case (no
# Lain term), J with RanzMarshall in place of Gunn, K with Lahey's C4 0
# (v1912's default), K with continuousGasKEpsilon's alphaInversion 0.75
# L read as an OpenFOAM 13 case, M with the Euler scheme and N without the
# old-level files
# must each FAIL against the references; A with linear
# blending that gives negative coefficients and B without fvSchemes
# wallDist must be refused, as OpenFOAM 13 refuses them, and A with
# Crank-Nicolson, on which OpenFOAM 13 itself stops (it used to run v1912's
# algorithm instead), and B with backward (phase turbulence models still
# take Euler weights) must be refused.
#
# Usage: tests/multiphase/of13_euler_models_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_euler_models_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_models_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerModels"
FIELDS="$HERE/../solvers/compare_fields.py"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
TOL=1e-8
# Per-case tolerance where the multicolour DIC/DILU order (GPU builds,
# VELA_NATURAL_DIC=0 on CPU) alone moves a field past TOL: L's reference
# phase velocity is 1.2e-8 off with it (2e-10 in OpenFOAM's natural
# order); its control is 1.8e-3 off.
declare -A CTOL=([L]=1e-7)
export VELA_SOLVER_SELECTION=exact

declare -A STORE END
STORE[A]="T.air T.water U.air U.water alpha.air alpha.water p p_rgh"
STORE[B]="T.gas T.liquid U.gas U.liquid alpha.gas alpha.liquid k.liquid nut.liquid omega.liquid p p_rgh"
STORE[C]="T.air T.particles U.air U.particles alpha.air alpha.particles alphat.particles nut.particles p p_rgh"
STORE[D]="${STORE[B]}"
STORE[E]="${STORE[A]}"
STORE[F]="${STORE[A]} rDeltaT"
STORE[G]="${STORE[B]}"
STORE[H]="${STORE[A]}"
STORE[I]="U.air U.mercury U.oil U.water alpha.air alpha.mercury alpha.oil alpha.water p p_rgh"
END[A]=0.015
END[B]=0.003
END[C]=0.0006
END[D]=0.002
END[E]=0.015
END[F]=0.015
END[G]=0.003
END[H]=0.015
END[I]=0.0003
STORE[J]="${STORE[A]}"
END[J]=0.015
STORE[K]="U.air U.water alpha.air alpha.water k.air k.water epsilon.air epsilon.water nut.air nut.water p p_rgh"
END[K]=0.015
STORE[L]="${STORE[A]}"
END[L]=0.015
STORE[M]="${STORE[A]}"
END[M]=0.02
STORE[N]="${STORE[A]} U.air_0 alpha.air_0 p_rgh_0"
END[N]=0.02

mk() {  # mk <case> <dir>
    rm -rf "${2:?}"
    mkdir -p "$2"
    tar -xzf "$REF/case$1.tar.gz" -C "$2"
}
run() {  # run <case> <dir>
    (cd "$2" && "$VELA" -strict > log.vela 2>&1) || { echo "vela failed ($1)"; tail -20 "$2/log.vela"; exit 1; }
}
compare() {  # compare <case> <dir>: 0 if it matches the reference
    local refDir=$WORK/ref_$1 f
    rm -rf "${refDir:?}"
    mkdir -p "$refDir"
    for f in ${STORE[$1]}; do gunzip -c "$REF/case$1.$f.gz" > "$refDir/$f"; done
    python3 "$FIELDS" "$2/${END[$1]}" "$refDir" "${CTOL[$1]:-$TOL}" ${STORE[$1]}
}
control() {  # control <label> <case> <dir>: the run must FAIL
    if compare "$2" "$3" > "$3/compare.log" 2>&1; then
        cat "$3/compare.log"
        echo "must-fail control PASSED: $1 matches the reference"
        fail=1
    else
        echo "PASS must-fail control ($1)"
    fi
}
refused() {  # refused <label> <dir> <pattern>: vela must stop with the pattern
    if (cd "$2" && "$VELA" -strict > log.vela 2>&1); then
        echo "FAIL $1: vela ran (OpenFOAM 13 refuses it)"
        fail=1
    elif grep -q "$3" "$2/log.vela"; then
        echo "PASS refused ($1)"
    else
        tail -5 "$2/log.vela"
        echo "FAIL $1: vela stopped without the expected message"
        fail=1
    fi
}

fail=0
for c in A B C D E F G H I J K L M N; do
    echo "== case $c"
    mk "$c" "$WORK/$c"
    run "$c" "$WORK/$c"
    if compare "$c" "$WORK/$c"; then echo "PASS case $c"; else
        echo "FAIL case $c"
        fail=1
    fi
done

d=$WORK/A_lamb07
mk A "$d"
sed -i 's/E0 *0.6;/E0 0.7;/' "$d/constant/momentumTransfer"
grep -q "E0 0.7;" "$d/constant/momentumTransfer"
run A "$d"
control "A with the Lamb aspect ratio 0.7" A "$d"

d=$WORK/B_burns
mk B "$d"
sed -i 's/type *Gosman;/type Burns;/' "$d/constant/momentumTransfer"
grep -q "type Burns;" "$d/constant/momentumTransfer"
run B "$d"
control "B with Burns dispersion" B "$d"

d=$WORK/D_relax05
mk D "$d"
sed -i 's/MULESCorrRelax *0.3;/MULESCorrRelax 0.5;/' "$d/system/fvSolution"
grep -q "MULESCorrRelax 0.5;" "$d/system/fvSolution"
run D "$d"
control "D with MULESCorrRelax 0.5" D "$d"

d=$WORK/E_cellMomentum
mk E "$d"
sed -i 's/faceMomentum *yes;/faceMomentum no;/' "$d/system/fvSolution"
grep -q "faceMomentum no;" "$d/system/fvSolution"
run E "$d"
control "E with faceMomentum off" E "$d"

d=$WORK/G_cvm055
mk G "$d"
sed -i 's/Cvm *0.5;/Cvm 0.55;/' "$d/constant/momentumTransfer"
grep -q "Cvm 0.55;" "$d/constant/momentumTransfer"
run G "$d"
control "G with Cvm 0.55" G "$d"

d=$WORK/H_lamb07
mk H "$d"
sed -i 's/E0 *0.6;/E0 0.7;/' "$d/constant/momentumTransfer"
grep -q "E0 0.7;" "$d/constant/momentumTransfer"
run H "$d"
control "H with the Lamb aspect ratio 0.7" H "$d"

d=$WORK/I_omega66
mk I "$d"
sed -i 's/omega *60 \[rpm\];/omega 66 [rpm];/' "$d/constant/MRFProperties"
grep -q "omega 66 \[rpm\];" "$d/constant/MRFProperties"
run I "$d"
control "I with the zone at 66 rpm" I "$d"
d=$WORK/J_of13
mk J "$d"
grep -rl "Version:  14" "$d" | xargs sed -i 's/Version:  14/Version:  13/'
grep -q "Version:  13" "$d/system/controlDict"
run J "$d"
control "J read as OpenFOAM 13 (no Lain term)" J "$d"
d=$WORK/J_ranz
mk J "$d"
sed -i 's/type *Gunn;/type RanzMarshall;/' "$d/constant/heatTransfer"
grep -q "type RanzMarshall;" "$d/constant/heatTransfer"
run J "$d"
control "J with RanzMarshall in place of Gunn" J "$d"
d=$WORK/K_c4
mk K "$d"
sed -i 's/model *LaheyKEpsilon;/model LaheyKEpsilon;\n    C4 0;/' "$d/constant/momentumTransport.water"
grep -q "C4 0;" "$d/constant/momentumTransport.water"
run K "$d"
control "K with Lahey's C4 0" K "$d"
d=$WORK/K_ainv
mk K "$d"
sed -i 's/model *continuousGasKEpsilon;/model continuousGasKEpsilon;\n    alphaInversion 0.75;/' "$d/constant/momentumTransport.air"
grep -q "alphaInversion 0.75;" "$d/constant/momentumTransport.air"
run K "$d"
control "K with continuousGasKEpsilon's alphaInversion 0.75" K "$d"
d=$WORK/L_of13
mk L "$d"
grep -rl "Version:  14" "$d" | xargs sed -i 's/Version:  14/Version:  13/'
grep -q "Version:  13" "$d/system/controlDict"
run L "$d"
control "L read as OpenFOAM 13" L "$d"

d=$WORK/M_euler
mk M "$d"
sed -i 's/^\( *default *\)backward;/\1Euler;/' "$d/system/fvSchemes"
grep -q "default *Euler;" "$d/system/fvSchemes"
run M "$d"
control "M with the Euler scheme" M "$d"
d=$WORK/N_noOld
mk N "$d"
rm -f "$d"/0.01/*_0
run N "$d"
control "N without the old-level files" N "$d"

d=$WORK/F_maxCo
mk F "$d"
sed -i 's/maxCo 0.002;/maxCo 0.0021;/' "$d/system/fvSolution"
grep -q "maxCo 0.0021;" "$d/system/fvSolution"
run F "$d"
control "F with maxCo 0.0021" F "$d"

d=$WORK/A_badLinear
mk A "$d"
python3 - "$d/constant/phaseProperties" <<'EOF'
import re, sys
p = sys.argv[1]
t = open(p).read()
t, n = re.subn(r'default\s*\{[^}]*\}', 'default { type linear; minFullyContinuousAlpha.air 0.7; '
               'minPartlyContinuousAlpha.air 0.2; minFullyContinuousAlpha.water 0.7; '
               'minPartlyContinuousAlpha.water 0.3; }', t, count=1)
assert n == 1
open(p, 'w').write(t)
EOF
refused "A with linear blending giving negative coefficients" "$d" "creates negative coefficients"

d=$WORK/B_noWallDist
mk B "$d"
python3 - "$d/system/fvSchemes" <<'EOF'
import re, sys
p = sys.argv[1]
t = open(p).read()
t, n = re.subn(r'\nwallDist\s*\{[^}]*\}', '\n', t, count=1)
assert n == 1
open(p, 'w').write(t)
EOF
refused "B without fvSchemes wallDist" "$d" "without a wallDist sub-dictionary"

d=$WORK/A_crankNicolson
mk A "$d"
sed -i 's/^\( *default *\)Euler;/\1CrankNicolson 0.9;/' "$d/system/fvSchemes"
grep -q "CrankNicolson 0.9;" "$d/system/fvSchemes"
refused "A with Crank-Nicolson (OpenFOAM 13 stops on it too)" "$d" "multiphaseEuler with Crank-Nicolson"

d=$WORK/B_backward
mk B "$d"
sed -i 's/^\( *default *\)Euler;/\1backward;/' "$d/system/fvSchemes"
grep -q "default *backward;" "$d/system/fvSchemes"
refused "B with backward (phase turbulence models)" "$d" "backward with phase turbulence models"
exit $fail
