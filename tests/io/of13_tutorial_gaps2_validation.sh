#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of more OpenFOAM 13 rules found by the OpenFOAM 13 tutorial
# sweep (tutorials that ran but did not match), against stored OpenFOAM 13
# results of coarsened tutorial meshes with tight linear solvers:
#   T3A            incompressibleFluid kOmegaSSTLM (one SIMPLE iteration):
#                  OpenFOAM 13 corrects ReThetat and gammaInt before k and
#                  omega (v1912 after); bound() force-assigns every patch
#                  max(max(psi_b, patchInternal*pos0(-psi_b)), min), so the
#                  plate's fixed k of 0 becomes the cell value; RAS kMin
#                  defaults to small (DBL_EPSILON);
#   diffuserIntake shockFluid kOmegaSST, 3 steps (upwind turbulence: the
#                  limitedLinear ties on the uniform start are round-off):
#                  one energy equation whose conductivity and non-orthogonal
#                  correction come from the fields before the update (also
#                  the momentum matrix and devTau's correction); vanAlbada
#                  clips r at 0;
#   ductSecondaryFlow incompressibleFluid LRR in a periodic duct with
#                  meanVelocityForce, 3 SIMPLE iterations: OpenFOAM 13's
#                  meanVelocityForce shifts the cells without re-evaluating
#                  U's boundary (the symmetryPlanes keep the values of the
#                  solve, seen by grad(U) in the stress production), and its
#                  adjustPhi counts cyclic fluxes (only processor patches
#                  are left out), so the extrapolated wall flux of
#                  fixedFluxExtrapolatedPressure is no fatal imbalance.
#   pitzDaily      fluid kEqn LES with backward ddt and a waveTransmissive
#                  outlet, 3 steps (turbulentInlet as fixedValue): OpenFOAM
#                  13's backward scheme is Euler only for a field's first
#                  ddt of the run's first step (deltaT0_ is great while the
#                  field has no old-old level, and every backward evaluation
#                  makes that level), so the later ddt(rho) of the pressure
#                  equation and the outer correctors are already backward;
#                  the advective condition's backward form makes it for p
#                  and U before their own ddt; LES kMin defaults to small
#                  (DBL_EPSILON).
#   lockExchange   multicomponentFluid, water and sludge (rhoConst,
#                  multicomponentMixture) in a closed tank, 5 backward steps
#                  (linear sludge convection: vanLeer ties on the sharp
#                  start are round-off): OpenFOAM 13 mixes rhoConst densities
#                  harmonically, rho = 1/sum(Y_i/rho_i) (v1912 by mass).
#   launderSharma  incompressibleFluid pitzDaily with LaunderSharmaKE on a
#                  coarse mesh, k 1 and epsilon 0.01 at the start, 3 steps:
#                  OpenFOAM 13 bounds epsilon by boundEpsilon (nut <=
#                  nutMaxCoeff nu) at the start of correctNut and after the
#                  epsilon solve, instead of v1912's epsilonMin.
#   motorBikeSA    incompressibleFluid motorBike (SpalartAllmaras, Spalding
#                  wall functions) on a coarse snappyHexMesh mesh, 3 SIMPLE
#                  iterations: the wall functions of SpalartAllmaras (and LES
#                  and the RSM paths) take OpenFOAM 13's nearWallDist (the
#                  wave distance of the wall cell), not v1912's per-face one.
#   elipsekkLOmega incompressibleFluid kkLOmega on a coarse elipse mesh
#                  (2000 cells), kt 1e-4, kl 1e-5 and omega 100 at the start
#                  so that lambdaT < Clambda y in most cells, 5 steps:
#                  OpenFOAM 13's fTaul adds rootVSmall to (lambdaEff
#                  Omega)^2 and the natural-transition part of nutl is
#                  C12 BetaTS ((lambdaEff/Clambda)^2 Omega)^2/nu (v1912:
#                  C12 BetaTS ReOmega y^2 Omega).
#   oscillatingBox isothermalFluid potentialFreeSurfaceOscillatingBox
#                  (rhoConst, waveSurfacePressure), 3 steps: OpenFOAM 13's
#                  isothermalFluid solves no energy equation (the case has
#                  no div(phi,e)); the thermo is corrected with the energy as
#                  read; waveSurfacePressure sets p_rgh = -rho_b (g & zeta)
#                  (v1912's kinematic form has no rho); zeta is a registered
#                  field, written with the others.
#   movingBox      isothermalFluid potentialFreeSurfaceMovingOscillatingBox
#                  (displacementLaplacian mover, oscillating floating object,
#                  correctPhi), 10 steps: the single-region OpenFOAM 13 module
#                  moves its mesh on the first PIMPLE iteration, then
#                  buoyancy::moveMesh (gh, ghf); correctBuoyantPressure makes
#                  phiHbyA relative after the fixedFluxPressure gradients and
#                  ends with correctRhoUf; zeta.oldTime() is zeta at the start
#                  of the step (also in the first step).
#   planarPoiseuille incompressibleFluid Maxwell laminar model between a wall
#                  and a symmetryPlane, translational cyclics left and right,
#                  1 step, U, sigma and the graphCell line (cellPoint): OpenFOAM
#                  13's volPointInterpolation sums the weights and weighted
#                  values of matched cyclic points over both sides (and takes
#                  the larger boundary factor), and puts no constraint on them.
#   hullWall       incompressibleVoF floatingObject (rigidBodyMotion cuboid)
#                  with an interfaceCompression alpha.water condition on the
#                  body whose file value is 0 where the body is in water
#                  (as setFields leaves it), 2 steps, natural-order DILU:
#                  OpenFOAM 13 evaluates interfaceCompression,
#                  pos0(alpha_P - 0.5), when the field is read, so the first
#                  rigid-body solve already sees water density on the wet
#                  faces (the file value was kept until the first update).
# Must-fail controls: T3A nu x1.01, diffuserIntake Cv 717 -> 724,
# ductSecondaryFlow nu x1.01, pitzDaily mu x1.01, lockExchange sludge rho
# 1000 -> 1001, launderSharma nu x1.01, motorBikeSA nu x1.01,
# elipsekkLOmega nu x1.01, oscillatingBox rho 1000 -> 1001, movingBox
# amplitude 0.05 -> 0.051, planarPoiseuille nu x1.01, hullWall water rho
# 998.2 -> 1008.
#
# Usage: tests/io/of13_tutorial_gaps2_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_tutorial_gaps2_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_tutorial_gaps2_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13TutorialGaps2"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_GAPS_TOL:-1e-7}
CASES=${VELA_OF13_GAPS_CASES:-T3A diffuserIntake ductSecondaryFlow pitzDaily lockExchange launderSharma motorBikeSA elipsekkLOmega oscillatingBox movingBox planarPoiseuille hullWall}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

refFields() {
    (cd "$DATA/$1/ref" && find . -name '*.gz' | sed 's|^\./||; s|\.gz$||' | sort)
}

# unpack <case> <dir>
unpack() {
    rm -rf "$2"; mkdir -p "$2"
    (cd "$DATA/$1/input" && find . -name '*.gz' | sed 's|^\./||') | while read -r f; do
        mkdir -p "$2/$(dirname "$f")"
        gunzip -c "$DATA/$1/input/$f" > "$2/${f%.gz}"
    done
}

control() {  # case dir: the must-fail change
    case $1 in
        T3A) sed -i 's/^nu  *1\.5e-5;/nu 1.515e-5;/' "$2/constant/physicalProperties" ;;
        diffuserIntake) sed -i 's/Cv  *717;/Cv 724;/' "$2/constant/physicalProperties" ;;
        ductSecondaryFlow) sed -i 's/^nu  *1e-6;/nu 1.01e-6;/' "$2/constant/physicalProperties" ;;
        pitzDaily) sed -i 's/mu  *1\.8e-05;/mu 1.818e-05;/' "$2/constant/physicalProperties" ;;
        lockExchange) sed -i 's/rho  *1000;/rho 1001;/' "$2/constant/physicalProperties" ;;
        launderSharma) sed -i 's/ 1e-05;/ 1.01e-05;/' "$2/constant/physicalProperties" ;;
        motorBikeSA) sed -i 's/ 1.5e-05;/ 1.515e-05;/' "$2/constant/physicalProperties" ;;
        planarPoiseuille) sed -i 's/ 0\.1; / 0.101; /' "$2/constant/physicalProperties" ;;
        oscillatingBox) sed -i 's/rho  *1000;/rho 1001;/' "$2/constant/physicalProperties" ;;
        hullWall) sed -i 's/^rho  *998\.2;/rho 1008;/' "$2/constant/physicalProperties.water" ;;
        movingBox) sed -i 's/(0 -0\.05 0)/(0 -0.051 0)/' "$2/0/pointDisplacement" ;;
        elipsekkLOmega) sed -i 's/ 1\.86e-05;/ 1.8786e-05;/' "$2/constant/physicalProperties" ;;
    esac
}

# compare <case> <dir>: 0 when every stored field matches
compare() {
    local t ok=0 r
    t=$(cat "$DATA/$1/endTime")
    r="$WORK/ref-$1"; rm -rf "$r"
    for f in $(refFields "$1"); do
        mkdir -p "$r/$(dirname "$f")"
        gunzip -c "$DATA/$1/ref/$f.gz" > "$r/$f"
    done
    for f in $(refFields "$1"); do
        local sub=${f%/*} name=${f##*/}
        [ "$sub" = "$f" ] && sub=.
        python3 "$FIELDS" "$2/$t/$sub" "$r/$sub" "$TOL" "$name" || ok=1
    done
    # Stored patch values ("<field> <patch>" per line of patchValues): the
    # free surface's zeta lives on the waveSurfacePressure patch only.
    if [ -f "$DATA/$1/patchValues" ]; then
        while read -r name patch; do
            python3 - "$2/$t/$name" "$r/$name" "$patch" "$TOL" <<'PY1' || ok=1
import re, sys
def values(p, patch):
    s = open(p).read()
    m = re.search(r'\n\s*' + re.escape(patch) + r'\s*\{(.*?)\n\s*\}', s[s.index('boundaryField'):], re.S)
    v = re.search(r'value\s+nonuniform\s+List<\w+>\s*\d+\s*\((.*)\)\s*;', m.group(1), re.S)
    return [float(x) for x in re.findall(r'[-+0-9.eE]+', v.group(1))]
a, b, tol = values(sys.argv[1], sys.argv[3]), values(sys.argv[2], sys.argv[3]), float(sys.argv[4])
if len(a) != len(b):
    sys.exit(sys.argv[3] + ": different sizes")
scale = max(abs(x) for x in b) or 1.0
d = max(abs(x - y) for x, y in zip(a, b))
print(f"  {sys.argv[3]} patch: max |diff| = {d:.3e} (max |ref| = {scale:.3e})")
if d > tol * scale and d > 1e-15:
    sys.exit("patch values: FAILED")
PY1
        done < "$DATA/$1/patchValues"
    fi
    # A stored graph (sets line): the sampled values, relative to their maximum.
    if [ -f "$DATA/$1/graph/line.xy.gz" ]; then
        gunzip -c "$DATA/$1/graph/line.xy.gz" > "$r/line.xy"
        python3 - "$2/postProcessing/graph/$t/line.xy" "$r/line.xy" "$TOL" <<'PY2' || ok=1
import sys
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.startswith('#')]
a, b, tol = rows(sys.argv[1]), rows(sys.argv[2]), float(sys.argv[3])
if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
    sys.exit("graph: different layout")
for j in range(len(b[0])):
    scale = max(abs(r[j]) for r in b) or 1.0
    d = max(abs(x[j] - y[j]) for x, y in zip(a, b))
    print(f"  graph column {j}: max |diff| = {d:.3e} (max |ref| = {scale:.3e})")
    if d > tol * scale and d > 1e-15:
        sys.exit("graph: FAILED")
PY2
    fi
    return $ok
}

solverArgs() { true; }

run() {  # case dir
    # shellcheck disable=SC2046
    # hullWall: OpenFOAM's natural-order DIC/DILU (the default multicolour
    # factorisation stops elsewhere within the tolerance).
    local natural=0
    [ "${1%-control}" = hullWall ] && natural=1
    (cd "$2" && VELA_NATURAL_DIC=$natural VELA_SOLVER_SELECTION=exact "$BUILD/vela" -case . $(solverArgs "${1%-control}") > log.vela 2>&1) ||
        { echo "FAIL: $1 did not run"; tail -20 "$2/log.vela"; return 1; }
}

status=0
for k in $CASES; do
    echo "== $k"
    unpack "$k" "$WORK/$k"
    run "$k" "$WORK/$k" || { status=1; continue; }
    if compare "$k" "$WORK/$k"; then echo "PASS: $k"; else echo "FAIL: $k"; status=1; fi
    unpack "$k" "$WORK/$k-control"
    control "$k" "$WORK/$k-control"
    run "$k-control" "$WORK/$k-control" || { status=1; continue; }
    if compare "$k" "$WORK/$k-control" > "$WORK/$k-control.cmp" 2>&1; then
        echo "FAIL: $k control matched the reference (gate cannot detect a change)"
        status=1
    else
        echo "PASS: $k control differs"
    fi
done
exit $status
