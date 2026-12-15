#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the cavitating two-phase VOF solver: VelaCFD (`vela`,
# interPhaseChangeFoam cases) against a real OpenFOAM interPhaseChangeFoam.
#
# The v1912 tutorial (cavitatingBullet) needs snappyHexMesh and diverges in
# OpenFOAM itself on any mesh coarse enough for CI, so the cases are a
# generated 2D water tank (0.1 x 0.2 m, 16 x 32 cells) whose open top is
# held at p = 1500 Pa, below pSat = 2300 Pa: the water boils near the top
# and the vapour condenses again lower down. It uses the tutorial's fluid
# properties, phase-change coefficients and schemes:
#   tankSchnerrSauer  closed bottom, semi-implicit MULES (2 correctors)
#   tankKunz          the same with the Kunz model
#   tankMerkle        the same with the Merkle model (strong vaporisation)
#   tankExplicit      explicit MULES with 2 alpha sub-cycles
#   tankPimple        momentum predictor, 2 outer correctors
#   inflow            0.5 m/s inflow through the bottom, slip walls, cAlpha
#                     compression with icAlpha 0.5
#   inflowExplicit    the same, explicit MULES
#   inflowRAS         the same with kOmegaSST and wall functions, 20 steps
#   inflowAdjustable  maxCo time-step control: the deltaT sequence must be
#                     identical
#   inflowMoving      inflow on a moving mesh with interPhaseChangeDyMFoam
#                     (solid-body oscillatingLinearMotion, 300 rad/s;
#                     correctPhi with pcorr), 20 steps
# The linear solvers are converged to 1e-13 (p_rgh with DIC-PCG), so that
# the comparison checks the discretisation and the algorithm rather than
# solver iteration paths.
#
# After the first time step every field (alpha.water, p_rgh, p, U, phi)
# must agree within 2e-6 of its largest reference value, later steps
# within 2e-5. alpha.water agrees to 1e-11 or better throughout; the
# others to about 1e-8 (Merkle 2e-6, omega and nut 5e-7), the level of the
# converged linear solves (Vela's DIC is a multicolour DILU, so iteration
# paths differ). The tanks start at rest, so the first step's phi is only
# ~1e-9.
# VelaCFD runs with -strict (no ignored or unread settings).
#
# Must-fail controls: each comparison is repeated with pSat raised by 0.1%
# in the VelaCFD copy, and that comparison must FAIL. A determinism gate
# runs tankSchnerrSauer twice with binary output and requires identical
# bytes; its control changes pSat by one unit in the last place and
# requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/phase_change_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: phase_change_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interPhaseChangeFoam >/dev/null || { echo "OpenFOAM is not sourced (interPhaseChangeFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
echo "== OpenFOAM: $(command -v interPhaseChangeFoam), work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }
alphaKey='"alpha.water.*"'

# tank dst model [inflow]: writes the case and its mesh.
tank() {
    rm -rf "$1"
    python3 - "$@" <<'PY'
# A 2D water tank, open top held at p = 1500 Pa (below pSat 2300).
import os, sys
dst, model = sys.argv[1], sys.argv[2]
inflow = len(sys.argv) > 3 and sys.argv[3] == "inflow"
H = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
def w(path, cls, obj, body):
    os.makedirs(os.path.dirname(os.path.join(dst, path)), exist_ok=True)
    open(os.path.join(dst, path), "w").write(H % (cls, obj) + body)
w("system/blockMeshDict", "dictionary", "blockMeshDict", """
convertToMeters 1;
vertices ((0 0 0) (0.1 0 0) (0.1 0.2 0) (0 0.2 0) (0 0 0.01) (0.1 0 0.01) (0.1 0.2 0.01) (0 0.2 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (16 32 1) simpleGrading (1 1 1));
boundary (
  walls { type wall; faces ((0 4 7 3) (2 6 5 1)); }
  bottom { type %s; faces ((1 5 4 0)); }
  atmosphere { type patch; faces ((3 7 6 2)); }
  frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
""" % ("patch" if inflow else "wall"))
w("system/controlDict", "dictionary", "controlDict", """
application interPhaseChangeFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.001;
deltaT 1e-5; writeControl timeStep; writeInterval 1; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 10; runTimeModifiable no; adjustTimeStep no; maxCo 0.5;
""")
w("system/fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(rhoPhi,U) Gauss linearUpwind grad(U); div(phi,alpha) Gauss vanLeer;
  div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
w("system/fvSolution", "dictionary", "fvSolution", """
solvers {
  "alpha.water.*" { cAlpha 1; nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; nLimiterIter 5;
    solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
  "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
  "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
""")
w("constant/g", "uniformDimensionedVectorField", "g", "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);\n")
w("constant/hRef", "uniformDimensionedScalarField", "hRef", "dimensions [0 1 0 0 0 0 0]; value 0.2;\n")
w("constant/turbulenceProperties", "dictionary", "turbulenceProperties", "simulationType laminar;\n")
w("constant/transportProperties", "dictionary", "transportProperties", """
phases (water vapour);
phaseChangeTwoPhaseMixture %s;
pSat 2300;
sigma 0.07;
water { transportModel Newtonian; nu 9e-07; rho 1000; }
vapour { transportModel Newtonian; nu 4.273e-04; rho 0.02308; }
KunzCoeffs { UInf 20.0; tInf 0.005; Cc 1000; Cv 1000; }
MerkleCoeffs { UInf 20.0; tInf 0.005; Cc 80; Cv 1e-03; }
SchnerrSauerCoeffs { n 1.6e+13; dNuc 2.0e-06; Cc 1; Cv 1; }
""" % model)
bot_U = "bottom { type fixedValue; value uniform (0 0.5 0); }" if inflow else "bottom { type noSlip; }"
w("0/U", "volVectorField", "U", """dimensions [0 1 -1 0 0 0 0]; internalField uniform %s;
boundaryField { walls { type %s; } %s
  atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); } frontAndBack { type empty; } }
""" % ("(0 0.5 0)" if inflow else "(0 0 0)", "slip" if inflow else "noSlip", bot_U))
w("0/p_rgh", "volScalarField", "p_rgh", """dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1500;
boundaryField { walls { type fixedFluxPressure; value uniform 1500; } bottom { type fixedFluxPressure; value uniform 1500; }
  atmosphere { type fixedValue; value uniform 1500; } frontAndBack { type empty; } }
""")
bot_a = "bottom { type fixedValue; value uniform 1; }" if inflow else "bottom { type zeroGradient; }"
w("0/alpha.water", "volScalarField", "alpha.water", """dimensions [0 0 0 0 0 0 0]; internalField uniform 1;
boundaryField { walls { type zeroGradient; } %s
  atmosphere { type inletOutlet; inletValue uniform 1; value uniform 1; } frontAndBack { type empty; } }
""" % bot_a)
PY
    (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A extraFields=()
declare -A caseApp=()
for m in SchnerrSauer Kunz Merkle; do
    tank "$WORK/tank$m" $m
    cases+=("tank$m 1e-05 0.001")
done

c="$WORK/tankExplicit"
tank "$c" SchnerrSauer
fd -entry "solvers/$alphaKey/MULESCorr" -set no "$c/system/fvSolution"
fd -entry "solvers/$alphaKey/nAlphaSubCycles" -set 2 "$c/system/fvSolution"
cases+=("tankExplicit 1e-05 0.001")

c="$WORK/tankPimple"
tank "$c" SchnerrSauer
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry endTime -set 0.0005 "$c/system/controlDict"
cases+=("tankPimple 1e-05 0.0005")

c="$WORK/inflow"
tank "$c" SchnerrSauer inflow
fd -entry "solvers/$alphaKey/icAlpha" -set 0.5 "$c/system/fvSolution"
cases+=("inflow 1e-05 0.001")

c="$WORK/inflowExplicit"
tank "$c" SchnerrSauer inflow
fd -entry "solvers/$alphaKey/MULESCorr" -set no "$c/system/fvSolution"
cases+=("inflowExplicit 1e-05 0.001")

# kOmegaSST with wall functions (the cavitatingBullet tutorial's model).
c="$WORK/inflowRAS"
tank "$c" SchnerrSauer inflow
fd -entry endTime -set 0.0002 "$c/system/controlDict"
python3 - "$c" <<'PY'
import sys
c = sys.argv[1]
H = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
open(c + "/constant/turbulenceProperties", "w").write(
    H % ("dictionary", "turbulenceProperties") + "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }\n")
for f, v, d, wall in (("k", "1e-3", "[0 2 -2 0 0 0 0]", "kqRWallFunction"),
                      ("omega", "100", "[0 0 -1 0 0 0 0]", "omegaWallFunction"),
                      ("nut", "0", "[0 2 -1 0 0 0 0]", "nutkWallFunction")):
    io = "calculated; value uniform 0" if f == "nut" else "inletOutlet; inletValue uniform %s; value uniform %s" % (v, v)
    inlet = "calculated; value uniform 0" if f == "nut" else "fixedValue; value uniform " + v
    open("%s/0/%s" % (c, f), "w").write(H % ("volScalarField", f) + (
        "dimensions %s; internalField uniform %s;\nboundaryField { walls { type %s; value uniform %s; } "
        "bottom { type %s; } atmosphere { type %s; } frontAndBack { type empty; } }\n") % (d, v, wall, v, inlet, io))
s = open(c + "/system/fvSchemes").read()
s = s.replace("div(rhoPhi,U)", "div(phi,k) Gauss upwind; div(phi,omega) Gauss upwind; "
              "div((rho*nuEff)*dev2(T(grad(U)))) Gauss linear; div(rhoPhi,U)")
open(c + "/system/fvSchemes", "w").write(s + "wallDist { method meshWave; }\n")
s = open(c + "/system/fvSolution").read()
open(c + "/system/fvSolution", "w").write(s.replace('"U.*"', '"(U|k|omega).*"'))
PY
cases+=("inflowRAS 1e-05 0.0002")
extraFields[inflowRAS]="k omega nut"

c="$WORK/inflowAdjustable"
tank "$c" SchnerrSauer inflow
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry maxCo -set 0.1 "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
cases+=("inflowAdjustable - 0.02")

# interPhaseChangeDyMFoam: the inflow tank translating as a solid body.
c="$WORK/inflowMoving"
tank "$c" SchnerrSauer inflow
fd -entry "solvers/$alphaKey/icAlpha" -set 0.5 "$c/system/fvSolution"
fd -entry endTime -set 0.0002 "$c/system/controlDict"
sed -i 's/^application .*/application interPhaseChangeDyMFoam;/' "$c/system/controlDict"
grep -q "interPhaseChangeDyMFoam" "$c/system/controlDict" || { echo "inflowMoving: application not set"; exit 1; }
python3 - "$c" <<'PY2'
import sys
c = sys.argv[1]
H = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'
open(c + "/constant/dynamicMeshDict", "w").write(
    H % ("dictionary", "dynamicMeshDict") + "dynamicFvMesh dynamicMotionSolverFvMesh;\n"
    "motionSolverLibs (fvMotionSolvers);\nmotionSolver solidBody;\n"
    "solidBodyMotionFunction oscillatingLinearMotion;\namplitude (0.002 0.001 0);\nomega 300;\n")
p = c + "/system/fvSolution"
s = open(p).read()
i = s.index('"p_rgh.*"')
s = s[:i] + '"pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }\n    ' + s[i:]
open(p, "w").write(s)
PY2
cases+=("inflowMoving 1e-05 0.0002")
caseApp[inflowMoving]=interPhaseChangeDyMFoam

# --- run and compare -----------------------------------------------------------
baseFields="alpha.water p_rgh p U phi"
pSatUp='s/^pSat 2300;/pSat 2302.3;/'
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t1 tEnd <<<"$entry"
    fields="$baseFields ${extraFields[$name]:-}"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    app=${caseApp[$name]:-interPhaseChangeFoam}
    (cd "$c" && of "$app" > log.interPhaseChangeFoam 2>&1) ||
        { echo "$name: $app failed"; tail "$c/log.interPhaseChangeFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" ||
        { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name"
    if [ "$t1" != "-" ]; then
        echo " first time step (t = $t1)"
        python3 "$COMPARE" "$v/$t1" "$c/$t1" 2e-6 $fields || fail=1
    fi
    for d in "$c"/[0-9]*; do
        t=$(basename "$d")
        [ "$t" = 0 ] || [ "$t" = "$t1" ] && continue
        if [ "$t" = "$tEnd" ]; then
            echo " t = $t"
            python3 "$COMPARE" "$v/$t" "$c/$t" 2e-5 $fields || fail=1
        else
            python3 "$COMPARE" "$v/$t" "$c/$t" 2e-5 $fields > "$v/compare_$t.txt" ||
                { echo " t = $t"; cat "$v/compare_$t.txt"; fail=1; }
        fi
    done
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.interPhaseChangeFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: pSat x 1.001.
    sed -i "$pSatUp" "${v}_control/constant/transportProperties"
    if cmp -s "${v}_control/constant/transportProperties" "$c/constant/transportProperties"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" 2e-5 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% pSat change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in pSat gives different bytes.
d="$WORK/tank_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/tankSchnerrSauer_vela" "$d$k"
    python3 -c "
import os, shutil, sys
for e in os.listdir(sys.argv[1]):
    try:
        if float(e) > 0: shutil.rmtree(os.path.join(sys.argv[1], e))
    except ValueError: pass
" "$d$k"
    rm -f "$d$k"/log.*
    fd -entry writeControl -set runTime "$d$k/system/controlDict"
    fd -entry writeInterval -set 0.001 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^pSat 2300;/pSat 2300.0000000000005;/' "${d}ulp/constant/transportProperties"
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (tankSchnerrSauer, 100 steps, binary output)"
files="alpha.water U p_rgh p phi"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.001" && cat $files) <(cd "${d}2/0.001" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.001" && cat $files) <(cd "${d}ulp/0.001" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all interPhaseChangeFoam validation gates passed"
