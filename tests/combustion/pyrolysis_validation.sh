#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the pyrolysis region (reactingOneDim) of the fire
# solver: VelaCFD (the `vela` command, as fireFoam) against a real OpenFOAM
# installation, on the fireFoam tutorial simplePMMApanel (a PMMA panel
# heated by fixedIncidentRadiation, the gas region not solved:
# solvePrimaryRegion false), meshed as its Allrun does (blockMesh, topoSet,
# extrudeToRegionMesh):
#   - simplePMMApanel: the tutorial, one solid species, moveMesh true (the
#     columns shrink as PMMA turns into gas), 3000 steps of 1 s;
#   - simplePMMApanelRestart: VelaCFD restarted from OpenFOAM's 1000 s
#     (moved points, PMMA0) to 3000 s;
#   - flameSpreadWaterSuppressionPanelSelfRestart: VelaCFD restarted from
#     its own 0.25 s against OpenFOAM restarted from its own (the panel's
#     written mixed coefficients);
#   - simplePMMApanelSelfRestart: VelaCFD restarted from its own 1000 s
#     (what it wrote in simplePMMApanel) to 3000 s, against OpenFOAM's
#     uninterrupted run: the written state must be enough to go on (the
#     fixedIncidentRadiation gradient: without it the wall temperature
#     restarts at the cell's). The control drops that gradient;
#   - simplePMMApanelFromVela: OpenFOAM continued from VelaCFD's 1000 s
#     to 3000 s: VelaCFD must write every file OpenFOAM reads (the gas's G,
#     which P1 reads with radiation off);
#   - oppositeBurningPanels: the tutorial's two wood/char panels coupled
#     to the solved gas (a propane burner between them, LES kEqn,
#     infinitelyFastChemistry, fvDOM radiation) on a coarser block mesh
#     (8 x 42 x 12, no refineMesh): compressible::
#     turbulentTemperatureRadCoupledMixed on both sides of the panels'
#     walls (the gas's qr into the panel), the gas walls' emissivity from
#     the panel's solid (opaqueDiffusive solidAbsorption), mappedFlowRate
#     and totalFlowRateAdvectiveDiffusive on the gas side; the tutorial's
#     ODE solid chemistry (seulex), 20 steps of 0.01 s with
#     the fire gate's settings (upwind scalars, solvers to 1e-13). The gas
#     fields are compared too; the control changes the wood's conductivity;
#   - oppositeBurningPanelsThermo: the same gas with pyrolysisModel thermo
#     (heat conduction in a pure solid, compartmentFire's panel model:
#     heSolidThermo pureMixture, opaqueSolid with no absorption/emission),
#     the panels' outer faces losing heat to 350 K through
#     externalWallHeatFluxTemperature (mode coefficient, emissivity 0.5),
#     the gas walls on the panels noSlip with a lookup emissivity (thermo
#     has no phiGas, which mappedFlowRate would need). The tutorial that
#     uses thermo (compartmentFire) diverges in v1912 itself within three
#     steps, serial and parallel, so it is not a gate case. The log has no
#     pyrolysis lines to compare; the control changes the solid's
#     conductivity;
#   - woodChar: the panel with oppositeBurningPanels' wood/char solid
#     (wood^4.86 = char + gas, two solid species, a species equation and the
#     density equation, moveMesh false), 500 steps of 0.2 s. The explicit
#     chemistry of this case amplifies round-off (OpenFOAM against itself
#     with A changed by 1e-14 differs by 3e-7 at 200 s), so it stops at
#     100 s;
#   - woodCharOde: woodChar with the ODE solid chemistry
#     (useChemistrySolvers true, oppositeBurningPanels' seulex settings),
#     the panel starting at a uniform 600 K so that it reacts from the
#     first step, 50 steps of 0.2 s. The first step's chemistry starts from
#     the same state in both codes and is compared at 1e-12. Later steps
#     are compared at 1e-6: the rates are the change of the integrated
#     concentrations over the step, a small difference of large numbers,
#     so the 1e-15 differences of T that the conduction solve leaves grow
#     to ~3e-7 in chemistryQdot (OpenFOAM against itself with A changed by
#     1e-14 shows the same spread).
# Every case writes at writePrecision 15 and solves h (and the wood/char
# species) to 1e-14. Compared at 1e-9 (unless stated above): the panel's fields, the moved points
# and the pyrolysis lines of the log (min/max T, the volume change and the
# mass and heat totals). VelaCFD runs with -strict, so every setting of
# these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the Arrhenius
# pre-exponential factor A changed by 0.1% in the VelaCFD copy, and that
# comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/pyrolysis_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pyrolysis_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v fireFoam >/dev/null || { echo "OpenFOAM is not sourced (fireFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
COMPARE_LOG="$HERE/compare_pyrolysis_log.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/fireFoam/LES/simplePMMApanel" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
OBP="$TUT/combustion/fireFoam/LES/oppositeBurningPanels"
TUT="$TUT/combustion/fireFoam/LES/simplePMMApanel"
[ -d "$OBP" ] || { echo "missing $OBP"; exit 1; }
echo "== OpenFOAM: $(command -v fireFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # dst endTime writeInterval
    rm -rf "$1"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/[1-9]* "$1"/log.* "$1"/constant/polyMesh "$1"/constant/panelRegion/polyMesh
    (cd "$1" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        extrudeToRegionMesh -overwrite > log.extrudeToRegionMesh 2>&1) || { echo "$1: meshing failed"; exit 1; }
    local C="$1/system/controlDict"
    for e in "writeFormat ascii" "writePrecision 15" "endTime $2" "writeInterval $3" \
             "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$C"
    done
    fd -entry solvers/h -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' \
        "$1/system/panelRegion/fvSolution"
}
perturbA() {  # case factor
    python3 - "$1/constant/panelRegion/reactions" "$2" <<'PY'
import re, sys
p, k = sys.argv[1], float(sys.argv[2])
s = open(p).read()
m = re.compile(r"(\bA\s+)([-+0-9.eE]+)").search(s)
old = float(m.group(2))
open(p, "w").write(s[: m.start(2)] + repr(old * k) + s[m.end(2):])
print(f"  control: A {old!r} -> {old * k!r}")
PY
}
pointsDiff() {  # a b tol: max |diff| of the panel's moved points < tol * max |ref|
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def pts(p):
    s = open(p).read()
    return [tuple(map(float, m)) for m in re.findall(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)", s)]
a, b, tol = pts(sys.argv[1]), pts(sys.argv[2]), float(sys.argv[3])
if len(a) != len(b) or not b:
    print(f"  points: {len(a)} against {len(b)}  FAILED"); sys.exit(1)
scale = max(max(abs(x) for x in q) for q in b)
d = max(max(abs(x - y) for x, y in zip(p, q)) for p, q in zip(a, b))
bad = not d <= tol * scale
print(f"  points: max |diff| = {d:.3e} (max |ref| = {scale:.3e}, rel {d / scale:.2e}){'  FAILED' if bad else ''}")
sys.exit(1 if bad else 0)
PY
}

# --- cases -------------------------------------------------------------------
# name: times to compare (t or t@tolerance; the log is compared at the
# largest tolerance), whether the points move, fields.
cases=()
PMMA="T PMMA PMMA0 rho chemistryQdot qr meshPhi"
WOOD="T wood char wood0 char0 rho chemistryQdot qr"

c="$WORK/simplePMMApanel"
newCase "$c" 3000 1000
cases+=("simplePMMApanel 1000,3000 moving $PMMA")
# The restart case is set up from simplePMMApanel's OpenFOAM run below.
cases+=("simplePMMApanelRestart 3000 moving $PMMA")

c="$WORK/woodChar"
newCase "$c" 100 50
for f in thermo.solid reactions radiationProperties; do
    cp "$OBP/constant/panelRegion/$f" "$c/constant/panelRegion/$f"
done
chmod -R u+w "$c"
rm "$c/0/panelRegion/PMMA"
for s in wood char; do
    sed -e "s/object      PMMA;/object      $s;/" "$TUT/0/panelRegion/PMMA" > "$c/0/panelRegion/$s"
done
fd -entry internalField -set 'uniform 0' "$c/0/panelRegion/char"
fd -entry pyrolysis/reactingOneDimCoeffs/moveMesh -set false "$c/constant/pyrolysisZones"
for e in "deltaT 0.2" "maxDeltaT 0.2"; do fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"; done
S="$c/system/panelRegion/fvSolution"
fd -entry solvers/Yi -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }' "$S"
cases+=("woodChar 50,100 fixed $WOOD")

c="$WORK/woodCharOde"
rm -rf "$c"
cp -r "$WORK/woodChar" "$c"
fd -entry pyrolysis/reactingOneDimCoeffs/useChemistrySolvers -set true "$c/constant/pyrolysisZones"
cp "$OBP/constant/panelRegion/chemistryProperties" "$c/constant/panelRegion/chemistryProperties"
fd -entry internalField -set 'uniform 600' "$c/0/panelRegion/T"
for e in "endTime 10" "writeControl timeStep" "writeInterval 1"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
cases+=("woodCharOde 0.2@1e-12,5@1e-6,10@1e-6 fixed $WOOD")

# The gas-coupled case (oppositeBurningPanels, meshed as its Allrun but
# coarser and serial).
c="$WORK/oppositeBurningPanels"
rm -rf "$c"
cp -r "$OBP" "$c"
chmod -R u+w "$c"
rm -rf "$c"/[1-9]* "$c"/log.* "$c"/constant/polyMesh "$c"/constant/panelRegion/polyMesh "$c"/processor*
sed -i 's/(16 124 24)/(8 42 12)/' "$c/system/blockMeshDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/f.topoSetDict > log.topoSet.f 2>&1 &&
    extrudeToRegionMesh -overwrite > log.extrudeToRegionMesh 2>&1 &&
    topoSet -dict system/fBurner.topoSetDict > log.topoSet.fBurner 2>&1 &&
    createPatch -overwrite > log.createPatch 2>&1) || { echo "$c: meshing failed"; exit 1; }
cp "$c/0/ph_rgh.orig" "$c/0/ph_rgh"
for e in "writeFormat ascii" "writePrecision 17" "adjustTimeStep no" "deltaT 0.01" "endTime 0.2" \
         "writeControl timeStep" "writeInterval 10" "runTimeModifiable false"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
S="$c/system/fvSolution"
P='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'
B='{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 1000; }'
for k in p_rgh p_rghFinal ph_rgh; do fd -entry "solvers/$k" -set "$P" "$S"; done
fd -entry 'solvers/"rho.*"' -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' "$S"
fd -entry 'solvers/"(U|Yi|k|h|omega)"' -set "$B" "$S"
fd -entry 'solvers/"(U|Yi|k|h|omega)Final"' -set "$B" "$S"
fd -entry solvers/Ii -set "$B" "$S"
# div(phi,Yi_h) keeps the tutorial's multivariateSelection of linearUpwind
# schemes: OpenFOAM takes only each scheme's limiter there (linearUpwind's
# is upwind's), so the weights are upwind and nothing is corrected.
fd -entry 'divSchemes/div(phi,k)' -set 'Gauss upwind' "$c/system/fvSchemes"
fd -entry solvers/h -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' \
    "$c/system/panelRegion/fvSolution"
# pyrolysisModel thermo on the same mesh: a pure solid panel (no species,
# no chemistry), heat lost through the panels' outer faces.
ct="$WORK/oppositeBurningPanelsThermo"
rm -rf "${ct:?}"
cp -r "$c" "$ct"
python3 - "$ct" <<'PY'
import re, sys
c = sys.argv[1]
def edit(path, f):
    s = open(path).read()
    t = f(s)
    if t == s:
        sys.exit(f"{path}: edit had no effect")
    open(path, "w").write(t)
edit(f"{c}/constant/pyrolysisZones", lambda s: s.replace("pyrolysisModel  reactingOneDim;", "pyrolysisModel  thermo;"))
def thermo(s):
    i = s.index("// * *")
    return s[:i] + """// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIso;
    thermo          hConst;
    energy          sensibleEnthalpy;
    equationOfState rhoConst;
    specie          specie;
}

mixture
{
    specie          { molWeight 100; }
    transport       { kappa 0.5; }
    thermodynamics  { Hf 0; Cp 900; }
    equationOfState { rho 272; }
}
"""
edit(f"{c}/constant/panelRegion/thermophysicalProperties", thermo)
edit(f"{c}/constant/panelRegion/radiationProperties",
     lambda s: re.sub(r"absorptionEmissionModel greyMeanSolidAbsorptionEmission;.*?\n}\n",
                      "absorptionEmissionModel none;\n", s, flags=re.S))
edit(f"{c}/constant/boundaryRadiationProperties",
     lambda s: re.sub(r'"\(region0_to\.\*\)"\s*\{.*?\n\}\n',
                      '"(region0_to.*)"\n{\n    type            lookup;\n    emissivity      0.8;\n'
                      '    absorptivity    0.8;\n}\n', s, flags=re.S))
edit(f"{c}/0/panelRegion/T", lambda s: s.replace('   "(region0_to.*)"', """    "f.*_zone_top"
    {
        type            externalWallHeatFluxTemperature;
        mode            coefficient;
        Ta              constant 350;
        h               uniform 10;
        emissivity      0.5;
        kappaMethod     solidThermo;
        value           uniform 298.15;
    }
""" + '   "(region0_to.*)"', 1))
for f, new in (("U", "noSlip"), ("C3H8", "zeroGradient")):
    edit(f"{c}/0/{f}", lambda s, new=new: re.sub(r'("\(region0_to\.\*\)"\s*\{).*?(\n\s*\})',
                                                 r"\1\n        type            " + new + r";\2", s, count=1,
                                                 flags=re.S))
PY
rm -f "$ct"/0/panelRegion/{wood,char,Y0Default,qr}
GAS="U p p_rgh T@298.15 C3H8 O2 H2O CO2 N2 k nut alphat rho Qdot G ILambda_0_0 ILambda_40_0"
GASFS="U p p_rgh T@298.15 C3H8 O2 H2O CO2 N2 k nut alphat rho Qdot G ILambda_0_0 ILambda_9_0"
PANEL="T@298.15 wood char wood0 char0 rho chemistryQdot"

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
compareRun() {  # vela-case of-case times moving fields... (exit status: 0 = all agree)
    local v=$1 o=$2 times=$3 moving=$4 rc=0 e t tol logTol=1e-9
    shift 4
    for e in ${times//,/ }; do
        t=${e%@*}
        tol=1e-9
        [ "$t" = "$e" ] || tol=${e#*@}
        logTol=$(python3 -c "print(max($logTol, $tol))")
        echo "  t = $t"
        python3 "$COMPARE" "$v/$t/panelRegion" "$o/$t/panelRegion" "$tol" "$@" || rc=1
        if [ "$moving" = moving ]; then
            pointsDiff "$v/$t/panelRegion/polyMesh/points" "$o/$t/panelRegion/polyMesh/points" "$tol" || rc=1
        fi
    done
    python3 "$COMPARE_LOG" "$v/log.vela" "$o/log.fireFoam" "$logTol" || rc=1
    return $rc
}
for entry in "${cases[@]}"; do
    read -r name times moving fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    if [ "$name" = simplePMMApanelRestart ]; then
        o="$WORK/simplePMMApanel"
        [ -f "$o/1000/panelRegion/polyMesh/points" ] || { echo "$name: needs simplePMMApanel's OpenFOAM run"; fail=1; continue; }
        rm -rf "$c" && mkdir -p "$c"
        cp -r "$o/0" "$o/1000" "$o/constant" "$o/system" "$c/"
        fd -entry startTime -set 1000 "$c/system/controlDict"
        # OpenFOAM's log of this restart: its own run from 1000 s.
    fi
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && fireFoam > log.fireFoam 2>&1) || { echo "$name: fireFoam failed"; tail "$c/log.fireFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (fireFoam)" "$v/log.vela" || { echo "$name: vela did not run fireFoam"; fail=1; }
    echo "== $name"
    # shellcheck disable=SC2086
    compareRun "$v" "$c" "$times" "$moving" $fields || fail=1
    perturbA "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if compareRun "${v}_control" "$c" "$times" "$moving" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# simplePMMApanelSelfRestart: from VelaCFD's own written 1000 s.
if [ -z "${VELA_CASES:-}" ] || [[ simplePMMApanelSelfRestart =~ $VELA_CASES ]]; then
    src="$WORK/simplePMMApanel_vela" o="$WORK/simplePMMApanel" v="$WORK/simplePMMApanelSelfRestart_vela"
    if [ -f "$src/1000/panelRegion/T" ] && [ -f "$o/3000/panelRegion/T" ]; then
        echo "== simplePMMApanelSelfRestart"
        for d in "$v" "${v}_control"; do
            rm -rf "$d" && mkdir -p "$d"
            cp -r "$src/0" "$src/1000" "$src/constant" "$src/system" "$d/"
            sed -i 's/^startTime .*/startTime 1000;/' "$d/system/controlDict"
        done
        grep -q "^ *gradient " "$v/1000/panelRegion/T" || { echo "  VelaCFD wrote no fixedIncidentRadiation gradient"; fail=1; }
        sed -i '/^ *gradient /d' "${v}_control/1000/panelRegion/T"
        if vela "$v" "$v/log.vela"; then
            # shellcheck disable=SC2086
            python3 "$COMPARE" "$v/3000/panelRegion" "$o/3000/panelRegion" 1e-9 $PMMA || fail=1
            pointsDiff "$v/3000/panelRegion/polyMesh/points" "$o/3000/panelRegion/polyMesh/points" 1e-9 || fail=1
        else
            echo "  vela failed"; tail "$v/log.vela"; fail=1
        fi
        echo "  control: the restart without the written gradient"
        if vela "${v}_control" "${v}_control/log.vela" &&
            python3 "$COMPARE" "${v}_control/3000/panelRegion" "$o/3000/panelRegion" 1e-9 $PMMA > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "simplePMMApanelSelfRestart: needs simplePMMApanel's runs"; fail=1
    fi
fi

# simplePMMApanelFromVela: OpenFOAM continued from VelaCFD's written 1000 s
# (the gas region's files included: P1 with radiation off still reads G).
if [ -z "${VELA_CASES:-}" ] || [[ simplePMMApanelFromVela =~ $VELA_CASES ]]; then
    src="$WORK/simplePMMApanel_vela" o="$WORK/simplePMMApanel" d="$WORK/simplePMMApanelFromVela"
    if [ -f "$src/1000/panelRegion/T" ] && [ -f "$o/3000/panelRegion/T" ]; then
        echo "== simplePMMApanelFromVela"
        rm -rf "$d" && mkdir -p "$d"
        cp -r "$src/0" "$src/1000" "$src/constant" "$src/system" "$d/"
        sed -i 's/^startTime .*/startTime 1000;/' "$d/system/controlDict"
        if (cd "$d" && fireFoam > log.fireFoam 2>&1); then
            # shellcheck disable=SC2086
            python3 "$COMPARE" "$d/3000/panelRegion" "$o/3000/panelRegion" 1e-9 $PMMA || fail=1
        else
            echo "  OpenFOAM could not continue from VelaCFD's files:"
            grep -m1 -A3 "FATAL" "$d/log.fireFoam"; fail=1
        fi
    else
        echo "simplePMMApanelFromVela: needs simplePMMApanel's runs"; fail=1
    fi
fi

# The gas-coupled case.
perturbKappa() {  # case factor: the wood's conductivity
    python3 - "$1/constant/panelRegion/thermo.solid" "$2" <<'PY'
import re, sys
p, k = sys.argv[1], float(sys.argv[2])
s = open(p).read()
i = re.search(r"^wood\s*\{", s, re.M).end()
m = re.compile(r"(kappa\s+)([-+0-9.eE]+)").search(s, i)
old = float(m.group(2))
open(p, "w").write(s[: m.start(2)] + repr(old * k) + s[m.end(2):])
print(f"  control: wood kappa {old!r} -> {old * k!r}")
PY
}
compareCoupled() {  # vela-case of-case (exit status: 0 = all agree)
    local rc=0 t
    for t in 0.1 0.2; do
        echo "  t = $t"
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$t" "$2/$t" 1e-9 $GAS || rc=1
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$t/panelRegion" "$2/$t/panelRegion" 1e-9 $PANEL || rc=1
    done
    python3 "$COMPARE_LOG" "$1/log.vela" "$2/log.fireFoam" 1e-9 || rc=1
    return $rc
}
name=oppositeBurningPanels
if [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; then
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && fireFoam > log.fireFoam 2>&1) || { echo "$name: fireFoam failed"; tail "$c/log.fireFoam"; exit 1; }
    echo "== $name"
    if vela "$v" "$v/log.vela"; then
        compareCoupled "$v" "$c" || fail=1
        perturbKappa "${v}_control" 1.001
        if ! vela "${v}_control" "${v}_control/log.vela"; then
            echo "$name: control run failed"; fail=1
        elif compareCoupled "${v}_control" "$c" > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela failed"; tail "$v/log.vela"; fail=1
    fi
fi

# The thermo panel.
perturbSolidKappa() {  # case factor: the pure solid's conductivity
    python3 - "$1/constant/panelRegion/thermophysicalProperties" "$2" <<'PY'
import re, sys
p, k = sys.argv[1], float(sys.argv[2])
s = open(p).read()
m = re.search(r"(kappa\s+)([-+0-9.eE]+)", s)
old = float(m.group(2))
open(p, "w").write(s[: m.start(2)] + repr(old * k) + s[m.end(2):])
print(f"  control: solid kappa {old!r} -> {old * k!r}")
PY
}
compareThermo() {  # vela-case of-case (exit status: 0 = all agree)
    local rc=0 t
    for t in 0.1 0.2; do
        echo "  t = $t"
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$t" "$2/$t" 1e-9 $GAS || rc=1
        python3 "$COMPARE" "$1/$t/panelRegion" "$2/$t/panelRegion" 1e-9 T@298.15 || rc=1
    done
    return $rc
}
name=oppositeBurningPanelsThermo
if [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; then
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && fireFoam > log.fireFoam 2>&1) || { echo "$name: fireFoam failed"; tail "$c/log.fireFoam"; exit 1; }
    echo "== $name"
    if vela "$v" "$v/log.vela"; then
        compareThermo "$v" "$c" || fail=1
        perturbSolidKappa "${v}_control" 1.001
        if ! vela "${v}_control" "${v}_control/log.vela"; then
            echo "$name: control run failed"; fail=1
        elif compareThermo "${v}_control" "$c" > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela failed"; tail "$v/log.vela"; fail=1
    fi
fi

# The film-covered panel: flameSpreadWaterSuppressionPanel (meshed as its
# Allrun: the film extruded from the wall, then the wood/char panel; the
# cloud is inactive in the tutorial), 150 fixed steps of 0.005 s with the
# fire gate's settings. Water enters the thermoSingleLayer film at the
# top and runs down the panel, whose wall couples the gas, the film and
# the panel through filmPyrolysisRadiativeCoupledMixed (the film's
# convection where it is wet, the gas's radiation where it is dry); the
# film's wall temperature is a mappedField of the panel's T, and its
# evaporation (standardPhaseChange) feeds the gas.
FS="$(dirname "$OBP")/flameSpreadWaterSuppressionPanel"
patchDiff() {  # a b patch tol: a patch's boundary values
    python3 - "$1" "$2" "$3" "$4" <<'PY'
import re, sys
def vals(path, patch):
    s = open(path).read()
    i = s.index("\n    " + patch + "\n"); j = s.index("\n    }", i)
    m = re.search(r"\bvalue\s+(uniform|nonuniform)\s+", s[i:j])
    r = s[i:j][m.end():]
    if m.group(1) == "uniform":
        return [float(r[: r.index(";")])]
    r = r[r.index("(") + 1:]
    return [float(x) for x in r[: r.index(")")].split()]
a, b = vals(sys.argv[1], sys.argv[3]), vals(sys.argv[2], sys.argv[3])
tol = float(sys.argv[4])
if len(a) == 1: a = a * len(b)
d = max(abs(x - y) for x, y in zip(a, b)); sc = max(abs(y) for y in b) or 1.0
bad = not d <= tol * sc
print(f"  {sys.argv[1].split('/')[-1]} on {sys.argv[3]}: max |diff| = {d:.3e} (rel {d / sc:.2e}){'  FAILED' if bad else ''}")
sys.exit(1 if bad else 0)
PY
}
compareFilm() {  # vela-case of-case (exit status: 0 = all agree)
    local rc=0 t W=region0_to_pyrolysisRegion_coupledWall
    for t in 0.5 0.75; do
        echo "  t = $t"
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$t" "$2/$t" 1e-9 $GASFS || rc=1
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$t/pyrolysisRegion" "$2/$t/pyrolysisRegion" 1e-9 $PANEL || rc=1
        python3 "$COMPARE" "$1/$t/filmRegion" "$2/$t/filmRegion" 1e-9 deltaf Uf Tf@298 Cp kappa muf rhof sigmaf \
            alpha phi || rc=1
        patchDiff "$1/$t/T" "$2/$t/T" $W 1e-9 || rc=1
        patchDiff "$1/$t/pyrolysisRegion/T" "$2/$t/pyrolysisRegion/T" $W 1e-9 || rc=1
        patchDiff "$1/$t/filmRegion/Tf" "$2/$t/filmRegion/Tf" region0_to_filmRegion_coupledWall 1e-9 || rc=1
    done
    python3 "$COMPARE_LOG" "$1/log.vela" "$2/log.fireFoam" 1e-9 || rc=1
    return $rc
}
prepFilmPanel() {  # dst: the tutorial meshed as its Allrun, the gate's settings
    rm -rf "$1"
    cp -r "$FS" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/[1-9]* "$1"/log.* "$1"/constant/polyMesh "$1"/constant/*Region/polyMesh "$1"/processor*
    (cd "$1" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDictFilm -overwrite > log.extrudeFilm 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDictPyr -overwrite > log.extrudePyr 2>&1 &&
        changeDictionary -region filmRegion -constant > log.changeDictionary 2>&1 &&
        topoSet -region filmRegion > log.topoSet.film 2>&1 &&
        createPatch -region filmRegion -overwrite > log.createPatch.film 2>&1) ||
        { echo "$1: meshing failed"; exit 1; }
    cp "$1/0/ph_rgh.orig" "$1/0/ph_rgh"
    for e in "writeFormat ascii" "writePrecision 17" "adjustTimeStep no" "deltaT 0.005" "endTime 0.75" \
             "writeControl timeStep" "writeInterval 50" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$1/system/controlDict"
    done
    S="$1/system/fvSolution"
    for k in p_rgh p_rghFinal ph_rgh; do fd -entry "solvers/$k" -set "$P" "$S"; done
    fd -entry 'solvers/"rho.*"' -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' "$S"
    fd -entry 'solvers/"(U|Yi|k|h|omega)"' -set "$B" "$S"
    fd -entry 'solvers/"(U|Yi|k|h|omega)Final"' -set "$B" "$S"
    fd -entry solvers/Ii -set "$B" "$S"
    fd -entry 'divSchemes/div(phi,Yi_h)' -set 'Gauss upwind' "$1/system/fvSchemes"
    fd -entry 'divSchemes/div(phi,k)' -set 'Gauss upwind' "$1/system/fvSchemes"
    fd -entry solvers/h -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' \
        "$1/system/pyrolysisRegion/fvSolution"
    F='{ solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; }'
    for k in hf '"(Uf|deltaf\*rhof)"' deltaf; do fd -entry "solvers/$k" -set "$F" "$1/system/filmRegion/fvSolution"; done
}
name=flameSpreadWaterSuppressionPanel
if [ -d "$FS" ] && { [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; }; then
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$c" "$v" "${v}_control"
    prepFilmPanel "$c"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    # The same panel with the gas velocity on the wall from the film and the
    # pyrolysis gas (filmPyrolysisVelocityCoupled instead of mappedFlowRate).
    cu="$WORK/${name}FilmVelocity"
    vu="${cu}_vela"
    rm -rf "${cu:?}" "${vu:?}"
    cp -r "$c" "$cu"
    fd -entry boundaryField/region0_to_pyrolysisRegion_coupledWall \
        -set '{ type filmPyrolysisVelocityCoupled; value uniform (0 0 0); }' "$cu/0/U"
    # The gas equations use Gauss-Seidel sweeps in this variant (both codes
    # converge them to the same tolerance; p_rgh in about 1300 sweeps).
    GS='{ solver smoothSolver; smoother GaussSeidel; nSweeps 1; tolerance 1e-13; relTol 0; maxIter 1000; }'
    fd -entry 'solvers/"(U|Yi|k|h|omega)"' -set "$GS" "$cu/system/fvSolution"
    fd -entry 'solvers/"(U|Yi|k|h|omega)Final"' -set "$GS" "$cu/system/fvSolution"
    GP='{ solver smoothSolver; smoother GaussSeidel; nSweeps 1; tolerance 1e-13; relTol 0; maxIter 20000; }'
    for k in p_rgh p_rghFinal; do fd -entry "solvers/$k" -set "$GP" "$cu/system/fvSolution"; done
    cp -r "$cu" "$vu"
    (cd "$c" && fireFoam > log.fireFoam 2>&1) || { echo "$name: fireFoam failed"; tail "$c/log.fireFoam"; exit 1; }
    echo "== $name"
    if vela "$v" "$v/log.vela"; then
        compareFilm "$v" "$c" || fail=1
        # Control: the film's wet thickness of the coupled condition (both
        # sides) +0.1%.
        for f in T pyrolysisRegion/T; do
            fd -entry boundaryField/region0_to_pyrolysisRegion_coupledWall/filmDeltaWet -set 2.002e-4 "${v}_control/0/$f"
        done
        echo "  control: filmDeltaWet 2e-4 -> 2.002e-4"
        if ! vela "${v}_control" "${v}_control/log.vela"; then
            echo "$name: control run failed"; fail=1
        elif compareFilm "${v}_control" "$c" > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela failed"; tail "$v/log.vela"; fail=1
    fi
    # v1912's filmPyrolysisVelocityCoupled::updateCoeffs keeps a reference to
    # the temporary patch().nf() and reads it after it is freed (valgrind:
    # "Invalid read ... inside a block free'd" by fvPatch::nf). Whether that
    # memory is reused first depends on the machine: on the CI runners it is,
    # and fireFoam stops on a floating-point trap in the next k solve. The
    # reference run therefore holds every freed block back for 65536 more
    # frees, so the condition reads the normals it computed.
    mkdir -p "$WORK/shim"
    cat > "$WORK/shim/quarantine.c" <<'EOC'
#define _GNU_SOURCE
#include <dlfcn.h>
#include <stddef.h>
static void (*real_free)(void *);
static void *ring[1 << 16];
static size_t head;
void free(void *p)
{
    if (!p) return;
    if (!real_free) real_free = (void (*)(void *))dlsym(RTLD_NEXT, "free");
    if (!real_free) return;
    void *old = ring[head];
    ring[head] = p;
    head = (head + 1) & ((1 << 16) - 1);
    if (old) real_free(old);
}
EOC
    cc -shared -fPIC -O2 -o "$WORK/shim/libquarantine.so" "$WORK/shim/quarantine.c" -ldl ||
        { echo "${name}FilmVelocity: could not build the free() quarantine shim"; exit 1; }
    (cd "$cu" && LD_PRELOAD="$WORK/shim/libquarantine.so" fireFoam > log.fireFoam 2>&1) ||
        { echo "${name}FilmVelocity: fireFoam failed"; tail -n 60 "$cu/log.fireFoam"; exit 1; }
    echo "== ${name}FilmVelocity"
    if vela "$vu" "$vu/log.vela"; then
        compareFilm "$vu" "$cu" || fail=1
        # Control: the mappedFlowRate run above against this one.
        if [ -f "$v/log.vela" ] && compareFilm "$v" "$cu" > "$vu/control.txt"; then
            echo "  must-fail control (mappedFlowRate instead): PASSED the comparison, so the gate cannot see the change"
            fail=1
        else
            echo "  must-fail control (mappedFlowRate instead): detected (as required)"
        fi
    else
        echo "${name}FilmVelocity: vela failed"; tail "$vu/log.vela"; fail=1
    fi
fi

# Decomposed runs (only when VELA_CASES names them: gate pyrolysisParallel):
# oppositeBurningPanelsPar and oppositeBurningPanelsThermoPar are the two
# gas-coupled cases above decomposed as the tutorial's Allrun does (the gas
# simple (1 3 2), the panels structured over their coupled patches,
# hierarchical (2 3 1), so that a panel processor's columns sit next to gas
# faces of other processors), run on 6 processes by both codes. Every
# processor's fields are compared at 1e-9 of the field's largest value over
# all processors, and the log's pyrolysis lines (global sums, min/max; the
# thermo model prints none). Must-fail control: the conductivity change as
# above, decomposed.
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
parCase() {  # serial-case dst
    rm -rf "$2"
    cp -r "$1" "$2"
    rm -rf "$2"/processor* "$2"/0.[0-9]* "$2"/log.*
    (cd "$2" && decomposePar -force > log.decomposePar 2>&1 &&
        decomposePar -region panelRegion -force > log.decomposePar.panelRegion 2>&1) ||
        { echo "$2: decomposePar failed"; tail "$2"/log.decomposePar*; exit 1; }
}
parFields() {  # vela-case of-case time sub tol fields...: every processor's fields, against the global scale
    python3 - "$COMPARE" "$@" <<'PY'
import importlib.util, math, sys
spec = importlib.util.spec_from_file_location("cf", sys.argv[1])
cf = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cf)
v, o, t, sub, tol = sys.argv[2:7]
tol = float(tol)
ok = True
for f in sys.argv[7:]:
    name, _, off = f.partition("@")
    offset = float(off) if off else 0.0
    A, B = [], []
    for p in range(int(__import__("os").environ.get("NPROC", "6"))):
        d = f"processor{p}/{t}/{sub}".rstrip("/")
        a, b = cf.read_internal(f"{v}/{d}/{name}"), cf.read_internal(f"{o}/{d}/{name}")
        if len(a) == 1 and len(b) > 1:
            a = a * len(b)
        if len(b) == 1 and len(a) > 1:
            b = b * len(a)
        if len(a) != len(b):
            print(f"  {name}: processor{p} size {len(a)} vs {len(b)}  FAILED")
            ok = False
        A += a
        B += b
    ref = max((abs(x - offset) for u in B for x in u), default=0.0) or 1.0
    err = max((abs(x - y) for u, w in zip(A, B) for x, y in zip(u, w)), default=0.0)
    good = math.isfinite(err) and err <= tol * ref
    ok = ok and good
    label = f"{name} - {off}" if off else name
    print(f"  {label}: max |diff| = {err:.3e} (max |ref| = {ref:.3e}, rel {err / ref:.2e})" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}
compareParallel() {  # vela-case of-case panel-fields [nolog] (exit status: 0 = all agree)
    local rc=0 t
    for t in 0.1 0.2; do
        echo "  t = $t (all processors)"
        # shellcheck disable=SC2086
        parFields "$1" "$2" "$t" "" 1e-9 $GAS || rc=1
        # shellcheck disable=SC2086
        parFields "$1" "$2" "$t" panelRegion 1e-9 $3 || rc=1
    done
    # (thermo has no pyrolysis lines in the log)
    [ "${4:-}" = nolog ] || python3 "$COMPARE_LOG" "$1/log.vela" "$2/log.fireFoam" 1e-9 || rc=1
    return $rc
}
for name in oppositeBurningPanelsPar oppositeBurningPanelsThermoPar; do
    if [ -z "${VELA_CASES:-}" ] || ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    serial="$WORK/${name%Par}"
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    parCase "$serial" "$c"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    if [ "$name" = oppositeBurningPanelsPar ]; then
        fields=$PANEL
        log=
        perturbKappa "${v}_control" 1.001
    else
        fields=T@298.15
        log=nolog
        perturbSolidKappa "${v}_control" 1.001
    fi
    (cd "$c" && $MPIRUN -np 6 fireFoam -parallel > log.fireFoam 2>&1) ||
        { echo "$name: fireFoam -parallel failed"; tail "$c/log.fireFoam"; exit 1; }
    echo "== $name"
    if $MPIRUN -np 6 "$BUILD/vela" -strict -parallel -case "$v" > "$v/log.vela" 2>&1; then
        # shellcheck disable=SC2086
        compareParallel "$v" "$c" "$fields" $log || fail=1
        if ! $MPIRUN -np 6 "$BUILD/vela" -strict -parallel -case "${v}_control" > "${v}_control/log.vela" 2>&1; then
            echo "$name: control run failed"; fail=1
        # shellcheck disable=SC2086
        elif compareParallel "${v}_control" "$c" "$fields" $log > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela -parallel failed"; tail "$v/log.vela"; fail=1
    fi
done

# flameSpreadWaterSuppressionPanelSelfRestart: VelaCFD restarted from its
# own 0.25 s of flameSpreadWaterSuppressionPanel to 0.5 s, against OpenFOAM
# restarted from its own 0.25 s. The panel's filmPyrolysisRadiativeCoupledMixed
# writes refValue, refGradient and valueFraction, and the first step after
# the restart takes the energy equation's explicit fvc::laplacian(kappa, T)
# from them (mixed snGrad, before the condition updates). The control
# drops those entries from VelaCFD's written panel T (the condition then
# starts as fixedValue).
name=flameSpreadWaterSuppressionPanelSelfRestart
if [ -d "$FS" ] && { [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; }; then
    src="$WORK/flameSpreadWaterSuppressionPanel_vela" o="$WORK/flameSpreadWaterSuppressionPanel"
    if [ -d "$src/0.25" ] && [ -d "$o/0.25" ]; then
        echo "== $name"
        orr="$WORK/${name}_of" v="$WORK/${name}_vela"
        rm -rf "$orr" "$v" "${v}_control"
        for d in "$orr:$o" "$v:$src" "${v}_control:$src"; do
            dst=${d%%:*} from=${d#*:}
            mkdir -p "$dst"
            cp -r "$from/0" "$from/constant" "$from/system" "$from/0.25" "$dst/"
            fd -entry startFrom -set latestTime "$dst/system/controlDict"
            fd -entry endTime -set 0.5 "$dst/system/controlDict"
        done
        python3 - "${v}_control/0.25/pyrolysisRegion/T" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
i = s.index("\n    region0_to_pyrolysisRegion_coupledWall\n"); j = s.index("\n    }", i)
b = re.sub(r"\n\s+(refValue|refGradient|valueFraction)\s[^;]*;", "", s[i:j])
open(p, "w").write(s[:i] + b + s[j:])
PY
        (cd "$orr" && fireFoam > log.fireFoam 2>&1) ||
            { echo "$name: fireFoam restart failed"; tail "$orr/log.fireFoam"; exit 1; }
        restartCmp() {  # vela-case
            local rc=0
            # shellcheck disable=SC2086
            python3 "$COMPARE" "$1/0.5" "$orr/0.5" 1e-9 $GASFS || rc=1
            # shellcheck disable=SC2086
            python3 "$COMPARE" "$1/0.5/pyrolysisRegion" "$orr/0.5/pyrolysisRegion" 1e-9 $PANEL || rc=1
            python3 "$COMPARE" "$1/0.5/filmRegion" "$orr/0.5/filmRegion" 1e-9 deltaf Uf Tf@298 || rc=1
            patchDiff "$1/0.5/pyrolysisRegion/T" "$orr/0.5/pyrolysisRegion/T" \
                region0_to_pyrolysisRegion_coupledWall 1e-9 || rc=1
            return $rc
        }
        if vela "$v" "$v/log.vela"; then
            restartCmp "$v" || fail=1
            echo "  control: refValue, refGradient and valueFraction dropped from the panel's written T"
            if ! vela "${v}_control" "${v}_control/log.vela"; then
                echo "$name: control run failed"; fail=1
            elif restartCmp "${v}_control" > "${v}_control/compare.txt"; then
                echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
                cat "${v}_control/compare.txt"; fail=1
            else
                echo "  must-fail control: detected (as required)"
            fi
        else
            echo "$name: vela failed"; tail "$v/log.vela"; fail=1
        fi
    else
        echo "$name: needs flameSpreadWaterSuppressionPanel's runs"; fail=1
    fi
fi

# simplePMMApanelPar: simplePMMApanel (moveMesh true, qrHSource on) to
# 1000 s, its panel and gas decomposed simple (1 2 1: along the panel, so
# that every cell column lies on one processor), run on 2 processes
# by both codes: every processor's panel fields and moved points at 500
# and 1000 s, and the log's pyrolysis lines, at 1e-9. Must-fail control: A
# changed by 0.1%, decomposed.
name=simplePMMApanelPar
if [ -n "${VELA_CASES:-}" ] && [[ $name =~ $VELA_CASES ]]; then
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    newCase "$c" 1000 500
    for d in system system/panelRegion; do
        cat > "$c/$d/decomposeParDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (1 2 1); delta 0.001; }
EOF
    done
    (cd "$c" && decomposePar -force > log.decomposePar 2>&1 &&
        decomposePar -region panelRegion -force > log.decomposePar.panelRegion 2>&1) ||
        { echo "$name: decomposePar failed"; tail "$c"/log.decomposePar*; exit 1; }
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    perturbA "${v}_control" 1.001
    (cd "$c" && $MPIRUN -np 2 fireFoam -parallel > log.fireFoam 2>&1) ||
        { echo "$name: fireFoam -parallel failed"; tail "$c/log.fireFoam"; exit 1; }
    comparePanelPar() {  # vela-case of-case
        local rc=0 t p
        for t in 500 1000; do
            echo "  t = $t (both processors)"
            # shellcheck disable=SC2086
            NPROC=2 parFields "$1" "$2" "$t" panelRegion 1e-9 $PMMA || rc=1
            for p in 0 1; do
                pointsDiff "$1/processor$p/$t/panelRegion/polyMesh/points" \
                    "$2/processor$p/$t/panelRegion/polyMesh/points" 1e-9 || rc=1
            done
        done
        python3 "$COMPARE_LOG" "$1/log.vela" "$2/log.fireFoam" 1e-9 || rc=1
        return $rc
    }
    echo "== $name"
    if $MPIRUN -np 2 "$BUILD/vela" -strict -parallel -case "$v" > "$v/log.vela" 2>&1; then
        comparePanelPar "$v" "$c" || fail=1
        if ! $MPIRUN -np 2 "$BUILD/vela" -strict -parallel -case "${v}_control" > "${v}_control/log.vela" 2>&1; then
            echo "$name: control run failed"; fail=1
        elif comparePanelPar "${v}_control" "$c" > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela -parallel failed"; tail "$v/log.vela"; fail=1
    fi
fi

# flameSpreadWaterSuppressionPanelPar: the film-covered panel above
# decomposed in 2 along the panel's height (simple (1 1 2) for the gas, the
# film and the panel), 50 steps: the film's wall data reach the panel's
# coupled condition across processors. Every processor's gas, panel and
# film fields are compared at 1e-9 of the largest value, and the log's
# pyrolysis lines. Must-fail control: filmDeltaWet +0.1% as above.
name=flameSpreadWaterSuppressionPanelPar
if [ -d "$FS" ] && [ -n "${VELA_CASES:-}" ] && [[ $name =~ $VELA_CASES ]]; then
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    prepFilmPanel "$c"
    fd -entry endTime -set 0.25 "$c/system/controlDict"
    for d in "$c/system" "$c/system/filmRegion" "$c/system/pyrolysisRegion"; do
        cat > "$d/decomposeParDict" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (1 1 2); delta 0.001; }
EOD
    done
    (cd "$c" && decomposePar -force > log.decomposePar 2>&1 &&
        decomposePar -region filmRegion -force > log.decomposePar.filmRegion 2>&1 &&
        decomposePar -region pyrolysisRegion -force > log.decomposePar.pyrolysisRegion 2>&1) ||
        { echo "$c: decomposePar failed"; tail "$c"/log.decomposePar*; exit 1; }
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    for p in 0 1; do
        for f in T pyrolysisRegion/T; do
            fd -entry boundaryField/region0_to_pyrolysisRegion_coupledWall/filmDeltaWet -set 2.002e-4 \
                "${v}_control/processor$p/0/$f"
        done
    done
    (cd "$c" && $MPIRUN -np 2 fireFoam -parallel > log.fireFoam 2>&1) ||
        { echo "$name: fireFoam -parallel failed"; tail "$c/log.fireFoam"; exit 1; }
    echo "== $name"
    filmPar() {  # vela-case of-case
        local rc=0
        # shellcheck disable=SC2086
        NPROC=2 parFields "$1" "$2" 0.25 "" 1e-9 $GASFS || rc=1
        # shellcheck disable=SC2086
        NPROC=2 parFields "$1" "$2" 0.25 pyrolysisRegion 1e-9 $PANEL || rc=1
        NPROC=2 parFields "$1" "$2" 0.25 filmRegion 1e-9 deltaf Uf Tf@298 rhof alpha || rc=1
        python3 "$COMPARE_LOG" "$1/log.vela" "$2/log.fireFoam" 1e-9 || rc=1
        return $rc
    }
    if $MPIRUN -np 2 "$BUILD/vela" -strict -parallel -case "$v" > "$v/log.vela" 2>&1; then
        filmPar "$v" "$c" || fail=1
        echo "  control: filmDeltaWet 2e-4 -> 2.002e-4"
        if ! $MPIRUN -np 2 "$BUILD/vela" -strict -parallel -case "${v}_control" > "${v}_control/log.vela" 2>&1; then
            echo "$name: control run failed"; fail=1
        elif filmPar "${v}_control" "$c" > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "$name: vela -parallel failed"; tail "$v/log.vela"; fail=1
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all pyrolysis validation gates passed"
