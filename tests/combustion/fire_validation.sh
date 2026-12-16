#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the fire solver: VelaCFD (the `vela` command, as
# fireFoam) against a real OpenFOAM installation, on the fireFoam tutorial
# smallPoolFire2D (a methane pool fire: singleStepReactingMixture, LES
# kEqn, prghTotalHydrostaticPressure sides and outlet, the hydrostatic
# initialisation of p_rgh from ph_rgh, pRef and hRef):
#   - smallPoolFire2D: the eddy dissipation model (EDM, explicit), no
#     radiation, 20 steps of 1 ms;
#   - smallPoolFire3D: the 3-D tutorial set up the same way, on a
#     20 x 20 x 20 mesh;
#   - smallPoolFire2DRadiation: the tutorial's fvDOM with
#     greyMeanAbsorptionEmission, solved every 2 steps, 6 steps;
#   - smallPoolFire2DSoot: as Radiation with the mixtureFractionSoot field;
#   - smallPoolFire2DWideBand / MultiBand: fvDOM with two bands
#     (wideBandAbsorptionEmission, multiBandAbsorptionEmission) and
#     multiBandAbsorption walls;
#   - smallPoolFire2DP1Scatter / P1MultiBand: P1 with constantScatter, and
#     P1 with multiBandAbsorptionEmission;
#   - smallPoolFire2DInfinitelyFast: infinitelyFastChemistry (C 5) in the
#     semi-implicit form, 20 steps;
#   - smallPoolFire2DDiffusion: the diffusion combustion model (C 4);
#   - smallPoolFire2DFSD: the flame surface density model FSD (relaxation
#     flame-area rate, FSDomega and ft written);
#   - smallPoolFire2DZone: zoneCombustion around EDM (semi-implicit), the
#     reaction kept to the cells below y = 0.15;
#   - smallPoolFire2DAdjustable: EDM semi-implicit with the tutorial's
#     adjustTimeStep (maxCo 0.5, fireFoam's multi-region time step), to
#     30 ms.
# The scalars and k are convected upwind (the tutorial's limitedLinear01
# switches on round-off in the uniform ambient air) and every equation is
# solved to 1e-13 or tighter, so the runs agree to round-off; they are
# compared at 1e-9. VelaCFD runs with -strict, so every setting of these
# cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the molecular weight
# of CH4 changed by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs smallPoolFire2D twice with binary output and
# requires identical bytes; its control changes the CH4 molecular weight by
# one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/fire_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: fire_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v fireFoam >/dev/null || { echo "OpenFOAM is not sourced (fireFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/fireFoam/LES/smallPoolFire2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/fireFoam/LES/smallPoolFire2D"
echo "== OpenFOAM: $(command -v fireFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # dst endTime [tutorial, default smallPoolFire2D]
    rm -rf "$1"
    cp -r "${3:-$TUT}" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/[1-9]* "$1"/0.[0-9]* "$1"/log.* "$1"/constant/polyMesh
    (cd "$1" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1) || { echo "$1: meshing failed"; exit 1; }
    cp "$1/0/ph_rgh.orig" "$1/0/ph_rgh"
    local C="$1/system/controlDict"
    for e in "writeFormat ascii" "writePrecision 17" "adjustTimeStep no" "deltaT 0.001" "endTime $2" \
             "writeControl timeStep" "writeInterval 10" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$C"
    done
    local S="$1/system/fvSolution"
    local P='{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }'
    local B='{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 1000; }'
    for k in p_rgh p_rghFinal ph_rgh; do fd -entry "solvers/$k" -set "$P" "$S"; done
    for k in rho rhoFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' "$S"
    done
    fd -entry 'solvers/"(U|Yi|k|h|FSDomega)"' -set "$B" "$S"
    fd -entry 'solvers/"(U|Yi|k|h|FSDomega)Final"' -set "$B" "$S"
    fd -entry solvers/Ii -set "$B" "$S"
    fd -entry 'divSchemes/div(phi,Yi_h)' -set 'Gauss upwind' "$1/system/fvSchemes"
    fd -entry 'divSchemes/div(phi,k)' -set 'Gauss upwind' "$1/system/fvSchemes"
    fd -entry radiationModel -set none "$1/constant/radiationProperties"
}
perturbW() {  # case factor|ulp
    python3 - "$1/constant/thermo.compressibleGas" "$2" <<'PY'
import math, re, sys
p, how = sys.argv[1], sys.argv[2]
s = open(p).read()
i = re.search(r"^CH4\s*\{", s, re.M).end()
m = re.compile(r"(molWeight\s+)([-+0-9.eE]+)").search(s, i)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: CH4 molWeight {old!r} -> {new!r}")
PY
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A loose=()  # extra fields compared at 1e-7
FIELDS="U p p_rgh T CH4 O2 N2 CO2 H2O k nut alphat phi rho Qdot"

c="$WORK/smallPoolFire2D"
newCase "$c" 0.02
cases+=("smallPoolFire2D 0.02 $FIELDS")

# smallPoolFire3D: the 3-D tutorial (topoSet pool, createPatch) on a
# 20 x 20 x 20 mesh instead of 60 x 60 x 60, set up as smallPoolFire2D.
c="$WORK/smallPoolFire3D"
TUT3D="$(dirname "$TUT")/smallPoolFire3D"
rm -rf "$c" && cp -r "$TUT3D" "$c.src" && chmod -R u+w "$c.src"
sed -i 's/(60 60 60)/(20 20 20)/' "$c.src/system/blockMeshDict"
# v1912 prghTotalHydrostaticPressure never reads gamma (-strict refuses it).
sed -i '/gamma *1;/d' "$c.src/0/p_rgh"
newCase "$c" 0.02 "$c.src"
rm -rf "$c.src"
cases+=("smallPoolFire3D 0.02 $FIELDS")

c="$WORK/smallPoolFire2DRadiation"
newCase "$c" 0.006
fd -entry writeInterval -set 6 "$c/system/controlDict"
fd -entry radiationModel -set fvDOM "$c/constant/radiationProperties"
fd -entry solverFreq -set 2 "$c/constant/radiationProperties"
cases+=("smallPoolFire2DRadiation 0.006 $FIELDS G qr ILambda_0_0 ILambda_5_0")

# Radiation submodels. Soot: mixtureFractionSoot is an output field
# (sootMax CO2/Yprod0(CO2)) on top of the tutorial's fvDOM.
radCase() {  # name
    c="$WORK/$1"
    newCase "$c" 0.006
    fd -entry writeInterval -set 6 "$c/system/controlDict"
    fd -entry radiationModel -set fvDOM "$c/constant/radiationProperties"
    fd -entry solverFreq -set 2 "$c/constant/radiationProperties"
}
radCase smallPoolFire2DSoot
fd -entry sootModel -set 'mixtureFractionSoot<gasHThermoPhysics>' "$c/constant/radiationProperties"
cases+=("smallPoolFire2DSoot 0.006 $FIELDS G qr soot")

# Banded fvDOM: wide-band walls (one grey-ish wall at emissivity 0.7) and
# two bands. wideBandAbsorptionEmission sets each band's absorption from the
# species and emits each band's share of the black body (Planck fractions)
# and of the heat release; multiBandAbsorptionEmission absorbs in band 0 only.
wideBandWalls() {  # case (v1912 needs per-band wall properties with two bands)
    sed -i 's/greyDiffusiveRadiation/wideBandDiffusiveRadiation/' "$1/0/IDefault"
    local B="$1/constant/boundaryRadiationProperties"
    for p in base outlet sides inlet; do
        local e="(1 1)"; [ "$p" = outlet ] && e="(0.7 0.4)"
        fd -entry "$p" -set "{ type opaqueDiffusive; wallAbsorptionEmissionModel { type multiBandAbsorption; \
absorptivity $e; emissivity $e; } }" "$B"
    done
}
radCase smallPoolFire2DWideBand
wideBandWalls "$c"
fd -entry absorptionEmissionModel -set wideBandAbsorptionEmission "$c/constant/radiationProperties"
python3 - "$c/constant/radiationProperties" <<'PY'
import sys
p = sys.argv[1]
def sp(a0, a1, inv, hi):
    lo = " ".join(["0"] * 6)
    return (f"{{ Tcommon 200; invTemp {inv}; Tlow 200; Thigh 2500; loTcoeffs ({lo}); "
            f"hiTcoeffs ({' '.join(str(x) for x in hi)}); }}")
co2 = [18.741, -121.31e3, 273.5e6, -194.05e9, 56.31e12, -5.8169e15]
h2o = [-0.23093, -1.12390e3, 9.4153e6, -2.99885e9, 0.51382e12, -1.868e10]
ch4 = [6.6334, -0.0035686, 1.6682e-8, 2.5611e-10, -2.6558e-14, 0]
def band(lim, ehrr, f):
    return (f"{{ bandLimits ({lim[0]} {lim[1]}); EhrrCoeff {ehrr}; species {{ "
            f"CO2 {sp(0, 0, 'true', [f * x for x in co2])} H2O {sp(0, 0, 'true', [x / f for x in h2o])} "
            f"CH4 {sp(0, 0, 'false', ch4)} }} }}")
s = open(p).read()
s += ("\nwideBandAbsorptionEmissionCoeffs\n{\n    lookUpTableFileName none;\n"
      f"    band0 {band((1.0e-6, 2.63e-6), 0.2, 2.0)}\n"
      f"    band1 {band((2.63e-6, 20e-6), 0.1, 0.5)}\n}}\n")
open(p, "w").write(s)
PY
cases+=("smallPoolFire2DWideBand 0.006 $FIELDS G qr ILambda_0_0 ILambda_5_1")

radCase smallPoolFire2DMultiBand
wideBandWalls "$c"
fd -entry absorptionEmissionModel -set multiBandAbsorptionEmission "$c/constant/radiationProperties"
fd -entry multiBandAbsorptionEmissionCoeffs -set '{ absorptivity (0.5 0.2); emissivity (0.5 0.2); }' \
    "$c/constant/radiationProperties"
cases+=("smallPoolFire2DMultiBand 0.006 $FIELDS G qr ILambda_0_0 ILambda_5_1")

# P1 with constantScatter (gammaRad = 1/(3a + sigma(3 - C))) and P1 with
# multiBandAbsorptionEmission (band 0's absorptivity and emissivity).
radCase smallPoolFire2DP1Scatter
fd -entry radiationModel -set P1 "$c/constant/radiationProperties"
fd -entry constantAbsorptionEmissionCoeffs/absorptivity -set 'absorptivity [0 -1 0 0 0 0 0] 0.5' \
    "$c/constant/radiationProperties"
fd -entry absorptionEmissionModel -set constantAbsorptionEmission "$c/constant/radiationProperties"
fd -entry scatterModel -set constantScatter "$c/constant/radiationProperties"
fd -entry constantScatterCoeffs -set '{ sigma sigma [0 -1 0 0 0 0 0] 2; C C [0 0 0 0 0 0 0] 0.4; }' \
    "$c/constant/radiationProperties"
fd -entry outlet/emissivity -set 0.7 "$c/constant/boundaryRadiationProperties"
for k in G GFinal; do fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }' \
    "$c/system/fvSolution"; done
cases+=("smallPoolFire2DP1Scatter 0.006 $FIELDS G qr")

radCase smallPoolFire2DP1MultiBand
fd -entry radiationModel -set P1 "$c/constant/radiationProperties"
fd -entry absorptionEmissionModel -set multiBandAbsorptionEmission "$c/constant/radiationProperties"
fd -entry multiBandAbsorptionEmissionCoeffs -set '{ absorptivity (0.5 0.2); emissivity (0.3 0.2); }' \
    "$c/constant/radiationProperties"
for p in base outlet sides inlet; do
    e="(1 1)"; [ "$p" = outlet ] && e="(0.6 0.9)"
    fd -entry "$p" -set "{ type opaqueDiffusive; wallAbsorptionEmissionModel { type multiBandAbsorption; \
absorptivity $e; emissivity $e; } }" "$c/constant/boundaryRadiationProperties"
done
for k in G GFinal; do fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }' \
    "$c/system/fvSolution"; done
cases+=("smallPoolFire2DP1MultiBand 0.006 $FIELDS G qr")

c="$WORK/smallPoolFire2DInfinitelyFast"
newCase "$c" 0.02
fd -entry combustionModel -set infinitelyFastChemistry "$c/constant/combustionProperties"
fd -entry infinitelyFastChemistryCoeffs -set '{ semiImplicit yes; C 5; }' "$c/constant/combustionProperties"
cases+=("smallPoolFire2DInfinitelyFast 0.02 $FIELDS")

# The diffusion model: wFuel = C muEff |grad(YCH4) & grad(YO2)|.
c="$WORK/smallPoolFire2DDiffusion"
newCase "$c" 0.02
fd -entry combustionModel -set diffusion "$c/constant/combustionProperties"
fd -entry diffusionCoeffs -add '{ semiImplicit no; C 4; oxidant O2; }' "$c/constant/combustionProperties"
cases+=("smallPoolFire2DDiffusion 0.02 $FIELDS")

# FSD (flame surface density, relaxation flame-area model with the
# methane coefficients of the OpenFOAM 2.x tutorial): FSDomega transported,
# the fuel rate from a beta pdf of the mixture fraction ft.
c="$WORK/smallPoolFire2DFSD"
newCase "$c" 0.02
fd -entry combustionModel -set FSD "$c/constant/combustionProperties"
fd -entry FSDCoeffs -add '{ semiImplicit no; Cv 0.1; ftVarMin 1e-2; reactionRateFlameArea relaxation;
    fuel Methane; relaxationCoeffs { Methane { omega0 0.5; eta -0.013; omegaMin 0.01; sigmaExt 470; }
    C 2.0; alpha 1.0; } }' "$c/constant/combustionProperties"
fd -entry 'divSchemes/div(phi,FSDomega)' -set 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(U)' -add 'Gauss linear' "$c/system/fvSchemes"
cases+=("smallPoolFire2DFSD 0.02 $FIELDS ft")
# FSDomega is compared at 1e-7: in the uniform ambient air grad(ft) is
# round-off, so the flame normal and the strain rate of the source there are
# set by the order of the arithmetic (OpenFOAM against itself with one ULP
# in a molecular weight agrees to 3e-11, but VelaCFD's gradient sums round
# differently). Those cells have ft < 0 and do not burn: wFuel, Qdot and the
# species agree to 1e-11.
loose[smallPoolFire2DFSD]="FSDomega"

# zoneCombustion: EDM (semi-implicit) acting
# in the cell zone y < 0.15 only.
c="$WORK/smallPoolFire2DZone"
newCase "$c" 0.02
# v1912 reads only the model type from zoneCombustionProperties; the
# coefficients (and active) of singleStepCombustion models come from
# combustionProperties.
cat > "$c/constant/zoneCombustionProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object zoneCombustionProperties; }
combustionModel EDM;
DICT
fd -entry EDMCoeffs/semiImplicit -set yes "$c/constant/combustionProperties"
fd -entry combustionModel -set zoneCombustion "$c/constant/combustionProperties"
fd -entry zoneCombustionCoeffs -add '{ zones (flame); }' "$c/constant/combustionProperties"
cat > "$c/system/topoSetDict.zone" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name flame; type cellZoneSet; action new;
      source boxToCell; sourceInfo { box (-0.5 0 -1) (0.5 0.15 1); } }
);
DICT
(cd "$c" && topoSet -dict system/topoSetDict.zone > log.topoSet.zone 2>&1) || { echo "$c: topoSet failed"; exit 1; }
cases+=("smallPoolFire2DZone 0.02 $FIELDS")

c="$WORK/smallPoolFire2DAdjustable"
newCase "$c" 0.03
fd -entry adjustTimeStep -set yes "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 0.03 "$c/system/controlDict"
fd -entry EDMCoeffs/semiImplicit -set yes "$c/constant/combustionProperties"
cases+=("smallPoolFire2DAdjustable 0.03 $FIELDS")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && fireFoam > log.fireFoam 2>&1) || { echo "$name: fireFoam failed"; tail "$c/log.fireFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (fireFoam)" "$v/log.vela" || { echo "$name: vela did not run fireFoam"; fail=1; }
    echo "== $name (t = $t)"
    # The hydrostatic initialisation writes ph_rgh into 0.
    python3 "$COMPARE" "$v/0" "$c/0" 1e-9 ph_rgh || fail=1
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-9 $fields || fail=1
    if [ -n "${loose[$name]:-}" ]; then
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$v/$t" "$c/$t" 1e-7 ${loose[$name]} || fail=1
    fi
    perturbW "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-9 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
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
# output); one ULP in the CH4 molecular weight gives different bytes.
d="$WORK/smallPoolFire2D_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/smallPoolFire2D" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.fireFoam
    cp "$d$k/0/ph_rgh.orig" "$d$k/0/ph_rgh"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
    fd -entry endTime -set 0.01 "$d$k/system/controlDict"
done
perturbW "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (smallPoolFire2D, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.01" "${d}2/0.01" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.01" "${d}ulp/0.01" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all fireFoam validation gates passed"
