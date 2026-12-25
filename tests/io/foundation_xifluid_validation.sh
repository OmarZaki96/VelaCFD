#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's XiFluid solver module (premixed and
# partially premixed combustion, b-Xi model) against stored OpenFOAM 13
# results (OpenFOAM v1912, which CI installs, has the older XiFoam):
#   - homogeneous: homogeneousMixture with hConst thermo (Tref defaults to
#     Tstd in OpenFOAM 13), LaunderSharmaKE, Gulder unstrained laminar flame
#     speed, Xi transport with the Gulder equilibrium, linear profile and KTS
#     generation rate, and a constantbXiIgnition fvModel in a cylinder cell
#     zone (constant/zonesGenerator) with the cylindrical XiCorr kernel
#     correction;
#   - stratified: inhomogeneousMixture with a stratified mixture fraction ft
#     and OpenFOAM 13's transported fuel fraction fu (its source from the b
#     equation's source terms), the RaviPetersen laminar flame speed,
#     Xi equilibrium with the cubic profile, kEpsilon with turbulence off
#     (nut frozen at its initial value), and the ignition starting at the
#     sixth step (before it fu = ft and the b diffusivity is alphaEff) with
#     the spherical XiCorr;
#   - multicycle: OpenFOAM 13's inhomogeneousEGRMixture (exhaust gas
#     fraction egr, transported; in the mixture, the residual fuel and the
#     Gulder flame speed) with the multiCycleConstantbXiIgnition fvModel:
#     three ignitions (every 6.3e-5 s), and after 4.3e-5 s of each cycle's
#     combustion the solver resets (burnt gas becomes exhaust gas, b and Xi
#     back to 1), twice; between the cycles it is not ignited. The fields
#     are compared after the first cycle, its reset and the pause (6e-5 s):
#     the second ignition starts in a moving gas with b exactly 1 ahead of
#     the kernel, and there OpenFOAM 13 itself is round-off chaotic (initial
#     egr changed by 1e-12 gives 8e-2 in b). The steps on which the b
#     equation is solved (ignited) are compared over all 14 steps. The heat
#     release is small: OpenFOAM 13 keeps hau at the reset, so the unburnt
#     temperature of the burnt cells drops by the heat of combustion.
#   - lean: stratified with OpenFOAM 13's leanInhomogeneousMixture (species
#     ft and b; fu = b ft + (1 - b) fres(ft) as v1912's inhomogeneousMixture).
# A closed 2-D box (symmetry planes), ignition in its corner, two PIMPLE outer
# iterations per step, tight solver tolerances. ha and hau are upwind in the
# multivariate scheme div(phi,ft_b_ha_hau), and Xi, k and epsilon are upwind:
# with limitedLinear the limiters switch on round-off of the near-uniform
# fields (the tutorials then agree only to ~1e-6). For the same reason the
# mesh points are OpenFOAM 13 blockMesh's (stored): ahead of the flame b is
# exactly 1, its gradient is a sum of face areas, and the flame normal
# grad(b)/|grad(b)| there is the round-off of the face areas.
# Must-fail controls: ignition strength 2 -> 2.002 (homogeneous),
# RaviPetersen TRef 300 -> 300.3 (stratified, lean), initial egr 0.05 -> 0.0505 and
# combustion duration 4.3e-5 -> 3.3e-5 (reset a step earlier) (multicycle).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_xifluid_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_xifluid_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_xifluid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationXiFluid"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_XIFLUID_TOL:-1e-8}
DT=1e-05
NSTEPS=12
END=0.00012
MCEND=0.00014
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal [patch type]
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    "(left|right|bottom|top)" { type symmetryPlane; }\n    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

names() {  # case
    case $1 in
        homogeneous) echo "U p T Tu b Xi k epsilon nut alphat" ;;
        stratified) echo "U p T Tu b ft fu alphat rho" ;;
        lean) echo "U p T Tu b ft alphat rho" ;;
        *) echo "U p T Tu b ft fu egr Xi k epsilon nut alphat rho" ;;
    esac
}

compareTime() {  # case
    if [ "$1" = multicycle ]; then echo 6e-05; else echo "$END"; fi
}

# The times of the steps that solve the b equation (ignited), from a log.
ignitedTimes() {  # log
    awk '/^Time = /{t=$3; sub(/s$/, "", t)} /Solving for b,/{if (t != last) {print t; last=t}}' "$1"
}

hConst() {  # W Cp Hf
    printf 'specie { molWeight %s; } thermodynamics { Cp %s; Hf %s; } transport { mu 1.8e-05; Pr 0.7; }' "$1" "$2" "$3"
}

setUp() {  # dir case control
    local c=$1 k=$2 ctl=$3
    local end=$END nsteps=$NSTEPS
    if [ "$k" = multicycle ]; then end=$MCEND; nsteps=2; fi
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ((0 0 0) (6 0 0) (6 6 0) (0 6 0) (0 0 0.25) (6 0 0.25) (6 6 0.25) (0 6 0.25));
blocks (hex (0 1 2 3 4 5 6 7) (24 24 1) simpleGrading (1 1 1));
boundary
(
    left { type symmetryPlane; faces ((0 4 7 3)); }
    right { type symmetryPlane; faces ((1 2 6 5)); }
    bottom { type symmetryPlane; faces ((0 1 5 4)); }
    top { type symmetryPlane; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver XiFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT $DT;
writeControl timeStep; writeInterval $nsteps; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss limitedLinearV 1;
    div(phi,ft_b_ha_hau) Gauss multivariateSelection
    {
        ft limitedLinear01 1;
        fu limitedLinear01 1;
        egr limitedLinear01 1;
        b limitedLinear01 1;
        ha upwind;
        hau upwind;
    };
    div(phi,K) Gauss limitedLinear 1;
    div(phiXi,Xi) Gauss upwind;
    div(phiSt,b) Gauss limitedLinear01 1;
    div(U) Gauss linear;
    div((Su*n)) Gauss linear;
    div((U+((Su*Xi)*n))) Gauss linear;
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(p|rho)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(p|rho)Final" { $p; }
    "(U|ft|fu|egr|b|Su|Xi|ha|hau|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|ft|fu|egr|b|Su|Xi|ha|hau|k|epsilon)Final" { $U; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary zonesGenerator
      echo 'ignition { type cylinder; zoneType cell; moveUpdate false; point1 (0 0 -1); point2 (0 0 1); radius 0.0008; }'
    } > "$c/constant/zonesGenerator"

    local strength=2 tref=300 egr0=0.05 combustion=4.3e-05
    if [ "$ctl" = 1 ] && [ "$k" = homogeneous ]; then strength=2.002; fi
    if [ "$ctl" = 1 ] && { [ "$k" = stratified ] || [ "$k" = lean ]; }; then tref=300.3; fi
    if [ "$ctl" = 1 ] && [ "$k" = multicycle ]; then egr0=0.0505; fi
    if [ "$ctl" = 2 ] && [ "$k" = multicycle ]; then combustion=3.3e-05; fi
    if [ "$k" = multicycle ]; then
        { header dictionary physicalProperties
          cat <<EOF
thermoType
{
    type heheuPsiThermo; mixture inhomogeneousEGRMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy absoluteEnthalpy;
}
stoichiometricAirFuelMassRatio 15.675;
fuel { $(hConst 44.0 1700 -2350000) }
oxidant { $(hConst 28.9 1000 0) }
burntProducts { $(hConst 28.5 1300 -200000) }
EOF
        } > "$c/constant/physicalProperties"
        { header dictionary combustionProperties
          cat <<'EOF'
laminarFlameSpeed
{
    model unstrained;
    unstrainedLaminarFlameSpeed
    {
        model Gulder; fuel Propane;
        Propane { W 0.446; eta 0.12; xi 4.95; alpha 1.77; beta -0.2; f 2.3; }
    }
}
flameWrinkling
{
    model transport;
    equilibrium { model Gulder; }
    profile { model linear; }
    generationRate { model KTS; }
}
EOF
        } > "$c/constant/combustionProperties"
        { header dictionary fvModels
          cat <<EOF
ignition
{
    type multiCycleConstantbXiIgnition; cellZone ignition;
    start 0; duration 2.5e-05; strength 2; period 6.3e-05; combustionDuration $combustion;
    XiCorr { type cylindrical; cellZone all; thickness 0.00025; cylinderFraction 0.25; }
}
EOF
        } > "$c/constant/fvModels"
        { header dictionary momentumTransport
          echo 'simulationType RAS; RAS { model LaunderSharmaKE; turbulence on; printCoeffs off; }'
        } > "$c/constant/momentumTransport"
        local ftm
        ftm=$(python3 -c 'n=24
print("nonuniform List<scalar> %d(%s)" % (n*n, " ".join("%.17g" % (0.05 + 0.025*(i + 0.5)/n) for j in range(n) for i in range(n))))')
        field "$c/0/ft" volScalarField '[0 0 0 0 0 0 0]' "$ftm"
        field "$c/0/fu" volScalarField '[0 0 0 0 0 0 0]' "$ftm"
        field "$c/0/egr" volScalarField '[0 0 0 0 0 0 0]' "uniform $egr0"
    elif [ "$k" = homogeneous ]; then
        { header dictionary physicalProperties
          cat <<EOF
thermoType
{
    type heheuPsiThermo; mixture homogeneousMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy absoluteEnthalpy;
}
reactants { $(hConst 29.0 1100 -50000) }
products { $(hConst 28.0 1400 -2900000) }
EOF
        } > "$c/constant/physicalProperties"
        { header dictionary combustionProperties
          cat <<'EOF'
laminarFlameSpeed
{
    model unstrained;
    unstrainedLaminarFlameSpeed
    {
        model Gulder; equivalenceRatio 1; fuel Propane;
        Propane { W 0.446; eta 0.12; xi 4.95; alpha 1.77; beta -0.2; f 2.3; }
    }
}
flameWrinkling
{
    model transport;
    equilibrium { model Gulder; }
    profile { model linear; }
    generationRate { model KTS; }
}
EOF
        } > "$c/constant/combustionProperties"
        { header dictionary fvModels
          cat <<EOF
ignition
{
    type constantbXiIgnition; cellZone ignition; start 0; duration 0.003; strength $strength;
    XiCorr { type cylindrical; cellZone all; thickness 0.00025; cylinderFraction 0.25; }
}
EOF
        } > "$c/constant/fvModels"
        { header dictionary momentumTransport
          echo 'simulationType RAS; RAS { model LaunderSharmaKE; turbulence on; printCoeffs off; }'
        } > "$c/constant/momentumTransport"
    else
        local mixture=inhomogeneousMixture
        [ "$k" = lean ] && mixture=leanInhomogeneousMixture
        { header dictionary physicalProperties
          cat <<EOF
thermoType
{
    type heheuPsiThermo; mixture $mixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy absoluteEnthalpy;
}
stoichiometricAirFuelMassRatio 15.675;
fuel { $(hConst 44.0 1700 -2350000) }
oxidant { $(hConst 28.9 1000 0) }
burntProducts { $(hConst 28.5 1300 -2500000) }
EOF
        } > "$c/constant/physicalProperties"
        { header dictionary combustionProperties
          cat <<EOF
laminarFlameSpeed
{
    model unstrained;
    unstrainedLaminarFlameSpeed
    {
        model RaviPetersen; fuel Fuel;
        Fuel
        {
            TRef $tref;
            pPoints (1e5 2e5);
            EqRPoints (0.5 0.9 1.5);
            alpha (((0.02 0.35 -0.05) (0.02 0.3 -0.05)) ((0.01 0.4 -0.08) (0.01 0.36 -0.08)));
            beta (((1.9 0.2) (1.85 0.2)) ((1.7 0.3) (1.6 0.3)));
        }
    }
}
flameWrinkling
{
    model equilibrium;
    equilibrium { model Gulder; XiEqCoeff 0.62; }
    profile { model cubic; XiShapeCoeff 1; }
}
EOF
        } > "$c/constant/combustionProperties"
        { header dictionary fvModels
          echo 'ignition { type constantbXiIgnition; cellZone ignition; start 5.5e-05; duration 0.003; strength 2;'
          echo '    XiCorr { type spherical; cellZone all; sphereFraction 0.25; } }'
        } > "$c/constant/fvModels"
        { header dictionary momentumTransport
          echo 'simulationType RAS; RAS { model kEpsilon; turbulence off; printCoeffs off; }'
        } > "$c/constant/momentumTransport"
        # ft from 0.05 (left) to 0.075 (right), fu = ft.
        local ft
        ft=$(python3 -c 'n=24
print("nonuniform List<scalar> %d(%s)" % (n*n, " ".join("%.17g" % (0.05 + 0.025*(i + 0.5)/n) for j in range(n) for i in range(n))))')
        field "$c/0/ft" volScalarField '[0 0 0 0 0 0 0]' "$ft"
        [ "$k" = lean ] || field "$c/0/fu" volScalarField '[0 0 0 0 0 0 0]' "$ft"
    fi
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000'
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300'
    field "$c/0/Tu" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300'
    field "$c/0/b" volScalarField '[0 0 0 0 0 0 0]' 'uniform 1'
    field "$c/0/Xi" volScalarField '[0 0 0 0 0 0 0]' 'uniform 1'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 1.5'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 375'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0'
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0'
}

CASES=${VELA_XIFLUID_CASES:-homogeneous stratified multicycle lean}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in $CASES; do
        setUp "$WORK/ref-$k" "$k" 0
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed ($k)"; exit 1; }
        mkdir -p "$REF/$k"
        [ "$k" = multicycle ] && ignitedTimes "$WORK/ref-$k/log.foamRun" > "$REF/$k/ignited"
        for f in $(names "$k"); do gzip -9 -n -c "$WORK/ref-$k/$(compareTime "$k")/$f" > "$REF/$k/$f.gz"; done
    done
    gzip -9 -c "$WORK/ref-homogeneous/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

fail=0
for k in $CASES; do
    end=$(compareTime "$k")
    r="$WORK/reference-$k/$end"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $(names "$k"); do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done

    setUp "$WORK/case-$k" "$k" 0
    runVela "$WORK/case-$k"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$k/$end" "$r" "$TOL" $(names "$k"); then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    if [ "$k" = multicycle ]; then
        if ignitedTimes "$WORK/case-$k/log.vela" | diff - "$REF/$k/ignited"; then
            echo "PASS $k ignited steps ($(tr '\n' ' ' < "$REF/$k/ignited"))"
        else
            echo "FAIL $k ignited steps"; fail=1
        fi
    fi

    controls=1
    [ "$k" = multicycle ] && controls="1 2"
    for n in $controls; do
        setUp "$WORK/control$n-$k" "$k" "$n"
        runVela "$WORK/control$n-$k"
        # shellcheck disable=SC2046
        if python3 "$FIELDS" "$WORK/control$n-$k/$end" "$r" "$TOL" $(names "$k") > "$WORK/control$n-$k/compare.log" 2>&1; then
            cat "$WORK/control$n-$k/compare.log"
            echo "must-fail control PASSED: the comparison cannot see the $k control $n"; fail=1
        else
            echo "PASS must-fail control $n ($k)"
        fi
    done
done

[ "$fail" = 0 ] && echo "== foundation XiFluid validation: PASS" || { echo "== foundation XiFluid validation: FAIL"; exit 1; }
