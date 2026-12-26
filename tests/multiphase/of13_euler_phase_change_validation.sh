#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's heatTransferLimitedPhaseChange fvModel in
# the multiphaseEuler module (OpenFOAM 13's own algorithm):
#   - mDot = (1 - f) mDot + f (H1 (T1 - Tsat) + H2 (T2 - Tsat))/L with the
#     two-resistance heat transfer coefficients at residualAlpha 0 and
#     L = ha2(Tsat) - ha1(Tsat), updated by fvModels.correct() at the start
#     of each outer corrector and again before each pressure equation;
#   - the mass transfer in continuity, the compressibility equations and
#     momentum (posPart(S) U_other + fvm::Sp(negPart(S), U));
#   - the energy sources: hs(Tchange), optionally semi-implicit, and the
#     latent heat split by Lfraction = H2/(H1 + H2);
#   - two-resistance heat transfer (constant/heatTransfer entries
#     a_dispersedIn_b_inThe_c: spherical with the dispersed phase's
#     conductivity, RanzMarshall, constantNu) under linear blending.
# OpenFOAM v1912, which CI installs, has no such module, so the cases are
# compared with results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/multiphase/data/of13EulerPhaseChange.
#
# Case: a 2-D column of 6 x 20 cells, water below a steam layer with a steam
# pocket, the lower water superheated (376 K) and the upper subcooled
# (366 K) around Tsat 372.76 K, so that steam forms in one part and
# condenses in the other; steam enters through the floor and from an
# fvModels massSource; 6 steps of 2 ms, 3 outer correctors.
# Case semi: energySemiImplicit yes, mDot relaxation 1.
# Case explicit: energySemiImplicit no, mDot relaxation 0.7, constantNu in
# the steam for water drops.
# Must-fail controls: Tsat 373.13 K (semi), relaxation 0.77 (explicit).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/of13_euler_phase_change_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_phase_change_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_phase_change_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerPhaseChange"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_PHASE_CHANGE_TOL:-1e-8}
END_TIME=0.012
STORE="alpha.steam U.steam U.water p_rgh p T.steam T.water phaseChange:mDot"
COMPARE="alpha.steam U.steam U.water p_rgh p T.steam@373 T.water@372 phaseChange:mDot"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir semiImplicit relax Tsat nuSteam
    local c=$1 semi=$2 relax=$3 tsat=$4 nuSteam=$5
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.15 0 0) (0.15 0.5 0) (0 0.5 0)
    (0 0 0.025) (0.15 0 0.025) (0.15 0.5 0.025) (0 0.5 0.025)
);
blocks ( hex (0 1 2 3 4 5 6 7) (6 20 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((1 5 4 0)); }
    outlet { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime $END_TIME; deltaT 0.002;
writeControl timeStep; writeInterval 6;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable no; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss vanLeer;
    div(phir,alpha,alpha) Gauss vanLeer;
    div(alphaRhoPhi,U) Gauss upwind;
    div(phi,U) Gauss upwind;
    "div\(alphaRhoPhi,(h|e)\)" Gauss upwind;
    div(alphaRhoPhi,K) Gauss upwind;
    div(alphaRhoPhi,(p|rho)) Gauss upwind;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 2; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    p_rghFinal { \$p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "(e|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors 3; nCorrectors 2; nNonOrthogonalCorrectors 0; nEnergyCorrectors 2;
    faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } fields { phaseChange:mDot $relax; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary fvConstraints
      echo "limitp { type limitPressure; min 1e4; }"
    } > "$c/system/fvConstraints"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (steam water);
referencePhase water;
steam
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 3e-3; }
    residualAlpha 1e-6;
}
water
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 1e-4; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.steam 0.7; minPartlyContinuousAlpha.steam 0.3;
        minFullyContinuousAlpha.water 0.7; minPartlyContinuousAlpha.water 0.3;
    }
}
surfaceTension { steam_water { type constant; sigma 0.06; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    steam_dispersedIn_water { type SchillerNaumann; }
    water_dispersedIn_steam { type SchillerNaumann; }
}
virtualMass
{
    steam_dispersedIn_water { type constantCoefficient; Cvm 0.5; }
    water_dispersedIn_steam { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      echo "blending default;"
      echo "steam_dispersedIn_water_inThe_steam { type spherical; residualAlpha 1e-3; }"
      echo "steam_dispersedIn_water_inThe_water { type RanzMarshall; residualAlpha 1e-3; }"
      echo "water_dispersedIn_steam_inThe_water { type spherical; }"
      echo "water_dispersedIn_steam_inThe_steam { $nuSteam }"
    } > "$c/constant/heatTransfer"
    for ph in steam water; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    { header dictionary physicalProperties.steam
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 18.0153; }
    thermodynamics { Cp 2080; hf 0; Tref 372.76; hsRef 2675e3; }
    transport { mu 1.25e-05; Pr 1.0; }
}
EOF
    } > "$c/constant/physicalProperties.steam"
    { header dictionary physicalProperties.water
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18.0153; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4195; hf 0; Tref 372.76; esRef 417500; }
    transport { mu 2.8e-4; Pr 1.8; }
}
EOF
    } > "$c/constant/physicalProperties.water"
    cat > "$c/constant/fvModels" <<EOF
FoamFile { format ascii; class dictionary; object fvModels; }
massSource
{
    type massSource;
    phase steam;
    cellZone { type containsPoints; points ((0.0625 0.0375 0.0125)); }
    massFlowRate 2e-5;
}
phaseChange
{
    type heatTransferLimitedPhaseChange;
    libs ("libmultiphaseEulerFvModels.so");
    phases (steam water);
    energySemiImplicit $semi;
    pressureImplicit no;
    saturationTemperature { type constant; value $tsat; }
}
EOF

    # Fields (cells i fastest): steam above y = 0.4 and in a pocket
    # (0.05 < x < 0.1, 0.15 < y < 0.25); water at 376 K below y = 0.2 and
    # 366 K above.
    local fb="frontAndBack { type empty; }"
    local alpha tw
    alpha=$(python3 -c '
v=[]
for j in range(20):
    for i in range(6):
        x=(i+0.5)*0.025; y=(j+0.5)*0.025
        v.append("1" if y>0.4 or (0.05<x<0.1 and 0.15<y<0.25) else "0")
print("nonuniform List<scalar> 120 (" + " ".join(v) + ")")')
    tw=$(python3 -c '
print("nonuniform List<scalar> 120 (" + " ".join("376" if (j+0.5)*0.025<0.2 else "366" for j in range(20) for i in range(6)) + ")")')
    { header volScalarField alpha.steam
      echo "dimensions []; internalField $alpha; boundaryField {"
      echo "inlet { type fixedValue; value uniform 0.5; }"
      echo "outlet { type inletOutlet; phi phi.steam; inletValue uniform 1; value uniform 1; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/alpha.steam"
    { header volScalarField alpha.water
      echo "dimensions []; internalField uniform 0; boundaryField {"
      echo "inlet { type calculated; value uniform 0.5; } outlet { type calculated; value uniform 0; }"
      echo "walls { type calculated; value uniform 0; } $fb }"
    } > "$c/0/alpha.water"
    for ph in steam water; do
        local u="(0 0 0)"
        [ $ph = steam ] && u="(0 0.1 0)"
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform $u; boundaryField {"
          echo "inlet { type fixedValue; value uniform $u; }"
          echo "outlet { type pressureInletOutletVelocity; phi phi.$ph; value uniform $u; }"
          echo "walls { type fixedValue; value uniform (0 0 0); } $fb }"
          [ $ph = steam ] && echo "sources { massSource { type uniformInletOutlet; uniformInletValue (0 0.2 0); } }"
        } > "$c/0/U.$ph"
    done
    { header volScalarField T.steam
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 373; boundaryField {"
      echo "inlet { type fixedValue; value uniform 380; }"
      echo "outlet { type inletOutlet; phi phi.steam; inletValue uniform 373; value uniform 373; }"
      echo "walls { type zeroGradient; } $fb }"
      echo "sources { massSource { type uniformInletOutlet; uniformInletValue 385; } }"
    } > "$c/0/T.steam"
    { header volScalarField T.water
      echo "dimensions [0 0 0 1 0 0 0]; internalField $tw; boundaryField {"
      echo "inlet { type fixedValue; value uniform 376; }"
      echo "outlet { type inletOutlet; phi phi.water; inletValue uniform 366; value uniform 366; }"
      echo "walls { type zeroGradient; } $fb }"
    } > "$c/0/T.water"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type calculated; value uniform 1e5; } outlet { type calculated; value uniform 1e5; }"
      echo "walls { type calculated; value uniform 1e5; } $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type fixedFluxPressure; value uniform 1e5; }"
      echo "outlet { type prghTotalPressure; p0 uniform 1e5; U U.steam; phi phi.steam; rho rho.steam; value uniform 1e5; }"
      echo "walls { type fixedFluxPressure; value uniform 1e5; } $fb }"
    } > "$c/0/p_rgh"
}

NU_RM="type RanzMarshall;"
NU_CONST="type constantNu; Nu 4;"
writeSemi() { writeCase "$1" yes 1 "${2:-372.76}" "$NU_RM"; }
writeExplicit() { writeCase "$1" no "${2:-0.7}" 372.76 "$NU_CONST"; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in semi explicit; do
        c=$WORK/$k
        rm -rf "${c:?}"
        if [ $k = semi ]; then writeSemi "$c"; else writeExplicit "$c"; fi
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; exit 1; }
        mkdir -p "$REF/$k"
        for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$k/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

fail=0
for k in semi explicit; do
    ref=$WORK/ref-$k
    rm -rf "${ref:?}"; mkdir -p "$ref"
    for f in $STORE; do gunzip -c "$REF/$k/$f.gz" > "$ref/$f"; done
    c=$WORK/$k
    rm -rf "${c:?}"
    if [ $k = semi ]; then writeSemi "$c"; else writeExplicit "$c"; fi
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed ($k)"; exit 1; }
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed ($k)"; tail -20 "$c/log.vela"; exit 1; }
    if grep -q "\[approximated\]" "$c/log.vela"; then
        echo "FAIL: $k ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$c/log.vela" | head -3; exit 1
    fi
    grep -q "min/mean/max mDot = -" "$c/log.vela" || { echo "FAIL: $k has no evaporation (negative mDot)"; fail=1; }
    if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" $COMPARE; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
    # Must-fail controls.
    ctl=$WORK/control-$k
    rm -rf "${ctl:?}"
    if [ $k = semi ]; then
        writeSemi "$ctl" 373.13; what="Tsat 373.13 K"
        grep -q "value 373.13" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    else
        writeExplicit "$ctl" 0.77; what="mDot relaxation 0.77"
        grep -q "phaseChange:mDot 0.77" "$ctl/system/fvSolution" || { echo "control edit failed ($k)"; exit 1; }
    fi
    cp -r "$c/constant/polyMesh" "$ctl/constant/"
    (cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the $k control"; exit 1; }
    if python3 "$FIELDS" "$ctl/$END_TIME" "$ref" "$TOL" $COMPARE > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the phase change ($what)"; fail=1
    else
        echo "PASS must-fail control ($what)"
    fi
done

[ $fail = 0 ] && echo "of13EulerPhaseChange: all cases passed" || { echo "of13EulerPhaseChange: FAILED"; exit 1; }
