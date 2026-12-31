#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's aerosol (titania) models in the
# multiphaseEuler module (OpenFOAM 13's own algorithm):
#   - a population balance of fractal aggregates (shapeModel fractal): per
#     size group the surface-area-to-volume ratio kappa with its transport
#     equation (fractal::correct, before the velocity group's scale), the
#     collision diameters, and the kappa carried by coalescence;
#   - DahnekeInterpolation coalescence (Brownian and ballistic collisions,
#     the gas mean free path from sigma, the Cunningham correction);
#   - KochFriedlanderSintering (fvModels) in the kappa equations;
#   - aerosolDrag and constantNu heat transfer, both under timeScaleFiltered
#     (OpenFOAM 13's residualAlpha default sqrt(ra1 ra2) for the heat
#     transfer);
#   - reactionDrivenPhaseChange: the TiO2 the vapour's reaction makes becomes
#     particles (mDot = alpha1 R(TiO2)), into the size groups through their
#     `sources` (distributionSizeGroup, uniformFixedValueSurfaceAreaVolumeRatio),
#     with the species, energy and dilatation-error parts;
#   - a reacting vapour (TiCl4 + O2 = TiO2 + 2 Cl2, EulerImplicit chemistry,
#     janaf/sutherland species) and phasePressure particles.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/of13EulerTitania.
#
# Case: a 2-D channel of 24 x 4 cells (50 mm x 5 mm) at 1300 K, the vapour
# entering at 0.2 m/s with 0.86 % TiCl4 and 1.55 % O2 in argon; particles
# everywhere at a background fraction 1e-6 (all in the smallest of six
# groups) so that no cell is near-empty; 5 steps of 0.1 ms. Convection is
# upwind (OpenFOAM's TVD limiters tie on uniform starts).
# Tolerance 1e-7: the largest group, which coalescence has just begun to
# fill (f5 ~ 2e-5), amplifies round-off; OpenFOAM 13 itself drifts 2e-7 in
# f5 when the start fraction is nudged by 1e-12 (Vela: 3e-8; every other
# field 3e-9 or better).
# Must-fail controls: the rate constant A 1 % higher (fields and size
# distributions); the sintering activation temperature Ta 1 % higher; in
# the surface variant, the surface rate constant 1 % higher.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/of13_euler_titania_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_titania_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_titania_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerTitania"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_TITANIA_TOL:-1e-7}
END_TIME=0.0005
NG=6
SG=""
for i in $(seq 0 $((NG - 1))); do SG="$SG f$i.particles kappa$i.particles"; done
STORE="alpha.particles alpha.vapour U.particles U.vapour p_rgh T.particles T.vapour TiCl4.vapour O2.vapour Cl2.vapour d.particles$SG"
SD="nd ac"
MDOT="tmp<reactionDrivenPhaseChange:mDot_TiO2>"
COMPARE="alpha.particles alpha.vapour U.particles U.vapour p_rgh T.particles@1300 T.vapour@1300 TiCl4.vapour O2.vapour Cl2.vapour d.particles$SG"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

scalarField() {  # file name dims internal inlet [extra]
    { header volScalarField "$2"
      echo "dimensions $3; internalField uniform $4; boundaryField {"
      echo "inlet { type fixedValue; value uniform $5; }"
      echo "outlet { type zeroGradient; }"
      echo "wall { type zeroGradient; }"
      echo "frontAndBack { type empty; } }"
      echo "${6:-}"
    } > "$1"
}

writeCase() {  # dir A sinteringTa
    local c=$1 A=${2:-8.29e4} Ta=${3:-3700.0}
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.05 0 0) (0.05 0.005 0) (0 0.005 0)
    (0 0 0.001) (0.05 0 0.001) (0.05 0.005 0.001) (0 0.005 0.001)
);
blocks ( hex (0 1 2 3 4 5 6 7) (24 4 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    wall { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application foamRun;
solver multiphaseEuler;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime $END_TIME;
deltaT 1e-4;
writeControl timeStep;
writeInterval 5;
writeFormat ascii;
writePrecision 17;
timeFormat general;
timePrecision 8;
adjustTimeStep no;
cacheTemporaryObjects ( reactionDrivenPhaseChange:mDot_TiO2 );
EOF
    } > "$c/system/controlDict"
    # populationBalanceSizeDistribution: a log-transformed, normalised number
    # density over a cylinder zone, and an area concentration over a box.
    { header dictionary functions
      cat <<'EOF'
nd
{
    type populationBalanceSizeDistribution; libs ("libmultiphaseEulerFunctionObjects.so");
    writeControl writeTime; populationBalance aggregates; setFormat raw;
    cellZone { type cylinder; point1 (0.01 0.0025 0.0005); point2 (0.04 0.0025 0.0005); radius 0.002; }
    functionType numberDensity; coordinateType projectedAreaDiameter;
    allCoordinates yes; normalise yes; logTransform yes;
}
ac
{
    type populationBalanceSizeDistribution; libs ("libmultiphaseEulerFunctionObjects.so");
    writeControl writeTime; populationBalance aggregates; setFormat raw;
    cellZone { type box; box (0.02 0 0) (0.05 1 1); }
    functionType areaConcentration; coordinateType area; weightType volumeConcentration;
}
mDot
{
    type writeObjects; libs ("libutilityFunctionObjects.so");
    writeControl writeTime; objects ( reactionDrivenPhaseChange:mDot_TiO2 );
}
EOF
    } > "$c/system/functions"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss upwind;
    div(phir,alpha) Gauss upwind;
    div(alphaRhoPhi,U) Gauss upwind;
    div(phi,U) Gauss upwind;
    "div\(alphaRhoPhi,(h|e)\)" Gauss upwind;
    div(alphaRhoPhi,K) Gauss upwind;
    div(alphaRhoPhi,Yi) Gauss upwind;
    div(alphaRhoPhi,(p|rho)) Gauss upwind;
    "div\(alphaPhi,f.*\)" Gauss upwind;
    "div\(alphaF.*Phi,kappa.*\)" Gauss upwind;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; fi upwind alphaRhoPhi.particles; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.*" { nCorrectors 1; nSubCycles 1; }
    aggregates { nCorrectors 1; tolerance 1e-4; scale true; sourceUpdateInterval 1; solveOnFinalIterOnly false; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000; }
    p_rghFinal { $p_rgh; }
    "(h|e).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000; }
    "(Yi|f|kappa).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000; }
}
PIMPLE
{
    nOuterCorrectors 1; nCorrectors 1; nEnergyCorrectors 1; nNonOrthogonalCorrectors 0;
    faceMomentum no; VmDdtCorrection no; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary phaseProperties
      echo "phases (particles vapour);"
      echo "populationBalances (aggregates);"
      echo "particles"
      echo "{"
      echo "    type purePhaseModel; diameterModel velocityGroup;"
      echo "    velocityGroupCoeffs { populationBalance aggregates; shapeModel fractal; sizeGroups ("
      python3 -c "
for i in range($NG): print('        { dSph %.4e; Df 1.8; alphaC 1; }' % (4e-10 * 1.4423 ** i))"
      echo "    ); }"
      echo "    residualAlpha 1e-15;"
      echo "}"
      cat <<'EOF'
vapour { type reactingPhaseModel; diameterModel none; residualAlpha 1e-5; }
blending { default { type continuous; phase vapour; } }
surfaceTension {}
populationBalanceCoeffs
{
    aggregates
    {
        continuousPhase vapour;
        coalescenceModels ( DahnekeInterpolation { sigma 340e-12; } );
        binaryBreakupModels ();
        breakupModels ();
    }
}
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    particles_dispersedIn_vapour
    {
        type timeScaleFiltered; minRelaxTime 1e-4;
        dragModel { type aerosolDrag; sigma 340e-12; }
    }
}
virtualMass {}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      cat <<'EOF'
blending default;
particles_dispersedIn_vapour
{
    type timeScaleFiltered; minRelaxTime 1e-4;
    heatTransferModel { type constantNu; Nu 1; }
}
EOF
    } > "$c/constant/heatTransfer"
    { header dictionary fvModels
      cat <<EOF
reactionDrivenPhaseChange
{
    type reactionDrivenPhaseChange; libs ("libmultiphaseEulerFvModels.so");
    phases (vapour particles); species (TiO2); energySemiImplicit no;
}
sintering
{
    type KochFriedlanderSintering; libs ("libmultiphaseEulerFvModels.so");
    populationBalance aggregates; Cs 8.3e24; n 4.0; m 1.0; Ta $Ta;
}
EOF
    } > "$c/constant/fvModels"
    { header dictionary momentumTransport.particles
      echo "simulationType RAS; RAS { model phasePressure; turbulence on; phasePressureCoeffs { preAlphaExp 500; expMax 1000; g0 1000; } }"
    } > "$c/constant/momentumTransport.particles"
    { header dictionary momentumTransport.vapour; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.vapour"
    { header dictionary combustionProperties.vapour; echo "combustionModel laminar;"; } > "$c/constant/combustionProperties.vapour"
    { header dictionary chemistryProperties.vapour
      cat <<EOF
chemistryType { solver EulerImplicit; }
chemistry on;
initialChemicalTimeStep 1e-07;
EulerImplicitCoeffs { cTauChem 1; }
reactions
{
    oxidation
    {
        type irreversibleArrhenius;
        reaction "O2^0 + TiCl4 = TiO2 + 2Cl2";
        A $A; beta 0.0; Ta 10680;
    }
}
EOF
    } > "$c/constant/chemistryProperties.vapour"
    { header dictionary physicalProperties.particles
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 79.8788; }
    equationOfState { rho 4230; }
    thermodynamics { hf -1.18307e+07; Cp 684.246; }
    transport { mu 1e-7; Pr 8e-6; }
}
EOF
    } > "$c/constant/physicalProperties.particles"
    { header dictionary physicalProperties.vapour
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
defaultSpecie Ar;
species (O2 TiCl4 TiO2 Cl2 Ar);
Ar
{
    specie { molWeight 39.948; }
    thermodynamics
    {
        Tlow 200; Thigh 6000; Tcommon 1000;
        highCpCoeffs (2.5 0 0 0 0 -745.375 4.37967491);
        lowCpCoeffs (2.5 0 0 0 0 -745.375 4.37967491);
    }
    transport { As 2.038169524e-6; Ts 165; }
}
O2
{
    specie { molWeight 31.99825; }
    thermodynamics
    {
        Tlow 200; Thigh 6000; Tcommon 1000;
        highCpCoeffs (3.66096083 6.56365523e-4 -1.41149485e-7 2.05797658e-11 -1.29913248e-15 -1215.97725 3.41536184);
        lowCpCoeffs (3.78245636 -2.99673415e-3 9.847302e-6 -9.68129508e-9 3.24372836e-12 -1063.94356 3.65767573);
    }
    transport { As 1.6934113e-6; Ts 127; }
}
TiCl4
{
    specie { molWeight 189.6908; }
    thermodynamics
    {
        Tlow 280; Thigh 5000; Tcommon 1000;
        highCpCoeffs (17.142643 1.0937087e-3 -1.0690311e-9 2.6616757e-13 -2.279448e-17 -101880.27 -67.640142);
        lowCpCoeffs (17.066042 1.5777168e-3 -1.0870376e-6 1.0390308e-9 -3.602253e-13 -101871.34 -67.308228);
    }
    transport { As 1.6934113e-6; Ts 127; }
}
TiO2
{
    specie { molWeight 79.8788; }
    thermodynamics
    {
        Tlow 280; Thigh 5000; Tcommon 1000;
        highCpCoeffs (6.8489151 4.2463461e-3 -3.0088984e-6 1.0602519e-9 -1.4379597e-13 -115992.46 -34.514106);
        lowCpCoeffs (-0.16117517 3.796666e-2 -6.515475e-5 5.2552136e-8 -1.6200051e-11 -114788.97 -1.8874035);
    }
    transport { As 1.6934113e-6; Ts 127; }
}
Cl2
{
    specie { molWeight 70.906; }
    thermodynamics
    {
        Tlow 200; Thigh 6000; Tcommon 1000;
        highCpCoeffs (4.74727508 -4.88581710e-4 2.68644306e-7 -2.43476548e-11 -1.03683148e-15 -1511.01862 -0.344539305);
        lowCpCoeffs (2.73638114 7.83525699e-3 -1.45104963e-5 1.25730834e-8 -4.13247143e-12 -1058.80114 9.44557148);
    }
    transport { As 1.6934113e-6; Ts 127; }
}
EOF
    } > "$c/constant/physicalProperties.vapour"
    # Fields.
    local fb="frontAndBack { type empty; }"
    for ph in particles vapour; do
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0.2 0 0); boundaryField {"
          echo "inlet { type fixedValue; value uniform (0.2 0 0); }"
          echo "outlet { type zeroGradient; }"
          if [ $ph = vapour ]; then echo "wall { type noSlip; }"; else echo "wall { type slip; }"; fi
          echo "$fb }"
        } > "$c/0/U.$ph"
        { header volScalarField "T.$ph"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 1300; boundaryField {"
          echo "inlet { type fixedValue; value uniform 1300; }"
          echo "outlet { type zeroGradient; }"
          echo "wall { type fixedValue; value uniform 1300; }"
          echo "$fb }"
        } > "$c/0/T.$ph"
    done
    scalarField "$c/0/alpha.particles" alpha.particles "[]" 1e-6 1e-6
    scalarField "$c/0/alpha.vapour" alpha.vapour "[]" 0.999999 0.999999
    scalarField "$c/0/TiCl4.vapour" TiCl4.vapour "[]" 8.572434e-3 8.572434e-3
    scalarField "$c/0/O2.vapour" O2.vapour "[]" 1.551577e-2 1.551577e-2
    scalarField "$c/0/Ar.vapour" Ar.vapour "[]" 0.975911796 0.975911796
    scalarField "$c/0/Ydefault.vapour" Ydefault.vapour "[]" 0 0
    local src="sources { reactionDrivenPhaseChange { type distributionSizeGroup; distribution { type fixedValue; value 4e-10; } } }"
    scalarField "$c/0/f0.particles" f0.particles "[]" 1 1 "$src"
    scalarField "$c/0/fDefault.particles" fDefault.particles "[]" 0 0 "$src"
    scalarField "$c/0/kappaDefault.particles" kappaDefault.particles "[0 -1 0 0 0 0 0]" 1.5e10 1.5e10 \
        "sources { reactionDrivenPhaseChange { type uniformFixedValueSurfaceAreaVolumeRatio; uniformValue 1.5e10; } }"
    for f in nut.particles:"[0 2 -1 0 0 0 0]" alphat.particles:"[1 -1 -1 0 0 0 0]"; do
        local n=${f%%:*} d=${f#*:}
        { header volScalarField "$n"
          echo "dimensions $d; internalField uniform 0; boundaryField {"
          echo "inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; }"
          echo "wall { type calculated; value uniform 0; } $fb }"
        } > "$c/0/$n"
    done
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type calculated; value uniform 1e5; } outlet { type calculated; value uniform 1e5; }"
      echo "wall { type calculated; value uniform 1e5; } $fb }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"
      echo "inlet { type fixedFluxPressure; value uniform 1e5; }"
      echo "outlet { type prghTotalPressure; U U.vapour; phi phi.vapour; rho rho.vapour; p0 uniform 1e5; value uniform 1e5; }"
      echo "wall { type fixedFluxPressure; value uniform 1e5; } $fb }"
    } > "$c/0/p_rgh"
}

# The surface variant (titaniaSynthesisSurface's additions): a second
# reaction on the particles' surface, irreversiblePhaseSurfaceArrhenius
# (rate times the particles' area per unit volume), feeding a second
# reactionDrivenPhaseChange whose size-group sources are
# interfacialGrowthSizeGroup and kappa sources ParkRogakSurfaceAreaVolumeRatio.
addSurface() {  # dir surfaceA
    local c=$1 As=${2:-4.9e1}
    python3 - "$c" "$As" <<'EOF'
import glob, sys
c, As = sys.argv[1], sys.argv[2]
def edit(p, a, b):
    s = open(p).read()
    if a not in s:
        sys.exit("addSurface: %s: no %r" % (p, a))
    open(p, "w").write(s.replace(a, b, 1))
edit(c + "/constant/physicalProperties.vapour", "species (O2 TiCl4 TiO2 Cl2 Ar);",
     "species (O2 TiCl4 TiO2 TiO2_s Cl2 Ar);")
with open(c + "/constant/physicalProperties.vapour", "a") as f:
    f.write("TiO2_s\n{\n    $TiO2;\n}\n")
edit(c + "/constant/chemistryProperties.vapour", "    }\n}\n",
     "    }\n    oxidationAtSurface\n    {\n        type irreversiblePhaseSurfaceArrhenius;\n"
     "        reaction \"O2^0 + TiCl4 = TiO2_s + 2Cl2\";\n        A %s; beta 0.0; Ta 8993; phase particles;\n"
     "    }\n}\n" % As)
edit(c + "/constant/fvModels", "sintering\n{",
     "surfaceReactionDrivenPhaseChange\n{\n    type reactionDrivenPhaseChange; libs (\"libmultiphaseEulerFvModels.so\");\n"
     "    phases (vapour particles); species (TiO2_s); energySemiImplicit no;\n}\nsintering\n{")
for f in glob.glob(c + "/0/f*.particles"):
    edit(f, "sources { reactionDrivenPhaseChange {",
         "sources { surfaceReactionDrivenPhaseChange { type interfacialGrowthSizeGroup; } reactionDrivenPhaseChange {")
for f in glob.glob(c + "/0/kappa*.particles"):
    edit(f, "sources { reactionDrivenPhaseChange {",
         "sources { surfaceReactionDrivenPhaseChange { type ParkRogakSurfaceAreaVolumeRatio; } "
         "reactionDrivenPhaseChange {")
EOF
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/titania
    rm -rf "${c:?}"
    writeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$c/$END_TIME/$MDOT" > "$REF/mDot_TiO2.gz"
    for d in $SD; do gzip -9 -n -c "$c/postProcessing/$d/$END_TIME/$d.xy" > "$REF/$d.xy.gz"; done
    c=$WORK/surface
    rm -rf "${c:?}"
    writeCase "$c"; addSurface "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (surface)"; exit 1; }
    mkdir -p "$REF/surface"
    for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/surface/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

fail=0
ref=$WORK/ref
rm -rf "${ref:?}"; mkdir -p "$ref"
for f in $STORE; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
for d in $SD; do gunzip -c "$REF/$d.xy.gz" > "$ref/$d.xy"; done
gunzip -c "$REF/mDot_TiO2.gz" > "$ref/$MDOT"
# The size distributions: every column within TOL of its largest value.
compareDistributions() {  # case
    local rc=0
    for d in $SD; do
        python3 - "$1/postProcessing/$d/$END_TIME/$d.xy" "$ref/$d.xy" "$TOL" <<'EOF' || rc=1
import sys
def rd(p):
    rows = [l.split() for l in open(p)]
    return rows[0][1:], [list(map(float, r)) for r in rows[1:]]
hv, v = rd(sys.argv[1]); hr, r = rd(sys.argv[2]); tol = float(sys.argv[3])
if hv != hr or len(v) != len(r):
    print("  %s: header or row count differs" % sys.argv[2]); sys.exit(1)
worst = 0.0
for c in range(len(hr)):
    sc = max(abs(x[c]) for x in r) or 1.0
    worst = max(worst, max(abs(a[c] - b[c]) / sc for a, b in zip(v, r)))
print("  %s: max column-relative diff %.2e" % (sys.argv[2].split("/")[-1], worst))
sys.exit(0 if worst <= tol else 1)
EOF
    done
    return $rc
}
c=$WORK/titania
rm -rf "${c:?}"
writeCase "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed"; exit 1; }
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
if grep -q "\[approximated\]" "$c/log.vela"; then
    echo "FAIL: ran approximated (not OpenFOAM 13's algorithm)"; grep "approximated" "$c/log.vela" | head -3; exit 1
fi
if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" $COMPARE; then echo "PASS titania"; else echo "FAIL titania"; fail=1; fi
if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" "$MDOT"; then echo "PASS titania cached mDot_TiO2"; else echo "FAIL titania cached mDot_TiO2"; fail=1; fi
if compareDistributions "$c"; then echo "PASS titania size distributions"; else echo "FAIL titania size distributions"; fail=1; fi
# The decomposed run: Vela's decomposePar (which must keep the size groups'
# `sources`), 2 ranks, reconstructPar, compared with the serial reference.
# Vela's 2-rank run is within 3e-8 of its serial one (f5, the amplifying
# group; the rest 1e-10 or better). Skipped without an MPI build.
MPIRUN="mpirun --oversubscribe"
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
if ! command -v mpirun > /dev/null || "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== decomposed run: SKIPPED (mpirun or an MPI build not found)"
else
    cp=$WORK/titania_par
    rm -rf "${cp:?}"
    writeCase "$cp"
    cp -r "$c/constant/polyMesh" "$cp/constant/"
    cat > "$cp/system/decomposeParDict" <<EOF
FoamFile { format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); }
EOF
    (cd "$cp" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { echo "vela decomposePar failed"; exit 1; }
    grep -q "^sources" "$cp/processor0/0/f0.particles" || { echo "FAIL decomposePar dropped the size groups' sources"; fail=1; }
    (cd "$cp" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "vela decomposed run failed"; tail -20 "$cp/log.vela"; exit 1; }
    if python3 "$FIELDS" "$cp/$END_TIME" "$ref" "$TOL" $COMPARE; then echo "PASS titania decomposed"; else echo "FAIL titania decomposed"; fail=1; fi
    if compareDistributions "$cp"; then echo "PASS titania decomposed size distributions"; else echo "FAIL titania decomposed size distributions"; fail=1; fi
fi
# The surface variant.
sref=$WORK/ref-surface
rm -rf "${sref:?}"; mkdir -p "$sref"
for f in $STORE; do gunzip -c "$REF/surface/$f.gz" > "$sref/$f"; done
cs=$WORK/surface
rm -rf "${cs:?}"
writeCase "$cs"; addSurface "$cs"
cp -r "$c/constant/polyMesh" "$cs/constant/"
(cd "$cs" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed (surface)"; tail -20 "$cs/log.vela"; exit 1; }
if python3 "$FIELDS" "$cs/$END_TIME" "$sref" "$TOL" $COMPARE; then echo "PASS surface"; else echo "FAIL surface"; fail=1; fi
# Must-fail controls.
for k in rate sintering; do
    ctl=$WORK/control-$k
    rm -rf "${ctl:?}"
    if [ $k = rate ]; then
        writeCase "$ctl" 8.3729e4; what="rate constant A 1 % higher"
        grep -q "A 8.3729e4;" "$ctl/constant/chemistryProperties.vapour" || { echo "control edit failed ($k)"; exit 1; }
    else
        writeCase "$ctl" 8.29e4 3737.0; what="sintering Ta 1 % higher"
        grep -q "Ta 3737.0;" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    fi
    cp -r "$c/constant/polyMesh" "$ctl/constant/"
    (cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the $k control"; exit 1; }
    if python3 "$FIELDS" "$ctl/$END_TIME" "$ref" "$TOL" $COMPARE > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change ($what)"; fail=1
    else
        echo "PASS must-fail control ($what)"
    fi
    if [ $k = rate ]; then
        if compareDistributions "$ctl" > "$ctl/compare-sd.log" 2>&1; then
            cat "$ctl/compare-sd.log"
            echo "must-fail control PASSED: the size distributions cannot see the change ($what)"; fail=1
        else
            echo "PASS must-fail control on the size distributions ($what)"
        fi
    fi
done

# Must-fail control of the surface variant: the surface rate 1 % higher.
ctl=$WORK/control-surface
rm -rf "${ctl:?}"
writeCase "$ctl"; addSurface "$ctl" 4.949e1
grep -q "A 4.949e1;" "$ctl/constant/chemistryProperties.vapour" || { echo "control edit failed (surface)"; exit 1; }
cp -r "$c/constant/polyMesh" "$ctl/constant/"
(cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the surface control"; exit 1; }
if python3 "$FIELDS" "$ctl/$END_TIME" "$sref" "$TOL" $COMPARE > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change (surface rate 1 % higher)"; fail=1
else
    echo "PASS must-fail control (surface rate 1 % higher)"
fi

[ $fail = 0 ] && echo "of13EulerTitania: all cases passed" || { echo "of13EulerTitania: FAILED"; exit 1; }
