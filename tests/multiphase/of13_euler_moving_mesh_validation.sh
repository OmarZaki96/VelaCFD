#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
# Validation gate of OpenFOAM 13's multiphaseEuler module on a moving mesh:
# the mixerVessel2D mesh (a rotor cellZone turning inside a stator, coupled
# through moving non-conformal couples that are restitched at each move),
# isothermal air dispersed in water, both moving with a uniform start velocity so that
# flow crosses the couple. OpenFOAM v1912, which CI installs, has no such
# module, so the case is compared with the results OpenFOAM 13's foamRun
# computed for it, stored gzipped in tests/multiphase/data/of13EulerMovingMesh
# with the mesh (the tutorial's blockMesh, createBaffles, splitBaffles and
# createNonConformalCouples: 3,072 cells).
# What it checks (OpenFOAM 13 rules):
#   - the phase face velocities Uf (re-interpolated from U on the restitched
#     faces), correctUf, and the ddtCorr from Uf's old time on the current
#     face areas;
#   - phaseSystem::correctPhi (correctPhi yes): phase fluxes from Uf made
#     relative, the compressible pcorr equation with divU0, setMixturePhi;
#   - a phase flux whose patch field is fixedValue (U not assignable, here
#     movingWallSlipVelocity on the couple's original patches) ignores =,
#     += and -=, and the stitcher conforms through copies of the patch
#     fields, so its flux through the couple is zero after every restitch;
#   - the error faces of a moving-wall original patch take
#     movingWallSlipVelocity; the mesh flux in the momentum convection, the
#     alpha dilatation and pEqnComp; old-time volumes in the ddt terms;
#   - an energy solver entry with isothermal phases is not reported unread
#   - constant/pRef in p = p_rgh + rho gh + pRef; gh and ghf recomputed
#     from the moved cell and face centres;
#   - the reference phase (water) as 1 - air, in the ghost cells of the
#     couple too.
# 3 steps of 0.1 ms with every solver to 1e-14; VelaCFD matches to 3e-14.
# Must-fail controls: the rotor turning 1% faster; correctPhi off.
# Also with kOmegaSST in the water (stored in ref-kOmegaSST, TURB=kOmegaSST
# MAKE_REFERENCE=1): the phase's wall distance follows the moved mesh; and
# with thermal phases (ref-heat, HEAT=1 MAKE_REFERENCE=1), and with lift and
# wall lubrication (ref-forces, FORCES=1 MAKE_REFERENCE=1), and with an MRF
# zone away from the couple (ref-mrf, MRF=1 MAKE_REFERENCE=1), and with an
# air mass source in that zone (ref-fvModels, FVM=1 MAKE_REFERENCE=1).
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored mesh and
# reference from $FOAM_TUTORIALS.
# Usage: tests/multiphase/of13_euler_moving_mesh_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_moving_mesh_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_moving_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13EulerMovingMesh"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_EULER_MOVING_TOL:-1e-10}
OMEGA="60 [rpm]"
END=0.0003
COMPARED="alpha.air U.air U.water p_rgh p"
STORED="alpha.air U.air U.water p_rgh p"
MESH="boundary cellZones faceZones faces neighbour owner points"
# TURB=kOmegaSST: water turbulent (the reference in ref-kOmegaSST).
TURB=${TURB:-laminar}
# HEAT=1: thermal phases (air at 350 K, RanzMarshall; the reference in ref-heat).
HEAT=${HEAT:-0}
# FORCES=1: lift and wall lubrication on the bubbles (the reference in ref-forces).
FORCES=${FORCES:-0}
# MRF=1: an MRF zone (-20 rpm) on the cells beyond r = 0.08, away from the
# couple, with MRFnoSlip on the stator (the reference in ref-mrf).
MRF=${MRF:-0}
# FVM=1: an air massSource (0.05 kg/s, U.air (0 0.1 0)) in the same zone
# (the reference in ref-fvModels; FLOW sets the rate, for the control).
FVM=${FVM:-0}
FLOW=${FLOW:-0.05}
TURBFIELDS="k.water omega.water nut.water"
[ "${MAKE_REFERENCE:-}" = 1 ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # class object
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# The boundary entries every field shares: OpenFOAM 13's constraint types
# by patch group.
constraints() {
    echo 'nonConformalCyclic { type nonConformalCyclic; value $internalField; }'
    echo 'nonConformalError { type nonConformalError; }'
    echo 'empty { type empty; }'
}

dicts() {  # dir omega correctPhi
    local c=$1 ph ESOLVER="solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; minIter 1; maxIter 10"
    [ "$HEAT" = 1 ] && ESOLVER="solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; maxIter 1000"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary controlDict
      cat <<EOF
solver multiphaseEuler;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; adjustTimeStep no;
runTimeModifiable no;
EOF
    } > "$c/system/controlDict"
    if [ "$FVM" = 1 ]; then
        { header dictionary fvModels
          echo "sparger { type massSource; phase air; cellZone outer; massFlowRate $FLOW; }"
        } > "$c/constant/fvModels"
    fi
    if [ "$MRF" = 1 ]; then
        { header dictionary MRFProperties
          echo "MRF { cellZone outer; origin (0 0 0); axis (0 0 1); omega -20 [rpm]; }"
        } > "$c/constant/MRFProperties"
    fi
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
    div(alphaRhoPhi.water,k.water) Gauss upwind;
    div(alphaRhoPhi.water,omega.water) Gauss upwind;
}
wallDist { method meshWave; }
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
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }
    p_rghFinal { \$p_rgh; }
    "pcorr.*" { \$p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    "(k|omega).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; }
    // Unread by OpenFOAM with isothermal phases (the tutorial keeps it).
    "(h|e).*" { $ESOLVER; }
}
PIMPLE
{
    nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
    correctPhi $3; correctMeshPhi no;
    faceMomentum no; VmDdtCorrection yes; dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody;
    cellZone rotor; solidBodyMotionFunction rotatingMotion;
    origin (0 0 0); axis (0 0 1); omega $2;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } \
        > "$c/constant/g"
    { header uniformDimensionedScalarField pRef; echo "dimensions [1 -1 -2 0 0 0 0]; value 1e5;"; } \
        > "$c/constant/pRef"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (air water);
referencePhase water;
air
{
    type pureIsothermalPhaseModel;
    diameterModel isothermal;
    isothermalCoeffs { d0 3e-3; p0 1e5; }
    residualAlpha 1e-6;
}
water
{
    type pureIsothermalPhaseModel;
    diameterModel constant;
    constantCoeffs { d 1e-4; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.air 0.7; minPartlyContinuousAlpha.air 0.3;
        minFullyContinuousAlpha.water 0.7; minPartlyContinuousAlpha.water 0.3;
    }
}
surfaceTension { air_water { type constant; sigma 0.07; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    air_dispersedIn_water { type SchillerNaumann; }
    water_dispersedIn_air { type SchillerNaumann; }
}
virtualMass
{
    air_dispersedIn_water { type constantCoefficient; Cvm 0.5; }
    water_dispersedIn_air { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    for ph in air water; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    if [ "$HEAT" = 1 ]; then
        sed -i 's/pureIsothermalPhaseModel/purePhaseModel/' "$c/constant/phaseProperties"
        { header dictionary heatTransfer
          echo "blending { type linear; minPartlyContinuousAlpha.air 0; minFullyContinuousAlpha.air 1;"
          echo "    minPartlyContinuousAlpha.water 0; minFullyContinuousAlpha.water 1; }"
          echo "air_dispersedIn_water { type RanzMarshall; residualAlpha 1e-4; }"
          echo "water_dispersedIn_air { type RanzMarshall; residualAlpha 1e-4; }"
        } > "$c/constant/heatTransfer"
    fi
    if [ "$FORCES" = 1 ]; then
        sed -i -e 's/^lift {}/lift { air_dispersedIn_water { type constantCoefficient; Cl 0.25; } }/' \
            -e 's/^wallLubrication {}/wallLubrication { air_dispersedIn_water { type Antal; Cw1 -0.01; Cw2 0.05; } }/' \
            "$c/constant/momentumTransfer"
        grep -q "type Antal" "$c/constant/momentumTransfer" || { echo "forces not set"; exit 1; }
    fi
    if [ "$TURB" = kOmegaSST ]; then
        { header dictionary momentumTransport.water
          echo "simulationType RAS; RAS { model kOmegaSST; turbulence on; printCoeffs off; }"
        } > "$c/constant/momentumTransport.water"
        local f dims val wf
        for f in k omega nut; do
            case $f in
                k) dims="[0 2 -2 0 0 0 0]"; val=1e-3; wf=kqRWallFunction ;;
                omega) dims="[0 0 -1 0 0 0 0]"; val=10; wf=omegaWallFunction ;;
                nut) dims="[0 2 -1 0 0 0 0]"; val=0; wf=nutkWallFunction ;;
            esac
            { header volScalarField "$f.water"
              echo "dimensions $dims; internalField uniform $val; boundaryField {"; constraints
              echo "wall { type $wf; value uniform $val; } nonCouple { type zeroGradient; } }"
            } > "$c/0/$f.water"
        done
    fi
    { header dictionary physicalProperties.air
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1007; hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties.air"
    { header dictionary physicalProperties.water
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rPolynomial; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { C (0.001278 -2.1055e-06 3.9689e-09 4.3772e-13 -2.0225e-16); }
    thermodynamics { Cv 4195; hf 0; }
    transport { mu 3.645e-4; Pr 2.289; }
}
EOF
    } > "$c/constant/physicalProperties.water"

    # Fields: air 0.1 + 0.02 sin(0.37 i) in cell i (a uniform fraction would
    # leave the limiter of the cells beside the couple untested), both phases
    # moving at (0.2 0.1 0), 300 K.
    local alpha
    alpha=$(python3 -c '
import math
print("nonuniform List<scalar> 3072 (" + " ".join("%.6g" % (0.1 + 0.02*math.sin(0.37*i)) for i in range(3072)) + ")")')
    { header volScalarField alpha.air
      echo "dimensions []; internalField $alpha; boundaryField {"; constraints
      echo "wall { type zeroGradient; } nonCouple { type zeroGradient; } }"
    } > "$c/0/alpha.air"
    { header volScalarField alpha.water
      echo "dimensions []; internalField uniform 0.9; boundaryField {"; constraints
      echo "wall { type calculated; value uniform 0.9; } nonCouple { type calculated; value uniform 0.9; } }"
    } > "$c/0/alpha.water"
    for ph in air water; do
        { header volVectorField "U.$ph"
          echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0.2 0.1 0); boundaryField {"; constraints
          echo "rotor { type movingWallVelocity; value uniform (0 0 0); }"
          if [ "$MRF" = 1 ]; then echo "stator { type MRFnoSlip; value uniform (0 0 0); }"
          else echo "stator { type noSlip; }"; fi
          echo "nonCouple { type movingWallSlipVelocity; value uniform (0 0 0); } }"
          if [ "$FVM" = 1 ] && [ "$ph" = air ]; then
              echo "sources { sparger { type uniformFixedValue; uniformValue (0 0.1 0); } }"
          fi
        } > "$c/0/U.$ph"
        local T0=300
        [ "$HEAT" = 1 ] && [ "$ph" = air ] && T0=350
        { header volScalarField "T.$ph"
          echo "dimensions [0 0 0 1 0 0 0]; internalField uniform $T0; boundaryField {"; constraints
          echo "wall { type zeroGradient; } nonCouple { type zeroGradient; } }"
        } > "$c/0/T.$ph"
    done
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5; boundaryField {"; constraints
      echo "wall { type calculated; value uniform 1e5; } nonCouple { type calculated; value uniform 1e5; } }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField {"; constraints
      echo "wall { type fixedFluxPressure; value uniform 0; } nonCouple { type fixedFluxPressure; value uniform 0; } }"
    } > "$c/0/p_rgh"
}

# The cells beyond r = 0.08 (every point outside it) as cellZone "outer".
outerZone() {  # polyMesh dir
    python3 - "$1" <<'PYEOF'
import math, re, sys
d = sys.argv[1]
def body(name):
    s = open(d + "/" + name).read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", s)
    return int(m.group(1)), s[m.end():]
n, t = body("points")
pts = [tuple(map(float, x.split())) for x in re.findall(r"\(([^()]*)\)", t)[:n]]
n, t = body("faces")
faces = [list(map(int, x.split())) for x in re.findall(r"\d+\(([^()]*)\)", t)[:n]]
own = list(map(int, body("owner")[1].split(")")[0].split()))
nei = list(map(int, body("neighbour")[1].split(")")[0].split()))
nc = max(own) + 1
inside = [False] * nc
for f, fp in enumerate(faces):
    near = any(math.hypot(pts[p][0], pts[p][1]) <= 0.08 for p in fp)
    for c in ([own[f]] + ([nei[f]] if f < len(nei) else [])):
        inside[c] = inside[c] or near
outer = [c for c in range(nc) if not inside[c]]
s = open(d + "/cellZones").read()
k = s.rindex(")")
s = s[:k] + "outer\n{\n    type cellZone;\ncellLabels List<label> %d\n(\n%s\n)\n;\n}\n" % (len(outer), "\n".join(map(str, outer))) + s[k:]
m = re.search(r"\n(\d+)\n\(\n", s)
s = s[:m.start()] + "\n%d\n(\n" % (int(m.group(1)) + 1) + s[m.end():]
open(d + "/cellZones", "w").write(s)
PYEOF
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    T=${FOAM_TUTORIALS:?source OpenFOAM 13 first}
    if [ "$TURB" != laminar ] || [ "$HEAT" = 1 ] || [ "$FORCES" = 1 ] || [ "$MRF" = 1 ] || [ "$FVM" = 1 ]; then  # the stored mesh kept
        VAR=$TURB; [ "$HEAT" = 1 ] && VAR=heat; [ "$FORCES" = 1 ] && VAR=forces; [ "$MRF" = 1 ] && VAR=mrf
        [ "$FVM" = 1 ] && VAR=fvModels
        c=$WORK/ref-$VAR
        rm -rf "$c"; mkdir -p "$c/constant/polyMesh"
        dicts "$c" "$OMEGA" yes
        for f in $MESH; do gunzip -c "$DATA/mesh/$f.gz" > "$c/constant/polyMesh/$f"; done
        if [ "$MRF" = 1 ] || [ "$FVM" = 1 ]; then outerZone "$c/constant/polyMesh"; fi
        (cd "$c" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for the run"; exit 1; }
        EXTRA=$TURBFIELDS; [ "$HEAT" = 1 ] && EXTRA="T.air T.water"
        if [ "$FORCES" = 1 ] || [ "$MRF" = 1 ] || [ "$FVM" = 1 ]; then EXTRA=""; fi
        rm -rf "${DATA:?}/ref-$VAR"; mkdir -p "$DATA/ref-$VAR"
        for f in $STORED $EXTRA; do gzip -9 -n -c "$c/$END/$f" > "$DATA/ref-$VAR/$f.gz"; done
        echo "reference written to $DATA/ref-$VAR"
        exit 0
    fi
    m=$WORK/mesh
    rm -rf "${WORK:?}/mesh"; mkdir -p "$m/system"
    cp "$T/multiphaseEuler/mixerVessel2D/system/controlDict" "$T/multiphaseEuler/mixerVessel2D/system/createBafflesDict" \
        "$T/multiphaseEuler/mixerVessel2D/system/fvSchemes" "$T/multiphaseEuler/mixerVessel2D/system/fvSolution" "$m/system/"
    sed -i '/#include/d; /#includeFunc/d' "$m/system/controlDict"
    (cd "$m" && blockMesh -dict "$T/resources/blockMesh/mixerVessel2D" > log.blockMesh 2>&1 &&
        createBaffles > log.createBaffles 2>&1 && splitBaffles > log.splitBaffles 2>&1 &&
        createNonConformalCouples nonCouple1 nonCouple2 > log.ncc 2>&1) ||
        { echo "OpenFOAM failed meshing"; exit 1; }
    rm -rf "${DATA:?}"; mkdir -p "$DATA/mesh" "$DATA/ref"
    pm=$m/constant/polyMesh
    for f in $MESH; do gzip -9 -n -c "$pm/$f" > "$DATA/mesh/$f.gz"; done
    c=$WORK/ref
    rm -rf "${WORK:?}/ref"; mkdir -p "$c/constant"
    dicts "$c" "$OMEGA" yes
    cp -r "$pm" "$c/constant/"
    (cd "$c" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for the run"; exit 1; }
    for f in $STORED; do gzip -9 -n -c "$c/$END/$f" > "$DATA/ref/$f.gz"; done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

setUp() {  # dir omega correctPhi
    local c=$1 f
    rm -rf "$c"; mkdir -p "$c/constant/polyMesh"
    dicts "$c" "$2" "$3"
    for f in $MESH; do gunzip -c "$DATA/mesh/$f.gz" > "$c/constant/polyMesh/$f"; done
    if [ "$MRF" = 1 ] || [ "$FVM" = 1 ]; then outerZone "$c/constant/polyMesh"; fi
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

r=$WORK/reference
rm -rf "$r"; mkdir -p "$r"
for f in $STORED; do gunzip -c "$DATA/ref/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" "$OMEGA" yes
runVela "$WORK/case"
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $COMPARED; then
    echo "PASS mixer (3 steps, moving non-conformal couples, correctPhi)"
else
    echo "FAIL mixer"; fail=1
fi

# Decomposed (2 processors, the couple cut by the processor boundary): the
# nonConformalProcessorCyclic patches restitched at each move. Compared with
# the serial run above (to round-off) and the OpenFOAM 13 reference.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    c=$WORK/parallel
    setUp "$c" "$OMEGA" yes
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'simpleCoeffs { n (2 1 1); }' > "$c/system/decomposeParDict"
    (cd "$c" && env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        env -u FOAM_ETC -u WM_PROJECT_DIR OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict \
            > log.vela 2>&1 < /dev/null &&
        env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "decomposed vela run failed"; tail -20 "$c/log.vela"; exit 1; }
    grep -q nonConformalProcessorCyclic "$c/processor0/constant/polyMesh/boundary" ||
        { echo "FAIL decomposed mixer: the couple is not cut by the processor boundary"; fail=1; }
    if python3 "$FIELDS" "$c/$END" "$WORK/case/$END" "${VELA_OF13_EULER_MOVING_PAR_TOL:-1e-11}" $COMPARED &&
        python3 "$FIELDS" "$c/$END" "$r" "$TOL" $COMPARED; then
        echo "PASS mixer on 2 processors (nonConformalProcessorCyclic)"
    else
        echo "FAIL mixer on 2 processors"; fail=1
    fi
fi

control() {  # name omega correctPhi
    local c=$WORK/control_${1// /_}
    setUp "$c" "$2" "$3"
    runVela "$c"
    if python3 "$FIELDS" "$c/$END" "$r" "$TOL" $COMPARED > "$c/compare.log" 2>&1; then
        cat "$c/compare.log"
        echo "FAIL must-fail control ($1) passed"; fail=1
    else
        echo "PASS must-fail control ($1)"
    fi
}
control "rotor 1% faster" "60.6 [rpm]" yes
control "correctPhi off" "$OMEGA" no

# Water with kOmegaSST: the phase's wall distance (and the near-wall
# distances of its wall functions) follow the moved mesh. Must-fail control:
# the distances kept from the start (VELA_EULER_STATIC_WALLDIST=1).
TURB=kOmegaSST
rt=$WORK/reference-$TURB
rm -rf "$rt"; mkdir -p "$rt"
for f in $STORED $TURBFIELDS; do gunzip -c "$DATA/ref-$TURB/$f.gz" > "$rt/$f"; done
c=$WORK/case-$TURB
setUp "$c" "$OMEGA" yes
runVela "$c"
if python3 "$FIELDS" "$c/$END" "$rt" "$TOL" $COMPARED $TURBFIELDS; then
    echo "PASS mixer with kOmegaSST water"
else
    echo "FAIL mixer with kOmegaSST water"; fail=1
fi
c=$WORK/control-static-walldist
setUp "$c" "$OMEGA" yes
(cd "$c" && VELA_EULER_STATIC_WALLDIST=1 "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $c"; exit 1; }
if python3 "$FIELDS" "$c/$END" "$rt" "$TOL" $COMPARED $TURBFIELDS > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "FAIL must-fail control (static wall distance) passed"; fail=1
else
    echo "PASS must-fail control (static wall distance)"
fi

# Lift and wall lubrication (constantCoefficient, Antal): the wall
# lubrication's wall distance and normals follow the moved mesh. Must-fail
# control: the distances kept from the start (VELA_EULER_STATIC_WALLDIST=1).
TURB=laminar FORCES=1
rf=$WORK/reference-forces
rm -rf "$rf"; mkdir -p "$rf"
for f in $STORED; do gunzip -c "$DATA/ref-forces/$f.gz" > "$rf/$f"; done
c=$WORK/case-forces
setUp "$c" "$OMEGA" yes
runVela "$c"
if python3 "$FIELDS" "$c/$END" "$rf" "$TOL" $COMPARED; then
    echo "PASS mixer with lift and wall lubrication"
else
    echo "FAIL mixer with lift and wall lubrication"; fail=1
fi
c=$WORK/control-forces-static-walldist
setUp "$c" "$OMEGA" yes
(cd "$c" && VELA_EULER_STATIC_WALLDIST=1 "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $c"; exit 1; }
if python3 "$FIELDS" "$c/$END" "$rf" "$TOL" $COMPARED > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "FAIL must-fail control (lift/wall lubrication, static wall distance) passed"; fail=1
else
    echo "PASS must-fail control (lift/wall lubrication, static wall distance)"
fi
# Must-fail control: the wall-distance wave crossing the couple in the order
# the stitched faces changed (VELA_WALLDIST_NCC_ORDER=changed). The rotor's
# blades are baffles, so cells beyond a blade tip are as near to either side
# and take the normal of the side the wave brings first.
c=$WORK/control-forces-ncc-order
setUp "$c" "$OMEGA" yes
(cd "$c" && VELA_WALLDIST_NCC_ORDER=changed "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $c"; exit 1; }
if python3 "$FIELDS" "$c/$END" "$rf" "$TOL" $COMPARED > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "FAIL must-fail control (lift/wall lubrication, wave order across the couple) passed"; fail=1
else
    echo "PASS must-fail control (lift/wall lubrication, wave order across the couple)"
fi
FORCES=0

# An MRF zone away from the couple (beyond r = 0.08, MRFnoSlip stator): the
# zone's boundary faces renumbered after each stitch, and correctPhi's phase
# and mixture fluxes made relative in the frame too. Must-fail control: the
# fluxes of correctPhi left absolute (VELA_EULER_CORRECTPHI_MRF=absolute).
MRF=1
rm=$WORK/reference-mrf
rm -rf "$rm"; mkdir -p "$rm"
for f in $STORED; do gunzip -c "$DATA/ref-mrf/$f.gz" > "$rm/$f"; done
c=$WORK/case-mrf
setUp "$c" "$OMEGA" yes
runVela "$c"
if python3 "$FIELDS" "$c/$END" "$rm" "$TOL" $COMPARED; then
    echo "PASS mixer with an MRF zone away from the couple"
else
    echo "FAIL mixer with an MRF zone away from the couple"; fail=1
fi
c=$WORK/control-mrf-absolute
setUp "$c" "$OMEGA" yes
(cd "$c" && VELA_EULER_CORRECTPHI_MRF=absolute "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $c"; exit 1; }
if python3 "$FIELDS" "$c/$END" "$rm" "$TOL" $COMPARED > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "FAIL must-fail control (MRF, correctPhi fluxes absolute) passed"; fail=1
else
    echo "PASS must-fail control (MRF, correctPhi fluxes absolute)"
fi
MRF=0

# An air mass source (massSource fvModel) in the zone beyond r = 0.08.
# Must-fail control: the rate 0.2% higher.
FVM=1
rv=$WORK/reference-fvModels
rm -rf "$rv"; mkdir -p "$rv"
for f in $STORED; do gunzip -c "$DATA/ref-fvModels/$f.gz" > "$rv/$f"; done
c=$WORK/case-fvModels
setUp "$c" "$OMEGA" yes
runVela "$c"
if python3 "$FIELDS" "$c/$END" "$rv" "$TOL" $COMPARED; then
    echo "PASS mixer with an air mass source"
else
    echo "FAIL mixer with an air mass source"; fail=1
fi
c=$WORK/control-fvModels-rate
FLOW=0.0501 setUp "$c" "$OMEGA" yes
runVela "$c"
if python3 "$FIELDS" "$c/$END" "$rv" "$TOL" $COMPARED > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "FAIL must-fail control (mass source 0.2% higher) passed"; fail=1
else
    echo "PASS must-fail control (mass source 0.2% higher)"
fi
FVM=0

# Thermal phases (air at 350 K in water at 300 K, RanzMarshall, internal
# energy): the energy equation's old parts in the old volumes and the
# pressure work's div of the absolute phase flux. Must-fail control: V for
# V0 and the relative flux (VELA_EULER_ENERGY_STATIC_FORMS=1).
TURB=laminar HEAT=1
rh=$WORK/reference-heat
rm -rf "$rh"; mkdir -p "$rh"
for f in $STORED T.air T.water; do gunzip -c "$DATA/ref-heat/$f.gz" > "$rh/$f"; done
c=$WORK/case-heat
setUp "$c" "$OMEGA" yes
runVela "$c"
if python3 "$FIELDS" "$c/$END" "$rh" "$TOL" $COMPARED T.air T.water; then
    echo "PASS mixer with thermal phases"
else
    echo "FAIL mixer with thermal phases"; fail=1
fi
c=$WORK/control-heat-static-forms
setUp "$c" "$OMEGA" yes
(cd "$c" && VELA_EULER_ENERGY_STATIC_FORMS=1 "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $c"; exit 1; }
if python3 "$FIELDS" "$c/$END" "$rh" "$TOL" $COMPARED T.air T.water > "$c/compare.log" 2>&1; then
    cat "$c/compare.log"; echo "FAIL must-fail control (energy without the mesh motion) passed"; fail=1
else
    echo "PASS must-fail control (energy without the mesh motion)"
fi

[ "$fail" = 0 ] && echo "of13EulerMovingMesh: all cases passed"
exit "$fail"
