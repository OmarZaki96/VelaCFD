#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of boiling on the surface of a stationary phase in
# OpenFOAM 13's multiphaseEuler module (the phaseSurfaceBoiling fvModel):
#   - the surface temperature (Hs Ts + Hl Tl + qE + qQ)/(Hs + Hl) from the
#     two-resistance heat transfer of the liquid-solid pair;
#   - Lavieville wetted fraction, TolubinskiKostanchuk departure diameter,
#     KocamustafaogullariIshii departure frequency, LemmertChawla site
#     density, the evaporation and quenching fluxes and their relaxation;
#   - the latent heat taken at the liquid temperature (OpenFOAM 13) or at
#     the saturation temperature (OpenFOAM 14);
#   - the residualDiameter diameter model and the Gunn and nonSpherical heat
#     transfer models, with heatTransferLimitedPhaseChange beside it;
#   - the wallHeatFlux function object of the solid phase (phase solid).
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/of13EulerSurfaceBoiling.
#
# Case: a 2-D column of 12 x 30 cells; a hot solid bed (fraction 0.5 at the
# floor falling to 0 at y = 0.12, near 385 K, its floor held at 392 K)
# under water near saturation
# (373.15 K) up to y = 0.2, vapour above; every temperature varies in x and
# y; 8 steps of 1 ms, 3 outer correctors, tight linear solvers.
# Must-fail controls: departure frequency Cf 1.25 for 1.18, nonSpherical
# factor 6 for 5.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/of13_euler_surface_boiling_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_surface_boiling_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_surface_boiling_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
# VELA_FOUNDATION=14 runs the same case as an OpenFOAM 14 case (banner
# "Version: 14") against OpenFOAM 14's results in data/of14EulerSurfaceBoiling.
# OpenFOAM 14 takes the latent heat at the saturation temperature, which the
# extra must-fail control (the case read as OpenFOAM 13) checks.
FOUNDATION=${VELA_FOUNDATION:-13}
case $FOUNDATION in 13|14) ;; *) echo "VELA_FOUNDATION must be 13 or 14"; exit 1 ;; esac
REF="$HERE/data/of${FOUNDATION}EulerSurfaceBoiling"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_SURFACE_BOILING_TOL:-1e-7}
END_TIME=0.008
STORE="alpha.gas alpha.liquid U.gas U.liquid p_rgh T.gas T.liquid T.solid"
COMPARE="alpha.gas alpha.liquid U.gas U.liquid p_rgh T.gas@370 T.liquid@370 T.solid@370"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir Cf factor [foundation version]
    local c=$1 cf=${2:-1.18} fac=${3:-5} fv=${4:-$FOUNDATION}
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.12 0 0) (0.12 0.3 0) (0 0.3 0)
    (0 0 0.01) (0.12 0 0.01) (0.12 0.3 0.01) (0 0.3 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (12 30 1) simpleGrading (1 1 1) );
boundary
(
    top { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1)); }
    floor { type wall; faces ((1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { [ "$fv" = 13 ] || printf '%s\n' "// =========                 |" \
          "// \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox" \
          "//  \\\\    /   O peration     | Website:  https://openfoam.org" \
          "//   \\\\  /    A nd           | Version:  $fv" \
          "//    \\\\/     M anipulation  |"
      header dictionary controlDict
      cat <<EOF
solver multiphaseEuler;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime $END_TIME;
deltaT 0.001;
writeControl timeStep;
writeInterval 8;
writeFormat ascii;
writePrecision 16;
writeCompression off;
timeFormat general;
timePrecision 8;
runTimeModifiable no;
adjustTimeStep no;
functions
{
    wallHeatFluxSolid
    {
        type wallHeatFlux;
        libs ("libfieldFunctionObjects.so");
        writeControl writeTime;
        phase solid;
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,alpha) Gauss vanLeer;
    div(phir,alpha) Gauss vanLeer;
    div(alphaRhoPhi,U) Gauss linearUpwind limited;
    div(phi,U) Gauss linearUpwind limited;
    "div\(alphaRhoPhi,(h|e)\)" Gauss linearUpwind limited;
    div(alphaRhoPhi,K) Gauss linearUpwind limited;
    div(alphaRhoPhi,(p|rho)) Gauss linearUpwind limited;
    div((((alpha*rho)*nuEff)*dev2(T(grad(U))))) Gauss linear;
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
    "alpha.*" { nCorrectors 1; nSubCycles 1; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; minIter 2; maxIter 5000; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000; }
    "(e|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000; }
    "(e|h)\.solid.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000; }
}
PIMPLE
{
    nOuterCorrectors 3;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
    nEnergyCorrectors 1;
    dragCorrection yes;
}
relaxationFactors
{
    fields { heatTransferLimitedPhaseChange:mDot 1; solidSurfaceBoiling:mDot 0.8; }
    equations { ".*" 1; }
}
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } > "$c/constant/g"
    for ph in gas liquid; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
    { header dictionary physicalProperties.gas
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
pressureWorkAlphaLimit 0.01;
mixture
{
    specie { molWeight 18.0153; }
    thermodynamics { hf 0; Cp 2078.4; Tref 372.76; hsRef 2675500; }
    transport { mu 1.2256e-5; Pr 2.289; }
}
EOF
    } > "$c/constant/physicalProperties.gas"
    { header dictionary physicalProperties.liquid
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
pressureWorkAlphaLimit 0.01;
mixture
{
    specie { molWeight 18.0153; }
    equationOfState { rho 958; }
    thermodynamics { hf 0; Cv 4195; Tref 372.76; esRef 417500; }
    transport { mu 2.8291e-4; Pr 1.75; }
}
EOF
    } > "$c/constant/physicalProperties.liquid"
    { header dictionary physicalProperties.solid
      cat <<'EOF'
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 55.85; }
    equationOfState { rho 8072; }
    thermodynamics { Cv 520; hf 0; }
    transport { kappa 16.7; }
}
EOF
    } > "$c/constant/physicalProperties.solid"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (gas liquid solid);
gas
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 0.001; }
    residualAlpha 1e-6;
}
liquid
{
    type purePhaseModel;
    diameterModel residualDiameter;
    residualDiameterCoeffs { d 0.003; dResidual 0.0001; }
    residualAlpha 1e-6;
}
solid
{
    type pureStationaryPhaseModel;
    diameterModel constant;
    constantCoeffs { d 0.01; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.gas 0.7; minPartlyContinuousAlpha.gas 0.5;
        minFullyContinuousAlpha.liquid 0.5; minPartlyContinuousAlpha.liquid 0.3;
        minFullyContinuousAlpha.solid none; minPartlyContinuousAlpha.solid none;
    }
}
surfaceTension { liquid_gas { type constant; sigma 0.0589; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<'EOF'
drag
{
    gas_dispersedIn_liquid { type IshiiZuber; residualRe 1e-3; }
    liquid_dispersedIn_gas { type WenYu; residualRe 1e-3; }
    solid_dispersedIn_gas { type GidaspowErgunWenYu; residualRe 1e-3; }
    solid_dispersedIn_liquid { type GidaspowErgunWenYu; residualRe 1e-3; }
}
virtualMass
{
    gas_dispersedIn_liquid { type constantCoefficient; Cvm 0.5; }
    liquid_dispersedIn_gas { type constantCoefficient; Cvm 0.5; }
}
lift {}
wallLubrication {}
turbulentDispersion {}
EOF
    } > "$c/constant/momentumTransfer"
    { header dictionary heatTransfer
      cat <<EOF
blending default;
gas_dispersedIn_liquid_inThe_gas { type spherical; }
liquid_dispersedIn_gas_inThe_gas { type RanzMarshall; }
solid_dispersedIn_gas_inThe_gas { type Gunn; }
gas_dispersedIn_liquid_inThe_liquid { type RanzMarshall; }
liquid_dispersedIn_gas_inThe_liquid { type spherical; }
solid_dispersedIn_liquid_inThe_liquid { type Gunn; }
solid_dispersedIn_liquid_inThe_solid { type nonSpherical; factor $fac; }
solid_dispersedIn_gas_inThe_solid { type nonSpherical; factor 5; }
EOF
    } > "$c/constant/heatTransfer"
    { header dictionary fvModels
      cat <<EOF
heatTransferLimitedPhaseChange
{
    type heatTransferLimitedPhaseChange;
    libs ("libmultiphaseEulerFvModels.so");
    phases (liquid gas);
    energySemiImplicit yes;
    pressureImplicit yes;
    saturationTemperature { type constant; value 373.15; }
}
solidSurfaceBoiling
{
    type phaseSurfaceBoiling;
    libs ("libmultiphaseEulerFvModels.so");
    phase solid;
    phases (liquid gas);
    energySemiImplicit no;
    saturationTemperature { type constant; value 373.15; }
    partitioningModel { type Lavieville; alphaCrit 0.2; }
    nucleationSiteModel { type LemmertChawla; }
    departureDiameterModel { type TolubinskiKostanchuk; }
    departureFrequencyModel { type KocamustafaogullariIshii; Cf $cf; }
}
EOF
    } > "$c/constant/fvModels"
    # Fields by cell centre (12 x 30 cells of 0.01 m).
    python3 - "$c/0" <<'PY'
import sys
d = sys.argv[1]
solid, liquid, gas = [], [], []
for j in range(30):
    y = (j + 0.5) * 0.01
    for i in range(12):
        s = max(0.0, 0.5 * (1 - y / 0.12))
        l = (1 - s) * 0.97 if y < 0.2 else 0.0
        solid.append(s); liquid.append(l); gas.append(1 - s - l)
def head(cls, obj):
    return "FoamFile { format ascii; class %s; object %s; }\n" % (cls, obj)
def lst(v):
    return "nonuniform List<scalar> %d (\n%s\n)" % (len(v), "\n".join("%.16g" % x for x in v))
def scalar(obj, internal, bnd, dims="[0 0 0 0 0 0 0]"):
    with open(d + "/" + obj, "w") as f:
        # The floor is a wall like the others, except for the heated solid.
        floor = floorT if obj == "T.solid" else bnd.split("\n")[-1].replace("walls", "floor")
        f.write(head("volScalarField", obj) + "dimensions %s;\ninternalField %s;\nboundaryField\n{\n%s\n%s\n    frontAndBack { type empty; }\n}\n" % (dims, internal, bnd, floor))
floorT = "    floor { type fixedValue; value uniform 392; }"
scalar("alpha.solid", lst(solid), "    top { type zeroGradient; }\n    walls { type zeroGradient; }")
scalar("alpha.liquid", lst(liquid), "    top { type inletOutlet; phi phi.liquid; inletValue uniform 0; value uniform 0; }\n    walls { type zeroGradient; }")
scalar("alpha.gas", lst(gas), "    top { type inletOutlet; phi phi.gas; inletValue uniform 1; value uniform 1; }\n    walls { type zeroGradient; }")
# Temperatures vary in x and y everywhere (no limiter ties on uniform
# fields); the bed is hotter than saturation, the water just below it.
for ph, T, gy in (("gas", 373.4, 0.6), ("liquid", 372.9, 0.5), ("solid", 386.0, -6.0)):
    v = [T + gy * ((j + 0.5) / 30) + 0.3 * ((i + 0.5) / 12) ** 2 for j in range(30) for i in range(12)]
    b = "    top { type zeroGradient; }\n    walls { type zeroGradient; }" if ph == "solid" else \
        "    top { type inletOutlet; phi phi.%s; inletValue uniform %g; value uniform %g; }\n    walls { type zeroGradient; }" % (ph, T, T)
    scalar("T." + ph, lst(v), b, "[0 0 0 1 0 0 0]")
scalar("p", "uniform 1e5", "    top { type calculated; value uniform 1e5; }\n    walls { type calculated; value uniform 1e5; }", "[1 -1 -2 0 0 0 0]")
scalar("p_rgh", "uniform 1e5", "    top { type prghPressure; p uniform 1e5; value uniform 1e5; }\n    walls { type fixedFluxPressure; value uniform 1e5; }", "[1 -1 -2 0 0 0 0]")
for ph in ("gas", "liquid"):
    with open(d + "/U." + ph, "w") as f:
        f.write(head("volVectorField", "U." + ph) + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                "    top { type pressureInletOutletVelocity; phi phi.%s; value uniform (0 0 0); }\n    walls { type noSlip; }\n    floor { type noSlip; }\n    frontAndBack { type empty; }\n}\n" % ph)
PY
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/boil
    rm -rf "${c:?}"
    writeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$c/postProcessing/wallHeatFluxSolid/0/wallHeatFlux.dat" > "$REF/wallHeatFlux.dat.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

fail=0
ref=$WORK/ref
rm -rf "${ref:?}"; mkdir -p "$ref"
for f in $STORE; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
c=$WORK/boil
rm -rf "${c:?}"
writeCase "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed"; exit 1; }
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
# (The general "OpenFOAM 14 case run with 13's forms" notice is expected:
# the forms 14 changed for this case are the ones checked here.)
if grep "\[approximated\]" "$c/log.vela" | grep -vq "is run with OpenFOAM 13's solver forms"; then
    echo "FAIL: ran approximated (not OpenFOAM $FOUNDATION's algorithm)"; grep "approximated" "$c/log.vela" | head -3; exit 1
fi
# The boiling must be active: most bed cells carry a non-zero mDot.
nz=$(python3 -c 'import re,sys; s=open(sys.argv[1]).read(); m=re.search(r"nonuniform List<scalar>\s*\d+\s*\(([^)]*)\)", s); print(sum(1 for x in m.group(1).split() if float(x) > 0) if m else 0)' "$c/$END_TIME/solidSurfaceBoiling:mDot")
[ "$nz" -gt 100 ] || { echo "FAIL: surface boiling inactive ($nz cells with mDot > 0)"; fail=1; }
if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" $COMPARE; then echo "PASS boiling"; else echo "FAIL boiling"; fail=1; fi
# The solid's wall heat flux (wallHeatFlux with phase solid): the rows of
# its file at the start and end times, for both walls.
gunzip -c "$REF/wallHeatFlux.dat.gz" > "$ref/wallHeatFlux.dat"
if python3 - "$ref/wallHeatFlux.dat" "$c/postProcessing/wallHeatFluxSolid/0/wallHeatFlux.dat" "$TOL" <<'PY'
import sys
def rows(p):
    return [l.split() for l in open(p) if not l.startswith("#")]
a, b, tol = rows(sys.argv[1]), rows(sys.argv[2]), float(sys.argv[3])
ok = len(a) == len(b) == 4
for x, y in zip(a, b):
    ok = ok and x[1] == y[1]
    for u, v in zip(x[2:], y[2:]):
        ok = ok and abs(float(u) - float(v)) <= tol * max(abs(float(u)), 1.0)
print("  wallHeatFlux.dat: %d rows, %s" % (len(b), "match" if ok else "DIFFER"))
sys.exit(0 if ok else 1)
PY
then echo "PASS wallHeatFlux of the solid"; else echo "FAIL wallHeatFlux of the solid"; fail=1; fi

# Must-fail controls (and, for OpenFOAM 14, the case read as OpenFOAM 13).
controls="cf fac"; [ "$FOUNDATION" = 14 ] && controls="cf fac of13"
for k in $controls; do
    ctl=$WORK/control-$k
    rm -rf "${ctl:?}"
    if [ $k = cf ]; then
        writeCase "$ctl" 1.25 5; what="departure frequency Cf 1.25"
        grep -q "Cf 1.25;" "$ctl/constant/fvModels" || { echo "control edit failed ($k)"; exit 1; }
    elif [ $k = fac ]; then
        writeCase "$ctl" 1.18 6; what="nonSpherical factor 6"
        grep -q "factor 6;" "$ctl/constant/heatTransfer" || { echo "control edit failed ($k)"; exit 1; }
    else
        writeCase "$ctl" 1.18 5 13; what="OpenFOAM 13 forms (latent heat at the liquid temperature)"
        ! grep -q "Version:" "$ctl/system/controlDict" || { echo "control edit failed ($k)"; exit 1; }
    fi
    cp -r "$c/constant/polyMesh" "$ctl/constant/"
    (cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for the $k control"; exit 1; }
    if python3 "$FIELDS" "$ctl/$END_TIME" "$ref" "$TOL" $COMPARE > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the change ($what)"; fail=1
    else
        echo "PASS must-fail control ($what)"
    fi
done

[ $fail = 0 ] && echo "of${FOUNDATION}EulerSurfaceBoiling: all cases passed" || { echo "of${FOUNDATION}EulerSurfaceBoiling: FAILED"; exit 1; }
