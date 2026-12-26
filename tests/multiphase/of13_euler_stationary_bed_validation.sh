#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of stationary phases in OpenFOAM 13's multiphaseEuler
# module (OpenFOAM 13's own algorithm):
#   - pureStationaryPhaseModel: a fixed, pure, incompressible solid with no
#     momentum equation, kept out of the moving-phase pressure system;
#   - the phase fractions of the moving phases bounded by the void fraction
#     alphaVoid = 1 - alpha.solid (MULES psiMax min(alphaVoid, alphaMax),
#     the flux phi/upwind(alphaVoid), the clip rescaled to alphaVoid);
#   - the solid's energy equation (SolidThermalPhaseModel): ddt(alpha rho
#     e) + divq(e) with the isotropic solid conduction -laplacian(alpha
#     kappa, T) - laplacianCorrection(alpha kappa/Cv, e);
#   - interfaces displaced by a third phase ("air_water_displacedBy_solid"):
#     the displaced blending 1 - f(alphas) and the weights alpha_solid/max(1
#     - alpha_air - alpha_water, residualAlpha), the other coefficients
#     scaled by one less their sum;
#   - AttouFerschneider drag, "none" blending parameters for a phase that is
#     never continuous, heat transfer between the solid and both fluids.
# OpenFOAM v1912, which CI installs, has no such module, so the case is
# compared with results OpenFOAM 13's foamRun computed for it, stored
# gzipped in tests/multiphase/data/of13EulerStationaryBed.
#
# Case: a 2-D column of 12 x 36 cells, a solid bed (fraction 0.5 at the
# floor falling linearly to 0 at y = 0.15) holding water below y = 0.1,
# air elsewhere; the solid near 330 K, the water near 310 K, the air near
# 300 K, each varying in x and y;
# water injected (at 315 K) at a point inside the bed; 6 steps of 2 ms, 3 outer
# correctors, tight linear solvers.
# Must-fail controls: solid Cv 2200 for 2000 (energy), AttouFerschneider E1
# 300 for 280 (displaced drag).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/of13_euler_stationary_bed_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_stationary_bed_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_stationary_bed_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
# VELA_FOUNDATION=14 runs the same case as an OpenFOAM 14 case (banner
# "Version: 14") against OpenFOAM 14's results in data/of14EulerStationaryBed.
# OpenFOAM 14 changed AttouFerschneider's gas-liquid viscous term (E1, was
# E2), which the extra must-fail control (the case read as OpenFOAM 13)
# checks.
FOUNDATION=${VELA_FOUNDATION:-13}
case $FOUNDATION in 13|14) ;; *) echo "VELA_FOUNDATION must be 13 or 14"; exit 1 ;; esac
REF="$HERE/data/of${FOUNDATION}EulerStationaryBed"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_STATIONARY_BED_TOL:-1e-7}
END_TIME=0.012
STORE="alpha.air alpha.water U.air U.water p_rgh T.air T.water T.solid"
COMPARE="alpha.air alpha.water U.air U.water p_rgh T.air@300 T.water@300 T.solid@300"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

writeCase() {  # dir solidCv E1 [foundation version]
    local c=$1 cv=${2:-2000} e1=${3:-280} fv=${4:-$FOUNDATION}
    mkdir -p "$c/constant" "$c/system" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.12 0 0) (0.12 0.36 0) (0 0.36 0)
    (0 0 0.01) (0.12 0 0.01) (0.12 0.36 0.01) (0 0.36 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (12 36 1) simpleGrading (1 1 1) );
boundary
(
    top { type patch; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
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
deltaT 0.002;
writeControl timeStep;
writeInterval 6;
writeFormat ascii;
writePrecision 16;
writeCompression off;
timeFormat general;
timePrecision 8;
runTimeModifiable no;
adjustTimeStep no;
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
    div(alphaRhoPhi,U) Gauss limitedLinearV 1;
    div(phi,U) Gauss limitedLinearV 1;
    "div\(alphaRhoPhi,(h|e)\)" Gauss limitedLinear 1;
    div(alphaRhoPhi,K) Gauss limitedLinear 1;
    div(alphaRhoPhi,(p|rho)) Gauss limitedLinear 1;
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
    "alpha.*" { nCorrectors 1; nSubCycles 2; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    p_rghFinal { $p_rgh; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000; }
    "e.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000; }
    "e.solid.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; minIter 1; maxIter 5000; }
}
PIMPLE
{
    nOuterCorrectors 3;
    nCorrectors 1;
    nNonOrthogonalCorrectors 0;
    dragCorrection yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } > "$c/constant/g"
    for ph in air water; do
        { header dictionary "momentumTransport.$ph"; echo "simulationType laminar;"; } > "$c/constant/momentumTransport.$ph"
    done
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
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { rho 995; }
    thermodynamics { Cv 4180; hf 0; }
    transport { mu 7e-4; Pr 4.6; }
}
EOF
    } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.solid
      cat <<EOF
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 60; }
    equationOfState { rho 2200; }
    thermodynamics { Cv $cv; hf 0; }
    transport { kappa 2.5; }
}
EOF
    } > "$c/constant/physicalProperties.solid"
    { header dictionary phaseProperties
      cat <<'EOF'
phases (air water solid);
air
{
    type purePhaseModel;
    diameterModel isothermal;
    isothermalCoeffs { d0 4e-3; p0 1e5; }
    residualAlpha 1e-6;
}
water
{
    type purePhaseModel;
    diameterModel constant;
    constantCoeffs { d 2e-4; }
    residualAlpha 1e-6;
}
solid
{
    type pureStationaryPhaseModel;
    diameterModel constant;
    constantCoeffs { d 8e-3; }
    residualAlpha 1e-6;
}
blending
{
    default
    {
        type linear;
        minFullyContinuousAlpha.air 0.75; minPartlyContinuousAlpha.air 0.25;
        minFullyContinuousAlpha.water 0.75; minPartlyContinuousAlpha.water 0.25;
        minFullyContinuousAlpha.solid none; minPartlyContinuousAlpha.solid none;
    }
    segregated
    {
        type linear;
        minFullyContinuousAlpha.air 0.75; minPartlyContinuousAlpha.air 0.45;
        minFullyContinuousAlpha.water 0.75; minPartlyContinuousAlpha.water 0.45;
        minFullyContinuousAlpha.solid none; minPartlyContinuousAlpha.solid none;
    }
}
surfaceTension { air_water { type constant; sigma 0.072; } }
EOF
    } > "$c/constant/phaseProperties"
    { header dictionary momentumTransfer
      cat <<EOF
drag
{
    blending segregated;
    air_dispersedIn_water { type SchillerNaumann; }
    air_segregatedWith_water { type segregated; m 0.5; n 8; }
    water_dispersedIn_air { type SchillerNaumann; }
    air_water_displacedBy_solid
    {
        type AttouFerschneider; gas air; liquid water; solid solid; E1 $e1; E2 4.8;
    }
    solid_dispersedIn_air { \$air_water_displacedBy_solid; }
    solid_dispersedIn_water { \$air_water_displacedBy_solid; }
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
    { header dictionary heatTransfer
      cat <<'EOF'
blending
{
    type linear;
    minFullyContinuousAlpha.air 1; minPartlyContinuousAlpha.air 0;
    minFullyContinuousAlpha.water 1; minPartlyContinuousAlpha.water 0;
    minFullyContinuousAlpha.solid none; minPartlyContinuousAlpha.solid none;
}
air_dispersedIn_water_inThe_air { type spherical; residualAlpha 1e-4; }
air_dispersedIn_water_inThe_water { type RanzMarshall; residualAlpha 1e-4; }
water_dispersedIn_air_inThe_air { type RanzMarshall; residualAlpha 1e-4; }
water_dispersedIn_air_inThe_water { type spherical; residualAlpha 1e-4; }
solid_dispersedIn_air { type RanzMarshall; residualAlpha 1e-4; }
solid_dispersedIn_water { type RanzMarshall; residualAlpha 1e-4; }
EOF
    } > "$c/constant/heatTransfer"
    { header dictionary fvModels
      cat <<'EOF'
injection
{
    type massSource;
    phase water;
    cellZone { type containsPoints; points ((0.065 0.045 0.005)); }
    massFlowRate 0.4;
}
EOF
    } > "$c/constant/fvModels"
    # Fields: the bed and the water by cell centre (12 x 36 cells of 0.01 m).
    python3 - "$c/0" <<'PY'
import sys
d = sys.argv[1]
solid, water, air = [], [], []
for j in range(36):
    y = (j + 0.5) * 0.01
    for i in range(12):
        s = max(0.0, 0.5 * (1 - y / 0.15))
        w = (1 - s) * 0.6 if y < 0.1 else 0.0
        solid.append(s); water.append(w); air.append(1 - s - w)
def head(cls, obj):
    return "FoamFile { format ascii; class %s; object %s; }\n" % (cls, obj)
def lst(v):
    return "nonuniform List<scalar> %d (\n%s\n)" % (len(v), "\n".join("%.16g" % x for x in v))
def scalar(obj, internal, bnd, dims="[0 0 0 0 0 0 0]", extra=""):
    with open(d + "/" + obj, "w") as f:
        f.write(head("volScalarField", obj) + "dimensions %s;\ninternalField %s;\nboundaryField\n{\n%s\n    frontAndBack { type empty; }\n}\n%s" % (dims, internal, bnd, extra))
scalar("alpha.solid", lst(solid), "    top { type zeroGradient; }\n    walls { type zeroGradient; }")
scalar("alpha.water", lst(water), "    top { type inletOutlet; phi phi.water; inletValue uniform 0; value uniform 0; }\n    walls { type zeroGradient; }")
scalar("alpha.air", lst(air), "    top { type inletOutlet; phi phi.air; inletValue uniform 1; value uniform 1; }\n    walls { type zeroGradient; }")
# Temperatures vary in x and y everywhere: a uniform region would make the
# limitedLinear limiter of its energy a tie decided by the round-off of the
# gradient of a constant field.
for ph, T, gy in (("air", 300, 8), ("water", 310, -6), ("solid", 330, -12)):
    v = [T + gy * ((j + 0.5) / 36) + 0.7 * ((i + 0.5) / 12) ** 2 for j in range(36) for i in range(12)]
    b = "    top { type zeroGradient; }\n    walls { type zeroGradient; }" if ph == "solid" else \
        "    top { type inletOutlet; phi phi.%s; inletValue uniform %g; value uniform %g; }\n    walls { type zeroGradient; }" % (ph, T, T)
    # The injected water enters at 315 K.
    src = "sources { injection { type uniformInletOutlet; uniformInletValue 315; } }\n" if ph == "water" else ""
    scalar("T." + ph, lst(v), b, "[0 0 0 1 0 0 0]", src)
scalar("p", "uniform 1e5", "    top { type calculated; value uniform 1e5; }\n    walls { type calculated; value uniform 1e5; }", "[1 -1 -2 0 0 0 0]")
scalar("p_rgh", "uniform 1e5", "    top { type prghTotalPressure; p0 uniform 1e5; U U.air; phi phi.air; rho rho.air; value uniform 1e5; }\n    walls { type fixedFluxPressure; value uniform 1e5; }", "[1 -1 -2 0 0 0 0]")
for ph in ("air", "water"):
    with open(d + "/U." + ph, "w") as f:
        f.write(head("volVectorField", "U." + ph) + "dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
                "    top { type pressureInletOutletVelocity; phi phi.%s; value uniform (0 0 0); }\n    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n" % ph
                + ("sources { injection { type uniformInletOutlet; uniformInletValue (0 0 0); } }\n" if ph == "water" else ""))
PY
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    c=$WORK/bed
    rm -rf "${c:?}"
    writeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $STORE; do gzip -9 -n -c "$c/$END_TIME/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

fail=0
ref=$WORK/ref
rm -rf "${ref:?}"; mkdir -p "$ref"
for f in $STORE; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
c=$WORK/bed
rm -rf "${c:?}"
writeCase "$c"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed"; exit 1; }
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
# (The general "OpenFOAM 14 case run with 13's forms" notice is expected:
# the forms 14 changed for this case are the ones checked here.)
if grep "\[approximated\]" "$c/log.vela" | grep -vq "is run with OpenFOAM 13's solver forms"; then
    echo "FAIL: ran approximated (not OpenFOAM $FOUNDATION's algorithm)"; grep "approximated" "$c/log.vela" | head -3; exit 1
fi
grep -q "Solving for e.solid" "$c/log.vela" || { echo "FAIL: no solid energy equation"; fail=1; }
if python3 "$FIELDS" "$c/$END_TIME" "$ref" "$TOL" $COMPARE; then echo "PASS bed"; else echo "FAIL bed"; fail=1; fi

# Decomposed on 2 processors, split in x (2 1 1) and in y (1 2 1): vela
# decomposePar, mpirun -np 2 vela -parallel, vela reconstructPar, against
# the serial reference. (The void fraction's upwind value across processor
# faces needs its ghost cells: NaN before.) OpenFOAM 13's own 2 1 1 run
# differs from its serial one by 1e-3 in U.air at the processor faces next
# to the bed; its 1 2 1 run and Vela's both agree with serial. Skipped
# without mpirun or an MPI build.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
mkdir -p "$WORK/none"
if ! command -v mpirun > /dev/null; then
    echo "== decomposed bed: SKIPPED (mpirun not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== decomposed bed: SKIPPED (VelaCFD built without MPI)"
else
    for n in "2 1 1" "1 2 1"; do
        pc=$WORK/bed-par-${n// /}
        rm -rf "${pc:?}"
        writeCase "$pc"
        cp -r "$c/constant/polyMesh" "$pc/constant/"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n' > "$pc/system/decomposeParDict"
        printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (%s); }\n' "$n" >> "$pc/system/decomposeParDict"
        if (cd "$pc" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) &&
            python3 "$FIELDS" "$pc/$END_TIME" "$ref" "$TOL" $COMPARE; then
            echo "PASS bed on 2 processors ($n)"
        else
            tail -5 "$pc"/log.* 2>/dev/null; echo "FAIL bed on 2 processors ($n)"; fail=1
        fi
    done
fi

# Must-fail controls (and, for OpenFOAM 14, the case read as OpenFOAM 13).
controls="cv e1"; [ "$FOUNDATION" = 14 ] && controls="cv e1 of13"
for k in $controls; do
    ctl=$WORK/control-$k
    rm -rf "${ctl:?}"
    if [ $k = cv ]; then
        writeCase "$ctl" 2200 280; what="solid Cv 2200"
        grep -q "Cv 2200;" "$ctl/constant/physicalProperties.solid" || { echo "control edit failed ($k)"; exit 1; }
    elif [ $k = e1 ]; then
        writeCase "$ctl" 2000 300; what="AttouFerschneider E1 300"
        grep -q "E1 300;" "$ctl/constant/momentumTransfer" || { echo "control edit failed ($k)"; exit 1; }
    else
        writeCase "$ctl" 2000 280 13; what="OpenFOAM 13 forms (gas-liquid E2)"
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

[ $fail = 0 ] && echo "of${FOUNDATION}EulerStationaryBed: all cases passed" || { echo "of${FOUNDATION}EulerStationaryBed: FAILED"; exit 1; }
