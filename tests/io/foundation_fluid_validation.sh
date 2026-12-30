#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM Foundation multicomponentFluid cases: a lock
# exchange (water and sludge, slightly compressible perfectFluid liquids,
# in a closed 2-D tank, gravity, laminar, 10 steps) written twice:
#   - as OpenFOAM v1912 expects it: rhoReactingBuoyantFoam,
#     thermophysicalProperties with multiComponentMixture and inertSpecie,
#     combustionModel none, div(phiv,p), a v1912 setFieldsDict; run by
#     OpenFOAM v1912 and by VelaCFD;
#   - as an OpenFOAM Foundation case: `solver multicomponentFluid`,
#     physicalProperties with multicomponentMixture, defaultSpecie and hf,
#     momentumTransport, div(phi,(p|rho)), the Foundation setFieldsDict (run
#     by `vela setFields`); run by VelaCFD (-strict).
# Both layouts convect the species and energy with
# `Gauss multivariateIndependent { sludge linear; ".*" upwind; }` (the
# tutorial's vanLeer flips on round-off where the mass fractions are
# exactly uniform, as every TVD limiter, so the gate uses linear).
# VelaCFD on the Foundation layout must agree with VelaCFD on the v1912
# layout to round-off (1e-10; the energy reference temperatures differ),
# and with OpenFOAM v1912 to 1e-9. Must-fail
# control: the sludge rho0 1000 -> 1001 in the Foundation copy.
# radiationRoom: v1912's hotRadiationRoom (buoyantSimpleFoam, P1, 3
# iterations) and the same case as a Foundation `solver fluid` case (steady
# controls in PIMPLE, absorptionEmissionModel constant with constantCoeffs,
# the wall emissivity in G's MarshakRadiation conditions instead of
# boundaryRadiationProperties, thermophysicalTransport Prt 1), each against
# its own OpenFOAM to 1e-4 (round-off grows fast in the first iterations).
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_fluid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoReactingBuoyantFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoReactingBuoyantFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
# The Foundation copies are checked against the same case in v1912 layout:
# VelaCFD runs them with v1912's compressible discretisation (OpenFOAM 13's
# own stress form and pressure work are validated against OpenFOAM 13 in
# the foundationBlockedChannel gate).
export VELA_V1912_FORMS=1
COMPARE="$HERE/../solvers/compare_fields.py"

header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}
field() {  # file class object dimensions internal boundary-body
    { header "$2" "$3"; printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n%s\n}\n' "$4" "$5" "$6"; } > "$1"
}
species() {  # Hf keyword (Hf: v1912, hf: Foundation)
    for s in "water 990 0.99e-3" "sludge 1000 1e-3"; do
        set -- "$1" $s
        printf '%s\n{\n    specie { molWeight 18; }\n    equationOfState { R 3000; rho0 %s; }\n' "$2" "$3"
        printf '    thermodynamics { Cv 4195; %s 0; }\n    transport { mu %s; Pr 1; }\n}\n' "$1" "$4"
    done
}

c="$WORK/v1912"
rm -rf "$c" "$WORK/v1912_vela" "$WORK/foundation" "$WORK/foundation_control"
mkdir -p "$c/system" "$c/constant" "$c/0"
{ header dictionary blockMeshDict; cat << 'EOF'
convertToMeters 1;
vertices ((0 0 0) (10 0 0) (10 2 0) (0 2 0) (0 0 2) (10 0 2) (10 2 2) (0 2 2));
blocks (hex (0 1 2 3 4 5 6 7) (100 20 1) simpleGrading (1 1 1));
boundary
(
    left { type wall; faces ((0 4 7 3)); }
    right { type wall; faces ((1 5 6 2)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top { type wall; faces ((3 2 6 7)); }
    frontBack { type empty; faces ((0 1 2 3) (4 5 6 7)); }
);
EOF
} > "$c/system/blockMeshDict"
{ header dictionary controlDict; cat << 'EOF'
application     rhoReactingBuoyantFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.5;
deltaT          0.05;
writeControl    runTime;
writeInterval   0.5;
purgeWrite      0;
writeFormat     ascii;
writePrecision  17;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
adjustTimeStep  no;
EOF
} > "$c/system/controlDict"
{ header dictionary fvSchemes; cat << 'EOF'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss linearUpwind grad(U);
    div(phi,Yi_h)   Gauss multivariateIndependent
    {
        sludge          linear;
        ".*"            upwind;
    };
    div(phi,K)      Gauss upwind;
    div(phiv,p)     Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p_rgh; }
EOF
} > "$c/system/fvSchemes"
{ header dictionary fvSolution; cat << 'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    p_rghFinal { $p_rgh; }
    "(U|e|Yi)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|e)Final" { $U; }
}
PIMPLE
{
    momentumPredictor   yes;
    nOuterCorrectors    1;
    nCorrectors         2;
    nNonOrthogonalCorrectors 0;
    pRefValue           0;
    pRefPoint           (0.1 0.1 1);
}
EOF
} > "$c/system/fvSolution"
{ header dictionary setFieldsDict; cat << 'EOF'
defaultFieldValues (volScalarFieldValue sludge 0 volScalarFieldValue water 1);
regions
(
    boxToCell
    {
        box (0 0 0) (5 2 2);
        fieldValues (volScalarFieldValue sludge 1 volScalarFieldValue water 0);
    }
);
EOF
} > "$c/system/setFieldsDict"
{ header dictionary thermophysicalProperties; cat << 'EOF'
thermoType
{
    type            heRhoThermo;
    mixture         multiComponentMixture;
    transport       const;
    thermo          eConst;
    equationOfState perfectFluid;
    specie          specie;
    energy          sensibleInternalEnergy;
}
species (water sludge);
inertSpecie water;
EOF
  species Hf; } > "$c/constant/thermophysicalProperties"
{ header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } > "$c/constant/g"
{ header dictionary turbulenceProperties; printf 'simulationType laminar;\n'; } > "$c/constant/turbulenceProperties"
{ header dictionary combustionProperties; printf 'combustionModel none;\n'; } > "$c/constant/combustionProperties"
{ header dictionary chemistryProperties
  printf 'chemistryType { solver none; method standard; }\nchemistry off;\ninitialChemicalTimeStep 1e-7;\n'; } \
    > "$c/constant/chemistryProperties"

E='    frontBack { type empty; }'
field "$c/0/T" volScalarField T "[0 0 0 1 0 0 0]" 300 "$E
    \".*\" { type zeroGradient; }"
field "$c/0/U" volVectorField U "[0 1 -1 0 0 0 0]" "(0 0 0)" "$E
    \".*\" { type slip; }"
field "$c/0/p" volScalarField p "[1 -1 -2 0 0 0 0]" 0 "$E
    \".*\" { type calculated; value uniform 0; }"
field "$c/0/p_rgh" volScalarField p_rgh "[1 -1 -2 0 0 0 0]" 0 "$E
    \".*\" { type fixedFluxPressure; value uniform 0; }"
field "$c/0/sludge" volScalarField sludge "[0 0 0 0 0 0 0]" 0 "$E
    \".*\" { type zeroGradient; }"
field "$c/0/water" volScalarField water "[0 0 0 0 0 0 0]" 1 "$E
    \".*\" { type zeroGradient; }"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }

# --- the Foundation layout (its own setFields, by VelaCFD) ---------------------------
f="$WORK/foundation"
cp -r "$c" "$f"
rm -rf "$f"/log.* "$f/constant/combustionProperties" "$f/constant/chemistryProperties" "$f/system/setFieldsDict"
sed -i 's/^application .*/solver          multicomponentFluid;/' "$f/system/controlDict"
sed -i 's/div(phiv,p) /div(phi,(p|rho)) /' "$f/system/fvSchemes"
rm "$f/constant/thermophysicalProperties" "$f/constant/turbulenceProperties"
{ header dictionary physicalProperties; cat << 'EOF'
thermoType
{
    type            heRhoThermo;
    mixture         multicomponentMixture;
    transport       const;
    thermo          eConst;
    equationOfState perfectFluid;
    specie          specie;
    energy          sensibleInternalEnergy;
}
species (water sludge);
defaultSpecie water;
EOF
  species hf; } > "$f/constant/physicalProperties"
{ header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$f/constant/momentumTransport"
{ header dictionary setFieldsDict; cat << 'EOF'
defaultValues { sludge 0; water 1; }
zones
{
    sludge
    {
        type        box;
        box         (0 0 0) (5 2 2);
        values { sludge 1; water 0; }
    }
}
EOF
} > "$f/system/setFieldsDict"
(cd "$f" && "$BUILD/vela" setFields > log.setFields 2>&1) || { echo "vela setFields failed"; tail "$f/log.setFields"; exit 1; }
cp -r "$f" "${f}_control"
sed -i '/^sludge/,/^}/ s/rho0 1000;/rho0 1001;/' "${f}_control/constant/physicalProperties"
grep -q "rho0 1001;" "${f}_control/constant/physicalProperties" || { echo "control edit failed"; exit 1; }

# --- runs and comparisons -----------------------------------------------------------
(cd "$c" && setFields > log.setFields 2>&1 && rhoReactingBuoyantFoam > log.rhoReactingBuoyantFoam 2>&1) ||
    { echo "OpenFOAM failed"; tail "$c"/log.*; exit 1; }
v="$WORK/v1912_vela"
cp -r "$c" "$v"
rm -rf "$v/0.5" "$v"/log.*
fail=0
for r in "$v" "$f" "${f}_control"; do
    "$BUILD/vela" -strict -case "$r" > "$r/log.vela" 2>&1 || { echo "  vela failed ($r)"; tail "$r/log.vela"; fail=1; }
done
[ "$fail" -eq 0 ] || exit 1
grep -q "solver module multicomponentFluid: running as rhoReactingBuoyantFoam" "$f/log.vela" ||
    { echo "  multicomponentFluid was not mapped to rhoReactingBuoyantFoam"; fail=1; }
fields="U p_rgh p T sludge water phi"
echo "== VelaCFD, Foundation layout vs v1912 layout"
# Not the same bits: OpenFOAM 13's eConst energy is Cv (T - Tref) with Tref
# = Tstd (298.15 K) by default, v1912's Cv T, so the energy level differs
# and the two runs agree to round-off.
python3 "$COMPARE" "$f/0.5" "$v/0.5" 1e-10 $fields || fail=1
echo "== VelaCFD vs OpenFOAM v1912"
python3 "$COMPARE" "$v/0.5" "$c/0.5" 1e-9 $fields || fail=1
if python3 "$COMPARE" "${f}_control/0.5" "$c/0.5" 1e-9 $fields > "${f}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the sludge density change"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

# --- radiationRoom ----------------------------------------------------------------------
RR=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantSimpleFoam/hotRadiationRoom" ]; then
        RR=$d/heatTransfer/buoyantSimpleFoam/hotRadiationRoom
        break
    fi
done
[ -n "$RR" ] || { echo "hotRadiationRoom tutorial not found"; exit 1; }
r="$WORK/radiationRoom"
rm -rf "$r" "${r}_foundation"
cp -r "$RR" "$r"
chmod -R u+w "$r"
rm -rf "$r"/log.*
sed -i 's/^endTime .*/endTime 3;/; s/^writeInterval .*/writeInterval 3;/' "$r/system/controlDict"
(cd "$r" && blockMesh > log.blockMesh 2>&1) || { echo "radiationRoom: blockMesh failed"; exit 1; }
rf="${r}_foundation"
cp -r "$r" "$rf"
sed -i 's/^application .*/solver          fluid;/' "$rf/system/controlDict"
sed -i 's/^SIMPLE$/PIMPLE/' "$rf/system/fvSolution"
mv "$rf/constant/thermophysicalProperties" "$rf/constant/physicalProperties"
sed -i 's/\bHf\b/hf/' "$rf/constant/physicalProperties"
mv "$rf/constant/turbulenceProperties" "$rf/constant/momentumTransport"
{ header dictionary thermophysicalTransport; printf 'RAS\n{\n    model eddyDiffusivity;\n    Prt 1;\n}\n'; } \
    > "$rf/constant/thermophysicalTransport"
rm "$rf/constant/boundaryRadiationProperties"
{ header dictionary radiationProperties; cat << 'EOF'
radiation on;
radiationModel  P1;
solverFreq 1;
absorptionEmissionModel constant;
constantCoeffs
{
    absorptivity    0.5;
    emissivity      0.5;
    E               0;
}
scatterModel    none;
sootModel       none;
EOF
} > "$rf/constant/radiationProperties"
# OpenFOAM 13 runs radiation only through the radiation fvModel.
{ header dictionary fvModels; printf 'radiation\n{\n    type radiation;\n    libs ("libradiationModels.so");\n}\n'; } \
    > "$rf/constant/fvModels"
sed -i 's/type            MarshakRadiation;/type MarshakRadiation; emissivityMode lookup; emissivity uniform 1.0;/' "$rf/0/G"
grep -q "emissivityMode lookup" "$rf/0/G" || { echo "radiationRoom: G edit failed"; exit 1; }
echo "== radiationRoom"
# The two layouts are different algorithms (OpenFOAM 13 solves G before h,
# relaxes p, not p_rgh, and uses its own Avogadro constant): after 3
# iterations OpenFOAM 13 and v1912 differ by 100% in U. So each layout is
# judged against its own OpenFOAM: the v1912 layout against OpenFOAM v1912
# run here, the Foundation layout against stored OpenFOAM 13 results ($rf
# run by foamRun with OpenFOAM 13 sourced; fields at 3 gzipped). The early
# iterations amplify round-off (OpenFOAM v1912 moves U by 1e-5 from a 1e-12
# change in T; VelaCFD's own 1 vs 4 threads with a multicolour DIC by 1e-3),
# so VelaCFD runs OpenFOAM's sequential DIC/DILU order (VELA_NATURAL_DIC=1),
# which GPU builds don't have: there the comparisons are skipped.
RREF="$HERE/data/foundationFluidRadiationRoom13"
RFIELDS="U p_rgh T G k epsilon phi"
RFIELDS13="U p_rgh T G k epsilon"  # phi not stored (U covers it)
ro="${r}_openfoam"
rm -rf "$ro" "${rf}_ref"
cp -r "$r" "$ro"
(cd "$ro" && buoyantSimpleFoam > log.run 2>&1) || { echo "  OpenFOAM v1912 failed (radiationRoom)"; tail "$ro/log.run"; fail=1; }
mkdir -p "${rf}_ref"
for x in $RFIELDS13; do gunzip -c "$RREF/$x.gz" > "${rf}_ref/$x"; done
# The Foundation layout runs with OpenFOAM 13's own forms (no VELA_V1912_FORMS).
for d in "$r" "$rf"; do
    env -u VELA_V1912_FORMS VELA_NATURAL_DIC=1 "$BUILD/vela" -strict -case "$d" > "$d/log.vela" 2>&1 ||
        { echo "  vela failed ($d)"; tail "$d/log.vela"; fail=1; }
done
if [ "$fail" -eq 0 ]; then
    grep -q "solver module fluid: running as buoyantSimpleFoam" "$rf/log.vela" ||
        { echo "  fluid was not mapped to buoyantSimpleFoam"; fail=1; }
    if grep -q "(cuda backend)" "$r/log.vela"; then
        echo "  skipped on a GPU build: the comparisons need OpenFOAM's sequential DIC/DILU order"
    else
        echo "  VelaCFD (v1912 layout) vs OpenFOAM v1912:"
        # shellcheck disable=SC2086 # field names are words
        python3 "$COMPARE" "$r/3" "$ro/3" 1e-4 $RFIELDS || fail=1
        echo "  VelaCFD (Foundation layout) vs OpenFOAM 13:"
        python3 "$COMPARE" "$rf/3" "${rf}_ref" 1e-4 $RFIELDS13 || fail=1
        if python3 "$COMPARE" "$rf/3" "$ro/3" 1e-4 $RFIELDS > "$rf/control.txt" 2>&1; then
            echo "  must-fail control PASSED: the Foundation layout matches OpenFOAM v1912"; fail=1
        else
            echo "  must-fail control (Foundation layout against OpenFOAM v1912): detected (as required)"
        fi
    fi
fi

if [ "$fail" -ne 0 ]; then
    echo "Foundation fluid gates FAILED"
    exit 1
fi
echo "Foundation fluid gates passed"
