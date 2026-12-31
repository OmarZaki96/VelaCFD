#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the OpenFOAM Foundation fvModels/fvConstraints that
# VelaCFD translates to fvOptions, and of the v2412 fvOptions selectionMode
# geometric. Each case is written once as OpenFOAM v1912 expects it (fvOptions
# with cellZone/cellSet selections), run by OpenFOAM, and once in the newer
# form, run by VelaCFD (the `vela` command, -strict):
#   - geometric: scalarTransportFoam pitzDaily with a semi-implicit T source on
#     a cylinder of cells minus a box (v1912: a cellSet made by topoSet;
#     VelaCFD: selectionMode geometric with `use cylinder` + `subtract box`);
#   - incompressible: simpleFoam pitzDaily (Foundation incompressibleFluid)
#     with the fvModels actuationDisk, rotorDisk (omega in [rpm]),
#     porosityForce (DarcyForchheimer, a coordinate system named from
#     constant/coordinateSystems) and buoyancyForce, and the fvConstraint
#     fixedValue on a `cellZone { type box; }` zone generator (v1912:
#     actuationDiskSource, rotorDisk, explicitPorositySource, buoyancyForce,
#     vectorFixedValueConstraint on a cellSet); laminar, since OpenFOAM 13's
#     RAS forms (which VelaCFD follows in Foundation incompressible cases,
#     validated by the foundationRAS gate) differ from v1912's;
#   - compressible: rhoSimpleFoam angledDuctExplicitFixedCoeff (Foundation
#     fluid) with the fvModel porosityForce (fixedCoeff) and the
#     fvConstraints fixedTemperature and fixedValue (v1912: the tutorial's
#     fvOptions).
# Must-fail controls: each VelaCFD case is repeated with one model coefficient
# changed, and must FAIL the comparison.
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_fv_models_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
# The Foundation copies are checked against the same case in v1912 layout:
# VelaCFD runs them with v1912's compressible discretisation (OpenFOAM 13's
# own stress form and pressure work are validated against OpenFOAM 13 in
# the foundationBlockedChannel gate).
export VELA_V1912_FORMS=1
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}
tight() {  # case solver-entries: converged solves (PCG/DIC for p, PBiCGStab/DILU else)
    local s
    for k in $2; do
        s='PBiCGStab; preconditioner DILU'
        [ "$k" = p ] && s='PCG; preconditioner DIC'
        fd -entry "solvers/$k" -set "{ solver $s; tolerance 1e-14; relTol 0; maxIter 5000; }" "$1/system/fvSolution"
    done
}
copyCase() {  # tutorial name
    rm -rf "${WORK:?}/$2" "$WORK/$2_vela" "$WORK/$2_vela_control"
    cp -r "$TUT/$1" "$WORK/$2"
    chmod -R u+w "$WORK/$2"
    rm -rf "$WORK/$2"/[1-9]* "$WORK/$2"/log.*
}
foundation() {  # case module: no application, solver <module>
    fd -entry application -remove "$1/system/controlDict"
    fd -entry solver -add "$2" "$1/system/controlDict"
}

# --- geometric --------------------------------------------------------------------
c="$WORK/geometric"
copyCase basic/scalarTransportFoam/pitzDaily geometric
fd -entry endTime -set 0.002 "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
tight "$c" T
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
src='type scalarSemiImplicitSource; volumeMode specific; injectionRateSuSp { T (10 -1); }'
cp -r "$c" "${c}_vela"
cat > "$c/system/topoSetDict" <<EOF
$(header dictionary topoSetDict)
actions
(
    { name src; type cellSet; action new; source cylinderToCell; p1 (0.05 0 -1); p2 (0.05 0 1); radius 0.012; }
    { name src; type cellSet; action subtract; source boxToCell; box (0.045 -0.003 -1) (0.06 0.003 1); }
);
EOF
(cd "$c" && topoSet > log.topoSet 2>&1) || { echo "topoSet failed"; tail "$c/log.topoSet"; exit 1; }
header dictionary fvOptions > "$c/constant/fvOptions"
echo "source { $src selectionMode cellSet; cellSet src; }" >> "$c/constant/fvOptions"
v="${c}_vela"
header dictionary fvOptions > "$v/constant/fvOptions"
cat >> "$v/constant/fvOptions" <<EOF
source
{
    $src
    selectionMode geometric;
    selection
    {
        disk { action use; source cylinder; point1 (0.05 0 -1); point2 (0.05 0 1); radius 0.012; }
        slot { action subtract; source box; box (0.045 -0.003 -1) (0.06 0.003 1); }
    }
}
EOF
cp -r "$v" "${v}_control"
sed -i 's/radius 0.012;/radius 0.014;/' "${v}_control/constant/fvOptions"

# --- incompressible ---------------------------------------------------------------
c="$WORK/incompressible"
copyCase incompressible/simpleFoam/pitzDaily incompressible
rm -rf "$c/system/streamlines"
fd -entry functions -remove "$c/system/controlDict" || true
for k in endTime writeInterval; do fd -entry $k -set 5 "$c/system/controlDict"; done
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
tight "$c" 'p "(U|k|epsilon|omega|f|v2)"'
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
# Symmetry planes instead of empty front and back: v1912's rotorDisk crashes
# (rotorDiskSource::setFaceArea) on the faces of empty patches.
sed -i -E 's/type( +)empty;/type\1symmetry;/' "$c/system/blockMeshDict" "$c"/0/*
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
cat > "$c/system/topoSetDict" <<EOF
$(header dictionary topoSetDict)
actions
(
    { name disk; type cellSet; action new; source boxToCell; box (0.05 -0.02 -1) (0.06 0.02 1); }
    { name rotor; type cellSet; action new; source boxToCell; box (0.12 -0.02 -1) (0.14 0.02 1); }
    { name por; type cellSet; action new; source boxToCell; box (0.2 -0.02 -1) (0.22 0.02 1); }
    { name disk; type cellZoneSet; action new; source setToCellZone; set disk; }
    { name rotor; type cellZoneSet; action new; source setToCellZone; set rotor; }
    { name por; type cellZoneSet; action new; source setToCellZone; set por; }
    { name ufix; type cellSet; action new; source boxToCell; box (0.25 -0.01 -1) (0.27 0.01 1); }
);
EOF
(cd "$c" && topoSet > log.topoSet 2>&1) || { echo "topoSet failed"; tail "$c/log.topoSet"; exit 1; }
cat > "$c/constant/g" <<EOF
$(header uniformDimensionedVectorField g)
dimensions [0 1 -2 0 0 0 0];
value (1 -2 0);
EOF
cp -r "$c" "${c}_vela"
disk='diskDir (1 0 0); Cp 0.386; Ct 0.58; diskArea 0.001; upstreamPoint (0.0301 0.00123 0.0001);'
rotorCommon='nBlades 3; tipEffect 0.96; inletFlowType local; inletVelocity (10 0 0); geometryMode specified; origin (0.13 0 0);
    axis (1 0 0); refDirection (0 1 0); trimModel fixedTrim; rhoRef 1; rhoInf 1;
    fixedTrimCoeffs { theta0 0; theta1c 0; theta1s 0; }
    flapCoeffs { beta0 0; beta1c 0; beta2s 0; }
    blade { data ( (profile1 (0.001 -6 0.002)) (profile1 (0.03 -6 0.002)) ); }
    profiles { profile1 { type lookup; data ( (-90 0.21 1.45) (-10 0.07 0.8) (0 0.02 0) (10 0.07 0.8) (90 0.21 1.45) ); } }'
darcy='type DarcyForchheimer; d (5e6 -1000 -1000); f (0 0 0);'
axes='origin (0 0 0); e1 (0.70710678 0.70710678 0); e2 (0 0 1);'
header dictionary fvOptions > "$c/constant/fvOptions"
cat >> "$c/constant/fvOptions" <<EOF
disk { type actuationDiskSource; fields (U); selectionMode cellZone; cellZone disk; $disk }
rotor { type rotorDisk; fields (U); selectionMode cellZone; cellZone rotor; rpm 1000; $rotorCommon }
porosity
{
    type explicitPorositySource;
    explicitPorositySourceCoeffs
    {
        selectionMode cellZone; cellZone por; $darcy
        coordinateSystem { $axes }
    }
}
gravity { type buoyancyForce; fields (U); }
ufix { type vectorFixedValueConstraint; selectionMode cellSet; cellSet ufix; fieldValues { U (1 0.5 0); } }
EOF
v="${c}_vela"
foundation "$v" incompressibleFluid
header dictionary coordinateSystems > "$v/constant/coordinateSystems"
echo "porAxes { type cartesian; origin (0 0 0); coordinateRotation { type axesRotation; e1 (0.70710678 0.70710678 0); e2 (0 0 1); } }" >> "$v/constant/coordinateSystems"
header dictionary fvModels > "$v/constant/fvModels"
cat >> "$v/constant/fvModels" <<EOF
disk { type actuationDisk; cellZone disk; $disk }
rotor { type rotorDisk; cellZone rotor; omega 1000 [rpm]; $rotorCommon }
porosity { type porosityForce; porosityForceCoeffs { cellZone por; $darcy coordinateSystem porAxes; } }
gravity { type buoyancyForce; }
EOF
header dictionary fvConstraints > "$v/system/fvConstraints"
echo 'ufix { type fixedValue; cellZone { type box; box (0.25 -0.01 -1) (0.27 0.01 1); } fieldValues { U (1 0.5 0); } }' >> "$v/system/fvConstraints"
cp -r "$v" "${v}_control"
sed -i 's/Cp 0.386;/Cp 0.39;/' "${v}_control/constant/fvModels"

# --- compressible -----------------------------------------------------------------
c="$WORK/compressible"
copyCase compressible/rhoSimpleFoam/angledDuctExplicitFixedCoeff compressible
for k in endTime writeInterval; do fd -entry $k -set 5 "$c/system/controlDict"; done
fd -entry writePrecision -set 17 "$c/system/controlDict"
tight "$c" 'p U e "(k|epsilon)"'
(cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1) ||
    { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
cp -r "$c" "${c}_vela"
v="${c}_vela"
foundation "$v" fluid
rm "$v/constant/fvOptions"
header dictionary fvModels > "$v/constant/fvModels"
cat >> "$v/constant/fvModels" <<EOF
porosity
{
    type porosityForce;
    porosityForceCoeffs
    {
        cellZone porosity;
        type fixedCoeff;
        fixedCoeffCoeffs
        {
            alpha (500 -1000 -1000); beta (0 0 0); rhoRef 1;
            coordinateSystem
            {
                type cartesian; origin (0 0 0);
                coordinateRotation { type axesRotation; e1 (0.70710678 0.70710678 0); e2 (0 0 1); }
            }
        }
    }
}
EOF
header dictionary fvConstraints > "$v/system/fvConstraints"
cat >> "$v/system/fvConstraints" <<EOF
fixedTemperature { type fixedTemperature; cellZone porosity; mode uniform; temperature 350; }
porosityTurbulence { type fixedValue; cellZone porosity; fieldValues { k 1; epsilon 150; } }
EOF
# OpenFOAM 13 refuses SIMPLE/pMinFactor and pMaxFactor: the same limits go
# in fvConstraints as limitPressure minFactor/maxFactor.
pmin=$(sed -n 's/^ *pMinFactor  *\([^;]*\);.*/\1/p' "$v/system/fvSolution")
pmax=$(sed -n 's/^ *pMaxFactor  *\([^;]*\);.*/\1/p' "$v/system/fvSolution")
if [ -n "$pmin$pmax" ]; then
    sed -i '/^ *p\(Min\|Max\)Factor /d' "$v/system/fvSolution"
    echo "limitp { type limitPressure; ${pmin:+minFactor $pmin;} ${pmax:+maxFactor $pmax;} }" >> "$v/system/fvConstraints"
fi
cp -r "$v" "${v}_control"
sed -i 's/temperature 350;/temperature 351;/' "${v}_control/system/fvConstraints"

fail=0
run() {  # name app end tolerance fields...
    local name=$1 app=$2 end=$3 tol=$4
    shift 4
    local c="$WORK/$name"
    echo "== $name"
    (cd "$c" && $app > log.$app 2>&1) || { echo "  $name: $app failed"; tail "$c/log.$app"; fail=1; return; }
    for v in "${c}_vela" "${c}_vela_control"; do
        "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 ||
            { echo "  $name: vela failed ($v)"; tail "$v/log.vela"; fail=1; return; }
    done
    python3 "$COMPARE" "${c}_vela/$end" "$c/$end" "$tol" "$@" || fail=1
    if python3 "$COMPARE" "${c}_vela_control/$end" "$c/$end" "$tol" "$@" > "${c}_vela_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the changed coefficient"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
run geometric scalarTransportFoam 0.002 1e-10 T
# 1e-9: round-off from OpenFOAM 13's face centres and viscous-stress form
# (the Foundation layout) reaches 1.4e-10 in U.
run incompressible simpleFoam 5 1e-9 U p phi
# 3e-6, not 1e-9: OpenFOAM 13's Avogadro number (6.02214e23, used by the
# Foundation layout) differs from v1912's by 3e-7, so R and rho do too.
run compressible rhoSimpleFoam 5 3e-6 U p phi T k epsilon nut rho

if [ "$fail" -ne 0 ]; then
    echo "Foundation fvModels gates FAILED"
    exit 1
fi
echo "Foundation fvModels gates passed"
