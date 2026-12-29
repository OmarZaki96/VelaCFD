#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for fvOptions and MRF: each case is run with OpenFOAM and
# with `vela -strict`, and the written fields are compared (1e-6 of the
# largest reference value; the cases use 1e-12 linear-solver tolerances).
#
#   sources       vectorSemiImplicitSource (cellZone), limitVelocity,
#                 velocityDampingConstraint, vectorFixedValueConstraint (cellSet)
#   kEpsilon      scalarSemiImplicitSource on k and epsilon (absolute volume),
#                 scalarFixedValueConstraint on k, a vector source limited by
#                 timeStart/duration and selected by points
#   reynoldsStress  symmTensorSemiImplicitSource and symmTensorFixedValueConstraint
#                 on R (LRR, simpleFoam)
#   maxwellSigma  the same on sigma (Maxwell, planarContraction, pimpleFoam)
#   porosityDisk  explicitPorositySource (DarcyForchheimer, rotated axes,
#                 negative-resistance rule) and actuationDiskSource
#   meanVelocity  meanVelocityForce in pimpleFoam (outer and PISO correctors),
#                 including its uniform/<name>Properties gradient and a restart
#   patchMeanVelocity  patchMeanVelocityForce (mean over the outlet patch)
#   buoyancy      buoyancyForce with constant/g
#   radialDisk    radialActuationDiskSource (tilted disk, strong radial terms)
#   acousticDamping  acousticDampingSource on a cellZone, URef from readFields
#   tabulatedAcceleration  tabulatedAccelerationSource (all three motion terms)
#   rotorDisk     rotorDisk: lookup and series profiles, flap and fixedTrim,
#                 specified geometry, local inflow, the written force field
#   rotorDiskAuto rotorDisk: automatic geometry, surface-normal inflow
#   mrfSimple     mixerVessel2D (simpleFoam, k-epsilon, MRF)
#   mrfPimple     mixerVessel2D as pimpleFoam (backward, 2 outer correctors)
#                 with omega a table of time and a non-rotating patch
#   mrfAmiSimple  mixerVesselAMI2D with its rotor as an MRF zone (simpleFoam,
#                 laminar): cyclicAMI faces of the zone as rotating walls
#   mrfAmiExcluded  the same with the AMI patches in nonRotatingPatches
#   mrfAmiPimple  mrfAmiSimple as pimpleFoam (2 outer correctors)
#   rhoSources    rhoSimpleFoam: actuation disk, buoyancy, enthalpy source,
#                 power-law porosity (density-weighted forms)
#   rhoPimpleSources  rhoPimpleFoam: tabulated acceleration, DarcyForchheimer
#   rhoSolidification, rhoPimpleSolidification  solidification porosity
#                 (drag rho D(T), D a table of the temperature)
#   rhoRotorDisk  rhoSimpleFoam with a rotor disk
#   rhoEnergy     limitTemperature and fixedTemperatureConstraint
#   rhoBuoyancyEnergy  buoyancyEnergy in rhoPimpleFoam
#   rhoViscousDissipation  viscousDissipation (control: the option off)
#   rhoHeatExchanger  effectivenessHeatExchangerSource (internal face zone)
#   rhoPimpleHeatExchanger  the same on the inlet patch with targetQdot
#   rhoMrfSimple  rhoSimpleFoam with an MRF zone and rotating walls
#   rhoMrfPimple  rhoPimpleFoam with an MRF zone, non-rotating walls and
#                 fixedFluxPressure
#   rhoMixer      rhoPimpleFoam/RAS/mixerVessel2D (MRF, porosity, k-epsilon)
#   directionalGradient  directionalPressureGradientExplicitSource in pimpleFoam
#                 (DarcyForchheimer, nu)
#   rhoDirectionalGradient  the same in rhoPimpleFoam (volumetricFlowRateTable)
#
# Must-fail control: each case runs again with one parameter of its option
# changed by 0.1%, and that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/fvOptions/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COMPARE="$HERE/../solvers/compare_fields.py"
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
command -v m4 >/dev/null || { echo "m4 is needed for the mixerVessel2D mesh"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/mixerVessel2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

# The Ubuntu v1912 package aborts on controlDict function objects
# (dictionary::digest); see tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
fd() { foamDictionary "$@" >/dev/null; }
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'

# Box channel (x along the flow unless rotated by the caller), laminar
# simpleFoam with tight solvers; cellZone "zone" and cellSet "diskSet".
channel() {  # dir nx ny nz Lx Ly Lz
    local d=$1
    rm -rf "$d" && mkdir -p "$d/system" "$d/constant" "$d/0"
    cat > "$d/system/blockMeshDict" <<EOF
$H
vertices ( (0 0 0) ($5 0 0) ($5 $6 0) (0 $6 0) (0 0 $7) ($5 0 $7) ($5 $6 $7) (0 $6 $7) );
blocks ( hex (0 1 2 3 4 5 6 7) ($2 $3 $4) simpleGrading (1 1 1) );
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$d/system/controlDict" <<EOF
$H
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 5; deltaT 1;
writeControl timeStep; writeInterval 5; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    cat > "$d/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear;
             div(phi,k) bounded Gauss upwind; div(phi,epsilon) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$d/system/fvSolution" <<EOF
$H
solvers {
 p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { ".*" 0.9; } }
EOF
    printf '%s\ntransportModel Newtonian; nu 1e-3;\n' "$H" > "$d/constant/transportProperties"
    printf '%s\nsimulationType laminar;\n' "$H" > "$d/constant/turbulenceProperties"
    cat > "$d/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (1 0 0);
boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; } walls { type noSlip; } }
EOF
    cat > "$d/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; } }
EOF
}

topo() {  # dir actions...
    local d=$1; shift
    printf '%s\nactions (\n' "$H" > "$d/system/topoSetDict"
    for a in "$@"; do printf ' %s\n' "$a" >> "$d/system/topoSetDict"; done
    printf ');\n' >> "$d/system/topoSetDict"
}
boxZone='{ name zoneSet; type cellSet; action new; source boxToCell; sourceInfo { box (0.3 0 0) (0.5 0.25 0.25); } }'
zoneFromSet='{ name zone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set zoneSet; } }'
diskSet='{ name diskSet; type cellSet; action new; source boxToCell; sourceInfo { box (0.6 0 0) (0.65 0.25 0.25); } }'

cases=()  # "name|endTime|control-file|control-sed|fields"

# --- general sources and constraints ------------------------------------------------
c="$WORK/sources"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" "$boxZone" "$zoneFromSet" "$diskSet"
cat > "$c/constant/fvOptions" <<EOF
$H
src1 { type vectorSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode specific;
       injectionRateSuSp { U ((0.5 0.1 0) -2); } }
lim  { type limitVelocity; selectionMode all; max 1.3; }
damp { type velocityDampingConstraint; selectionMode all; UMax 1.2; }
fix  { type vectorFixedValueConstraint; selectionMode cellSet; cellSet diskSet; fieldValues { U (0.5 0 0); } }
EOF
cases+=("sources|5|constant/fvOptions|s/(0.5 0.1 0) -2/(0.5005 0.1 0) -2/|U p phi")

# --- k-epsilon: scalar sources, constraint, time window, points selection ------------
c="$WORK/kEpsilon"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" "$boxZone" "$zoneFromSet" "$diskSet"
fd -entry endTime -set 4 "$c/system/controlDict"
fd -entry writeInterval -set 4 "$c/system/controlDict"
printf '%s\nsimulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }\n' "$H" \
    > "$c/constant/turbulenceProperties"
fd -entry nu -set 1e-5 "$c/constant/transportProperties"
for f in k:0.01:"[0 2 -2 0 0 0 0]":kqRWallFunction epsilon:0.02:"[0 2 -3 0 0 0 0]":epsilonWallFunction; do
    IFS=: read -r n v dims wf <<<"$f"
    cat > "$c/0/$n" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object $n; }
dimensions $dims; internalField uniform $v;
boundaryField { inlet { type fixedValue; value uniform $v; } outlet { type zeroGradient; } walls { type $wf; value uniform $v; } }
EOF
done
cat > "$c/0/nut" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; } walls { type nutkWallFunction; value uniform 0; } }
EOF
cat > "$c/constant/fvOptions" <<EOF
$H
kSrc { type scalarSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode absolute;
       injectionRateSuSp { k (1e-4 1e-5); epsilon (2e-4 -1e-3); } }
kFix { type scalarFixedValueConstraint; selectionMode cellSet; cellSet diskSet; fieldValues { k 0.02; } }
late { type vectorSemiImplicitSource; timeStart 2; duration 1; selectionMode points;
       points ((0.1 0.1 0.1) (0.9 0.2 0.2)); volumeMode specific; injectionRateSuSp { U ((0.5 0.1 0) 0); } }
EOF
cases+=("kEpsilon|4|constant/fvOptions|s/k (1e-4 1e-5)/k (1.001e-4 1e-5)/|U p phi k epsilon nut")

# --- symmTensor sources and constraints ------------------------------------------------
# LRR (simpleFoam): a symmTensorSemiImplicitSource on R in the zone and a
# symmTensorFixedValueConstraint on R in a cell set.
c="$WORK/reynoldsStress"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" "$boxZone" "$zoneFromSet" "$diskSet"
fd -entry endTime -set 4 "$c/system/controlDict"
fd -entry writeInterval -set 4 "$c/system/controlDict"
printf '%s\nsimulationType RAS; RAS { RASModel LRR; turbulence on; printCoeffs on; }\n' "$H" \
    > "$c/constant/turbulenceProperties"
fd -entry nu -set 1e-5 "$c/constant/transportProperties"
for f in k:0.01:"[0 2 -2 0 0 0 0]":kqRWallFunction epsilon:0.02:"[0 2 -3 0 0 0 0]":epsilonWallFunction; do
    IFS=: read -r n v dims wf <<<"$f"
    cat > "$c/0/$n" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object $n; }
dimensions $dims; internalField uniform $v;
boundaryField { inlet { type fixedValue; value uniform $v; } outlet { type zeroGradient; } walls { type $wf; value uniform $v; } }
EOF
done
cat > "$c/0/R" <<'EOF'
FoamFile { version 2.0; format ascii; class volSymmTensorField; object R; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform (0.00666667 0 0 0.00666667 0 0.00666667);
boundaryField { inlet { type fixedValue; value uniform (0.00666667 0 0 0.00666667 0 0.00666667); } outlet { type zeroGradient; }
    walls { type kqRWallFunction; value uniform (0 0 0 0 0 0); } }
EOF
cat > "$c/0/nut" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;
boundaryField { inlet { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; } walls { type nutkWallFunction; value uniform 0; } }
EOF
cat > "$c/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nu*dev2(T(grad(U))))) Gauss linear;
             div(phi,R) bounded Gauss upwind; div(R) Gauss linear; div(phi,epsilon) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
sed -i 's/"(U|k|epsilon)"/"(U|R|epsilon)"/' "$c/system/fvSolution"
cat > "$c/constant/fvOptions" <<EOF
$H
RSrc { type symmTensorSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode specific;
       injectionRateSuSp { R ((0.002 0.0005 0 0.001 0 0.0015) -0.5); } }
RFix { type symmTensorFixedValueConstraint; selectionMode cellSet; cellSet diskSet;
       fieldValues { R (0.01 0.001 0 0.008 0 0.009); } }
EOF
cases+=("reynoldsStress|4|constant/fvOptions|s/(0.002 0.0005 0 0.001 0 0.0015)/(0.002002 0.0005 0 0.001 0 0.0015)/|U p phi R epsilon nut k")

# Maxwell (pimpleFoam, planarContraction tutorial): a symmTensorSemiImplicitSource
# on sigma everywhere and a symmTensorFixedValueConstraint at two points.
c="$WORK/maxwellSigma"
rm -rf "$c" && cp -r "$TUT/incompressible/pimpleFoam/laminar/planarContraction" "$c" && chmod -R u+w "$c"
[ -f "$c/system/controlDict.template" ] && sed "s|END_TIME|0.01|" "$c/system/controlDict.template" > "$c/system/controlDict"
[ -f "$c/constant/turbulenceProperties.template" ] &&
    sed "s|LAMINAR_MODEL|Maxwell|" "$c/constant/turbulenceProperties.template" > "$c/constant/turbulenceProperties"
sed -i '/^functions/,/^}/d' "$c/system/controlDict"
fd -entry solvers -set '{ p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } pFinal { $p; } "(U|sigma)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; } "(U|sigma)Final" { $U; } }' "$c/system/fvSolution"
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
for e in "endTime 0.01" "writeInterval 0.01" "writePrecision 12" "runTimeModifiable false"; do
    fd -entry "${e%% *}" -set "${e#* }" "$c/system/controlDict"
done
cat > "$c/constant/fvOptions" <<EOF
$H
sigmaSrc { type symmTensorSemiImplicitSource; selectionMode all; volumeMode specific;
       injectionRateSuSp { sigma ((0.5 0.2 0 -0.1 0 0.3) -2); } }
sigmaFix { type symmTensorFixedValueConstraint; selectionMode points; points ((0.01 0.002 0) (0.02 0.004 0));
       fieldValues { sigma (0.1 0.01 0 0.05 0 0.02); } }
EOF
cases+=("maxwellSigma|0.01|constant/fvOptions|s/(0.5 0.2 0 -0.1 0 0.3)/(0.5005 0.2 0 -0.1 0 0.3)/|U p phi sigma")

# --- porosity and actuation disk ---------------------------------------------------
c="$WORK/porosityDisk"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" "$boxZone" "$zoneFromSet" "$diskSet"
cat > "$c/constant/fvOptions" <<EOF
$H
porosity1
{
    type explicitPorositySource; active yes;
    explicitPorositySourceCoeffs
    {
        selectionMode cellZone; cellZone zone;
        type DarcyForchheimer;
        DarcyForchheimerCoeffs
        {
            d d [0 -2 0 0 0 0 0] (5e3 -1000 -1000);
            f f [0 -1 0 0 0 0 0] (2 1 0);
            coordinateSystem { type cartesian; origin (0 0 0);
                               coordinateRotation { type axesRotation; e1 (0.8 0.6 0); e2 (0 0 1); } }
        }
    }
}
disk1 { type actuationDiskSource; fields (U); selectionMode cellSet; cellSet diskSet; diskDir (1 0.2 0);
        Cp 0.386; Ct 0.58; diskArea 0.05; upstreamPoint (0.55 0.11 0.12); }
EOF
cases+=("porosityDisk|5|constant/fvOptions|s/(5e3 -1000 -1000)/(5.005e3 -1000 -1000)/|U p phi")

# --- meanVelocityForce (pimpleFoam) ---------------------------------------------------
c="$WORK/meanVelocity"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" "$boxZone" "$zoneFromSet"
cat > "$c/system/controlDict" <<EOF
$H
application pimpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 0.05; deltaT 0.01;
writeControl timeStep; writeInterval 5; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
sed -i 's/default steadyState/default Euler/; s/bounded Gauss linearUpwind/Gauss linearUpwind/' "$c/system/fvSchemes"
cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
cat > "$c/constant/fvOptions" <<EOF
$H
momentumSource { type meanVelocityForce; active yes;
    meanVelocityForceCoeffs { selectionMode cellZone; cellZone zone; fields (U); Ubar (1.1 0.05 0); relaxation 0.8; } }
EOF
cases+=("meanVelocity|0.05|constant/fvOptions|s/Ubar (1.1 0.05 0)/Ubar (1.1011 0.05 0)/|U p phi")

# patchMeanVelocityForce: the same with the mean velocity over the outlet.
c2="$WORK/patchMeanVelocity"
rm -rf "$c2" && cp -r "$c" "$c2"
cat > "$c2/constant/fvOptions" <<EOF
$H
momentumSource { type patchMeanVelocityForce;
    patchMeanVelocityForceCoeffs { selectionMode all; fields (U); Ubar (1.1 0 0); patch outlet; relaxation 0.8; } }
EOF
cases+=("patchMeanVelocity|0.05|constant/fvOptions|s/Ubar (1.1 0 0)/Ubar (1.1011 0 0)/|U p phi")

# --- buoyancyForce and radialActuationDiskSource ---------------------------------------
c="$WORK/buoyancy"
channel "$c" 24 8 8 1 0.25 0.25
printf '%s\ndimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0.5);\n' \
    "${H/class dictionary; object dict/class uniformDimensionedVectorField; object g}" > "$c/constant/g"
printf '%s\nbuoy { type buoyancyForce; fields (U); }\n' "$H" > "$c/constant/fvOptions"
cases+=("buoyancy|5|constant/g|s/-9.81/-9.82/|U p phi")

c="$WORK/radialDisk"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" "$diskSet"
cat > "$c/constant/fvOptions" <<EOF
$H
disk { type radialActuationDiskSource; selectionMode cellSet; cellSet diskSet; fields (U);
    diskDir (1 0.1 0); Cp 0.386; Ct 0.58; diskArea 0.05; upstreamPoint (0.4 0.1 0.1); coeffs (0.1 40 300); }
EOF
cases+=("radialDisk|5|constant/fvOptions|s/coeffs (0.1 40 300)/coeffs (0.1 40 300.3)/|U p phi")

# --- acousticDampingSource (URef loaded by a readFields function object) ------------------
c="$WORK/acousticDamping"
channel "$c" 24 8 8 1 0.25 0.25
topo "$c" '{ name dampSet; type cellSet; action new; source boxToCell; sourceInfo { box (0.25 0 0) (1 0.25 0.25); } }' \
    '{ name dampZone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set dampSet; } }'
sed 's/object U;/object URef;/; s/internalField uniform (1 0 0)/internalField uniform (0.7 0.2 0.1)/' \
    "$c/0/U" > "$c/0/URef"
cat >> "$c/system/controlDict" <<'EOF'
functions { readURef { type readFields; libs ("libfieldFunctionObjects.so"); fields (URef); } }
EOF
cat > "$c/constant/fvOptions" <<EOF
$H
damping { type acousticDampingSource; selectionMode cellZone; cellZone dampZone;
    frequency 2; w 15; URef URef; origin (0.2 0.1 0.1); radius1 0.2; radius2 0.6; }
EOF
cases+=("acousticDamping|5|constant/fvOptions|s/radius2 0.6/radius2 0.6006/|U p phi")

# --- tabulatedAccelerationSource (linear acceleration, rotation, angular acceleration) ---
c="$WORK/tabulatedAcceleration"
channel "$c" 24 8 8 1 0.25 0.25
cat > "$c/constant/acceleration.dat" <<'EOF'
// time ((acceleration) (angular velocity) (angular acceleration))
(
    (0  ((0.5 0.2 0) (0 0 0.3) (0 0 0.1)))
    (2  ((0.9 0 0.1) (0.05 0 0.4) (0 0.02 0.15)))
    (10 ((1.5 -0.2 0.1) (0.1 0 0.6) (0 0.05 0.2)))
)
EOF
cat > "$c/constant/fvOptions" <<EOF
$H
acceleration { type tabulatedAccelerationSource; selectionMode all; fields (U);
    timeDataFileName "\$FOAM_CASE/constant/acceleration.dat"; }
EOF
cases+=("tabulatedAcceleration|5|constant/acceleration.dat|s/(0.05 0 0.4)/(0.05 0 0.4004)/|U p phi")

# --- rotor disk ----------------------------------------------------------------------
rotorBox() {  # dir
    local d=$1
    channel "$d" 16 16 16 1 1 1
    # Flow along +y through a 1 m cube centred on the y axis.
    cat > "$d/system/blockMeshDict" <<EOF
$H
vertices ( (-0.5 0 -0.5) (0.5 0 -0.5) (0.5 1 -0.5) (-0.5 1 -0.5) (-0.5 0 0.5) (0.5 0 0.5) (0.5 1 0.5) (-0.5 1 0.5) );
blocks ( hex (0 1 2 3 4 5 6 7) (16 16 16) simpleGrading (1 1 1) );
boundary (
 inlet { type patch; faces ((0 1 5 4)); }
 outlet { type patch; faces ((3 7 6 2)); }
 walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 3 2 1) (4 5 6 7)); }
);
EOF
    sed -i 's/(1 0 0)/(0 1 0)/g' "$d/0/U"
    topo "$d" '{ name rotorSet; type cellSet; action new; source cylinderToCell; sourceInfo { p1 (0 0.44 0); p2 (0 0.56 0); radius 0.3; } }' \
        '{ name rotatingZone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set rotorSet; } }'
}
rotorOptions() {  # geometry-and-inflow lines
    cat <<EOF
$H
disk
{
    type rotorDisk; selectionMode cellZone; cellZone rotatingZone; fields (U);
    nBlades 3; tipEffect 0.95; rpm 100; trimModel fixedTrim; rhoRef 1000; rhoInf 1;
    refDirection (0 0 1);
$1
    fixedTrimCoeffs { theta0 0; theta1c 0; theta1s 2; }
    flapCoeffs { beta0 3; beta1c 1; beta2s 0; }
    blade { data ( (profile1 (0.1 -6 0.02)) (profile1 (0.25 -2 0.03)) (profile2 (0.3 -1 0.01)) ); }
    profiles
    {
        profile1 { type lookup; data ( (-90 0.21 1.45) (-18 0.21 1.45) (-12 0.092 0.95) (-6 0.04 0.5) (0 0.02 0)
                                       (6 0.04 0.5) (12 0.092 0.95) (18 0.21 1.45) (90 0.21 1.45) ); }
        profile2 { type series; CdCoeffs (0.02 0.01 0.005); ClCoeffs (0 1.2 0.1); }
    }
}
EOF
}
c="$WORK/rotorDisk"
rotorBox "$c"
rotorOptions "    geometryMode specified; origin (0 0 0); axis (0 1 0); inletFlowType local;" > "$c/constant/fvOptions"
cases+=("rotorDisk|5|constant/fvOptions|s/rpm 100/rpm 100.1/|U p phi disk:rotorForce")
c="$WORK/rotorDiskAuto"
rotorBox "$c"
rotorOptions "    geometryMode auto; pointAbove (0 0.8 0); inletFlowType surfaceNormal; inletNormalVelocity 1.5;" \
    > "$c/constant/fvOptions"
cases+=("rotorDiskAuto|5|constant/fvOptions|s/inletNormalVelocity 1.5/inletNormalVelocity 1.5015/|U p phi disk:rotorForce")

# --- MRF (mixerVessel2D) -----------------------------------------------------------
c="$WORK/mrfSimple"
rm -rf "$c" && cp -r "$TUT/incompressible/simpleFoam/mixerVessel2D" "$c" && chmod -R u+w "$c"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
for k in p U k epsilon; do
    fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
done
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry runTimeModifiable -set false "$c/system/controlDict"
fd -entry endTime -set 10 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
# limitedLinear on uniform initial k and epsilon depends on the sign of
# round-off in their gradients; upwind keeps the comparison deterministic.
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
cases+=("mrfSimple|10|constant/MRFProperties|s/104.72/104.82/|U p phi k epsilon nut")

c="$WORK/mrfPimple"
rm -rf "$c" && cp -r "$WORK/mrfSimple" "$c"
printf '%s\nsimulationType laminar;\n' "$H" > "$c/constant/turbulenceProperties"
rm -f "$c/0/k" "$c/0/epsilon" "$c/0/nut"
fd -entry application -set pimpleFoam "$c/system/controlDict"
fd -entry deltaT -set 0.0005 "$c/system/controlDict"
fd -entry endTime -set 0.0025 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
cat > "$c/system/fvSchemes" <<EOF
$H
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss limitedLinearV 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(U|UFinal)" { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-12; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
sed -i 's/omega *104.72;/omega table ((0 50) (0.01 150));/; s/nonRotatingPatches ();/nonRotatingPatches (stator);/' \
    "$c/constant/MRFProperties"
cases+=("mrfPimple|0.0025|constant/MRFProperties|s/(0.01 150)/(0.01 150.15)/|U p phi")

# MRF across a cyclicAMI rotating interface (mixerVesselAMI2D, the rotor
# zone frozen as an MRF zone, laminar). OpenFOAM's cyclicAMIPolyPatch is not
# `coupled`, so the AMI faces on the zone side are rotating-wall faces (zero
# relative flux) unless nonRotatingPatches lists them (then excluded faces).
mrfAmi() {  # dir nonRotatingPatches
    rm -rf "$1" && cp -r "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$1" && chmod -R u+w "$1"
    m4 "$1/system/blockMeshDict.m4" > "$1/system/blockMeshDict"
    rm -f "$1/constant/dynamicMeshDict"
    cat > "$1/constant/MRFProperties" <<EOF
$H
MRF1 { cellZone rotor; active yes; nonRotatingPatches ($2); origin (0 0 0); axis (0 0 1); omega 6.2832; }
EOF
    sed -i '/^ *rotor/,/}/ s/movingWallVelocity/fixedValue/' "$1/0/U"
    fd -entry application -set simpleFoam "$1/system/controlDict"
    fd -entry adjustTimeStep -set no "$1/system/controlDict"
    fd -entry deltaT -set 1 "$1/system/controlDict"
    fd -entry endTime -set 20 "$1/system/controlDict"
    fd -entry writeControl -set timeStep "$1/system/controlDict"
    fd -entry writeInterval -set 20 "$1/system/controlDict"
    fd -entry writePrecision -set 17 "$1/system/controlDict"
    fd -entry runTimeModifiable -set false "$1/system/controlDict"
    cat > "$1/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss limitedLinearV 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$1/system/fvSolution" <<EOF
$H
solvers {
 p { solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
 U { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-13; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.5; } }
EOF
}
mrfAmi "$WORK/mrfAmiSimple" ""
cases+=("mrfAmiSimple|20|constant/MRFProperties|s/omega 6.2832;/omega 6.2895;/|U p phi")
mrfAmi "$WORK/mrfAmiExcluded" "AMI1 AMI2"
cases+=("mrfAmiExcluded|20|constant/MRFProperties|s/omega 6.2832;/omega 6.2895;/|U p phi")
c="$WORK/mrfAmiPimple"
mrfAmi "$c" ""
fd -entry application -set pimpleFoam "$c/system/controlDict"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
cat > "$c/system/fvSchemes" <<EOF
$H
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss limitedLinearV 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
 "(U|UFinal)" { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
cases+=("mrfAmiPimple|0.01|constant/MRFProperties|s/omega 6.2832;/omega 6.2895;/|U p phi")

# --- compressible solvers (rhoSimpleFoam, rhoPimpleFoam) ------------------------------
# The channel as a laminar heRhoThermo case (perfect gas, sensible enthalpy,
# a heated wall); the options get their density-weighted forms.
rhoChannel() {  # dir [rhoPimpleFoam]
    channel "$1" 24 8 8 1 0.25 0.25
    toRho "$@"
}
toRho() {  # dir [rhoPimpleFoam]: an incompressible case of channel() made compressible
    local d=$1
    fd -entry application -set rhoSimpleFoam "$d/system/controlDict"
    cat > "$d/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
             div(phi,h) bounded Gauss upwind; div(phi,K) bounded Gauss upwind; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$d/system/fvSolution" <<EOF
$H
solvers {
 p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(U|h)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent no; transonic no; }
relaxationFactors { fields { p 0.3; rho 1; } equations { U 0.7; h 0.7; } }
EOF
    cat > "$d/constant/thermophysicalProperties" <<EOF
$H
thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas;
             specie specie; energy sensibleEnthalpy; }
mixture { specie { molWeight 28.9; } thermodynamics { Cp 1005; Hf 0; } transport { mu 1.8e-3; Pr 0.7; } }
EOF
    rm -f "$d/constant/transportProperties"
    sed -i 's/\[0 2 -2 0 0 0 0\]; internalField uniform 0;/[1 -1 -2 0 0 0 0]; internalField uniform 1e5;/; s/uniform 0; }/uniform 1e5; }/' "$d/0/p"
    cat > "$d/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0]; internalField uniform 300;
boundaryField { inlet { type fixedValue; value uniform 300; } outlet { type zeroGradient; } walls { type fixedValue; value uniform 350; } }
EOF
    if [ "${2:-}" = rhoPimpleFoam ]; then
        fd -entry application -set rhoPimpleFoam "$d/system/controlDict"
        fd -entry endTime -set 0.05 "$d/system/controlDict"
        fd -entry deltaT -set 0.01 "$d/system/controlDict"
        sed -i 's/default steadyState/default Euler/; s/bounded Gauss/Gauss/g' "$d/system/fvSchemes"
        cat > "$d/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(rho|rhoFinal)" { solver diagonal; }
 "(U|h)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    fi
}

# Steady: actuation disk (upstream-cell density), buoyancy, an enthalpy
# source and a power-law porosity, each weighted by rho.
c="$WORK/rhoSources"
rhoChannel "$c"
topo "$c" "$boxZone" "$zoneFromSet" "$diskSet"
printf '%s\ndimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0.5);\n' \
    'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }' > "$c/constant/g"
cat > "$c/constant/fvOptions" <<EOF
$H
disk { type actuationDiskSource; selectionMode cellSet; cellSet diskSet; fields (U); diskDir (1 0.1 0);
       Cp 0.386; Ct 0.58; diskArea 0.05; upstreamPoint (0.4 0.1 0.1); }
buoy { type buoyancyForce; fields (U); }
heat { type scalarSemiImplicitSource; selectionMode cellZone; cellZone zone; volumeMode absolute;
       injectionRateSuSp { h (50 -0.01); } }
poro { type explicitPorositySource; explicitPorositySourceCoeffs { selectionMode cellZone; cellZone zone;
       type powerLaw; powerLawCoeffs { C0 100; C1 1.5; coordinateSystem { origin (0 0 0);
       rotation { type none; } } } } }
EOF
cases+=("rhoSources|5|constant/fvOptions|s/Ct 0.58;/Ct 0.58058;/|U p T rho phi")

# Transient: frame acceleration from a table and a Darcy-Forchheimer
# porosity (laminar viscosity field and rho).
c="$WORK/rhoPimpleSources"
rhoChannel "$c" rhoPimpleFoam
topo "$c" "$boxZone" "$zoneFromSet" "$diskSet"
echo '((0 ((0.5 0.2 0) (0 0 3) (0 0 1))) (10 ((1.5 -0.2 0.1) (1 0 6) (0 0.5 2))))' > "$c/constant/acc.dat"
cat > "$c/constant/fvOptions" <<EOF
$H
acc { type tabulatedAccelerationSource; selectionMode all; fields (U);
      timeDataFileName "\$FOAM_CASE/constant/acc.dat"; }
poro { type explicitPorositySource; explicitPorositySourceCoeffs { selectionMode cellZone; cellZone zone;
       type DarcyForchheimer; d (5e4 1e5 1e5); f (10 20 20); coordinateSystem { origin (0 0 0);
       rotation { type axes; e1 (1 0 0); e2 (0 1 0); } } } }
EOF
cases+=("rhoPimpleSources|0.05|constant/fvOptions|s/d (5e4 1e5 1e5)/d (5.005e4 1e5 1e5)/|U p T rho phi")

# The solidification porosity model: drag rho D(T) with D a table of the
# temperature (clamped below, interpolated near the heated walls), steady
# and transient.
for sv in rhoSolidification rhoPimpleSolidification; do
    c="$WORK/$sv"
    if [ $sv = rhoSolidification ]; then rhoChannel "$c"; else rhoChannel "$c" rhoPimpleFoam; fi
    topo "$c" "$boxZone" "$zoneFromSet"
    cat > "$c/constant/fvOptions" <<EOF
$H
solid { type explicitPorositySource; explicitPorositySourceCoeffs { selectionMode cellZone; cellZone zone;
        type solidification; solidificationCoeffs { T T; rho rho; D table ((300.5 400) (330 0));
        coordinateSystem { origin (0 0 0); e1 (1 0 0); e2 (0 1 0); } } } }
EOF
done
cases+=("rhoSolidification|5|constant/fvOptions|s/(330 0)/(330.33 0)/|U p T rho phi")
cases+=("rhoPimpleSolidification|0.05|constant/fvOptions|s/(330 0)/(330.33 0)/|U p T rho phi")

# Rotor disk in rhoSimpleFoam (dynamic pressure with the cell density).
c="$WORK/rhoRotorDisk"
rotorBox "$c"
toRho "$c"
rotorOptions "    geometryMode specified; origin (0 0 0); axis (0 1 0); inletFlowType local;" > "$c/constant/fvOptions"
cases+=("rhoRotorDisk|5|constant/fvOptions|s/rpm 100/rpm 100.1/|U p T rho phi disk:rotorForce")

# Energy options: limitTemperature on every cell and a fixed temperature in a
# zone (fixedTemperatureConstraint, uniform mode).
c="$WORK/rhoEnergy"
rhoChannel "$c"
topo "$c" "$boxZone" "$zoneFromSet"
cat > "$c/constant/fvOptions" <<EOF
$H
lim { type limitTemperature; selectionMode all; min 305; max 330; }
fixT { type fixedTemperatureConstraint; selectionMode cellZone; cellZone zone; mode uniform; temperature constant 320; }
EOF
cases+=("rhoEnergy|5|constant/fvOptions|s/max 330;/max 330.33;/|U p T rho phi")

# buoyancyEnergy (rho U.g in the enthalpy equation) in rhoPimpleFoam, with a
# strong gravity so that the term is visible.
c="$WORK/rhoBuoyancyEnergy"
rhoChannel "$c" rhoPimpleFoam
printf '%s\ndimensions [0 1 -2 0 0 0 0]; value (-3000 500 100);\n' \
    'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }' > "$c/constant/g"
printf '%s\nbE { type buoyancyEnergy; fields (h); }\n' "$H" > "$c/constant/fvOptions"
cases+=("rhoBuoyancyEnergy|0.05|constant/g|s/-3000/-3003/|U p T rho phi")

# viscousDissipation at 30 m/s (viscous heating of about 0.04 K); the
# control switches the option off.
c="$WORK/rhoViscousDissipation"
rhoChannel "$c"
sed -i 's/(1 0 0)/(30 0 0)/g' "$c/0/U"
printf '%s\nvd { type viscousDissipation; }\n' "$H" > "$c/constant/fvOptions"
cases+=("rhoViscousDissipation|5|constant/fvOptions|s/type viscousDissipation;/type viscousDissipation; active false;/|U p T rho phi")

# effectivenessHeatExchangerSource. Steady: the face zone is the zone's
# upstream cross-section (internal faces, unflipped), a 400 K secondary flow
# heats the cells (weights from the zone's maximum T), the primary inlet T
# flux-weighted. Transient: the face zone is the inlet patch (flipped by the
# normal), a user primary inlet T and a cooling target that relaxes the
# secondary inlet T every second step (at each of the 2 outer correctors),
# the table clamped.
hxTable() {  # file
    cat > "$1" <<'EOF'
(
    (0.02 ((0.01 0.55) (0.1 0.75)))
    (0.05 ((0.01 0.6) (0.05 0.7) (0.1 0.8)))
    (0.1 ((0.01 0.65) (0.1 0.9)))
)
EOF
}
hxZone=('{ name hxSet; type cellSet; action new; source boxToCell; sourceInfo { box (0.29 0 0) (0.5 0.25 0.25); } }'
    '{ name hxZone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set hxSet; } }')
c="$WORK/rhoHeatExchanger"
rhoChannel "$c"
topo "$c" "${hxZone[@]}" \
    '{ name hxFaces; type faceSet; action new; source boxToFace; sourceInfo { box (0.28 -1 -1) (0.3 1 1); } }' \
    '{ name hxFaceZone; type faceZoneSet; action new; source setAndNormalToFaceZone; sourceInfo { faceSet hxFaces; normal (1 0 0); } }'
hxTable "$c/constant/effectivenessTable"
cat > "$c/constant/fvOptions" <<EOF
$H
hx { type effectivenessHeatExchangerSource; active yes;
    effectivenessHeatExchangerSourceCoeffs { selectionMode cellZone; cellZone hxZone;
        secondaryMassFlowRate 0.03; secondaryInletT 400; faceZone hxFaceZone;
        file "\$FOAM_CASE/constant/effectivenessTable"; outOfBounds clamp; } }
EOF
cases+=("rhoHeatExchanger|5|constant/effectivenessTable|s/(0.05 0.7)/(0.05 0.7007)/|U p T rho phi")

c="$WORK/rhoPimpleHeatExchanger"
rhoChannel "$c" rhoPimpleFoam
topo "$c" "${hxZone[@]}" \
    '{ name hxFaces; type faceSet; action new; source patchToFace; sourceInfo { name inlet; } }' \
    '{ name hxFaceZone; type faceZoneSet; action new; source setAndNormalToFaceZone; sourceInfo { faceSet hxFaces; normal (1 0 0); } }'
hxTable "$c/constant/effectivenessTable"
cat > "$c/constant/fvOptions" <<EOF
$H
hx { type effectivenessHeatExchangerSource; selectionMode cellZone; cellZone hxZone;
    secondaryMassFlowRate 0.2; secondaryInletT 280; primaryInletT 300; faceZone hxFaceZone;
    targetQdot -1500; targetQdotCalcInterval 2; targetQdotRelax 0.7;
    file "constant/effectivenessTable"; outOfBounds clamp; }
EOF
cases+=("rhoPimpleHeatExchanger|0.05|constant/fvOptions|s/targetQdot -1500;/targetQdot -1501.5;/|U p T rho phi")

# MRF in rhoSimpleFoam: rotating walls inside the zone (rho-weighted
# Coriolis term and relative mass flux).
mrfChannel() {  # dir nonRotatingPatches
    topo "$1" "$boxZone" "$zoneFromSet"
    cat > "$1/constant/MRFProperties" <<EOF
$H
MRF1 { cellZone zone; active yes; nonRotatingPatches ($2); origin (0.4 0.125 0.125); axis (1 0 0); omega 20; }
EOF
}
c="$WORK/rhoMrfSimple"
rhoChannel "$c"
mrfChannel "$c" ""
cases+=("rhoMrfSimple|5|constant/MRFProperties|s/omega 20;/omega 20.02;/|U p T rho phi")

# MRF in rhoPimpleFoam: non-rotating walls with fixedFluxPressure (the
# boundary flux relative to the frame) and the zero-filtered ddtCorr.
c="$WORK/rhoMrfPimple"
rhoChannel "$c" rhoPimpleFoam
mrfChannel "$c" "walls"
sed -i 's/walls { type zeroGradient; }/walls { type fixedFluxPressure; value uniform 1e5; }/' "$c/0/p"
cases+=("rhoMrfPimple|0.05|constant/MRFProperties|s/omega 20;/omega 20.02;/|U p T rho phi")

# The rhoPimpleFoam/RAS/mixerVessel2D tutorial: MRF rotor at 1047 rad/s,
# DarcyForchheimer stator, k-epsilon with wall functions, hePsiThermo, pMin/
# pMax. Fixed time step; upwind for h, k and epsilon because limitedLinear
# on their uniform initial fields depends on the sign of round-off.
c="$WORK/rhoMixer"
rm -rf "$c" && cp -r "$TUT/compressible/rhoPimpleFoam/RAS/mixerVessel2D" "$c" && chmod -R u+w "$c"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 "(rho|rhoFinal)" { solver diagonal; }
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
 "(U|h|k|epsilon)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; pMax 120000; pMin 80000; }
EOF
for e in "adjustTimeStep no" "endTime 2e-4" "deltaT 2e-5" "writeControl timeStep" "writeInterval 10" \
    "writePrecision 12" "runTimeModifiable false"; do
    fd -entry "${e%% *}" -set "${e#* }" "$c/system/controlDict"
done
for k in h k epsilon; do fd -entry "divSchemes/div(phi,$k)" -set "Gauss upwind" "$c/system/fvSchemes"; done
cases+=("rhoMixer|0.0002|constant/MRFProperties|s/1047.2/1048.2/|U p T rho phi k epsilon nut alphat")

# --- directionalPressureGradientExplicitSource -------------------------------------
# Face zone: the cross-section at x = 0.5 (normal +x, so the zone cells are
# the neighbours); the source turns the flow towards flowDir and adds a
# pressure drop (pimpleFoam: Darcy-Forchheimer with nu; rhoPimpleFoam: a
# table of the volumetric flow rate through the face zone).
dirZone=('{ name f1; type faceSet; action new; source boxToFace; sourceInfo { box (0.49 -1 -1) (0.51 1 1); } }'
    '{ name f1Zone; type faceZoneSet; action new; source setAndNormalToFaceZone; sourceInfo { faceSet f1; normal (1 0 0); } }'
    '{ name c1; type cellSet; action new; source faceToCell; sourceInfo { set f1; option neighbour; } }'
    '{ name c1Zone; type cellZoneSet; action new; source setToCellZone; sourceInfo { set c1; } }')
c="$WORK/directionalGradient"
rm -rf "$c" && cp -r "$WORK/meanVelocity" "$c"
topo "$c" "${dirZone[@]}"
cat > "$c/constant/fvOptions" <<EOF
$H
deflect { type directionalPressureGradientExplicitSource; active true;
    directionalPressureGradientExplicitSourceCoeffs { selectionMode cellZone; cellZone c1Zone; fields (U);
        flowDir (1 0.6 0.2); relaxationFactor 0.3; faceZone f1Zone; model DarcyForchheimer;
        D 5e4; I 2; length 0.05; } }
EOF
cases+=("directionalGradient|0.05|constant/fvOptions|s/D 5e4;/D 5.005e4;/|U p phi")

c="$WORK/rhoDirectionalGradient"
rhoChannel "$c" rhoPimpleFoam
topo "$c" "${dirZone[@]}"
echo '( (0 0) (0.03 20) (0.1 80) )' > "$c/constant/flowRateTable"
cat > "$c/constant/fvOptions" <<EOF
$H
deflect { type directionalPressureGradientExplicitSource; active true;
    directionalPressureGradientExplicitSourceCoeffs { selectionMode cellZone; cellZone c1Zone; fields (U);
        flowDir (1 -0.5 0); relaxationFactor 0.5; faceZone f1Zone; model volumetricFlowRateTable;
        outOfBounds clamp; file "\$FOAM_CASE/constant/flowRateTable"; } }
EOF
cases+=("rhoDirectionalGradient|0.05|constant/flowRateTable|s/(0.1 80)/(0.1 80.08)/|U p T rho phi")

# --- run and compare -----------------------------------------------------------------
fail=0
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
for entry in "${cases[@]}"; do
    IFS="|" read -r name t ctlFile ctlSed fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    app=$(foamDictionary -entry application -value "$c/system/controlDict")
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    if [ -f "$c/system/topoSetDict" ]; then
        (cd "$c" && topoSet > log.topoSet 2>&1) || { echo "$name: topoSet failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && LD_PRELOAD="$PRELOAD" $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-6 $fields || fail=1
    # Must-fail control: one option parameter changed by 0.1%.
    sed -i "$ctlSed" "${v}_control/$ctlFile"
    if cmp -s "${v}_control/$ctlFile" "$c/$ctlFile"; then echo "  control edit did not apply: $ctlSed"; fail=1; fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-6 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# meanVelocityForce state: the written pressure gradient agrees, and a run
# restarted from it continues like OpenFOAM's.
if [ -z "${VELA_CASES:-}" ] || [[ meanVelocity =~ $VELA_CASES ]]; then
    c="$WORK/meanVelocity"
    v="$WORK/meanVelocity_vela"
    echo "== meanVelocity: uniform/momentumSourceProperties and restart"
    gO=$(foamDictionary -entry gradient -value "$c/0.05/uniform/momentumSourceProperties")
    gV=$(foamDictionary -entry gradient -value "$v/0.05/uniform/momentumSourceProperties")
    python3 -c "import sys; a,b=float('$gV'),float('$gO'); sys.exit(0 if abs(a-b) <= 1e-9*abs(b) else 1)" &&
        echo "  gradient: $gV (OpenFOAM $gO)" || { echo "  gradient: $gV differs from OpenFOAM $gO"; fail=1; }
    r="$WORK/meanVelocityRestart"
    rm -rf "$r" "${r}_vela"
    mkdir -p "$r" && cp -r "$c/constant" "$c/system" "$r/" && cp -r "$c/0.05" "$r/"
    fd -entry endTime -set 0.07 "$r/system/controlDict"
    fd -entry writeInterval -set 1 "$r/system/controlDict"
    cp -r "$r" "${r}_vela"
    (cd "$r" && pimpleFoam > log.pimpleFoam 2>&1) || { echo "restart: pimpleFoam failed"; exit 1; }
    vela "${r}_vela" "${r}_vela/log.vela" || { echo "restart: vela failed"; tail "${r}_vela/log.vela"; fail=1; }
    grep -q "Initial pressure gradient" "${r}_vela/log.vela" || { echo "  restart did not read the gradient"; fail=1; }
    python3 "$COMPARE" "${r}_vela/0.07" "$r/0.07" 1e-6 U p phi || fail=1
fi

# directionalPressureGradientExplicitSource state: the written per-cell
# gradient agrees, and a run restarted from OpenFOAM's file continues alike.
if [ -z "${VELA_CASES:-}" ] || [[ directionalGradient =~ $VELA_CASES ]]; then
    c="$WORK/directionalGradient"
    v="$WORK/directionalGradient_vela"
    echo "== directionalGradient: uniform/deflectProperties and restart"
    python3 - "$v/0.05/uniform/deflectProperties" "$c/0.05/uniform/deflectProperties" <<'PY' || fail=1
import re, sys
def read(p):
    t = open(p).read()
    t = t[t.index("gradient"):]
    num = r"([-+\d.eE]+)"
    return [tuple(map(float, m)) for m in re.findall(r"\(\s*" + r"\s+".join([num] * 3) + r"\s*\)", t)]
a, b = read(sys.argv[1]), read(sys.argv[2])
ref = max(abs(x) for v in b for x in v)
d = max(abs(x - y) for u, v in zip(a, b) for x, y in zip(u, v)) if len(a) == len(b) and a else float("inf")
print(f"  gradient: {len(a)} cells, max |diff| = {d:.3e} (max |ref| = {ref:.3e})")
sys.exit(0 if d <= 1e-9 * ref else 1)
PY
    r="$WORK/directionalGradientRestart"
    rm -rf "$r" "${r}_vela"
    mkdir -p "$r" && cp -r "$c/constant" "$c/system" "$r/" && cp -r "$c/0.05" "$r/"
    fd -entry endTime -set 0.07 "$r/system/controlDict"
    fd -entry writeInterval -set 1 "$r/system/controlDict"
    cp -r "$r" "${r}_vela"
    (cd "$r" && pimpleFoam > log.pimpleFoam 2>&1) || { echo "restart: pimpleFoam failed"; exit 1; }
    vela "${r}_vela" "${r}_vela/log.vela" || { echo "restart: vela failed"; tail "${r}_vela/log.vela"; fail=1; }
    grep -q "Reading pressure gradient from file" "${r}_vela/log.vela" || { echo "  restart did not read the gradient"; fail=1; }
    python3 "$COMPARE" "${r}_vela/0.07" "$r/0.07" 1e-6 U p phi || fail=1
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all fvOptions/MRF cases passed"
