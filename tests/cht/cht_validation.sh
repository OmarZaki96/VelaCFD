#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the multi-region solvers: VelaCFD (the `vela` command,
# as chtMultiRegionSimpleFoam and chtMultiRegionFoam) against a real
# OpenFOAM installation, on a multi-region case built the way the
# multiRegionHeater tutorial is (blockMesh, topoSet cell zones,
# splitMeshRegions -cellZones): three solid regions (heSolidThermo,
# constIso, different conductivities) side by side, coupled by mappedWall
# patches with compressible::turbulentTemperatureCoupledBaffleMixed, a hot
# wall under the heater and fixed temperatures at the two ends:
#   - steadySolids: chtMultiRegionSimpleFoam, 30 iterations, h relaxed 0.7;
#   - transientSolids: chtMultiRegionFoam, fixed time step;
#   - adaptiveSolids: chtMultiRegionFoam with adjustTimeStep and maxDi
#     (the time steps are compared too), lighter solids so heat spreads;
#   - anisotropicSolids, anisotropicTransient: rightSolid with transport
#     constAnIso (kappa along axes turned 30 degrees about z); the
#     transient one adaptive, its time step set by that solid;
#   - heatSourceSolids, heatSourceTransient: fvOptions in the regions, a
#     semi-implicit heat source in the heater (system/heater/fvOptions),
#     limitTemperature and a fixedTemperatureConstraint at a point in
#     rightSolid (constant/rightSolid/fvOptions); the transient case with
#     two outer correctors, the first relaxed;
#   - jouleHeating, jouleHeatingSigmaT, jouleHeatingTransient: the
#     jouleHeatingSolid tutorial (jouleHeatingSource; electrical
#     conductivity from a field file, or a table of T), shortened;
#   - fluidRoom, fluidRoomOuter: the buoyantPimpleFoam hotRoom tutorial
#     (coarsened, kEpsilon, closed volume) as the single fluid region of a
#     chtMultiRegionFoam case; the second with two outer correctors and
#     relaxation;
#   - fluidRoomRadiation: fluidRoom with P1 radiation in the air
#     (MarshakRadiation walls, emission, a fixed-temperature ceiling,
#     solverFreq 2, two outer correctors); G compared, absorptivity control;
#   - fluidRoomFvDOM: the same with fvDOM radiation (16 rays, grey
#     greyDiffusiveRadiation walls, at most 3 sweeps); G compared;
#   - fluidCavity: the buoyantSimpleFoam buoyantCavity tutorial
#     (coarsened, kOmegaSST) as the fluid region of a
#     chtMultiRegionSimpleFoam case, continued for 5 iterations from
#     OpenFOAM's iteration 20 (as the heatTransfer gate);
#   - multiRegionHeater: the chtMultiRegionFoam tutorial (two fluids, three
#     solids, contact-resistance layers, adjustable time step) to t = 0.02
#     (17 steps). The air's p_rgh solves stop at 1e-7: both codes stall
#     between 1e-8 and 1e-9 there (p_rgh ~ 1e5 Pa).
#   - multiRegionHeaterRadiation: the chtMultiRegionSimpleFoam tutorial
#     (viewFactor radiation in both airs from OpenFOAM's faceAgglomerate and
#     viewFactorsGen files, turbulentTemperatureRadCoupledMixed walls,
#     opaqueSolid solids whose emissivity the walls take) for 2
#     iterations, radiation solved on both (solverFreq 2), p_rgh to 1e-8;
#     the walls' qr is compared too; control: the heater's emissivity.
#   - multiRegionHeaterFvDOM: multiRegionHeaterRadiation with fvDOM in the
#     air regions, continued from OpenFOAM's first iteration (fvDOM reads
#     the written qr, which the solids' walls use first)
#   - reverseBurner: the chtMultiRegionFoam tutorial, lit at once: methane
#     combustion (one-step chemistry, PaSR, kEpsilon) in the gas region, a
#     steady (steadyState ddt) steel solid; control: the reaction's A;
# Fluid regions compare T, U, p_rgh and p (and the turbulence fields;
# species, Qdot and kappa when reacting).
# Linear solvers converge to 1e-12. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the conductivity of
# one region changed by 0.1% in the VelaCFD copy (in the Joule heating
# cases, the applied voltage; in the fluid cases, the air's viscosity), and
# must FAIL. A
# determinism gate runs the transient case twice with binary output and
# requires identical bytes; its control changes a conductivity by one unit
# in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/cht/cht_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cht_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v chtMultiRegionFoam >/dev/null || { echo "OpenFOAM is not sourced (chtMultiRegionFoam not found)"; exit 1; }
for b in vela velaChtMultiRegion velaChtMultiRegionSimple; do
    [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }
done
COMPARE="$HERE/../solvers/compare_fields.py"
REGIONS="heater leftSolid rightSolid"
echo "== OpenFOAM: $(command -v chtMultiRegionFoam), work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'

# Scales a numeric entry of a dictionary file (factor, or "ulp" for the next
# double above it).
scaleEntry() {  # file entry how
    python3 - "$@" <<'EOF'
import math, re, sys
path, entry, how = sys.argv[1:4]
key = entry.split("/")[-1]
text = open(path).read()
m = re.search(r"(\b" + re.escape(key) + r"\s+(?:uniform\s+|" + re.escape(key) + r"\s+\[[^]]*\]\s*)?\(?)([-+0-9.eE]+)(\s*[;\s])", text)
if not m:
    sys.exit(f"{path}: no {key} entry")
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(path, "w").write(text[: m.start(2)] + repr(new) + text[m.end(2):])
print(f"  control: {key} {old!r} -> {new!r}")
EOF
}

# The base case: one block, three cell zones split into regions.
base="$WORK/base"
rm -rf "$base" && mkdir -p "$base/system" "$base/constant" "$base/0"
cat > "$base/system/blockMeshDict" <<EOF
$H
vertices ( (0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.1) (1 0 0.1) (1 0.5 0.1) (0 0.5 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (30 10 1) simpleGrading (1 1 1) );
boundary (
 minX { type wall; faces ((0 4 7 3)); }
 maxX { type wall; faces ((1 2 6 5)); }
 bottom { type wall; faces ((0 1 5 4)); }
 top { type wall; faces ((3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
cat > "$base/system/topoSetDict" <<EOF
$H
actions (
 { name leftSolid; type cellSet; action new; source boxToCell; sourceInfo { box (-1 -1 -1) (0.3 1 1); } }
 { name leftSolid; type cellZoneSet; action new; source setToCellZone; sourceInfo { set leftSolid; } }
 { name heater; type cellSet; action new; source boxToCell; sourceInfo { box (0.3 -1 -1) (0.6 0.3 1); } }
 { name heater; type cellZoneSet; action new; source setToCellZone; sourceInfo { set heater; } }
 { name rightSolid; type cellSet; action new; source cellToCell; sourceInfo { set leftSolid; } }
 { name rightSolid; type cellSet; action add; source cellToCell; sourceInfo { set heater; } }
 { name rightSolid; type cellSet; action invert; }
 { name rightSolid; type cellZoneSet; action new; source setToCellZone; sourceInfo { set rightSolid; } }
);
EOF
cat > "$base/system/controlDict" <<EOF
$H
application chtMultiRegionSimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 30; deltaT 1;
writeControl timeStep; writeInterval 30; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
cat > "$base/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
printf '%s\n' "$H" > "$base/system/fvSolution"
printf '%s\nregions ( fluid () solid (heater leftSolid rightSolid) );\n' "$H" > "$base/constant/regionProperties"
printf 'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }\n%s\n' \
    'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);' > "$base/constant/g"
cat > "$base/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0]; internalField uniform 300;
boundaryField { minX { type fixedValue; value uniform 300; } maxX { type fixedValue; value uniform 400; }
  bottom { type zeroGradient; } top { type zeroGradient; } frontAndBack { type empty; } }
EOF
cat > "$base/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;
boundaryField { ".*" { type calculated; value uniform 1e5; } frontAndBack { type empty; } }
EOF
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1) ||
    { echo "base case: mesh generation failed"; exit 1; }
for r in $REGIONS; do
    case $r in heater) k=80 ;; leftSolid) k=8 ;; rightSolid) k=20 ;; esac
    mkdir -p "$base/system/$r"
    cat > "$base/constant/$r/thermophysicalProperties" <<EOF
$H
thermoType { type heSolidThermo; mixture pureMixture; transport constIso; thermo hConst;
  equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }
mixture { specie { molWeight 50; } transport { kappa $k; } thermodynamics { Hf 0; Cp 450; }
  equationOfState { rho 8000; } }
EOF
    cat > "$base/system/$r/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default none; laplacian(alpha,h) Gauss linear corrected; }
interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
    cat > "$base/system/$r/fvSolution" <<EOF
$H
solvers { "h(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; } }
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { h 0.7; } }
EOF
    rm -f "$base/0/$r/cellToRegion"
    for p in $(foamDictionary -keywords -entry boundaryField "$base/0/$r/T" | grep _to_); do
        fd -entry "boundaryField/$p" -set "{ type compressible::turbulentTemperatureCoupledBaffleMixed; Tnbr T;
            kappaMethod solidThermo; value uniform 300; }" "$base/0/$r/T"
        fd -entry "boundaryField/$p" -set "{ type calculated; value uniform 1e5; }" "$base/0/$r/p"
    done
done
rm -f "$base/0/cellToRegion" "$base/0/T" "$base/0/p" "$base/constant/cellToRegion"
# The wall under the heater is hot.
fd -entry boundaryField/bottom -set "{ type fixedValue; value uniform 500; }" "$base/0/heater/T"

# --- cases -------------------------------------------------------------------
# Each entry: name, OpenFOAM solver, compared time, then the must-fail
# control: a file of the VelaCFD copy, its entry and the factor.
cases=()
kappaCtl="constant/rightSolid/thermophysicalProperties kappa 1.001"
voltCtl="0/solid/jouleHeatingSource:V value 1.001"
TUT=${FOAM_TUTORIALS:-/usr/share/doc/openfoam-examples/examples}
declare -A warm=() slave=() velaEnv=() offsetT=()
newCase() { rm -rf "$2" && cp -r "$1" "$2" && rm -rf "$2"/log.*; }

c="$WORK/steadySolids"
newCase "$base" "$c"
cases+=("steadySolids chtMultiRegionSimpleFoam 30 $kappaCtl")

# externalCoupled: the heater's hot wall (fixedValue) and rightSolid's
# maxX (mixed) form the patch group coupleGroup that an external program
# (tests/cht/external_slave.py) sets every 3 iterations: initial values
# first (initByExternal), then each patch value + 10 (and refGradient -50,
# valueFraction 0.5 on the mixed patch). The exchanged <field>.out files
# are compared too.
c="$WORK/externalCoupledSolids"
newCase "$base" "$c"
fd -entry boundaryField/maxX -set "{ type mixed; refValue uniform 400; refGradient uniform 0;
    valueFraction uniform 1; value uniform 400; }" "$c/0/rightSolid/T"
python3 - "$c/constant/heater/polyMesh/boundary" bottom "$c/constant/rightSolid/polyMesh/boundary" maxX <<'PYEOF'
import re, sys
for path, patch in zip(sys.argv[1::2], sys.argv[2::2]):
    t = open(path).read()
    m = re.search(r"\n\s*" + patch + r"\s*\n\s*\{[^}]*\}", t)
    if not m:
        sys.exit(f"{path}: no patch {patch}")
    block = re.sub(r"inGroups\s+[^;]*;", "inGroups        List<word> 2(wall coupleGroup);", m.group(0))
    t = t[: m.start()] + block + t[m.end():]
    open(path, "w").write(t)
PYEOF
cat >> "$c/system/controlDict" <<'CDEOF'
libs (fieldFunctionObjects);
functions
{
    externalCoupled
    {
        type            externalCoupled;
        libs            (fieldFunctionObjects);
        commsDir        "<case>/comms";
        initByExternal  true;
        calcFrequency   3;
        regions { "(heater|rightSolid)" { coupleGroup { writeFields (T); readFields (T); } } }
    }
}
CDEOF
slave[externalCoupledSolids]="T heater_rightSolid/coupleGroup 450"
cases+=("externalCoupledSolids chtMultiRegionSimpleFoam 30 $kappaCtl")

transient() {  # case endTime deltaT writeInterval
    fd -entry application -set chtMultiRegionFoam "$1/system/controlDict"
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry deltaT -set "$3" "$1/system/controlDict"
    fd -entry writeInterval -set "$4" "$1/system/controlDict"
    fd -entry ddtSchemes/default -set Euler "$1/system/fvSchemes"
    printf '%s\nPIMPLE { nOuterCorrectors 1; }\n' "$H" > "$1/system/fvSolution"
    for r in $REGIONS; do
        fd -entry ddtSchemes/default -set Euler "$1/system/$r/fvSchemes"
        fd -entry relaxationFactors -remove "$1/system/$r/fvSolution"
    done
}
c="$WORK/transientSolids"
newCase "$base" "$c"
transient "$c" 2000 50 40
cases+=("transientSolids chtMultiRegionFoam 2000 $kappaCtl")

# externalWallHeatFluxTemperature on the outer walls (coefficient mode with
# layers and radiation to the surroundings, flux and power modes) and
# thicknessLayers/kappaLayers between heater and rightSolid.
wallsAndLayers() {  # case
    fd -entry boundaryField/minX -set "{ type externalWallHeatFluxTemperature; mode coefficient; h uniform 50;
        Ta constant 280; thicknessLayers (0.01 0.02); kappaLayers (2 4); emissivity 0.8; kappaMethod solidThermo;
        value uniform 300; }" "$1/0/leftSolid/T"
    fd -entry boundaryField/top -set "{ type externalWallHeatFluxTemperature; mode coefficient; h uniform 20;
        Ta table ((0 290) (5000 330)); emissivity 0.5; kappaMethod solidThermo; value uniform 300; }" \
        "$1/0/rightSolid/T"
    fd -entry boundaryField/maxX -set "{ type externalWallHeatFluxTemperature; mode flux; q uniform -3000;
        kappaMethod solidThermo; relaxation 0.8; value uniform 400; }" "$1/0/rightSolid/T"
    fd -entry boundaryField/top -set "{ type externalWallHeatFluxTemperature; mode power; Q 2;
        kappaMethod solidThermo; value uniform 300; }" "$1/0/heater/T"
    for p in heater/heater_to_rightSolid rightSolid/rightSolid_to_heater; do
        fd -entry "boundaryField/${p#*/}/thicknessLayers" -set "(0.001)" "$1/0/${p%/*}/T"
        fd -entry "boundaryField/${p#*/}/kappaLayers" -set "(0.5)" "$1/0/${p%/*}/T"
    done
}
c="$WORK/wallSolids"
newCase "$base" "$c"
wallsAndLayers "$c"
cases+=("wallSolids chtMultiRegionSimpleFoam 30 $kappaCtl")
# Transient, with turbulentTemperatureRadCoupledMixed thermalInertia on
# every coupled wall.
c="$WORK/wallSolidsInertia"
newCase "$base" "$c"
transient "$c" 2000 50 40
wallsAndLayers "$c"
for r in $REGIONS; do
    for p in $(foamDictionary -keywords -entry boundaryField "$c/0/$r/T" | grep _to_); do
        fd -entry "boundaryField/$p/type" -set compressible::turbulentTemperatureRadCoupledMixed "$c/0/$r/T"
        fd -entry "boundaryField/$p/thermalInertia" -set true "$c/0/$r/T"
        fd -entry "boundaryField/$p/qr" -set none "$c/0/$r/T"
        fd -entry "boundaryField/$p/qrNbr" -set none "$c/0/$r/T"
    done
done
cases+=("wallSolidsInertia chtMultiRegionFoam 2000 $kappaCtl")

# lumpedMassWallTemperature: a lumped mass on rightSolid's top whose
# temperature (400 K at the start, far from the solid's) changes once per
# step by the heat it exchanges; the first update is in the first step.
c="$WORK/lumpedSolids"
newCase "$WORK/transientSolids" "$c"
fd -entry endTime -set 200 "$c/system/controlDict"
fd -entry writeInterval -set 2 "$c/system/controlDict"
fd -entry boundaryField/top -set "{ type lumpedMassWallTemperature; kappaMethod solidThermo; Cp 450; mass 20;
    value uniform 400; }" "$c/0/rightSolid/T"
cases+=("lumpedSolids chtMultiRegionFoam 200 0/rightSolid/T mass 1.001")

# The same coupling in time (every 3rd of 20 steps).
c="$WORK/externalCoupledTransient"
rm -rf "$c" && cp -r "$WORK/externalCoupledSolids" "$c"
transient "$c" 1000 50 20
slave[externalCoupledTransient]="T heater_rightSolid/coupleGroup 450"
cases+=("externalCoupledTransient chtMultiRegionFoam 1000 $kappaCtl")
# The external program asks for writeNow in its 3rd answer (after step 7
# of 40): v1912 runs one more step, writes it and stops (t = 400).
c="$WORK/externalCoupledWriteNow"
rm -rf "$c" && cp -r "$WORK/externalCoupledSolids" "$c"
transient "$c" 2000 50 40
slave[externalCoupledWriteNow]="T heater_rightSolid/coupleGroup 450 3:writeNow"
cases+=("externalCoupledWriteNow chtMultiRegionFoam 400 $kappaCtl")

c="$WORK/adaptiveSolids"
newCase "$base" "$c"
transient "$c" 40 1 20
for r in $REGIONS; do fd -entry mixture/equationOfState/rho -set 100 "$c/constant/$r/thermophysicalProperties"; done
fd -entry adjustTimeStep -add yes "$c/system/controlDict"
fd -entry maxCo -add 0.5 "$c/system/controlDict"
fd -entry maxDi -add 2 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("adaptiveSolids chtMultiRegionFoam 40 $kappaCtl")

# Anisotropic conductivity (transport constAnIso) in rightSolid, in axes
# turned 30 degrees about z; the control scales its first component.
anisotropic() {  # case kappa rotation-dictionary
    local f="$1/constant/rightSolid/thermophysicalProperties"
    sed -i -E "s/transport +constIso/transport constAnIso/; s/kappa +20;/kappa ($2);/" "$f"
    echo "coordinateSystem { type cartesian; origin (0 0 0); $3 }" >> "$f"
    grep -q "kappa ($2);" "$f" || { echo "$1: kappa not replaced"; exit 1; }
}
c="$WORK/anisotropicSolids"
newCase "$base" "$c"
anisotropic "$c" "20 5 1" "coordinateRotation { type axesRotation; e1 (0.8660254037844387 0.5 0); e3 (0 0 1); }"
cases+=("anisotropicSolids chtMultiRegionSimpleFoam 30 $kappaCtl")
# Transient, with the anisotropic solid setting the time step (maxDi).
c="$WORK/anisotropicTransient"
newCase "$WORK/adaptiveSolids" "$c"
anisotropic "$c" "200 50 10" "rotation { type axes; e1 (0.8660254037844387 0.5 0); e3 (0 0 1); }"
cases+=("anisotropicTransient chtMultiRegionFoam 40 $kappaCtl")

# Heat sources and temperature constraints in the regions.
heatSources() {
    cat > "$1/system/heater/fvOptions" <<EOF
$H
heat { type scalarSemiImplicitSource; selectionMode all; volumeMode absolute; injectionRateSuSp { h (400 -0.5); } }
EOF
    cat > "$1/constant/rightSolid/fvOptions" <<EOF
$H
lim { type limitTemperature; selectionMode all; min 300; max 395; }
fixT { type fixedTemperatureConstraint; selectionMode points; points ((0.81 0.26 0.05)); mode uniform;
       temperature constant 330; }
EOF
}
c="$WORK/heatSourceSolids"
newCase "$base" "$c"
heatSources "$c"
cases+=("heatSourceSolids chtMultiRegionSimpleFoam 30 $kappaCtl")
c="$WORK/heatSourceTransient"
newCase "$base" "$c"
transient "$c" 2000 50 40
heatSources "$c"
# Two outer correctors, the first relaxed (hFinal is not).
printf '%s\nPIMPLE { nOuterCorrectors 2; }\n' "$H" > "$c/system/fvSolution"
for r in $REGIONS; do fd -entry relaxationFactors -add "{ equations { h 0.8; } }" "$c/system/$r/fvSolution"; done
cases+=("heatSourceTransient chtMultiRegionFoam 2000 $kappaCtl")

# The jouleHeatingSolid tutorial, 20 iterations with converged linear
# solves (with the tutorial's relTol 0.1 the result depends on the
# preconditioner's ordering).
joule() {  # case [keep-functions]
    rm -rf "$1" && cp -r "$TUT/heatTransfer/chtMultiRegionSimpleFoam/jouleHeatingSolid" "$1"
    rm -rf "$1/0" && cp -r "$1/0.orig" "$1/0"
    (cd "$1" && blockMesh -region solid > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    # The tutorial's sets function object of the solid region (a case
    # without fluid regions) is kept in the first case.
    [ -n "${2:-}" ] || fd -entry functions -remove "$1/system/controlDict"
    fd -entry endTime -set 20 "$1/system/controlDict"
    fd -entry writeInterval -set 20 "$1/system/controlDict"
    fd -entry writePrecision -set 12 "$1/system/controlDict"
    fd -entry purgeWrite -set 0 "$1/system/controlDict"
    for f in h jouleHeatingSource:V; do
        fd -entry "solvers/$f" -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" \
            "$1/system/solid/fvSolution"
    done
}
c="$WORK/jouleHeating"
joule "$c" functions
cases+=("jouleHeating chtMultiRegionSimpleFoam 20 $voltCtl")
c="$WORK/jouleHeatingSigmaT"
joule "$c"
fd -entry heating/jouleHeatingSourceCoeffs/sigma -add "table ((0 127599.8469) (1000 60000))" \
    "$c/system/solid/fvOptions"
cases+=("jouleHeatingSigmaT chtMultiRegionSimpleFoam 20 $voltCtl")
c="$WORK/jouleHeatingTransient"
joule "$c"
fd -entry application -set chtMultiRegionFoam "$c/system/controlDict"
fd -entry deltaT -set 20 "$c/system/controlDict"
fd -entry endTime -set 400 "$c/system/controlDict"
fd -entry ddtSchemes/default -set Euler "$c/system/solid/fvSchemes"
fd -entry relaxationFactors -remove "$c/system/solid/fvSolution"
fd -entry PIMPLE -add "{ nNonOrthogonalCorrectors 0; }" "$c/system/solid/fvSolution"
for f in hFinal jouleHeatingSource:VFinal; do
    fd -entry "solvers/$f" -add "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" \
        "$c/system/solid/fvSolution"
done
printf '%s\nPIMPLE { nOuterCorrectors 1; }\n' "$H" > "$c/system/fvSolution"
cases+=("jouleHeatingTransient chtMultiRegionFoam 400 $voltCtl")

# Fluid regions. A single-region tutorial (blockMesh, setFields, tight
# solvers) moved into region "air" of a multi-region case.
tightSolvers() {  # fvSolution
    local k
    for k in $(foamDictionary -entry solvers -keywords "$1"); do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$1"
        fd -entry "solvers/$k/relTol" -set 0 "$1"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1"
    done
}
fluidCase() {  # tutorial dst endTime writeInterval blockMesh-cells application
    local c=$2 f
    { rm -rf "$c" && cp -r "$TUT/$1" "$c" && chmod -R u+w "$c" && rm -rf "$c"/log.*; } || { echo "$1: copy failed"; exit 1; }
    sed -i -E "s/hex \(([0-9 ]+)\) \([0-9 ]+\)/hex (\1) ($5)/" "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    if [ -f "$c/system/setFieldsDict" ]; then
        [ -f "$c/0/T.orig" ] && cp "$c/0/T.orig" "$c/0/T"
        (cd "$c" && setFields > log.setFields 2>&1) || { echo "$c: setFields failed"; exit 1; }
    fi
    rm -f "$c"/0/*.orig
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry application -set "$6" "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writePrecision -set 15 "$c/system/controlDict"
    fd -entry purgeWrite -set 0 "$c/system/controlDict"
    tightSolvers "$c/system/fvSolution"
    mkdir -p "$c/constant/air" "$c/system/air" "$c/0/air"
    for f in "$c"/constant/*; do
        case $(basename "$f") in g | hRef | air) ;; *) mv "$f" "$c/constant/air/" ;; esac
    done
    for f in "$c"/0/*; do [ "$(basename "$f")" = air ] || mv "$f" "$c/0/air/"; done
    mv "$c/system/fvSchemes" "$c/system/fvSolution" "$c/system/air/"
    printf '%s\n' "$H" > "$c/system/fvSchemes"
    printf '%s\nPIMPLE { nOuterCorrectors 1; }\n' "$H" > "$c/system/fvSolution"
    printf '%s\nregions ( fluid (air) solid () );\n' "$H" > "$c/constant/regionProperties"
}
muCtl="constant/air/thermophysicalProperties mu 1.001"
c="$WORK/fluidRoom"
fluidCase heatTransfer/buoyantPimpleFoam/hotRoom "$c" 20 10 "10 5 10" chtMultiRegionFoam
fd -entry boundaryField/ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/air/T"
cases+=("fluidRoom chtMultiRegionFoam 20 $muCtl")
# A restart of the closed room from OpenFOAM's t = 10: chtMultiRegionFoam
# keeps the file's p level (no pRefValue shift, unlike buoyantPimpleFoam).
c="$WORK/fluidRoomRestart"
newCase "$WORK/fluidRoom" "$c"
warm[fluidRoomRestart]=10
cases+=("fluidRoomRestart chtMultiRegionFoam 20 $muCtl")
# The same with lumped-mass walls (kappa of the fluid with alphat).
c="$WORK/fluidRoomLumped"
newCase "$WORK/fluidRoom" "$c"
fd -entry boundaryField/ceiling -set "{ type lumpedMassWallTemperature; kappaMethod fluidThermo; Cp 450; mass 20;
    value uniform 330; }" "$c/0/air/T"
fd -entry boundaryField/heater -set "{ type lumpedMassWallTemperature; kappaMethod fluidThermo; Cp 900; mass 0.5;
    value uniform 500; }" "$c/0/air/T"
cases+=("fluidRoomLumped chtMultiRegionFoam 20 0/air/T mass 1.001")
c="$WORK/fluidRoomOuter"
newCase "$WORK/fluidRoom" "$c"
printf '%s\nPIMPLE { nOuterCorrectors 2; }\n' "$H" > "$c/system/fvSolution"
fd -entry relaxationFactors -set \
    '{ fields { p_rgh 0.7; p_rghFinal 1; } equations { "(U|h|k|epsilon)" 0.7; ".*Final" 1; } }' \
    "$c/system/air/fvSolution"
cases+=("fluidRoomOuter chtMultiRegionFoam 20 $muCtl")
# Polynomial air (heRhoThermo with icoPolynomial, hPolynomial and
# polynomial transport: the heatExchanger tutorial's coefficients).
c="$WORK/fluidRoomPolynomial"
newCase "$WORK/fluidRoom" "$c"
cat > "$c/constant/air/thermophysicalProperties" <<EOF
$H
thermoType { type heRhoThermo; mixture pureMixture; transport polynomial; thermo hPolynomial;
    equationOfState icoPolynomial; specie specie; energy sensibleEnthalpy; }
mixture
{
    specie { molWeight 28.85; }
    equationOfState { rhoCoeffs<8> (4.0097 -0.016954 3.3057e-05 -3.0042e-08 1.0286e-11 0 0 0); }
    thermodynamics { Hf 0; Sf 0; CpCoeffs<8> (948.76 0.39171 -0.00095999 1.393e-06 -6.2029e-10 0 0 0); }
    transport
    {
        muCoeffs<8> (1.5061e-06 6.16e-08 -1.819e-11 0 0 0 0 0);
        kappaCoeffs<8> (0.0025219 8.506e-05 -1.312e-08 0 0 0 0 0);
    }
}
EOF
cases+=("fluidRoomPolynomial chtMultiRegionFoam 20 constant/air/thermophysicalProperties muCoeffs<8> 1.001")
# P1 radiation in the air (MarshakRadiation walls, emission, a ceiling at a
# fixed radiation temperature, solverFreq 2, G and GFinal solvers).
c="$WORK/fluidRoomRadiation"
newCase "$WORK/fluidRoom" "$c"
printf '%s\nPIMPLE { nOuterCorrectors 2; }\n' "$H" > "$c/system/fvSolution"
for k in G GFinal; do
    fd -entry "solvers/$k" -add "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" \
        "$c/system/air/fvSolution"
done
printf '%s\nradiation on; radiationModel P1; solverFreq 2;\nabsorptionEmissionModel constantAbsorptionEmission;
constantAbsorptionEmissionCoeffs { absorptivity absorptivity [0 -1 0 0 0 0 0] 0.5;
    emissivity emissivity [0 -1 0 0 0 0 0] 0.5; E E [1 -1 -3 0 0 0 0] 100; }
scatterModel none; sootModel none;\n' "$H" > "$c/constant/air/radiationProperties"
printf '%s\n".*" { type lookup; emissivity 0.6; absorptivity 0.6; }\n' "$H" > "$c/constant/air/boundaryRadiationProperties"
printf 'FoamFile { version 2.0; format ascii; class volScalarField; object G; }
dimensions [1 0 -3 0 0 0 0]; internalField uniform 0;
boundaryField { ".*" { type MarshakRadiation; value uniform 0; }
    ceiling { type MarshakRadiationFixedTemperature; Trad uniform 350; value uniform 0; } }\n' > "$c/0/air/G"
cases+=("fluidRoomRadiation chtMultiRegionFoam 20 constant/air/radiationProperties absorptivity 1.001")
# fvDOM radiation in the air (16 rays, grey walls, emission, at most 3
# sweeps, solverFreq 2, two outer correctors).
c="$WORK/fluidRoomFvDOM"
newCase "$WORK/fluidRoom" "$c"
printf '%s\nPIMPLE { nOuterCorrectors 2; }\n' "$H" > "$c/system/fvSolution"
fd -entry "solvers/Ii" -add "{ solver GAMG; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }" \
    "$c/system/air/fvSolution"
printf '%s\nradiation on; radiationModel fvDOM; solverFreq 2;
fvDOMCoeffs { nPhi 2; nTheta 2; tolerance 1e-3; maxIter 3; }
absorptionEmissionModel constantAbsorptionEmission;
constantAbsorptionEmissionCoeffs { absorptivity absorptivity [0 -1 0 0 0 0 0] 0.5;
    emissivity emissivity [0 -1 0 0 0 0 0] 0.5; E E [1 -1 -3 0 0 0 0] 100; }
scatterModel none; sootModel none;\n' "$H" > "$c/constant/air/radiationProperties"
printf '%s\n".*" { type lookup; emissivity 0.6; absorptivity 0.6; }\n' "$H" > "$c/constant/air/boundaryRadiationProperties"
printf 'FoamFile { version 2.0; format ascii; class volScalarField; object IDefault; }
dimensions [1 0 -3 0 0 0 0]; internalField uniform 0;
boundaryField { ".*" { type greyDiffusiveRadiation; value uniform 0; } }\n' > "$c/0/air/IDefault"
fd -entry "divSchemes/div(Ji,Ii_h)" -add "bounded Gauss linearUpwind grad(Ii_h)" "$c/system/air/fvSchemes"
cases+=("fluidRoomFvDOM chtMultiRegionFoam 20 constant/air/radiationProperties absorptivity 1.001")
c="$WORK/fluidCavity"
fluidCase heatTransfer/buoyantSimpleFoam/buoyantCavity "$c" 25 1 "10 40 4" chtMultiRegionSimpleFoam
sed -i 's/nutUWallFunction/nutkWallFunction/' "$c/0/air/nut"
cases+=("fluidCavity chtMultiRegionSimpleFoam 25 $muCtl")
warm[fluidCavity]=20

# The multiRegionHeater tutorial (Allrun.pre without RunFunctions).
c="$WORK/multiRegionHeater"
rm -rf "$c" && cp -r "$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        for r in heater leftSolid rightSolid; do rm -f 0/$r/{nut,alphat,epsilon,k,U,p_rgh}; done &&
        for r in bottomWater topAir heater leftSolid rightSolid; do
            changeDictionary -region $r > log.changeDictionary.$r 2>&1 || exit 1
        done
) || { echo "multiRegionHeater: case setup failed"; exit 1; }
foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
for r in bottomWater topAir heater leftSolid rightSolid; do tightSolvers "$c/system/$r/fvSolution"; done
for k in p_rgh p_rghFinal; do fd -entry "solvers/$k/tolerance" -set 1e-7 "$c/system/topAir/fvSolution"; done
cases+=("multiRegionHeater chtMultiRegionFoam 0.02 constant/topAir/thermophysicalProperties mu 1.001")

# The multiRegionHeaterRadiation tutorial (Allrun.pre and Allrun without
# RunFunctions).
c="$WORK/multiRegionHeaterRadiation"
rm -rf "$c" && cp -r "$TUT/heatTransfer/chtMultiRegionSimpleFoam/multiRegionHeaterRadiation" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        for r in heater leftSolid rightSolid; do rm -f 0/$r/{rho,nut,alphat,epsilon,k,U,p_rgh,qr,G,IDefault}; done &&
        for r in bottomAir topAir heater leftSolid rightSolid; do
            changeDictionary -region $r > log.changeDictionary.$r 2>&1 || exit 1
        done &&
        for r in bottomAir topAir; do
            faceAgglomerate -region $r -dict constant/viewFactorsDict > log.faceAgglomerate.$r 2>&1 &&
                viewFactorsGen -region $r > log.viewFactorsGen.$r 2>&1 || exit 1
        done
) || { echo "multiRegionHeaterRadiation: case setup failed"; exit 1; }
foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
fd -entry endTime -set 2 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
for r in bottomAir topAir heater leftSolid rightSolid; do tightSolvers "$c/system/$r/fvSolution"; done
for r in bottomAir topAir; do
    fd -entry "solvers/p_rgh/tolerance" -set 1e-8 "$c/system/$r/fvSolution"
    fd -entry solverFreq -set 2 "$c/constant/$r/radiationProperties"
done
cases+=("multiRegionHeaterRadiation chtMultiRegionSimpleFoam 2 constant/heater/radiationProperties emissivity 1.001")
# The same with fvDOM radiation in both air regions (16 rays, grey walls),
# from OpenFOAM's state after one iteration: fvDOM reads the written qr,
# which the solids' radRadCoupled walls (qrNbr) use before the air's
# radiation is solved again. The tutorial's qr files (view factor patch
# types) are left out.
c2="$WORK/multiRegionHeaterFvDOM"
rm -rf "$c2" && cp -r "$c" "$c2"
for r in bottomAir topAir; do
    rm -f "$c2/0/$r/qr"
    printf '%s\nradiation on; radiationModel fvDOM; solverFreq 1;
fvDOMCoeffs { nPhi 2; nTheta 2; tolerance 1e-3; maxIter 3; }
absorptionEmissionModel constantAbsorptionEmission;
constantAbsorptionEmissionCoeffs { absorptivity absorptivity [0 -1 0 0 0 0 0] 0.5;
    emissivity emissivity [0 -1 0 0 0 0 0] 0.5; E E [1 -1 -3 0 0 0 0] 0; }
scatterModel none; sootModel none;\n' "$H" > "$c2/constant/$r/radiationProperties"
    printf '%s\n".*" { type lookup; emissivity 0.8; absorptivity 0.8; }\n' "$H" > "$c2/constant/$r/boundaryRadiationProperties"
    fd -entry "solvers/Ii" -add "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c2/system/$r/fvSolution"
done
fd -entry endTime -set 3 "$c2/system/controlDict"
warm[multiRegionHeaterFvDOM]=1
offsetT[multiRegionHeaterFvDOM]="heater:300 leftSolid:300 rightSolid:300"
cases+=("multiRegionHeaterFvDOM chtMultiRegionSimpleFoam 3 constant/bottomAir/radiationProperties absorptivity 1.001")

# The heatExchanger tutorial on a coarser mesh (air 10^3 cells per block,
# porous 20x15x15), one iteration: polynomial air and water, MRF in the
# air, constantHeatTransfer between the overlapping regions (air cells
# that only touch the porous block take no heat). Its
# interRegionExplicitPorositySource is removed here (heatExchangerPorosity
# below keeps it); with
# tight tolerances v1912 diverges from the second iteration. The air mesh
# has curved cells, where v1912's reconstruct aliasing (see
# tests/solvers/openfoam_validation.sh) changes U: Vela emulates it.
c="$WORK/heatExchanger"
rm -rf "$c" && cp -r "$TUT/heatTransfer/chtMultiRegionSimpleFoam/heatExchanger" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
sed -i 's/(30 30 30)/(10 10 10)/' "$c/system/air/blockMeshDict"
sed -i 's/(40 30 30)/(20 15 15)/' "$c/system/porous/blockMeshDict"
(
    cd "$c" && blockMesh -region air > log.blockMesh.air 2>&1 && blockMesh -region porous > log.blockMesh.porous 2>&1 &&
        topoSet -region air -dict system/topoSetDict.1 > log.topoSet.1 2>&1 &&
        createBaffles -region air -overwrite > log.createBaffles 2>&1 &&
        topoSet -region air -dict system/topoSetDict.2 > log.topoSet.2 2>&1 &&
        rm -rf constant/air/polyMesh/sets && cp -r 0.orig 0
) || { echo "heatExchanger: case setup failed"; exit 1; }
fd -entry porosityBlockage -remove "$c/constant/air/fvOptions"
fd -entry endTime -set 1 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
for r in air porous; do tightSolvers "$c/system/$r/fvSolution"; done
velaEnv[heatExchanger]="VELA_EMULATE_V1912_ALIASING=1"
cases+=("heatExchanger chtMultiRegionSimpleFoam 1 0/porous/htcConst internalField 1.1")
# The same with the tutorial's porosityBlockage
# (interRegionExplicitPorositySource): the porous region's DarcyForchheimer
# resistance applied to the air.
c="$WORK/heatExchangerPorosity"
newCase "$WORK/heatExchanger" "$c"
cp "$TUT/heatTransfer/chtMultiRegionSimpleFoam/heatExchanger/constant/air/fvOptions" "$c/constant/air/fvOptions"
velaEnv[heatExchangerPorosity]="VELA_EMULATE_V1912_ALIASING=1"
cases+=("heatExchangerPorosity chtMultiRegionSimpleFoam 1 constant/air/fvOptions d 1.001")
# The externalSolarLoad tutorial (Allrun.pre and Allrun without
# RunFunctions): viewFactor radiation in two bands with the solar load
# (useSolarLoad: direct sunlight, specular reflections off the
# opaqueReflective solid), the sun tracked every second, thermalInertia
# walls, externalWallHeatFluxTemperature under the floor; 3 time steps.
# Then the same with the solarLoad model alone (its qr on the coupled solid
# walls). The air and floor temperatures are compared as deviations from
# 300 K, and the walls' qr, direct and reflected fluxes as well.
c="$WORK/externalSolarLoad"
rm -rf "$c" && cp -r "$TUT/heatTransfer/chtMultiRegionFoam/externalSolarLoad" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        rm -rf 0 constant/domain3 system/domain3 && cp -r 0.orig 0 &&
        for r in air solid floor; do
            changeDictionary -region $r -subDict dictionaryReplacement > log.changeDictionary.$r 2>&1 || exit 1
        done &&
        faceAgglomerate -region air -dict constant/viewFactorsDict > log.faceAgglomerate 2>&1 &&
        viewFactorsGen -region air > log.viewFactorsGen 2>&1
) || { echo "externalSolarLoad: case setup failed"; exit 1; }
fd -entry endTime -set 3 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
for r in air solid floor; do tightSolvers "$c/system/$r/fvSolution"; done
fd -entry solarLoadCoeffs/sunTrackingUpdateInterval -set 1 "$c/constant/air/radiationProperties"
offsetT[externalSolarLoad]="air:300 floor:300"
cases+=("externalSolarLoad chtMultiRegionFoam 3 constant/air/radiationProperties A 1.001")
c2="$WORK/externalSolarLoadSolar"
newCase "$c" "$c2"
fd -entry radiationModel -set solarLoad "$c2/constant/air/radiationProperties"
sed -i 's/greyDiffusiveRadiationViewFactor;/calculated;/' "$c2/0/air/qr"
offsetT[externalSolarLoadSolar]="air:300 floor:300"
cases+=("externalSolarLoadSolar chtMultiRegionFoam 3 constant/air/radiationProperties A 1.001")
# Ice melting (solidificationMeltingSource). OpenFOAM v1912 itself blows
# up in the first step of the windshieldDefrost tutorial (its 0.5 mm
# windshield of sheared cells), so this case takes the tutorial's cabin and
# ice dictionaries onto a 2-D box: warm air (heater 320 K) next to a slab of
# ice at 274 K, both fluid regions (laminar), the far wall at 276 K, 20
# steps of 0.01 s. The ice melts from the first step: liquid fraction
# (compared too), latent heat, Carman-Kozeny drag and Boussinesq buoyancy.
c="$WORK/iceMelting"
W="$TUT/heatTransfer/chtMultiRegionFoam/windshieldDefrost"
rm -rf "${c:?}" && mkdir -p "$c/system/air" "$c/system/ice" "$c/constant/air" "$c/constant/ice"
cp "$W/constant/g" "$c/constant/"
cat > "$c/constant/regionProperties" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object regionProperties; }
regions ( fluid (air ice) solid () );
EOF
cp "$W/system/fvSchemes" "$W/system/fvSolution" "$c/system/"
cat > "$c/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application chtMultiRegionFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.2; deltaT 0.01;
writeControl timeStep; writeInterval 20; purgeWrite 0; writeFormat ascii; writePrecision 15;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no; maxCo 5; maxDi 10; maxDeltaT 1;
EOF
cat > "$c/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.01;
vertices ( (0 0 0) (8 0 0) (10 0 0) (10 10 0) (8 10 0) (0 10 0)
           (0 0 1) (8 0 1) (10 0 1) (10 10 1) (8 10 1) (0 10 1) );
blocks ( hex (0 1 4 5 6 7 10 11) air (16 20 1) simpleGrading (1 1 1)
         hex (1 2 3 4 7 8 9 10) ice (8 20 1) simpleGrading (1 1 1) );
boundary (
    heater { type wall; faces ((0 6 11 5)); }
    cold { type wall; faces ((2 3 9 8)); }
    walls { type wall; faces ((0 1 7 6) (1 2 8 7) (5 11 10 4) (4 10 9 3)); }
    frontAndBack { type empty; faces ((0 5 4 1) (1 4 3 2) (6 7 10 11) (7 8 9 10)); }
);
EOF
cp "$W/constant/cabin/thermophysicalProperties" "$c/constant/air/"
cp "$W/constant/ice/thermophysicalProperties" "$c/constant/ice/"
cp "$W/system/ice/fvSchemes" "$W/system/ice/fvSolution" "$W/system/ice/fvOptions" "$c/system/ice/"
cp "$W/system/ice/fvSchemes" "$W/system/ice/fvSolution" "$c/system/air/"
for r in air ice; do
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
        > "$c/constant/$r/turbulenceProperties"
    tightSolvers "$c/system/$r/fvSolution"
done
(cd "$c" && blockMesh > log.blockMesh 2>&1 && splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1) ||
    { echo "iceMelting: case setup failed"; exit 1; }
rm -rf "${c:?}/0"
iceField() {  # region class name dimensions value patch-entries
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n    frontAndBack { type empty; }\n%s\n}\n' \
        "$2" "$3" "$4" "$5" "$6" > "$c/0/$1/$3"
}
for r in air ice; do
    mkdir -p "$c/0/$r"
    if [ $r = air ]; then T0=300 o=ice; else T0=274 o=air; fi
    iceField $r volScalarField T "[0 0 0 1 0 0 0]" $T0 "    heater { type fixedValue; value uniform 320; }
    cold { type fixedValue; value uniform 276; }
    walls { type zeroGradient; }
    ${r}_to_$o { type compressible::turbulentTemperatureCoupledBaffleMixed; value uniform $T0; Tnbr T;
        kappaMethod fluidThermo; kappa none; }"
    iceField $r volVectorField U "[0 1 -1 0 0 0 0]" "(0 0 0)" '    ".*" { type noSlip; }'
    iceField $r volScalarField p "[1 -1 -2 0 0 0 0]" 1e5 '    ".*" { type calculated; value uniform 1e5; }'
    iceField $r volScalarField p_rgh "[1 -1 -2 0 0 0 0]" 1e5 '    ".*" { type fixedFluxPressure; value uniform 1e5; }'
done
offsetT[iceMelting]="air:274 ice:274"
cases+=("iceMelting chtMultiRegionFoam 0.2 system/ice/fvOptions L 1.001")
# The reverseBurner tutorial (Allrun without decomposition): a reacting gas
# region (reactingMixture, methane one-step chemistry, EulerImplicit, PaSR,
# kEpsilon) beside a steel solid that is steady (ddt steadyState) in the
# transient run and cooled by an externalWallHeatFluxTemperature wall. To
# burn within the compared steps (to t = 5e-4, adjustable time step), the
# gas starts as lean premixed methane and the ignition source (100 times stronger)
# starts at once. Species, Qdot and PaSR's kappa are compared too.
c="$WORK/reverseBurner"
rm -rf "${c:?}" && cp -r "$TUT/heatTransfer/chtMultiRegionFoam/reverseBurner" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.*
(cd "$c" && blockMesh > log.blockMesh 2>&1 && splitMeshRegions -cellZonesOnly -overwrite > log.splitMeshRegions 2>&1 &&
    topoSet -region gas > log.topoSet 2>&1) || { echo "reverseBurner: case setup failed"; exit 1; }
fd -entry endTime -set 5e-4 "$c/system/controlDict"
fd -entry writeInterval -set 5e-4 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
fd -entry options/energySource/timeStart -set 0 "$c/constant/gas/fvOptions"
fd -entry options/energySource/injectionRateSuSp/h -set "(2e9 0)" "$c/constant/gas/fvOptions"
for f in "CH4 0.05" "O2 0.2" "N2 0.75"; do fd -entry internalField -set "uniform ${f#* }" "$c/0/gas/${f%% *}"; done
for r in gas solid; do tightSolvers "$c/system/$r/fvSolution"; done
cases+=("reverseBurner chtMultiRegionFoam 0.0005 constant/gas/reactions A 1.001")
# humidityTemperatureCoupledMixed (windshieldCondensation's coupled wall).
# OpenFOAM v1912 itself blows up on the tutorial's mesh (Courant number
# ~1000 in the first steps), so the tutorial's dictionaries go onto a 2-D
# box: a cold windshield (3 x 10 cells, 260 K, exterior convective wall)
# under a cabin (9 x 10 cells) of humid air (H2O by the tutorial's
# scalarTransport function object, region cabin) blown in from the left.
# The film thickness (H2OThickness, on the coupled wall) and H2O are
# compared too. windshieldCondensation: water condenses on the glass;
# windshieldEvaporation: a warm (290 K) wall with an initial 10 um film
# that dries in drier air (0.002).
humidityCase() {  # dir
    local c=$1 r k
    rm -rf "${c:?}" && cp -rL "$TUT/heatTransfer/chtMultiRegionFoam/windshieldCondensation" "$c" && chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh" "$c/0" "$c/system/cabin/fvOptions"
    cat > "$c/system/blockMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ( (0 0 0) (0.1 0 0) (0.1 0.01 0) (0 0.01 0) (0 0 0.01) (0.1 0 0.01) (0.1 0.01 0.01) (0 0.01 0.01)
           (0.1 0.1 0) (0 0.1 0) (0.1 0.1 0.01) (0 0.1 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) windshield (10 3 1) simpleGrading (1 1 1)
         hex (3 2 8 9 7 6 10 11) cabin (10 9 1) simpleGrading (1 1 1) );
boundary (
    inlet { type patch; faces ((3 7 11 9)); }
    outlet { type patch; faces ((2 8 10 6)); }
    walls { type wall; faces ((9 11 10 8) (0 4 7 3) (1 2 6 5)); }
    exterior { type wall; faces ((0 1 5 4)); }
    symmetry { type symmetry; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
EOF2
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1) ||
        { echo "$c: case setup failed"; exit 1; }
    mkdir -p "$c/0" && cp -r "$c"/0.orig/* "$c/0/"
    sed -i "s/symmetryPlane;/symmetry;/" "$c"/0/*/*
    fd -entry functions/fileUpdate -remove "$c/system/controlDict"
    for k in "adjustTimeStep no" "deltaT 0.01" "endTime 1" "writeControl timeStep" "writeInterval 100" \
        "writeFormat ascii" "writePrecision 17"; do
        fd -entry "${k%% *}" -set "${k#* }" "$c/system/controlDict"
    done
    # foamDictionary has expanded the controlDict's #include by now.
    rm -f "$c"/system/solverControls*
    for r in cabin windshield; do tightSolvers "$c/system/$r/fvSolution"; done
}
c="$WORK/windshieldCondensation"
humidityCase "$c"
# A thin film from the start (the condensation rate hardly depends on L:
# the glass's conduction limits it): its mass and heat capacity are in the
# wall's balance, and the control scales it.
fd -entry boundaryField/cabin_to_windshield/thickness -set "uniform 1e-07" "$c/0/cabin/T"
cases+=("windshieldCondensation chtMultiRegionFoam 1 0/cabin/T thickness 1.001")
c="$WORK/windshieldEvaporation"
humidityCase "$c"
sed -i 's/^internalField .*/internalField   uniform 290;/; s/value           uniform 260;/value           uniform 290;/' "$c/0/windshield/T"
fd -entry boundaryField/exterior/Ta -set "uniform 290" "$c/0/windshield/T"
fd -entry boundaryField/cabin_to_windshield/thickness -set "uniform 1e-05" "$c/0/cabin/T"
sed -i 's/^internalField .*/internalField   uniform 0.002;/' "$c/0/cabin/H2O"
fd -entry boundaryField/inlet/uniformValue -set "table ((0 300) (100 300))" "$c/0/cabin/T"
fd -entry boundaryField/inlet/uniformValue -set "table ((0 (0.2 0 0)) (100 (0.2 0 0)))" "$c/0/cabin/U"
cases+=("windshieldEvaporation chtMultiRegionFoam 1 0/cabin/T L 1.001")
# The solarBeamWithTrees tutorial (Allrun.pre without RunFunctions): fvDOM
# in two bands with wideBandDiffusiveRadiation walls, absorbing tree zones
# (multiBandZoneAbsorptionEmission) and the sun's beam entering through
# the open sides (useExternalBeam, tracked sun); 3 steps of 1 s with the
# radiation solved every step. The ray solver stalls near 1e-12, so the
# rays are solved to 1e-9.
c="$WORK/solarBeamWithTrees"
newCase "$TUT/heatTransfer/chtMultiRegionFoam/solarBeamWithTrees" "$c"
chmod -R u+w "$c"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        rm -rf 0 constant/domain3 system/domain3 && cp -r 0.orig 0 &&
        for r in air solid floor; do
            changeDictionary -region $r -subDict dictionaryReplacement > log.changeDictionary.$r 2>&1 || exit 1
        done &&
        topoSet -region air > log.topoSet.air 2>&1
) || { echo "solarBeamWithTrees: case setup failed"; exit 1; }
fd -entry endTime -set 3 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
fd -entry solverFreq -set 1 "$c/constant/air/radiationProperties"
for r in air solid floor; do tightSolvers "$c/system/$r/fvSolution"; done
fd -entry solvers/Ii/tolerance -set 1e-9 "$c/system/air/fvSolution"
fd -entry solvers/Ii/maxIter -set 300 "$c/system/air/fvSolution"
offsetT[solarBeamWithTrees]="air:300"
cases+=("solarBeamWithTrees chtMultiRegionFoam 3 constant/air/radiationProperties A 1.001")

# The externalCoupledHeater tutorial (Allrun.pre without RunFunctions; the
# patch geometry comes from the function object): heater minY and topAir
# minX exchange T with tests/cht/external_slave.py every 4 iterations. Its
# SIMPLE energyCoupling loops start at iteration 3 here (tutorial: 10):
# 10 energy-only passes per iteration while the first h residuals of the
# iteration stay above 1e-3, with onLoop firing externalCoupled every 4th
# pass. externalCoupledHeaterConverged: convergence h 1 (met from the start),
# so each iteration's loop stops at once and fires externalCoupled through
# onConverged (which also delays the regular exchange, as in OpenFOAM).
c="$WORK/externalCoupledHeater"
rm -rf "$c" && cp -r "$TUT/heatTransfer/chtMultiRegionSimpleFoam/externalCoupledHeater" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        for r in heater leftSolid rightSolid; do rm -f 0/$r/{nut,alphat,epsilon,k,U,p_rgh}; done &&
        for r in bottomWater topAir heater leftSolid rightSolid; do
            changeDictionary -region $r > log.changeDictionary.$r 2>&1 || exit 1
        done
) || { echo "externalCoupledHeater: case setup failed"; exit 1; }
fd -entry SIMPLE/energyCoupling/timeStart -set 3 "$c/system/fvSolution"
fd -entry SIMPLE/energyCoupling/interval -set 4 "$c/system/fvSolution"
fd -entry SIMPLE/energyCoupling/onLoop -set '( externalCoupled )' "$c/system/fvSolution"
fd -entry endTime -set 9 "$c/system/controlDict"
fd -entry writeInterval -set 9 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
for r in bottomWater topAir heater leftSolid rightSolid; do tightSolvers "$c/system/$r/fvSolution"; done
slave[externalCoupledHeater]="T heater_topAir/coupleGroup 350"
cases+=("externalCoupledHeater chtMultiRegionSimpleFoam 9 constant/topAir/thermophysicalProperties mu 1.001")
c="$WORK/externalCoupledHeaterConverged"
rm -rf "$c" && cp -r "$WORK/externalCoupledHeater" "$c"
fd -entry SIMPLE/energyCoupling/convergence/h -set 1 "$c/system/fvSolution"
slave[externalCoupledHeaterConverged]="T heater_topAir/coupleGroup 350"
cases+=("externalCoupledHeaterConverged chtMultiRegionSimpleFoam 9 constant/topAir/thermophysicalProperties mu 1.001")
# PIMPLE energyCoupling (chtMultiRegionFoam's externalCoupledHeater, 2
# outer correctors): 3 energy-only passes after the first corrector of
# each of 8 steps, externalCoupled fired on every 2nd pass.
c="$WORK/externalCoupledHeaterPimple"
rm -rf "$c" && cp -r "$TUT/heatTransfer/chtMultiRegionFoam/externalCoupledHeater" "$c" && chmod -R u+w "$c"
rm -rf "$c"/log.* "$c/0"
(
    cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
        for r in heater leftSolid rightSolid; do rm -f 0/$r/{nut,alphat,epsilon,k,U,p_rgh}; done &&
        for r in bottomWater topAir heater leftSolid rightSolid; do
            changeDictionary -region $r > log.changeDictionary.$r 2>&1 || exit 1
        done
) || { echo "externalCoupledHeaterPimple: case setup failed"; exit 1; }
fd -entry PIMPLE -set '{ nOuterCorrectors 2; energyCoupling { iterations 3; interval 2; onLoop ( externalCoupled );
    convergence { h 1e-12; } } }' "$c/system/fvSolution"
for e in "endTime 0.008" "writeInterval 0.008" "writeControl adjustableRunTime" "writePrecision 15"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
for r in bottomWater topAir heater leftSolid rightSolid; do tightSolvers "$c/system/$r/fvSolution"; done
slave[externalCoupledHeaterPimple]="T heater_topAir/coupleGroup 350"
cases+=("externalCoupledHeaterPimple chtMultiRegionFoam 0.008 constant/topAir/thermophysicalProperties mu 1.001")

# interRegion heat transfer (constantHeatTransfer) between regions that
# overlap in space. boxSolid adds a one-block solid region (blockMesh
# -region) with walls all round; frontAndBack is empty for a 2-D block.
boxSolid() {  # case region "x0 y0 z0" "x1 y1 z1" "nx ny nz" kappa rho T0 empty|wall
    local c=$1 r=$2 lo hi fbT=zeroGradient fbP="calculated; value uniform 1e5"
    read -r -a lo <<<"$3"
    read -r -a hi <<<"$4"
    [ "$9" = empty ] && fbT=empty && fbP=empty
    mkdir -p "$c/system/$r" "$c/constant/$r" "$c/0/$r"
    cat > "$c/system/$r/blockMeshDict" <<EOF
$H
vertices ( (${lo[0]} ${lo[1]} ${lo[2]}) (${hi[0]} ${lo[1]} ${lo[2]}) (${hi[0]} ${hi[1]} ${lo[2]})
  (${lo[0]} ${hi[1]} ${lo[2]}) (${lo[0]} ${lo[1]} ${hi[2]}) (${hi[0]} ${lo[1]} ${hi[2]})
  (${hi[0]} ${hi[1]} ${hi[2]}) (${lo[0]} ${hi[1]} ${hi[2]}) );
blocks ( hex (0 1 2 3 4 5 6 7) ($5) simpleGrading (1 1 1) );
boundary ( minX { type wall; faces ((0 4 7 3)); } maxX { type wall; faces ((1 2 6 5)); }
 bottom { type wall; faces ((0 1 5 4)); } top { type wall; faces ((3 7 6 2)); }
 frontAndBack { type $9; faces ((0 3 2 1) (4 5 6 7)); } );
EOF
    (cd "$c" && blockMesh -region "$r" > "log.blockMesh.$r" 2>&1) || { echo "$c: blockMesh -region $r failed"; exit 1; }
    cat > "$c/constant/$r/thermophysicalProperties" <<EOF
$H
thermoType { type heSolidThermo; mixture pureMixture; transport constIso; thermo hConst;
  equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }
mixture { specie { molWeight 50; } transport { kappa $6; } thermodynamics { Hf 0; Cp 450; }
  equationOfState { rho $7; } }
EOF
    cat > "$c/system/$r/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default none; laplacian(alpha,h) Gauss linear corrected; }
interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
    cat > "$c/system/$r/fvSolution" <<EOF
$H
solvers { "h(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; } }
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { h 0.7; } }
EOF
    cat > "$c/0/$r/T" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0]; internalField uniform $8;
boundaryField { ".*" { type zeroGradient; } frontAndBack { type $fbT; } }
EOF
    cat > "$c/0/$r/p" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;
boundaryField { ".*" { type calculated; value uniform 1e5; } frontAndBack { type $fbP; } }
EOF
}
# The constantHeatTransfer pair: region $2 is the master (htc =
# htcConst*AoV, fields of its start time), $3 the slave.
heatTransferPair() {  # case master slave htcConst AoV semiImplicit
    local c=$1 m=$2 s=$3
    cat > "$c/0/$m/htcConst" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object htcConst; }
dimensions [1 0 -3 -1 0 0 0]; internalField uniform $4;
boundaryField { ".*" { type zeroGradient; } }
EOF
    cat > "$c/0/$m/AoV" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object AoV; }
dimensions [0 -1 0 0 0 0 0]; internalField uniform $5;
boundaryField { ".*" { type zeroGradient; } }
EOF
    cat >> "$c/constant/$m/fvOptions" <<EOF
$H
${m}To$s { type constantHeatTransfer; interpolationMethod cellVolumeWeight; nbrRegion $s; master true;
  nbrModel ${s}To$m; fields (h); semiImplicit $6; }
EOF
    cat >> "$c/constant/$s/fvOptions" <<EOF
$H
${s}To$m { type constantHeatTransfer; interpolationMethod cellVolumeWeight; nbrRegion $m; master false;
  nbrModel ${m}To$s; fields (h); semiImplicit $6; }
EOF
}
irSolids() {  # case application regionOrder
    local c=$1
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
    cat > "$c/system/controlDict" <<EOF
$H
application $2; startFrom startTime; startTime 0; stopAt endTime; endTime 20; deltaT 1;
writeControl timeStep; writeInterval 20; purgeWrite 0; writeFormat ascii; writePrecision 15;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    printf '%s\n' "$H" > "$c/system/fvSolution"
    printf '%s\n' "$H" > "$c/system/fvSchemes"
    printf '%s\nregions ( fluid () solid (%s) );\n' "$H" "$3" > "$c/constant/regionProperties"
    cp "$base/constant/g" "$c/constant/g"
    boxSolid "$c" A "0 0 0" "1 1 0.1" "10 10 1" 10 8000 300 empty
    boxSolid "$c" B "0.65 0.15 0" "1.25 0.75 0.1" "7 6 1" 50 8000 500 empty
    cat > "$c/0/A/T" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0]; internalField uniform 300;
boundaryField { minX { type fixedValue; value uniform 300; } maxX { type fixedValue; value uniform 400; }
  bottom { type zeroGradient; } top { type zeroGradient; } frontAndBack { type empty; } }
EOF
}
htcCtl="0/B/htcConst internalField 1.001"
c="$WORK/interRegionSolids"
irSolids "$c" chtMultiRegionSimpleFoam "A B"
heatTransferPair "$c" B A 10 200 no
cases+=("interRegionSolids chtMultiRegionSimpleFoam 20 $htcCtl")
# Transient, semi-implicit, slave solved first; part of B lies outside A.
c="$WORK/interRegionTransient"
irSolids "$c" chtMultiRegionFoam "B A"
heatTransferPair "$c" B A 10 200 yes
fd -entry endTime -set 2000 "$c/system/controlDict"
fd -entry deltaT -set 50 "$c/system/controlDict"
fd -entry writeInterval -set 40 "$c/system/controlDict"
printf '%s\nPIMPLE { nOuterCorrectors 1; }\n' "$H" > "$c/system/fvSolution"
for r in A B; do
    fd -entry ddtSchemes/default -set Euler "$c/system/$r/fvSchemes"
    fd -entry relaxationFactors -remove "$c/system/$r/fvSolution"
done
cases+=("interRegionTransient chtMultiRegionFoam 2000 $htcCtl")
# A hot solid block (master) inside the hotRoom air (a fluid region).
c="$WORK/interRegionFluid"
newCase "$WORK/fluidRoom" "$c"
printf '%s\nregions ( fluid (air) solid (block) );\n' "$H" > "$c/constant/regionProperties"
boxSolid "$c" block "2.5 0.5 2.5" "6.5 2.5 6.5" "5 3 5" 20 100 600 wall
fd -entry ddtSchemes/default -set Euler "$c/system/block/fvSchemes"
fd -entry relaxationFactors -remove "$c/system/block/fvSolution"
heatTransferPair "$c" block air 5 2 no
cases+=("interRegionFluid chtMultiRegionFoam 20 0/block/htcConst internalField 1.001")
# variableHeatTransfer: the same block (master) with htc = AoV times the
# air's Nu kappaEff/ds, Nu = a Re^b Pr^c (Re from |U|, rho and mut of the
# turbulent air, recomputed every step).
c="$WORK/interRegionVariable"
newCase "$WORK/interRegionFluid" "$c"
rm -f "$c/0/block/htcConst"
cat > "$c/constant/block/fvOptions" <<EOF
$H
blockToair { type variableHeatTransfer; interpolationMethod cellVolumeWeight; nbrRegion air; master true;
  nbrModel airToblock; fields (h); semiImplicit no; a 0.5; b 0.6; c 0.33; ds 0.05; Pr 0.7; }
EOF
cat > "$c/constant/air/fvOptions" <<EOF
$H
airToblock { type variableHeatTransfer; interpolationMethod cellVolumeWeight; nbrRegion block; master false;
  nbrModel blockToair; fields (h); semiImplicit yes; }
EOF
cases+=("interRegionVariable chtMultiRegionFoam 20 0/block/AoV internalField 1.001")
# tabulatedHeatTransfer between two fluid regions: the hotRoom air and a
# shifted copy of it (air2) that overlaps part of it. htc = AoV times a 2-D
# table of the air's |U| and the mapped |U| of air2 (clamped outside it).
c="$WORK/interRegionTabulated"
newCase "$WORK/fluidRoom" "$c"
for d in constant system 0; do cp -r "$c/$d/air" "$c/$d/air2"; done
(cd "$c" && transformPoints -region air2 -translate '(3.3 0 1.1)' > log.transformPoints 2>&1) ||
    { echo "$c: transformPoints failed"; exit 1; }
printf '%s\nregions ( fluid (air air2) solid () );\n' "$H" > "$c/constant/regionProperties"
cat > "$c/constant/htcTable" <<EOF
(
    (0    ((0 5) (0.1 9) (0.3 20)))
    (0.05 ((0 8) (0.05 12) (0.2 30)))
    (0.2  ((0.02 15) (0.3 45)))
)
EOF
cat > "$c/0/air/AoV" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; object AoV; }
dimensions [0 -1 0 0 0 0 0]; internalField uniform 2;
boundaryField { ".*" { type zeroGradient; } }
EOF
cat > "$c/constant/air/fvOptions" <<EOF
$H
airToair2 { type tabulatedHeatTransfer; interpolationMethod cellVolumeWeight; nbrRegion air2; master true;
  nbrModel air2Toair; fields (h); semiImplicit no; file "\$FOAM_CASE/constant/htcTable"; outOfBounds clamp; }
EOF
cat > "$c/constant/air2/fvOptions" <<EOF
$H
air2Toair { type tabulatedHeatTransfer; interpolationMethod cellVolumeWeight; nbrRegion air; master false;
  nbrModel airToair2; fields (h); semiImplicit no; }
EOF
cases+=("interRegionTabulated chtMultiRegionFoam 20 0/air/AoV internalField 1.001")

# --- run and compare -----------------------------------------------------------
fail=0
# Ubuntu's v1912 package aborts on any `functions` entry
# (dictionary::digest()); OpenFOAM runs with a small LD_PRELOAD shim, as in
# tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
# runCase <case-dir> <log> <command...>: with an external program for the
# case (slave[name]), the solver runs in the background while it answers.
runCase() {
    local d=$1 lg=$2 name n pid sf sdir sinit sstop
    shift 2
    name=$(basename "$d")
    name=${name%_control}
    name=${name%_vela}
    if [ -z "${slave[$name]:-}" ]; then
        (cd "$d" && "$@" > "$lg" 2>&1)
        return
    fi
    read -r sf sdir sinit sstop <<<"${slave[$name]}"
    # The group's patches in file order: nFaces:type of the field.
    n=$(python3 - "$d" "$sdir" "$sf" <<'PYEOF'
import re, sys
case, sdir, field = sys.argv[1:4]
regions, group = sdir.split("/")
out = []
for r in regions.split("_"):
    t = open(f"{case}/constant/{r}/polyMesh/boundary").read()
    fld = open(f"{case}/0/{r}/{field}").read()
    for m in re.finditer(r"\n\s*(\w+)\s*\n\s*\{([^}]*)\}", t):
        if m.group(1) == group or re.search(r"inGroups[^;]*\b" + group + r"\b", m.group(2)):
            n = re.search(r"nFaces\s+(\d+)", m.group(2)).group(1)
            ty = re.search(r"\n\s*" + m.group(1) + r"\s*\{[^}]*?type\s+(\w+)", fld).group(1)
            out.append(f"{n}:{ty}")
print(",".join(out))
PYEOF
)
    rm -rf "$d/comms"
    (cd "$d" && "$@" > "$lg" 2>&1) &
    pid=$!
    # shellcheck disable=SC2086 # the optional stop request
    VELA_SLAVE_PID=$pid python3 "$HERE/external_slave.py" "$d" "$sf" "$sdir" "$n" "$sinit" ${sstop:-} > "$d/log.slave" 2>&1 ||
        { pkill -TERM -P "$pid" 2>/dev/null; kill "$pid" 2>/dev/null; wait "$pid" || true; echo "$name: external program failed"; tail "$d/log.slave"; return 1; }
    wait "$pid"
}
vela() {
    local n
    n=$(basename "$(dirname "$2")")
    n=${n%_control}
    n=${n%_vela}
    # shellcheck disable=SC2086 # velaEnv holds NAME=value words
    runCase "$(dirname "$2")" "$2" env ${velaEnv[$n]:-} "$BUILD/vela" -strict -case "$1"
}
compareRegions() {  # vela-time-dir openfoam-time-dir [region:T-offset ...]
    local ok=0 r f o q
    for r in $(cd "$2" && ls -d -- */ | tr -d / | grep -v '^uniform$'); do
        f=T
        for o in ${3:-}; do [ "${o%%:*}" = "$r" ] && f="T@${o#*:}"; done
        [ -f "$2/$r/jouleHeatingSource:V" ] && f="T jouleHeatingSource:V"
        # solidificationMeltingSource: the liquid fraction.
        for x in "$2/$r"/*:alpha1; do [ -f "$x" ] && f="$f $(basename "$x")"; done
        # Fluid regions of chtMultiRegionFoam: Qdot. Reacting ones (a
        # Ydefault file): the species (named in capitals and digits) and
        # the combustion model's kappa.
        [ -f "$2/$r/Qdot" ] && f="$f Qdot"
        # Humid air (scalarTransport of H2O).
        [ -f "$2/$r/H2O" ] && f="$f H2O"
        if [ -f "$2/../0/$r/Ydefault" ]; then
            for x in "$2/$r"/*; do
                q=$(basename "$x")
                case $q in T | U | G) ;; *:kappa) f="$f $q" ;; *) [[ $q =~ ^[A-Z][A-Z0-9]*$ ]] && f="$f $q" ;; esac
            done
        fi
        if [ -f "$2/$r/U" ]; then
            f="$f U p_rgh p"
            for x in alphat nut k epsilon omega G; do [ -f "$2/$r/$x" ] && f="$f $x"; done
        fi
        echo "  $r:"
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$r" "$2/$r" 1e-6 $f | sed 's/^/  /' || ok=1
        # viewFactor radiation: the walls' heat flux.
        # The solar load's direct and reflected fluxes of each band.
        q=""
        [ -f "$2/../0/$r/qr" ] && q=qr
        # humidityTemperatureCoupledMixed: the film thickness on the wall.
        for x in "$2/$r"/qprimaryRad_* "$2/$r"/qreflective_* "$2/$r"/*Thickness; do [ -f "$x" ] && q="$q $(basename "$x")"; done
        if [ -n "$q" ]; then
            # shellcheck disable=SC2086
            python3 "$HERE/../solvers/compare_patches.py" "$1/$r" "$2/$r" 1e-6 $q | sed 's/^/  /' || ok=1
        fi
    done
    # externalCoupled: the patch values and gradients sent at each exchange.
    if [ -d "$2/../comms/archive" ]; then
        python3 - "$1/../comms/archive" "$2/../comms/archive" <<'PYEOF' || ok=1
import os, sys
a, b = sys.argv[1], sys.argv[2]
fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
if fa != fb:
    sys.exit(f"  exchanged files differ: {fa} vs {fb}")
worst = 0.0
for f in fb:
    x = [float(v) for l in open(os.path.join(a, f)) for v in l.split()]
    y = [float(v) for l in open(os.path.join(b, f)) for v in l.split()]
    if len(x) != len(y):
        sys.exit(f"  {f}: {len(x)} values vs {len(y)}")
    scale = max(abs(v) for v in y)
    worst = max([worst] + [abs(p - q) / scale for p, q in zip(x, y)])
print(f"  exchanged files ({len(fb)}): max rel diff {worst:.2e}")
sys.exit(0 if worst < 1e-6 else 1)
PYEOF
    fi
    # Sets function objects of a region (postProcessing/<name>/<region>/<time>).
    for g in "$2"/../postProcessing/*/*/"$(basename "$2")"/*.xy; do
        [ -f "$g" ] || continue
        f=${g#"$2/../"}
        python3 - "$1/../$f" "$g" <<'PYEOF' || ok=1
import os, sys
a, b = sys.argv[1], sys.argv[2]
if not os.path.exists(a):
    sys.exit(f"  {b.split('postProcessing/')[1]}: not written")
x = [[float(v) for v in l.split()] for l in open(a)]
y = [[float(v) for v in l.split()] for l in open(b)]
if len(x) != len(y) or any(len(p) != len(q) for p, q in zip(x, y)):
    sys.exit(f"  {b}: {len(x)} rows vs {len(y)}")
worst = 0.0
for k in range(len(y[0])):
    scale = max(abs(r[k]) for r in y) or 1.0
    worst = max([worst] + [abs(p[k] - q[k]) / scale for p, q in zip(x, y)])
print(f"  {b.split('postProcessing/')[1]}: max rel diff {worst:.2e}")
sys.exit(0 if worst < 1e-6 else 1)
PYEOF
    done
    # ... and the patch geometry written for the external program.
    for g in "$2"/../comms/*/*/patchPoints "$2"/../comms/*/*/patchFaces; do
        [ -f "$g" ] || continue
        f=${g#"$2/../"}
        if cmp -s "$g" "$1/../$f"; then echo "  $f: identical"; else echo "  $f: differs"; ok=1; fi
    done
    return $ok
}
for entry in "${cases[@]}"; do
    read -r name ofSolver t ctlFile ctlKey ctlFactor <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    # Warm start: OpenFOAM runs to warm[name], and both codes continue
    # from there.
    if [ -n "${warm[$name]:-}" ]; then
        w=${warm[$name]}
        rm -rf "$c"/[1-9]*
        fd -entry endTime -set "$w" "$c/system/controlDict"
        fd -entry writeInterval -set "$w" "$c/system/controlDict"
        (cd "$c" && $ofSolver > log.warm 2>&1) || { echo "$name: $ofSolver (warm start) failed"; tail "$c/log.warm"; exit 1; }
        fd -entry startFrom -set latestTime "$c/system/controlDict"
        fd -entry endTime -set "$t" "$c/system/controlDict"
        fd -entry writeInterval -set 1 "$c/system/controlDict"
    fi
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    runCase "$c" "log.$ofSolver" env LD_PRELOAD="$PRELOAD" $ofSolver || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($ofSolver)" "$v/log.vela" || { echo "$name: vela did not run $ofSolver"; fail=1; }
    echo "== $name (vela as $ofSolver, t = $t)"
    compareRegions "$v/$t" "$c/$t" "${offsetT[$name]:-}" || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$ofSolver" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical ($(grep -c "^Time =" <<<"$a"))"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    scaleEntry "${v}_control/$ctlFile" "$ctlKey" "$ctlFactor"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if compareRegions "${v}_control/$t" "$c/$t" "${offsetT[$name]:-}" > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change of $ctlKey"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# Decomposed runs (decomposePar -allRegions; OpenFOAM and VelaCFD with
# mpirun -np N -parallel; reconstructPar -allRegions), compared with
# OpenFOAM's decomposed run, each with the case's must-fail control.
# Skipped when mpirun is missing or VelaCFD was built without MPI.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
parCases=("transientSolids 2000 2_1_1 2 $kappaCtl" "steadySolids 30 3_1_1 3 $kappaCtl"
    "heatSourceSolids 30 1_2_1 2 $kappaCtl" "anisotropicSolids 30 2_1_1 2 $kappaCtl" "fluidRoom 20 2_1_2 4 $muCtl"
    "wallSolidsInertia 2000 2_1_1 2 $kappaCtl"
    "multiRegionHeater 0.02 2_1_1 2 constant/topAir/thermophysicalProperties mu 1.001"
    "externalCoupledHeaterPimple 0.008 2_2_1 4 constant/topAir/thermophysicalProperties mu 1.001"
    "heatExchangerPorosity 1 2_1_1 2 constant/air/fvOptions d 1.001"
    "solarBeamWithTrees 3 2_1_1 2 constant/air/radiationProperties A 1.001")
# heatExchangerPorosity: constantHeatTransfer and
# interRegionExplicitPorositySource across processors. v1912's porous zone
# is each processor's list of face neighbours (a cell counted once per
# internal face on that processor), so its decomposed porosity differs
# from its serial one; VelaCFD follows the decomposed run.
# The tutorial's decomposed run (4 processors): the master gathers the
# processors' patch rows and merged patch geometry into the comms files
# (compareRegions also compares those with OpenFOAM's).
slave[externalCoupledHeaterPimple_par]="T heater_topAir/coupleGroup 350"
if ! command -v mpirun > /dev/null || ! command -v reconstructPar > /dev/null; then
    echo "== decomposed runs: SKIPPED (mpirun or reconstructPar not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== decomposed runs: SKIPPED (VelaCFD built without MPI)"
else
    for entry in "${parCases[@]}"; do
        read -r name t split n ctlFile ctlKey ctlFactor <<<"$entry"
        if [ -n "${VELA_CASES:-}" ] && ! [[ parallel_$name =~ $VELA_CASES ]]; then continue; fi
        ofSolver=$(foamDictionary -entry application -value "$WORK/$name/system/controlDict")
        o="$WORK/${name}_par"
        newCase "$WORK/$name" "$o"
        rm -rf "$o"/processor* "$o"/[1-9]* "$o"/0.0[1-9]*
        cat > "$o/system/decomposeParDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $n;
method simple;
simpleCoeffs { n (${split//_/ }); delta 0.001; }
EOF
        for r in $(cd "$o/constant" && ls -d -- */ | tr -d /); do
            [ -d "$o/system/$r" ] && rm -f "$o/system/$r/decomposeParDict" && cp "$o/system/decomposeParDict" "$o/system/$r/"
        done
        (cd "$o" && decomposePar -allRegions > log.decomposePar 2>&1) || { echo "$name: decomposePar failed"; fail=1; continue; }
        for k in vela control; do
            rm -rf "${o}_$k" && cp -r "$o" "${o}_$k"
        done
        # shellcheck disable=SC2086 # MPIRUN holds its options
        (runCase "$o" "log.$ofSolver" $MPIRUN -np "$n" env LD_PRELOAD="$PRELOAD" "$ofSolver" -parallel &&
            cd "$o" && reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) ||
            { echo "$name: OpenFOAM decomposed run failed"; tail "$o/log.$ofSolver"; fail=1; continue; }
        echo "== ${name}_par ($n processors, vela -parallel as $ofSolver, t = $t)"
        scaleEntry "${o}_control/$ctlFile" "$ctlKey" "$ctlFactor"
        for k in vela control; do
            # shellcheck disable=SC2086 # MPIRUN holds its options
            # shellcheck disable=SC2086 # velaEnv holds VAR=value words
            (runCase "${o}_$k" log.vela $MPIRUN -np "$n" env ${velaEnv[$name]:-} "$BUILD/vela" -parallel -strict &&
                cd "${o}_$k" && reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) ||
                { echo "$name: vela decomposed run ($k) failed"; tail "${o}_$k/log.vela"; fail=1; continue 2; }
        done
        compareRegions "${o}_vela/$t" "$o/$t" || fail=1
        if compareRegions "${o}_control/$t" "$o/$t" > "${o}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison"; cat "${o}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    done
fi

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in a conductivity gives different bytes.
d="$WORK/transientSolids_determinism"
for k in 1 2 ulp; do
    newCase "$WORK/transientSolids" "$d$k"
    rm -rf "$d$k"/[1-9]*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
scaleEntry "${d}ulp/constant/leftSolid/thermophysicalProperties" kappa ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (transientSolids, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/2000" "${d}2/2000" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/2000" "${d}ulp/2000" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all multi-region validation gates passed"
