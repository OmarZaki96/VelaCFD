#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Pre-processing utilities against OpenFOAM v1912: `vela setFields` and
# OpenFOAM's setFields run on copies of the same case (mesh made by
# OpenFOAM's blockMesh) and every field setFields wrote must agree (internal
# values, which patches have a value entry, patch values; 1e-12 relative,
# tests/utilities/compare_set_fields.py).
#
#   tutorials     setFields tutorials that need nothing but blockMesh
#                 (boxToCell, sphereToCell, boxToFace; multi-phase
#                 defaults, fields in constant/, gzipped fields)
#   patchTypes    damBreak with many boundary types on alpha.water and U
#                 (calculated, mixed, inletOutlet without value,
#                 fixedFluxPressure without value, fixedValue,
#                 zeroGradient with a value, contact angle, wall function,
#                 pressureInletOutletVelocity, ...) and several entries per
#                 region, so each entry sees what the earlier ones wrote
#   sources       every supported topoSet source on a 4x4x4 cube with
#                 cell centres exactly on the source boundaries, one run
#                 per source (cellZone from blockMesh; sets and a faceZone
#                 from OpenFOAM's topoSet)
#
# Must-fail control: the damBreak tutorial with the region value changed
# from 1 to 0.999 in the VelaCFD copy must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/openfoam_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v setFields >/dev/null || { echo "OpenFOAM is not sourced (setFields not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_set_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v setFields), tutorials: $TUT, work dir: $WORK"

fail=0
selected() { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ $VELA_CASES ]]; }

# Restores the .orig fields of a copied tutorial, writes ASCII, runs blockMesh.
prepare() {  # dir
    (
        cd "$1"
        if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
        for f in 0/*.orig; do [ -f "$f" ] && cp "$f" "${f%.orig}"; done
        foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null
        blockMesh >log.blockMesh 2>&1
    )
}

# Runs both setFields on copies <name>.of / <name>.vela of <dir> and compares
# the fields OpenFOAM's log says it set. expect = pass | fail.
run_pair() {  # name dir expect [sed-expression for the VelaCFD setFieldsDict]
    local name=$1 dir=$2 expect=$3 edit=${4:-}
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    [ -z "$edit" ] || sed -i "$edit" "$WORK/$name.vela/system/setFieldsDict"
    (cd "$WORK/$name.of" && setFields >log.setFields 2>&1) || { echo "FAIL $name: OpenFOAM setFields failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" setFields >log.setFields 2>&1) || {
        echo "FAIL $name: vela setFields failed:"; tail -3 "$WORK/$name.vela/log.setFields"; fail=1; return; }
    local fields ok=1 out
    fields=$(grep -oE "values of vol[A-Za-z]+Field [^ ]+" "$WORK/$name.of/log.setFields" | awk '{print $NF}' | sort -u || true)
    [ -n "$fields" ] || { echo "FAIL $name: OpenFOAM set no field"; fail=1; return; }
    for f in $fields; do
        local where=0
        [ -e "$WORK/$name.of/0/$f" ] || [ -e "$WORK/$name.of/0/$f.gz" ] || where=constant
        out=$(python3 "$COMPARE" "$WORK/$name.vela/$where" "$WORK/$name.of/$where" "$f") || ok=0
        [ "$expect" = fail ] || echo "$out" | grep -v ': ok$' || true
    done
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name ($(echo $fields | wc -w) fields)"; else echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

# ---------------------------------------------------------------- tutorials
if selected tutorials; then
    echo "== tutorials"
    for rel in multiphase/interFoam/laminar/damBreak/damBreak \
        multiphase/interFoam/laminar/capillaryRise \
        multiphase/interFoam/laminar/testTubeMixer \
        multiphase/interFoam/RAS/waterChannel \
        multiphase/interFoam/RAS/weirOverflow \
        multiphase/interFoam/RAS/damBreakPorousBaffle \
        multiphase/interMixingFoam/laminar/damBreak \
        multiphase/multiphaseInterFoam/laminar/damBreak4phase \
        multiphase/compressibleMultiphaseInterFoam/laminar/damBreak4phase \
        multiphase/compressibleInterFoam/laminar/depthCharge2D \
        multiphase/interIsoFoam/notchedDiscInSolidBodyRotation \
        multiphase/twoLiquidMixingFoam/lockExchange \
        multiphase/twoPhaseEulerFoam/laminar/injection \
        multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumn \
        multiphase/multiphaseEulerFoam/bubbleColumn \
        multiphase/icoReactingMultiPhaseInterFoam/evaporationMultiComponent \
        heatTransfer/buoyantPimpleFoam/hotRoom \
        heatTransfer/buoyantBoussinesqPimpleFoam/hotRoom \
        incompressible/shallowWaterFoam/squareBump \
        combustion/reactingFoam/RAS/SandiaD_LTS; do
        name=tut_$(echo "$rel" | tr '/' '_')
        rm -rf "$WORK/$name"
        cp -r "$TUT/$rel" "$WORK/$name"
        prepare "$WORK/$name" || { echo "FAIL $name: blockMesh failed"; fail=1; continue; }
        run_pair "$name" "$WORK/$name" pass
    done
    run_pair damBreakControl "$WORK/tut_multiphase_interFoam_laminar_damBreak_damBreak" fail \
        's/volScalarFieldValue alpha.water 1/volScalarFieldValue alpha.water 0.999/'
fi

# ---------------------------------------------------------------- patchTypes
if selected patchTypes; then
    echo "== patchTypes"
    base=$WORK/patchTypes
    rm -rf "$base"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$base"
    prepare "$base"
    cat >"$base/0/alpha.water" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object alpha.water; }
dimensions [0 0 0 0 0 0 0];
internalField uniform 0.3;
boundaryField
{
    leftWall    { type mixed; refValue uniform 0.2; refGradient uniform 0; valueFraction uniform 0.5; value uniform 0.7; }
    rightWall   { type calculated; value uniform 0.5; }
    lowerWall   { type zeroGradient; value uniform 0.6; }
    atmosphere  { type inletOutlet; inletValue uniform 0.1; }
    defaultFaces { type empty; }
}
EOF
    cp "$base/0/alpha.water" "$base/0/alpha.b"
    sed -i 's/object alpha.water/object alpha.b/;
            s/leftWall .*/leftWall { type fixedFluxPressure; gradient uniform 3; }/;
            s/rightWall .*/rightWall { type constantAlphaContactAngle; theta0 90; limit gradient; value uniform 0.4; }/;
            s/lowerWall .*/lowerWall { type nutkWallFunction; value uniform 0.6; }/;
            s/atmosphere .*/atmosphere { type totalPressure; p0 uniform 0.9; value uniform 0.9; }/' "$base/0/alpha.b"
    cp "$base/0/alpha.water" "$base/0/alpha.c"
    sed -i 's/object alpha.water/object alpha.c/;
            s/leftWall .*/leftWall { type fixedValue; value uniform 0.25; }/;
            s/rightWall .*/rightWall { type extrapolatedCalculated; value uniform 0.4; }/;
            s/lowerWall .*/lowerWall { type fixedGradient; gradient uniform 0; value uniform 0.6; }/;
            s/atmosphere .*/atmosphere { type outletInlet; outletValue uniform 0.8; value uniform 0.1; }/' "$base/0/alpha.c"
    cat >"$base/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    leftWall    { type calculated; value uniform (0 0 0); }
    rightWall   { type movingWallVelocity; value uniform (0 0 0); }
    lowerWall   { type slip; }
    atmosphere  { type pressureInletOutletVelocity; value uniform (0 0 0); }
    defaultFaces { type empty; }
}
EOF
    cat >"$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues
(
    volScalarFieldValue alpha.water 0.1
    volScalarFieldValue alpha.b 0.15
    volScalarFieldValue alpha.c 0.2
    volVectorFieldValue U (1 2 3)
);
regions
(
    boxToCell
    {
        box (0 0 -1) (0.3 0.4 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 1
            volScalarFieldValue alpha.b 1
            volScalarFieldValue alpha.c 1
            volVectorFieldValue U (4 5 6)
            volScalarFieldValue alpha.water 0.8
        );
    }
    sphereToCell
    {
        centre (0.4 0.55 0);
        radius 0.12;
        fieldValues ( volScalarFieldValue alpha.water 0.6 volScalarFieldValue alpha.b 0.6 );
    }
    boxToFace
    {
        box (0.5 0.3 -1) (1 1 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 0.9
            volScalarFieldValue alpha.b 0.9
            volScalarFieldValue alpha.c 0.9
            volVectorFieldValue U (7 8 9)
        );
    }
    boxToCell
    {
        box (0 0 -1) (0.584 0.1 1);
        fieldValues ( volScalarFieldValue alpha.water 0.4 volScalarFieldValue alpha.c 0.4 );
    }
);
EOF
    run_pair patchTypes "$base" pass
fi

# ---------------------------------------------------------------- sources
if selected sources; then
    echo "== sources"
    base=$WORK/sourcesCube
    rm -rf "$base"
    mkdir -p "$base/system" "$base/0" "$base/constant"
    cp "$TUT/multiphase/interFoam/laminar/damBreak/damBreak/system/"{controlDict,fvSchemes,fvSolution} "$base/system/"
    cat >"$base/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) (2 0 0) (2 1 0) (2 0 1) (2 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1) hex (1 8 9 2 5 10 11 6) zoneB (2 4 4) simpleGrading (1 1 1) );
boundary
(
    left   { type patch; faces ((0 4 7 3)); }
    right  { type patch; faces ((8 9 11 10)); }
    walls  { type wall; faces ((1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7) (8 10 5 1) (2 6 11 9) (1 2 9 8) (5 10 11 6)); }
);
EOF
    cat >"$base/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0];
internalField uniform 0;
boundaryField { left { type calculated; value uniform 0; } right { type fixedValue; value uniform 0; } walls { type calculated; value uniform 0; } }
EOF
    cat >"$base/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { ".*" { type calculated; value uniform (0 0 0); } }
EOF
    cat >"$base/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c0; type cellSet; action new; source labelToCell; value (1 2 40 70); }
    { name f0; type faceSet; action new; source labelToFace; value (0 150 200 230 300); }
    { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet f0; }
);
EOF
    (cd "$base" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1) || { echo "FAIL sources: mesh"; fail=1; }
    # T = 1, 2 and 3 in three boxes (for fieldToCell), set by OpenFOAM.
    cat >"$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
regions
(
    boxToCell { box (0 0 0) (0.5 1 1); fieldValues ( volScalarFieldValue T 1 ); }
    boxToCell { box (0.5 0 0) (1 1 1); fieldValues ( volScalarFieldValue T 2 ); }
    boxToCell { box (1.2 0 0) (2 1 1); fieldValues ( volScalarFieldValue T 3 ); }
);
EOF
    (cd "$base" && setFields >log.setFieldsT 2>&1) || { echo "FAIL sources: T"; fail=1; }
    while IFS='|' read -r label src body; do
        [ -n "$label" ] || continue
        sed "s#@SOURCE@#$src#; s#@BODY@#$body#" >"$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
regions ( @SOURCE@ { @BODY@ fieldValues ( volScalarFieldValue T 5 volVectorFieldValue U (1 2 3) ); } );
EOF
        run_pair "source_$label" "$base" pass
    done <<'EOF'
box|boxToCell|box (0 0 0) (0.375 1 1);
boxes|boxToCell|boxes ((0 0 0) (0.375 1 1) (1.5 0.6 0.6) (2 1 1));
minMax|boxToCell|min (0.125 0.125 0.125); max (0.625 0.625 0.625);
sphere|sphereToCell|centre (0.125 0.125 0.125); radius 0.25;
sphereInner|sphereToCell|origin (0.125 0.125 0.125); radius 0.5; innerRadius 0.25;
cylinder|cylinderToCell|p1 (0.125 0.125 0.125); p2 (0.125 0.125 0.625); radius 0.25;
cylinderInner|cylinderToCell|p1 (0.125 0.125 0); p2 (0.125 0.125 1); radius 0.5; innerRadius 0.25;
rotatedBox|rotatedBoxToCell|origin (0 0 0); i (0.375 0 0); j (0 1 0); k (0 0 1);
rotatedBox45|rotatedBoxToCell|origin (0.5 0 0); i (0.5 0.5 0); j (-0.5 0.5 0); k (0 0 1);
labels|labelToCell|value (0 5 63 90);
cellSet|cellToCell|set c0;
cellZone|zoneToCell|zone zoneB;
nearest|nearestToCell|points ((0.1 0.1 0.1) (1.9 0.9 0.9));
neighbours|nbrToCell|neighbours 4;
field|fieldToCell|field T; min 1; max 2;
faceToCellOwner|faceToCell|set f0; option owner;
faceToCellAny|faceToCell|set f0; option any;
boxFace|boxToFace|box (0 0 0) (0.25 0.25 0.25);
patch|patchToFace|patch left;
patchGroup|patchToFace|patch wall;
patchRegex|patchToFace|patch "(left|ri.*)";
faceLabels|labelToFace|value (0 150 200 230 340);
faceSet|faceToFace|set f0;
faceZone|zoneToFace|zone fz;
normal|normalToFace|normal (1 0 0); cos 0.01;
cellToFaceAll|cellToFace|set c0; option all;
EOF
fi

if [ $fail = 0 ]; then echo "== all utility checks passed"; else echo "== utility checks FAILED"; fi
exit $fail
