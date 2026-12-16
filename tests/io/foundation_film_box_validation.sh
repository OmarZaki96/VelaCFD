#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's film module next to an air region in a
# foamMultiRun case (regionSolvers { film film; panel solid; box fluid; },
# a coarse multiRegion/film/rivuletBox) against stored OpenFOAM 13 results.
# The water film runs down an aluminium panel that starts at 330 K; its
# mappedFilmSurface is coupled to the air box's mappedExtrudedWall: box U
# mappedValue (film surface velocity), film U filmSurfaceVelocity (Cs drag),
# film p mappedFilmPressure (box pressure), coupledTemperature on both sides
# of both interfaces. The box is OpenFOAM 13's buoyant transient `fluid`
# (perfect gas, laminar) with the tutorial's hydrostaticInitialisation
# (ph_rgh, also compared) and prghTotalHydrostaticPressure inlet/outlet.
# 5 fixed steps of 1e-4 s. Vela and OpenFOAM 13 agree to 4e-11 (box phi,
# relative to its largest value), the rest closer; tolerance 1e-9 (T relative to its change from 300 K).
# Must-fail control: film surface drag Cs 0.005 -> 0.0055.
#
# The meshes (box blockMesh, panel and film extruded by OpenFOAM 13's
# extrudeToRegionMesh, the box/film coupling set by foamDictionary as in the
# tutorial) are stored with the reference.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_film_box_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_film_box_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_film_box_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFilmBox"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FILM_TOL:-1e-9}
END=0.0005
FILM_NAMES="delta alpha U phi alphaRhoPhi T@300"
BOX_NAMES="U p_rgh phi T@300"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '}\n'
    } > "$f"
}

solvers() {  # tolerance-tight solver entries for the given field regexes
    for r in "$@"; do
        printf '    "%s" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }\n' "$r"
    done
}

setUp() {  # dir [film surface Cs]
    local c=$1 cs=${2:-0.005}
    rm -rf "$c"
    for d in 0/box 0/film 0/panel constant/box constant/film constant/panel system/box system/film system/panel; do
        mkdir -p "$c/$d"
    done
    # The air box: x side strip, inlet span, side strip; y down the panel;
    # z from the window (z = 0) to the film side (z = 0.02).
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices
(
    (0 0 0.02) (0.125 0 0.02) (0.625 0 0.02) (0.75 0 0.02)
    (0 1 0.02) (0.125 1 0.02) (0.625 1 0.02) (0.75 1 0.02)
    (0 0 0) (0.125 0 0) (0.625 0 0) (0.75 0 0)
    (0 1 0) (0.125 1 0) (0.625 1 0) (0.75 1 0)
);
blocks
(
    hex (0 1 9 8 4 5 13 12) (3 4 24) simpleGrading (1 1 1)
    hex (1 2 10 9 5 6 14 13) (12 4 24) simpleGrading (1 1 1)
    hex (2 3 11 10 6 7 15 14) (3 4 24) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((5 6 14 13)); }
    outlet { type patch; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10)); }
    sides { type patch; faces ((8 0 4 12) (15 7 3 11) (13 5 4 12) (15 7 6 14)); }
    film { type wall; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6)); }
    window { type wall; faces ((8 12 13 9) (9 13 14 10) (10 14 15 11)); }
);
EOF2
    } > "$c/system/box/blockMeshDict"
    { header dictionary extrudeToRegionMeshDict
      cat <<'EOF2'
region panel;
patches (film);
adaptMesh no;
regionPatchTypes (wall);
regionPatchNames (filmWall);
regionOppositePatchTypes (wall);
regionOppositePatchNames (insulatedWall);
extrudeModel { type linearNormal; nLayers 1; expansionRatio 1; thickness 0.002; }
EOF2
    } > "$c/system/extrudeToRegionMeshDict.panel"
    { header dictionary extrudeToRegionMeshDict
      cat <<'EOF2'
region film;
patches (filmWall);
adaptMesh yes;
patchTypes (mappedWall);
patchNames (wall);
regionPatchTypes (mappedFilmWall);
regionPatchNames (wall);
regionOppositePatchTypes (patch);
regionOppositePatchNames (surface);
extrudeModel { type linearNormal; nLayers 1; expansionRatio 1; thickness 0.01; }
EOF2
    } > "$c/system/extrudeToRegionMeshDict.film"
    # Air box fields.
    field "$c/0/box/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "\"(inlet|outlet)\" { type inletOutlet; inletValue uniform 300; value uniform 300; }" \
        "sides { type zeroGradient; }" "film { type coupledTemperature; value uniform 300; }" \
        "window { type zeroGradient; }"
    field "$c/0/box/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "\"(inlet|outlet)\" { type pressureInletOutletVelocity; value uniform (0 0 0); }" \
        "sides { type noSlip; }" "film { type mappedValue; value uniform (0 0 0); }" \
        "window { type noSlip; }"
    field "$c/0/box/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\".*\" { type calculated; value uniform 1e5; }"
    field "$c/0/box/p_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 0" \
        "\"(inlet|outlet)\" { type prghTotalHydrostaticPressure; value uniform 0; }" \
        "\"(sides|film|window)\" { type fixedFluxPressure; }"
    field "$c/0/box/ph_rgh" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 0" \
        "inlet { type fixedFluxPressure; value uniform 0; }" \
        "outlet { type fixedValue; value uniform 0; }" \
        "\"(sides|film|window)\" { type fixedFluxPressure; }"
    # Film fields.
    field "$c/0/film/delta" volScalarField "[0 1 0 0 0 0 0]" "uniform 0" \
        "inlet { type fixedValue; value uniform 1e-3; }" \
        "outlet { type zeroGradient; }" "sides { type zeroGradient; }" \
        "wall { type filmContactAngle; contactAngle { type gravitational; theta0 70; thetaAdv 90; thetaRec 50; gTheta 0.1; } value uniform 0; }" \
        "surface { type zeroGradient; }"
    field "$c/0/film/U" volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" \
        "inlet { type fixedValue; value uniform (0 -0.075 0); }" \
        "outlet { type zeroGradient; }" "sides { type noSlip; }" "wall { type noSlip; }" \
        "surface { type filmSurfaceVelocity; Cs $cs; value uniform (0 0 0); }"
    field "$c/0/film/p" volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" \
        "\"(inlet|outlet|sides|wall)\" { type zeroGradient; }" \
        "surface { type mappedFilmPressure; value uniform 1e5; }"
    field "$c/0/film/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 300" \
        "inlet { type fixedValue; value uniform 300; }" "outlet { type zeroGradient; }" \
        "sides { type zeroGradient; }" "\"(wall|surface)\" { type coupledTemperature; value uniform 300; }"
    field "$c/0/panel/T" volScalarField "[0 0 0 1 0 0 0]" "uniform 330" \
        "\"(inlet|outlet|sides)\" { type zeroGradient; }" \
        "wall { type coupledTemperature; value uniform 330; }" \
        "insulatedWall { type zeroGradient; }"
    for r in box film; do
        { header uniformDimensionedVectorField g
          printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'
        } > "$c/constant/$r/g"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/$r/momentumTransport"
    done
    { header uniformDimensionedScalarField pRef
      printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 101325;\n'
    } > "$c/constant/box/pRef"
    { header uniformDimensionedScalarField hRef
      printf 'dimensions [0 1 0 0 0 0 0];\nvalue 0;\n'
    } > "$c/constant/box/hRef"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1000; hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF2
    } > "$c/constant/box/physicalProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heRhoThermo; mixture pureMixture; properties liquid; energy sensibleInternalEnergy;
}
mixture { H2O; }
sigma { type constant; sigma 0.07; }
deltaWet 1e-8;
EOF2
    } > "$c/constant/film/physicalProperties"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 27; }
    equationOfState { rho 2700; }
    transport { kappa 200; }
    thermodynamics { hf 0; Cv 900; }
}
EOF2
    } > "$c/constant/panel/physicalProperties"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none; div(phi,U) Gauss upwind; div(phi,K) Gauss upwind; div(phi,h) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/box/fvSchemes"
    { header dictionary fvSolution
      printf 'solvers\n{\n    "rho.*" { solver diagonal; }\n'
      printf '    "(p_rgh.*|ph_rgh)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }\n'
      solvers "(U|h).*"
      cat <<'EOF2'
}
PIMPLE { momentumPredictor yes; nCorrectors 2; nNonOrthogonalCorrectors 0; hydrostaticInitialisation yes; nHydrostaticCorrectors 5; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/box/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default filmGauss linear; }
divSchemes
{
    default none; div(phid,alpha) Gauss upwind; div(alphaRhoPhi,U) Gauss upwind;
    div(alphaRhoPhi,e) Gauss upwind;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF2
    } > "$c/system/film/fvSchemes"
    { header dictionary fvSolution
      printf 'solvers\n{\n'; solvers "alpha.*" "(U|e).*"
      cat <<'EOF2'
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/film/fvSolution"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/panel/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
}
PIMPLE { nNonOrthogonalCorrectors 0; }
EOF2
    } > "$c/system/panel/fvSolution"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header dictionary controlDict
      cat <<EOF2
regionSolvers { film film; panel solid; box fluid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl timeStep; writeInterval 5; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for r in box film panel; do mkdir -p "$REF/$r" "$REF/mesh/$r"; done
    setUp "$WORK/ref"
    (cd "$WORK/ref" && blockMesh -region box > log.blockMesh 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDict.panel -region box > log.extrude.panel 2>&1 &&
        extrudeToRegionMesh -dict system/extrudeToRegionMeshDict.film -region panel > log.extrude.film 2>&1 &&
        foamDictionary -set "entry0/film/type=mappedExtrudedWall, entry0/film/neighbourRegion=film, entry0/film/neighbourPatch=surface, entry0/film/isExtrudedRegion=no" \
            constant/box/polyMesh/boundary > log.dict.box 2>&1 &&
        foamDictionary -set "entry0/surface/type=mappedFilmSurface, entry0/surface/neighbourRegion=box, entry0/surface/neighbourPatch=film, entry0/surface/isExtrudedRegion=yes" \
            constant/film/polyMesh/boundary > log.dict.film 2>&1 &&
        foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in delta alpha U phi alphaRhoPhi T; do gzip -9 -n -c "$WORK/ref/$END/film/$f" > "$REF/film/$f.gz"; done
    for f in U p_rgh phi T; do gzip -9 -n -c "$WORK/ref/$END/box/$f" > "$REF/box/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/0/box/ph_rgh" > "$REF/box/ph_rgh.gz"
    gzip -9 -n -c "$WORK/ref/$END/panel/T" > "$REF/panel/T.gz"
    for r in box film panel; do
        for f in $MESH; do gzip -9 -n -c "$WORK/ref/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    for r in box film panel; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESH; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/film" "$WORK/reference/film" "$TOL" $FILM_NAMES &&
        python3 "$FIELDS" "$1/$END/box" "$WORK/reference/box" "$TOL" $BOX_NAMES &&
        python3 "$FIELDS" "$1/0/box" "$WORK/reference/box0" "$TOL" ph_rgh &&
        python3 "$FIELDS" "$1/$END/panel" "$WORK/reference/panel" "$TOL" T@300
}

rm -rf "$WORK/reference"
for r in box film panel; do mkdir -p "$WORK/reference/$r"; done
for f in delta alpha U phi alphaRhoPhi T; do gunzip -c "$REF/film/$f.gz" > "$WORK/reference/film/$f"; done
for f in U p_rgh phi T; do gunzip -c "$REF/box/$f.gz" > "$WORK/reference/box/$f"; done
mkdir -p "$WORK/reference/box0"
gunzip -c "$REF/box/ph_rgh.gz" > "$WORK/reference/box0/ph_rgh"
gunzip -c "$REF/panel/T.gz" > "$WORK/reference/panel/T"
fail=0
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS film box"; else echo "FAIL film box"; fail=1; fi
setUp "$WORK/control" 0.0055
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (film surface Cs 0.0055)"
fi
[ "$fail" = 0 ] && echo "== foundation film box validation: PASS" ||
    { echo "== foundation film box validation: FAIL"; exit 1; }
