#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# compressibleInterFilmFoam (compressibleInterFoam with a surface film
# region) against OpenFOAM v1912. v1912 ships no tutorial for it, so the
# case is built here: a 2-D box (20 x 40 mm, 10 x 20 cells; water and air,
# the depthCharge2D phase thermo) with a thermoSingleLayer film (liquid
# H2O) extruded from the left wall by OpenFOAM's topoSet and
# extrudeToRegionMesh, a water column at the top of the wall, a pool on the
# floor, a band of 5% water along the wall, and a film of 0.2 mm with a
# 0.6 mm, 320 K band (setFields). The VoFPatchTransfer transfer model
# moves film mass into the VOF liquid (thick film, or a wall cell more than
# half water) and VOF liquid into the film (thin film under a little
# water); the gas sees the film's mass and energy sources (Srho in the
# continuity error, the temperature equation and the first phase's
# pressure equation, Sh). 20 steps of 1e-4 s.
#
#   interFilm         0 -> 0.002 s
#   interFilmRestart  0.001 -> 0.002 s from OpenFOAM's own 0.001 output
#   interFilmMelt     0 -> 0.002 s with a VoFSolidificationMeltingSource
#                     (alpha.water.solid compared too; control relax 0.91)
#   interFilmMeltRestart 0.001 -> 0.002 s from OpenFOAM's 0.001 output
#
# Compared at 0.002 s: alpha.water, p_rgh, p, U, T, rho, phi and the film's
# deltaf, Uf, Tf, phi to 1e-8 of their largest value, and the film's
# transferred masses (OutputProperties, and the log's "transferred mass" of
# every step) to 1e-8. The interface compression is off (cAlpha 0) and
# alpha is upwind: with compression the MULES limiter amplifies round-off
# to ~3e-6 of U over the 20 steps (in plain compressibleInterFoam to
# ~1e-7), the first step still agreeing to 1e-10.
#
# Must-fail control: transferRateCoeff 0.1 -> 0.1001 in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/film/inter_film_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_film_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v compressibleInterFilmFoam >/dev/null || { echo "OpenFOAM is not sourced (compressibleInterFilmFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
FIELDS=${COMPARE:-$HERE/../solvers/compare_fields.py}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/rivuletPanel" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v compressibleInterFilmFoam), tutorials: $TUT, work dir: $WORK"

makeCase() {  # dir
c=$1
rm -rf "$c" && mkdir -p "$c/system/wallFilmRegion" "$c/constant" "$c/0/wallFilmRegion"
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'
cat > $c/system/blockMeshDict <<EOF
$H
vertices ( (0 0 0) (0.02 0 0) (0.02 0.04 0) (0 0.04 0) (0 0 0.002) (0.02 0 0.002) (0.02 0.04 0.002) (0 0.04 0.002) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 20 1) simpleGrading (1 1 1) );
boundary (
 plate { type wall; faces ((0 4 7 3)); }
 right { type wall; faces ((1 2 6 5)); }
 bottom { type wall; faces ((0 1 5 4)); }
 top { type patch; faces ((3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
cat > $c/system/controlDict <<EOF
$H
application compressibleInterFilmFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 0.002; deltaT 0.0001;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
cat > $c/system/fvSchemes <<EOF
$H
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { div(phi,alpha) Gauss upwind; div(phirb,alpha) Gauss linear; div(rhoPhi,U) Gauss upwind;
  div(rhoPhi,T) Gauss upwind; div(rhoPhi,K) Gauss upwind; div(phi,p) Gauss upwind;
  div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
cat > $c/system/fvSolution <<EOF
$H
solvers {
 "alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 1; cAlpha 0; MULESCorr no; nLimiterIter 5;
   solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
 ".*(rho|rhoFinal)" { solver diagonal; }
 "(p_rgh|p_rghFinal|pcorr.*)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(U|T)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; transonic no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
EOF
cat > $c/system/setFieldsDict <<EOF
$H
defaultFieldValues ( volScalarFieldValue alpha.water 0 );
regions (
  boxToCell { box (0 0.028 -1) (0.0041 0.04 1); fieldValues ( volScalarFieldValue alpha.water 1 ); }
  boxToCell { box (0 0.01 -1) (0.0021 0.02 1); fieldValues ( volScalarFieldValue alpha.water 0.05 ); }
  boxToCell { box (0 0 -1) (0.02 0.006 1); fieldValues ( volScalarFieldValue alpha.water 1 ); }
);
EOF
cat > $c/system/extrudeToRegionMeshDict <<EOF
$H
region wallFilmRegion; faceZones (wallFilmFaces); oneD false; sampleMode nearestPatchFace;
extrudeModel linearNormal; nLayers 1; expansionRatio 1; adaptMesh yes;
linearNormalCoeffs { thickness 0.001; }
EOF
cat > $c/system/wallFilmRegion.topoSet <<EOF
$H
actions (
 { name wallFilmFaces; type faceSet; action new; source patchToFace; sourceInfo { name plate; } }
 { name wallFilmFaces; type faceZoneSet; action new; source setToFaceZone; sourceInfo { faceSet wallFilmFaces; } }
);
EOF
R=$TUT/lagrangian/reactingParcelFoam/rivuletPanel
cp $R/system/wallFilmRegion/fvSchemes $R/system/wallFilmRegion/fvSolution $c/system/wallFilmRegion/
D=$TUT/multiphase/compressibleInterFoam/laminar/depthCharge2D
cp $D/constant/thermophysicalProperties $D/constant/thermophysicalProperties.air $c/constant/
cp $D/constant/thermophysicalProperties.water $c/constant/
printf '\nliquids { H2O; }\n' >> $c/constant/thermophysicalProperties.water
printf '%s\nsimulationType laminar;\n' "$H" > $c/constant/turbulenceProperties
printf 'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }\ndimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n' > $c/constant/g
cat > $c/constant/surfaceFilmProperties <<EOF
$H
surfaceFilmModel thermoSingleLayer;
region wallFilmRegion;
active true;
thermoSingleLayerCoeffs
{
    filmThermoModel liquid;
    liquidCoeffs { useReferenceValues no; liquid H2O; }
    filmViscosityModel liquid;
    deltaWet 1e-4;
    hydrophilic no;
    injectionModels ();
    transferModels (VoFPatchTransfer);
    VoFPatchTransferCoeffs { deltaFactorToVoF 0.2; deltaFactorToFilm 0.5; alphaToVoF 0.5; alphaToFilm 0.1; transferRateCoeff 0.1; }
    phaseChangeModel none;
    radiationModel none;
    upperSurfaceModels { heatTransferModel constant; constantCoeffs { c0 100; } }
    lowerSurfaceModels { heatTransferModel constant; constantCoeffs { c0 50; } }
    turbulence laminar;
    laminarCoeffs { Cf 0.001; }
    forces ();
}
EOF
for f in U p p_rgh T alpha.water; do :; done
P=region0_to_wallFilmRegion_wallFilmFaces
cat > $c/0/U <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField { plate { type noSlip; } right { type noSlip; } bottom { type noSlip; }
  top { type pressureInletOutletVelocity; value uniform (0 0 0); } frontAndBack { type empty; } }
EOF
cat > $c/0/p_rgh <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p_rgh; }
dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;
boundaryField { plate { type fixedFluxPressure; value uniform 1e5; } right { type fixedFluxPressure; value uniform 1e5; }
  bottom { type fixedFluxPressure; value uniform 1e5; } top { type totalPressure; p0 uniform 1e5; value uniform 1e5; }
  frontAndBack { type empty; } }
EOF
cat > $c/0/p <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;
boundaryField { plate { type calculated; value uniform 1e5; } right { type calculated; value uniform 1e5; }
  bottom { type calculated; value uniform 1e5; } top { type calculated; value uniform 1e5; } frontAndBack { type empty; } }
EOF
cat > $c/0/T <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0]; internalField uniform 300;
boundaryField { plate { type zeroGradient; } right { type zeroGradient; } bottom { type zeroGradient; }
  top { type inletOutlet; inletValue uniform 300; value uniform 300; } frontAndBack { type empty; } }
EOF
cat > $c/0/alpha.water <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object alpha.water; }
dimensions [0 0 0 0 0 0 0]; internalField uniform 0;
boundaryField { plate { type zeroGradient; } right { type zeroGradient; } bottom { type zeroGradient; }
  top { type inletOutlet; inletValue uniform 0; value uniform 0; } frontAndBack { type empty; } }
EOF
# film fields
filmBC() { # zero-gradient-ish BCs for film field: $1 noSlip|zeroGradient
cat <<EOF
boundaryField {
    wallFilmFaces_top { type $2; }
    region0_to_wallFilmRegion_wallFilmFaces { type $1; }
    top { type $1; } bottom { type $1; } frontAndBack { type empty; }
}
EOF
}
{ echo 'FoamFile { version 2.0; format ascii; class volVectorField; object Uf; }'; echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);'; filmBC noSlip slip; } > $c/0/wallFilmRegion/Uf
{ echo 'FoamFile { version 2.0; format ascii; class volScalarField; object deltaf; }'; echo 'dimensions [0 1 0 0 0 0 0]; internalField uniform 2e-4;'; filmBC zeroGradient zeroGradient; } > $c/0/wallFilmRegion/deltaf
{ echo 'FoamFile { version 2.0; format ascii; class volScalarField; object Tf; }'; echo 'dimensions [0 0 0 1 0 0 0]; internalField uniform 300;'; filmBC zeroGradient zeroGradient; } > $c/0/wallFilmRegion/Tf
cat > $c/system/wallFilmRegion/setFieldsDict <<EOF
$H
defaultFieldValues ( volScalarFieldValue deltaf 2e-4 volScalarFieldValue Tf 300 );
regions ( boxToCell { box (-1 0.02 -1) (1 0.026 1); fieldValues ( volScalarFieldValue deltaf 6e-4 volScalarFieldValue Tf 320 ); } );
EOF
sed -i "s/plate {/$P {/" $c/0/U $c/0/p_rgh $c/0/p $c/0/T $c/0/alpha.water
}

runOF() { (cd "$1" && compressibleInterFilmFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }; }
runVela() {
    "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# The fields, the film's OutputProperties numbers and the logged transferred
# masses.
compareCase() {  # of-case vela-case time
    local a=$1 b=$2 t=$3 ok=1
    python3 "$FIELDS" "$b/$t" "$a/$t" 1e-8 alpha.water p_rgh p U T rho phi ${EXTRA_FIELDS:-} || ok=0
    python3 "$FIELDS" "$b/$t/wallFilmRegion" "$a/$t/wallFilmRegion" 1e-8 deltaf Uf Tf phi || ok=0
    python3 - "$a" "$b" "$t" <<'PY' || ok=0
import re, sys
a, b, t = sys.argv[1:]
def nums(p):
    s = open(p).read()
    s = s[s.index("addedMassTotal"):]
    return [float(x) for x in re.findall(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?", s)]
def logged(p):
    out = []
    for line in open(p):
        m = re.match(r"\s*(transferred mass|from patch \S+|- patch: \S+:)\s*=?\s*(\S+)", line)
        if m and "injected" not in line:
            out.append(float(m.group(2)))
    return out
f = "/uniform/regionModels/wallFilmRegion/wallFilmRegionOutputProperties"
ok = True
for name, x, y in (("OutputProperties", nums(a + "/" + t + f), nums(b + "/" + t + f)),
                   ("logged transferred masses", logged(a + "/log.of"), logged(b + "/log.vela"))):
    if len(x) != len(y) or not x:
        print("  %s: %d vs %d values" % (name, len(x), len(y)))
        ok = False
        continue
    big = max(abs(v) for v in x) or 1.0
    d = max(abs(u - v) for u, v in zip(x, y))
    print("  %s: max |diff| = %.3e (rel %.2e)%s" % (name, d, d / big, "" if d <= 1e-8 * big else "  FAILED"))
    ok = ok and d <= 1e-8 * big
sys.exit(0 if ok else 1)
PY
    [ "$ok" = 1 ]
}

fail=0
base=$WORK/base
makeCase "$base"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/wallFilmRegion.topoSet > log.topoSet 2>&1 &&
    extrudeToRegionMesh -overwrite > log.extrude 2>&1 && setFields > log.setFields 2>&1 &&
    setFields -region wallFilmRegion > log.setFieldsFilm 2>&1) || { echo "case preparation failed"; exit 1; }

# interFilm and its control.
rm -rf "$WORK/interFilm"
cp -r "$base" "$WORK/interFilm"
runOF "$WORK/interFilm"
for c in interFilm rate; do
    rm -rf "$WORK/${c}_vela"
    cp -r "$base" "$WORK/${c}_vela"
done
sed -i 's/transferRateCoeff 0.1;/transferRateCoeff 0.1001;/' "$WORK/rate_vela/constant/surfaceFilmProperties"
grep -q "transferRateCoeff 0.1001;" "$WORK/rate_vela/constant/surfaceFilmProperties" || { echo "control edit failed"; exit 1; }
for c in interFilm rate; do runVela "$WORK/${c}_vela"; done
grep -q "^Evolving thermoSingleLayer for region wallFilmRegion" "$WORK/interFilm_vela/log.vela" ||
    { echo "vela did not evolve the film"; fail=1; }
echo "== interFilm (0 -> 0.002 s)"
if compareCase "$WORK/interFilm" "$WORK/interFilm_vela" 0.002; then echo "interFilm: PASS"; else
    echo "interFilm: FAIL"
    fail=1
fi
echo "== must-fail control: transferRateCoeff 0.1 -> 0.1001"
if compareCase "$WORK/interFilm" "$WORK/rate_vela" 0.002 > "$WORK/rate_vela/compare.txt"; then
    echo "  control PASSED the comparison, so the gate cannot see the change"
    cat "$WORK/rate_vela/compare.txt"
    fail=1
else
    echo "  detected (as required)"
fi

# interFilmRestart: both codes continue OpenFOAM's 0.001 output.
for c in interFilmRestart interFilmRestart_vela; do
    rm -rf "$WORK/$c"
    cp -r "$base" "$WORK/$c"
    cp -r "$WORK/interFilm/0.001" "$WORK/$c/"
done
runOF "$WORK/interFilmRestart"
runVela "$WORK/interFilmRestart_vela"
echo "== interFilmRestart (0.001 -> 0.002 s)"
if compareCase "$WORK/interFilmRestart" "$WORK/interFilmRestart_vela" 0.002; then echo "interFilmRestart: PASS"; else
    echo "interFilmRestart: FAIL"
    fail=1
fi

# interFilmMelt: the same with a VoFSolidificationMeltingSource on every
# cell (water solid below 290 K, liquid above 330 K): the frozen water's
# momentum sink and its latent heat in T. Then its restart from OpenFOAM's
# 0.001 output (alpha.water.solid read back).
melt=${WORK:?}/meltBase
rm -rf "${melt:?}"
cp -r "$base" "$melt"
cat > "$melt/constant/fvOptions" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object fvOptions; }
solidification
{
    type            VoFSolidificationMeltingSource;
    selectionMode   all;
    alphaSolidT     table ((290 1) (330 0));
    L               334000;
    relax           0.9;
}
EOF
for c in interFilmMelt interFilmMelt_vela meltRelax_vela; do
    rm -rf "${WORK:?}/${c:?}"
    cp -r "$melt" "$WORK/$c"
done
sed -i 's/relax           0.9;/relax           0.91;/' "$WORK/meltRelax_vela/constant/fvOptions"
grep -q "relax           0.91;" "$WORK/meltRelax_vela/constant/fvOptions" || { echo "control edit failed"; exit 1; }
runOF "$WORK/interFilmMelt"
for c in interFilmMelt meltRelax; do runVela "$WORK/${c}_vela"; done
export EXTRA_FIELDS=alpha.water.solid
echo "== interFilmMelt (0 -> 0.002 s)"
if compareCase "$WORK/interFilmMelt" "$WORK/interFilmMelt_vela" 0.002; then echo "interFilmMelt: PASS"; else
    echo "interFilmMelt: FAIL"
    fail=1
fi
echo "== must-fail control: relax 0.9 -> 0.91"
if compareCase "$WORK/interFilmMelt" "$WORK/meltRelax_vela" 0.002 > "$WORK/meltRelax_vela/compare.txt"; then
    echo "  control PASSED the comparison, so the gate cannot see the change"
    cat "$WORK/meltRelax_vela/compare.txt"
    fail=1
else
    echo "  detected (as required)"
fi
for c in interFilmMeltRestart interFilmMeltRestart_vela; do
    rm -rf "${WORK:?}/${c:?}"
    cp -r "$melt" "$WORK/$c"
    cp -r "$WORK/interFilmMelt/0.001" "$WORK/$c/"
done
runOF "$WORK/interFilmMeltRestart"
runVela "$WORK/interFilmMeltRestart_vela"
echo "== interFilmMeltRestart (0.001 -> 0.002 s)"
if compareCase "$WORK/interFilmMeltRestart" "$WORK/interFilmMeltRestart_vela" 0.002; then
    echo "interFilmMeltRestart: PASS"
else
    echo "interFilmMeltRestart: FAIL"
    fail=1
fi
unset EXTRA_FIELDS
if [ "$fail" = 0 ]; then echo "== all compressibleInterFilmFoam cases passed"; else echo "== FAILED"; exit 1; fi

