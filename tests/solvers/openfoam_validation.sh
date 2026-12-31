#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates: VelaCFD (the `vela` command) against a real OpenFOAM
# installation (laminar, k-epsilon and k-omega SST on cavity, pitzDaily and
# backwardFacingStep2D, plus generated cases with cyclic patches).
# Each case is generated from an OpenFOAM tutorial, run with OpenFOAM and with
# VelaCFD, and the written fields are compared. Linear-solver tolerances are
# tightened (1e-12, relTol 0) so that the comparison checks the
# discretisation and the algorithm rather than linear-solver iteration paths.
# VelaCFD runs with -strict, so every setting of these cases must be honoured
# (no ignored or unread keywords).
#
# Must-fail controls: each tight comparison is repeated with nu changed by
# 0.1% in the VelaCFD copy, and that comparison must FAIL, which proves the
# threshold can see a real change. A determinism gate runs one case twice
# with binary output and requires identical bytes; its control changes nu by
# one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
for b in vela velaSimple velaPimple; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
tight() {  # case, solver dictionary keys...
    local c=$1; shift
    for k in "$@"; do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 12 "$c/system/controlDict"
}
bc() {  # case field patch "dictionary body"
    fd -entry "boundaryField/$3" -set "{ $4 }" "$1/0/$2"
}
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.*
}

# --- cases -------------------------------------------------------------------
cases=()
# Per-case overrides (defaults: max difference 1e-6 of the reference, and a
# must-fail control with nu x 1.001).
declare -A tolerance=() controlNu=() velaEnv=() refined=() zoneCheck=() postCheck=() preload=() bodyTolerance=()
# Cases whose <t>/polyMesh must equal OpenFOAM's (layer addition/removal).
declare -A layerMesh=()
# Cases with function objects (postCheck, or preload when there are no
# tables to compare): Ubuntu's OpenFOAM v1912 aborts
# in functionObjectList::read() (dictionary::digest() fails on its SHA1
# stream), so those runs preload a library returning a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

# Lid-driven cavity as a pimpleFoam case (PISO: 1 outer, 2 correctors).
c="$WORK/cavity"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
fd -entry application -set pimpleFoam "$c/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
fd -entry transportModel -add Newtonian "$c/constant/transportProperties"
fd -entry "divSchemes/div((nuEff*dev2(T(grad(U)))))" -add "Gauss linear" "$c/system/fvSchemes"
fd -entry PISO -remove "$c/system/fvSolution"
fd -entry PIMPLE -add "{ nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }" "$c/system/fvSolution"
fd -entry solvers/UFinal -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0; }' "$c/system/fvSolution"
tight "$c" p pFinal U UFinal
cases+=("cavity pimpleFoam velaPimple 0.5 U p phi")

# Same cavity with CrankNicolson 0.9: the ddt terms and the ddtCorr flux
# correction (with its off-centred history, advanced every corrector) match
# OpenFOAM.
cCN="$WORK/cavityCrankNicolson"
newCase "$c" "$cCN"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$cCN/system/fvSchemes"
# Compared at t = 0.05 (10 steps), while the flow still develops and the
# Crank-Nicolson history terms are large.
fd -entry endTime -set 0.05 "$cCN/system/controlDict"
fd -entry writeInterval -set 10 "$cCN/system/controlDict"
cases+=("cavityCrankNicolson pimpleFoam velaPimple 0.05 U p phi")
# Crank-Nicolson with three PIMPLE outer correctors: v1912 re-evaluates
# each field's ddt0 on every assembly of its equation, not once per step.
cCNP="$WORK/cavityCrankNicolsonPimple"
newCase "$cCN" "$cCNP"
fd -entry PIMPLE/nOuterCorrectors -set 3 "$cCNP/system/fvSolution"
cases+=("cavityCrankNicolsonPimple pimpleFoam velaPimple 0.05 U p phi")

# Same cavity with Gauss cubic convection on a graded mesh (unequal
# interpolation weights, so both parts of the cubic correction count).
cCub="$WORK/cavityCubic"
newCase "$c" "$cCub"
sed -i 's/simpleGrading (1 1 1)/simpleGrading (3 0.5 1)/' "$cCub/system/blockMeshDict"
fd -entry "divSchemes/div(phi,U)" -set "Gauss cubic" "$cCub/system/fvSchemes"
fd -entry endTime -set 0.1 "$cCub/system/controlDict"
fd -entry writeInterval -set 20 "$cCub/system/controlDict"
cases+=("cavityCubic pimpleFoam velaPimple 0.1 U p phi")

# Same cavity with backward ddt, PIMPLE outer correctors, SIMPLEC,
# relaxation, linearUpwind and an adjustable time step.
c2="$WORK/cavityPimple"
newCase "$c" "$c2"
fd -entry ddtSchemes/default -set backward "$c2/system/fvSchemes"
fd -entry "divSchemes/div(phi,U)" -set "Gauss linearUpwind grad(U)" "$c2/system/fvSchemes"
fd -entry PIMPLE/nOuterCorrectors -set 3 "$c2/system/fvSolution"
fd -entry PIMPLE/consistent -add yes "$c2/system/fvSolution"
fd -entry relaxationFactors -add '{ equations { U 0.8; } fields { p 0.7; } }' "$c2/system/fvSolution"
fd -entry adjustTimeStep -add yes "$c2/system/controlDict"
fd -entry maxCo -add 0.8 "$c2/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c2/system/controlDict"
fd -entry writeInterval -set 0.1 "$c2/system/controlDict"
fd -entry endTime -set 0.3 "$c2/system/controlDict"
cases+=("cavityPimple pimpleFoam velaPimple 0.3 U p phi")

# The pisoFoam RAS cavity (as pimpleFoam) from its uniform initial fields,
# with the tutorial's limited schemes (limitedLinearV for U, limitedLinear
# for k and epsilon), and with k-omega SST and vanLeer. On the uniform start
# the limiters take their branch from the sign of round-off in the gradient
# (0/0 in r), so these cases check that the geometry and the limiter logic
# match OpenFOAM's bit for bit; a different round-off moved the results by
# about 1e-5 in the first time step.
for m in kEpsilon kOmegaSST; do
    cs="$WORK/cavityRAS_$m"
    newCase "$TUT/incompressible/pisoFoam/RAS/cavity" "$cs"
    fd -entry application -set pimpleFoam "$cs/system/controlDict"
    fd -entry RAS/RASModel -set $m "$cs/constant/turbulenceProperties"
    fd -entry PISO -remove "$cs/system/fvSolution"
    fd -entry PIMPLE -add "{ nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }" \
        "$cs/system/fvSolution"
    fd -entry solvers -set '{ "(p|pFinal)" { solver PCG; preconditioner DIC; } "(U|k|epsilon|omega)(|Final)" { solver PBiCGStab; preconditioner DILU; } }' \
        "$cs/system/fvSolution"
    tight "$cs" '"(p|pFinal)"' '"(U|k|epsilon|omega)(|Final)"'
    if [ $m = kOmegaSST ]; then
        for f in U k omega; do fd -entry "divSchemes/div(phi,$f)" -set "Gauss vanLeer" "$cs/system/fvSchemes"; done
        fd -entry wallDist -add "{ method meshWave; }" "$cs/system/fvSchemes"
        flds="k omega nut"
    else
        flds="k epsilon nut"
    fi
    fd -entry endTime -set 0.1 "$cs/system/controlDict"
    fd -entry writeInterval -set 20 "$cs/system/controlDict"
    cases+=("cavityRAS_$m pimpleFoam velaPimple 0.1 U p phi $flds")
done

# airFoil2D (Spalart-Allmaras) with the tutorial's freestreamVelocity and
# freestreamPressure far field.
# renumberMesh puts the tutorial mesh's faces in upper-triangular order.
c2a="$WORK/airFoil2D"
newCase "$TUT/incompressible/simpleFoam/airFoil2D" "$c2a"
(cd "$c2a" && renumberMesh -overwrite > log.renumberMesh 2>&1) || { echo "airFoil2D: renumberMesh failed"; exit 1; }
fd -entry endTime -set 10 "$c2a/system/controlDict"
fd -entry writeInterval -set 10 "$c2a/system/controlDict"
tight "$c2a" p U nuTilda
cases+=("airFoil2D simpleFoam velaSimple 10 U p phi nuTilda")

# pitzDaily, laminar at nu = 1e-3 (steady), tutorial schemes and SIMPLEC.
c3="$WORK/pitzDailyLaminar"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c3"
fd -entry functions -remove "$c3/system/controlDict" || true
fd -entry simulationType -set laminar "$c3/constant/turbulenceProperties"
fd -entry nu -set 1e-3 "$c3/constant/transportProperties"
rm -f "$c3"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
tight "$c3" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry endTime -set 50 "$c3/system/controlDict"
fd -entry writeInterval -set 50 "$c3/system/controlDict"
cases+=("pitzDailyLaminar simpleFoam velaSimple 50 U p phi")

# pitzDaily with the tutorial's k-epsilon model and schemes (limitedLinear for
# k and epsilon), from a developed, non-uniform state: 3 OpenFOAM iterations
# with upwind k and epsilon. (The tutorial's uniform start is compared too,
# below: pitzDailyKEpsilonUniform.)
c4s="$WORK/pitzDailyKEpsilonStart"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c4s"
fd -entry functions -remove "$c4s/system/controlDict" || true
tight "$c4s" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c4s/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c4s/system/fvSchemes"
fd -entry endTime -set 3 "$c4s/system/controlDict"
fd -entry writeInterval -set 3 "$c4s/system/controlDict"
(cd "$c4s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyKEpsilonStart: simpleFoam failed"; tail "$c4s/log.simpleFoam"; exit 1; }
c4="$WORK/pitzDailyKEpsilon"
newCase "$c4s" "$c4"
rm -rf "$c4/0" && cp -r "$c4s/3" "$c4/0" && rm -rf "$c4/0/uniform"
cp "$TUT/incompressible/simpleFoam/pitzDaily/system/fvSchemes" "$c4/system/fvSchemes"
fd -entry endTime -set 10 "$c4/system/controlDict"
fd -entry writeInterval -set 10 "$c4/system/controlDict"
cases+=("pitzDailyKEpsilon simpleFoam velaSimple 10 U p phi k epsilon nut")
# The other nut wall functions of v1912 on the same start, each patch with
# its own settings: nutkRoughWallFunction (Ks+ in the transitional and the
# fully rough range), nutUWallFunction, nutURoughWallFunction and
# nutTabulatedWallFunction (a log10 Spalding table written by OpenFOAM's
# wallFunctionTable).
wfCase() {  # name lower-wall-dict upper-wall-dict
    local cw="$WORK/$1"
    newCase "$c4" "$cw"
    bc "$cw" nut lowerWall "$2"
    bc "$cw" nut upperWall "$3"
    cases+=("$1 simpleFoam velaSimple 10 U p phi k epsilon nut")
}
wfCase pitzDailyKEpsilon_nutkRough "type nutkRoughWallFunction; Ks uniform 1e-3; Cs uniform 0.5; value uniform 0;" \
    "type nutkRoughWallFunction; Ks uniform 5e-3; Cs uniform 0.3; value uniform 0;"
wfCase pitzDailyKEpsilon_nutU "type nutUWallFunction; value uniform 0;" "type nutUWallFunction; value uniform 0;"
wfCase pitzDailyKEpsilon_nutURough \
    "type nutURoughWallFunction; roughnessHeight 1e-3; roughnessConstant 0.5; roughnessFactor 1; value uniform 0;" \
    "type nutURoughWallFunction; roughnessHeight 5e-3; roughnessConstant 0.3; roughnessFactor 1.5; value uniform 0;"
wfCase pitzDailyKEpsilon_nutTabulated \
    "type nutTabulatedWallFunction; uPlusTable uPlusWallFunctionData; value uniform 0;" \
    "type nutTabulatedWallFunction; uPlusTable uPlusWallFunctionData; value uniform 0;"
# kLowReWallFunction for k on both walls (log law above yPlusLam, the
# low-Re fit below), with nutkWallFunction.
newCase "$c4" "$WORK/pitzDailyKEpsilon_kLowRe"
bc "$WORK/pitzDailyKEpsilon_kLowRe" k lowerWall "type kLowReWallFunction; value uniform 1e-3;"
bc "$WORK/pitzDailyKEpsilon_kLowRe" k upperWall "type kLowReWallFunction; Ceps2 1.8; Ck -0.4; Bk 8.5; C 10; value uniform 1e-3;"
cases+=("pitzDailyKEpsilon_kLowRe simpleFoam velaSimple 10 U p phi k epsilon nut")
# epsilonWallFunction lowReCorrection on both walls (simpleFoam bump2D):
# below yPlusLam epsilon = 2 k nu/y^2 and no production, with
# nutLowReWallFunction on the lower wall.
newCase "$c4" "$WORK/pitzDailyKEpsilon_epsLowRe"
bc "$WORK/pitzDailyKEpsilon_epsLowRe" epsilon lowerWall "type epsilonWallFunction; lowReCorrection on; value uniform 1e-3;"
bc "$WORK/pitzDailyKEpsilon_epsLowRe" epsilon upperWall "type epsilonWallFunction; lowReCorrection on; value uniform 1e-3;"
bc "$WORK/pitzDailyKEpsilon_epsLowRe" nut lowerWall "type nutLowReWallFunction; value uniform 0;"
cases+=("pitzDailyKEpsilon_epsLowRe simpleFoam velaSimple 10 U p phi k epsilon nut")
# fixedShearStress on the upper wall: the wall velocity that gives the
# prescribed (kinematic) shear stress with the model's nuEff.
newCase "$c4" "$WORK/pitzDailyKEpsilon_fixedShearStress"
bc "$WORK/pitzDailyKEpsilon_fixedShearStress" U upperWall "type fixedShearStress; tau (-0.05 0 0); value uniform (0 0 0);"
cases+=("pitzDailyKEpsilon_fixedShearStress simpleFoam velaSimple 10 U p phi k epsilon nut")
cat > "$WORK/pitzDailyKEpsilon_nutTabulated/constant/wallFunctionDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object wallFunctionDict; }
tabulatedWallFunction SpaldingsLaw;
invertedTableName uPlusWallFunctionData;
dx 0.2;
x0 -3;
xMax 7;
log10 yes;
bound yes;
SpaldingsLawCoeffs { kappa 0.41; E 9.8; }
DICT
(cd "$WORK/pitzDailyKEpsilon_nutTabulated" && wallFunctionTable > log.wallFunctionTable 2>&1) ||
    { echo "wallFunctionTable failed"; exit 1; }

# Transient pitzDaily with k-epsilon (pimpleFoam tutorial: PIMPLE in PISO
# mode, adjustable time step, Final solver settings).
c5="$WORK/pitzDailyKEpsilonPimple"
newCase "$TUT/incompressible/pimpleFoam/RAS/pitzDaily" "$c5"
fd -entry functions -remove "$c5/system/controlDict" || true
tight "$c5" p pFinal '"(U|k|epsilon)"' '"(U|k|epsilon)Final"'
fd -entry endTime -set 0.002 "$c5/system/controlDict"
fd -entry writeInterval -set 0.002 "$c5/system/controlDict"
cases+=("pitzDailyKEpsilonPimple pimpleFoam velaPimple 0.002 U p phi k epsilon nut")

# pressurePIDControlInletVelocity on the same transient pitzDaily: the inlet
# flow rate is driven by the pressure difference between two faceZones made
# by topoSet: the full channel at x = 0.206 and a plane of faces inside the
# contraction (x = 0.26626, where the channel has narrowed). OpenFOAM
# averages internal faces only, so a zone of patch faces would give NaN.
pidCase() {  # name source solver-endTime
    local c="$WORK/$1"
    newCase "$2" "$c"
    cat > "$c/system/topoSetDict" <<'TOPO'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name upF; type faceSet; action new; source boxToFace;
      sourceInfo { box (0.205999 -1 -1) (0.206001 1 1); } }
    { name up; type faceZoneSet; action new; source setToFaceZone;
      sourceInfo { faceSet upF; } }
    { name downF; type faceSet; action new; source boxToFace;
      sourceInfo { box (0.26625 -1 -1) (0.26628 1 1); } }
    { name down; type faceZoneSet; action new; source setToFaceZone;
      sourceInfo { faceSet downF; } }
);
TOPO
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1) ||
        { echo "$1: mesh preparation failed"; exit 1; }
    rm -rf "$c/constant/polyMesh/sets"
    bc "$c" U inlet "type pressurePIDControlInletVelocity; upstream up; downstream down; deltaP 10; shapeFactor 0.2; P 0.5; I 0.5; D 0.1; value uniform (10 0 0);"
}
pidCase pitzDailyPIDControl "$c5"
cases+=("pitzDailyPIDControl pimpleFoam velaPimple 0.002 U p phi k epsilon nut")
# Steady (simpleFoam, ddt steadyState): the flow rates come from the
# steady lossless formula sqrt(deltaP/a). SIMPLE's early iterations swing
# the measured drop widely (OpenFOAM takes the square root of a negative
# drop with the transient gains), so a gentle proportional gain only.
pidCase pitzDailyPIDControlSteady "$c4"
bc "$WORK/pitzDailyPIDControlSteady" U inlet "type pressurePIDControlInletVelocity; upstream up; downstream down; deltaP 13; shapeFactor 0.2; P 0.05; I 0; D 0; value uniform (10 0 0);"
cases+=("pitzDailyPIDControlSteady simpleFoam velaSimple 10 U p phi k epsilon nut")

# pitzDaily with k-omega SST (the simpleFoam tutorial ships 0/omega and the
# wallDist scheme), from the same kind of non-uniform start.
c7s="$WORK/pitzDailyKOmegaSSTStart"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c7s"
fd -entry functions -remove "$c7s/system/controlDict" || true
fd -entry RAS/RASModel -set kOmegaSST "$c7s/constant/turbulenceProperties"
tight "$c7s" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c7s/system/fvSchemes"
fd -entry "divSchemes/div(phi,omega)" -set "bounded Gauss upwind" "$c7s/system/fvSchemes"
fd -entry endTime -set 3 "$c7s/system/controlDict"
fd -entry writeInterval -set 3 "$c7s/system/controlDict"
(cd "$c7s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyKOmegaSSTStart: simpleFoam failed"; tail "$c7s/log.simpleFoam"; exit 1; }
c7="$WORK/pitzDailyKOmegaSST"
newCase "$c7s" "$c7"
rm -rf "$c7/0" && cp -r "$c7s/3" "$c7/0" && rm -rf "$c7/0/uniform"
cp "$TUT/incompressible/simpleFoam/pitzDaily/system/fvSchemes" "$c7/system/fvSchemes"
fd -entry endTime -set 10 "$c7/system/controlDict"
fd -entry writeInterval -set 10 "$c7/system/controlDict"
cases+=("pitzDailyKOmegaSST simpleFoam velaSimple 10 U p phi k omega nut")

# pitzDaily with the k-kl-omega transition model from the k-omega SST
# start: kt and kl both start from k (zero on the walls), omega is
# zeroGradient on the walls, nutLowReWallFunction. OpenFOAM starts from the
# nut of the file.
c7k="$WORK/pitzDailyKkLOmega"
newCase "$c7" "$c7k"
fd -entry RAS/RASModel -set kkLOmega "$c7k/constant/turbulenceProperties"
for q in kt kl; do
    cp "$c7k/0/k" "$c7k/0/$q"
    fd -entry FoamFile/object -set $q "$c7k/0/$q"
    fd -entry "divSchemes/div(phi,$q)" -set "bounded Gauss limitedLinear 1" "$c7k/system/fvSchemes"
done
rm "$c7k/0/k"
for w in upperWall lowerWall; do
    bc "$c7k" kt $w "type fixedValue; value uniform 0;"
    bc "$c7k" kl $w "type fixedValue; value uniform 0;"
    bc "$c7k" omega $w "type zeroGradient;"
    bc "$c7k" nut $w "type nutLowReWallFunction; value uniform 0;"
done
sed -i 's/"(U|k|epsilon|omega|f|v2)"/"(U|k|epsilon|omega|f|v2|kt|kl)"/' "$c7k/system/fvSolution"
fd -entry endTime -set 5 "$c7k/system/controlDict"
fd -entry writeInterval -set 5 "$c7k/system/controlDict"
cases+=("pitzDailyKkLOmega simpleFoam velaSimple 5 U p phi kt kl omega nut")

# The same two pitzDaily cases from the tutorial's uniform initial fields.
# Where k, epsilon or omega is uniform, the limitedLinear limiter takes its
# branch from the sign of a round-off-sized gradient, so these match only
# because the mesh geometry (and the ASCII points it is computed from) agrees
# with OpenFOAM's to the last bit.
for m in KEpsilon KOmegaSST; do
    cs="$WORK/pitzDaily${m}Uniform"
    newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$cs"
    fd -entry functions -remove "$cs/system/controlDict" || true
    [ $m = KOmegaSST ] && fd -entry RAS/RASModel -set kOmegaSST "$cs/constant/turbulenceProperties"
    tight "$cs" p '"(U|k|epsilon|omega|f|v2)"'
    fd -entry endTime -set 10 "$cs/system/controlDict"
    fd -entry writeInterval -set 10 "$cs/system/controlDict"
    [ $m = KEpsilon ] && f=epsilon || f=omega
    cases+=("pitzDaily${m}Uniform simpleFoam velaSimple 10 U p phi k $f nut")
done

# pitzDaily with k-omega SST SAS (cubeRootVol delta), from the k-omega SST
# non-uniform start.
c7a="$WORK/pitzDailyKOmegaSSTSAS"
newCase "$c7" "$c7a"
fd -entry RAS/RASModel -set kOmegaSSTSAS "$c7a/constant/turbulenceProperties"
fd -entry RAS/kOmegaSSTSASCoeffs -set "{ delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }" \
    "$c7a/constant/turbulenceProperties"
cases+=("pitzDailyKOmegaSSTSAS simpleFoam velaSimple 10 U p phi k omega nut")

# pitzDaily with Wilcox k-omega, from the k-omega SST non-uniform start.
# 6 iterations: from the 7th, the limitedLinear limiter of omega at the
# centre of the inlet channel (a flat extremum) amplifies round-off in both
# codes (1e-8 to 2e-6 in one iteration).
c7k="$WORK/pitzDailyKOmega"
newCase "$c7" "$c7k"
fd -entry RAS/RASModel -set kOmega "$c7k/constant/turbulenceProperties"
fd -entry endTime -set 6 "$c7k/system/controlDict"
fd -entry writeInterval -set 6 "$c7k/system/controlDict"
cases+=("pitzDailyKOmega simpleFoam velaSimple 6 U p phi k omega nut")

# Transient pitzDaily with k-omega SST: the pimpleFoam tutorial with omega
# from the simpleFoam tutorial.
c8="$WORK/pitzDailyKOmegaSSTPimple"
newCase "$TUT/incompressible/pimpleFoam/RAS/pitzDaily" "$c8"
fd -entry functions -remove "$c8/system/controlDict" || true
cp "$TUT/incompressible/simpleFoam/pitzDaily/0/omega" "$c8/0/omega"
fd -entry RAS/RASModel -set kOmegaSST "$c8/constant/turbulenceProperties"
fd -entry "divSchemes/div(phi,omega)" -add "Gauss upwind" "$c8/system/fvSchemes"
fd -entry wallDist -add "{ method meshWave; }" "$c8/system/fvSchemes"
sed -i 's/"(U|k|epsilon)"/"(U|k|epsilon|omega)"/; s/"(U|k|epsilon)Final"/"(U|k|epsilon|omega)Final"/' "$c8/system/fvSolution"
tight "$c8" p pFinal '"(U|k|epsilon|omega)"' '"(U|k|epsilon|omega)Final"'
fd -entry endTime -set 0.002 "$c8/system/controlDict"
fd -entry writeInterval -set 0.002 "$c8/system/controlDict"
cases+=("pitzDailyKOmegaSSTPimple pimpleFoam velaPimple 0.002 U p phi k omega nut")

# backwardFacingStep2D (k-omega SST, nutUBlendedWallFunction, LUST for U,
# symmetryPlane). From a developed state (500 iterations of the tutorial with
# OpenFOAM), because on the early, nearly uniform fields nutUBlended's wall
# nut = u_tau^2/|grad U| - nu cancels to a few digits and amplifies
# round-off. Pressure uses PCG here: on this mesh GAMG does not reach the
# tight 1e-12 tolerance (in either code), which would leave the comparison
# to solver iteration paths.
c9s="$WORK/backwardFacingStep2DStart"
newCase "$TUT/incompressible/simpleFoam/backwardFacingStep2D" "$c9s"
fd -entry functions -remove "$c9s/system/controlDict" || true
fd -entry endTime -set 500 "$c9s/system/controlDict"
fd -entry writeInterval -set 500 "$c9s/system/controlDict"
(cd "$c9s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "backwardFacingStep2DStart: simpleFoam failed"; tail "$c9s/log.simpleFoam"; exit 1; }
c9="$WORK/backwardFacingStep2D"
newCase "$c9s" "$c9"
rm -rf "$c9/0" && cp -r "$c9s/500" "$c9/0" && rm -rf "$c9/0/uniform"
tight "$c9" '"(U|k|epsilon|omega)"'
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 20000; }" "$c9/system/fvSolution"
fd -entry SIMPLE/residualControl -remove "$c9/system/fvSolution"
fd -entry endTime -set 3 "$c9/system/controlDict"
fd -entry writeInterval -set 3 "$c9/system/controlDict"
fd -entry purgeWrite -set 0 "$c9/system/controlDict"
cases+=("backwardFacingStep2D simpleFoam velaSimple 3 U p phi k omega nut")

# --- 0.3 turbulence models -----------------------------------------------------
# pitzDaily with realizable k-epsilon, from the k-epsilon non-uniform start.
c20="$WORK/pitzDailyRealizableKE"
newCase "$c4" "$c20"
fd -entry RAS/RASModel -set realizableKE "$c20/constant/turbulenceProperties"
cases+=("pitzDailyRealizableKE simpleFoam velaSimple 10 U p phi k epsilon nut")

# pitzDaily with Launder-Sharma low-Reynolds k-epsilon, from the k-epsilon
# non-uniform start with the low-Re wall conditions (k 1e-10, epsilon 1e-8,
# nutLowReWallFunction).
c20l="$WORK/pitzDailyLaunderSharmaKE"
newCase "$c4" "$c20l"
fd -entry RAS/RASModel -set LaunderSharmaKE "$c20l/constant/turbulenceProperties"
for w in upperWall lowerWall; do
    fd -entry "boundaryField/$w" -set "{ type fixedValue; value uniform 1e-10; }" "$c20l/0/k"
    fd -entry "boundaryField/$w" -set "{ type fixedValue; value uniform 1e-08; }" "$c20l/0/epsilon"
    fd -entry "boundaryField/$w" -set "{ type nutLowReWallFunction; value uniform 0; }" "$c20l/0/nut"
done
cases+=("pitzDailyLaunderSharmaKE simpleFoam velaSimple 10 U p phi k epsilon nut")

# pitzDaily with the wall-damped low-Reynolds k-epsilon models of
# OpenFOAM's incompressible library (wall distance in fMu, f1, f2 and the
# LienLeschziner extra source), from the same low-Re start.
for m in LamBremhorstKE LienLeschziner; do
    newCase "$c20l" "$WORK/pitzDaily$m"
    fd -entry RAS/RASModel -set $m "$WORK/pitzDaily$m/constant/turbulenceProperties"
    cases+=("pitzDaily$m simpleFoam velaSimple 10 U p phi k epsilon nut")
done

# pitzDaily with q-zeta (q = sqrt(k) and zeta = epsilon/(2q) take k's and
# epsilon's boundary types), isotropic and anisotropic fMu, from the low-Re
# start.
for m in qZeta qZetaAnisotropic; do
    cq="$WORK/pitzDaily$m"
    newCase "$c20l" "$cq"
    fd -entry RAS/RASModel -set qZeta "$cq/constant/turbulenceProperties"
    [ $m = qZetaAnisotropic ] && fd -entry RAS/qZetaCoeffs -set "{ anisotropic true; }" "$cq/constant/turbulenceProperties"
    for q in q zeta; do fd -entry "divSchemes/div(phi,$q)" -set "bounded Gauss limitedLinear 1" "$cq/system/fvSchemes"; done
    sed -i 's/"(U|k|epsilon|omega|f|v2)"/"(U|k|epsilon|omega|f|v2|q|zeta)"/' "$cq/system/fvSolution"
    cases+=("pitzDaily$m simpleFoam velaSimple 10 U p phi k epsilon nut q zeta")
done

# pitzDaily with the nonlinear eddy-viscosity k-epsilon models (the
# nonlinear stress enters G and the momentum equation): ShihQuadraticKE from
# the k-epsilon start (wall functions), LienCubicKE (wall-damped) from the
# low-Re start.
newCase "$c4" "$WORK/pitzDailyShihQuadraticKE"
newCase "$c20l" "$WORK/pitzDailyLienCubicKE"
for m in ShihQuadraticKE LienCubicKE; do
    fd -entry RAS/RASModel -set $m "$WORK/pitzDaily$m/constant/turbulenceProperties"
    fd -entry "divSchemes/div(nonlinearStress)" -set "Gauss linear" "$WORK/pitzDaily$m/system/fvSchemes"
    cases+=("pitzDaily$m simpleFoam velaSimple 10 U p phi k epsilon nut")
done

# pitzDaily with v2-f (the tutorial's v2 and f fields with v2WallFunction
# and fWallFunction): 3 OpenFOAM iterations with upwind k, epsilon and v2
# give the non-uniform start, then 10 iterations with the tutorial schemes.
c20vs="$WORK/pitzDailyV2fStart"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c20vs"
fd -entry functions -remove "$c20vs/system/controlDict" || true
fd -entry RAS/RASModel -set v2f "$c20vs/constant/turbulenceProperties"
tight "$c20vs" p '"(U|k|epsilon|omega|f|v2)"'
for q in k epsilon v2; do fd -entry "divSchemes/div(phi,$q)" -set "bounded Gauss upwind" "$c20vs/system/fvSchemes"; done
fd -entry endTime -set 3 "$c20vs/system/controlDict"
fd -entry writeInterval -set 3 "$c20vs/system/controlDict"
(cd "$c20vs" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyV2fStart: simpleFoam failed"; tail "$c20vs/log.simpleFoam"; exit 1; }
c20v="$WORK/pitzDailyV2f"
newCase "$c20vs" "$c20v"
rm -rf "$c20v/0" && cp -r "$c20vs/3" "$c20v/0" && rm -rf "$c20v/0/uniform"
cp "$TUT/incompressible/simpleFoam/pitzDaily/system/fvSchemes" "$c20v/system/fvSchemes"
fd -entry endTime -set 10 "$c20v/system/controlDict"
fd -entry writeInterval -set 10 "$c20v/system/controlDict"
cases+=("pitzDailyV2f simpleFoam velaSimple 10 U p phi k epsilon v2 f nut")

# pitzDaily with k-epsilon-phit-f: the k-epsilon non-uniform start plus
# phit (2/3 in the flow, 1e-10 on the walls) and f (fWallFunction); 3
# OpenFOAM iterations with upwind phit give a non-uniform phit, then 10
# iterations with limitedLinear phit are compared.
c20ps="$WORK/pitzDailyKEpsilonPhitFStart"
newCase "$c4" "$c20ps"
fd -entry RAS/RASModel -set kEpsilonPhitF "$c20ps/constant/turbulenceProperties"
cat > "$c20ps/0/phit" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object phit; }
dimensions [0 0 0 0 0 0 0];
internalField uniform 0.66;
boundaryField
{
    inlet        { type fixedValue; value uniform 0.66; }
    outlet       { type zeroGradient; }
    upperWall    { type fixedValue; value uniform 1e-10; }
    lowerWall    { type fixedValue; value uniform 1e-10; }
    frontAndBack { type empty; }
}
FIELD
cat > "$c20ps/0/f" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object f; }
dimensions [0 0 -1 0 0 0 0];
internalField uniform 1;
boundaryField
{
    inlet        { type zeroGradient; }
    outlet       { type zeroGradient; }
    upperWall    { type fWallFunction; value uniform 0; }
    lowerWall    { type fWallFunction; value uniform 0; }
    frontAndBack { type empty; }
}
FIELD
fd -entry "solvers/phit" -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }" \
    "$c20ps/system/fvSolution"
fd -entry "divSchemes/div(phi,phit)" -set "bounded Gauss upwind" "$c20ps/system/fvSchemes"
fd -entry endTime -set 3 "$c20ps/system/controlDict"
fd -entry writeInterval -set 3 "$c20ps/system/controlDict"
(cd "$c20ps" && rm -rf 10 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyKEpsilonPhitFStart: simpleFoam failed"; tail "$c20ps/log.simpleFoam"; exit 1; }
c20p="$WORK/pitzDailyKEpsilonPhitF"
newCase "$c20ps" "$c20p"
rm -rf "$c20p/0" && cp -r "$c20ps/3" "$c20p/0" && rm -rf "$c20p/0/uniform" "$c20p/3"
fd -entry "divSchemes/div(phi,phit)" -set "bounded Gauss limitedLinear 1" "$c20p/system/fvSchemes"
fd -entry endTime -set 10 "$c20p/system/controlDict"
fd -entry writeInterval -set 10 "$c20p/system/controlDict"
cases+=("pitzDailyKEpsilonPhitF simpleFoam velaSimple 10 U p phi k epsilon phit f nut")

# pitzDaily with RNG k-epsilon, from the k-epsilon non-uniform start.
c20r="$WORK/pitzDailyRNGkEpsilon"
newCase "$c4" "$c20r"
fd -entry RAS/RASModel -set RNGkEpsilon "$c20r/constant/turbulenceProperties"
cases+=("pitzDailyRNGkEpsilon simpleFoam velaSimple 10 U p phi k epsilon nut")

# pitzDaily with Spalart-Allmaras. The tutorial's nuTilda is replaced by a
# usual set-up (nuTilda = 4 nu at the inlet, 0 on the walls) with Spalding's
# wall function for nut; 3 OpenFOAM iterations with upwind nuTilda give the
# non-uniform start, then 6 iterations with limitedLinear are compared, with
# nutUSpaldingWallFunction and with nutLowReWallFunction. (Spalding's u_tau
# iteration stops at a 1% tolerance, so its result follows the round-off of
# its starting guess; the differences grow about 3x per iteration in either
# code and pass 1e-6 after about 10 iterations.)
c21s="$WORK/pitzDailySpalartAllmarasStart"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c21s"
fd -entry functions -remove "$c21s/system/controlDict" || true
fd -entry RAS/RASModel -set SpalartAllmaras "$c21s/constant/turbulenceProperties"
rm -f "$c21s"/0/{k,epsilon,omega,f,v2}
cat > "$c21s/0/nuTilda" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object nuTilda; }
dimensions [0 2 -1 0 0 0 0];
internalField uniform 4e-05;
boundaryField
{
    inlet        { type fixedValue; value uniform 4e-05; }
    outlet       { type inletOutlet; inletValue uniform 4e-05; value uniform 4e-05; }
    upperWall    { type fixedValue; value uniform 0; }
    lowerWall    { type fixedValue; value uniform 0; }
    frontAndBack { type empty; }
}
FIELD
bc "$c21s" nut upperWall "type nutUSpaldingWallFunction; value uniform 0;"
bc "$c21s" nut lowerWall "type nutUSpaldingWallFunction; value uniform 0;"
sed -i 's/"(U|k|epsilon|omega|f|v2)"/"(U|nuTilda)"/' "$c21s/system/fvSolution"
tight "$c21s" p '"(U|nuTilda)"'
fd -entry "divSchemes/div(phi,nuTilda)" -add "bounded Gauss upwind" "$c21s/system/fvSchemes"
fd -entry endTime -set 3 "$c21s/system/controlDict"
fd -entry writeInterval -set 3 "$c21s/system/controlDict"
(cd "$c21s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailySpalartAllmarasStart: simpleFoam failed"; tail "$c21s/log.simpleFoam"; exit 1; }
for wf in nutUSpaldingWallFunction nutLowReWallFunction; do
    n=pitzDailySpalartAllmaras_${wf%WallFunction}
    cs="$WORK/$n"
    newCase "$c21s" "$cs"
    rm -rf "$cs/0" && cp -r "$c21s/3" "$cs/0" && rm -rf "$cs/0/uniform"
    fd -entry "divSchemes/div(phi,nuTilda)" -set "bounded Gauss limitedLinear 1" "$cs/system/fvSchemes"
    bc "$cs" nut upperWall "type $wf; value uniform 0;"
    bc "$cs" nut lowerWall "type $wf; value uniform 0;"
    fd -entry endTime -set 6 "$cs/system/controlDict"
    fd -entry writeInterval -set 6 "$cs/system/controlDict"
    cases+=("$n simpleFoam velaSimple 6 U p phi nuTilda nut")
done

# LES of pitzDaily (pisoFoam tutorial) with the Smagorinsky, WALE, kEqn and
# dynamicKEqn (the tutorial's own model, simple filter) models and the
# cubeRootVol, maxDeltaxyz, Prandtl, vanDriest, smooth and
# maxDeltaxyzCubeRoot filter widths. The
# tutorial's random turbulentInlet is replaced by a fixed inlet velocity, and
# 20 OpenFOAM time steps with kEqn give the non-uniform start (k starts at
# 0, and near 0 its bounding depends on round-off); the comparison runs 20
# more steps.
c22s="$WORK/pitzDailyLESStart"
newCase "$TUT/incompressible/pisoFoam/LES/pitzDaily" "$c22s"
fd -entry functions -remove "$c22s/system/controlDict" || true
bc "$c22s" U inlet "type fixedValue; value uniform (10 0 0);"
fd -entry LES/LESModel -set kEqn "$c22s/constant/turbulenceProperties"
tight "$c22s" p pFinal '"(U|k|B|nuTilda|s)"'
fd -entry endTime -set 0.0002 "$c22s/system/controlDict"
fd -entry writeInterval -set 20 "$c22s/system/controlDict"
(cd "$c22s" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
    { echo "pitzDailyLESStart: pisoFoam failed"; tail "$c22s/log.pisoFoam"; exit 1; }
for les in Smagorinsky:cubeRootVol WALE:cubeRootVol kEqn:cubeRootVol dynamicKEqn:cubeRootVol Smagorinsky:maxDeltaxyz kEqn:Prandtl \
    Smagorinsky:vanDriest kEqn:vanDriest WALE:smooth Smagorinsky:maxDeltaxyzCubeRoot dynamicKEqn:Prandtl \
    dynamicKEqn:vanDriest; do
    model=${les%%:*} delta=${les##*:}
    n=pitzDailyLES_${model}_${delta}
    cs="$WORK/$n"
    newCase "$c22s" "$cs"
    rm -rf "$cs/0" && cp -r "$c22s/0.0002" "$cs/0" && rm -rf "$cs/0/uniform"
    fd -entry LES/LESModel -set "$model" "$cs/constant/turbulenceProperties"
    fd -entry LES/delta -set "$delta" "$cs/constant/turbulenceProperties"
    [ "$delta" = maxDeltaxyz ] && fd -entry LES/maxDeltaxyzCoeffs -add "{ deltaCoeff 2; }" "$cs/constant/turbulenceProperties"
    [ "$delta" = Prandtl ] && fd -entry wallDist -add "{ method meshWave; }" "$cs/system/fvSchemes"
    # vanDriest and smooth use the tutorial's coefficients (cubeRootVol
    # geometric delta, Aplus 26, Cdelta 0.158, maxDeltaRatio 1.1).
    [ "$delta" = maxDeltaxyzCubeRoot ] &&
        fd -entry LES/maxDeltaxyzCubeRootCoeffs -add "{ }" "$cs/constant/turbulenceProperties"
    fields="U p phi nut"
    case $model in kEqn | dynamicKEqn) fields="$fields k" ;; esac
    cases+=("$n pisoFoam velaPimple 0.0002 $fields")
done
# dynamicKEqn with the laplace test filter (laplaceCoeffs widthCoeff 24; with
# 2 OpenFOAM itself blows up within 4 steps on this mesh).
cs="$WORK/pitzDailyLES_dynamicKEqn_laplace"
newCase "$WORK/pitzDailyLES_dynamicKEqn_cubeRootVol" "$cs"
fd -entry LES/dynamicKEqnCoeffs/filter -set laplace "$cs/constant/turbulenceProperties"
fd -entry LES/dynamicKEqnCoeffs/laplaceCoeffs -add "{ widthCoeff 24; }" "$cs/constant/turbulenceProperties"
cases+=("pitzDailyLES_dynamicKEqn_laplace pisoFoam velaPimple 0.0002 U p phi nut k")

# dynamicLagrangian on the same set-up: flm and fmm start uniform (zero
# gradient on all patches) on the kEqn start, 20 OpenFOAM steps with the
# model give its non-uniform start, and the comparison runs 20 more steps.
cdl="$WORK/pitzDailyLESLagrangianStart"
newCase "$c22s" "$cdl"
rm -rf "$cdl/0" && cp -r "$c22s/0.0002" "$cdl/0" && rm -rf "$cdl/0/uniform" "$cdl/0/k"
for f in flm:1e-6 fmm:1e-4; do
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\n' "${f%%:*}" > "$cdl/0/${f%%:*}"
    printf 'dimensions [0 4 -4 0 0 0 0];\ninternalField uniform %s;\n' "${f##*:}" >> "$cdl/0/${f%%:*}"
    printf 'boundaryField { ".*" { type zeroGradient; } frontAndBack { type empty; } }\n' >> "$cdl/0/${f%%:*}"
done
fd -entry LES/LESModel -set dynamicLagrangian "$cdl/constant/turbulenceProperties"
fd -entry LES/dynamicLagrangianCoeffs -add "{ filter simple; theta 1.5; }" "$cdl/constant/turbulenceProperties"
fd -entry "divSchemes/div(phi,flm)" -add "Gauss limitedLinear 1" "$cdl/system/fvSchemes"
fd -entry "divSchemes/div(phi,fmm)" -add "Gauss limitedLinear 1" "$cdl/system/fvSchemes"
fd -entry 'solvers/"(flm|fmm)"' -add "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }" \
    "$cdl/system/fvSolution"
(cd "$cdl" && pisoFoam > log.pisoFoam 2>&1) ||
    { echo "pitzDailyLESLagrangianStart: pisoFoam failed"; tail "$cdl/log.pisoFoam"; exit 1; }
# flm is bounded at 0, and where it is nearly 0 the relaxation rate
# (flm fmm)^(1/8) amplifies round-off in flm (1e-11 after one step) to 1e-5
# in fmm after two. So all fields are compared after one step, and U, p and
# phi after 20 steps (tolerance 5e-6).
for steps in 1 20; do
    cs="$WORK/pitzDailyLES_dynamicLagrangian_$steps"
    newCase "$cdl" "$cs"
    rm -rf "$cs/0" && cp -r "$cdl/0.0002" "$cs/0" && rm -rf "$cs/0/uniform"
    t=$(python3 -c "print('%g' % ($steps * 1e-5))")
    fd -entry endTime -set "$t" "$cs/system/controlDict"
    fd -entry writeInterval -set "$steps" "$cs/system/controlDict"
done
# The laplace test filter, one step from the same start.
cs="$WORK/pitzDailyLES_dynamicLagrangian_laplace"
newCase "$WORK/pitzDailyLES_dynamicLagrangian_1" "$cs"
fd -entry LES/dynamicLagrangianCoeffs -set "{ filter laplace; widthCoeff 24; theta 1.5; }" "$cs/constant/turbulenceProperties"
cases+=("pitzDailyLES_dynamicLagrangian_laplace pisoFoam velaPimple 1e-05 U p phi nut flm fmm")
cases+=("pitzDailyLES_dynamicLagrangian_1 pisoFoam velaPimple 1e-05 U p phi nut flm fmm")
cases+=("pitzDailyLES_dynamicLagrangian_20 pisoFoam velaPimple 0.0002 U p phi")
tolerance[pitzDailyLES_dynamicLagrangian_20]=5e-6

# Reynolds-stress models: LRR (with the Gibson-Launder wall reflection) and
# SSG on pitzDaily, from the k-epsilon non-uniform start with R = 2/3 k I
# (reynolds_stress_start.py), and LRR transient with the pimpleFoam tutorial
# settings. The steady cases use limitedLinear for R, which OpenFOAM limits
# on tr(R). The transient case uses upwind for R, as the tutorial does for k
# and epsilon: with limitedLinear and no relaxation the R matrix loses
# diagonal dominance after a few steps, where OpenFOAM's sequential
# Gauss-Seidel still converges but VelaCFD's multi-colour one diverges.
rsSetup() {  # case model [RAS|LES]
    fd -entry "${3:-RAS}/${3:-RAS}Model" -set "$2" "$1/constant/turbulenceProperties"
    fd -entry "divSchemes/div(phi,R)" -set "bounded Gauss limitedLinear 1" "$1/system/fvSchemes"
    fd -entry "divSchemes/div(R)" -set "Gauss linear" "$1/system/fvSchemes"
    fd -entry "divSchemes/div((nu*dev2(T(grad(U)))))" -set "Gauss linear" "$1/system/fvSchemes"
    [ "${3:-RAS}" = RAS ] && fd -entry wallDist -set "{ method meshWave; }" "$1/system/fvSchemes"
    for s in R RFinal; do
        fd -entry "solvers/$s" -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }" \
            "$1/system/fvSolution"
    done
}
for model in LRR SSG; do
    c21="$WORK/pitzDaily$model"
    newCase "$c4" "$c21"
    python3 "$HERE/reynolds_stress_start.py" "$c21"
    rsSetup "$c21" "$model"
    cases+=("pitzDaily$model simpleFoam velaSimple 10 U p phi R epsilon nut k")
done
# LRR with couplingFactor 0.5 (part of nut grad(U) moves into div(devRhoReff)).
c21c="$WORK/pitzDailyLRRCoupled"
newCase "$WORK/pitzDailyLRR" "$c21c"
fd -entry RAS/LRRCoeffs -add "{ couplingFactor 0.5; }" "$c21c/constant/turbulenceProperties"
fd -entry "divSchemes/div(devRhoReff)" -set "Gauss linear" "$c21c/system/fvSchemes"
fd -entry "divSchemes/div(R)" -remove "$c21c/system/fvSchemes"
cases+=("pitzDailyLRRCoupled simpleFoam velaSimple 10 U p phi R epsilon nut k")
c21p="$WORK/pitzDailyLRRPimple"
newCase "$c5" "$c21p"
rm -rf "$c21p/0" && cp -r "$WORK/pitzDailyLRR/0" "$c21p/0"
rsSetup "$c21p" LRR
fd -entry "divSchemes/div(phi,R)" -set "Gauss upwind" "$c21p/system/fvSchemes"
cases+=("pitzDailyLRRPimple pimpleFoam velaPimple 0.002 U p phi R epsilon nut k")

# DeardorffDiffStress (LES Reynolds-stress model) on the kEqn LES start with
# R = 2/3 k I (R = 0 on the walls, inletOutlet outlet), limitedLinear for R,
# cubeRootVol and vanDriest deltas; 20 steps.
for delta in cubeRootVol vanDriest; do
    n=pitzDailyLES_DeardorffDiffStress_$delta
    cs="$WORK/$n"
    newCase "$c22s" "$cs"
    rm -rf "$cs/0" && cp -r "$c22s/0.0002" "$cs/0" && rm -rf "$cs/0/uniform" "$cs"/0/*_0
    python3 "$HERE/reynolds_stress_start.py" "$cs" 2e-5 fixedValue inletOutlet
    rsSetup "$cs" DeardorffDiffStress LES
    fd -entry "divSchemes/div(phi,R)" -set "Gauss limitedLinear 1" "$cs/system/fvSchemes"
    fd -entry LES/delta -set "$delta" "$cs/constant/turbulenceProperties"
    cases+=("$n pisoFoam velaPimple 0.0002 U p phi R nut")
done

# pitzDailyMapped (kEqn LES): the inlet recycles U and k from the cells 0.0495
# downstream (mappedPatch, sampleMode nearestCell; mapped condition, U with
# setAverage). From 20 OpenFOAM steps of the tutorial, so the sampled
# profile is no longer uniform.
c23s="$WORK/pitzDailyMappedStart"
newCase "$TUT/incompressible/pisoFoam/LES/pitzDailyMapped" "$c23s"
fd -entry functions -remove "$c23s/system/controlDict" || true
tight "$c23s" p pFinal '"(U|k|B|nuTilda)"'
fd -entry endTime -set 0.0002 "$c23s/system/controlDict"
fd -entry writeInterval -set 20 "$c23s/system/controlDict"
(cd "$c23s" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
    { echo "pitzDailyMappedStart: pisoFoam failed"; tail "$c23s/log.pisoFoam"; exit 1; }
c23="$WORK/pitzDailyMapped"
newCase "$c23s" "$c23"
rm -rf "$c23/0" && cp -r "$c23s/0.0002" "$c23/0" && rm -rf "$c23/0/uniform"
cases+=("pitzDailyMapped pisoFoam velaPimple 0.0002 U p phi nut k")
# The same with sampleMode nearestPatchFace: the inlet takes the boundary
# values of the outlet faces nearest to its face centres moved by (0.36,
# -0.0043, 0); the upper inlet faces map past the outlet's top edge onto its
# last face, where the flow enters. The inlet comes before the outlet in
# patch order, so after each pressure correction it samples the outlet's
# values as assigned by U = HbyA - rAU grad(p) (inletOutlet keeping its
# inlet value where the flux enters), before the outlet is re-evaluated.
c24="$WORK/pitzDailyMappedPatchFace"
newCase "$c23" "$c24"
sed -i '/^    inlet$/,/^    }$/{s/nearestCell;/nearestPatchFace;/;s/samplePatch .*;/samplePatch     outlet;/;s/^\( *\)offset \+(.*);/\1offset          (0.36 -0.0043 0);/}' \
    "$c24/constant/polyMesh/boundary"
grep -q "nearestPatchFace" "$c24/constant/polyMesh/boundary" || { echo "pitzDailyMappedPatchFace: boundary edit failed"; exit 1; }
cases+=("pitzDailyMappedPatchFace pisoFoam velaPimple 0.0002 U p phi nut k")
# sampleMode nearestFace: the face nearest the sample point among the faces
# of the cell with the nearest centre. Nonuniform offsets put the samples of
# alternate groups of three inlet faces just inside the outlet cells, either
# nearer the outlet faces (their values) or nearer the internal faces between
# them (zero, as OpenFOAM fills only patch values).
c25="$WORK/pitzDailyMappedFace"
newCase "$c23" "$c25"
offs=$(for i in $(seq 0 29); do
    if [ $(((i / 3) % 2)) -eq 0 ]; then printf '(0.3599 -0.0043 0) '; else printf '(0.3580 -0.0043 0) '; fi
done)
sed -i "/^    inlet\$/,/^    }\$/{s/nearestCell;/nearestFace;/;s/samplePatch .*;/samplePatch     none;/;/offsetMode/d;s/^\( *\)offset \+(.*);/\1offsetMode      nonuniform;\n\1offsets         List<vector> 30($offs);/}" \
    "$c25/constant/polyMesh/boundary"
grep -q "nearestFace;" "$c25/constant/polyMesh/boundary" || { echo "pitzDailyMappedFace: boundary edit failed"; exit 1; }
cases+=("pitzDailyMappedFace pisoFoam velaPimple 0.0002 U p phi nut k")
# mappedVelocityFlux on the same two inlets: the sampled boundary velocity,
# and the inlet flux overwritten by the sampled faces' flux (outflow-signed
# outlet fluxes, or zero for faces sampling internal faces) each time the
# condition updates, as OpenFOAM does.
for m in PatchFace Face; do
    cf="$WORK/pitzDailyMappedFlux$m"
    newCase "$WORK/pitzDailyMapped$m" "$cf"
    bc "$cf" U inlet "type mappedVelocityFlux; value uniform (10 0 0);"
    cases+=("pitzDailyMappedFlux$m pisoFoam velaPimple 0.0002 U p phi nut k")
done

# Detached-eddy simulation on the same LES pitzDaily set-up: Spalart-Allmaras
# DES/DDES/IDDES (nuTilda = 4 nu at the inlet, Spalding wall function) and k-omega
# SST DES/DDES/IDDES (k and omega wall functions; IDDESDelta for IDDES). Each family gets its own 20-step
# OpenFOAM start with the DES model; the comparison runs 20 more steps.
desStart() {  # name model
    local cs="$WORK/$1"
    newCase "$TUT/incompressible/pisoFoam/LES/pitzDaily" "$cs"
    fd -entry functions -remove "$cs/system/controlDict" || true
    bc "$cs" U inlet "type fixedValue; value uniform (10 0 0);"
    fd -entry LES/LESModel -set "$2" "$cs/constant/turbulenceProperties"
    sed -i 's/"(U|k|B|nuTilda|s)"/"(U|k|B|nuTilda|s|omega)"/' "$cs/system/fvSolution"
    tight "$cs" p pFinal '"(U|k|B|nuTilda|s|omega)"'
    fd -entry "divSchemes/div(phi,nuTilda)" -add "Gauss limitedLinear 1" "$cs/system/fvSchemes"
    fd -entry "divSchemes/div(phi,omega)" -add "Gauss limitedLinear 1" "$cs/system/fvSchemes"
    fd -entry wallDist -add "{ method meshWave; }" "$cs/system/fvSchemes"
    fd -entry endTime -set 0.0002 "$cs/system/controlDict"
    fd -entry writeInterval -set 20 "$cs/system/controlDict"
}
scalarField() {  # file name dimensions internal inlet wall-bc
    cat > "$1" <<FIELD
FoamFile { version 2.0; format ascii; class volScalarField; object $2; }
dimensions $3;
internalField uniform $4;
boundaryField
{
    inlet        { type fixedValue; value uniform $5; }
    outlet       { type inletOutlet; inletValue uniform $5; value uniform $5; }
    upperWall    { $6 }
    lowerWall    { $6 }
    frontAndBack { type empty; }
}
FIELD
}
c23s="$WORK/pitzDailySADESStart"
desStart pitzDailySADESStart SpalartAllmarasDES
scalarField "$c23s/0/nuTilda" nuTilda "[0 2 -1 0 0 0 0]" 4e-05 4e-05 "type fixedValue; value uniform 0;"
bc "$c23s" nut upperWall "type nutUSpaldingWallFunction; value uniform 0;"
bc "$c23s" nut lowerWall "type nutUSpaldingWallFunction; value uniform 0;"
c24s="$WORK/pitzDailySSTDESStart"
desStart pitzDailySSTDESStart kOmegaSSTDES
scalarField "$c24s/0/k" k "[0 2 -2 0 0 0 0]" 0.375 0.375 "type kqRWallFunction; value uniform 0.375;"
scalarField "$c24s/0/omega" omega "[0 0 -1 0 0 0 0]" 440.15 440.15 "type omegaWallFunction; value uniform 440.15;"
bc "$c24s" nut upperWall "type nutkWallFunction; value uniform 0;"
bc "$c24s" nut lowerWall "type nutkWallFunction; value uniform 0;"
for st in "$c23s" "$c24s"; do
    (cd "$st" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
        { echo "$(basename "$st"): pisoFoam failed"; tail "$st/log.pisoFoam"; exit 1; }
done
for des in SpalartAllmarasDES:SA SpalartAllmarasDDES:SA SpalartAllmarasIDDES:SA \
    kOmegaSSTDES:SST kOmegaSSTDDES:SST kOmegaSSTIDDES:SST; do
    model=${des%%:*} fam=${des##*:}
    n=pitzDailyDES_$model
    cs="$WORK/$n"
    st="$WORK/pitzDaily${fam}DESStart"
    newCase "$st" "$cs"
    rm -rf "$cs/0" && cp -r "$st/0.0002" "$cs/0" && rm -rf "$cs/0/uniform"
    fd -entry LES/LESModel -set "$model" "$cs/constant/turbulenceProperties"
    if [[ $model == *IDDES ]]; then
        # IDDESDelta needs the wall-normal directions.
        fd -entry LES/delta -set IDDESDelta "$cs/constant/turbulenceProperties"
        fd -entry LES/IDDESDeltaCoeffs -add "{ Cw 0.15; }" "$cs/constant/turbulenceProperties"
        fd -entry wallDist/nRequired -add yes "$cs/system/fvSchemes"
    fi
    if [ "$fam" = SA ]; then
        cases+=("$n pisoFoam velaPimple 0.0002 U p phi nut nuTilda")
    else
        cases+=("$n pisoFoam velaPimple 0.0002 U p phi nut k omega")
    fi
done
# DES with the van Driest delta (the vortexShed tutorial's setting): the
# damped filter width is recomputed from the wall y* before each turbulence
# correction (every second step with calcInterval 2 in the SST case).
for des in SpalartAllmarasDDES:SA:1 kOmegaSSTDES:SST:2; do
    IFS=: read -r model fam interval <<< "$des"
    n=pitzDailyDES_${model}_vanDriest
    cs="$WORK/$n"
    newCase "$WORK/pitzDaily${fam}DESStart" "$cs"
    rm -rf "$cs/0" && cp -r "$WORK/pitzDaily${fam}DESStart/0.0002" "$cs/0" && rm -rf "$cs/0/uniform"
    fd -entry LES/LESModel -set "$model" "$cs/constant/turbulenceProperties"
    fd -entry LES/delta -set vanDriest "$cs/constant/turbulenceProperties"
    fd -entry LES/vanDriestCoeffs/calcInterval -add "$interval" "$cs/constant/turbulenceProperties"
    if [ "$fam" = SA ]; then
        cases+=("$n pisoFoam velaPimple 0.0002 U p phi nut nuTilda")
    else
        cases+=("$n pisoFoam velaPimple 0.0002 U p phi nut k omega")
    fi
done

# scalarTransportFoam pitzDaily tutorial (linearUpwind T in the tutorial's
# velocity field), 20 steps; the must-fail control changes DT.
cst="$WORK/scalarTransportPitzDaily"
newCase "$TUT/basic/scalarTransportFoam/pitzDaily" "$cst"
tight "$cst" T
fd -entry endTime -set 0.002 "$cst/system/controlDict"
fd -entry writeInterval -set 20 "$cst/system/controlDict"
cases+=("scalarTransportPitzDaily scalarTransportFoam vela 0.002 T U phi")
# The same with a non-orthogonal corrector and relaxation of the T equation.
cst2="$WORK/scalarTransportPitzDailyRelaxed"
newCase "$cst" "$cst2"
fd -entry SIMPLE/nNonOrthogonalCorrectors -set 1 "$cst2/system/fvSolution"
fd -entry relaxationFactors -add "{ equations { T 0.9; } }" "$cst2/system/fvSolution"
cases+=("scalarTransportPitzDailyRelaxed scalarTransportFoam vela 0.002 T U phi")

# nonNewtonianIcoFoam offsetCylinder tutorial (CrossPowerLaw, leastSquares
# grad(p), skewed cells), 10 steps with tight solvers (from step 13 the
# tutorial's start-up grows unstable with converged pressure solves). The
# Debian v1912 build computes its explicit term grad(U) & grad(nu) wrongly
# in odd cells (the result reuses grad(nu)'s storage and y reads the new x):
# Vela matches it to 1e-12 with VELA_EMULATE_V1912_ALIASING=1, and the gate
# also checks that the exact product differs. The written nu is the one the
# step used (corrected before the momentum equation).
cnn="$WORK/offsetCylinderNonNewtonian"
newCase "$TUT/incompressible/nonNewtonianIcoFoam/offsetCylinder" "$cnn"
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cnn/system/fvSolution"
done
fd -entry solvers/U -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cnn/system/fvSolution"
fd -entry endTime -set 0.025 "$cnn/system/controlDict"
fd -entry writeInterval -set 0.025 "$cnn/system/controlDict"
fd -entry writePrecision -set 15 "$cnn/system/controlDict"
cases+=("offsetCylinderNonNewtonian nonNewtonianIcoFoam vela 0.025 U p phi nu")
velaEnv[offsetCylinderNonNewtonian]="VELA_EMULATE_V1912_ALIASING=1"
# icoFoam on the same mesh (nu 0.01): the stress is laplacian(nu, U) alone,
# and leastSquares follows OpenFOAM's weights on the skewed cells.
cico="$WORK/offsetCylinderIco"
newCase "$cnn" "$cico"
fd -entry application -set icoFoam "$cico/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }\nnu 0.01;\n' \
    > "$cico/constant/transportProperties"
cases+=("offsetCylinderIco icoFoam vela 0.025 U p phi")

# porousSimpleFoam angledDuct tutorial (explicit porosity: a DarcyForchheimer
# zone rotated by 45 degrees, k-epsilon, flowRateInletVelocity), 10
# iterations with tight solvers.
cpor="$WORK/angledDuctPorous"
rm -rf "$cpor" && mkdir -p "$cpor"
cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/explicit/system" "$cpor/"
cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/common/0.orig" "$cpor/0"
cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/common/constant" "$cpor/constant"
chmod -R u+w "$cpor"
rm -f "$cpor/system/blockMeshDict.m4"
m4 "$TUT/incompressible/porousSimpleFoam/angledDuct/common/blockMeshDict.m4" > "$cpor/system/blockMeshDict"
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cpor/system/fvSolution"
for k in U '"(k|epsilon)"'; do
    fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cpor/system/fvSolution"
done
fd -entry endTime -set 10 "$cpor/system/controlDict"
fd -entry writeInterval -set 10 "$cpor/system/controlDict"
fd -entry writeFormat -set ascii "$cpor/system/controlDict"
fd -entry writePrecision -set 15 "$cpor/system/controlDict"
cases+=("angledDuctPorous porousSimpleFoam vela 10 U p phi k epsilon nut")
# The pisoFoam LES tutorial's own SpalartAllmarasDDES set-up from t = 0
# (nuTilda 0 everywhere, zeroGradient nut walls, fixed inlet), as the
# function-object checks use it. With the tutorial's loose tolerances the run
# differs from OpenFOAM by 8e-4 in U, laminar or DDES alike (multicolour
# Gauss-Seidel and Vela's GAMG, see docs/numerics.md); tightened, it matches.
c25s="$WORK/pitzDailyLES_SADDES_tutorial"
newCase "$TUT/incompressible/pisoFoam/LES/pitzDaily" "$c25s"
fd -entry functions -remove "$c25s/system/controlDict" || true
bc "$c25s" U inlet "type fixedValue; value uniform (10 0 0);"
fd -entry LES/LESModel -set SpalartAllmarasDDES "$c25s/constant/turbulenceProperties"
tight "$c25s" p pFinal '"(U|k|B|nuTilda|s)"'
fd -entry "divSchemes/div(phi,nuTilda)" -add "Gauss limitedLinear 1" "$c25s/system/fvSchemes"
fd -entry wallDist -add "{ method meshWave; }" "$c25s/system/fvSchemes"
fd -entry endTime -set 0.0002 "$c25s/system/controlDict"
fd -entry writeInterval -set 20 "$c25s/system/controlDict"
cases+=("pitzDailyLES_SADDES_tutorial pisoFoam velaPimple 0.0002 U p phi nut nuTilda")

# The same with pressure-implicit porosity (the implicit tutorial:
# SIMPLE/nUCorrectors 2, U = trTU & (H - grad(p)) without a momentum solve,
# laplacian(trTU, p)). The Debian v1912 build's aliased tensor & tmp<vector>
# product (see offsetCylinderNonNewtonian) hits the rotated zone's odd
# cells, so Vela emulates it there; the aligned variant (diagonal
# resistance, with a Forchheimer term) needs no emulation.
cpi="$WORK/angledDuctPorousImplicit"
newCase "$cpor" "$cpi"
cp "$TUT/incompressible/porousSimpleFoam/angledDuct/implicit/system/fvSchemes" "$cpi/system/"
fd -entry SIMPLE/nUCorrectors -set 2 "$cpi/system/fvSolution"
cases+=("angledDuctPorousImplicit porousSimpleFoam vela 10 U p phi k epsilon nut")
velaEnv[angledDuctPorousImplicit]="VELA_EMULATE_V1912_ALIASING=1"
cpa="$WORK/angledDuctPorousImplicitAligned"
newCase "$cpi" "$cpa"
fd -entry porosity1/coordinateSystem/e1 -set "(1 0 0)" "$cpa/constant/porosityProperties"
fd -entry porosity1/coordinateSystem/e2 -set "(0 1 0)" "$cpa/constant/porosityProperties"
fd -entry porosity1/f -set "(20 10 5)" "$cpa/constant/porosityProperties"
cases+=("angledDuctPorousImplicitAligned porousSimpleFoam vela 10 U p phi k epsilon nut")

# boundaryFoam tutorials (1D channel between two walls, cyclic in the flow
# direction, mean velocity Ubar): kEpsilon with wall functions and the
# low-Reynolds LaunderSharmaKE, 400 steps. k and epsilon run a fixed 100
# sweeps per solve (tolerance 1e-30): Vela normalises the epsilon residual
# differently on the wall-function cells (the solution agrees to 1e-14 once
# converged), so a residual tolerance would stop the two codes at different
# points. R and the raw graphs are compared too (below).
for bft in boundaryWallFunctions boundaryLaunderSharma; do
    cb="$WORK/$bft"
    newCase "$TUT/incompressible/boundaryFoam/$bft" "$cb"
    rm -f "$cb"/0/*.xy "$cb"/constant/*.xy
    tight "$cb" U
    fd -entry 'solvers/"(k|epsilon|R|nuTilda)"/tolerance' -set 1e-30 "$cb/system/fvSolution"
    fd -entry 'solvers/"(k|epsilon|R|nuTilda)"/maxIter' -set 100 "$cb/system/fvSolution"
    fd -entry endTime -set 400 "$cb/system/controlDict"
    cases+=("$bft boundaryFoam vela 400 U k epsilon nut R")
done
# boundaryWallFunctionsProfile: the tutorial's Reynolds-number sweep (nu
# from transportProperties.template) at nu = 1e-2, 1e-5 and 1e-8, all 1000
# steps. U too runs a fixed 60 sweeps (a residual tolerance stops the two
# codes' PCG at different iterations, which these runs amplify). The
# per-step near-wall line (Rey, uTau, nut+, y+, u+, k+, epsilon+; the
# tutorial plots y+ against u+ from it) is compared below. At nu = 1e-5
# the solution alternates between two states and round-off grows to ~2e-8
# by step 1000.
for e in 2 5 8; do
    cbp="$WORK/boundaryProfile$e"
    newCase "$TUT/incompressible/boundaryFoam/boundaryWallFunctionsProfile" "$cbp"
    sed "s/XXX/$e/g" "$cbp/constant/transportProperties.template" > "$cbp/constant/transportProperties"
    tight "$cbp" U
    fd -entry 'solvers/"(k|epsilon|omega|R|nuTilda)"/tolerance' -set 1e-30 "$cbp/system/fvSolution"
    fd -entry 'solvers/"(k|epsilon|omega|R|nuTilda)"/maxIter' -set 100 "$cbp/system/fvSolution"
    fd -entry solvers/U/tolerance -set 1e-30 "$cbp/system/fvSolution"
    fd -entry solvers/U/maxIter -set 60 "$cbp/system/fvSolution"
    fd -entry writeInterval -set 500 "$cbp/system/controlDict"
    cases+=("boundaryProfile$e boundaryFoam vela 1000 U k epsilon nut R")
done

# laplacianFoam flange tutorial (ANSYS tetrahedral mesh, 2 non-orthogonal
# correctors), 20 steps; DT from transportProperties. The write-time fields
# gradTx, gradTy, gradTz and flux are compared too.
clap="$WORK/flangeLaplacian"
newCase "$TUT/basic/laplacianFoam/flange" "$clap"
(cd "$clap" && ansysToFoam flange.ans -scale 0.001 > log.ansysToFoam 2>&1)
tight "$clap" T
fd -entry endTime -set 0.1 "$clap/system/controlDict"
fd -entry writeInterval -set 0.05 "$clap/system/controlDict"
cases+=("flangeLaplacian laplacianFoam vela 0.1 T DT gradTx gradTy gradTz flux")
# The same with a non-uniform DT field (0/DT, read in place of
# transportProperties).
clap2="$WORK/flangeLaplacianDTField"
newCase "$clap" "$clap2"
python3 - "$clap2" <<'EOF2'
import sys
case = sys.argv[1]
with open(case + "/constant/polyMesh/owner") as f:
    text = f.read()
n = int([w for w in text.split() if w.startswith("nCells:")][0].split(":")[1])
vals = "\n".join(repr(4e-05 * (1 + 0.5 * ((7 * i) % 11) / 10)) for i in range(n))
with open(case + "/0/DT", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class volScalarField; object DT; }\n"
            "dimensions [0 2 -1 0 0 0 0];\n"
            f"internalField nonuniform List<scalar> {n}\n(\n{vals}\n)\n;\n"
            "boundaryField { \".*\" { type zeroGradient; } }\n")
EOF2
cases+=("flangeLaplacianDTField laplacianFoam vela 0.1 T DT gradTx gradTy gradTz flux")

# financialFoam europeanCall tutorial (1D Black-Scholes), 250 steps. The raw
# graphs it writes (graphs/<time>/V.xy and delta.xy) are compared below.
cfin="$WORK/europeanCall"
newCase "$TUT/financial/financialFoam/europeanCall" "$cfin"
tight "$cfin" V
cases+=("europeanCall financialFoam vela 0.5 V delta")

# adjointShapeOptimizationFoam pitzDaily tutorial (k-epsilon, porosity
# alpha from the sensitivity Ua & U, adjointOutletPressure/Velocity), 10
# iterations with tight solvers.
cadj="$WORK/pitzDailyAdjoint"
newCase "$TUT/incompressible/adjointShapeOptimizationFoam/pitzDaily" "$cadj"
fd -entry 'solvers/"(p|pa)"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cadj/system/fvSolution"
fd -entry 'solvers/"(U|Ua|k|epsilon)"' -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cadj/system/fvSolution"
fd -entry endTime -set 10 "$cadj/system/controlDict"
fd -entry writeInterval -set 10 "$cadj/system/controlDict"
fd -entry writeFormat -set ascii "$cadj/system/controlDict"
fd -entry writePrecision -set 15 "$cadj/system/controlDict"
cases+=("pitzDailyAdjoint adjointShapeOptimizationFoam vela 10 U p phi Ua pa phia alpha k epsilon nut")

# SRFSimpleFoam mixer tutorial (60-degree cyclic sector, 5000 rpm, kOmegaSST,
# SRFVelocity inlet and outer wall, SIMPLEC), 20 iterations with tight
# solvers. The inlet's file value (0) differs from its inletValue: the
# initial flux and turbulence fields see the file value, as OpenFOAM's.
csrf="$WORK/mixerSRF"
newCase "$TUT/incompressible/SRFSimpleFoam/mixer" "$csrf"
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" "$csrf/system/fvSolution"
fd -entry 'solvers/"(Urel|k|epsilon|omega|R|nuTilda)"' -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }" "$csrf/system/fvSolution"
fd -entry endTime -set 20 "$csrf/system/controlDict"
fd -entry writeInterval -set 20 "$csrf/system/controlDict"
fd -entry writePrecision -set 15 "$csrf/system/controlDict"
cases+=("mixerSRF SRFSimpleFoam vela 20 Urel U p phi k omega nut")
# The same with the stationary outer wall as SRFWallVelocity.
csrfw="$WORK/mixerSRFWall"
newCase "$csrf" "$csrfw"
bc "$csrfw" Urel outerWall "type SRFWallVelocity; value uniform (0 0 0);"
cases+=("mixerSRFWall SRFSimpleFoam vela 20 Urel U p phi k omega nut")

# SRFPimpleFoam rotor2D tutorial (60 rpm, k-epsilon, SRFFreestreamVelocity
# with UInf rotating in the frame), 20 steps with tight solvers.
crot="$WORK/rotor2DSRF"
newCase "$TUT/incompressible/SRFPimpleFoam/rotor2D" "$crot"
rm -f "$crot/Allrun" "$crot/makeMesh"
m4 "$TUT/incompressible/SRFPimpleFoam/rotor2D/system/blockMeshDict.m4" > "$crot/system/blockMeshDict"
rm -f "$crot/system/blockMeshDict.m4"
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }" "$crot/system/fvSolution"
done
for k in '"Urel.*"' '"k.*"' '"epsilon.*"'; do
    fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }" "$crot/system/fvSolution"
done
fd -entry endTime -set 0.004 "$crot/system/controlDict"
fd -entry writeInterval -set 0.004 "$crot/system/controlDict"
fd -entry writeFormat -set ascii "$crot/system/controlDict"
fd -entry writePrecision -set 15 "$crot/system/controlDict"
cases+=("rotor2DSRF SRFPimpleFoam vela 0.004 Urel U p phi k epsilon nut")

# T3A flat plate (simpleFoam tutorial) with the kOmegaSSTLM transition
# model, 10 iterations from the tutorial's initial fields (linearUpwind
# throughout). The k, omega, gammaInt and ReThetat solvers run to 1e-15:
# at 1e-12 the residual is dominated by the near-wall omega (about 3e6), the
# free-stream cells converge only to about 1e-8, and the intermittency
# (through sqrt(gammaInt Fonset)) grows that to 2e-6 in 10 iterations.
c25="$WORK/T3A"
newCase "$TUT/incompressible/simpleFoam/T3A" "$c25"
fd -entry functions -remove "$c25/system/controlDict" || true
tight "$c25" '"(U|k|omega|gammaInt|ReThetat)"'
fd -entry 'solvers/"(U|k|omega|gammaInt|ReThetat)"/tolerance' -set 1e-15 "$c25/system/fvSolution"
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 20000; }" "$c25/system/fvSolution"
fd -entry SIMPLE/residualControl -remove "$c25/system/fvSolution"
fd -entry endTime -set 10 "$c25/system/controlDict"
fd -entry writeInterval -set 10 "$c25/system/controlDict"
cases+=("T3A simpleFoam velaSimple 10 U p phi k omega nut ReThetat gammaInt")

# --- 0.2 boundary conditions and schemes --------------------------------------
# Each case switches a validated case to the new conditions or schemes and is
# compared at the same tight tolerance (with its must-fail control).

# pitzDaily k-epsilon (from the non-uniform start): flow-rate inlet with a
# Function1 table (the steady "time" is the iteration), total-pressure outlet
# with pressureInletOutletVelocity, and turbulence inlet conditions.
c11="$WORK/pitzDailyInletOutletBCs"
newCase "$c4" "$c11"
bc "$c11" U inlet "type flowRateInletVelocity; volumetricFlowRate table ((0 2.0e-4) (6 2.54e-4)); value uniform (10 0 0);"
bc "$c11" U outlet "type pressureInletOutletVelocity; value uniform (0 0 0);"
bc "$c11" p outlet "type totalPressure; p0 uniform 0; value uniform 0;"
bc "$c11" k inlet "type turbulentIntensityKineticEnergyInlet; intensity 0.05; value uniform 0.375;"
bc "$c11" epsilon inlet "type turbulentMixingLengthDissipationRateInlet; mixingLength 0.005; value uniform 14.855;"
cases+=("pitzDailyInletOutletBCs simpleFoam velaSimple 10 U p phi k epsilon nut")

# pitzDaily k-omega SST: surface-normal inlet with a ramp and a fixedMean
# outlet pressure; then the frequency inlet, the intensity inlet and a scalar
# freestream outlet for k. Two cases of 6 iterations: together the ramped
# inlet velocity and the intensity inlet amplify round-off in nut near the
# walls beyond the 1e-6 gate (each alone stays below 1e-7).
c12="$WORK/pitzDailyKOmegaSSTInletRamp"
newCase "$c7" "$c12"
bc "$c12" U inlet "type surfaceNormalFixedValue; refValue uniform -10; ramp table ((0 0.5) (5 1)); value uniform (10 0 0);"
bc "$c12" p outlet "type fixedMean; meanValue constant 0; value uniform 0;"
c12b="$WORK/pitzDailyKOmegaSSTTurbulenceInlets"
newCase "$c7" "$c12b"
bc "$c12b" k inlet "type turbulentIntensityKineticEnergyInlet; intensity 0.05; value uniform 0.375;"
bc "$c12b" k outlet "type freestream; freestreamValue uniform 0.375; value uniform 0.375;"
bc "$c12b" omega inlet "type turbulentMixingLengthFrequencyInlet; mixingLength 0.005; value uniform 440.15;"
for cc in "$c12" "$c12b"; do
    fd -entry endTime -set 6 "$cc/system/controlDict"
    fd -entry writeInterval -set 6 "$cc/system/controlDict"
    cases+=("$(basename "$cc") simpleFoam velaSimple 6 U p phi k omega nut")
done

# Cavity lid driven by uniformFixedValue with a vector table (PISO).
c13="$WORK/cavityUniformFixedValue"
newCase "$c" "$c13"
bc "$c13" U movingWall "type uniformFixedValue; uniformValue table ((0 (0 0 0)) (0.25 (1 0 0))); value uniform (0 0 0);"
cases+=("cavityUniformFixedValue pimpleFoam velaPimple 0.5 U p phi")

# Laminar pitzDaily with the vanAlbada, linearUpwindV and limitedLinearV
# convection schemes for U. From a developed state (5 OpenFOAM iterations
# with the tutorial scheme) and over 5 iterations only: limited schemes
# switch on round-off where the flow is nearly uniform, and the differences
# then grow by a factor of about 3 per iteration in either code.
c14s="$WORK/pitzDailyLaminarStart"
newCase "$c3" "$c14s"
fd -entry endTime -set 5 "$c14s/system/controlDict"
fd -entry writeInterval -set 5 "$c14s/system/controlDict"
(cd "$c14s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyLaminarStart: simpleFoam failed"; tail "$c14s/log.simpleFoam"; exit 1; }
for scheme in vanAlbada "linearUpwindV grad(U)" "limitedLinearV 1"; do
    n=pitzDailyScheme_${scheme%% *}
    cs="$WORK/$n"
    newCase "$c14s" "$cs"
    rm -rf "$cs/0" && cp -r "$c14s/5" "$cs/0" && rm -rf "$cs/0/uniform"
    fd -entry "divSchemes/div(phi,U)" -set "bounded Gauss $scheme" "$cs/system/fvSchemes"
    cases+=("$n simpleFoam velaSimple 5 U p phi")
done

# Axisymmetric laminar pipe flow on a 5-degree wedge, fixedMean outlet.
c15="$WORK/wedgePipe"
newCase "$c3" "$c15"
rm -rf "$c15/0" && mkdir -p "$c15/0"
fd -entry nu -set 1e-4 "$c15/constant/transportProperties"
fd -entry endTime -set 30 "$c15/system/controlDict"
fd -entry writeInterval -set 30 "$c15/system/controlDict"
fd -entry SIMPLE/residualControl -remove "$c15/system/fvSolution"
cat > "$c15/system/blockMeshDict" <<'MESH'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
// Pipe of radius 0.01 and length 0.1 along x; wedge of +-2.5 degrees about x.
scale 1;
vertices
(
    (0   0 0) (0.1 0 0) (0.1 0.0099904822 -0.0004361939) (0 0.0099904822 -0.0004361939)
    (0   0 0) (0.1 0 0) (0.1 0.0099904822  0.0004361939) (0 0.0099904822  0.0004361939)
);
blocks ( hex (0 1 2 3 4 5 6 7) (40 12 1) simpleGrading (1 0.5 1) );
edges ();
boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    wall   { type wall;  faces ((3 7 6 2)); }
    front  { type wedge; faces ((0 3 2 1)); }
    back   { type wedge; faces ((4 5 6 7)); }
    axis   { type empty; faces ((0 1 5 4)); }
);
MESH
cat > "$c15/0/U" <<'FIELD'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0.1 0 0);
boundaryField
{
    inlet  { type fixedValue; value uniform (0.1 0 0); }
    outlet { type zeroGradient; }
    wall   { type noSlip; }
    front  { type wedge; }
    back   { type wedge; }
    axis   { type empty; }
}
FIELD
cat > "$c15/0/p" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet  { type zeroGradient; }
    outlet { type fixedMean; meanValue constant 0; value uniform 0; }
    wall   { type zeroGradient; }
    front  { type wedge; }
    back   { type wedge; }
    axis   { type empty; }
}
FIELD
cases+=("wedgePipe simpleFoam velaSimple 30 U p phi")

# --- 0.3 coupled patches -------------------------------------------------------
source "$HERE/cyclic_cases.sh"
cyclicCases "$WORK"
cases+=("channelCyclic pimpleFoam velaPimple 0.1 U p phi")
cases+=("ductCyclicKOmegaSST simpleFoam velaSimple 20 U p phi k omega nut")
cases+=("ductCyclicKEpsilon simpleFoam velaSimple 20 U p phi k epsilon nut")
# Generalised-Newtonian (strain-rate dependent) viscosity: laminar
# pitzDaily with a shear-thinning CrossPowerLaw fluid (simpleFoam), and the
# cavity with HerschelBulkley, BirdCarreau and Casson fluids (pimpleFoam).
# The controls perturb nu0 (Casson: m).
nonNewtonian() {  # case model coefficients...
    local c=$1 model=$2; shift 2
    fd -entry nu -remove "$c/constant/transportProperties"
    fd -entry transportModel -set "$model" "$c/constant/transportProperties"
    fd -entry "${model}Coeffs" -add "{ $* }" "$c/constant/transportProperties"
}
c="$WORK/pitzDailyCrossPowerLaw"
newCase "$c3" "$c"
nonNewtonian "$c" CrossPowerLaw "nu0 [0 2 -1 0 0 0 0] 1e-2; nuInf [0 2 -1 0 0 0 0] 1e-4; m [0 0 1 0 0 0 0] 0.01; n [0 0 0 0 0 0 0] 1;"
cases+=("pitzDailyCrossPowerLaw simpleFoam velaSimple 50 U p phi")
c="$WORK/cavityHerschelBulkley"
newCase "$WORK/cavity" "$c"
nonNewtonian "$c" HerschelBulkley "k 0.005; n 0.8; tau0 0.002; nu0 0.02;"
cases+=("cavityHerschelBulkley pimpleFoam velaPimple 0.5 U p phi")
controlNu[cavityHerschelBulkley]=1.01  # nu0 caps nu only where the strain rate is low
c="$WORK/cavityBirdCarreau"
newCase "$WORK/cavity" "$c"
nonNewtonian "$c" BirdCarreau "nu0 0.05; nuInf 0.01; k 0.5; n 0.5; a 2.5;"
cases+=("cavityBirdCarreau pimpleFoam velaPimple 0.5 U p phi nu")
# Casson (v1912 reads nuMin and nuMax at construction; nuMin_ and nuMax_ only
# when transportProperties is re-read at run time, which this case never does).
c="$WORK/cavityCasson"
newCase "$WORK/cavity" "$c"
nonNewtonian "$c" Casson "m 0.01; tau0 0.002; nuMin 0.005; nuMax 0.05;"
cases+=("cavityCasson pimpleFoam velaPimple 0.5 U p phi nu")
# Arrhenius temperature-dependent viscosity (nu *= exp(-alpha (T - Talpha)))
# on the cavity: T from the TJunctionArrheniusBirdCarreauTransport
# tutorial's energyTransport function object (Cp, kappa and rhoInf as
# named dimensioned scalars, viscous dissipation, relaxation factor 1), a
# 350 K lid. ArrheniusBirdCarreau, and ArrheniusNewtonian: v1912's
# Newtonian correct() does nothing, so ArrheniusNewtonian multiplies the
# current nu by the factor again at every correction; Vela keeps that.
# (The tutorial itself is not compared: with its total-pressure inlet and
# adjustable time step OpenFOAM's own result moves by 5% when the pressure
# tolerance changes from 1e-12 to 1e-14.)
arrheniusCase() {  # name model "coefficients"
    local c="$WORK/$1"
    newCase "$WORK/cavity" "$c"
    fd -entry nu -remove "$c/constant/transportProperties"
    fd -entry transportModel -set "$2" "$c/constant/transportProperties"
    for e in $3; do fd -entry "${e%=*}" -add "${e#*=}" "$c/constant/transportProperties"; done
    sed -e 's/object *p;/object T;/' -e 's/\[0 2 -2 0 0 0 0\]/[0 0 0 1 0 0 0]/' -e 's/uniform 0;/uniform 300;/' \
        "$c/0/p" > "$c/0/T"
    fd -entry boundaryField/movingWall -set "{ type fixedValue; value uniform 350; }" "$c/0/T"
    fd -entry boundaryField/fixedWalls -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
    fd -entry "divSchemes/div(phi,T)" -add "Gauss linear" "$c/system/fvSchemes"
    fd -entry solvers/T -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }' \
        "$c/system/fvSolution"
    fd -entry relaxationFactors -add '{ equations { "T.*" 1; } }' "$c/system/fvSolution"
    fd -entry functions -add '{ sTransport { type energyTransport; libs (solverFunctionObjects);
        field T; phi phi; Cp Cp [J/kg/K] 1e3; kappa kappa [W/m/K] 0.0257; rhoInf rho [kg/m^3] 1.2;
        fvOptions { viscousDissipation { type viscousDissipation; enabled true;
            viscousDissipationCoeffs { fields (T); rhoInf $....rhoInf; } } } } }' "$c/system/controlDict"
}
arrheniusCase cavityArrheniusBirdCarreau ArrheniusBirdCarreau \
    "alpha=0.02 Talpha=300 nu0=0.05 nuInf=0.01 k=0.5 n=0.5"
cases+=("cavityArrheniusBirdCarreau pimpleFoam velaPimple 0.5 U p phi T")
preload[cavityArrheniusBirdCarreau]=1  # energyTransport function object
arrheniusCase cavityArrheniusNewtonian ArrheniusNewtonian "alpha=1e-4 Talpha=300 nu=0.01"
cases+=("cavityArrheniusNewtonian pimpleFoam velaPimple 0.5 U p phi T")
preload[cavityArrheniusNewtonian]=1
# The TJunctionArrheniusBirdCarreauTransport tutorial itself at a fixed
# time step (adjustTimeStep off), 2 steps: total-pressure inlet, T from the
# energyTransport function object, and the written nu (v1912 writes a
# non-Newtonian nu at write times). The case amplifies round-off about
# 1000x per step (VelaCFD 1 vs 4 threads: 6e-14 after step 1, 1e-10 after
# step 2; OpenFOAM vs VelaCFD 2e-9 after step 2, 1e-7 after step 3), hence
# 2 steps at 1e-7 (nu x 1.001 moves U by ~1e-6).
ctja="$WORK/TJunctionArrhenius"
newCase "$TUT/incompressible/pimpleFoam/RAS/TJunctionArrheniusBirdCarreauTransport" "$ctja"
tight "$ctja" p pFinal "(U|k|epsilon|T)" "(U|k|epsilon|T)Final"
fd -entry writeControl -set timeStep "$ctja/system/controlDict"
fd -entry adjustTimeStep -set no "$ctja/system/controlDict"
fd -entry endTime -set 0.002 "$ctja/system/controlDict"
fd -entry writeInterval -set 2 "$ctja/system/controlDict"
cases+=("TJunctionArrhenius pimpleFoam velaPimple 0.002 U p phi k epsilon nut T nu")
tolerance[TJunctionArrhenius]=1e-7
preload[TJunctionArrhenius]=1  # energyTransport function object
# Maxwell viscoelastic laminar model (sigma transport, vanAlbada on a
# symmTensor, explicit div(nuM grad(U)) against the implicit laplacian of
# nu + nuM): the planarContraction tutorial (100 steps) and the
# planarPoiseuille start-up flow with its momentum source (400 steps; the
# 1D flow has p and phi at round-off level, so U and sigma are compared).
# The must-fail control scales nuM (perturb_nu.py).
maxwellCase() {  # src dst endTime
    newCase "$1" "$2"
    local c=$2
    [ -f "$c/system/controlDict.template" ] && sed "s|END_TIME|$3|" "$c/system/controlDict.template" > "$c/system/controlDict"
    [ -f "$c/constant/turbulenceProperties.template" ] &&
        sed "s|LAMINAR_MODEL|Maxwell|" "$c/constant/turbulenceProperties.template" > "$c/constant/turbulenceProperties"
    # The function objects (#includeFunc needs the case directory) are not compared.
    sed -i '/^functions/,/^}/d' "$c/system/controlDict"
    fd -entry solvers -set '{ p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } pFinal { $p; } "(U|sigma)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 5000; } "(U|sigma)Final" { $U; } }' "$c/system/fvSolution"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
}
c="$WORK/planarContractionMaxwell"
maxwellCase "$TUT/incompressible/pimpleFoam/laminar/planarContraction" "$c" 0.02
# p has a fixed outlet value: OpenFOAM never reads the reference entries.
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
cases+=("planarContractionMaxwell pimpleFoam velaPimple 0.02 U p phi sigma")
tolerance[planarContractionMaxwell]=1e-9
c="$WORK/planarPoiseuilleMaxwell"
maxwellCase "$TUT/incompressible/pimpleFoam/laminar/planarPoiseuille" "$c" 2
cases+=("planarPoiseuilleMaxwell pimpleFoam velaPimple 2 U sigma")
tolerance[planarPoiseuilleMaxwell]=1e-9
# TJunctionFan: a fan (cyclic pair with a pressure jump from a jumpTable of
# the face velocity) across part of the inlet duct, wall baffles around it
# and a fanPressure inlet (totalPressure raised by the FluxVsdP.dat fan
# curve), k-epsilon, adjustable time step, as the tutorial's Allrun builds
# it. div(phi,U) is linearUpwind: limitedLinearV makes the limiter follow the
# round-off of the near-zero transverse velocity, so even the plain T-junction
# drifts apart (1e-6 after six steps). The flow behind the fan grows any
# difference quickly, so the comparison is at 0.02 s (19 steps), where k and
# nut agree to 2e-9 and 7e-9 of their maxima (the rest to 1e-9).
c="$WORK/TJunctionFan"
newCase "$TUT/incompressible/pimpleFoam/RAS/TJunctionFan" "$c"
sed -i '/^functions/,/^}/d' "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,U)' -set 'Gauss linearUpwind grad(U)' "$c/system/fvSchemes"
fd -entry solvers -set '{ p { solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; } pFinal { $p; } "(U|k|epsilon)Final" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; } }' "$c/system/fvSolution"
# p has fixed outlet values: OpenFOAM never reads the reference entries.
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && rm -rf 0 && cp -r 0.orig 0 &&
    createBaffles -overwrite > log.createBaffles 2>&1) || { echo "TJunctionFan: setup failed"; exit 1; }
cases+=("TJunctionFan pimpleFoam velaPimple 0.02 U p phi k epsilon nut")
tolerance[TJunctionFan]=2e-8
# TJunctionSwirlFan: the same with a swirlFanVelocity U on the fan's cyclic
# pair: the velocity jumps by the tangential velocity |dp|/(rEff fanEff
# omega) about the patch centre (the fan's 100 m2/s2 pressure jump,
# rEff 5 mm, 200000 rpm: about 1 m/s of swirl).
c="$WORK/TJunctionSwirlFan"
newCase "$TUT/incompressible/pimpleFoam/RAS/TJunctionFan" "$c"
sed -i '/^functions/,/^}/d' "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,U)' -set 'Gauss linearUpwind grad(U)' "$c/system/fvSchemes"
fd -entry solvers -set '{ p { solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; } pFinal { $p; } "(U|k|epsilon)Final" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; } }' "$c/system/fvSolution"
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
fd -entry baffles/cyclicFaces/patchPairs/patchFields/U -set '{ type swirlFanVelocity; patchType cyclic; jump uniform (0 0 0); value uniform (0 0 0); rpm constant 200000; rEff 0.005; }' "$c/system/createBafflesDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && rm -rf 0 && cp -r 0.orig 0 &&
    createBaffles -overwrite > log.createBaffles 2>&1) || { echo "TJunctionSwirlFan: setup failed"; exit 1; }
cases+=("TJunctionSwirlFan pimpleFoam velaPimple 0.02 U p phi k epsilon nut")
tolerance[TJunctionSwirlFan]=2e-8

# Generalised-Newtonian fluids with turbulence models: a shear-thinning
# CrossPowerLaw fluid (nu from 1e-4 down to 1e-5) in the k-epsilon, k-omega
# SST and Spalart-Allmaras (Spalding walls) pitzDaily cases and the LES case
# with the van Driest delta (nu at the walls enters y*).
cpl="nu0 [0 2 -1 0 0 0 0] 1e-4; nuInf [0 2 -1 0 0 0 0] 1e-5; m [0 0 1 0 0 0 0] 0.01; n [0 0 0 0 0 0 0] 1;"
for nn in pitzDailyKEpsilon:10:"k epsilon nut":simpleFoam pitzDailyKOmegaSST:10:"k omega nut":simpleFoam \
    pitzDailySpalartAllmaras_nutUSpalding:6:"nuTilda nut":simpleFoam \
    pitzDailyLES_Smagorinsky_vanDriest:0.0002:"nut":pisoFoam; do
    IFS=: read -r base t extra solver <<<"$nn"
    n="${base}_CrossPowerLaw"
    newCase "$WORK/$base" "$WORK/$n"
    nonNewtonian "$WORK/$n" CrossPowerLaw "$cpl"
    vs=velaSimple; [ "$solver" = pisoFoam ] && vs=velaPimple
    cases+=("$n $solver $vs $t U p phi $extra")
done

# pipeCyclic (a 90-degree sector of a swirling pipe flow, realizableKE) with
# its sides as a rotational cyclic pair: the coupling rotates vectors, so
# the momentum components are coupled across it (OpenFOAM's segregated
# treatment). The coded swirl inlet becomes its values at the face centres;
# U, k and epsilon use (linear)upwind because the tutorial's limited schemes
# on the uniform start make the limiter depend on the sign of round-off (as
# noted for pitzDaily).
c19="$WORK/pipeCyclicRotational"
pipeCase "$c19" cyclic
cases+=("pipeCyclicRotational simpleFoam velaSimple 10 U p phi k epsilon nut")

# swirlInletVelocity on the same pipe: axial 1 m/s, a small radial inflow
# and a tangential velocity tabulated against the radius (each component
# a Function1 of the face's distance from the x axis). The tutorial's
# `cache { grad(U); }` is removed: realizableKE's constructor caches
# grad(U) with the inlet still at its file value, and v1912 reuses that
# stale gradient in the first momentum equation (changing a patch value
# does not invalidate the cache).
c19s="$WORK/pipeSwirlInlet"
pipeCase "$c19s" cyclic
fd -entry cache -remove "$c19s/system/fvSolution"
fd -entry boundaryField/inlet -set '{ type swirlInletVelocity; origin (0 0 0); axis (1 0 0); axialVelocity constant 1; radialVelocity constant -0.1; tangentialVelocity table ((0 0) (0.2 1) (0.5 1.5) (1 0.5)); value uniform (1 0 0); }' "$c19s/0/U"
cases+=("pipeSwirlInlet simpleFoam velaSimple 10 U p phi k epsilon nut")
# scaledFixedValue: the same swirl inlet as the reference condition,
# scaled by a table of the (iteration) time from 0.5 to 1.5.
c19c="$WORK/pipeScaledInlet"
pipeCase "$c19c" cyclic
fd -entry cache -remove "$c19c/system/fvSolution"
fd -entry boundaryField/inlet -set '{ type scaledFixedValue; scale table ((0 0.5) (10 1.5)); refValue { type swirlInletVelocity; origin (0 0 0); axis (1 0 0); axialVelocity constant 1; radialVelocity constant -0.1; tangentialVelocity table ((0 0) (0.2 1) (0.5 1.5) (1 0.5)); value uniform (1 0 0); } }' "$c19c/0/U"
cases+=("pipeScaledInlet simpleFoam velaSimple 10 U p phi k epsilon nut")

# Atmospheric boundary layer (the turbineSiting tutorial's conditions, as
# shipped, on a block mesh instead of its snappyHexMesh terrain):
# atmBoundaryLayerInletVelocity/K/Epsilon at the inlet, nutkAtmRoughWallFunction
# (z0 0.1) with kqR/epsilon wall functions on the rough "terrain" floor, a
# smooth "ground" floor upstream. Then a restart from OpenFOAM's time 10,
# whose fields carry the profile entries in OpenFOAM's written form
# (`z0 constant 0.1`).
abl="$WORK/atmBoundaryLayer"
rm -rf "$abl" && mkdir -p "$abl"
cp -r "$TUT/incompressible/simpleFoam/turbineSiting/system" "$TUT/incompressible/simpleFoam/turbineSiting/constant" "$abl/"
cp -r "$TUT/incompressible/simpleFoam/turbineSiting/0.orig" "$abl/0"
chmod -R u+w "$abl"
rm -rf "$abl/constant/fvOptions" "$abl/constant/triSurface" "$abl/system/snappyHexMeshDict" "$abl/system/topoSetDict" "$abl"/system/decomposeParDict*
cat > "$abl/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices (
 (0 0 935) (200 0 935) (600 0 935) (0 200 935) (200 200 935) (600 200 935)
 (0 0 1135) (200 0 1135) (600 0 1135) (0 200 1135) (200 200 1135) (600 200 1135)
);
blocks (
 hex (0 1 4 3 6 7 10 9) (8 4 12) simpleGrading (1 1 4)
 hex (1 2 5 4 7 8 11 10) (16 4 12) simpleGrading (1 1 4)
);
boundary (
 inlet { type patch; faces ((0 6 9 3)); }
 outlet { type patch; faces ((2 5 11 8)); }
 ground { type wall; faces ((0 3 4 1)); }
 terrain { type wall; faces ((1 4 5 2)); }
 top { type patch; faces ((6 7 10 9) (7 8 11 10)); }
 sides { type patch; faces ((0 1 7 6) (1 2 8 7) (3 9 10 4) (4 10 11 5)); }
);
EOF
fd -entry SIMPLE/residualControl -remove "$abl/system/fvSolution"
fd -entry startFrom -set startTime "$abl/system/controlDict"
fd -entry endTime -set 20 "$abl/system/controlDict"
fd -entry writeInterval -set 10 "$abl/system/controlDict"
fd -entry writeFormat -set ascii "$abl/system/controlDict"
tight "$abl" p U k epsilon
cases+=("atmBoundaryLayer simpleFoam velaSimple 20 U p phi k epsilon nut")
tolerance[atmBoundaryLayer]=1e-8
# nu enters only the wall functions here (nut ~ 50 nu): x1.001 moves the
# fields by ~4e-10 only.
controlNu[atmBoundaryLayer]=1.5
ablr="$WORK/atmBoundaryLayerRestart"
rm -rf "$ablr" && cp -r "$abl" "$ablr"
(cd "$ablr" && blockMesh > log.blockMesh 2>&1 && fd -entry endTime -set 10 system/controlDict &&
    simpleFoam > log.start 2>&1) || { echo "atmBoundaryLayerRestart: the OpenFOAM start run failed"; exit 1; }
rm -rf "$ablr/0"
fd -entry startFrom -set latestTime "$ablr/system/controlDict"
fd -entry endTime -set 20 "$ablr/system/controlDict"
grep -q "z0 *constant 0.1" "$ablr/10/U" || { echo "atmBoundaryLayerRestart: OpenFOAM's written z0 form changed"; exit 1; }
cases+=("atmBoundaryLayerRestart simpleFoam velaSimple 20 U p phi k epsilon nut")
tolerance[atmBoundaryLayerRestart]=1e-8
controlNu[atmBoundaryLayerRestart]=1.5

# The tutorial as it is meant to be: cyclicAMI sides, first on the original
# (matching) faces, then with the cells next to part of side1 refined
# (refineHexMesh), so the AMI weights interpolate across non-matching faces.
c20="$WORK/pipeCyclicAMI"
pipeCase "$c20" cyclicAMI
cases+=("pipeCyclicAMI simpleFoam velaSimple 10 U p phi k epsilon nut")
c21="$WORK/pipeCyclicAMIRefined"
pipeCase "$c21" cyclicAMI refine
cases+=("pipeCyclicAMIRefined simpleFoam velaSimple 10 U p phi k epsilon nut")
# fixedJumpAMI and uniformJumpAMI on p across the same AMI pair (side1 owns
# the jump; side2 takes it interpolated with the AMI weights), on the
# matching and the refined (non-matching) sides. v1912 couples these jumps
# in scalar solves only (its vector solve stops with "not implemented").
for v in "" Refined; do
    cj="$WORK/pipeFixedJumpAMI$v"
    pipeCase "$cj" cyclicAMI ${v:+refine}
    fd -entry boundaryField/side1 -set '{ type fixedJumpAMI; patchType cyclicAMI; jump uniform 0.2; value uniform 0; }' "$cj/0/p"
    fd -entry boundaryField/side2 -set '{ type fixedJumpAMI; patchType cyclicAMI; value uniform 0; }' "$cj/0/p"
    cases+=("pipeFixedJumpAMI$v simpleFoam velaSimple 10 U p phi k epsilon nut")
done
cu="$WORK/pipeUniformJumpAMI"
pipeCase "$cu" cyclicAMI refine
fd -entry boundaryField/side1 -set '{ type uniformJumpAMI; patchType cyclicAMI; jumpTable table ((0 0.1) (10 0.4)); value uniform 0; }' "$cu/0/p"
fd -entry boundaryField/side2 -set '{ type uniformJumpAMI; patchType cyclicAMI; value uniform 0; }' "$cu/0/p"
cases+=("pipeUniformJumpAMI simpleFoam velaSimple 10 U p phi k epsilon nut")

# oscillatingInletACMI2D on a static mesh (staticFvMesh instead of the
# moving inlet block): the cyclicACMI pair couples where the two sides
# overlap and the uncovered part acts as the wall patch, with face areas
# scaled by the overlap mask. Laminar and k-epsilon, 20 steps at the
# tutorial's deltaT. p uses PCG: GAMG on the first step stalls at its
# round-off floor in both codes, so its iteration paths differ.
acmiCase() {  # dst model [moving]
    local c=$1
    newCase "$TUT/incompressible/pimpleFoam/RAS/oscillatingInletACMI2D" "$c"
    [ "${3:-}" = moving ] ||
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh staticFvMesh;\n' \
            > "$c/constant/dynamicMeshDict"
    if [ "$2" = laminar ]; then fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"; fi
    cat > "$c/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "pcorr.*" { $p; }
    "(U|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    "(U|k|epsilon)Final" { $U; }
}
PIMPLE { correctPhi no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry endTime -set 0.1 "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 20 "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet -constant > log.topoSet 2>&1 &&
        createBaffles -overwrite > log.createBaffles 2>&1) || { echo "acmiCase $c: mesh generation failed"; exit 1; }
    rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
}
acmiCase "$WORK/channelACMILaminar" laminar
cases+=("channelACMILaminar pimpleFoam velaPimple 0.1 U p phi")
acmiCase "$WORK/channelACMIKEpsilon" kEpsilon
cases+=("channelACMIKEpsilon pimpleFoam velaPimple 0.1 U p phi k epsilon nut")
# The first step alone: the uncovered faces' share of the pressure matrix
# diagonal changes it by about 4e-9 (relative), which later steps diffuse.
acmiCase "$WORK/channelACMILaminarStep1" laminar
fd -entry endTime -set 0.005 "$WORK/channelACMILaminarStep1/system/controlDict"
fd -entry writeInterval -set 1 "$WORK/channelACMILaminarStep1/system/controlDict"
cases+=("channelACMILaminarStep1 pimpleFoam velaPimple 0.005 U p phi")
tolerance[channelACMILaminar]=1e-9
tolerance[channelACMILaminarStep1]=1e-9
tolerance[channelACMIKEpsilon]=1e-9
# The tutorial itself: the inlet block slides along the cyclicACMI pair
# (solidBody oscillatingLinearMotion), so the overlap, the scaled face areas
# and the wall functions' share of the uncovered faces change every step;
# the old velocity is interpolated across the pair with the new weights
# (ddtCorr). k-epsilon, 20 steps of 1e-3.
acmiCase "$WORK/oscillatingInletACMI2D" kEpsilon moving
fd -entry deltaT -set 0.001 "$WORK/oscillatingInletACMI2D/system/controlDict"
fd -entry endTime -set 0.02 "$WORK/oscillatingInletACMI2D/system/controlDict"
cases+=("oscillatingInletACMI2D pimpleFoam velaPimple 0.02 U p phi k epsilon nut meshPhi")
tolerance[oscillatingInletACMI2D]=1e-9

# oscillatingInletPeriodicAMI2D on a static mesh: the inlet block is moved
# once by the tutorial's own motion (moveDynamicMesh to t = 0.1, 0.154 m),
# so that the cyclicPeriodicAMI sides cover each other only partly and the
# neighbour side must be repeated by the cyclic period in y to cover every
# face (about half of the weight comes from the image). k-epsilon, 20 steps.
c26="$WORK/channelPeriodicAMI"
newCase "$TUT/incompressible/pimpleFoam/RAS/oscillatingInletPeriodicAMI2D" "$c26"
fd -entry adjustTimeStep -set no "$c26/system/controlDict"
fd -entry endTime -set 0.1 "$c26/system/controlDict"
fd -entry writeControl -set timeStep "$c26/system/controlDict"
fd -entry writeInterval -set 20 "$c26/system/controlDict"
fd -entry writePrecision -set 12 "$c26/system/controlDict"
(cd "$c26" && blockMesh > log.blockMesh 2>&1 && moveDynamicMesh > log.moveDynamicMesh 2>&1) ||
    { echo "channelPeriodicAMI: mesh generation failed"; exit 1; }
cp "$c26/0.1/polyMesh/points" "$c26/constant/polyMesh/points"
rm -rf "$c26/0.1" "$c26"/log.*
printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh staticFvMesh;\n' \
    > "$c26/constant/dynamicMeshDict"
cat > "$c26/system/fvSolution" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "(U|k|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    "(U|k|epsilon)Final" { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
cases+=("channelPeriodicAMI pimpleFoam velaPimple 0.1 U p phi k epsilon nut")
tolerance[channelPeriodicAMI]=1e-9

# sphereDropLayers: the compressibleInterDyMFoam sphereDrop mesh (wedge,
# split cyclicAMI) with its dynamicMotionSolverTopoFvMesh: two
# layerAdditionRemoval modifiers and displacementLayeredMotion (oneSided
# regions following the sphere). v1912 cannot run the tutorial's
# two-phase thermo, so the gate is single-phase pimpleFoam with the sphere
# prescribed (sphere_drop_pimple.py). OpenFOAM runs to 0.0025 in the
# preparation (no topology change yet); both codes then restart there and
# run 34 steps: a layer is added at the top at 0.00265 and one removed at
# the bottom at 0.0041. The mesh at 0.0042 (topology, points, points0,
# meshModifiers' oldLayerThickness) must equal OpenFOAM's.
sphereDropLayersCase() {  # dst
    local c=$1
    newCase "$TUT/multiphase/compressibleInterDyMFoam/laminar/sphereDrop" "$c"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        createPatch -overwrite > log.createPatch 2>&1 && mergeOrSplitBaffles -overwrite > log.mergeOrSplitBaffles 2>&1 &&
        rm -rf 0 && cp -r 0.orig 0 && ln -sf ../../include/meshModifiers constant/polyMesh/meshModifiers) ||
        { echo "sphereDropLayersCase $c: mesh generation failed"; exit 1; }
    python3 "$HERE/sphere_drop_pimple.py" "$c"
    fd -entry endTime -set 0.0025 "$c/system/controlDict"
    fd -entry writeInterval -set 50 "$c/system/controlDict"
    (cd "$c" && pimpleFoam > log.start 2>&1) || { echo "sphereDropLayersCase $c: start run failed"; exit 1; }
    fd -entry startFrom -set latestTime "$c/system/controlDict"
    fd -entry endTime -set 0.0042 "$c/system/controlDict"
    fd -entry writeInterval -set 84 "$c/system/controlDict"  # time index 84 = 0.0042
}
sphereDropLayersCase "$WORK/sphereDropLayers"
cases+=("sphereDropLayers pimpleFoam velaPimple 0.0042 U p phi")
tolerance[sphereDropLayers]=1e-8
layerMesh[sphereDropLayers]=1e-10

# mixerVesselAMI2D: a rotor zone turning inside a stator (solidBody
# rotatingMotion, dynamicMotionSolverFvMesh) with a sliding cyclicAMI
# between them, laminar, at the tutorial's adjustable time step (maxCo 0.5)
# to t = 0.1: the moved points, mesh fluxes (meshPhi), the AMI weights
# recomputed every step on the curved interface, correctPhi's pcorr and the
# moving rotor walls (movingWallVelocity). A second copy moves the mesh in
# every outer corrector without correctPhi.
mixerCase() {  # dst
    local c=$1
    newCase "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$c"
    (cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1) ||
        { echo "mixerCase $c: mesh generation failed"; exit 1; }
    tight "$c" p pFinal U UFinal '"pcorr.*"'
    fd -entry endTime -set 0.1 "$c/system/controlDict"
    fd -entry writeInterval -set 0.05 "$c/system/controlDict"
}
mixerCase "$WORK/mixerVesselAMI2D"
cases+=("mixerVesselAMI2D pimpleFoam velaPimple 0.1 U p phi meshPhi")
tolerance[mixerVesselAMI2D]=1e-9
mixerCase "$WORK/mixerVesselAMI2DOuter"
fd -entry PIMPLE/moveMeshOuterCorrectors -set yes "$WORK/mixerVesselAMI2DOuter/system/fvSolution"
fd -entry PIMPLE/correctPhi -set no "$WORK/mixerVesselAMI2DOuter/system/fvSolution"
cases+=("mixerVesselAMI2DOuter pimpleFoam velaPimple 0.1 U p phi meshPhi")
tolerance[mixerVesselAMI2DOuter]=1e-9
# Spinning up: rotatingMotion turns by the integral of a time-varying omega
# (OpenFOAM v1912 integrates constant, table and polynomial omegas; a table
# must cover the whole run).
mixerCase "$WORK/mixerVesselAMI2DSpinUp"
fd -entry omega -set "table ((0 0) (0.04 2) (0.1 6.2832))" "$WORK/mixerVesselAMI2DSpinUp/constant/dynamicMeshDict"
cases+=("mixerVesselAMI2DSpinUp pimpleFoam velaPimple 0.1 U p phi meshPhi")
tolerance[mixerVesselAMI2DSpinUp]=1e-9
mixerCase "$WORK/mixerVesselAMI2DPolynomial"
fd -entry omega -set "polynomial ((1 0) (40 1.5))" "$WORK/mixerVesselAMI2DPolynomial/constant/dynamicMeshDict"
cases+=("mixerVesselAMI2DPolynomial pimpleFoam velaPimple 0.1 U p phi meshPhi")
tolerance[mixerVesselAMI2DPolynomial]=1e-9
# correctPhi solves pcorr with pcorr.select(finalNonOrthogonalIter()): with
# no non-orthogonal correctors that is pcorrFinal. Here pcorr is loose and
# pcorrFinal tight, so the solve with the pcorr settings is far off.
mixerCase "$WORK/mixerVesselAMI2DPcorrFinal"
for k in p pFinal pcorrFinal; do
    fd -entry "solvers/$k" -set "{ solver GAMG; smoother GaussSeidel; cacheAgglomeration no; tolerance 1e-12; relTol 0; maxIter 5000; }" \
        "$WORK/mixerVesselAMI2DPcorrFinal/system/fvSolution"
done
fd -entry solvers/pcorr -set "{ solver GAMG; smoother GaussSeidel; cacheAgglomeration no; tolerance 1e-3; relTol 0.5; }" \
    "$WORK/mixerVesselAMI2DPcorrFinal/system/fvSolution"
cases+=("mixerVesselAMI2DPcorrFinal pimpleFoam velaPimple 0.1 U p phi meshPhi")
tolerance[mixerVesselAMI2DPcorrFinal]=1e-9
# simpleRotor (overPimpleDyMFoam): a rotor mesh turning over a background
# mesh, coupled by overset interpolation (inverseDistance stencil recomputed
# every step: holes under the rotor blade, interpolated fringes, donors),
# the overset rows in the pressure matrix, cellMask/faceMask flux masking and
# OpenFOAM's interpolation of every created field (A, H, rAU, grad(U), the
# Courant sum). The tutorial's adjustable time step to t = 0.1 (about 200
# steps, 1.5 turns); cellTypes and the time steps must match exactly.
c=$WORK/simpleRotor
newCase "$TUT/incompressible/overPimpleDyMFoam/simpleRotor" "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.box 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "simpleRotor: mesh preparation failed"; exit 1; }
tight "$c" p pFinal
# The overset rows make the pressure matrix asymmetric, and VelaCFD's DILU
# is multicolour (OpenFOAM's is sequential): solve to 1e-14 so that the
# iteration paths do not show.
for k in p pFinal; do fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"; done
fd -entry libs -remove "$c/system/controlDict"  # OpenFOAM libraries (-strict reports them)
fd -entry DT -remove "$c/constant/transportProperties"  # unused by the solver
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
cases+=("simpleRotor overPimpleDyMFoam vela 0.1 U p phi Uf meshPhi cellTypes")
tolerance[simpleRotor]=1e-9
# heatTransfer (overLaplacianDyMFoam): T diffusing across a block mesh that
# slides over a background mesh (displacementLaplacian with an overset
# patch override, uniformFixedValue table), the stencil rebuilt and T
# interpolated every step, the overset rows in T's matrix, grad(T) written.
c=$WORK/overLaplacianHeatTransfer
newCase "$TUT/basic/overLaplacianDyMFoam/heatTransfer" "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.box 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "overLaplacianHeatTransfer: mesh preparation failed"; exit 1; }
for k in T cellDisplacement; do
    fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
done
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
fd -entry libs -remove "$c/system/controlDict"  # OpenFOAM libraries (-strict reports them)
fd -entry oversetInterpolationSuppresed -remove "$c/system/fvSchemes"  # misspelt, unused by v1912 too
fd -entry displacementLaplacianCoeffs/diffusivity -set uniform "$c/constant/dynamicMeshDict"  # "uniform 1": 1 is ignored
for k in transportModel nu CrossPowerLawCoeffs BirdCarreauCoeffs; do
    fd -entry "$k" -remove "$c/constant/transportProperties"  # unused by the solver
done
cases+=("overLaplacianHeatTransfer overLaplacianDyMFoam vela 1 T gradTx gradTy cellDisplacement meshPhi cellTypes")
tolerance[overLaplacianHeatTransfer]=1e-10
# twoSimpleRotors (overPimpleDyMFoam): two rotors turning in opposite
# directions over a background mesh and over each other, with the
# cellVolumeWeight stencil (donors are the overlapping cells of the other
# zones, weighted by the overlap volume of their tet decompositions; holes
# where a cell overlaps a wall cell of another zone) recomputed every step.
c=$WORK/twoSimpleRotors
newCase "$TUT/incompressible/overPimpleDyMFoam/twoSimpleRotors" "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.box 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "twoSimpleRotors: mesh preparation failed"; exit 1; }
fd -entry solvers -set "{ p { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    pFinal { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; } }" "$c/system/fvSolution"
fd -entry functions -remove "$c/system/controlDict"
fd -entry libs -remove "$c/system/controlDict"
fd -entry DebugSwitches -remove "$c/system/controlDict"
fd -entry DT -remove "$c/constant/transportProperties"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
cases+=("twoSimpleRotors overPimpleDyMFoam vela 0.01 U p phi Uf meshPhi cellTypes")
tolerance[twoSimpleRotors]=1e-9
# The overPimpleDyMFoam cylinder tutorial: a static cylinder mesh merged into
# a background mesh, kEpsilon (k, epsilon and nut interpolated with the other
# fields at every mesh update, nut also at validate), oversetAdjustPhi on the
# fringe fluxes and a displacementLaplacian motion solver that leaves the
# points in place. To t = 1 (200 steps): past it vortex shedding sets in and
# amplifies round-off (OpenFOAM against itself with the p tolerance at 1e-13
# instead of 1e-14 differs by 1e-3 at t = 1.5).
c0=$WORK/overCylinder.mesh
newCase "$TUT/incompressible/overPimpleDyMFoam/cylinder" "$c0"
c=$WORK/overCylinder
newCase "$c0/cylinderAndBackground" "$c"
(cd "$c0/cylinderMesh" && extrudeMesh > log.extrudeMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1 &&
    cd "$c" && blockMesh > log.blockMesh 2>&1 && mergeMeshes . "$c0/cylinderMesh" -overwrite > log.mergeMeshes 2>&1 &&
    topoSet > log.topoSet 2>&1 && rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "overCylinder: mesh preparation failed"; exit 1; }
tight "$c" p pFinal
for k in p pFinal; do fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"; done
fd -entry 'solvers/"(U|k|epsilon|omega)"' -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }" "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|epsilon|omega)Final"' -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }" "$c/system/fvSolution"
fd -entry 'solvers/cellDisplacement/tolerance' -set 1e-14 "$c/system/fvSolution"
fd -entry solvers/pcorr -remove "$c/system/fvSolution"       # correctPhi is off
fd -entry solvers/pcorrFinal -remove "$c/system/fvSolution"
fd -entry libs -remove "$c/system/controlDict"
fd -entry DT -remove "$c/constant/transportProperties"
# "uniform 1": OpenFOAM reads "uniform" and ignores the rest (VelaCFD says so,
# which -strict refuses).
fd -entry displacementLaplacianCoeffs/diffusivity -set uniform "$c/constant/dynamicMeshDict"
fd -entry endTime -set 1 "$c/system/controlDict"
fd -entry writeInterval -set 100 "$c/system/controlDict"
cases+=("overCylinder overPimpleDyMFoam vela 1 U p phi Uf k epsilon nut cellTypes")
tolerance[overCylinder]=1e-9
# overSimpleFoam on the aeroFoil tutorial: an aerofoil mesh merged into a
# background mesh, kEpsilon, a stencil computed once at start-up, hole cells
# whose pressure rows have a zero diagonal (rAUf is masked), which OpenFOAM's
# normalisation walks out from their neighbours. Five SIMPLE iterations with
# the solvers converged to 1e-14: the start-up transient amplifies round-off
# tenfold per iteration (OpenFOAM against itself with p solved to 1e-13
# instead of 1e-14 already differs by 1e-10 at iteration 5).
c0=$WORK/overAeroFoil.mesh
newCase "$TUT/incompressible/overSimpleFoam/aeroFoil" "$c0"
c=$WORK/overAeroFoil
(cd "$c0/aeroFoil_snappyHexMesh" && blockMesh > log.blockMesh 2>&1 && snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 &&
    cd "$c0/aeroFoil_overset" && extrudeMesh > log.extrudeMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1 &&
    cd "$c0/background_snappyHexMesh" && blockMesh > log.blockMesh 2>&1 && snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 &&
    cd "$c0/background_overset" && extrudeMesh > log.extrudeMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1 &&
    mergeMeshes . ../aeroFoil_overset -overwrite > log.mergeMeshes 2>&1 && topoSet > log.topoSet 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "overAeroFoil: mesh preparation failed"; exit 1; }
newCase "$c0/background_overset" "$c"
fd -entry solvers/p -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 3000; }" "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|omega|epsilon)"' -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 3000; }" "$c/system/fvSolution"
fd -entry solvers/cellDisplacement/tolerance -set 1e-14 "$c/system/fvSolution"
for k in pcorr yPsi; do fd -entry "solvers/$k" -remove "$c/system/fvSolution"; done
for k in nOuterCorrectors nCorrectors; do fd -entry "SIMPLE/$k" -remove "$c/system/fvSolution"; done  # not read by SIMPLE
fd -entry libs -remove "$c/system/controlDict"
fd -entry DT -remove "$c/constant/transportProperties"
fd -entry displacementLaplacianCoeffs/diffusivity -set uniform "$c/constant/dynamicMeshDict"
fd -entry writePrecision -set 15 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
cases+=("overAeroFoil overSimpleFoam vela 5 U p phi k epsilon nut cellTypes")
tolerance[overAeroFoil]=1e-8

# kOmegaSST on the rotating mixer: the wall distance and the near-wall
# distances follow the mesh (500 steps; without the update nut is off by
# 5e-7). The fixed step keeps the turbulent run away from its stability
# limit, where round-off grows.
c=$WORK/mixerVesselAMI2DkOmegaSST
mixerCase "$c"
sed -e 's/epsilonWallFunction/omegaWallFunction/; s/object      epsilon;/object      omega;/' \
    -e 's/\[0 2 -3 0 0 0 0\]/[0 0 -1 0 0 0 0]/; s/uniform 20;/uniform 222;/' "$c/0/epsilon" > "$c/0/omega"
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
fd -entry RAS -set "{ RASModel kOmegaSST; turbulence on; printCoeffs on; }" "$c/constant/turbulenceProperties"
for f in k omega; do fd -entry "divSchemes/div(phi,$f)" -set "Gauss upwind" "$c/system/fvSchemes"; done
fd -entry wallDist -set "{ method meshWave; }" "$c/system/fvSchemes"
fd -entry 'solvers/"(k|omega)(|Final)"' -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 1000; }" "$c/system/fvSolution"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 2e-4 "$c/system/controlDict"
cases+=("mixerVesselAMI2DkOmegaSST pimpleFoam velaPimple 0.1 U p phi k omega nut")
tolerance[mixerVesselAMI2DkOmegaSST]=1e-9
# rotatingWallVelocity on the static mixer (kEpsilon, wall functions).
c=$WORK/mixerVesselAMI2DRotatingWall
mixerCase "$c"
rm "$c/constant/dynamicMeshDict"
bc "$c" U rotor "type rotatingWallVelocity; origin (0 0 0); axis (0 0 1); omega 6.2832; value uniform (0 0 0);"
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
fd -entry RAS -set "{ RASModel kEpsilon; turbulence on; printCoeffs on; }" "$c/constant/turbulenceProperties"
for f in k epsilon; do fd -entry "divSchemes/div(phi,$f)" -set "Gauss upwind" "$c/system/fvSchemes"; done
fd -entry 'solvers/"(k|epsilon)(|Final)"' -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 1000; }" "$c/system/fvSolution"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 2e-4 "$c/system/controlDict"
cases+=("mixerVesselAMI2DRotatingWall pimpleFoam velaPimple 0.1 U p phi k epsilon nut")
tolerance[mixerVesselAMI2DRotatingWall]=1e-9
# Rotor/stator annular sector (periodic_sector.py): a rotational
# cyclicPeriodicAMI between a 20-degree stator block and a rotor block
# turned by 7 degrees, so the rotor face covers the stator face only with
# its periodic images (OpenFOAM's image search: the side that moves, the
# turn-back on no gain, the stored nTransforms). Laminar, swirl from the
# rotor walls; the static case uses rotatingWallVelocity, the moving one
# turns the rotor (solidBody) by 52 degrees over 20 steps, so that the
# images and nTransforms change while it turns.
sectorCase() {  # dst moving(0|1)
    local c=$1 moving=$2 H='FoamFile { version 2.0; format ascii; class'
    rm -rf "${c:?}"
    python3 "$HERE/periodic_sector.py" "$c" 7 "$([ "$moving" = 1 ] && echo rotor || echo rotorBlock)"
    mkdir -p "$c/0" "$c/constant"
    cat > "$c/system/controlDict" <<EOF
$H dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.2; deltaT 0.01;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    cat > "$c/system/fvSchemes" <<EOF
$H dictionary; object fvSchemes; }
ddtSchemes { default Euler; } gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<EOF
$H dictionary; object fvSolution; }
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "U(|Final)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 1000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; }
EOF
    printf "%s\n" "$H dictionary; object transportProperties; }" "transportModel Newtonian;" "nu 0.01;" > "$c/constant/transportProperties"
    echo "$H dictionary; object turbulenceProperties; } simulationType laminar;" > "$c/constant/turbulenceProperties"
    local rw
    if [ "$moving" = 1 ]; then
        echo "$H dictionary; object dynamicMeshDict; } dynamicFvMesh dynamicMotionSolverFvMesh; motionSolverLibs (fvMotionSolvers); solver solidBody; solidBodyCoeffs { cellZone rotor; solidBodyMotionFunction rotatingMotion; rotatingMotionCoeffs { origin (0 0 0); axis (1 0 0); omega 4.5; } }" > "$c/constant/dynamicMeshDict"
        rw="type movingWallVelocity; value uniform (0 0 0);"
    else
        echo "$H dictionary; object dynamicMeshDict; } dynamicFvMesh staticFvMesh;" > "$c/constant/dynamicMeshDict"
        rw="type rotatingWallVelocity; origin (0 0 0); axis (1 0 0); omega 2; value uniform (0 0 0);"
    fi
    cat > "$c/0/U" <<EOF
$H volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    statorWalls { type noSlip; }
    rotorWalls { $rw }
    "cyc.*" { type cyclic; }
    "ami.*" { type cyclicAMI; }
}
EOF
    cat > "$c/0/p" <<EOF
$H volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    ".*Walls" { type zeroGradient; }
    "cyc.*" { type cyclic; }
    "ami.*" { type cyclicAMI; }
}
EOF
}
sectorCase "$WORK/sectorPeriodicAMI" 0
cases+=("sectorPeriodicAMI pimpleFoam velaPimple 0.2 U p phi")
tolerance[sectorPeriodicAMI]=1e-9
sectorCase "$WORK/sectorPeriodicAMIRotating" 1
cases+=("sectorPeriodicAMIRotating pimpleFoam velaPimple 0.2 U p phi meshPhi")
tolerance[sectorPeriodicAMIRotating]=1e-9
# annularCombustorTurbine's mesh (rotational cyclicSlip sides, a
# cyclicPeriodicAMI baffle pair), built without the snappyHexMesh surface
# refinement and scaled to millimetres, as a laminar pimpleFoam case with
# the turbine zone turning (solidBody). The split baffle shares its rim
# points, so the stator cells on the rim shear as the zone turns, and one
# face pyramid turns inside out after 34 steps (v1912 then counts it
# negatively in the cell centre).
c=$WORK/annularCombustorTurbine
newCase "$TUT/combustion/XiDyMFoam/annularCombustorTurbine" "$c"
sed -i 's/level (1 1);/level (0 0);/' "$c/system/snappyHexMeshDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1 &&
    createPatch -dict system/createPatchDict.cyclic -overwrite > log.createPatch.cyclic 2>&1 &&
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 && rm -rf 0 &&
    createPatch -dict system/createPatchDict.ami -overwrite > log.createPatch.ami 2>&1 &&
    transformPoints -scale '(0.0001 0.0001 0.0001)' > log.transformPoints 2>&1 &&
    mergeOrSplitBaffles -split -overwrite > log.mergeOrSplitBaffles 2>&1) ||
    { echo "annularCombustorTurbine: mesh generation failed"; exit 1; }
rm -rf "$c"/0.orig "$c"/log.* "$c"/constant/{thermophysicalProperties*,combustionProperties,g,turbulenceProperties,dynamicMeshDict}
mkdir -p "$c/0"
H='FoamFile { version 2.0; format ascii; class'
cat > "$c/system/controlDict" <<EOF
$H dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 8e-05; deltaT 2e-06;
writeControl timeStep; writeInterval 20; writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
cat > "$c/system/fvSchemes" <<EOF
$H dictionary; object fvSchemes; }
ddtSchemes { default Euler; } gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss limitedLinearV 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited corrected 0.33; } interpolationSchemes { default linear; }
snGradSchemes { default limited corrected 0.33; }
EOF
cat > "$c/system/fvSolution" <<EOF
$H dictionary; object fvSolution; }
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 2000; }
    "U(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; momentumPredictor yes; }
EOF
printf "%s\n" "$H dictionary; object transportProperties; }" "transportModel Newtonian;" "nu 1e-5;" > "$c/constant/transportProperties"
echo "$H dictionary; object turbulenceProperties; } simulationType laminar;" > "$c/constant/turbulenceProperties"
echo "$H dictionary; object dynamicMeshDict; } dynamicFvMesh dynamicMotionSolverFvMesh; motionSolverLibs (fvMotionSolvers); solver solidBody; solidBodyCoeffs { cellZone rotating; solidBodyMotionFunction rotatingMotion; rotatingMotionCoeffs { origin (0 0 0); axis (1 0 0); omega 2500; } }" > "$c/constant/dynamicMeshDict"
cat > "$c/0/U" <<EOF
$H volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet { type fixedValue; value uniform (40 0 5); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    "blade.*" { type movingWallVelocity; value uniform (0 0 0); }
}
EOF
cat > "$c/0/p" <<EOF
$H volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    "(walls|blade.*)" { type zeroGradient; }
}
EOF
cases+=("annularCombustorTurbine pimpleFoam velaPimple 8e-05 U p phi meshPhi")
tolerance[annularCombustorTurbine]=1e-9
# movingCone: a cone pushed through a wedge (axisymmetric) mesh, with the
# points moved by velocityComponentLaplacian (directional diffusivity, the
# cellMotionUx solve, inverse-distance point interpolation, the wedge point
# correction) and correctPhi, 20 steps. The wedge patch transforms follow
# the moved points.
c=$WORK/movingCone
newCase "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$c"
tight "$c" p pFinal U UFinal '"pcorr.*"' cellMotionUx
fd -entry functions -remove "$c/system/controlDict" || true
fd -entry endTime -set 1e-4 "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
cases+=("movingCone pimpleFoam velaPimple 0.0001 U p phi meshPhi cellMotionUx pointMotionUx")
tolerance[movingCone]=1e-8
# The same with Gauss pointLinear gradients: the point interpolation
# weights follow the moved points.
c=$WORK/movingConePointLinear
newCase "$WORK/movingCone" "$c"
fd -entry gradSchemes/default -set "Gauss pointLinear" "$c/system/fvSchemes"
cases+=("movingConePointLinear pimpleFoam velaPimple 0.0001 U p phi")
tolerance[movingConePointLinear]=1e-8
# The same with backward ddt, 3 steps: movingWallVelocity's normal
# velocity is fvc::meshPhi(U), backward's (1 + c) meshPhi - c meshPhi_0
# from the second step.
c=$WORK/movingConeBackward
newCase "$WORK/movingCone" "$c"
fd -entry ddtSchemes/default -set backward "$c/system/fvSchemes"
fd -entry endTime -set 1.5e-5 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
cases+=("movingConeBackward pimpleFoam velaPimple 1.5e-05 U p phi meshPhi cellMotionUx pointMotionUx")
tolerance[movingConeBackward]=1e-8
# The same with Gauss pointLinear gradients: the point interpolation
# weights follow the moved points.
c=$WORK/movingConePointLinear
newCase "$WORK/movingCone" "$c"
fd -entry gradSchemes/default -set "Gauss pointLinear" "$c/system/fvSchemes"
cases+=("movingConePointLinear pimpleFoam velaPimple 0.0001 U p phi")
tolerance[movingConePointLinear]=1e-8
# moveDynamicMesh (the mesh motion alone, no flow) on the same case: the
# motion solver's non-Final settings, meshPhi, the points. (Its must-fail
# control scales the directional diffusivity.)
c=$WORK/movingConeMoveDynamicMesh
newCase "$WORK/movingCone" "$c"
fd -entry application -set moveDynamicMesh "$c/system/controlDict"
for k in p pFinal U UFinal '"pcorr.*"'; do fd -entry "solvers/$k" -remove "$c/system/fvSolution"; done
cases+=("movingConeMoveDynamicMesh moveDynamicMesh velaPimple 0.0001 meshPhi cellMotionUx pointMotionUx")
tolerance[movingConeMoveDynamicMesh]=1e-10
# moveMesh (the motionSolver of dynamicMeshDict alone) on the same case,
# with dynamicFvMesh set to staticFvMesh, which moveMesh does not read.
c=$WORK/movingConeMoveMesh
newCase "$WORK/movingConeMoveDynamicMesh" "$c"
fd -entry application -set moveMesh "$c/system/controlDict"
fd -entry dynamicFvMesh -set staticFvMesh "$c/constant/dynamicMeshDict"
cases+=("movingConeMoveMesh moveMesh velaPimple 0.0001 meshPhi cellMotionUx pointMotionUx")
tolerance[movingConeMoveMesh]=1e-10
# The relativeMotion tutorial (box2D, moveDynamicMesh): a solid-body rotor
# zone and, inside it, a dualWing zone moved by solidBodyDisplacementLaplacian
# (multiMotion) with the wing2 points turned by solidBodyMotionDisplacement.
# The motion fields override the dualWing cyclicAMI pair with plain
# conditions (patchType cyclicAMI): v1912 then solves across those faces
# as a boundary that keeps the coupled delta, while the gradient in the
# non-orthogonal correction and the diffusivity still interpolate across
# the sliding interface. The tutorial's `inverseDistance (wing2)` puts
# 1/SMALL on the wing2 faces, which leaves the solve ill-conditioned
# (OpenFOAM's own PCG and PBiCGStab answers differ by 3e-7): the gate uses
# inverseFaceDistance, which crosses the same interface. 5 steps.
rmp="$WORK/relativeMotionPrep"
rm -rf "$rmp"
cp -r "$TUT/mesh/moveDynamicMesh/relativeMotion" "$rmp"
chmod -R u+w "$rmp"
(cd "$rmp/box_snappyHexMesh" && blockMesh > log.blockMesh 2>&1 && snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 &&
    renumberMesh -overwrite > log.renumberMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1) &&
    (cd "$rmp/box2D_moveDynamicMesh" && extrudeMesh > log.extrudeMesh 2>&1) ||
    { echo "relativeMotion: mesh generation failed"; exit 1; }
c=$WORK/relativeMotion
newCase "$rmp/box2D_moveDynamicMesh" "$c"
cp -r "$c/0.orig" "$c/0"
sed -i 's/inverseDistance (wing2)/inverseFaceDistance (wing2)/' "$c/constant/dynamicMeshDict"
# PCG to round-off: the tutorial's GAMG stops at its tolerance (1e-12
# would leave 7e-9 of the displacement).
fd -entry 'solvers/"cellDisplacement.*"' -set \
    '{ solver PCG; preconditioner DIC; tolerance 1e-30; relTol 0; maxIter 4000; }' "$c/system/fvSolution"
fd -entry writePrecision -set 16 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
cases+=("relativeMotion moveDynamicMesh velaPimple 0.01 meshPhi cellDisplacement pointDisplacement")
tolerance[relativeMotion]=1e-12
# The SnakeRiverCanyon tutorial (moveDynamicMesh, displacementSBRStress): the
# bottom points are projected along z onto a terrain STL (surfaceDisplacement,
# fixedNormal), each step's move clipped to deltaT*velocity. The tutorial's
# `quadratic inverseDistance (minZ)` puts 1/SMALL^2 on the minZ faces and
# leaves the solve ill-conditioned (OpenFOAM's own GAMG answer is 0.36 m
# from its converged PCG one): the gate uses linear inverseDistance and a
# converged PCG. 3 steps.
c=$WORK/snakeRiverCanyon
newCase "$TUT/mesh/moveDynamicMesh/SnakeRiverCanyon" "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "snakeRiverCanyon: mesh generation failed"; exit 1; }
sed -i 's/^diffusivity .*/diffusivity inverseDistance 1(minZ);/' "$c/constant/dynamicMeshDict"
fd -entry 'solvers/"cellDisplacement.*"' -set \
    '{ solver PCG; preconditioner DIC; tolerance 1e-30; relTol 0; maxIter 3000; }' "$c/system/fvSolution"
fd -entry writePrecision -set 16 "$c/system/controlDict"
fd -entry endTime -set 3 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
cases+=("snakeRiverCanyon moveDynamicMesh velaPimple 3 meshPhi cellDisplacement pointDisplacement")
tolerance[snakeRiverCanyon]=1e-9
# Every turbulence model on a moving (deforming) mesh: a 2-D channel
# (inlet 1 m/s, nu 1e-4) whose top wall moves down at 0.05 m/s, the points
# moved by displacementLaplacian, with uniform turbulence start fields
# (tests/solvers/turbulence_fields.py: wall conditions on both walls),
# upwind transport, 20 steps. The wall distances, the LES filter widths and
# the LES filter follow the moved points; divU uses the absolute flux.
# (The movingCone tutorial is no base for this: the unresolved flow around
# its tip makes k grow without bound within a few steps, in OpenFOAM too.)
source "$HERE/deforming_channel.sh"  # deformingChannel <dst>
source "$HERE/cyclic_channel.sh"     # cyclicChannelCase <dst> <motion> <point-field>
coneTurb() {  # name simulationType "model dictionary" fields field-specs...
    local n=$1 sim=$2 dict=$3 fields=$4 c=$WORK/movingChannel$1; shift 4
    deformingChannel "$c"
    python3 "$HERE/turbulence_fields.py" "$c" "$@"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType %s;\n%s %s\n' \
        "$sim" "$sim" "$dict" > "$c/constant/turbulenceProperties"
    local f
    for f in $fields; do
        [ "$f" = nut ] && continue
        fd -entry "divSchemes/div(phi,$f)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
    done
    fd -entry "divSchemes/div(R)" -set "Gauss linear" "$c/system/fvSchemes"
    fd -entry "divSchemes/div((nu*dev2(T(grad(U)))))" -set "Gauss linear" "$c/system/fvSchemes"
    fd -entry wallDist -set "{ method meshWave; }" "$c/system/fvSchemes"
    fd -entry 'solvers/"(k|epsilon|omega|nuTilda|v2|f|phit|ReThetat|gammaInt|R|flm|fmm)(|Final)"' \
        -set "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 1000; }" "$c/system/fvSolution"
    cases+=("movingChannel$n pimpleFoam velaPimple 0.02 U p phi meshPhi $fields")
    tolerance[movingChannel$n]=1e-8
}
# The laminar channel: displacementLaplacian on a planar 2-D mesh whose
# empty patch holds both the front and the back plane (each point is held
# in the plane of its own faces).
deformingChannel "$WORK/movingChannelLaminar"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$WORK/movingChannelLaminar/constant/turbulenceProperties"
cases+=("movingChannelLaminar pimpleFoam velaPimple 0.02 U p phi meshPhi cellDisplacement pointDisplacement")
tolerance[movingChannelLaminar]=1e-9
# movingChannelMRF: the same with an MRF zone (5 rad/s about the channel's
# middle) over cells that deform with the top wall; the bottom wall inside
# the zone rotates with it, the moving top wall is a nonRotatingPatch. The
# zone's face fluxes follow the moved face centres and areas.
cp -r "$WORK/movingChannelLaminar" "$WORK/movingChannelMRF"
cat > "$WORK/movingChannelMRF/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name rotor; type cellSet; action new; source boxToCell; sourceInfo { box (0.3 -1 -1) (0.6 0.06 1); } }
 { name rotor; type cellZoneSet; action new; source setToCellZone; sourceInfo { set rotor; } }
);
EOF2
cat > "$WORK/movingChannelMRF/constant/MRFProperties" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1 { cellZone rotor; active yes; nonRotatingPatches (top); origin (0.45 0.03 0); axis (0 0 1); omega 5; }
EOF2
(cd "$WORK/movingChannelMRF" && topoSet > log.topoSet 2>&1) || { echo "movingChannelMRF: topoSet failed"; exit 1; }
cases+=("movingChannelMRF pimpleFoam velaPimple 0.02 U p phi meshPhi Uf cellDisplacement")
tolerance[movingChannelMRF]=1e-9
# movingChannelSolidBody: the same channel turned about its centre
# (solidBodyDisplacementLaplacian: rotatingMotion at 5 rad/s) while the top
# wall comes down; the points are the turned initial points plus the
# displacement.
cp -r "$WORK/movingChannelLaminar" "$WORK/movingChannelSolidBody"
cat > "$WORK/movingChannelSolidBody/constant/dynamicMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh; motionSolverLibs (fvMotionSolvers);
motionSolver solidBodyDisplacementLaplacian;
solidBodyDisplacementLaplacianCoeffs
{
    solidBodyMotionFunction rotatingMotion;
    rotatingMotionCoeffs { origin (0.5 0.05 0); axis (0 0 1); omega 5; }
    diffusivity uniform;
}
EOF2
cases+=("movingChannelSolidBody pimpleFoam velaPimple 0.02 U p phi meshPhi cellDisplacement pointDisplacement")
tolerance[movingChannelSolidBody]=1e-9
# movingChannelMulti: dynamicMultiMotionSolverFvMesh with two cellZones,
# the left half moved by displacementLaplacian (the top wall coming down),
# the right half translated down as a solid body; the points shared by both
# zones take the later solver's position. (v1912 loads the Laplacian
# solvers only through controlDict libs here.)
c=$WORK/movingChannelMulti
cp -r "$WORK/movingChannelLaminar" "$c"
cat > "$c/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name leftC; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.5 1 1); }
 { name left; type cellZoneSet; action new; source setToCellZone; set leftC; }
 { name rightC; type cellSet; action new; source boxToCell; box (0.5 -1 -1) (2 1 1); }
 { name right; type cellZoneSet; action new; source setToCellZone; set rightC; }
);
EOF2
(cd "$c" && topoSet > log.topoSet 2>&1)
echo 'libs ("libfvMotionSolvers.so");' >> "$c/system/controlDict"
cat > "$c/constant/dynamicMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMultiMotionSolverFvMesh;
dynamicMultiMotionSolverFvMeshCoeffs
{
    a { solver displacementLaplacian; cellZone left; displacementLaplacianCoeffs { diffusivity uniform; } }
    b
    {
        solver solidBody; cellZone right;
        solidBodyCoeffs { solidBodyMotionFunction linearMotion; linearMotionCoeffs { velocity (0 -0.05 0); } }
    }
}
EOF2
cases+=("movingChannelMulti pimpleFoam velaPimple 0.02 U p phi meshPhi cellDisplacement pointDisplacement")
tolerance[movingChannelMulti]=1e-9
# Laplacian mesh motion through cyclic patches: the channel made periodic
# in x, with only a section of the top wall (0.25 < x < 0.5) moving down and
# an outlet in the bottom wall (0.5 < x < 1). The points on the cyclic
# patches take their cells from both sides (without that, U differs by
# 3e-7 and the point displacement by 4e-5).
cyclicChannel() {  # name motion-solver-dictionary point-field
    cyclicChannelCase "$WORK/$1" "$2" "$3"
    local cell=cellDisplacement point=pointDisplacement
    if [ "$3" = pointMotionUy ]; then cell=cellMotionUy point=pointMotionUy; fi
    cases+=("$1 pimpleFoam velaPimple 0.02 U p phi meshPhi $cell $point")
    tolerance[$1]=1e-9
}
cyclicChannel movingChannelCyclic "motionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity uniform; }" \
    pointDisplacement
cyclicChannel movingChannelCyclicInverseVolume \
    "motionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity inverseVolume (topLeft); }" pointDisplacement
cyclicChannel movingChannelCyclicVelocity \
    "motionSolver velocityComponentLaplacian; velocityComponentLaplacianCoeffs { component y; diffusivity uniform; }" \
    pointMotionUy
kE="k:0.01:kqRWallFunction epsilon:0.1:epsilonWallFunction nut:0:nutkWallFunction"
kW="k:0.01:kqRWallFunction omega:10:omegaWallFunction nut:0:nutkWallFunction"
rasDict() { echo "{ RASModel $1; turbulence on; printCoeffs on; $2 }"; }
cube="delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; }"
lesDict() { echo "{ LESModel $1; turbulence on; printCoeffs on; $cube $2 }"; }
for m in kEpsilon RNGkEpsilon realizableKE; do coneTurb "$m" RAS "$(rasDict $m)" "k epsilon nut" $kE; done
# movingChannelCN, movingChannelkEpsilonCN: the laminar and kEpsilon
# channels with CrankNicolson 0.5 (OpenFOAM then off-centres the mesh flux
# itself, re-evaluated on every use: relative fluxes, the movingWallVelocity
# top wall, kEpsilon's absolute divU).
for n in Laminar kEpsilon; do
    rm -rf "$WORK/movingChannel${n}CN" && cp -r "$WORK/movingChannel$n" "$WORK/movingChannel${n}CN"
    fd -entry ddtSchemes/default -set "CrankNicolson 0.5" "$WORK/movingChannel${n}CN/system/fvSchemes"
done
cases+=("movingChannelLaminarCN pimpleFoam velaPimple 0.02 U p phi meshPhi cellDisplacement")
tolerance[movingChannelLaminarCN]=1e-9
cases+=("movingChannelkEpsilonCN pimpleFoam velaPimple 0.02 U p phi meshPhi k epsilon nut")
tolerance[movingChannelkEpsilonCN]=1e-8
coneTurb LaunderSharmaKE RAS "$(rasDict LaunderSharmaKE)" "k epsilon nut" \
    k:0.01:fixedValue:1e-10 epsilon:0.1:zeroGradient nut:0:nutLowReWallFunction
coneTurb v2f RAS "$(rasDict v2f)" "k epsilon v2 f nut" $kE v2:0.006:v2WallFunction f:0:fWallFunction
coneTurb kEpsilonPhitF RAS "$(rasDict kEpsilonPhitF)" "k epsilon phit f nut" $kE \
    phit:0.66:fixedValue:1e-10 f:0:fWallFunction
coneTurb kOmega RAS "$(rasDict kOmega)" "k omega nut" $kW
coneTurb kOmegaSSTSAS RAS "$(rasDict kOmegaSSTSAS "kOmegaSSTSASCoeffs { $cube }")" "k omega nut" $kW
coneTurb kOmegaSSTLM RAS "$(rasDict kOmegaSSTLM)" "k omega ReThetat gammaInt nut" $kW \
    ReThetat:160:zeroGradient gammaInt:1:zeroGradient
sa="nuTilda:4e-5:fixedValue:0 nut:0:nutUSpaldingWallFunction"
coneTurb SpalartAllmaras RAS "$(rasDict SpalartAllmaras)" "nuTilda nut" $sa
for m in LRR SSG; do
    coneTurb $m RAS "$(rasDict $m)" "R epsilon nut" R:0.0067:kqRWallFunction epsilon:0.1:epsilonWallFunction \
        nut:0:nutkWallFunction
done
for m in Smagorinsky WALE; do coneTurb $m LES "$(lesDict $m)" "nut" nut:0:nutUSpaldingWallFunction; done
for m in kEqn dynamicKEqn; do
    coneTurb $m LES "$(lesDict $m "${m}Coeffs { filter simple; }")" "k nut" k:1e-4:fixedValue:0 \
        nut:0:nutUSpaldingWallFunction
done
coneTurb dynamicLagrangian LES "$(lesDict dynamicLagrangian "dynamicLagrangianCoeffs { filter simple; }")" \
    "flm fmm nut" flm:1e-6:zeroGradient fmm:1e-4:zeroGradient nut:0:nutUSpaldingWallFunction
coneTurb DeardorffDiffStress LES "$(lesDict DeardorffDiffStress)" "R nut" R:1e-4:fixedValue:0 \
    nut:0:nutUSpaldingWallFunction
for m in SpalartAllmarasDES SpalartAllmarasDDES; do coneTurb $m LES "$(lesDict $m)" "nuTilda nut" $sa; done
iddes="delta IDDESDelta; IDDESDeltaCoeffs { hmax maxDeltaxyz; maxDeltaxyzCoeffs { deltaCoeff 1; } }"
coneTurb SpalartAllmarasIDDES LES "{ LESModel SpalartAllmarasIDDES; turbulence on; printCoeffs on; $iddes }" \
    "nuTilda nut" $sa
for m in kOmegaSSTDES kOmegaSSTDDES; do coneTurb $m LES "$(lesDict $m)" "k omega nut" $kW; done
coneTurb kOmegaSSTIDDES LES "{ LESModel kOmegaSSTIDDES; turbulence on; printCoeffs on; $iddes }" "k omega nut" $kW

# movingConeDisplacement: the same cone moved by displacementLaplacian with
# the inverseDistance diffusivity (to the cone), the point displacement
# constrained on the slip and wedge patches. The diffusivity is 1/SMALL on
# the cone faces, which makes the solver's normalised residual meaningless,
# so both codes iterate a fixed 400 times. The variants use the other
# diffusivities (each one moves the mesh differently from uniform).
movingConeDisplacement() {  # name diffusivity
    local c=$WORK/$1
    newCase "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$c"
    tight "$c" p pFinal U UFinal '"pcorr.*"'
    fd -entry functions -remove "$c/system/controlDict" || true
    fd -entry endTime -set 1e-4 "$c/system/controlDict"
    fd -entry writeInterval -set 20 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry solvers/cellMotionUx -remove "$c/system/fvSolution"
    fd -entry 'solvers/"cellDisplacement.*"' -set "{ solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 400; maxIter 400; }" "$c/system/fvSolution"
    cat > "$c/constant/dynamicMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver    displacementLaplacian;
displacementLaplacianCoeffs { diffusivity $2; }
EOF2
    rm "$c/0/pointMotionUx"
    cat > "$c/0/pointDisplacement" <<'EOF2'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (1 0 0))); }
    farFieldMoving { type slip; }
    fixedWall { type fixedValue; value uniform (0 0 0); }
    left { type fixedValue; value uniform (0 0 0); }
    farField { type slip; }
    back { type wedge; }
    front { type wedge; }
}
EOF2
    cases+=("$1 pimpleFoam velaPimple 0.0001 U p phi meshPhi cellDisplacement pointDisplacement")
    tolerance[$1]=1e-8
}
movingConeDisplacement movingConeDisplacement "inverseDistance (movingWall)"
movingConeDisplacement movingConeQuadratic "quadratic inverseDistance (movingWall)"
movingConeDisplacement movingConeExponential "exponential 2000 inverseDistance (movingWall)"
movingConeDisplacement movingConeInverseVolume "inverseVolume (movingWall)"

# skewedChannel: the deforming channel on an irregular 3-D mesh (a skewed,
# graded block with the interior points moved pseudo-randomly; walls all
# round), where OpenFOAM's face-cell and point-edge waves do not find the
# exact nearest patch face or point and the cellMotion face values differ
# from the plain point average. inverseFaceDistance / inversePointDistance
# to the moving top wall.
skewedChannel() {  # name diffusivity
    local c=$WORK/$1
    deformingChannel "$c"
    sed -i -e 's/^vertices .*/vertices ((0 0 0) (1 0 0) (1.2 0.3 0) (0.1 0.15 0) (0 0 0.2) (1 0.05 0.25) (1.25 0.35 0.2) (0.1 0.2 0.25));/' \
        -e 's/(40 16 1) simpleGrading (1 1 1)/(12 8 5) simpleGrading (2 0.5 1.5)/' \
        -e 's/frontAndBack { type empty;/frontAndBack { type wall;/' "$c/system/blockMeshDict"
    sed -i 's/frontAndBack { type empty; }/frontAndBack { type noSlip; }/' "$c/0/U"
    sed -i 's/frontAndBack { type empty; }/frontAndBack { type zeroGradient; }/' "$c/0/p"
    sed -i 's/frontAndBack { type empty; }/frontAndBack { type fixedValue; value uniform (0 0 0); }/' \
        "$c/0/pointDisplacement"
    sed -i "s/diffusivity uniform;/diffusivity $2;/" "$c/constant/dynamicMeshDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
        > "$c/constant/turbulenceProperties"
    rm -rf "$c/constant/polyMesh"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && python3 "$HERE/perturb_points.py" . 0.005) ||
        { echo "$1: mesh failed"; exit 1; }
    cases+=("$1 pimpleFoam velaPimple 0.02 U p phi meshPhi cellDisplacement pointDisplacement")
    tolerance[$1]=1e-9
}
skewedChannel skewedChannelUniform uniform
skewedChannel skewedChannelInverseFaceDistance "inverseFaceDistance (top)"
skewedChannel skewedChannelInversePointDistance "inversePointDistance (top)"
# skewedChannelSBRStress: displacementSBRStress (the solid-body-rotation
# stress equation, its explicit part from the gradient of the previous
# displacement) with the inverseVolume diffusivity.
skewedChannel skewedChannelSBRStress "inverseVolume (top)"
sed -i 's/displacementLaplacian; displacementLaplacianCoeffs/displacementSBRStress; displacementSBRStressCoeffs/' \
    "$WORK/skewedChannelSBRStress/constant/dynamicMeshDict"
# skewedChannelFile: the file diffusivity, a surfaceScalarField read once
# from constant/ (smoothly varying internal values, one value per patch).
skewedChannel skewedChannelFile "file motionWeights"
python3 - "$WORK/skewedChannelFile" <<'EOF2'
import math, re, sys
c = sys.argv[1]
s = open(c + "/constant/polyMesh/neighbour").read()
n = int(re.search(r"\n(\d+)\s*\(", s[s.index("}", s.index("FoamFile")):]).group(1))
vals = "\n".join("%.12g" % (1 + 0.8 * math.sin(0.05 * k)) for k in range(n))
bf = " ".join("%s { type calculated; value uniform %g; }" % (p, v)
              for p, v in [("inlet", 2), ("outlet", 0.5), ("bottom", 3), ("top", 1.5), ("frontAndBack", 0.7)])
open(c + "/constant/motionWeights", "w").write(
    "FoamFile { version 2.0; format ascii; class surfaceScalarField; object motionWeights; }\n"
    "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> %d\n(\n%s\n);\n"
    "boundaryField { %s }\n" % (n, vals, bf))
EOF2
# skewedChannelMotionDirectional: velocityLaplacian (the top wall's point
# velocity) with motionDirectional, whose diffusivity follows the cell
# motion velocity of the previous solve (v1912 solves once more, with the
# uniform diffusivity, before the first step's solve).
skewedChannel skewedChannelMotionDirectional "motionDirectional (1 200 0)"
c=$WORK/skewedChannelMotionDirectional
sed -i 's/displacementLaplacian; displacementLaplacianCoeffs/velocityLaplacian; velocityLaplacianCoeffs/' \
    "$c/constant/dynamicMeshDict"
sed -e 's/pointDisplacement/pointMotionU/' -e 's/\[0 1 0 0 0 0 0\]/[0 1 -1 0 0 0 0]/' \
    -e 's/uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0 -0.05 0)))/fixedValue; value uniform (0 -0.05 0)/' \
    "$c/0/pointDisplacement" > "$c/0/pointMotionU"
rm "$c/0/pointDisplacement"
sed -i 's/cellDisplacement/cellMotionU/' "$c/system/fvSolution"
cases[-1]="skewedChannelMotionDirectional pimpleFoam velaPimple 0.02 U p phi meshPhi cellMotionU pointMotionU"

# movingConeComponent / movingConeVelocity: the cone moved by
# displacementComponentLaplacian (x displacement, from the initial points)
# and by velocityLaplacian (the point velocity vector, moving the current
# points), both with the uniform diffusivity.
movingConeOther() {  # name solver point-field class moving-wall-value zero dims-time
    local c=$WORK/$1
    newCase "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$c"
    tight "$c" p pFinal U UFinal '"pcorr.*"'
    fd -entry functions -remove "$c/system/controlDict" || true
    fd -entry endTime -set 1e-4 "$c/system/controlDict"
    fd -entry writeInterval -set 20 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry solvers/cellMotionUx -remove "$c/system/fvSolution"
    fd -entry 'solvers/"(cellDisplacement|cellMotionU).*"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }" "$c/system/fvSolution"
    fd -entry 'laplacianSchemes/laplacian(diffusivity,cellDisplacement)' -add "Gauss linear uncorrected" "$c/system/fvSchemes"
    local extra=""
    [ "$2" = displacementComponentLaplacian ] && extra="component x; applyPointLocation false;"
    cat > "$c/constant/dynamicMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver    $2;
${2}Coeffs { diffusivity uniform; $extra }
EOF2
    rm "$c/0/pointMotionUx"
    cat > "$c/0/$3" <<EOF2
FoamFile { version 2.0; format ascii; class $4; object $3; }
dimensions [0 1 $7 0 0 0 0];
internalField uniform $6;
boundaryField
{
    movingWall { type uniformFixedValue; uniformValue $5; }
    farFieldMoving { type slip; }
    fixedWall { type fixedValue; value uniform $6; }
    left { type fixedValue; value uniform $6; }
    farField { type slip; }
    back { type wedge; }
    front { type wedge; }
}
EOF2
    local cell=${3/point/cell}
    cases+=("$1 pimpleFoam velaPimple 0.0001 U p phi meshPhi $cell $3")
    tolerance[$1]=1e-8
}
movingConeOther movingConeComponent displacementComponentLaplacian pointDisplacementx pointScalarField \
    "table ((0 0) (1 1))" 0 0
movingConeOther movingConeVelocity velocityLaplacian pointMotionU pointVectorField \
    "table ((0 (1 0 0)) (1 (2 0 0)))" "(0 0 0)" -1

# contactAngleCavity: interfaceTrackingFvMesh, the free surface (a
# finite-area patch made by makeFaMesh) moved with the flux through it and
# meeting the side walls at a 70 degree contact angle, with the
# freeSurfaceVelocity / freeSurfacePressure conditions; backward in time.
# 50 steps. The end control points start off the face centres (the
# start-up move by the volume the rebuilt surface sweeps; ~6e-12 here).
c=$WORK/contactAngleCavity
newCase "$TUT/incompressible/pimpleFoam/laminar/contactAngleCavity" "$c"
tight "$c" p pFinal U UFinal '"cellMotionU|cellMotionUFinal"'
# The library from dynamicMeshDict instead (-strict reports controlDict libs).
fd -entry libs -remove "$c/system/controlDict"
fd -entry dynamicFvMeshLibs -add "(interfaceTrackingFvMesh)" "$c/constant/dynamicMeshDict"
# The tutorial's pointHistory plus writeFreeSurface (compared by
# compare_history.py).
fd -entry functions/freeSurface -set "{ type writeFreeSurface; }" "$c/system/controlDict"
fd -entry endTime -set 0.005 "$c/system/controlDict"
# The free surface fixes p: no reference level (unread in both codes).
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
fd -entry writeInterval -set 25 "$c/system/controlDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && makeFaMesh > log.makeFaMesh 2>&1) ||
    { echo "contactAngleCavity: mesh generation failed"; exit 1; }
cases+=("contactAngleCavity pimpleFoam velaPimple 0.005 U p phi meshPhi cellMotionU pointMotionU Us")
tolerance[contactAngleCavity]=1e-7
preload[contactAngleCavity]=1
# contactAngleCavitySlosh: a 90 degree contact angle (no end offset) and a
# tilted gravity, so that the flat surface starts to slosh.
c2=$WORK/contactAngleCavitySlosh
rm -rf "$c2" && cp -r "$c" "$c2"
fd -entry value -set "(0.5 -1 0)" "$c2/constant/g"
sed -i 's/uniform 70;/uniform 90;/' "$c2/0/contactAngle"
# The surface point velocities (point displacement / deltaT) carry the
# points' last-bit round-off, ~1e-8 of this slow motion: the motion is
# compared through meshPhi instead.
cases+=("contactAngleCavitySlosh pimpleFoam velaPimple 0.005 U p phi meshPhi Us")
tolerance[contactAngleCavitySlosh]=1e-9
preload[contactAngleCavitySlosh]=1
# sloshing2D: the free surface without a contact angle field (its end
# points take the end control points' height) and with
# pointNormalsCorrectionPatches (left right), which takes the wall normal
# out of the end point normals. The tutorial's makeWave (a compiled
# utility) is replaced by a tilted gravity and a surface that starts as
# y = 1 + 0.01 cos(pi x) (the points below moved in proportion to their
# height), so that the control points' start-up move (by the volume the
# surface rebuilt from the face centres sweeps) is not zero; nu 0.01 (the
# tutorial's commented value) instead of 0, for the must-fail control.
# 10 steps.
c=$WORK/sloshing2D
newCase "$TUT/incompressible/pimpleFoam/laminar/sloshing2D" "$c"
rm -rf "$c/makeWave"
tight "$c" p pFinal U UFinal '"cellMotionU|cellMotionUFinal"'
fd -entry functions -remove "$c/system/controlDict" || true
fd -entry libs -remove "$c/system/controlDict"
fd -entry dynamicFvMeshLibs -add "(interfaceTrackingFvMesh)" "$c/constant/dynamicMeshDict"
fd -entry endTime -set 0.2 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
fd -entry PIMPLE/pRefCell -remove "$c/system/fvSolution"
fd -entry PIMPLE/pRefValue -remove "$c/system/fvSolution"
fd -entry value -set "(0.5 -1 0)" "$c/constant/g"
sed -i 's/^nu .*/nu              [0 2 -1 0 0 0 0] 0.01;/' "$c/constant/transportProperties"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "sloshing2D: blockMesh failed"; exit 1; }
python3 - "$c/constant/polyMesh/points" <<'PY'
import math, re, sys
p = sys.argv[1]
s = open(p).read()
b = s.index('}') + 1
m = re.search(r'\n(\d+)\s*\n\(', s[b:])
head, body = s[:b + m.start()], s[b + m.end() - 1:]
pts = [tuple(float(v) for v in t.split()) for t in re.findall(r'\(([^()]*)\)', body)]
out = [head, '', str(len(pts)), '(']
out += ['(%.17g %.17g %.17g)' % (x, y + y * 0.01 * math.cos(math.pi * x), z) for x, y, z in pts]
open(p, 'w').write('\n'.join(out) + '\n)\n')
PY
(cd "$c" && makeFaMesh > log.makeFaMesh 2>&1) || { echo "sloshing2D: makeFaMesh failed"; exit 1; }
cases+=("sloshing2D pimpleFoam velaPimple 0.2 U p phi meshPhi Us")
tolerance[sloshing2D]=1e-9

# Restarts of moving-mesh runs: OpenFOAM runs the base case to the middle
# time here, then both codes continue from what it wrote there (points,
# the point and cell motion fields, Uf, and with adjustTimeStep the time
# step in uniform/time) to the end.
restartGate() {  # name base-case middle-time end-time fields...
    local n=$1 c=$WORK/$1 base=$WORK/$2 mid=$3 end=$4; shift 4
    rm -rf "$c" && cp -r "$base" "$c"
    if [ ! -f "$c/constant/polyMesh/owner" ]; then (cd "$c" && blockMesh > log.blockMesh 2>&1); fi
    fd -entry endTime -set "$mid" "$c/system/controlDict"
    (cd "$c" && LD_PRELOAD="${preload[$n]:+$PRELOAD}" pimpleFoam > log.start 2>&1) ||
        { echo "$n: the OpenFOAM start run failed"; tail "$c/log.start"; exit 1; }
    rm -rf "$c/0"
    fd -entry endTime -set "$end" "$c/system/controlDict"
    fd -entry startFrom -set latestTime "$c/system/controlDict"
    cases+=("$n pimpleFoam velaPimple $end U p phi meshPhi $*")
    tolerance[$n]=1e-8
}
fd -entry writeInterval -set 10 "$WORK/movingCone/system/controlDict"
fd -entry writeInterval -set 10 "$WORK/movingConeDisplacement/system/controlDict"
restartGate movingConeRestart movingCone 5e-5 0.0001 cellMotionUx pointMotionUx
restartGate movingConeDisplacementRestart movingConeDisplacement 5e-5 0.0001 cellDisplacement pointDisplacement
restartGate mixerVesselAMI2DRestart mixerVesselAMI2D 0.05 0.1
tolerance[mixerVesselAMI2DRestart]=1e-9
# The free surface (backward): the restart brings U_0, Uf_0 and V0; Us and
# the control points start afresh (OpenFOAM does not read them).
preload[contactAngleCavityRestart]=1
restartGate contactAngleCavityRestart contactAngleCavity 0.0025 0.005 Us
tolerance[contactAngleCavityRestart]=1e-7

# moveMeshOuterCorrectors: the cones with two outer correctors, the mesh
# moved in each. velocityComponentLaplacian moves the points on from where
# the previous corrector left them (twice per step); displacementLaplacian
# sets them from the initial points, so its second move repeats the first.
outerGate() {  # name base-case fields...
    local n=$1 c=$WORK/$1 base=$WORK/$2; shift 2
    rm -rf "$c" && cp -r "$base" "$c"
    fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
    fd -entry PIMPLE/moveMeshOuterCorrectors -set yes "$c/system/fvSolution"
    if foamDictionary -entry solvers/cellMotionUx "$c/system/fvSolution" > /dev/null 2>&1; then
        fd -entry solvers/cellMotionUx -remove "$c/system/fvSolution"
        fd -entry 'solvers/"cellMotionUx.*"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    fi
    cases+=("$n pimpleFoam velaPimple 0.0001 U p phi meshPhi $*")
    tolerance[$n]=1e-8
}
outerGate movingConeOuter movingCone cellMotionUx pointMotionUx
outerGate movingConeDisplacementOuter movingConeDisplacement cellDisplacement pointDisplacement

# frozenPointsZone (displacementLaplacian): the points of a pointZone near
# the cone tip keep their initial positions; the displacement solve itself
# is unchanged. Without the zone the fields differ by 2.5e-2 at t = 1e-4.
c=$WORK/movingConeFrozen
rm -rf "$c" && cp -r "$WORK/movingConeDisplacement" "$c"
cat > "$c/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name fp; type pointSet; action new; source boxToPoint; boxes ((-0.002 0 -1) (0 0.002 1)); }
    { name tip; type pointZoneSet; action new; source setToPointZone; set fp; }
);
EOF2
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1) || { echo "movingConeFrozen: mesh setup failed"; exit 1; }
fd -entry displacementLaplacianCoeffs/frozenPointsZone -add tip "$c/constant/dynamicMeshDict"
cases+=("movingConeFrozen pimpleFoam velaPimple 0.0001 U p phi meshPhi cellDisplacement pointDisplacement")
tolerance[movingConeFrozen]=1e-8

# channel395 (WALE LES, cyclic in x and z, meanVelocityForce) from the
# tutorial's turbulent start fields (0/*.gz, not the uniform 0.orig), so
# that the comparison runs on a developed, non-uniform flow: 10 steps.
c25="$WORK/channel395"
newCase "$TUT/incompressible/pimpleFoam/LES/channel395" "$c25"
rm -rf "$c25/0.orig" && gunzip -f "$c25"/0/*.gz
fd -entry functions -remove "$c25/system/controlDict" || true
fd -entry Ubar -remove "$c25/constant/transportProperties"  # unused (meanVelocityForce has its own)
tight "$c25" p pFinal '"(U|k|nuTilda)"' '"(U|k|nuTilda)Final"'
fd -entry endTime -set 2 "$c25/system/controlDict"
fd -entry writeInterval -set 10 "$c25/system/controlDict"
cases+=("channel395 pimpleFoam velaPimple 2 U p phi nut")

# Adaptive mesh refinement (dynamicRefineFvMesh) on a 3-D lid-driven
# cavity: refinement on p up to two levels with one buffer layer, so that
# cells are refined and unrefined in alternate steps (512 to ~25000 cells).
# The two codes number the new cells, faces and points differently, so the
# fields are compared cell by cell matched by position (compare_refined.py,
# which also requires the same cells); cellLevel is the dumpLevel field.
c="$WORK/cavityRefine"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
sed -i 's/(20 20 1)/(8 8 8)/; s/empty/wall/; s/ 0\.1)/ 1)/' "$c/system/blockMeshDict"
fd -entry application -set pimpleFoam "$c/system/controlDict"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 4 "$c/system/controlDict"
fd -entry writePrecision -set 16 "$c/system/controlDict"
fd -entry transportModel -add Newtonian "$c/constant/transportProperties"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
bc "$c" U frontAndBack "type noSlip;"
bc "$c" p frontAndBack "type zeroGradient;"
fd -entry 'divSchemes/div((nuEff*dev2(T(grad(U)))))' -add 'Gauss linear' "$c/system/fvSchemes"
cat > "$c/system/fvSolution" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF2
cat > "$c/constant/dynamicMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicRefineFvMesh;
refineInterval 1;
field p;
lowerRefineLevel 0.02;
upperRefineLevel 10;
unrefineLevel 0.01;
nBufferLayers 1;
maxRefinement 2;
maxCells 200000;
correctFluxes ((phi none));
dumpLevel true;
EOF2
cases+=("cavityRefine pimpleFoam velaPimple 0.1 U p phi Uf cellLevel")
tolerance[cavityRefine]=1e-10
refined[cavityRefine]=1
# cavityRefine2D: the 2-D cavity (10 x 10 x 1, empty front and back) with
# the same refinement: v1912 refines 2-D meshes in 3-D (8 children per
# cell, more cell layers between the empty patches), and so does Vela.
c2="$WORK/cavityRefine2D"
newCase "$c" "$c2"
cp "$TUT/incompressible/icoFoam/cavity/cavity/system/blockMeshDict" "$c2/system/blockMeshDict"
sed -i 's/(20 20 1)/(10 10 1)/' "$c2/system/blockMeshDict"
bc "$c2" U frontAndBack "type empty;"
bc "$c2" p frontAndBack "type empty;"
fd -entry deltaT -set 0.005 "$c2/system/controlDict"
fd -entry endTime -set 0.05 "$c2/system/controlDict"
fd -entry writeInterval -set 2 "$c2/system/controlDict"
cases+=("cavityRefine2D pimpleFoam velaPimple 0.05 U p phi Uf cellLevel")
tolerance[cavityRefine2D]=1e-10
refined[cavityRefine2D]=1
# cavityRefine2DMRF: the same with a cellZone (a corner box, made by
# topoSet) holding an MRF zone at 20 rad/s whose walls do not rotate. The
# zone's cells are refined and unrefined with the rest: children stay in
# their parent's zone.
c2m="$WORK/cavityRefine2DMRF"
newCase "$c2" "$c2m"
(cd "$c2m" && blockMesh > log.blockMesh 2>&1)
cat > "$c2m/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name z; type cellSet; action new; source boxToCell; box (0 0 -1) (0.05 0.05 1); }
 { name z; type cellZoneSet; action new; source setToCellZone; set z; }
);
EOF2
(cd "$c2m" && topoSet > log.topoSet 2>&1) || { echo "cavityRefine2DMRF: topoSet failed"; exit 1; }
cat > "$c2m/constant/MRFProperties" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1 { cellZone z; active yes; nonRotatingPatches (movingWall fixedWalls); origin (0.025 0.025 0); axis (0 0 1); omega 20; }
EOF2
cases+=("cavityRefine2DMRF pimpleFoam velaPimple 0.05 U p phi Uf cellLevel")
tolerance[cavityRefine2DMRF]=1e-10
refined[cavityRefine2DMRF]=1
# Restarts from a refined mesh: OpenFOAM runs cavityRefine (3-D) and
# cavityRefine2D to the middle time, writing the refined mesh with its
# cellLevel, pointLevel and refinementHistory; both codes continue from it,
# refining and unrefining further.
# cavityRefine2DFromVela starts from VelaCFD's middle-time mesh instead
# (written with a refinementHistory and level0Edge that OpenFOAM reads).
amrRestart() {  # name base middle end [vela]
    local n=$1 c=$WORK/$1
    rm -rf "$c" && cp -r "$WORK/$2" "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1)
    fd -entry endTime -set "$3" "$c/system/controlDict"
    if [ "${5:-}" = vela ]; then
        "$BUILD/vela" -strict -case "$c" > "$c/log.start" 2>&1 ||
            { echo "$n: the VelaCFD start run failed"; tail "$c/log.start"; exit 1; }
    else
        (cd "$c" && pimpleFoam > log.start 2>&1) || { echo "$n: the OpenFOAM start run failed"; tail "$c/log.start"; exit 1; }
    fi
    rm -rf "$c/0"
    fd -entry endTime -set "$4" "$c/system/controlDict"
    fd -entry startFrom -set latestTime "$c/system/controlDict"
    cases+=("$n pimpleFoam velaPimple $4 U p phi Uf cellLevel")
    tolerance[$n]=1e-10
    refined[$n]=1
}
amrRestart cavityRefine2DRestart cavityRefine2D 0.02 0.05
amrRestart cavityRefineRestart cavityRefine 0.04 0.1
amrRestart cavityRefine2DFromVela cavityRefine2D 0.02 0.05 vela
# Starting from a constant/polyMesh that is itself refined: refineHexMesh
# splits a corner box of cavityRefine, then a smaller box again, writing the
# cellLevel, pointLevel, level0Edge and refinementHistory that
# dynamicRefineFvMesh reads; the run unrefines those cells back to the
# blockMesh cells and refines elsewhere. cavityRefineFromRefinedRestart
# continues it from the middle time.
cr="$WORK/cavityRefineFromRefined"
rm -rf "$cr" && cp -r "$c" "$cr"
cat > "$cr/system/refineMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set box; coordinateSystem global; globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions (tan1 tan2 normal); useHexTopology yes; geometricCut no; writeMesh no;
EOF2
for b in 0.05 0.03; do
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions ( { name box; type cellSet; action new; source boxToCell; sourceInfo { box (0 0 0) (%s %s %s); } } );\n' \
        "$b" "$b" "$b" > "$cr/system/topoSetDict"
    if [ "$b" = 0.05 ]; then
        (cd "$cr" && blockMesh > log.blockMesh 2>&1) || { echo "cavityRefineFromRefined: blockMesh failed"; exit 1; }
    fi
    (cd "$cr" && topoSet > "log.topoSet$b" 2>&1 && refineHexMesh box -overwrite > "log.refineHexMesh$b" 2>&1) ||
        { echo "cavityRefineFromRefined: refineHexMesh failed"; tail "$cr/log.refineHexMesh$b"; exit 1; }
done
fd -entry endTime -set 0.04 "$cr/system/controlDict"
fd -entry writeInterval -set 2 "$cr/system/controlDict"
cases+=("cavityRefineFromRefined pimpleFoam velaPimple 0.04 U p phi Uf cellLevel")
tolerance[cavityRefineFromRefined]=1e-10
refined[cavityRefineFromRefined]=1
crr="$WORK/cavityRefineFromRefinedRestart"
rm -rf "$crr" && cp -r "$cr" "$crr"
fd -entry endTime -set 0.02 "$crr/system/controlDict"
(cd "$crr" && pimpleFoam > log.start 2>&1) || { echo "cavityRefineFromRefinedRestart: the OpenFOAM start run failed"; tail "$crr/log.start"; exit 1; }
rm -rf "$crr/0"
fd -entry endTime -set 0.04 "$crr/system/controlDict"
fd -entry startFrom -set latestTime "$crr/system/controlDict"
cases+=("cavityRefineFromRefinedRestart pimpleFoam velaPimple 0.04 U p phi Uf cellLevel")
tolerance[cavityRefineFromRefinedRestart]=1e-10
refined[cavityRefineFromRefinedRestart]=1
# The same with turbulence: kEpsilon, realizableKE and kOmegaSST with the RAS
# cavity's wall functions on every wall. After an unrefinement nut is the
# mapped one (not the model's function of k and epsilon) until the model
# corrects it. realizableKE drives k to kMin in some cells, where epsilon/k
# swamps the residual's normalisation: k then "converges" in one iteration
# and the result depends on the preconditioner's ordering, so its gate
# forces 40 iterations (minIter).
for m in kEpsilon realizableKE kOmegaSST; do
    cs="$WORK/cavityRefine_$m"
    newCase "$c" "$cs"
    ras="$TUT/incompressible/pisoFoam/RAS/cavity/0"
    if [ $m = kOmegaSST ]; then turb="k omega nut"; else turb="k epsilon nut"; fi
    for f in $turb; do
        cp "$ras/$f" "$cs/0/$f"
        wf=$(sed -n '/fixedWalls/,/}/p' "$ras/$f" | grep -E 'type|value' | tr -s ' ' | tr '\n' ' ')
        bc "$cs" "$f" frontAndBack "$wf"
    done
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType RAS;\nRAS { RASModel %s; turbulence on; printCoeffs on; }\n' \
        $m > "$cs/constant/turbulenceProperties"
    for f in k epsilon omega; do fd -entry "divSchemes/div(phi,$f)" -add "Gauss upwind" "$cs/system/fvSchemes"; done
    fd -entry wallDist -add "{ method meshWave; }" "$cs/system/fvSchemes"
    minIter=""
    [ $m = realizableKE ] && minIter=" minIter 40;"
    fd -entry 'solvers/"(k|epsilon|omega).*"' \
        -add "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0;$minIter }" "$cs/system/fvSolution"
    cases+=("cavityRefine_$m pimpleFoam velaPimple 0.1 U p phi Uf $turb cellLevel")
    tolerance[cavityRefine_$m]=1e-10
    # omega reaches 3e5 at the walls: its round-off is ~5e-10 relative
    [ "$m" = kOmegaSST ] && tolerance[cavityRefine_$m]=1e-9
    refined[cavityRefine_$m]=1
done

# sixDoFRigidBodyMotion with pimpleFoam: the floatingObject tutorial's mesh
# (a box cut out of a tank) filled with one fluid (rhoInf 1000 scales the
# kinematic pressure and viscous stress of the force on the box), the box
# moving under that force, its weight and its restraints, the mesh points
# following it within the inner and outer distances. Three cases cover the
# Newmark (relaxed and damped accelerations, line and axis constraints,
# moveMeshOuterCorrectors), symplectic and Crank-Nicolson integrators and
# every restraint, two more the point and orientation constraints; the body
# state file is compared too.
bodyCase() {  # name "dynamicMeshDict entries"
    local c=$WORK/$1
    rm -rf "$c" && mkdir -p "$c/constant" "$c/system" "$c/0"
    cp "$TUT/multiphase/interFoam/RAS/floatingObject/system/"{blockMeshDict,topoSetDict} "$c/system/"
    cat > "$c/system/controlDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.05; deltaT 0.005;
writeControl timeStep; writeInterval 5; writeFormat ascii; writePrecision 16; timeFormat general; timePrecision 6;
EOF2
    cat > "$c/system/fvSchemes" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    cat > "$c/system/fvSolution" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "U(|Final)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF2
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }\ntransportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 1e-4;\n' \
        > "$c/constant/transportProperties"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
        > "$c/constant/turbulenceProperties"
    printf 'FoamFile { version 2.0; format ascii; class volVectorField; object U; }\ndimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { stationaryWalls { type noSlip; } atmosphere { type noSlip; } floatingObject { type movingWallVelocity; value uniform (0 0 0); } }\n' \
        > "$c/0/U"
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object p; }\ndimensions [0 2 -2 0 0 0 0]; internalField uniform 0;\nboundaryField { ".*" { type zeroGradient; } }\n' \
        > "$c/0/p"
    printf 'FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }\ndimensions [0 1 0 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { stationaryWalls { type fixedValue; value uniform (0 0 0); } atmosphere { type fixedValue; value uniform (0 0 0); } floatingObject { type calculated; value uniform (0 0 0); } }\n' \
        > "$c/0/pointDisplacement"
    cat > "$c/constant/dynamicMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
$2
EOF2
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
        subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1) ||
        { echo "$c: mesh generation failed"; exit 1; }
    cases+=("$1 pimpleFoam velaPimple 0.05 U p phi meshPhi Uf pointDisplacement")
    tolerance[$1]=1e-9
}
sixDoFCase() {  # name "solver and constraints" "restraints"
    bodyCase "$1" "motionSolverLibs (sixDoFRigidBodyMotion);
motionSolver sixDoFRigidBodyMotion;
sixDoFRigidBodyMotionCoeffs
{
    patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
    centreOfMass (0.5 0.45 0.35); mass 15; momentOfInertia (0.36 0.425 0.1625);
    velocity (0.1 0 0); angularMomentum (0.01 0.02 0.03); g (0 0 -9.81);
    rho rhoInf; rhoInf 1000; report on;
    $2
    restraints { $3 }
}"
}
spring='spring { sixDoFRigidBodyMotionRestraint linearSpring; anchor (0.5 0.45 0.9); refAttachmentPt (0.5 0.45 0.6); stiffness 500; damping 3; restLength 0.2; }'
axial='axial { sixDoFRigidBodyMotionRestraint linearAxialAngularSpring; axis (0 0 1); stiffness 7; damping 0.5; referenceOrientation (1 0 0 0 1 0 0 0 1); }'
damper='damper { sixDoFRigidBodyMotionRestraint linearDamper; coeff 2; }'
sdamper='sdamper { sixDoFRigidBodyMotionRestraint sphericalAngularDamper; coeff 0.05; }'
sspring='sspring { sixDoFRigidBodyMotionRestraint sphericalAngularSpring; referenceOrientation (1 0 0 0 1 0 0 0 1); stiffness 0.3; damping 0.01; }'
sixDoFCase sixDoFNewmark "solver { type Newmark; } accelerationRelaxation 0.7; accelerationDamping 0.9;
    constraints { fixedLine { sixDoFRigidBodyMotionConstraint line; centreOfRotation (0.5 0.45 0.1); direction (0 0.6 0.8); }
                  fixedAxis { sixDoFRigidBodyMotionConstraint axis; axis (0 0.6 0.8); } }" "$spring"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$WORK/sixDoFNewmark/system/fvSolution"
fd -entry PIMPLE/moveMeshOuterCorrectors -set yes "$WORK/sixDoFNewmark/system/fvSolution"
sixDoFCase sixDoFSymplectic "solver { type symplectic; }" "$spring $axial $damper $sdamper $sspring"
sixDoFCase sixDoFCrankNicolson "solver { type CrankNicolson; }" "$axial $damper"
# The point constraint (rotation about centreOfRotation only, here with an
# axis) and the orientation constraint (translation only).
sixDoFCase sixDoFPointConstraint "solver { type Newmark; }
    constraints { fixedPoint { sixDoFRigidBodyMotionConstraint point; centreOfRotation (0.5 0.45 0.3); }
                  fixedAxis { sixDoFRigidBodyMotionConstraint axis; axis (0 0.6 0.8); } }" "$spring"
sixDoFCase sixDoFOrientationConstraint "solver { type CrankNicolson; } accelerationDamping 0.9;
    constraints { fixedOrientation { sixDoFRigidBodyMotionConstraint orientation; } }" "$spring $damper"
# Crank-Nicolson with an axis constraint: v1912 turns the body by the
# unconstrained initial angular momentum in the first step, undamped.
sixDoFCase sixDoFAxisConstraintCrankNicolson "solver { type CrankNicolson; voc 0.6; } accelerationDamping 0.9;
    constraints { fixedAxis { sixDoFRigidBodyMotionConstraint axis; axis (0 0.6 0.8); } }" "$spring"
# OpenFOAM's sixDoFRigidBodyState function object (its own library) on two
# of them: the body's centres, Euler angles, velocity and angular velocity
# at every step, in degrees and in radians.
for b in sixDoFNewmark sixDoFCrankNicolson; do
    u=degrees; [ $b = sixDoFCrankNicolson ] && u=radians
    printf 'functions { state { type sixDoFRigidBodyState; libs (sixDoFRigidBodyState); angleFormat %s; } }\n' "$u" \
        >> "$WORK/$b/system/controlDict"
    postCheck[$b]=1
done
# Restart from the state written at the middle time (uniform/sixDoFRigidBodyMotionState).
restartGate sixDoFRestart sixDoFSymplectic 0.025 0.05 Uf pointDisplacement
tolerance[sixDoFRestart]=1e-9

# The wingMotion2D tutorial (sixDoF wing on a snapped, extruded 2-D mesh,
# kOmegaSST, line + axis constraints, a zero-length linear spring and an
# axial angular spring) from uniform fields instead of the tutorial's
# simpleFoam start. It covers the v1912 motion scale from a point-edge wave
# distance (not the exact nearest wing point), `empty` point patches, the
# partly moving points' unnormalised quaternion power (the initial
# orientation is not exactly orthonormal) and pFinal on the last corrector
# of every outer iteration. 20 fixed steps: the tutorial's adjustable step
# exceeds Co 1 on this start and amplifies round-off.
wm="$WORK/wingMotion2D"
rm -rf "$wm" "$WORK/wingMotionPrep"
cp -r "$TUT/incompressible/pimpleFoam/RAS/wingMotion" "$WORK/wingMotionPrep"
(cd "$WORK/wingMotionPrep/wingMotion_snappyHexMesh" && blockMesh > log.blockMesh 2>&1 && snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) &&
    (cd "$WORK/wingMotionPrep/wingMotion2D_simpleFoam" && extrudeMesh > log.extrudeMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1) ||
    { echo "wingMotion2D: mesh generation failed"; exit 1; }
cp -r "$WORK/wingMotionPrep/wingMotion2D_pimpleFoam" "$wm"
rm -rf "$wm/constant/polyMesh" && cp -r "$WORK/wingMotionPrep/wingMotion2D_simpleFoam/constant/polyMesh" "$wm/constant/"
cp -r "$wm/0.orig" "$wm/0"
tight "$wm" '"pcorr.*"' p pFinal '"(U|k|omega)"' '"(U|k|omega)Final"'
fd -entry functions -remove "$wm/system/controlDict"
fd -entry adjustTimeStep -set no "$wm/system/controlDict"
fd -entry deltaT -set 2e-6 "$wm/system/controlDict"
fd -entry endTime -set 4e-5 "$wm/system/controlDict"
fd -entry writeControl -set timeStep "$wm/system/controlDict"
fd -entry writeInterval -set 20 "$wm/system/controlDict"
fd -entry writePrecision -set 16 "$wm/system/controlDict"
# (sed: foamDictionary would rewrite the orientation with 6 digits.)
sed -i '/^updateControl/d; /^updateInterval/d' "$wm/constant/dynamicMeshDict"
cases+=("wingMotion2D pimpleFoam velaPimple 4e-05 U p phi k omega meshPhi pointDisplacement")
tolerance[wingMotion2D]=2e-8
# The fluid torque (in the body state) cancels large pressures: 2e-7.
bodyTolerance[wingMotion2D]=1e-6

# rigidBodyMotion with pimpleFoam: the same box as a rigid body on a chain
# of joints (rhoInf, which v1912 reads from the top level of
# dynamicMeshDict). Newmark: a cuboid on Px, Pz and Rzyx joints with relaxed
# accelerations, a spring, a linear and a spherical angular damper, and
# moveMeshOuterCorrectors; symplectic: a general rigid body (inertia
# tensor, offset centre of mass, rotated initial transform) on Pa, Ra and Rz
# joints with an axial angular spring; Crank-Nicolson: a sphere on Pxyz and
# Rxyz joints. The rigidBodyMotionState file is compared too.
rigidBodyCase() {  # name "solver" "body type and inertia" "transform" "joints" "restraints"
    bodyCase "$1" "motionSolverLibs (rigidBodyMeshMotion);
motionSolver rigidBodyMotion;
rhoInf 1000;
rigidBodyMotionCoeffs
{
    report on; rho rhoInf; g (1 -3 -9.81);
    $2
    restraints { $6 }
    bodies
    {
        floatingObject
        {
            $3 parent root;
            transform $4;
            joint { type composite; joints ( $5 ); }
            patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
        }
    }
}"
}
rbSpring='spring { type linearSpring; body floatingObject; anchor (0.6 0.45 0.9); refAttachmentPt (0.05 0 0.5); stiffness 500; damping 3; restLength 0.2; }'
rigidBodyCase rigidBodyNewmark "solver { type Newmark; } accelerationRelaxation 0.8;" \
    "type cuboid; mass 15; L (0.3 0.2 0.5); centreOfMass (0 0 0.25);" "(1 0 0 0 1 0 0 0 1) (0.5 0.45 0.1)" \
    "{ type Px; } { type Pz; } { type Rzyx; }" \
    "$rbSpring ld { type linearDamper; body floatingObject; coeff 20; } sd { type sphericalAngularDamper; body floatingObject; coeff 2; }"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$WORK/rigidBodyNewmark/system/fvSolution"
fd -entry PIMPLE/moveMeshOuterCorrectors -set yes "$WORK/rigidBodyNewmark/system/fvSolution"
rigidBodyCase rigidBodySymplectic "solver { type symplectic; } accelerationRelaxation 0.8;" \
    "type rigidBody; mass 15; centreOfMass (0.02 -0.01 0.25); inertia (0.36 0.01 -0.02 0.425 0.015 0.1625);" \
    "(0.936 0.352 0 -0.352 0.936 0 0 0 1) (0.5 0.45 0.1)" \
    "{ type Pa; axis (0.6 0 0.8); } { type Ra; axis (0 0.8 0.6); } { type Rz; }" \
    "$rbSpring ax { type linearAxialAngularSpring; body floatingObject; referenceOrientation (0.936 0.352 0 -0.352 0.936 0 0 0 1); axis (0 0 1); stiffness 7; damping 0.5; }"
rigidBodyCase rigidBodyCrankNicolson "solver { type CrankNicolson; }" \
    "type sphere; mass 15; radius 0.2; centreOfMass (0.03 0.02 0.25);" "(1 0 0 0 1 0 0 0 1) (0.5 0.45 0.1)" \
    "{ type Pxyz; } { type Rxyz; }" "$rbSpring"
# Restart from the state written at the middle time (uniform/rigidBodyMotionState).
restartGate rigidBodyRestart rigidBodySymplectic 0.025 0.05 Uf pointDisplacement
# A tree of bodies: the box (Px, Pz, Ry) carries an arm (rotated transform,
# Rz and Pa joints) that carries a sphere (Rx); springs and dampers on the
# children. Then a child spun by prescribedRotation (a time table of omega,
# a reference orientation off the body's, nIter 2 with relaxation).
rbBox='floatingObject { type cuboid; mass 15; L (0.3 0.2 0.5); centreOfMass (0 0 0.25); parent root;
            transform (1 0 0 0 1 0 0 0 1) (0.5 0.45 0.1); joint { type composite; joints ( { type Px; } { type Pz; } { type Ry; } ); }
            patches (floatingObject); innerDistance 0.05; outerDistance 0.35; }'
bodyCase rigidBodyTree "motionSolverLibs (rigidBodyMeshMotion);
motionSolver rigidBodyMotion;
rhoInf 1000;
rigidBodyMotionCoeffs
{
    report on; rho rhoInf; g (1 -3 -9.81);
    solver { type Newmark; } accelerationRelaxation 0.8;
    restraints { s1 { type linearSpring; body tip; anchor (0.3 0.45 0.5); refAttachmentPt (0.1 0 0); stiffness 50; damping 1; restLength 0.1; }
                 d1 { type sphericalAngularDamper; body arm; coeff 0.01; } d2 { type linearDamper; body tip; coeff 0.5; } }
    bodies
    {
        $rbBox
        arm { type rigidBody; parent floatingObject; mass 2; centreOfMass (0.05 0.02 0.01); inertia (0.02 0.001 0.002 0.01 0.003 0.015);
              transform (0.936 0.352 0 -0.352 0.936 0 0 0 1) (-0.2 0.03 0.15); joint { type composite; joints ( { type Rz; } { type Pa; axis (0.6 0 0.8); } ); } }
        tip { type sphere; parent arm; mass 0.7; radius 0.05; centreOfMass (0.1 0 0); transform (1 0 0 0 0.6 0.8 0 -0.8 0.6) (0.1 0.05 -0.02); joint { type Rx; } }
    }
}"
bodyCase rigidBodyPrescribedRotation "motionSolverLibs (rigidBodyMeshMotion);
motionSolver rigidBodyMotion;
rhoInf 1000;
rigidBodyMotionCoeffs
{
    report on; rho rhoInf; g (1 -3 -9.81);
    solver { type Newmark; } accelerationRelaxation 0.8; nIter 2;
    restraints { spin { type prescribedRotation; body prop; referenceOrientation (0.6 0 0.8 0 1 0 -0.8 0 0.6); axis (0.6 -0.8 0);
                        omega table ((0 (1 2 0)) (0.01 (6 -1 2)) (1 (9 0 0))); } }
    bodies
    {
        $rbBox
        prop { type rigidBody; parent floatingObject; mass 2; centreOfMass (0.01 0.02 0.01); inertia (0.02 0.001 0.002 0.01 0.003 0.015);
               transform (0.6 0.8 0 -0.8 0.6 0 0 0 1) (-0.2 0.03 0.15); joint { type Rx; } }
    }
}"
tolerance[rigidBodyRestart]=1e-9

# Adaptive refinement of meshes with prism cells: a pipe (radius 0.01,
# length 0.1) as a 5-degree wedge, whose cells at the axis are prisms.
# v1912 never refines non-hex cells (it logs them and writes the cellSet
# protectedCells), and drops a refinement that 2:1 consistency would extend
# into one; Vela does the same. wedgeRefine: front and back are wedge
# patches (v1912 refines wedge meshes in 3-D too), steady inlet, 3 steps.
# prismRefine: the same slice with walls instead of the wedge and axis
# patches and a pulsing inlet, so that cells are refined and unrefined
# (zeroGradient faces of merged cells keep their mapped values, while
# their snGrad stays zero).
pipeRefine() {  # name side-type axis-type U-side p-side endTime writeInterval "inlet U" "outlet p" lower unrefine
    local c="$WORK/$1"
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    cat > "$c/system/blockMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices
(
    (0   0 0) (0.1 0 0) (0.1 0.0099904822 -0.0004361939) (0 0.0099904822 -0.0004361939)
    (0   0 0) (0.1 0 0) (0.1 0.0099904822  0.0004361939) (0 0.0099904822  0.0004361939)
);
blocks ( hex (0 1 2 3 4 5 6 7) (40 12 1) simpleGrading (1 0.5 1) );
edges ();
boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    wall   { type wall;  faces ((3 7 6 2)); }
    front  { type $2; faces ((0 3 2 1)); }
    back   { type $2; faces ((4 5 6 7)); }
    axis   { type $3; faces ((0 1 5 4)); }
);
EOF2
    cat > "$c/system/controlDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $6; deltaT 0.002;
writeControl timeStep; writeInterval $7; writeFormat ascii; writePrecision 16;
timeFormat general; timePrecision 6; runTimeModifiable true;
EOF2
    cat > "$c/system/fvSchemes" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    cat > "$c/system/fvSolution" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "p|pFinal|pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF2
    cat > "$c/constant/transportProperties" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian;
nu 0.0001;
EOF2
    cat > "$c/constant/turbulenceProperties" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType laminar;
EOF2
    cat > "$c/constant/dynamicMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicRefineFvMesh;
refineInterval 1; field p; lowerRefineLevel ${10}; upperRefineLevel 10; unrefineLevel ${11};
nBufferLayers 1; maxRefinement 2; maxCells 200000; correctFluxes ((phi none)); dumpLevel true;
EOF2
    cat > "$c/0/U" <<EOF2
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0.1 0 0);
boundaryField
{
    inlet  { $8 }
    outlet { type zeroGradient; }
    wall   { type noSlip; }
    front  { $4 }
    back   { $4 }
    axis   { type ${3/wall/noSlip}; }
}
EOF2
    cat > "$c/0/p" <<EOF2
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet  { type zeroGradient; }
    outlet { $9 }
    wall   { type zeroGradient; }
    front  { $5 }
    back   { $5 }
    axis   { type ${3/wall/zeroGradient}; }
}
EOF2
    cases+=("$1 pimpleFoam velaPimple $6 U p phi Uf cellLevel")
    tolerance[$1]=1e-10
    refined[$1]=1
}
pipeRefine wedgeRefine wedge empty "type wedge;" "type wedge;" 0.006 1 \
    "type fixedValue; value uniform (0.1 0 0);" "type fixedMean; meanValue constant 0; value uniform 0;" 0.1 0.05
pipeRefine prismRefine wall wall "type noSlip;" "type zeroGradient;" 0.04 5 \
    "type uniformFixedValue; uniformValue { type sine; frequency 25; amplitude 0.5; scale (0.1 0 0); level (0.1 0 0); }" \
    "type fixedValue; value uniform 0;" 0.5 0.4
# prismRefineZones: prismRefine to the first unrefinement, with faceZones
# (an oriented one across the pipe, the outlet faces, and a copy of the
# first, which v1912 empties: a face keeps only its first zone) and a
# pointZone. Split faces keep their zone and flip, merged faces take their
# parts' zone, new points are in no zone (compare_zones.py).
pipeRefine prismRefineZones wall wall "type noSlip;" "type zeroGradient;" 0.02 5 \
    "type uniformFixedValue; uniformValue { type sine; frequency 25; amplitude 0.5; scale (0.1 0 0); level (0.1 0 0); }" \
    "type fixedValue; value uniform 0;" 0.5 0.4
cat > "$WORK/prismRefineZones/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.0975 1 1); }
    { name f; type faceSet; action new; source boxToFace; box (0.0974 -1 -1) (0.0976 1 1); }
    { name fz; type faceZoneSet; action new; source setsToFaceZone; faceSet f; cellSet c; }
    { name f2; type faceSet; action new; source patchToFace; patch outlet; }
    { name fz2; type faceZoneSet; action new; source setToFaceZone; faceSet f2; }
    { name fz3; type faceZoneSet; action new; source setToFaceZone; faceSet f; }
    { name p; type pointSet; action new; source boxToPoint; box (0.096 -1 -1) (1 1 1); }
    { name pz; type pointZoneSet; action new; source setToPointZone; set p; }
);
EOF2
(cd "$WORK/prismRefineZones" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1) ||
    { echo "prismRefineZones: blockMesh/topoSet failed"; exit 1; }
rm -rf "$WORK/prismRefineZones/constant/polyMesh/sets"
zoneCheck[prismRefineZones]="0.01 0.02"
# cyclicRefine, cyclicRefine3D: a channel periodic in x (translational
# cyclic), driven by a moving top wall, with a disturbance from setFields.
# A split cyclic face splits its partner face too (the partner cell keeps
# its level), 2:1 consistency and the buffer layers reach across the
# coupling, as in v1912. 2-D (10 x 10 x 1, empty) with cells refined and
# unrefined on both sides; 3-D (8 x 8 x 4, walls front and back), 15 steps.
cyclicRefine() {  # name "cells" depth z-type U-z p-z "box" endTime lower unrefine
    local c="$WORK/$1"
    rm -rf "$c"
    cp -r "$WORK/prismRefine" "$c"
    rm -rf "$c"/0.* "$c"/[1-9]* "$c"/log.* "$c/constant/polyMesh"
    cat > "$c/system/blockMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 $3) (1 0 $3) (1 1 $3) (0 1 $3) );
blocks ( hex (0 1 2 3 4 5 6 7) ($2) simpleGrading (1 1 1) );
boundary
(
    left  { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left;  faces ((2 6 5 1)); }
    top   { type wall; faces ((3 7 6 2)); }
    bottom { type wall; faces ((1 5 4 0)); }
    frontAndBack { type $4; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF2
    cat > "$c/0/U" <<EOF2
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { left { type cyclic; } right { type cyclic; } top { type fixedValue; value uniform (1 0 0); } bottom { type noSlip; } frontAndBack { type $5; } }
EOF2
    cat > "$c/0/p" <<EOF2
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { left { type cyclic; } right { type cyclic; } top { type zeroGradient; } bottom { type zeroGradient; } frontAndBack { type $6; } }
EOF2
    cat > "$c/system/setFieldsDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volVectorFieldValue U (0 0 0) );
regions ( boxToCell { box $7; fieldValues ( volVectorFieldValue U (0.3 0.5 0) ); } );
EOF2
    fd -entry endTime -set "$8" "$c/system/controlDict"
    fd -entry PIMPLE/pRefCell -set 0 "$c/system/fvSolution"
    fd -entry PIMPLE/pRefValue -set 0 "$c/system/fvSolution"
    fd -entry lowerRefineLevel -set "$9" "$c/constant/dynamicMeshDict"
    fd -entry unrefineLevel -set "${10}" "$c/constant/dynamicMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$1: blockMesh/setFields failed"; exit 1; }
    cases+=("$1 pimpleFoam velaPimple $8 U p phi Uf cellLevel")
    tolerance[$1]=1e-10
    refined[$1]=1
}
cyclicRefine cyclicRefine "10 10 1" 0.1 empty empty empty "(0.03 0.03 -1) (0.06 0.07 1)" 0.01 0.05 0.02
cyclicRefine cyclicRefine3D "8 8 4" 0.5 wall noSlip zeroGradient "(0 0.03 0.01) (0.03 0.07 0.04)" 0.03 0.02 0.01
# cyclicRefineRotational: a 90-degree annular sector whose sides are a
# rotational cyclic pair (the moving outer wall drives a swirl; a blob of
# fluid next to one side starts the refinement), with cyclicRefine3D's
# controls. Partner points are matched through the rotation.
c=$WORK/cyclicRefineRotational
rm -rf "$c" && cp -r "$WORK/cyclicRefine3D" "$c"
rm -rf "$c"/0.* "$c"/[1-9]* "$c"/log.* "$c/constant/polyMesh"
cat > "$c/system/blockMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.1;
vertices ( (0.5 0 0) (1 0 0) (0 1 0) (0 0.5 0) (0.5 0 0.3) (1 0 0.3) (0 1 0.3) (0 0.5 0.3) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 8 3) simpleGrading (1 1 1) );
edges ( arc 1 2 (0.7071067811865476 0.7071067811865476 0) arc 0 3 (0.3535533905932738 0.3535533905932738 0)
        arc 5 6 (0.7071067811865476 0.7071067811865476 0.3) arc 4 7 (0.3535533905932738 0.3535533905932738 0.3) );
boundary
(
    side0  { type cyclic; neighbourPatch side90; transform rotational; rotationAxis (0 0 1); rotationCentre (0 0 0); faces ((0 4 5 1)); }
    side90 { type cyclic; neighbourPatch side0;  transform rotational; rotationAxis (0 0 1); rotationCentre (0 0 0); faces ((3 2 6 7)); }
    inner { type wall; faces ((0 3 7 4)); }
    outer { type wall; faces ((1 5 6 2)); }
    frontAndBack { type wall; faces ((0 1 2 3) (4 7 6 5)); }
);
EOF2
cat > "$c/0/U" <<'EOF2'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { side0 { type cyclic; } side90 { type cyclic; } inner { type noSlip; } outer { type fixedValue; value uniform (0 0 0.2); } frontAndBack { type noSlip; } }
EOF2
cat > "$c/0/p" <<'EOF2'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { side0 { type cyclic; } side90 { type cyclic; } inner { type zeroGradient; } outer { type zeroGradient; } frontAndBack { type zeroGradient; } }
EOF2
cat > "$c/system/setFieldsDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volVectorFieldValue U (0 0 0) );
regions ( boxToCell { box (0.06 0 0.005) (0.09 0.02 0.02); fieldValues ( volVectorFieldValue U (-0.2 0.5 0.1) ); } );
EOF2
(cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
    { echo "cyclicRefineRotational: blockMesh/setFields failed"; exit 1; }
cases+=("cyclicRefineRotational pimpleFoam velaPimple 0.03 U p phi Uf cellLevel")
tolerance[cyclicRefineRotational]=1e-10
refined[cyclicRefineRotational]=1
# cyclicAMIRefineRotational: the same sector with cyclicAMI sides. v1912
# does not couple the refinement across an AMI (each side is refined on its
# own, so the faces stop matching and the weights are rebuilt on each
# mesh). In this closed domain the level of p depends on the reference
# cell's diagonal, which excludes the coupled coefficients (as OpenFOAM's
# setReference), because the AMI matrix is not symmetric once the faces
# stop matching.
c=$WORK/cyclicAMIRefineRotational
rm -rf "$c" && cp -r "$WORK/cyclicRefineRotational" "$c"
rm -rf "$c"/0.* "$c"/[1-9]* "$c"/log.* "$c/constant/polyMesh"
sed -i 's/type cyclic;/type cyclicAMI;/g' "$c/system/blockMeshDict"
sed -i -E 's/type( +)cyclic;/type cyclicAMI;/g' "$c/0/U" "$c/0/p"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "cyclicAMIRefineRotational: blockMesh failed"; exit 1; }
cases+=("cyclicAMIRefineRotational pimpleFoam velaPimple 0.03 U p phi Uf cellLevel")
tolerance[cyclicAMIRefineRotational]=1e-10
refined[cyclicAMIRefineRotational]=1
# cyclicSlipRefineRotational: the sector with cyclicSlip sides (a cyclic
# for the fields and for the refinement).
c=$WORK/cyclicSlipRefineRotational
rm -rf "$c" && cp -r "$WORK/cyclicRefineRotational" "$c"
rm -rf "$c"/0.* "$c"/[1-9]* "$c"/log.* "$c/constant/polyMesh"
sed -i 's/type cyclic;/type cyclicSlip;/g' "$c/system/blockMeshDict"
sed -i -E 's/type( +)cyclic;/type cyclicSlip;/g' "$c/0/U" "$c/0/p"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "cyclicSlipRefineRotational: blockMesh failed"; exit 1; }
cases+=("cyclicSlipRefineRotational pimpleFoam velaPimple 0.03 U p phi Uf cellLevel")
tolerance[cyclicSlipRefineRotational]=1e-10
refined[cyclicSlipRefineRotational]=1
# Restarts from the refined cyclic mesh written at the middle time, by
# OpenFOAM and by VelaCFD.
amrRestart cyclicRefine3DRestart cyclicRefine3D 0.01 0.03
amrRestart cyclicRefine3DFromVela cyclicRefine3D 0.01 0.03 vela
amrRestart cyclicRefineRotationalRestart cyclicRefineRotational 0.01 0.03
amrRestart cyclicRefineRotationalFromVela cyclicRefineRotational 0.01 0.03 vela
amrRestart cyclicAMIRefineRotationalRestart cyclicAMIRefineRotational 0.01 0.03
amrRestart cyclicAMIRefineRotationalFromVela cyclicAMIRefineRotational 0.01 0.03 vela

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file (environment: $runEnv)
    # shellcheck disable=SC2086
    env ${runEnv:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
cmpFields() {  # vela-case reference-case time tolerance fields... (case: $name)
    local a=$1 b=$2 t=$3 tol=$4
    shift 4
    if [ -n "${refined[$name]:-}" ]; then
        python3 "$HERE/compare_refined.py" "$a" "$t" "$b" "$t" "$tol" "$@"
    else
        python3 "$HERE/compare_fields.py" "$a/$t" "$b/$t" "$tol" "$@"
    fi
}
for entry in "${cases[@]}"; do
    read -r name ofSolver velaSolver t fields <<<"$entry"
    # VELA_CASES=<regex>: run only the matching tight cases (development).
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    # VELA_SKIP_CASES=<regex>: skip the matching tight cases (CI runs them
    # on another runner with VELA_CASES set to the same regex).
    if [ -n "${VELA_SKIP_CASES:-}" ] && [[ $name =~ $VELA_SKIP_CASES ]]; then continue; fi
    c="$WORK/$name"
    # Generated cases may bring their own (refined) mesh.
    if [ -f "$c/system/blockMeshDict" ] && [ ! -f "$c/constant/polyMesh/owner" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1)
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control" "${v}_exact"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    runEnv=${velaEnv[$name]:-}
    pre=""; [ -n "${postCheck[$name]:-}${preload[$name]:-}" ] && pre=$PRELOAD
    (cd "$c" && LD_PRELOAD="$pre" $ofSolver > log.$ofSolver 2>&1) || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela ($velaSolver) failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($ofSolver)" "$v/log.vela" || { echo "$name: vela did not run $ofSolver"; fail=1; }
    echo "== $name (vela as $ofSolver, t = $t)"
    tol=${tolerance[$name]:-1e-6}
    cmpFields "$v" "$c" "$t" "$tol" $fields || fail=1
    if [ -n "${layerMesh[$name]:-}" ]; then
        python3 "$HERE/compare_layer_mesh.py" "$v/$t/polyMesh" "$c/$t/polyMesh" "${layerMesh[$name]}" || fail=1
    fi
    if [ -n "${zoneCheck[$name]:-}" ]; then
        # shellcheck disable=SC2086
        python3 "$HERE/compare_zones.py" "$v" "$c" ${zoneCheck[$name]} || fail=1
    fi
    if [ -f "$c/$t/uniform/sixDoFRigidBodyMotionState" ] || [ -f "$c/$t/uniform/rigidBodyMotionState" ]; then
        python3 "$HERE/compare_body_state.py" "$v/$t" "$c/$t" "${bodyTolerance[$name]:-$tol}" || fail=1
    fi
    # Function-object tables (postProcessing), where a case asks for it.
    if [ -n "${postCheck[$name]:-}" ]; then
        python3 "$HERE/../functionObjects/compare_postprocessing.py" "$v" "$c" "$tol" || fail=1
    fi
    # pointHistory and writeFreeSurface files (interface tracking).
    if [ -d "$c/history" ]; then
        python3 "$HERE/compare_history.py" "$v" "$c" "$tol" || fail=1
    fi
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$ofSolver" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control.
    nuScale=${controlNu[$name]:-1.001}
    python3 "$HERE/perturb_nu.py" "${v}_control" "$nuScale"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if cmpFields "${v}_control" "$c" "$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu x $nuScale"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # A case run with an emulation of a v1912 defect: without it, Vela must
    # differ from OpenFOAM (else the emulation is not needed).
    if [ -n "$runEnv" ]; then
        cp -r "$c" "${v}_exact"
        rm -rf "${v}_exact"/[1-9]* "${v}_exact"/0.[0-9]*
        runEnv="" vela "${v}_exact" "${v}_exact/log.vela" || { echo "$name: run without $runEnv failed"; fail=1; continue; }
        if cmpFields "${v}_exact" "$c" "$t" "$tol" $fields > "${v}_exact/compare.txt"; then
            echo "  without $runEnv: PASSED the comparison, so the emulation is not needed"; fail=1
        else
            echo "  without $runEnv: differs from OpenFOAM (the v1912 defect, as expected)"
        fi
    fi
    runEnv=""
done

# potentialFoam: one solve at the start time, run with the same options in
# both codes and compared at time 0. The must-fail control scales the inlet
# velocity by 1.001. The Debian v1912 build computes symmTensor & vector
# wrongly in odd cells when the result reuses the vector's storage (see
# potential_check.py), which breaks its reconstructed U on skewed cells and
# its -writep pressure wherever the flow is not along an axis. Those fields
# are checked by potential_check.py instead: an independent rebuild that
# reproduces OpenFOAM with the defect and Vela without it. The pitzDaily
# tutorial mesh compares Phi and phi with OpenFOAM and checks U that way;
# the Cartesian backward step compares U, Phi and phi and checks p.
potentialGate() {  # name source-case "options" "independently checked fields" fields...
    local name=$1 src=$2 opts=$3 checked=$4; shift 4
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    local c="$WORK/$name" v="$WORK/${name}_vela" k
    newCase "$src" "$c"
    [ -d "$c/0.orig" ] && { rm -rf "$c/0"; cp -r "$c/0.orig" "$c/0"; }
    for k in Phi p; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 15 "$c/system/controlDict"
    [ -f "$c/constant/polyMesh/owner" ] || (cd "$c" && blockMesh > log.blockMesh 2>&1)
    for k in "$v" "${v}_control"; do rm -rf "$k"; cp -r "$c" "$k"; done
    fd -entry boundaryField/inlet/value -set "uniform (10.01 0 0)" "${v}_control/0/U"
    # shellcheck disable=SC2086
    (cd "$c" && potentialFoam $opts > log.potentialFoam 2>&1) || { echo "$name: potentialFoam failed"; tail "$c/log.potentialFoam"; exit 1; }
    for k in "$v" "${v}_control"; do
        # shellcheck disable=SC2086
        "$BUILD/vela" -strict -case "$k" $opts > "$k/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$k/log.vela"; fail=1; return; }
    done
    grep -q "^VelaCFD .* vela (potentialFoam)" "$v/log.vela" || { echo "$name: vela did not run potentialFoam"; fail=1; }
    echo "== $name (vela as potentialFoam $opts)"
    python3 "$HERE/compare_fields.py" "$v/0" "$c/0" 1e-8 "$@" || fail=1
    # shellcheck disable=SC2086
    for k in $checked; do python3 "$HERE/potential_check.py" "$k" "$c" "$v" 1e-8 || fail=1; done
    if python3 "$HERE/compare_fields.py" "${v}_control/0" "$c/0" 1e-8 "$@" > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the inlet x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
potentialGate potentialPitzDaily "$TUT/basic/potentialFoam/pitzDaily" "-writePhi -writephi" U Phi phi
potentialStep="$WORK/potentialStepSource"
rm -rf "$potentialStep"; cp -r "$TUT/basic/potentialFoam/pitzDaily" "$potentialStep"; chmod -R u+w "$potentialStep"
cat > "$potentialStep/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.001;
vertices
(
    (-20 0 -0.5) (0 0 -0.5) (0 25 -0.5) (-20 25 -0.5)
    (0 -25 -0.5) (200 -25 -0.5) (200 0 -0.5) (200 25 -0.5)
    (-20 0 0.5) (0 0 0.5) (0 25 0.5) (-20 25 0.5)
    (0 -25 0.5) (200 -25 0.5) (200 0 0.5) (200 25 0.5)
);
blocks
(
    hex (0 1 2 3 8 9 10 11) (12 15 1) simpleGrading (1 1 1)
    hex (4 5 6 1 12 13 14 9) (80 15 1) simpleGrading (3 1 1)
    hex (1 6 7 2 9 14 15 10) (80 15 1) simpleGrading (3 1 1)
);
boundary
(
    inlet { type patch; faces ((0 8 11 3)); }
    outlet { type patch; faces ((5 6 14 13) (6 7 15 14)); }
    upperWall { type wall; faces ((3 11 10 2) (2 10 15 7)); }
    lowerWall { type wall; faces ((0 1 9 8) (1 4 12 9) (4 5 13 12)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 1 6 5) (1 2 7 6) (8 9 10 11) (12 13 14 9) (9 14 15 10)); }
);
EOF
potentialGate potentialBackwardStep "$potentialStep" "-writePhi -writephi -writep" p U Phi phi

# overPotentialFoam: the cylinder tutorial (a cylinder mesh merged into a
# background mesh) with its leastSquares stencil (overPotentialCylinder) and
# with inverseDistance (overPotentialCylinderID): the overset Phi matrix, three
# correctors restarting from flux(U), the overset interpolation of the
# fields OpenFOAM creates (div(phi), div(phi,U), ...) and -writep. The cylinder
# cells are skewed, so v1912's reconstruct and F & div(phi,U) hit the Debian
# build's aliasing defect: Vela emulates it (VELA_EMULATE_V1912_ALIASING=3d).
# p differs by about 2e-8 (an unexplained part of the defect).
overPotentialGate() {  # name stencil-method
    local name=$1
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    local s="$WORK/$name.src" c="$WORK/$name" v="$WORK/${name}_vela" k
    rm -rf "$s"; cp -r "$TUT/basic/overPotentialFoam/cylinder" "$s"; chmod -R u+w "$s"
    (cd "$s/cylinderMesh" && extrudeMesh > log.extrudeMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1 &&
        cd ../cylinderAndBackground && blockMesh > log.blockMesh 2>&1 &&
        mergeMeshes . ../cylinderMesh -overwrite > log.mergeMeshes 2>&1 && topoSet > log.topoSet 2>&1 &&
        rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
        { echo "$name: mesh preparation failed"; exit 1; }
    rm -rf "$c"; cp -r "$s/cylinderAndBackground" "$c"
    fd -entry oversetInterpolation/method -set "$2" "$c/system/fvSchemes"
    for k in Phi p; do
        fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 15 "$c/system/controlDict"
    fd -entry libs -remove "$c/system/controlDict"
    fd -entry displacementLaplacianCoeffs/diffusivity -set uniform "$c/constant/dynamicMeshDict"
    for k in "$v" "${v}_control"; do rm -rf "$k"; cp -r "$c" "$k"; done
    fd -entry boundaryField/inlet/value -set "uniform (1.001 0 0)" "${v}_control/0/U"
    (cd "$c" && overPotentialFoam -writePhi -writep > log.overPotentialFoam 2>&1) ||
        { echo "$name: overPotentialFoam failed"; tail "$c/log.overPotentialFoam"; exit 1; }
    for k in "$v" "${v}_control"; do
        VELA_EMULATE_V1912_ALIASING=3d "$BUILD/vela" -strict -case "$k" -writePhi -writep > "$k/log.vela" 2>&1 ||
            { echo "$name: vela failed"; tail "$k/log.vela"; fail=1; return; }
    done
    echo "== $name (vela as overPotentialFoam -writePhi -writep)"
    python3 "$HERE/compare_fields.py" "$v/0" "$c/0" 1e-10 U Phi phi || fail=1
    python3 "$HERE/compare_fields.py" "$v/0" "$c/0" 1e-7 p || fail=1
    if python3 "$HERE/compare_fields.py" "${v}_control/0" "$c/0" 1e-8 U Phi phi > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the inlet x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
overPotentialGate overPotentialCylinder leastSquares
overPotentialGate overPotentialCylinderID inverseDistance

# dnsFoam: boxTurb16 (16^3 periodic box, initial field from boxTurb, Gauss
# cubic convection) for 10 steps. Vela reproduces v1912's random forcing
# (seed, drand48 engine, Gaussian sample order), so U, phi, the logged
# k/epsilon/U.f and the energy spectrum graphs/<time>/Ek.xy are compared.
# The box has no pressure level (all patches cyclic, no reference cell),
# so p is compared without its mean. Must-fail controls: nu x 1.001 and
# the forcing amplitude UOsigma x 1.001.
dnsGate() {
    local name=boxTurb16
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    local c="$WORK/$name" v="$WORK/${name}_vela" k t
    newCase "$TUT/DNS/dnsFoam/boxTurb16" "$c"
    for k in p U; do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry endTime -set 0.25 "$c/system/controlDict"
    fd -entry writeInterval -set 0.125 "$c/system/controlDict"
    fd -entry writePrecision -set 15 "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && boxTurb > log.boxTurb 2>&1) || { echo "$name: blockMesh/boxTurb failed"; exit 1; }
    for k in "$v" "${v}_control" "${v}_sigma"; do rm -rf "$k"; cp -r "$c" "$k"; done
    python3 "$HERE/perturb_nu.py" "${v}_control" 1.001
    fd -entry UOsigma -set 0.0903853 "${v}_sigma/constant/turbulenceProperties"
    (cd "$c" && dnsFoam > log.dnsFoam 2>&1) || { echo "$name: dnsFoam failed"; tail "$c/log.dnsFoam"; exit 1; }
    for k in "$v" "${v}_control" "${v}_sigma"; do
        vela "$k" "$k/log.vela" || { echo "$name: vela failed"; tail "$k/log.vela"; fail=1; return; }
    done
    grep -q "^VelaCFD .* vela (dnsFoam)" "$v/log.vela" || { echo "$name: vela did not run dnsFoam"; fail=1; }
    echo "== $name (vela as dnsFoam, 10 steps)"
    for t in 0.125 0.25; do
        python3 "$HERE/compare_fields.py" "$v/$t" "$c/$t" 1e-9 U phi || fail=1
        python3 "$HERE/compare_fields.py" --zero-mean "$v/$t" "$c/$t" 1e-9 p || fail=1
    done
    python3 - "$v" "$c" <<'PY' || fail=1
import re, sys
v, c = sys.argv[1:]
def logged(path):
    return [float(m) for m in re.findall(r"^(?:k|epsilon|U\.f)\([^)]*\) = (\S+)$", open(path).read(), re.M)]
a, b = logged(f"{v}/log.vela"), logged(f"{c}/log.dnsFoam")
ok = len(a) == len(b) == 30 and all(abs(x - y) <= 1e-9 * abs(y) for x, y in zip(a, b))
print(f"  k, epsilon, U.f logs: {len(a)} values" + ("" if ok else "  FAILED"))
for t in ("0.125", "0.25"):
    A = [list(map(float, l.split())) for l in open(f"{v}/graphs/{t}/Ek.xy")]
    B = [list(map(float, l.split())) for l in open(f"{c}/graphs/{t}/Ek.xy")]
    ref = max(abs(r[1]) for r in B)
    err = max(max(abs(p[0] - q[0]), abs(p[1] - q[1])) for p, q in zip(A, B)) / ref if len(A) == len(B) else 1
    good = err <= 1e-9
    ok = ok and good
    print(f"  graphs/{t}/Ek.xy: {len(A)} points, rel {err:.2e}" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
    for k in control sigma; do
        if python3 "$HERE/compare_fields.py" "${v}_$k/0.25" "$c/0.25" 1e-9 U phi > "${v}_$k/compare.txt"; then
            echo "  must-fail control ($k): PASSED the comparison"; cat "${v}_$k/compare.txt"; fail=1
        else
            echo "  must-fail control ($k): detected (as required)"
        fi
    done
}
dnsGate

# boundaryFoam graphs: the same cells and values (to the comparison
# tolerance) as OpenFOAM's raw makeGraph files.
for bft in boundaryWallFunctions boundaryLaunderSharma; do
    [ -d "$WORK/${bft}_vela/graphs" ] || continue
    for g in 0/nu 400/Uf 400/k 400/epsilon 400/Rff 400/Rww 400/Rfw 400/u 400/v 400/w 400/uv 400/gammaDot; do
        python3 - "$WORK/$bft/graphs/$g.xy" "$WORK/${bft}_vela/graphs/$g.xy" <<'EOF2' || fail=1
import sys
a = [list(map(float, l.split())) for l in open(sys.argv[1])]
b = [list(map(float, l.split())) for l in open(sys.argv[2])]
assert len(a) == len(b) and all(len(r) == 2 for r in b), "graph shapes differ"
scale = max(max(abs(r[1]) for r in a), 1e-300)
dx = max(abs(p[0] - q[0]) for p, q in zip(a, b))
dy = max(abs(p[1] - q[1]) for p, q in zip(a, b)) / scale
ok = dx <= 1e-12 * max(abs(r[0]) for r in a) and dy < 1e-6
print(f"  graph {'/'.join(sys.argv[2].split('/')[-3:])}: rel diff {dy:.2e}{'' if ok else '  FAILED'}")
sys.exit(0 if ok else 1)
EOF2
    done
done

# boundaryFoam near-wall lines (evaluateNearWall.H), step by step.
for bft in boundaryProfile2 boundaryProfile5 boundaryProfile8; do
    [ -f "$WORK/${bft}_vela/log.vela" ] || continue
    python3 - "$WORK/$bft/log.boundaryFoam" "$WORK/${bft}_vela/log.vela" <<'EOF2' || fail=1
import re, sys
lines = [[l for l in open(f) if l.startswith("Rey = ")] for f in sys.argv[1:]]
nums = lambda l: [float(x) for x in re.findall(r"= ([-+0-9.eE]+)", l)]
assert lines[0] and len(lines[0]) == len(lines[1]), "near-wall line counts differ"
d = max(abs(p - q) / max(abs(p), 1e-300) for a, b in zip(*lines) for p, q in zip(nums(a), nums(b)))
print(f"  near-wall lines ({len(lines[0])}): max rel diff {d:.2e}{'' if d < 1e-6 else '  FAILED'}")
sys.exit(0 if d < 1e-6 else 1)
EOF2
done

# financialFoam graphs: the same cells and values (to the comparison
# tolerance) as OpenFOAM's raw writeCellGraph files.
if [ -d "$WORK/europeanCall_vela/graphs" ]; then
    for g in V delta; do
        python3 - "$WORK/europeanCall/graphs/0.5/$g.xy" "$WORK/europeanCall_vela/graphs/0.5/$g.xy" <<'EOF2' || fail=1
import sys
a = [list(map(float, l.split())) for l in open(sys.argv[1])]
b = [list(map(float, l.split())) for l in open(sys.argv[2])]
assert len(a) == len(b) and all(len(r) == 2 for r in b), "graph shapes differ"
scale = max(abs(r[1]) for r in a)
dx = max(abs(p[0] - q[0]) for p, q in zip(a, b))
dy = max(abs(p[1] - q[1]) for p, q in zip(a, b)) / scale
print(f"  graph {sys.argv[2].split('/')[-1]}: x identical: {dx == 0}, rel diff {dy:.2e}")
sys.exit(0 if dx == 0 and dy < 1e-6 else 1)
EOF2
    done
fi

# shallowWaterFoam: the squareBump tutorial (CrankNicolson 0.9, LUST, three
# PIMPLE outer correctors, rotating) for 10 steps with tight solvers.
# Must-fail controls: g and Omega scaled by 1.001.
shallowWaterGate() {
    local name=squareBump
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    local c="$WORK/$name" v="$WORK/${name}_vela" k t
    newCase "$TUT/incompressible/shallowWaterFoam/squareBump" "$c"
    for k in hU hUFinal; do
        fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    done
    for k in h hFinal; do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    done
    fd -entry endTime -set 1 "$c/system/controlDict"
    fd -entry writeInterval -set 0.5 "$c/system/controlDict"
    fd -entry writePrecision -set 15 "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    for k in "$v" "${v}_g" "${v}_Omega"; do rm -rf "$k"; cp -r "$c" "$k"; done
    fd -entry g -set "g [0 1 -2 0 0 0 0] (0 0 -9.81981)" "${v}_g/constant/gravitationalProperties"
    fd -entry Omega -set "Omega [0 0 -1 0 0 0 0] (0 0 7.299292e-5)" "${v}_Omega/constant/gravitationalProperties"
    (cd "$c" && shallowWaterFoam > log.shallowWaterFoam 2>&1) || { echo "$name: shallowWaterFoam failed"; tail "$c/log.shallowWaterFoam"; exit 1; }
    for k in "$v" "${v}_g" "${v}_Omega"; do
        vela "$k" "$k/log.vela" || { echo "$name: vela failed"; tail "$k/log.vela"; fail=1; return; }
    done
    grep -q "^VelaCFD .* vela (shallowWaterFoam)" "$v/log.vela" || { echo "$name: vela did not run shallowWaterFoam"; fail=1; }
    echo "== $name (vela as shallowWaterFoam, 10 steps)"
    for t in 0.5 1; do
        python3 "$HERE/compare_fields.py" "$v/$t" "$c/$t" 1e-9 h hU phi U hTotal || fail=1
    done
    # Every file OpenFOAM writes, with OpenFOAM's dimensions (OpenFOAM reads
    # them back when it continues from VelaCFD's files: phi is hU's flux).
    for k in "$c"/1/*; do
        [ -f "$k" ] || continue
        if [ ! -f "$v/1/${k##*/}" ]; then
            echo "  VelaCFD did not write ${k##*/}"; fail=1
        elif [ "$(grep -m1 '^dimensions' "$k" | tr -s ' ')" != "$(grep -m1 '^dimensions' "$v/1/${k##*/}" | tr -s ' ')" ]; then
            echo "  ${k##*/}: dimensions differ from OpenFOAM's"; fail=1
        fi
    done
    for k in g Omega; do
        if python3 "$HERE/compare_fields.py" "${v}_$k/1" "$c/1" 1e-9 h hU phi > "${v}_$k/compare.txt"; then
            echo "  must-fail control ($k x 1.001): PASSED the comparison"; cat "${v}_$k/compare.txt"; fail=1
        else
            echo "  must-fail control ($k x 1.001): detected (as required)"
        fi
    done
}
shallowWaterGate

# cavityRefineParallel: cavityRefine decomposed over 3 processors (simple
# 3 1 1, so that refined cells meet the processor boundaries) and run with
# pimpleFoam -parallel and vela -parallel. v1912 selects the cells on each
# processor from that processor's own cells (a point value averages only
# its cells there) and keeps the refinement consistent across processors;
# the children of a cell stay on its processor. Each processor's fields
# are compared cell by cell (compare_refined.py); the must-fail control
# changes nu by 0.1%.
amrParallelGate() {  # name base-case nProcs end [mesh: keep the base case's mesh and zones]
    local name=$1 n=$3 end=$4 keep=${5:-}
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    local c="$WORK/$name" v="$WORK/${name}_vela" k p t
    rm -rf "$c" && mkdir -p "$c" && cp -r "$WORK/$2/0" "$WORK/$2/constant" "$WORK/$2/system" "$c/"
    [ "$keep" = mesh ] || rm -rf "$c/constant/polyMesh"
    rm -f "$c/constant/MRFProperties"  # MRF next to processor patches is refused
    rm -rf "$c"/[1-9]* "$c"/0.[0-9]* "$c"/processor*
    fd -entry endTime -set "$end" "$c/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s 1 1); delta 0.001; }\n' \
        "$n" "$n" > "$c/system/decomposeParDict"
    (cd "$c" && { [ "$keep" = mesh ] || blockMesh > log.blockMesh 2>&1; } && decomposePar > log.decomposePar 2>&1) ||
        { echo "$name: blockMesh/decomposePar failed"; fail=1; return; }
    for k in "$v" "${v}_control"; do rm -rf "$k"; cp -r "$c" "$k"; done
    fd -entry nu -set 0.01001 "${v}_control/constant/transportProperties"
    (cd "$c" && $MPIRUN -np "$n" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
        { echo "$name: pimpleFoam -parallel failed"; tail "$c/log.pimpleFoam"; fail=1; return; }
    for k in "$v" "${v}_control"; do
        (cd "$k" && OMP_NUM_THREADS=1 $MPIRUN -np "$n" "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err) ||
            { echo "$name: vela -parallel failed in $k"; tail "$k/log.vela" "$k/log.vela.err"; fail=1; return; }
    done
    echo "== $name (vela -parallel as pimpleFoam -parallel, $n processors)"
    for ((p = 0; p < n; ++p)); do
        for t in "$end"; do
            python3 "$HERE/compare_refined.py" "$v/processor$p" "$t" "$c/processor$p" "$t" 1e-10 U p phi Uf cellLevel ||
                fail=1
        done
        if [ "$keep" = mesh ]; then
            python3 "$HERE/compare_zones.py" "$v/processor$p" "$c/processor$p" "$end" || fail=1
        fi
    done
    if python3 "$HERE/compare_refined.py" "${v}_control/processor0" "$end" "$c/processor0" "$end" 1e-10 U p > /dev/null 2>&1; then
        echo "  must-fail control: NOT detected"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
amrParallelGate cavityRefineParallel cavityRefine 3 0.1
# With zones: cavityRefine2DMRF's cellZone (without the MRF) and
# prismRefineZones' faceZones and pointZone, decomposed with their zones;
# the zone members are compared on each processor.
amrParallelGate cellZoneRefineParallel cavityRefine2DMRF 3 0.05 mesh
amrParallelGate prismRefineZonesParallel prismRefineZones 2 0.02 mesh

# pitzDailyPIDControlParallel: the transient pressurePIDControlInletVelocity
# case decomposed over 2 processors across the channel (simple 1 2 1), so
# that both faceZones and the inlet are split between the processors and no
# zone face lies on a processor patch. v1912 takes the inlet flow rate,
# area and density and the zone areas, centres and pressures with gSum and
# reduce (whole patch, whole zone); the must-fail control sets deltaP 10.01
# (5% in U). The flow rate amplifies round-off, so 1e-6 (4e-8 seen).
pidParallelGate() {
    local name=pitzDailyPIDControlParallel n=2 end=0.002
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    local c="$WORK/$name" v="$WORK/${name}_vela" k p
    rm -rf "$c" && mkdir -p "$c" && cp -r "$WORK/pitzDailyPIDControl/0" "$WORK/pitzDailyPIDControl/constant" \
        "$WORK/pitzDailyPIDControl/system" "$c/"
    rm -rf "$c"/[1-9]* "$c"/0.[0-9]* "$c"/processor*
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (1 %s 1); delta 0.001; }\n' \
        "$n" "$n" > "$c/system/decomposeParDict"
    (cd "$c" && decomposePar > log.decomposePar 2>&1) || { echo "$name: decomposePar failed"; fail=1; return; }
    for k in "$v" "${v}_control"; do rm -rf "$k"; cp -r "$c" "$k"; done
    for ((p = 0; p < n; ++p)); do
        fd -entry boundaryField/inlet/deltaP -set 10.01 "${v}_control/processor$p/0/U"
    done
    (cd "$c" && $MPIRUN -np "$n" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
        { echo "$name: pimpleFoam -parallel failed"; tail "$c/log.pimpleFoam"; fail=1; return; }
    for k in "$v" "${v}_control"; do
        (cd "$k" && OMP_NUM_THREADS=1 $MPIRUN -np "$n" "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err) ||
            { echo "$name: vela -parallel failed in $k"; tail "$k/log.vela" "$k/log.vela.err"; fail=1; return; }
    done
    echo "== $name (vela -parallel as pimpleFoam -parallel, $n processors)"
    for ((p = 0; p < n; ++p)); do
        python3 "$HERE/compare_fields.py" "$v/processor$p/$end" "$c/processor$p/$end" 1e-6 U p phi k epsilon nut ||
            fail=1
    done
    if python3 "$HERE/compare_fields.py" "${v}_control/processor0/$end" "$c/processor0/$end" 1e-6 U p phi \
        > /dev/null 2>&1; then
        echo "  must-fail control (deltaP 10.01): NOT detected"
        fail=1
    else
        echo "  must-fail control (deltaP 10.01): detected (as required)"
    fi
}
pidParallelGate

# movingConeParallel: movingCone decomposed over 2 processors (simple 2 1 1)
# and run with pimpleFoam -parallel and vela -parallel for 3 steps. The
# wedge point correction takes the wedge patch's normal averaged over all
# processors (gAverage), as the wedge and symmetryPlane point constraints
# do; a processor's own average tilts its points' z by 1e-8. Each
# processor's fields are compared; the must-fail control changes nu by 0.1%.
movingParallelGate() {  # name base-case nProcs end
    local name=$1 n=$3 end=$4
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    local c="$WORK/$name" v="$WORK/${name}_vela" k p nu
    rm -rf "$c" && mkdir -p "$c" && cp -r "$WORK/$2/0" "$WORK/$2/constant" "$WORK/$2/system" "$c/"
    rm -rf "$c"/[1-9]* "$c"/0.[0-9]* "$c"/processor*
    fd -entry endTime -set "$end" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    # Solved to 1e-15: at the base case's 1e-12 the pressure is only fixed to
    # ~2e-10 (two converged GAMG paths, natural or multicolour Gauss-Seidel,
    # land up to 2e-10 apart; at 1e-15 both are within 1e-12 of OpenFOAM).
    for k in p pFinal U UFinal '"pcorr.*"' cellMotionUx; do
        fd -entry "solvers/$k/tolerance" -set 1e-15 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s 1 1); delta 0.001; }\n' \
        "$n" "$n" > "$c/system/decomposeParDict"
    (cd "$c" && decomposePar > log.decomposePar 2>&1) || { echo "$name: decomposePar failed"; fail=1; return; }
    for k in "$v" "${v}_control"; do rm -rf "$k"; cp -r "$c" "$k"; done
    nu=$(foamDictionary -entry nu -value "$c/constant/transportProperties" | awk '{print $NF}')
    fd -entry nu -set "$(python3 -c "print(repr(float('$nu') * 1.001))")" "${v}_control/constant/transportProperties"
    (cd "$c" && $MPIRUN -np "$n" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
        { echo "$name: pimpleFoam -parallel failed"; tail "$c/log.pimpleFoam"; fail=1; return; }
    for k in "$v" "${v}_control"; do
        (cd "$k" && OMP_NUM_THREADS=1 $MPIRUN -np "$n" "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err) ||
            { echo "$name: vela -parallel failed in $k"; tail "$k/log.vela" "$k/log.vela.err"; fail=1; return; }
    done
    echo "== $name (vela -parallel as pimpleFoam -parallel, $n processors)"
    for ((p = 0; p < n; ++p)); do
        python3 "$HERE/compare_refined.py" "$v/processor$p" "$end" "$c/processor$p" "$end" 1e-10 U p phi meshPhi cellMotionUx ||
            fail=1
    done
    if python3 "$HERE/compare_refined.py" "${v}_control/processor0" "$end" "$c/processor0" "$end" 1e-10 U p > /dev/null 2>&1; then
        echo "  must-fail control: NOT detected"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
movingParallelGate movingConeParallel movingCone 2 1.5e-05

# cavityRefineParallelRestart / cavityRefineParallelFromVela: the decomposed
# run restarted at 0.04 from the processor meshes OpenFOAM (Restart) or
# Vela (FromVela) wrote, as pimpleFoam -parallel restarts it. The
# processor meshes are assembled into one for the refinement engine, and
# the first step after the restart unrefines cells refined before it.
amrParallelRestartGate() {  # name source-case start end nProcs reference-run [zones]
    local name=$1 src=$2 start=$3 end=$4 n=$5 zones=${7:-}
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then return; fi
    [ -d "$src/processor0/$start" ] || { echo "$name: no $src/processor0/$start"; fail=1; return; }
    local ref="$WORK/$6" c="$WORK/$name" k p
    for k in "$c" "${c}_control"; do
        rm -rf "$k" && mkdir -p "$k" && cp -r "$src/0" "$src/constant" "$src/system" "$k/"
        for ((p = 0; p < n; ++p)); do
            mkdir -p "$k/processor$p" && cp -r "$src/processor$p/constant" "$src/processor$p/$start" "$k/processor$p/"
        done
        fd -entry startFrom -set latestTime "$k/system/controlDict"
    done
    fd -entry nu -set 0.01001 "${c}_control/constant/transportProperties"
    if ! [ -d "$ref/processor0/$end" ]; then
        rm -rf "$ref" && cp -r "$c" "$ref"
        (cd "$ref" && $MPIRUN -np "$n" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
            { echo "$name: pimpleFoam -parallel restart failed"; tail "$ref/log.pimpleFoam"; fail=1; return; }
    fi
    for k in "$c" "${c}_control"; do
        (cd "$k" && OMP_NUM_THREADS=1 $MPIRUN -np "$n" "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err) ||
            { echo "$name: vela -parallel failed in $k"; tail "$k/log.vela" "$k/log.vela.err"; fail=1; return; }
    done
    echo "== $name (vela -parallel restarted at $start as pimpleFoam -parallel, $n processors)"
    for ((p = 0; p < n; ++p)); do
        python3 "$HERE/compare_refined.py" "$c/processor$p" "$end" "$ref/processor$p" "$end" 1e-10 U p phi Uf cellLevel ||
            fail=1
        [ -z "$zones" ] || python3 "$HERE/compare_zones.py" "$c/processor$p" "$ref/processor$p" "$end" || fail=1
    done
    if python3 "$HERE/compare_refined.py" "${c}_control/processor0" "$end" "$ref/processor0" "$end" 1e-10 U p > /dev/null 2>&1; then
        echo "  must-fail control: NOT detected"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
if [ -z "${VELA_CASES:-}" ] || [[ cavityRefineParallel =~ $VELA_CASES ]]; then
    rm -rf "$WORK/cavityRefineParallelRestart_of"
    amrParallelRestartGate cavityRefineParallelRestart "$WORK/cavityRefineParallel" 0.04 0.1 3 cavityRefineParallelRestart_of
    amrParallelRestartGate cavityRefineParallelFromVela "$WORK/cavityRefineParallel_vela" 0.04 0.1 3 \
        cavityRefineParallelRestart_of
fi
# prismRefineZonesParallelRestart: the zones of the processor meshes are
# assembled too; the step after the restart unrefines.
if [ -z "${VELA_CASES:-}" ] || [[ prismRefineZonesParallel =~ $VELA_CASES ]]; then
    rm -rf "$WORK/prismRefineZonesParallelRestart_of"
    amrParallelRestartGate prismRefineZonesParallelRestart "$WORK/prismRefineZonesParallel" 0.01 0.02 2 \
        prismRefineZonesParallelRestart_of zones
fi

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in nu gives different bytes.
d="$WORK/pitzDailyKEpsilon_determinism"
# The case itself, as the loop above copies it for vela. The loop skips it
# when CI runs the pitzDaily cases on another runner (VELA_SKIP_CASES).
src="$WORK/pitzDailyKEpsilon_vela"
if [ ! -d "$src" ]; then
    src="$WORK/pitzDailyKEpsilon"
    if [ -f "$src/system/blockMeshDict" ] && [ ! -f "$src/constant/polyMesh/owner" ]; then
        (cd "$src" && blockMesh > log.blockMesh 2>&1)
    fi
fi
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$src" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$HERE/perturb_nu.py" "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (pitzDailyKEpsilon, 10 iterations, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/10" "${d}2/10" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/10" "${d}ulp/10" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

# The pitzDaily tutorial as distributed (its own tolerances and
# residualControl), with k-epsilon and with k-omega SST: both codes must
# converge, to the same solution within the convergence criteria. The two
# runs follow different linear-solver paths, so the fields agree only to the
# accuracy of the converged state (a few per cent where k and omega are
# small).
tutorial() {  # name RASModel tolerance skip-cells fields...
    local name=$1 model=$2 tol=$3 skip=$4; shift 4
    local c6="$WORK/$name" v6="$WORK/${name}_vela"
    newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c6"
    fd -entry functions -remove "$c6/system/controlDict" || true
    fd -entry RAS/RASModel -set "$model" "$c6/constant/turbulenceProperties"
    (cd "$c6" && blockMesh > log.blockMesh 2>&1)
    rm -rf "$v6" && cp -r "$c6" "$v6"
    (cd "$c6" && simpleFoam > log.simpleFoam 2>&1) || { echo "$name: simpleFoam failed"; exit 1; }
    vela "$v6" "$v6/log.velaSimple" || { echo "$name: vela failed"; tail "$v6/log.velaSimple"; fail=1; }
    local nOF nV
    nOF=$(sed -n 's/^SIMPLE solution converged in \([0-9]*\) iterations.*/\1/p' "$c6/log.simpleFoam")
    nV=$(sed -n 's/^SIMPLE solution converged in \([0-9]*\) iterations.*/\1/p' "$v6/log.velaSimple")
    echo "== $name (converged in $nV iterations, OpenFOAM $nOF)"
    if [ -z "$nOF" ] || [ -z "$nV" ]; then
        echo "  not converged"; fail=1
    else
        python3 "$HERE/compare_fields.py" --skip "$skip" "$v6/$nV" "$c6/$nOF" "$tol" "$@" || fail=1
    fi
}
tutorial pitzDailyTutorial kEpsilon 5e-2 0 U p k epsilon nut
# With k-omega SST, omega in a few cells behind the step (cell 5041 and its
# neighbours) alternates between ~2e3 and ~8e3 from one iteration to the
# next in OpenFOAM too, and can spike to ~1e5 on the iteration where the
# residualControl stops either code. Those 5 cells (0.04%) are left out.
tutorial pitzDailyKOmegaSSTTutorial kOmegaSST 2e-1 5 U p k omega nut

# backwardFacingStep2D as distributed: 2000 iterations without reaching
# residualControl in either code (the separated flow keeps changing by about
# 1% between iteration 1900 and 2000 in OpenFOAM itself), so the fields at
# 2000 are compared in the L2 norm.
c10="$WORK/backwardFacingStep2DTutorial"
newCase "$TUT/incompressible/simpleFoam/backwardFacingStep2D" "$c10"
fd -entry functions -remove "$c10/system/controlDict" || true
fd -entry purgeWrite -set 0 "$c10/system/controlDict"
fd -entry writeInterval -set 2000 "$c10/system/controlDict"
(cd "$c10" && blockMesh > log.blockMesh 2>&1)
v10="$WORK/backwardFacingStep2DTutorial_vela"
rm -rf "$v10" && cp -r "$c10" "$v10"
(cd "$c10" && simpleFoam > log.simpleFoam 2>&1) || { echo "backwardFacingStep2DTutorial: simpleFoam failed"; exit 1; }
vela "$v10" "$v10/log.velaSimple" || { echo "backwardFacingStep2DTutorial: vela failed"; tail "$v10/log.velaSimple"; fail=1; }
echo "== backwardFacingStep2DTutorial (2000 iterations, L2 norm)"
python3 "$HERE/compare_fields.py" --l2 "$v10/2000" "$c10/2000" 5e-2 U p k omega nut || fail=1

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all solver validation checks passed"
