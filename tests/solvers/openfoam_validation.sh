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
declare -A tolerance=() controlNu=()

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

# Same cavity with CrankNicolson 0.9. The ddt term matches OpenFOAM exactly,
# but the ddtCorr flux term is an approximation (reported as such), so this
# case has a looser tolerance (2e-3) and its control changes nu by 1%.
cCN="$WORK/cavityCrankNicolson"
newCase "$c" "$cCN"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$cCN/system/fvSchemes"
# Compared at t = 0.05 (10 steps), while the flow still develops: by t = 0.5
# it is nearly steady and the ddtCorr difference is no longer visible.
fd -entry endTime -set 0.05 "$cCN/system/controlDict"
fd -entry writeInterval -set 10 "$cCN/system/controlDict"
cases+=("cavityCrankNicolson pimpleFoam velaPimple 0.05 U p phi")
tolerance[cavityCrankNicolson]=2e-3
controlNu[cavityCrankNicolson]=1.01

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

# airFoil2D (Spalart-Allmaras) with freestreamVelocity on the far field.
# The pressure uses plain conditions (freestreamPressure is approximated).
# renumberMesh puts the tutorial mesh's faces in upper-triangular order.
c2a="$WORK/airFoil2D"
newCase "$TUT/incompressible/simpleFoam/airFoil2D" "$c2a"
(cd "$c2a" && renumberMesh -overwrite > log.renumberMesh 2>&1) || { echo "airFoil2D: renumberMesh failed"; exit 1; }
fd -entry endTime -set 10 "$c2a/system/controlDict"
fd -entry writeInterval -set 10 "$c2a/system/controlDict"
tight "$c2a" p U nuTilda
bc "$c2a" p inlet "type zeroGradient;"
bc "$c2a" p outlet "type fixedValue; value uniform 0;"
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

# Transient pitzDaily with k-epsilon (pimpleFoam tutorial: PIMPLE in PISO
# mode, adjustable time step, Final solver settings).
c5="$WORK/pitzDailyKEpsilonPimple"
newCase "$TUT/incompressible/pimpleFoam/RAS/pitzDaily" "$c5"
fd -entry functions -remove "$c5/system/controlDict" || true
tight "$c5" p pFinal '"(U|k|epsilon)"' '"(U|k|epsilon)Final"'
fd -entry endTime -set 0.002 "$c5/system/controlDict"
fd -entry writeInterval -set 0.002 "$c5/system/controlDict"
cases+=("pitzDailyKEpsilonPimple pimpleFoam velaPimple 0.002 U p phi k epsilon nut")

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

# LES of pitzDaily (pisoFoam tutorial) with the Smagorinsky, WALE and kEqn
# models and the cubeRootVol, maxDeltaxyz, Prandtl, vanDriest, smooth and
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
for les in Smagorinsky:cubeRootVol WALE:cubeRootVol kEqn:cubeRootVol Smagorinsky:maxDeltaxyz kEqn:Prandtl \
    Smagorinsky:vanDriest kEqn:vanDriest WALE:smooth Smagorinsky:maxDeltaxyzCubeRoot; do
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
    [ "$model" = kEqn ] && fields="$fields k"
    cases+=("$n pisoFoam velaPimple 0.0002 $fields")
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
# Periodic laminar channel: cyclic in x and z, walls in y, pimpleFoam from a
# smooth non-uniform velocity that is periodic in x and z (generated at the
# cell centres of the uniform blockMesh grid, so no postProcess is needed).
c16="$WORK/channelCyclic"
rm -rf "$c16" && mkdir -p "$c16/0" "$c16/constant" "$c16/system"
cat > "$c16/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 1) (2 0 1) (2 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (16 12 8) simpleGrading (1 1 1) );
edges ();
boundary
(
    left   { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right  { type cyclic; neighbourPatch left;  faces ((1 2 6 5)); }
    front  { type cyclic; neighbourPatch back;  faces ((0 3 2 1)); }
    back   { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }
    walls  { type wall; faces ((0 1 5 4) (3 7 6 2)); }
);
DICT
cat > "$c16/system/controlDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.1; deltaT 0.01;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable true;
DICT
cat > "$c16/system/fvSchemes" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
DICT
cat > "$c16/system/fvSolution" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    pFinal { $p; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
DICT
cat > "$c16/constant/transportProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian;
nu 0.01;
DICT
cat > "$c16/constant/turbulenceProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType laminar;
DICT
cat > "$c16/0/p" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { walls { type zeroGradient; } "(left|right|front|back)" { type cyclic; } }
FIELD
python3 - "$c16/0/U" <<'PY'
import math, sys
U = []
for k in range(8):
    for j in range(12):
        for i in range(16):
            x, y, z = (i + 0.5) / 8, (j + 0.5) / 12, (k + 0.5) / 8
            wy = math.sin(math.pi * y)
            U.append("(%.12g %.12g %.12g)" % (wy * (1 + 0.3 * math.sin(math.pi * x) * math.cos(2 * math.pi * z)),
                                              0.2 * wy * wy * math.cos(math.pi * x) * math.sin(2 * math.pi * z),
                                              0.25 * wy * math.sin(math.pi * x + 0.5)))
open(sys.argv[1], "w").write(
    "FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n"
    "dimensions [0 1 -1 0 0 0 0];\n"
    "internalField nonuniform List<vector> %d\n(\n%s\n);\n" % (len(U), "\n".join(U)) +
    "boundaryField { walls { type noSlip; } \"(left|right|front|back)\" { type cyclic; } }\n")
PY
cases+=("channelCyclic pimpleFoam velaPimple 0.1 U p phi")

# Steady duct with k-omega SST, walls in y and cyclic front/back in z, with an
# inlet profile that is periodic in z so that the flow crosses the coupling
# (and the wall distance is computed through it).
c17="$WORK/ductCyclicKOmegaSST"
rm -rf "$c17" && mkdir -p "$c17/0" "$c17/constant" "$c17/system"
cat > "$c17/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 1) (4 0 1) (4 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 16 6) simpleGrading (1 ((0.5 0.5 4) (0.5 0.5 0.25)) 1) );
edges ();
boundary
(
    inlet  { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    front  { type cyclic; neighbourPatch back;  faces ((0 3 2 1)); }
    back   { type cyclic; neighbourPatch front; faces ((4 5 6 7)); }
    walls  { type wall; faces ((0 1 5 4) (3 7 6 2)); }
);
DICT
cat > "$c17/system/controlDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 20; deltaT 1;
writeControl timeStep; writeInterval 20; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable true;
DICT
cat > "$c17/system/fvSchemes" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
DICT
cat > "$c17/system/fvSolution" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
    "(U|k|omega|epsilon)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
DICT
cat > "$c17/constant/transportProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel Newtonian;
nu 1e-4;
DICT
cat > "$c17/constant/turbulenceProperties" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }
DICT
(cd "$c17" && blockMesh > log.blockMesh 2>&1)
python3 - "$c17" <<'PY'
import math, re, sys
c = sys.argv[1]
def foamList(name):
    t = open(c + "/constant/polyMesh/" + name).read()
    t = re.sub(r"FoamFile\s*\{[^}]*\}", "", t)
    m = re.search(r"(\d+)\s*\(", t)
    return t[m.end():]
pts = [tuple(map(float, x.split())) for x in re.findall(r"\(([-0-9.e ]+)\)", foamList("points"))]
faces = [list(map(int, f.split())) for f in re.findall(r"\d+\(([0-9 ]+)\)", foamList("faces"))]
b = open(c + "/constant/polyMesh/boundary").read()
m = re.search(r"inlet\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);", b)
n, start = int(m.group(1)), int(m.group(2))
U = []
for f in faces[start:start + n]:
    z = sum(pts[i][2] for i in f) / len(f)
    U.append("(%.12g 0 %.12g)" % (1 + 0.2 * math.sin(2 * math.pi * z), 0.1 * math.cos(2 * math.pi * z)))
def hdr(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
d = c + "/0"
cyc = '"(front|back)" { type cyclic; }'
open(d + "/U", "w").write(hdr("volVectorField", "U", "[0 1 -1 0 0 0 0]") +
    "internalField uniform (1 0 0);\nboundaryField\n{\n"
    "    inlet { type fixedValue; value nonuniform List<vector> %d\n(\n%s\n); }\n" % (len(U), "\n".join(U)) +
    "    outlet { type zeroGradient; }\n    walls { type noSlip; }\n    %s\n}\n" % cyc)
open(d + "/p", "w").write(hdr("volScalarField", "p", "[0 2 -2 0 0 0 0]") +
    "internalField uniform 0;\nboundaryField\n{\n    inlet { type zeroGradient; }\n"
    "    outlet { type fixedValue; value uniform 0; }\n    walls { type zeroGradient; }\n    %s\n}\n" % cyc)
open(d + "/k", "w").write(hdr("volScalarField", "k", "[0 2 -2 0 0 0 0]") +
    "internalField uniform 0.00375;\nboundaryField\n{\n    inlet { type fixedValue; value uniform 0.00375; }\n"
    "    outlet { type zeroGradient; }\n    walls { type kqRWallFunction; value uniform 0.00375; }\n    %s\n}\n" % cyc)
open(d + "/omega", "w").write(hdr("volScalarField", "omega", "[0 0 -1 0 0 0 0]") +
    "internalField uniform 4;\nboundaryField\n{\n    inlet { type fixedValue; value uniform 4; }\n"
    "    outlet { type zeroGradient; }\n    walls { type omegaWallFunction; value uniform 4; }\n    %s\n}\n" % cyc)
open(d + "/nut", "w").write(hdr("volScalarField", "nut", "[0 2 -1 0 0 0 0]") +
    "internalField uniform 0;\nboundaryField\n{\n    inlet { type calculated; value uniform 0; }\n"
    "    outlet { type calculated; value uniform 0; }\n    walls { type nutkWallFunction; value uniform 0; }\n    %s\n}\n" % cyc)
PY
cases+=("ductCyclicKOmegaSST simpleFoam velaSimple 20 U p phi k omega nut")

# The same duct with k-epsilon (wall functions next to the coupling).
c18="$WORK/ductCyclicKEpsilon"
newCase "$c17" "$c18"
rm -f "$c18/0/omega"
fd -entry RAS/RASModel -set kEpsilon "$c18/constant/turbulenceProperties"
fd -entry "divSchemes/div(phi,omega)" -remove "$c18/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c18/system/fvSchemes"
cat > "$c18/0/epsilon" <<'FIELD'
FoamFile { version 2.0; format ascii; class volScalarField; object epsilon; }
dimensions [0 2 -3 0 0 0 0];
internalField uniform 0.0135;
boundaryField
{
    inlet  { type fixedValue; value uniform 0.0135; }
    outlet { type zeroGradient; }
    walls  { type epsilonWallFunction; value uniform 0.0135; }
    "(front|back)" { type cyclic; }
}
FIELD
cases+=("ductCyclicKEpsilon simpleFoam velaSimple 20 U p phi k epsilon nut")
# Generalised-Newtonian (strain-rate dependent) viscosity: laminar
# pitzDaily with a shear-thinning CrossPowerLaw fluid (simpleFoam), and the
# cavity with HerschelBulkley and BirdCarreau fluids (pimpleFoam). The
# controls perturb nu0.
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
cases+=("cavityBirdCarreau pimpleFoam velaPimple 0.5 U p phi")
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
pipeCase() {  # dir patchType [refine]
    local c=$1
    newCase "$TUT/incompressible/simpleFoam/pipeCyclic" "$c"
    rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
    sed -i "s/type cyclicAMI;/type $2;/" "$c/system/blockMeshDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1)
    if [ "${3:-}" = refine ]; then
        # Refine without fields (the coded inlet would need compiling), then
        # start again from the uniform 0.orig fields.
        rm -rf "$c/0"
        (cd "$c" && topoSet > log.topoSet 2>&1 && refineHexMesh c0 -overwrite > log.refineHexMesh 2>&1)
        rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
    fi
    tight "$c" p
    fd -entry solvers/pFinal -remove "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)Final" -remove "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)/tolerance" -set 1e-12 "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/(U|k|epsilon)/maxIter" -set 5000 "$c/system/fvSolution"
    fd -entry PIMPLE -remove "$c/system/fvSolution"
    fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution"
    fd -entry "divSchemes/div(phi,U)" -set "bounded Gauss linearUpwind grad(U)" "$c/system/fvSchemes"
    fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
    fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c/system/fvSchemes"
    fd -entry endTime -set 10 "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    python3 "$HERE/swirl_inlet.py" "$c"
}
c19="$WORK/pipeCyclicRotational"
pipeCase "$c19" cyclic
cases+=("pipeCyclicRotational simpleFoam velaSimple 10 U p phi k epsilon nut")

# The tutorial as it is meant to be: cyclicAMI sides, first on the original
# (matching) faces, then with the cells next to part of side1 refined
# (refineHexMesh), so the AMI weights interpolate across non-matching faces.
c20="$WORK/pipeCyclicAMI"
pipeCase "$c20" cyclicAMI
cases+=("pipeCyclicAMI simpleFoam velaSimple 10 U p phi k epsilon nut")
c21="$WORK/pipeCyclicAMIRefined"
pipeCase "$c21" cyclicAMI refine
cases+=("pipeCyclicAMIRefined simpleFoam velaSimple 10 U p phi k epsilon nut")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name ofSolver velaSolver t fields <<<"$entry"
    # VELA_CASES=<regex>: run only the matching tight cases (development).
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    # Generated cases may bring their own (refined) mesh.
    if [ -f "$c/system/blockMeshDict" ] && [ ! -f "$c/constant/polyMesh/owner" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1)
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $ofSolver > log.$ofSolver 2>&1) || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela ($velaSolver) failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($ofSolver)" "$v/log.vela" || { echo "$name: vela did not run $ofSolver"; fail=1; }
    echo "== $name (vela as $ofSolver, t = $t)"
    tol=${tolerance[$name]:-1e-6}
    python3 "$HERE/compare_fields.py" "$v/$t" "$c/$t" "$tol" $fields || fail=1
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
    if python3 "$HERE/compare_fields.py" "${v}_control/$t" "$c/$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu x $nuScale"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in nu gives different bytes.
d="$WORK/pitzDailyKEpsilon_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/pitzDailyKEpsilon_vela" "$d$k"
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
