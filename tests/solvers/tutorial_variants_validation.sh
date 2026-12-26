#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for v1912 tutorials that are variants of already gated
# cases (other meshes, start states, mesh converters and small extras):
# the icoFoam cavity family as its Allrun chains it (cavityFine and
# cavityGrade start from mapFields -consistent of the previous case,
# cavityClipped from mapFields with a mapFieldsDict, cavityHighRe continues
# cavity at nu = 1e-3), cavityMappingTest (mapFields function object onto
# a coarse region), elbow (fluentMeshToFoam mesh), pisoFoam porousBlockage,
# simpleFoam pitzDaily with a frozen RAS model (turbulence off), both
# rhoPimpleFoam helmholtzResonance plenum models, simpleFoam
# windAroundBuildings and motorBike (snappyHexMesh meshes, coarsened),
# pimpleFoam ellipsekkLOmega (mirrored mesh, kkLOmega) and decayIsoTurb
# (createBoxTurb start, energySpectrum), createZeroDirectory motorBike,
# chtMultiRegionFoam snappyMultiRegionHeater (first step, aliasing emulated),
# pisoFoam LES motorBike (DDES restart from three simpleFoam iterations),
# every scheme of the scalarTransportFoam divergenceExample, and the
# damBreak fine-mesh variants (interFoam, multiphaseInterFoam,
# multiphaseEulerFoam) and the interFoam sloshing tanks on moving meshes.
#
# OpenFOAM prepares every start state (meshes, mapFields), then both codes
# run the same steps with tight linear solvers and the written fields are
# compared. Each comparison has a must-fail control (viscosity x 1.001, or
# the case's own control) that must be detected.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/tutorial_variants_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: tutorial_variants_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v icoFoam >/dev/null || { echo "OpenFOAM is not sourced (icoFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v icoFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
tight() {  # case, solver dictionary keys... (keys the case lacks are skipped)
    local c=$1; shift
    for k in "$@"; do
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2>/dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 12 "$c/system/controlDict"
}
newCase() {  # src dst
    rm -rf "${2:?}"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "${2:?}"/[1-9]* "${2:?}"/0.[0-9]* "${2:?}"/log.* "${2:?}"/postProcessing
}
run() {  # case application [args...]: an OpenFOAM step of the preparation
    local c=$1 app=$2; shift 2
    (cd "$c" && "$app" "$@" > "log.$app" 2>&1) || { echo "$(basename "$c"): $app failed"; tail "$c/log.$app"; exit 1; }
}
times() {  # case endTime writeInterval (timeStep write control)
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry writeControl -set timeStep "$1/system/controlDict"
    fd -entry writeInterval -set "$3" "$1/system/controlDict"
}

# Ubuntu's OpenFOAM v1912 aborts in functionObjectList::read() on its SHA1
# stream: cases with function objects preload a library returning a fixed
# digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

# --- cases -------------------------------------------------------------------
# "name application time fields...": run both codes from the prepared case
# $WORK/<name>, compare <time>/fields.
cases=()
declare -A tolerance=() control=() extraCompare=() postCheck=() replay=() velaEnv=()

ICO="$TUT/incompressible/icoFoam"
# cavity itself (the source of the mapped starts), run by OpenFOAM only.
cav="$WORK/src_cavity"
newCase "$ICO/cavity/cavity" "$cav"
tight "$cav" p pFinal U
run "$cav" blockMesh
run "$cav" icoFoam

# cavityFine: 41 x 41 cells from cavity's 0.5 (mapFields -consistent),
# deltaT 0.0025 as the Allrun sets it.
c="$WORK/cavityFine"
newCase "$ICO/cavity/cavity" "$c"
sed -i 's/20 20 1/41 41 1/' "$c/system/blockMeshDict"
fd -entry startTime -set 0.5 "$c/system/controlDict"
fd -entry deltaT -set 0.0025 "$c/system/controlDict"
times "$c" 0.55 20
tight "$c" p pFinal U
run "$c" blockMesh
run "$c" mapFields "$cav" -sourceTime latestTime -consistent
cases+=("cavityFine icoFoam 0.55 U p phi")

# cavityGrade (graded blocks) from cavityFine's 0.55 state, -consistent.
c="$WORK/cavityGrade"
newCase "$ICO/cavity/cavityGrade" "$c"
src="$WORK/src_cavityFine"
newCase "$WORK/cavityFine" "$src"
cp -r "$WORK/cavityFine/0.5" "$src/" && run "$src" icoFoam
fd -entry startTime -set 0.55 "$c/system/controlDict"
times "$c" 0.6 20
tight "$c" p pFinal U
run "$c" blockMesh
run "$c" mapFields "$src" -sourceTime latestTime -consistent
cases+=("cavityGrade icoFoam 0.6 U p phi")

# cavityHighRe: cavity continued from 0.5 at nu = 1e-3.
c="$WORK/cavityHighRe"
newCase "$ICO/cavity/cavity" "$c"
sed -i 's/0\.01/0.001/' "$c/constant/transportProperties"
fd -entry startFrom -set latestTime "$c/system/controlDict"
times "$c" 0.6 20
tight "$c" p pFinal U
run "$c" blockMesh
cp -r "$cav/0.5" "$c/"
rm -rf "$c/0.5/uniform"
cases+=("cavityHighRe icoFoam 0.6 U p phi")

# The limited schemes added with divergenceExample, on the velocity:
# the V forms (limiter from the direction of steepest change) and QUICK
# on |U|^2 (OpenFOAM's default limiting of vectors), continuing cavity's
# developed flow from 0.5 for 10 steps.
for scheme in QUICKV SFCDV SuperBeeV UMISTV QUICK SFCD "limitedCubicV 1" "limitedCubic 0.5" "filteredLinear2V 0.2 0" \
    "filteredLinear2 0.5 0.2"; do
    c="$WORK/cavity_${scheme//[ .]/_}"
    newCase "$ICO/cavity/cavity" "$c"
    fd -entry "divSchemes/div(phi,U)" -set "Gauss $scheme" "$c/system/fvSchemes"
    fd -entry startTime -set 0.5 "$c/system/controlDict"
    times "$c" 0.55 10
    tight "$c" p pFinal U
    run "$c" blockMesh
    cp -r "$cav/0.5" "$c/"
    rm -rf "$c/0.5/uniform"
    cases+=("cavity_${scheme//[ .]/_} icoFoam 0.55 U p phi")
done

# cavity_faceMDLimited: vanLeer on U limits on magSqr(U), whose gradient
# here is faceMDLimited; magSqr(U) has calculated patches, which fix the
# value, so its boundary faces take part in the limiting.
c="$WORK/cavity_faceMDLimited"
newCase "$ICO/cavity/cavity" "$c"
fd -entry "divSchemes/div(phi,U)" -set "Gauss vanLeer" "$c/system/fvSchemes"
fd -entry "gradSchemes/default" -set "faceMDLimited Gauss linear 0.5" "$c/system/fvSchemes"
fd -entry startTime -set 0.5 "$c/system/controlDict"
times "$c" 0.55 10
tight "$c" p pFinal U
run "$c" blockMesh
cp -r "$cav/0.5" "$c/"
rm -rf "$c/0.5/uniform"
cases+=("cavity_faceMDLimited icoFoam 0.55 U p phi")

# cavityClipped: the clipped-corner mesh, 0.5 mapped from cavity with the
# tutorial's mapFieldsDict (patch map lid -> movingWall, cut patches).
c="$WORK/cavityClipped"
newCase "$ICO/cavity/cavityClipped" "$c"
times "$c" 0.55 10
tight "$c" p pFinal U
run "$c" blockMesh
cp -r "$c/0" "$c/0.5"
run "$c" mapFields "$cav" -sourceTime latestTime
cases+=("cavityClipped icoFoam 0.55 U p phi")

# cavityMappingTest: mapFields function object (cellVolumeWeight, U) onto
# the coarseMesh region every step; the mapped coarse U is compared too.
c="$WORK/cavityMappingTest"
newCase "$ICO/cavityMappingTest" "$c"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
fd -entry functions/meshInterp1/writeInterval -set 10 "$c/system/controlDict"
tight "$c" p pFinal U
run "$c" blockMesh -dict system/blockMeshDict.coarse
mkdir -p "$c/constant/coarseMesh"
mv "$c/constant/polyMesh" "$c/constant/coarseMesh/"
run "$c" blockMesh -dict system/blockMeshDict.fine
cases+=("cavityMappingTest icoFoam 0.05 U p phi")
extraCompare[cavityMappingTest]="coarseMesh U"

# elbow: the Fluent mesh converted by OpenFOAM's fluentMeshToFoam.
c="$WORK/elbow"
newCase "$ICO/elbow" "$c"
times "$c" 1 20
tight "$c" p pFinal U
run "$c" fluentMeshToFoam elbow.msh
cases+=("elbow icoFoam 1 U p phi")

# Gradient and laplacian schemes that no tutorial uses (found by the
# settings sweep against v2412; all are in v1912 too), on the elbow's skewed
# triangular mesh, where grad(p) and the pressure laplacian of the cell
# field 1/A feel them. The mesh is the elbow's.
for scheme in "grad|Gauss skewCorrected linear" "grad|pointCellsLeastSquares" "grad|fourth" \
    "grad|cellLimited<cubic> 1.5 Gauss linear 1" "grad|cellLimited<Venkatakrishnan> Gauss linear 1" \
    "laplacian|Gauss harmonic corrected"; do
    kind=${scheme%%|*}
    tag=$(sed -e 's#[ <>.]#_#g' <<<"$kind ${scheme#*|}")
    c="$WORK/elbow_$tag"
    newCase "$ICO/elbow" "$c"
    fd -entry "${kind}Schemes/default" -set "${scheme#*|}" "$c/system/fvSchemes"
    times "$c" 1 20
    tight "$c" p pFinal U
    cp -r "$WORK/elbow/constant/polyMesh" "$c/constant/"
    cases+=("elbow_$tag icoFoam 1 U p phi")
done

# porousBlockage: pisoFoam with an explicitPorositySource (DarcyForchheimer)
# on a topoSet cellZone; 20 steps from the tutorial's start.
c="$WORK/porousBlockage"
newCase "$TUT/incompressible/pisoFoam/laminar/porousBlockage" "$c"
times "$c" 1 20
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; }" "$c/system/fvSolution"
tight "$c" p pFinal '"(U|k|epsilon|omega|R|nuTilda)"'
run "$c" blockMesh
run "$c" topoSet
cases+=("porousBlockage pisoFoam 1 U p phi")

# turbulence off: OpenFOAM keeps the RAS model (nut from validate() on the
# initial k and epsilon, never corrected), not a laminar run; pitzDaily
# simpleFoam with kEpsilon frozen, 20 iterations.
c="$WORK/pitzDailyFrozen"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
times "$c" 20 20
fd -entry RAS/turbulence -set off "$c/constant/turbulenceProperties"
fd -entry functions -remove "$c/system/controlDict"
tight "$c" p '"(U|k|epsilon|omega|f|v2)"'
run "$c" blockMesh
cases+=("pitzDailyFrozen simpleFoam 20 U p phi nut")

# helmholtzResonance (rhoPimpleFoam): the Allrun's two sub-cases, the
# resolved plenum and the modelled one (plenumPressure outlet), 10 steps
# of 1e-4 s with the probes function object. The modelled case starts from
# uniform fields, so its limitedLinear limiters take their branch from
# round-off once air flows in through the plenum (T apart by 1e-6 after one
# step in any two codes); it runs with linear convection instead.
for v in resolved modelled; do
    name="helmholtz_$v"
    c="$WORK/$name"
    newCase "$TUT/compressible/rhoPimpleFoam/laminar/helmholtzResonance" "$c"
    (cd "$c/system" && rm -f blockMeshDict.caseBlocks blockMeshDict.caseBoundary &&
        cp "blockMeshDict.${v}Blocks" blockMeshDict.caseBlocks &&
        cp "blockMeshDict.${v}Boundary" blockMeshDict.caseBoundary)
    times "$c" 0.001 10
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    if [ "$v" = modelled ]; then sed -i 's/Gauss limitedLinearV\? 1;/Gauss linear;/' "$c/system/fvSchemes"; fi
    tight "$c" '"(p|rho)"' '"(p|rho)Final"' '"(U|e|k|nuTilda)"' '"(U|e|k|nuTilda)Final"'
    run "$c" blockMesh
    cases+=("$name rhoPimpleFoam 0.001 p U T rho phi")
    postCheck[$name]=1
    control[$name]="sed -i 's/mu  *1.8e-05;/mu 1.8018e-05;/' constant/thermophysicalProperties"
done

# divergenceExample: scalarTransportFoam advecting a step in T across the
# diagonal with every scheme of the tutorial's schemesToTest (DT = 0, so
# the control raises the inlet T to 1.001 instead of the diffusivity);
# 100 steps of the 20000, line sample included.
# The limiters that reach 2 (MUSCL, QUICK, SuperBee, UMIST) and
# limitedLinear 0.2 (limiter 1 from r = 0.1) take their branch from values
# at round-off level ahead of the front (T ~ 1e-8 + 1e-24, or 1e-33 from
# the linear solver), so their runs drift apart within a few steps in any
# two codes (also with PBiCGStab in both). Those schemes are compared one
# step at a time: Vela restarts from OpenFOAM's state (17 digits) at a few
# times and the next step must match.
DIV="$TUT/verificationAndValidation/schemes/divergenceExample"
while read -r scheme; do
    [ -n "$scheme" ] || continue
    tag=$(sed -e 's# #_#g' -e 's#(##g' -e 's#)##g' -e 's#\.##g' <<<"$scheme")
    c="$WORK/divergence_$tag"
    newCase "$DIV" "$c"
    sed "s/DIVSCHEME/$scheme/g" "$c/system/fvSchemes.template" > "$c/system/fvSchemes"
    times "$c" 0.5 100
    tight "$c" T
    run "$c" blockMesh
    cases+=("divergence_$tag scalarTransportFoam 0.5 T")
    case "$scheme" in
        MUSCL | QUICK | SuperBee | UMIST | "limitedLinear 0.2")
            replay[divergence_$tag]="0.005 0.05 0.25 0.495"
            fd -entry writeInterval -set 1 "$c/system/controlDict"
            fd -entry purgeWrite -set 0 "$c/system/controlDict"
            fd -entry writePrecision -set 17 "$c/system/controlDict"
            ;;
    esac
    control[divergence_$tag]="sed -i 's/value *uniform 1;/value uniform 1.001;/' [0-9]*/T"
    postCheck[divergence_$tag]=1
done < "$DIV/system/schemesToTest"

# The damBreak "Fine" variants (the tutorials run them decomposed; serial
# here): interFoam laminar and RAS with the Allrun's setDamBreakFine mesh
# (46/40 x 76 cells, deltaT 5e-4) and multiphaseInterFoam's
# damBreak4phaseFine, 0.02 s with the tutorials' adjustable time step.
MP="$TUT/multiphase"
fineDamBreak() {  # case: the Allrun's setDamBreakFine edits
    sed -i -e 's/23 8/46 10/g' -e 's/19 8/40 10/g' \
        -e 's/23 42\(.*\) 1 1)/46 76\1 2 1)/g' -e 's/4 42\(.*\) 1 1)/4 76\1 2 1)/g' \
        -e 's/19 42\(.*\) 1 1)/40 76\1 2 1)/g' "$1/system/blockMeshDict"
    fd -entry deltaT -set 5e-4 "$1/system/controlDict"
}
vofCase() {  # name source end "solver keys" fine(0|1)
    local c="$WORK/$1"
    newCase "$2" "$c"
    [ -d "$c/0.orig" ] && { rm -rf "$c/0"; cp -r "$c/0.orig" "$c/0"; }
    [ -f "$c/0/alpha.water.orig" ] && cp "$c/0/alpha.water.orig" "$c/0/alpha.water"
    [ "$5" = 1 ] && fineDamBreak "$c"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set adjustable "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    # shellcheck disable=SC2086
    tight "$c" $4
    run "$c" blockMesh
    run "$c" setFields
}
vofCase damBreakFine "$MP/interFoam/laminar/damBreak/damBreak" 0.02 '"alpha.water.*" "pcorr.*" p_rgh p_rghFinal U' 1
cases+=("damBreakFine interFoam 0.02 alpha.water p_rgh U phi")
tolerance[damBreakFine]=5e-7  # MULES limiter iterations: ~1e-7, as the damBreak gate
vofCase damBreakFineRAS "$MP/interFoam/RAS/damBreak/damBreak" 0.02 '"alpha.water.*" "pcorr.*" p_rgh p_rghFinal "(U|k|epsilon).*"' 1
cases+=("damBreakFineRAS interFoam 0.02 alpha.water p_rgh U phi k epsilon nut")
tolerance[damBreakFineRAS]=5e-7
vofCase damBreak4phaseFine "$MP/multiphaseInterFoam/laminar/damBreak4phaseFine" 0.02 '"pcorr.*" p_rgh p_rghFinal U' 0
cases+=("damBreak4phaseFine multiphaseInterFoam 0.02 alpha.water alpha.oil alpha.mercury alpha.air p_rgh U phi")

# multiphaseEulerFoam damBreak4phaseFine (the 4-phase dam break on the
# fine mesh), set up as the damBreak4phase case of the Euler gate.
c="$WORK/damBreak4phaseFineEuler"
newCase "$MP/multiphaseEulerFoam/damBreak4phaseFine" "$c"
rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeControl -set adjustable "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry maxAlphaCo -remove "$c/system/controlDict"  # never read by v1912's multiphaseEulerFoam
for k in p_rgh p_rghFinal '"pcorr.*"'; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
done
run "$c" blockMesh
run "$c" setFields
# Phase velocities weighted by their phase fraction: where a phase is
# nearly absent its velocity follows round-off (U.oil 1e-6 in 3 cells).
cases+=("damBreak4phaseFineEuler multiphaseEulerFoam 0.02 alpha.water alpha.oil alpha.mercury alpha.air U.water*alpha.water U.oil*alpha.oil U.mercury*alpha.mercury U.air*alpha.air p_rgh p")

# interFoam on moving meshes: the sloshing tanks (solidBody SDA, 2-D 3-DoF,
# 3-D and 3-D 3-DoF) to 0.25 s with their adjustable time step. The tilted
# cells make the Debian v1912 build's fvc::reconstruct defect (every even
# cell here) matter, so Vela emulates it (VELA_EMULATE_V1912_ALIASING, as
# tests/multiphase/openfoam_validation.sh); without it the runs differ by
# about 30%, and the gate checks that they do. (sloshingCylinder is not
# compared: v1912 itself diverges on it here, in GAMG after 1e-105 steps.)
dynVof() {  # name tutorial mesher(blockMesh|snappy) end
    local c="$WORK/$1"
    newCase "$MP/interFoam/laminar/$2" "$c"
    cp "$c/0/alpha.water.orig" "$c/0/alpha.water"
    [ -f "$c/system/blockMeshDict.m4" ] && m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
    fd -entry endTime -set "$4" "$c/system/controlDict"
    fd -entry writeControl -set adjustable "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    sed -i '/^functions/,$d' "$c/system/controlDict"
    tight "$c" alpha.water '"alpha.water.*"' '"pcorr.*"' p_rgh p_rghFinal U
    run "$c" blockMesh
    [ "$3" = snappy ] && run "$c" snappyHexMesh -overwrite
    run "$c" setFields
}
for t in sloshingTank2D3DoF sloshingTank3D sloshingTank3D3DoF; do
    dynVof "$t" "$t" blockMesh 0.25
    cases+=("$t interFoam 0.25 alpha.water p_rgh U phi")
    velaEnv[$t]="VELA_EMULATE_V1912_ALIASING=even"
    # The codes agree to 5e-11; water nu x 1.001 moves U by only 7e-8 in
    # 0.25 s of sloshing.
    tolerance[$t]=1e-8
done

# simpleFoam windAroundBuildings on a coarser snappyHexMesh mesh (background
# blocks 13 x 10 x 5 instead of 25 x 20 x 10: 34k cells), 3 iterations. The
# tutorial's limitedLinear on k and epsilon branches on round-off from the
# uniform start (17% apart after 3 iterations, neither code wrong), so the
# gate runs the turbulence fields with bounded upwind (1e-12 then).
c="$WORK/windAroundBuildings"
newCase "$TUT/incompressible/simpleFoam/windAroundBuildings" "$c"
sed -i -e 's/^\(\s*xCells\s*\)25;/\113;/' -e 's/^\(\s*yCells\s*\)20;/\110;/' \
    -e 's/^\(\s*zCells\s*\)10;/\15;/' "$c/system/blockMeshDict"
fd -entry functions -remove "$c/system/controlDict"
(cd "$c" && LD_PRELOAD="$PRELOAD" surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1) \
    || { echo "windAroundBuildings: surfaceFeatureExtract failed"; exit 1; }
run "$c" blockMesh
(cd "$c" && LD_PRELOAD="$PRELOAD" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) \
    || { echo "windAroundBuildings: snappyHexMesh failed"; tail "$c/log.snappyHexMesh"; exit 1; }
rm -rf "${c:?}/0" && mv "$c/0.orig" "$c/0"  # snappyHexMesh may write level fields to 0
sed -i 's/bounded Gauss limitedLinear 1;/bounded Gauss upwind;/' "$c/system/fvSchemes"
times "$c" 3 1
fd -entry writeFormat -set ascii "$c/system/controlDict"
tight "$c" p '"(U|k|omega|epsilon)"'
cases+=("windAroundBuildings simpleFoam 3 U p phi k epsilon nut")

# simpleFoam motorBike, serial, on a coarser snappyHexMesh mesh (refinement
# levels 3-4 instead of 5-6: 32k cells, layers kept) from the potentialFoam
# start the Allrun makes, 3 iterations.
c="$WORK/motorBike"
newCase "$TUT/incompressible/simpleFoam/motorBike" "$c"
cp "$TUT/resources/geometry/motorBike.obj.gz" "$c/constant/triSurface/"
sed -i -e 's/level 6;/level 4;/' -e 's/level (5 6);/level (3 4);/' \
    -e 's/levels ((1E15 4));/levels ((1E15 3));/' "$c/system/snappyHexMeshDict"
fd -entry functions -remove "$c/system/controlDict"
(cd "$c" && LD_PRELOAD="$PRELOAD" surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1) \
    || { echo "motorBike: surfaceFeatureExtract failed"; exit 1; }
run "$c" blockMesh
(cd "$c" && LD_PRELOAD="$PRELOAD" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) \
    || { echo "motorBike: snappyHexMesh failed"; tail "$c/log.snappyHexMesh"; exit 1; }
rm -rf "${c:?}/0" && mv "$c/0.orig" "$c/0"  # snappyHexMesh may write level fields to 0
times "$c" 3 1
fd -entry writeFormat -set ascii "$c/system/controlDict"
tight "$c" p Phi U k omega
run "$c" potentialFoam -writephi
cases+=("motorBike simpleFoam 3 U p phi k omega nut")

# pimpleFoam ellipsekkLOmega (kkLOmega, 50000 cells) as its Allrun.pre
# meshes it, 3 steps of 1e-3 s (the tutorial adjusts its step; fixed here).
# Tight PCG/PBiCGStab instead of GAMG/smoothSolver. kl stays at its 1e-15
# floor in this start-up, where its solve cannot converge relative to the
# floor, so kl itself is not compared (nut, which takes it, is). The
# tutorial's stray `inlet` entry on the U outlet (unread by v1912) is removed
# for -strict.
c="$WORK/ellipsekkLOmega"
newCase "$TUT/incompressible/pimpleFoam/RAS/ellipsekkLOmega" "$c"
run "$c" blockMesh
run "$c" transformPoints -scale '(1.6666 1 1)'
(cd "$c" && mirrorMesh -dict system/mirrorMeshDict.X -overwrite > log.mirrorMesh.X 2>&1 &&
    mirrorMesh -dict system/mirrorMeshDict.Y -overwrite > log.mirrorMesh.Y 2>&1) ||
    { echo "ellipsekkLOmega: mirrorMesh failed"; exit 1; }
rm -rf "${c:?}/0" && cp -r "$c/0.orig" "$c/0"
run "$c" topoSet
run "$c" createPatch -overwrite
sed -i '/^ *inlet  *uniform (0 0 0);/d' "$c/0/U"
sed -i -e 's/solver  *GAMG;/solver PCG; preconditioner DIC;/' \
    -e 's/solver  *smoothSolver;/solver PBiCGStab; preconditioner DILU;/' "$c/system/fvSolution"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 0.001 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
sed -i '/^functions/,$d' "$c/system/controlDict"
times "$c" 0.003 1
tight "$c" p pFinal '"(U|kl|kt|omega)"' '"(U|kl|kt|omega)Final"'
cases+=("ellipsekkLOmega pimpleFoam 0.003 U p phi kt omega nut")

# pimpleFoam decayIsoTurb (kEqn LES) from OpenFOAM's createBoxTurb on a
# 32^3 box with 1000 modes (64^3, 5000 in the tutorial; serial rather than
# the Allrun's decomposed createBoxTurb), 5 steps with the tutorial's
# energySpectrum function object (compared too).
c="$WORK/decayIsoTurb"
newCase "$TUT/incompressible/pimpleFoam/LES/decayIsoTurb" "$c"
rm -rf "${c:?}/0" && cp -r "$c/0.orig" "$c/0"
sed -i -e 's/(64 64 64)/(32 32 32)/' -e 's/nModes      5000/nModes      1000/' "$c/constant/createBoxTurbDict"
grep -q "(32 32 32)" "$c/constant/createBoxTurbDict" || { echo "decayIsoTurb: box size not found"; exit 1; }
run "$c" createBoxTurb -createBlockMesh
run "$c" createBoxTurb
rm -f "$c/0/div(U)"
times "$c" 0.005 1
fd -entry writeFormat -set ascii "$c/system/controlDict"
tight "$c" p pFinal '"(U|k|nuTilda)"' '"(U|k|nuTilda)Final"'
cases+=("decayIsoTurb pimpleFoam 0.005 U p phi k nut")
postCheck[decayIsoTurb]=1

# preProcessing/createZeroDirectory motorBike: the motorBike mesh as above,
# 0/ from OpenFOAM's createZeroDirectory (caseProperties templates), then
# the Allrun's potentialFoam -noFunctionObjects -writephi and simpleFoam with
# the tutorial's `stopAt writeNow` (one iteration, written).
c="$WORK/czdMotorBike"
newCase "$TUT/preProcessing/createZeroDirectory/motorBike" "$c"
cp "$TUT/resources/geometry/motorBike.obj.gz" "$c/constant/triSurface/"
sed -i -e 's/level 6;/level 4;/' -e 's/level (5 6);/level (3 4);/' \
    -e 's/levels ((1E15 4));/levels ((1E15 3));/' "$c/system/snappyHexMeshDict"
fd -entry functions -remove "$c/system/controlDict" 2>/dev/null || true
(cd "$c" && LD_PRELOAD="$PRELOAD" surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1) \
    || { echo "czdMotorBike: surfaceFeatureExtract failed"; exit 1; }
run "$c" blockMesh
(cd "$c" && LD_PRELOAD="$PRELOAD" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) \
    || { echo "czdMotorBike: snappyHexMesh failed"; tail "$c/log.snappyHexMesh"; exit 1; }
rm -rf "${c:?}/0"
run "$c" createZeroDirectory
times "$c" 3 1
fd -entry writeFormat -set ascii "$c/system/controlDict"
tight "$c" p Phi U k omega
run "$c" potentialFoam -noFunctionObjects -writephi
grep -q "^stopAt *writeNow;" "$c/system/controlDict" || { echo "czdMotorBike: stopAt writeNow expected"; exit 1; }
cases+=("czdMotorBike simpleFoam 1 U p phi k omega nut")

# chtMultiRegionFoam snappyMultiRegionHeater, serial, as its Allrun meshes
# it (snappyHexMesh, splitMeshRegions -cellZones, changeDictionary per
# region; 9972 cells). On this mesh the Debian v1912 build's reconstruct
# defect (3-D form) drives bottomAir unstable from the first step (v1912
# aborts with a negative temperature in step 3; without the defect the
# flow stays calm), so the gate compares the first step with Vela
# emulating the defect, and checks that without it the step differs.
c="$WORK/snappyMultiRegionHeater"
newCase "$TUT/heatTransfer/chtMultiRegionFoam/snappyMultiRegionHeater" "$c"
rm -rf "${c:?}/constant/polyMesh/sets"
run "$c" blockMesh
(cd "$c" && LD_PRELOAD="$PRELOAD" surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 &&
    LD_PRELOAD="$PRELOAD" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) ||
    { echo "snappyMultiRegionHeater: meshing failed"; exit 1; }
rm -rf "${c:?}/0" && cp -r "$c/0.orig" "$c/0"
(cd "$c" && LD_PRELOAD="$PRELOAD" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1) ||
    { echo "snappyMultiRegionHeater: splitMeshRegions failed"; exit 1; }
for r in heater leftSolid rightSolid; do rm -f "$c/0/$r"/{nut,alphat,epsilon,k,U,p_rgh}; done
for r in bottomAir topAir heater leftSolid rightSolid; do
    (cd "$c" && LD_PRELOAD="$PRELOAD" changeDictionary -region "$r" > "log.changeDictionary.$r" 2>&1) ||
        { echo "snappyMultiRegionHeater: changeDictionary $r failed"; exit 1; }
    for k in $(foamDictionary -entry solvers -keywords "$c/system/$r/fvSolution"); do
        case $k in *rho*) continue ;; esac
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/$r/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/$r/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/$r/fvSolution"
    done
done
times "$c" 0.0012 1
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
cases+=("snappyMultiRegionHeater chtMultiRegionFoam 0.0012 bottomAir/U bottomAir/p_rgh bottomAir/phi bottomAir/T topAir/U topAir/p_rgh topAir/phi heater/T leftSolid/T")
velaEnv[snappyMultiRegionHeater]="VELA_EMULATE_V1912_ALIASING=3d"
control[snappyMultiRegionHeater]="sed -i 's/mu              1.8e-05;/mu              1.8018e-05;/' constant/bottomAir/thermophysicalProperties"
tolerance[snappyMultiRegionHeater]=1e-7

# pisoFoam LES motorBike: its steady motorBike case (snappy levels 3-4,
# refinement box level 2; 13.6k cells, serial) runs three OpenFOAM
# simpleFoam iterations from potentialFoam -initialiseUBCs (with the
# tutorial's stabilizationSchemes function objects, which its localBlended
# U scheme needs); then, as lesFiles/Allrun, the LES files replace the
# steady ones and SpalartAllmarasDDES pisoFoam restarts from that state
# (LUST unlimitedGrad U, limitedLinear nuTilda), three steps, compared.
c="$WORK/motorBikeLES"
L="$TUT/incompressible/pisoFoam/LES/motorBike"
newCase "$L/motorBike" "$c"
cp "$TUT/resources/geometry/motorBike.obj.gz" "$c/constant/triSurface/"
sed -i -e 's/level (6 8);/level (3 4);/' -e 's/levels ((1E15 5));/levels ((1E15 2));/' "$c/system/snappyHexMeshDict"
fd -entry functions -remove "$c/system/controlDict"
printf 'functions\n{\n    #include "stabilizationSchemes"\n}\n' >> "$c/system/controlDict"
mkdir -p "$c/0"
run "$c" blockMesh
(cd "$c" && LD_PRELOAD="$PRELOAD" snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) \
    || { echo "motorBikeLES: snappyHexMesh failed"; tail "$c/log.snappyHexMesh"; exit 1; }
find "$c" -iname '*level*' -type f -delete
rm -rf "${c:?}/0" && cp -r "$c/0.orig" "$c/0"
run "$c" potentialFoam -initialiseUBCs -writephi
run "$c" checkMesh -writeFields '(nonOrthoAngle)' -constant
# The steady stage itself (SpalartAllmaras, localBlended U from the
# stabilityBlendingFactor object: non-orthogonality read from constant/,
# PID response to the GAMG p residual field of solverInfo) is compared too.
s="$WORK/motorBikeSteady"
newCase "$c" "$s"
times "$s" 3 1
fd -entry writeFormat -set ascii "$s/system/controlDict"
fd -entry writeCompression -set off "$s/system/controlDict"
tight "$s" p Phi '"(U|nuTilda)"'
cases+=("motorBikeSteady simpleFoam 3 U p phi nuTilda nut blendedIndicatorU initialResidual:p")
tolerance[motorBikeSteady]=1e-8
times "$c" 3 3
(cd "$c" && LD_PRELOAD="$PRELOAD" simpleFoam > log.simpleFoam 2>&1) \
    || { echo "motorBikeLES: simpleFoam failed"; tail "$c/log.simpleFoam"; exit 1; }
rm -rf "${c:?}/0" "${c:?}/postProcessing" && mv "$c/3" "$c/0"
rm -rf "${c:?}/0/uniform" "$c"/0/blendedIndicator* "$c"/0/initialResidual*
cp "$L"/lesFiles/fvS* "$L/lesFiles/controlDict" "$c/system/"
cp "$L/lesFiles/turbulenceProperties" "$c/constant/"
chmod -R u+w "$c"
fd -entry functions -remove "$c/system/controlDict"
times "$c" 0.0003 1
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry 'solvers/p' -remove "$c/system/fvSolution"
fd -entry 'solvers/pFinal' -remove "$c/system/fvSolution"
fd -entry 'solvers/"(p|pFinal)"' -set '{ solver PCG; preconditioner DIC; }' "$c/system/fvSolution"
fd -entry 'solvers/"(U|k|B|nuTilda)"' -set '{ solver PBiCGStab; preconditioner DILU; }' "$c/system/fvSolution"
tight "$c" '"(p|pFinal)"' '"(U|k|B|nuTilda)"'
cases+=("motorBikeLES pisoFoam 0.0003 U p phi nuTilda nut")
tolerance[motorBikeLES]=1e-7
# The start state is far from converged (U up to ~1e3 near the bike), where
# nu x 1.001 moves the fields by only ~1e-7: the control uses nu x 1.1.
control[motorBikeLES]="sed -i 's/^nu              1.5e-05;/nu              1.65e-05;/' constant/transportProperties"

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file (environment: $runEnv)
    # shellcheck disable=SC2086
    env ${runEnv:-} "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
startOf() {  # case: the time directory a run starts from
    local c=$1 t
    t=$(foamDictionary -entry startTime -value "$c/system/controlDict")
    if [ "$(foamDictionary -entry startFrom -value "$c/system/controlDict")" = latestTime ]; then
        t=$(cd "$c" && ls -d [0-9]* | sort -g | tail -1)
    fi
    echo "$t"
}
cmpAll() {  # vela-case reference-case time tolerance fields...
    local a=$1 b=$2 t=$3 tol=$4 ok=0
    shift 4
    python3 "$HERE/compare_fields.py" "$a/$t" "$b/$t" "$tol" "$@" || ok=1
    # Function-object tables: only where the run reaches the case's end.
    if [ -n "${postCheck[$name]:-}" ] && [ "$t" = "$(foamDictionary -entry endTime -value "$b/system/controlDict")" ]; then
        python3 "$HERE/../functionObjects/compare_postprocessing.py" "$a" "$b" "$tol" || ok=1
    fi
    if [ -n "${extraCompare[$name]:-}" ]; then
        read -r region rfields <<<"${extraCompare[$name]}"
        # shellcheck disable=SC2086
        python3 "$HERE/compare_fields.py" "$a/$t/$region" "$b/$t/$region" "$tol" $rfields || ok=1
    fi
    return $ok
}
# One step from each of OpenFOAM's states at the replay times (see
# divergenceExample); the control (last start) must be detected.
replayCase() {  # name reference-case vela-case "fields"
    local name=$1 c=$2 v=$3 fields=$4 dt s e first="" firstEnd=""
    dt=$(foamDictionary -entry deltaT -value "$c/system/controlDict")
    echo "== $name (vela as $app, one step from OpenFOAM at t = ${replay[$name]})"
    for s in ${replay[$name]}; do
        e=$(python3 -c "print(round($s + $dt, 9))")
        # The control restarts from the first (transient) state: later ones
        # are close to the steady advected profile, which a velocity scale
        # does not change.
        local targets=("$v")
        [ -n "$first" ] || { first=$s; firstEnd=$e; targets+=("${v}_control"); }
        for k in "${targets[@]}"; do
            rm -rf "$k" && cp -r "$c" "$k"
            rm -rf "${k:?}"/[1-9]* "${k:?}"/0.[0-9]* "${k:?}"/postProcessing "$k"/log.*
            cp -r "$c/$s" "$k/"
            fd -entry startTime -set "$s" "$k/system/controlDict"
            fd -entry endTime -set "$e" "$k/system/controlDict"
        done
        vela "$v" "$v/log.vela" || { echo "$name: vela failed from $s"; tail "$v/log.vela"; fail=1; continue; }
        echo "  step $s -> $e:"
        # shellcheck disable=SC2086
        cmpAll "$v" "$c" "$e" "$tol" $fields || fail=1
    done
    if [ -n "${control[$name]:-}" ]; then
        (cd "${v}_control" && eval "${control[$name]}")
    else
        python3 "$HERE/perturb_nu.py" "${v}_control" 1.001
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; return; }
    # shellcheck disable=SC2086
    if cmpAll "${v}_control" "$c" "$firstEnd" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control (from $first): PASSED the comparison"; cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control (from $first): detected (as required)"
    fi
}
for entry in "${cases[@]}"; do
    read -r name app t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    from=$(startOf "$c")
    tol=${tolerance[$name]:-1e-6}
    runEnv=${velaEnv[$name]:-}
    (cd "$c" && LD_PRELOAD="$PRELOAD" $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    if [ -n "${replay[$name]:-}" ]; then
        replayCase "$name" "$c" "$v" "$fields"
        continue
    fi
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name (vela as $app, t = $t, from $from)"
    tol=${tolerance[$name]:-1e-6}
    # shellcheck disable=SC2086
    cmpAll "$v" "$c" "$t" "$tol" $fields || fail=1
    a=$(grep -E "^Time =" "$v/log.vela" || true)
    b=$(grep -E "^Time =" "$c/log.$app" || true)
    if [ "$a" = "$b" ]; then echo "  time steps: identical"; else echo "  time steps: DIFFER"; fail=1; fi
    if [ -n "${control[$name]:-}" ]; then
        (cd "${v}_control" && eval "${control[$name]}")
    else
        python3 "$HERE/perturb_nu.py" "${v}_control" 1.001
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if cmpAll "${v}_control" "$c" "$t" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison"; cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # A case run with an emulation of a v1912 defect must differ without it.
    if [ -n "$runEnv" ]; then
        rm -rf "${v}_exact" && cp -r "$c" "${v}_exact"
        rm -rf "${v}_exact"/[1-9]* "${v}_exact"/0.[0-9]* "${v}_exact"/log.*
        runEnv="" vela "${v}_exact" "${v}_exact/log.vela" || { echo "$name: run without $runEnv failed"; fail=1; continue; }
        # shellcheck disable=SC2086
        if cmpAll "${v}_exact" "$c" "$t" "$tol" $fields > "${v}_exact/compare.txt"; then
            echo "  without $runEnv: PASSED the comparison, so the emulation is not needed"; fail=1
        else
            echo "  without $runEnv: differs from OpenFOAM (the v1912 defect, as expected)"
        fi
    fi
    runEnv=""
done

if [ $fail -ne 0 ]; then echo "tutorial variants validation: FAILED"; exit 1; fi
echo "tutorial variants validation: all cases match OpenFOAM"
