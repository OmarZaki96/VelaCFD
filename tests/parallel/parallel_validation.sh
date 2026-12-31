#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for decomposed (-parallel) runs, against a real OpenFOAM
# installation (decomposePar, reconstructPar, the OpenFOAM solvers run with
# mpirun -parallel) and against VelaCFD's own serial run.
#
# For each case and decomposition:
#   1. OpenFOAM: decomposePar, mpirun -np N <solver> -parallel, reconstructPar.
#   2. VelaCFD : decomposePar, mpirun -np N vela -parallel -strict, reconstructPar
#      (so the processor directories VelaCFD writes are read by OpenFOAM).
#   3. The reconstructed VelaCFD fields must match OpenFOAM's parallel run and
#      VelaCFD's serial run (tight linear-solver tolerances, 1e-6 relative).
#      (some cases: OpenFOAM's serial run or VelaCFD's, see the lists below.)
#   4. Must-fail control: nu (compressible: mu) changed by 0.1% in the VelaCFD copy must FAIL
#      the comparison with OpenFOAM.
# A determinism gate runs one decomposed case twice with binary output and
# requires identical bytes in every processor directory; its control changes
# nu by one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/parallel/parallel_validation.sh <build-dir> [work-dir]
# MPIRUN overrides the launcher (default: mpirun --oversubscribe, plus
# --allow-run-as-root when running as root).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
SOLVERS=$(cd "$HERE/../solvers" && pwd)
BUILD=$(cd "${1:?usage: parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
command -v decomposePar >/dev/null || { echo "decomposePar not found"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), launcher: $MPIRUN, work dir: $WORK"

# Ubuntu's v1912 interFoam aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it (as in tests/multiphase).
OFENV=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    OFENV="$WORK/shim/libdigest.so"
fi
needsShim() { [ -n "$OFENV" ] && [[ $1 == interFoam || $1 == interIsoFoam || $1 == *EulerFoam ]]; }
ofRun() {  # solver args...: OpenFOAM solvers, interFoam, interIsoFoam and the Euler solvers with the shim
    if needsShim "$1"; then LD_PRELOAD="$OFENV" "$@"; else "$@"; fi
}
# OFEXTRA: a per-case library preloaded into OpenFOAM's run as well.
ofMpi() {  # n solver
    if needsShim "$2"; then
        $MPIRUN -np "$1" -x LD_PRELOAD="$OFENV${OFEXTRA:+:$OFEXTRA}" "$2" -parallel
    else
        $MPIRUN -np "$1" "$2" -parallel
    fi
}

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
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/processor*
}
decompDict() {  # case n "n" [method: simple (default) or hierarchical]
    local m=${4:-simple}
    cat > "$1/system/decomposeParDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $2;
method $m;
${m}Coeffs { n ($3); delta 0.001; order xyz; }
DICT
}
# Cases decomposed with method hierarchical instead of simple.
declare -A decompMethod
# Multi-region cases: "region:decomposition" (decomposePar -region, with its
# own split of the region's cells).
declare -A regionDec

# --- cases: name ofSolver endTime "decomposition" n fields -------------------
cases=()

# Lid-driven cavity as a pimpleFoam case (PISO), pRefCell on processor 0.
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
cases+=("cavity pimpleFoam 0.5 2_2_1 4 U p phi")
cases+=("cavity pimpleFoam 0.5 1_3_1 3 U p phi")
# The same with PBiCG for U: its transposed products cross the processor
# faces with the neighbour row's coefficient.
cpb="$WORK/cavityPBiCG"
newCase "$c" "$cpb"
fd -entry solvers/U -set '{ solver PBiCG; preconditioner DILU; tolerance 1e-05; relTol 0.1; }' "$cpb/system/fvSolution"
fd -entry solvers/UFinal -set '{ solver PBiCG; preconditioner DILU; tolerance 1e-05; relTol 0; }' "$cpb/system/fvSolution"
fd -entry endTime -set 0.05 "$cpb/system/controlDict"
fd -entry writeInterval -set 10 "$cpb/system/controlDict"
cases+=("cavityPBiCG pimpleFoam 0.05 2_2_1 4 U p phi")
# Gradient schemes across processor faces on the elbow's skewed
# triangular mesh (5 icoFoam steps): skewCorrected (coupled-face skew
# vectors, the skewness test over all processors, the other side's
# gradient), fourth (the other side's leastSquares gradient), pointLinear
# and pointCellsLeastSquares (point values and point stencils across
# processors) and faceMDLimited (processor faces in OpenFOAM's face order).
# pointLinear and faceMDLimited depend on the decomposition (OpenFOAM's
# pointLinear corrects no processor faces), so they are compared with the
# serial run for information only, as OpenFOAM's own runs differ the same way.
ce="$WORK/elbowBase"
newCase "$TUT/incompressible/icoFoam/elbow" "$ce"
(cd "$ce" && fluentMeshToFoam elbow.msh > log.fluentMeshToFoam 2>&1)
fd -entry endTime -set 0.25 "$ce/system/controlDict"
fd -entry writeInterval -set 5 "$ce/system/controlDict"
fd -entry solvers/U -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; }' "$ce/system/fvSolution"
tight "$ce" p pFinal
for g in "Skew|Gauss skewCorrected linear" "Fourth|fourth" "FaceMD|faceMDLimited Gauss linear 0.5" "PointLinear|Gauss pointLinear" "PointCells|pointCellsLeastSquares"; do
    c="$WORK/elbow${g%%|*}"
    newCase "$ce" "$c"
    fd -entry gradSchemes/default -set "${g#*|}" "$c/system/fvSchemes"
    cases+=("elbow${g%%|*} icoFoam 0.25 2_1_1 2 U p phi")
done
# Four processors meeting at points (pointCellsLeastSquares collects the
# cells of every processor that shares a point).
cases+=("elbowPointCells icoFoam 0.25 2_2_1 4 U p phi")

# Laminar pitzDaily (steady SIMPLEC, GAMG pressure, linearUpwind), cut across
# the step and the shear layer.
c3="$WORK/pitzDailyLaminar"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c3"
fd -entry functions -remove "$c3/system/controlDict" || true
fd -entry simulationType -set laminar "$c3/constant/turbulenceProperties"
fd -entry nu -set 1e-3 "$c3/constant/transportProperties"
rm -f "$c3"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
tight "$c3" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry endTime -set 30 "$c3/system/controlDict"
fd -entry writeInterval -set 30 "$c3/system/controlDict"
cases+=("pitzDailyLaminar simpleFoam 30 2_1_1 2 U p phi")
cases+=("pitzDailyLaminar simpleFoam 30 4_1_1 4 U p phi")

# pitzDaily k-epsilon from a non-uniform start (see tests/solvers), wall
# functions on processor boundaries.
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
cases+=("pitzDailyKEpsilon simpleFoam 10 2_2_1 4 U p phi k epsilon nut")
# pitzDaily k-omega SST from the same kind of start: the wall distance
# (meshWave) crosses processor boundaries.
c5s="$WORK/pitzDailyKOmegaSSTStart"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c5s"
fd -entry functions -remove "$c5s/system/controlDict" || true
fd -entry RAS/RASModel -set kOmegaSST "$c5s/constant/turbulenceProperties"
tight "$c5s" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c5s/system/fvSchemes"
fd -entry "divSchemes/div(phi,omega)" -set "bounded Gauss upwind" "$c5s/system/fvSchemes"
fd -entry endTime -set 3 "$c5s/system/controlDict"
fd -entry writeInterval -set 3 "$c5s/system/controlDict"
(cd "$c5s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyKOmegaSSTStart: simpleFoam failed"; tail "$c5s/log.simpleFoam"; exit 1; }
c5="$WORK/pitzDailyKOmegaSST"
newCase "$c5s" "$c5"
rm -rf "$c5/0" && cp -r "$c5s/3" "$c5/0" && rm -rf "$c5/0/uniform"
cp "$TUT/incompressible/simpleFoam/pitzDaily/system/fvSchemes" "$c5/system/fvSchemes"
fd -entry endTime -set 10 "$c5/system/controlDict"
fd -entry writeInterval -set 10 "$c5/system/controlDict"
cases+=("pitzDailyKOmegaSST simpleFoam 10 2_2_1 4 U p phi k omega nut")

# Cyclic cases (tests/solvers/cyclic_cases.sh) cut across their cyclic
# directions, so that each cyclic pair is split between processors
# (decomposePar writes processorCyclic patches): the periodic channel in x
# and z, the k-epsilon duct (wall functions) in z.
source "$SOLVERS/cyclic_cases.sh"
cyclicCases "$WORK"
cases+=("channelCyclic pimpleFoam 0.1 2_1_2 4 U p phi")
cases+=("ductCyclicKEpsilon simpleFoam 20 1_1_2 2 U p phi k epsilon nut")
cases+=("ductCyclicKOmegaSST simpleFoam 20 2_1_2 4 U p phi k omega nut")
# The channel with CrankNicolson 0.9: the ddtCorr flux correction
# interpolates its stored ddt0(U) on the processor and processorCyclic faces
# (ghost values; they were once read past the end of the array). Like the
# Euler channel it is compared with OpenFOAM's serial run (serialRef below).
cCNc="$WORK/channelCyclicCrankNicolson"
rm -rf "$cCNc" && cp -r "$WORK/channelCyclic" "$cCNc"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$cCNc/system/fvSchemes"
cases+=("channelCyclicCrankNicolson pimpleFoam 0.1 2_1_2 4 U p phi")

# LES pitzDaily with a recycled inlet (mappedPatch, as in tests/solvers) from
# 20 OpenFOAM pisoFoam steps, cut in x so that the inlet faces and the cells
# they sample (0.0495 downstream) are on different processors (processor0
# ends at x = -0.024, the samples are at -0.0205).
c5s="$WORK/pitzDailyMappedStart"
newCase "$TUT/incompressible/pisoFoam/LES/pitzDailyMapped" "$c5s"
fd -entry functions -remove "$c5s/system/controlDict" || true
tight "$c5s" p pFinal '"(U|k|B|nuTilda)"'
fd -entry endTime -set 0.0002 "$c5s/system/controlDict"
fd -entry writeInterval -set 20 "$c5s/system/controlDict"
(cd "$c5s" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
    { echo "pitzDailyMappedStart: pisoFoam failed"; tail "$c5s/log.pisoFoam"; exit 1; }
c5="$WORK/pitzDailyMapped"
newCase "$c5s" "$c5"
rm -rf "$c5/0" && cp -r "$c5s/0.0002" "$c5/0" && rm -rf "$c5/0/uniform"
cases+=("pitzDailyMapped pisoFoam 0.0002 10_1_1 10 U p phi nut k")
# sampleMode nearestPatchFace (as in tests/solvers): the inlet on processor0
# samples the outlet faces on processor9.
c5f="$WORK/pitzDailyMappedPatchFace"
newCase "$c5" "$c5f"
sed -i '/^    inlet$/,/^    }$/{s/nearestCell;/nearestPatchFace;/;s/samplePatch .*;/samplePatch     outlet;/;s/^\( *\)offset \+(.*);/\1offset          (0.36 -0.0043 0);/}' \
    "$c5f/constant/polyMesh/boundary"
grep -q "nearestPatchFace" "$c5f/constant/polyMesh/boundary" || { echo "pitzDailyMappedPatchFace: boundary edit failed"; exit 1; }
cases+=("pitzDailyMappedPatchFace pisoFoam 0.0002 10_1_1 10 U p phi nut k")
# sampleMode nearestFace (as in tests/solvers): outlet and internal faces of
# processor9; the other ranks' nearest faces lose on distance.
c5n="$WORK/pitzDailyMappedFace"
newCase "$c5" "$c5n"
offs=$(for i in $(seq 0 29); do
    if [ $(((i / 3) % 2)) -eq 0 ]; then printf '(0.3599 -0.0043 0) '; else printf '(0.3580 -0.0043 0) '; fi
done)
sed -i "/^    inlet\$/,/^    }\$/{s/nearestCell;/nearestFace;/;s/samplePatch .*;/samplePatch     none;/;/offsetMode/d;s/^\( *\)offset \+(.*);/\1offsetMode      nonuniform;\n\1offsets         List<vector> 30($offs);/}" \
    "$c5n/constant/polyMesh/boundary"
grep -q "nearestFace;" "$c5n/constant/polyMesh/boundary" || { echo "pitzDailyMappedFace: boundary edit failed"; exit 1; }
cases+=("pitzDailyMappedFace pisoFoam 0.0002 10_1_1 10 U p phi nut k")
# dynamicKEqn with the simple test filter (the v1912 LES pitzDaily
# tutorial): the filter's face sums cross the processor faces.
c5d="$WORK/pitzDailyDynamicKEqn"
newCase "$TUT/incompressible/pisoFoam/LES/pitzDaily" "$c5d"
fd -entry functions -remove "$c5d/system/controlDict" || true
tight "$c5d" p pFinal '"(U|k|B|nuTilda|s)"'
# (2 steps: LES round-off grows fast; OpenFOAM's own 2-processor run is
# 2e-4 off a perturbed copy of itself after 20; cut in x, as a cut in y
# through the inlet leaves 2e-5 in its own nut after 2. The filter depends
# on the decomposition, as in OpenFOAM: VelaCFD's serial run is information.)
fd -entry endTime -set 2e-05 "$c5d/system/controlDict"
fd -entry writeInterval -set 2 "$c5d/system/controlDict"
cases+=("pitzDailyDynamicKEqn pisoFoam 2e-05 2_1_1 2 U p phi nut k")
# The same with the smooth delta (FaceCellWave across the processor
# faces: every processor face starts the wave, as in OpenFOAM).
c5s="$WORK/pitzDailySmoothDelta"
rm -rf "$c5s" && cp -r "$c5d" "$c5s"
fd -entry LES/delta -set smooth "$c5s/constant/turbulenceProperties"
cases+=("pitzDailySmoothDelta pisoFoam 2e-05 2_1_1 2 U p phi nut k")
# porousSimpleFoam with pressure-implicit porosity (SIMPLE/nUCorrectors 2,
# laplacian(trTU, p)), the zone axes aligned so that the Debian v1912
# aliasing defect (tests/solvers) stays out; cut through the porous zone.
cpi="$WORK/angledDuctPorousImplicit"
rm -rf "$cpi" && mkdir -p "$cpi"
cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/implicit/system" "$cpi/"
cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/common/0.orig" "$cpi/0"
cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/common/constant" "$cpi/constant"
chmod -R u+w "$cpi"
m4 "$TUT/incompressible/porousSimpleFoam/angledDuct/common/blockMeshDict.m4" > "$cpi/system/blockMeshDict"
fd -entry SIMPLE/nUCorrectors -set 2 "$cpi/system/fvSolution"
fd -entry porosity1/coordinateSystem/e1 -set "(1 0 0)" "$cpi/constant/porosityProperties"
fd -entry porosity1/coordinateSystem/e2 -set "(0 1 0)" "$cpi/constant/porosityProperties"
fd -entry porosity1/f -set "(20 10 5)" "$cpi/constant/porosityProperties"
fd -entry solvers/p -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cpi/system/fvSolution"
for k in U '"(k|epsilon)"'; do
    fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }" "$cpi/system/fvSolution"
done
fd -entry endTime -set 10 "$cpi/system/controlDict"
fd -entry writeInterval -set 10 "$cpi/system/controlDict"
fd -entry writeFormat -set ascii "$cpi/system/controlDict"
fd -entry writePrecision -set 12 "$cpi/system/controlDict"
cases+=("angledDuctPorousImplicit porousSimpleFoam 10 2_2_1 4 U p phi k epsilon nut")

# The pipeCyclic tutorial with its rotational cyclicAMI sides, the cells next
# to part of side1 refined (non-matching faces), cut so that the two halves of
# the AMI are on different processors (1_2_1: every donor on the other
# process) or split along the pipe (1_1_3); the k-omega SST variant also
# carries the wall distance across the split AMI.
c6="$WORK/pipeCyclicAMIRefined"
pipeCase "$c6" cyclicAMI refine
cases+=("pipeCyclicAMIRefined simpleFoam 10 1_2_1 2 U p phi k epsilon nut")
cases+=("pipeCyclicAMIRefined simpleFoam 10 1_1_3 3 U p phi k epsilon nut")
c7="$WORK/pipeCyclicAMISST"
pipeCase "$c7" cyclicAMI "" sst
cases+=("pipeCyclicAMISST simpleFoam 10 2_2_1 4 U p phi k omega nut")

# The pipeCyclic sector with its sides as a rotational cyclic, cut so that
# the two sides are on different processors (processorCyclic patches that
# rotate vectors and wall points); the k-omega SST variant carries the wall
# distance across them.
c8="$WORK/pipeCyclicRotational"
pipeCase "$c8" cyclic
cases+=("pipeCyclicRotational simpleFoam 10 2_2_1 4 U p phi k epsilon nut")
cases+=("pipeCyclicRotational simpleFoam 10 1_2_1 2 U p phi k epsilon nut")
c9="$WORK/pipeCyclicRotationalSST"
pipeCase "$c9" cyclic "" sst
cases+=("pipeCyclicRotationalSST simpleFoam 10 2_2_1 4 U p phi k omega nut")

# Density-based solver: the rhoCentralFoam forwardStep tutorial with a
# viscosity (directed interpolation and the implicit viscous corrections
# across processor boundaries), to t = 0.05 (see
# tests/compressible/rho_central_validation.sh).
c6="$WORK/forwardStepViscous"
newCase "$TUT/compressible/rhoCentralFoam/forwardStep" "$c6"
fd -entry mixture/transport/mu -set 5e-3 "$c6/constant/thermophysicalProperties"
for k in U e; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }" \
        "$c6/system/fvSolution"
done
fd -entry writePrecision -set 12 "$c6/system/controlDict"
fd -entry endTime -set 0.05 "$c6/system/controlDict"
fd -entry writeInterval -set 0.05 "$c6/system/controlDict"
cases+=("forwardStepViscous rhoCentralFoam 0.05 2_2_1 4 U p T rho")
# Liquid compressibility: the sonicLiquidFoam decompressionTank tutorial
# (the pressure wave crosses the processor boundaries; ddtCorr on the
# processor faces), to t = 2e-5.
c="$WORK/decompressionTank"
newCase "$TUT/compressible/sonicLiquidFoam/decompressionTank" "$c"
for k in '"p.*"' '"U.*"'; do
    fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry endTime -set 2e-5 "$c/system/controlDict"
fd -entry writeInterval -set 40 "$c/system/controlDict"
cases+=("decompressionTank sonicLiquidFoam 2e-05 2_2_1 4 U p rho phi")
cases+=("decompressionTank sonicLiquidFoam 2e-05 1_3_1 3 U p rho phi")
# Lagrangian spray: sprayFoam aachenBomb on 11x11x25 cells (chemistry off,
# CHEMKIN files converted with chemkinToFoam), to t = 2.5e-4. The nozzle
# sits on the line where the four processors meet, so parcels are owned by
# the highest processor that finds the injection cell, then cross processor
# boundaries; random numbers are per processor. The parcels on every
# processor are compared with OpenFOAM's (same parcels, same order).
c="$WORK/aachenBombSpray"
newCase "$TUT/lagrangian/sprayFoam/aachenBomb" "$c"
rm -rf "$c/constant/polyMesh"
sed -i 's/(41 41 100)/(11 11 25)/' "$c/system/blockMeshDict"
fd -entry chemistry -set off "$c/constant/chemistryProperties"
fd -entry combustionModel -set none "$c/constant/combustionProperties"
for k in CHEMKINFile CHEMKINThermoFile CHEMKINTransportFile newFormat; do fd -entry $k -remove "$c/constant/thermophysicalProperties"; done
fd -entry chemistryReader -set foamChemistryReader "$c/constant/thermophysicalProperties"
fd -entry foamChemistryFile -set '"<constant>/reactions"' "$c/constant/thermophysicalProperties"
fd -entry foamChemistryThermoFile -set '"<constant>/thermo.compressibleGas"' "$c/constant/thermophysicalProperties"
(cd "$c" && chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
    constant/reactions constant/thermo.compressibleGas > log.chemkinToFoam 2>&1) ||
    { echo "chemkinToFoam failed"; tail "$c/log.chemkinToFoam"; exit 1; }
sed -i -E 's/solver( +)GAMG;/solver PCG; preconditioner DIC;/; s/solver( +)smoothSolver;/solver PBiCGStab; preconditioner DILU;/;
    s/smoother +[A-Za-z]+;//; s/tolerance( +)[^;]+;/tolerance 1e-14;/; s/relTol( +)[^;]+;/relTol 0;/' "$c/system/fvSolution"
fd -entry functions -set '{}' "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry endTime -set 2.5e-4 "$c/system/controlDict"
fd -entry writeInterval -set 2.5e-4 "$c/system/controlDict"
cases+=("aachenBombSpray sprayFoam 0.00025 2_2_1 4 U T p rho C7H16 k epsilon")
# MPPIC: MPPICFoam column (dual averaging, implicit packing, stochastic
# isotropy), 100 steps on two processors stacked along the column. The dual
# (point) averages are summed over the processors sharing a point, the
# packing flux is looked up by mesh face, and a parcel that changes
# processor during the corrector move keeps its step fraction. OpenFOAM's
# own serial run differs (random numbers per processor), so the reference
# is its -parallel run.
c="$WORK/mppicColumn"
newCase "$TUT/lagrangian/MPPICFoam/column" "$c"
sed -i -E 's/solver( +)GAMG;/solver PCG; preconditioner DIC; maxIter 2000;/; s/smoother +GaussSeidel;//;
    s/tolerance( +)[^;]+;/tolerance 1e-14;/; s/relTol( +)[^;]+;/relTol 0;/' "$c/system/fvSolution"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
cases+=("mppicColumn MPPICFoam 0.02 1_1_2 2 U.air p alpha.air")
# Pair collisions: DPMFoam Goldschmidt with 150 parcels packed 0.1 mm
# closer than their diameter along y, on two processors split at y = 0, the
# outer parcels touching the side walls: every parcel collides from the
# first step, across the processor boundary too (referred parcels and wall
# faces of the other processor, v1912 InteractionLists).
c="$WORK/dpmCollide"
newCase "$TUT/lagrangian/DPMFoam/Goldschmidt" "$c"
sed -i -E 's/solver( +)GAMG;/solver PCG; preconditioner DIC; maxIter 2000;/; s/smoother +GaussSeidel;//;
    s/tolerance( +)[^;]+;/tolerance 1e-14;/; s/relTol( +)[^;]+;/relTol 0;/' "$c/system/fvSolution"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry deltaT -set 4e-6 "$c/system/controlDict"
fd -entry endTime -set 0.0004 "$c/system/controlDict"
fd -entry writeInterval -set 0.0004 "$c/system/controlDict"
python3 - "$c/constant/kinematicCloudPositions" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
head = s[:s.index("\n(\n") + 1]
pts = [(x, y, z) for z in (0.0015, 0.0039, 0.0063)
       for y in sorted(sg * (0.0012 + 0.0024 * k) for k in range(5) for sg in (-1, 1))
       for x in (-0.0064, -0.0032, 0.0, 0.0032, 0.0064)]
open(p, "w").write(head + "(\n" + "\n".join("(%.4f %.4f %.4f)" % q for q in pts) + "\n)\n")
PY
cases+=("dpmCollide DPMFoam 0.0004 1_2_1 2 U.air p alpha.air")
# Coal combustion: coalChemistryFoam simplifiedSiwek (coal and limestone
# clouds, devolatilisation, surface reaction, P1 radiation, the fvOptions
# cellSet source) on two processors split along x. The cellSet is read from
# each processor's own sets; P1's gammaRad has zero boundary values on the
# processor patches as in v1912 (ThermoCloud::ap() built without them), so
# the face value there is not the neighbour cell's. The split along y puts
# the methane source into one cell on one side, where PBiCGStab's first
# residual vanishes in that cell and the solve stops on a round-off tie.
c="$WORK/coalSiwek"
newCase "$TUT/lagrangian/coalChemistryFoam/simplifiedSiwek" "$c"
rm -rf "$c/constant/polyMesh"
[ -d "$c/0.orig" ] && { rm -rf "${c:?}/0"; cp -r "$c/0.orig" "$c/0"; }
python3 - "$c" <<'PY'
import re, sys
c = sys.argv[1]
def edit(p, pat, rep, flags=0):
    s = open(p).read()
    s2 = re.sub(pat, rep, s, flags=flags)
    if s2 == s:
        sys.exit("edit had no effect on " + p + ": " + pat)
    open(p, "w").write(s2)
cd = c + "/system/controlDict"
for k, v in (("endTime", "0.003"), ("deltaT", "2e-5"), ("writeControl", "timeStep"), ("writeInterval", "150"),
             ("writePrecision", "17"), ("adjustTimeStep", "no")):
    edit(cd, r"\n" + k + r"\s+[^;]*;", "\n%s %s;" % (k, v))
edit(cd, r"\nfunctions\s*\{.*", "\n", re.S)
for cl in ("coalCloud1", "limestoneCloud1"):
    edit(c + "/constant/%sProperties" % cl, r"\ncloudFunctions\s*\{.*", "\ncloudFunctions\n{\n}\n", re.S)
fs = c + "/system/fvSolution"
edit(fs, r"solver\s+(GAMG|smoothSolver);", "solver PBiCGStab; preconditioner DILU;")
edit(fs, r"smoother\s+\w+;", "")
edit(fs, r"tolerance\s+[^;]+;", "tolerance 1e-14;")
edit(fs, r"relTol\s+[^;]+;", "relTol 0;")
edit(c + "/constant/fvOptions", r"(\n\s*timeStart\s+)0\.1;", r"\g<1>0;")
PY
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1) ||
    { echo "coalSiwek mesh/topoSet failed"; exit 1; }
cases+=("coalSiwek coalChemistryFoam 0.003 2_1_1 2 U T p G CH4 O2 CO2 H2O")
# Surface film: reactingParcelFoam rivuletPanel (cloud inactive), the gas
# and the film region decomposed separately (gas 2 2 1, film 4 1 1: a film
# cell's gas face is often on another processor). filmPanel: the tutorial's
# kinematicSingleLayer film, gas not solved, contact angles drawn from a
# normal distribution per processor (as OpenFOAM does, so the run depends on
# the decomposition: compared with OpenFOAM -parallel). filmEvap: a
# thermoSingleLayer film entering at 350 K that evaporates into the solved
# gas (closed except at its outlet), contact angle fixed at 75 degrees.
# OpenFOAM's own decomposed filmEvap drifts from its serial run (3e-4 in Uf
# at 0.01 s, from the second step): its correctBoundaryConditions of the
# mapped pPrimary and pSp sends the cell values before the mapped patch
# pushes the new ones, so the processor patches lag one step in the film's
# pressure gradient. VelaCFD reproduces that (6e-10 from OpenFOAM's
# decomposed run): compared with OpenFOAM -parallel.
filmBase() {  # dst
    newCase "$TUT/lagrangian/reactingParcelFoam/rivuletPanel" "$1"
    rm -rf "$1/0" "$1/constant/polyMesh" "$1/constant/wallFilmRegion/polyMesh"
    cp -r "$1/0.orig" "$1/0"
    (cd "$1" && blockMesh > log.blockMesh 2>&1 && topoSet -dict system/wallFilmRegion.topoSet > log.topoSet 2>&1 &&
        extrudeToRegionMesh -overwrite > log.extrude 2>&1) || { echo "film mesh preparation failed in $1"; exit 1; }
    fd -entry functions -set '{}' "$1/system/controlDict"
    fd -entry writePrecision -set 17 "$1/system/controlDict"
    fd -entry endTime -set 0.01 "$1/system/controlDict"
    fd -entry writeInterval -set 0.01 "$1/system/controlDict"
    sed -i -E 's/solver( +)smoothSolver;/solver PBiCGStab; preconditioner DILU;/; s/smoother +[A-Za-z]+;//;
        s/tolerance( +)[^;]+;/tolerance 1e-14;/' "$1/system/wallFilmRegion/fvSolution"
}
c="$WORK/filmPanel"
filmBase "$c"
regionDec[filmPanel]="wallFilmRegion:4_1_1"
filmFields="wallFilmRegion/Uf wallFilmRegion/deltaf wallFilmRegion/phi wallFilmRegion/alpha wallFilmRegion/contactAngle:contactForce"
cases+=("filmPanel reactingParcelFoam 0.01 2_2_1 4 $filmFields")
c="$WORK/filmEvap"
filmBase "$c"
regionDec[filmEvap]="wallFilmRegion:4_1_1"
python3 - "$c" <<'PY'
import re, sys
c = sys.argv[1]
def rewrite(p, f):
    s = open(p).read()
    s2 = f(s)
    assert s2 != s, p
    open(p, "w").write(s2)
def film(s):
    s = re.sub(r"surfaceFilmModel\s+kinematicSingleLayer;", "surfaceFilmModel thermoSingleLayer;", s)
    s = s.replace("kinematicSingleLayerCoeffs", "thermoSingleLayerCoeffs")
    s = re.sub(r"filmThermoModel\s+constant;\s*constantCoeffs\s*\{[^}]*\}",
               "filmThermoModel liquid;\n    liquidCoeffs { useReferenceValues no; liquid H2O; }\n"
               "    filmViscosityModel liquid;\n    deltaWet 1e-4;\n    hydrophilic no;\n"
               "    phaseChangeModel standardPhaseChange;\n"
               "    standardPhaseChangeCoeffs { deltaMin 1e-8; L 1.0; TbFactor 1.1; }\n    radiationModel none;\n"
               "    upperSurfaceModels { heatTransferModel constant; constantCoeffs { c0 100; } }\n"
               "    lowerSurfaceModels { heatTransferModel constant; constantCoeffs { c0 50; } }", s)
    s = re.sub(r"\n\s*filmViscosityModel\s+constant;\s*constantCoeffs\s*\{[^}]*\}", "", s)
    return re.sub(r"type\s+normal;\s*normalDistribution\s*\{[^}]*\}",
                  "type fixedValue;\n            fixedValueDistribution { value 75; }", s)
rewrite(c + "/constant/surfaceFilmProperties", film)
rewrite(c + "/0/wallFilmRegion/Tf",
        lambda s: re.sub(r"(inlet\s*\{\s*type\s+fixedValue;\s*value\s+uniform )\d+", r"\g<1>350", s))
def tight(s):
    s = re.sub(r"solver\s+GAMG;", "solver PCG; preconditioner DIC;", s)
    s = re.sub(r"solver\s+smoothSolver;", "solver PBiCGStab; preconditioner DILU;", s)
    s = re.sub(r"smoother\s+\w+;", "", s)
    s = re.sub(r"tolerance\s+[^;]+;", "tolerance 1e-14;", s)
    s = re.sub(r"relTol\s+[^;]+;", "relTol 0;", s)
    return re.sub(r"maxIter\s+[^;]+;", "maxIter 5000;", s)
rewrite(c + "/system/fvSolution", lambda s: tight(s).replace("solvePrimaryRegion no;", "solvePrimaryRegion yes;"))
for pt in ("inlet", "sides"):
    rewrite(c + "/0/U", lambda s: re.sub(r"(\n\s*%s\s*\{)[^}]*\}" % pt,
                                         r"\1\n        type            noSlip;\n    }", s))
rewrite(c + "/0/p_rgh", lambda s: re.sub(r"(\n\s*outlet\s*\{)[^}]*\}",
        r"\1\n        type            fixedValue;\n        value           uniform 100000;\n    }", s))
PY
cases+=("filmEvap reactingParcelFoam 0.01 2_2_1 4 $filmFields wallFilmRegion/Tf U p_rgh T H2O")
# Overset: overPimpleDyMFoam simpleRotor (a rotor mesh turning over a
# background mesh, the inverseDistance stencil rebuilt every step), 10 fixed
# steps. Every processor builds the stencil on the undecomposed mesh; donors
# on other processors are exchanged and couple the pressure matrix like
# processor faces (OpenFOAM's stencil interfaces).
c="$WORK/simpleRotorOverset"
newCase "$TUT/incompressible/overPimpleDyMFoam/simpleRotor" "$c"
# The fields go through subsetMesh, which writes the overset patches'
# values (decomposePar needs them; 0.orig has none).
(cd "$c" && rm -rf 0 && cp -r 0.orig 0 && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.box 2>&1 &&
    setFields > log.setFields 2>&1) ||
    { echo "simpleRotorOverset: mesh preparation failed"; exit 1; }
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }" \
        "$c/system/fvSolution"
done
# No momentum predictor and no correctPhi: U and pcorr are never solved.
for k in pcorr pcorrFinal '"(U|k|epsilon)"' '"(U|k|epsilon)Final"'; do fd -entry "solvers/$k" -remove "$c/system/fvSolution"; done
fd -entry libs -remove "$c/system/controlDict"  # OpenFOAM libraries (-strict reports them)
fd -entry DT -remove "$c/constant/transportProperties"  # unused by the solver
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 2.5e-4 "$c/system/controlDict"
fd -entry endTime -set 0.0025 "$c/system/controlDict"
fd -entry writeInterval -set 0.0025 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
cases+=("simpleRotorOverset overPimpleDyMFoam 0.0025 2_1_1 2 U p phi cellTypes")
# The same on 4 processors (interpolated cells whose donors are all on other
# processors): OpenFOAM v1912's run on these 4 processors leaves its serial
# run in the last step (1e-5 in p, at the rotor angle where it first has 8
# such cells; on 2 processors it matches its serial run to 1e-11), so the
# comparison is with OpenFOAM's serial run.
cp -r "$c" "$WORK/simpleRotorOverset4"
cases+=("simpleRotorOverset4 overPimpleDyMFoam 0.0025 2_2_1 4 U p phi cellTypes")
# Local time stepping (as forwardStepLTS in
# tests/compressible/rho_central_validation.sh): rDeltaT smoothed across
# processor faces.
c="$WORK/forwardStepLTS"
newCase "$c6" "$c"
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 60 "$c/system/controlDict"
fd -entry writeInterval -set 60 "$c/system/controlDict"
fd -entry maxCo -set 0.5 "$c/system/controlDict"
fd -entry rDeltaTSmoothingCoeff -set 0.1 "$c/system/controlDict"
fd -entry thermoType/thermo -set janaf "$c/constant/thermophysicalProperties"
fd -entry thermoType/transport -set sutherland "$c/constant/thermophysicalProperties"
fd -entry mixture/transport -set "{ As 0.01; Ts 1; }" "$c/constant/thermophysicalProperties"
fd -entry mixture/thermodynamics -set "{ Tlow 0.5; Thigh 5; Tcommon 1.5; \
highCpCoeffs (3.625 -0.3 0.1 0 0 -1.0125 3); lowCpCoeffs (3.4 0 0 0 0 -0.9 3); }" \
    "$c/constant/thermophysicalProperties"
cases+=("forwardStepLTS rhoCentralFoam 60 2_2_1 4 U p T rho rDeltaT")
# rhoPimpleFoam's local time stepping (the angledDuctLTS tutorial as
# tests/compressible/openfoam_validation.sh's ductLTS, with damping 0.5):
# smoothing across processor faces, damped boundary values.
c="$WORK/ductLTS"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/angledDuctLTS" "$c"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
fd -entry boundaryField/outlet -set '{ type inletOutlet; inletValue uniform (0 0 0); value uniform (47.8 0 0); }' "$c/0/U"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
tight "$c" p pFinal '"(rho|U|h|k|epsilon|omega)"' '"(rho|U|h|k|epsilon|omega)Final"'
for k in '"(rho|U|h|k|epsilon|omega)"' '"(rho|U|h|k|epsilon|omega)Final"'; do
    fd -entry "solvers/$k/solver" -set PBiCGStab "$c/system/fvSolution"
    fd -entry "solvers/$k/preconditioner" -set DILU "$c/system/fvSolution"
    fd -entry "solvers/$k/smoother" -remove "$c/system/fvSolution" || true
done
fd -entry PIMPLE/rDeltaTDampingCoeff -set 0.5 "$c/system/fvSolution"
cases+=("ductLTS rhoPimpleFoam 20 2_2_1 4 U p T rho phi k epsilon nut alphat rDeltaT")
cases+=("ductLTS rhoPimpleFoam 20 2_1_1 2 U p T rho phi k epsilon nut alphat rDeltaT")
# The same local time stepping across a cyclicAMI (the two-block laminar
# cavity of tests/compressible/openfoam_validation.sh's cavityAMILTS): cut
# at the AMI (each half on its own processor) and along it (each half split
# between two), so the AMI transfer of the rDeltaT smoothing gathers the
# neighbour half's faces from other processors.
c="$WORK/cavityAMILTS"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/cavity" "$c"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
fd -entry functions -remove "$c/system/controlDict" || true
rm -f "$c"/0/k "$c"/0/epsilon "$c"/0/omega "$c"/0/nut "$c"/0/alphat
tight "$c" p pFinal '"rho.*"' '"(U|h|R|k|epsilon|omega)"' '"(U|h|R|k|epsilon|omega)Final"'
fd -entry writeFormat -set ascii "$c/system/controlDict"
cat > "$c/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.1;
vertices ( (0 0 0) (0.5 0 0) (0.5 1 0) (0 1 0) (0 0 0.1) (0.5 0 0.1) (0.5 1 0.1) (0 1 0.1)
           (0.5 0 0) (1 0 0) (1 1 0) (0.5 1 0) (0.5 0 0.1) (1 0 0.1) (1 1 0.1) (0.5 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (12 20 1) simpleGrading (1 1 1)
         hex (8 9 10 11 12 13 14 15) (9 17 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2) (11 15 14 10)); }
    fixedWalls { type wall; faces ((0 4 7 3) (9 10 14 13) (0 1 5 4) (8 12 13 9)); }
    amiA { type cyclicAMI; neighbourPatch amiB; transform noOrdering; faces ((1 2 6 5)); }
    amiB { type cyclicAMI; neighbourPatch amiA; transform noOrdering; faces ((8 11 15 12)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
);
DICT
for f in U p T; do
    for a in amiA amiB; do fd -entry "boundaryField/$a" -add "{ type cyclicAMI; }" "$c/0/$f"; done
done
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -add 0.1 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTSmoothingCoeff -add 0.05 "$c/system/fvSolution"
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
cases+=("cavityAMILTS rhoPimpleFoam 20 2_1_1 2 U p T rho phi rDeltaT")
cases+=("cavityAMILTS rhoPimpleFoam 20 1_2_1 2 U p T rho phi rDeltaT")
# Two-phase (interFoam) cases: the laminar damBreak cut through the water
# column and the interface, its RAS variant (kEpsilon, wall functions), and
# capillaryRise, whose contact-angle walls and interface are split between
# processors. Generated as in tests/multiphase/openfoam_validation.sh.
MULTI="$TUT/multiphase/interFoam"
interCase() {  # tutorial dst endTime deltaT adjustTimeStep
    local c=$2
    newCase "$MULTI/$1" "$c"
    rm -f "$c/0/alpha.water"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; exit 1; }
    sed -i '/#sinclude/d' "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry deltaT -set "$4" "$c/system/controlDict"
    fd -entry adjustTimeStep -set "$5" "$c/system/controlDict"
    if [ "$5" = yes ]; then
        fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
    else
        fd -entry writeControl -set runTime "$c/system/controlDict"
    fi
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    for k in '"alpha.water.*"' '"pcorr.*"' p_rgh p_rghFinal U '"(U|k|epsilon).*"'; do
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2> /dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k/tolerance" -set 1e-13 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}
if [ -d "$MULTI/laminar/damBreak/damBreak" ]; then
    interCase laminar/damBreak/damBreak "$WORK/damBreak" 0.05 0.001 no
    cases+=("damBreak interFoam 0.05 2_2_1 4 alpha.water U p_rgh p phi")
    cases+=("damBreak interFoam 0.05 1_3_1 3 alpha.water U p_rgh p phi")
    # Crank-Nicolson: ddt0(rho,U) takes rho two steps back (the decomposed
    # fields carry ghost cells).
    interCase laminar/damBreak/damBreak "$WORK/damBreakCN" 0.005 0.001 no
    fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$WORK/damBreakCN/system/fvSchemes"
    cases+=("damBreakCN interFoam 0.005 2_1_1 2 alpha.water U p_rgh p phi")
    interCase RAS/damBreak/damBreak "$WORK/damBreakRAS" 0.05 0.002 no
    cases+=("damBreakRAS interFoam 0.05 2_2_1 4 alpha.water U p_rgh p phi k epsilon nut")
    interCase laminar/capillaryRise "$WORK/capillaryRise" 0.001 1e-5 yes
    cases+=("capillaryRise interFoam 0.001 1_4_1 4 alpha.water U p_rgh p phi")
    # Local time stepping (as tests/multiphase/openfoam_validation.sh's
    # damBreakLTS): smooth, spread and sweep cross processor faces, and in
    # damBreakCyclicLTS (left and right walls made one translational cyclic)
    # cyclic and processorCyclic faces.
    for n in damBreakLTS damBreakCyclicLTS; do
        c="$WORK/$n"
        interCase laminar/damBreak/damBreak "$c" 30 1 no
        fd -entry writeControl -set timeStep "$c/system/controlDict"
        for k in adjustTimeStep maxCo maxAlphaCo; do fd -entry $k -remove "$c/system/controlDict"; done
        fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
        fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
        fd -entry PIMPLE/maxAlphaCo -add 0.2 "$c/system/fvSolution"
        fd -entry PIMPLE/maxDeltaT -add 0.01 "$c/system/fvSolution"
        fd -entry PIMPLE/rDeltaTDampingCoeff -add 0.5 "$c/system/fvSolution"
    done
    c="$WORK/damBreakCyclicLTS"
    for w in leftWall:rightWall:0.584 rightWall:leftWall:-0.584; do
        IFS=: read -r a b d <<<"$w"
        fd -entry "entry0/$a/type" -set cyclic "$c/constant/polyMesh/boundary"
        fd -entry "entry0/$a/inGroups" -remove "$c/constant/polyMesh/boundary" || true
        fd -entry "entry0/$a/neighbourPatch" -add "$b" "$c/constant/polyMesh/boundary"
        fd -entry "entry0/$a/transform" -add translational "$c/constant/polyMesh/boundary"
        fd -entry "entry0/$a/separationVector" -add "($d 0 0)" "$c/constant/polyMesh/boundary"
        for f in U p_rgh alpha.water alpha.water.orig; do fd -entry "boundaryField/$a" -set "{ type cyclic; }" "$c/0/$f"; done
    done
    cases+=("damBreakLTS interFoam 30 2_2_1 4 alpha.water U p_rgh p rDeltaT")
    cases+=("damBreakLTS interFoam 30 1_2_1 2 alpha.water U p_rgh p rDeltaT")
    cases+=("damBreakCyclicLTS interFoam 30 2_1_1 2 alpha.water U p_rgh p rDeltaT")
    # porousBafflePressure jump cyclic (createBaffles), whole on one
    # processor: the process without baffle faces still joins the patch
    # sums (decomposePar keeps the baffle a cyclic, empty there).
    c="$WORK/damBreakPorousBaffle"
    interCase RAS/damBreakPorousBaffle "$c" 0.02 0.001 no
    (cd "$c" && createBaffles -overwrite > log.createBaffles 2>&1) || { echo "$c: createBaffles failed"; exit 1; }
    cases+=("damBreakPorousBaffle interFoam 0.02 2_1_1 2 alpha.water U p_rgh k epsilon nut")
fi
# interIsoFoam: the damBreak tutorial (isoAdvector), cut through the water
# column and the interface (the isoface fluxes and bounding corrections on
# processor faces are exchanged, as OpenFOAM's syncProcPatches). Linear
# solvers converged as in tests/multiphase/inter_iso_openfoam_validation.sh.
ISO="$TUT/multiphase/interIsoFoam"
isoCase() {  # tutorial dst endTime deltaT
    local c=$2
    newCase "$ISO/$1" "$c"
    rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
    (
        cd "$c" && blockMesh > log.blockMesh 2>&1
        setFields > log.setFields 2>&1
    ) || { echo "$c: case generation failed"; exit 1; }
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry deltaT -set "$4" "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    for k in pRefCell pRefValue pRefPoint; do
        foamDictionary -entry PIMPLE/$k "$c/system/fvSolution" > /dev/null 2>&1 && fd -entry PIMPLE/$k -remove "$c/system/fvSolution"
    done
    fd -entry 'solvers/"alpha.water.*"/nAlphaCorr' -remove "$c/system/fvSolution" 2> /dev/null || true
    local pcg='solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000;'
    local bicg='solver PBiCGStab; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 1000;'
    fd -entry 'solvers/"pcorr.*"' -set "{ $pcg }" "$c/system/fvSolution"
    for k in p_rgh p_rghFinal U; do fd -entry "solvers/$k" -remove "$c/system/fvSolution" 2> /dev/null || true; done
    fd -entry 'solvers/"p_rgh.*"' -set "{ $pcg }" "$c/system/fvSolution"
    fd -entry 'solvers/"(U|k|epsilon).*"' -set "{ $bicg }" "$c/system/fvSolution"
}
if [ -d "$ISO/damBreak" ]; then
    isoCase damBreak "$WORK/damBreakIso" 0.1 0.001
    cases+=("damBreakIso interIsoFoam 0.1 2_2_1 4 alpha.water U p_rgh p phi")
    # gradAlphaNormal: interface normals from grad(alpha), smoothed through
    # the points (shared points add every processor's cells).
    isoCase damBreak "$WORK/damBreakIsoGrad" 0.1 0.001
    fd -entry 'solvers/"alpha.water.*"/gradAlphaNormal' -set yes "$WORK/damBreakIsoGrad/system/fvSolution"
    cases+=("damBreakIsoGrad interIsoFoam 0.1 1_3_1 3 alpha.water U p_rgh p phi")
fi
# interIsoFoam across cyclics split between processors: the disc of the
# discInConstantFlowCyclicBCs tutorial leaves through the left cyclic at
# t ~ 1.7. v1912 exchanges the isoface fluxes on processorCyclic faces (an
# in-processor cyclic is not synchronised, so OpenFOAM's own serial and
# decomposed runs differ), and adds point values across processorCyclic
# patches after the collocated sum (a point on two of them adds both). The
# hierarchical split (2 2 1) of this one-cell-deep mesh cuts the two cyclic
# sides at different heights, which puts such points where the disc crosses.
if [ -d "$ISO/discInConstantFlowCyclicBCs" ]; then
    c="$WORK/discCyclicIso"
    newCase "$ISO/discInConstantFlowCyclicBCs" "$c"
    rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0"
    (
        cd "$c" && blockMesh > log.blockMesh 2>&1
        setAlphaField > log.setAlphaField 2>&1
    ) || { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set 1.9 "$c/system/controlDict"
    fd -entry writeInterval -set 1.9 "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    # Frozen flow: no linear solvers or MULES settings are used.
    for k in nAlphaCorr MULESCorr nLimiterIter solver smoother tolerance relTol; do
        fd -entry "solvers/\"alpha.water.*\"/$k" -remove "$c/system/fvSolution"
    done
    for k in '"pcorr.*"' p_rgh p_rghFinal U; do fd -entry "solvers/$k" -remove "$c/system/fvSolution"; done
    decompMethod[discCyclicIso]=hierarchical
    cases+=("discCyclicIso interIsoFoam 1.9 2_2_1 4 alpha.water phi")
fi

# Euler-Euler cases: the laminar bubbleColumn tutorials of
# twoPhaseEulerFoam, reactingTwoPhaseEulerFoam (also with faceMomentum and
# with cyclic side walls), reactingMultiphaseEulerFoam and
# multiphaseEulerFoam, with linear convection (limitedLinear switches on
# round-off), linear solvers converged to 1e-13 (multiphaseEulerFoam's
# p_rgh to 1e-17: its light air drifts otherwise) and 0.02 s (0.05 s).
eulerCase() {  # app tutorial dst endTime
    local c=$3
    newCase "$TUT/multiphase/$1/$2" "$c"
    for f in "$c"/0/alpha.*.orig; do [ -e "$f" ] && cp "$f" "${f%.orig}"; done
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && LD_PRELOAD="$OFENV" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
    fd -entry endTime -set "$4" "$c/system/controlDict"
    fd -entry writeControl -set runTime "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 8 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict" || true
    local pt=1e-13; [ "$1" = multiphaseEulerFoam ] && pt=1e-17
    for k in p_rgh p_rghFinal '"pcorr.*"'; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance $pt; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
    done
    for k in '"U.*"' '"e.*"' '"(e|h).*"'; do
        foamDictionary -entry solvers -keywords "$c/system/fvSolution" 2> /dev/null | grep -qxF -- "$k" || continue
        fd -entry "solvers/$k" -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }' "$c/system/fvSolution"
    done
    sed -i 's/Gauss limitedLinearV\? 1;/Gauss linear;/' "$c/system/fvSchemes"
    ! grep -q "limitedLinear" "$c/system/fvSchemes" || { echo "$c: scheme edit failed"; exit 1; }
}
eulerFields="alpha.air U.air U.water p_rgh p phi.air phi.water"
eulerCase twoPhaseEulerFoam laminar/bubbleColumn "$WORK/bubbleColumnEuler" 0.02
cases+=("bubbleColumnEuler twoPhaseEulerFoam 0.02 2_2_1 4 $eulerFields T.air T.water")
eulerCase reactingTwoPhaseEulerFoam laminar/bubbleColumn "$WORK/bubbleColumnReacting" 0.02
cases+=("bubbleColumnReacting reactingTwoPhaseEulerFoam 0.02 2_2_1 4 $eulerFields T.air T.water")
eulerCase reactingTwoPhaseEulerFoam laminar/bubbleColumn "$WORK/bubbleColumnReactingFace" 0.01
fd -entry PIMPLE/faceMomentum -set yes "$WORK/bubbleColumnReactingFace/system/fvSolution"
fd -entry deltaT -set 0.001 "$WORK/bubbleColumnReactingFace/system/controlDict"
cases+=("bubbleColumnReactingFace reactingTwoPhaseEulerFoam 0.01 1_3_1 3 $eulerFields T.air T.water")
eulerCase reactingTwoPhaseEulerFoam laminar/bubbleColumn "$WORK/bubbleColumnReactingCyclic" 0.02
python3 "$HERE/../multiphase/euler_cyclic_variant.py" "$WORK/bubbleColumnReactingCyclic" ||
    { echo "bubbleColumnReactingCyclic: cyclic variant failed"; exit 1; }
rm -rf "$WORK/bubbleColumnReactingCyclic/constant/polyMesh"
cases+=("bubbleColumnReactingCyclic reactingTwoPhaseEulerFoam 0.02 2_1_1 2 $eulerFields T.air T.water")
# transonic (the processor coefficients of div(phid, p_rgh)).
c="$WORK/bubbleColumnReactingTransonic"
eulerCase reactingTwoPhaseEulerFoam laminar/bubbleColumn "$c" 0.02
fd -entry PIMPLE/transonic -add yes "$c/system/fvSolution"
for k in p_rgh p_rghFinal; do
    fd -entry "solvers/$k" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
done
for ph in air water; do fd -entry "divSchemes/div(phid.$ph,p_rgh)" -add "Gauss upwind" "$c/system/fvSchemes"; done
cases+=("bubbleColumnReactingTransonic reactingTwoPhaseEulerFoam 0.02 2_2_1 4 $eulerFields T.air T.water")
# Local time stepping (maxCo 0.04, five pseudo-steps; PBiCGStab e as in the
# serial gate): fvc::smooth's face-cell wave crosses processor and
# processorCyclic patches as OpenFOAM's does.
for n in bubbleColumnReactingLTS bubbleColumnReactingCyclicLTS; do
    c="$WORK/$n"
    eulerCase reactingTwoPhaseEulerFoam laminar/bubbleColumn "$c" 5
    sed -i 's/^\( *default  *\)Euler;/\1localEuler;/' "$c/system/fvSchemes"
    grep -q localEuler "$c/system/fvSchemes" || { echo "$c: localEuler edit failed"; exit 1; }
    fd -entry deltaT -set 1 "$c/system/controlDict"
    fd -entry PIMPLE/maxCo -add 0.04 "$c/system/fvSolution"
    fd -entry 'solvers/"e.*"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-30; relTol 0; maxIter 60; }' \
        "$c/system/fvSolution"
done
cases+=("bubbleColumnReactingLTS reactingTwoPhaseEulerFoam 5 2_2_1 4 $eulerFields T.air T.water")
python3 "$HERE/../multiphase/euler_cyclic_variant.py" "$WORK/bubbleColumnReactingCyclicLTS" ||
    { echo "bubbleColumnReactingCyclicLTS: cyclic variant failed"; exit 1; }
rm -rf "$WORK/bubbleColumnReactingCyclicLTS/constant/polyMesh"
cases+=("bubbleColumnReactingCyclicLTS reactingTwoPhaseEulerFoam 5 2_1_1 2 $eulerFields T.air T.water")
eulerCase reactingMultiphaseEulerFoam laminar/bubbleColumn "$WORK/bubbleColumnMultiphase" 0.02
cases+=("bubbleColumnMultiphase reactingMultiphaseEulerFoam 0.02 1_3_1 3 $eulerFields T.air T.water")
eulerCase multiphaseEulerFoam bubbleColumn "$WORK/bubbleColumnMultiphaseEuler" 0.05
cases+=("bubbleColumnMultiphaseEuler multiphaseEulerFoam 0.05 2_2_1 4 $eulerFields")

# An MRF box (omega 2 rad/s) in the reacting bubble column, cut by all
# three processor patches, 3 steps of 1e-3 s (rotation amplifies round-off).
c="$WORK/bubbleColumnReactingMRF"
eulerCase reactingTwoPhaseEulerFoam laminar/bubbleColumn "$c" 0.003
fd -entry deltaT -set 0.001 "$c/system/controlDict"
cat > "$c/system/topoSetDict" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name rotor; type cellSet; action new; source boxToCell; sourceInfo { box (0.03 0.3 -1) (0.12 0.6 1); } }
);
EOD
cat > "$c/constant/MRFProperties" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1 { cellZone rotor; active yes; nonRotatingPatches (); origin (0.075 0.45 0); axis (0 0 1); omega constant 2; }
EOD
(cd "$c" && LD_PRELOAD="$OFENV" topoSet > log.topoSet 2>&1 && LD_PRELOAD="$OFENV" setsToZones -noFlipMap > log.setsToZones 2>&1) ||
    { echo "$c: zone generation failed"; exit 1; }
cases+=("bubbleColumnReactingMRF reactingTwoPhaseEulerFoam 0.003 2_2_1 4 $eulerFields T.air T.water")

# MRF zone cut by processor patches: the simpleFoam mixerVessel2D tutorial
# (rotor zone in the middle, decomposed 2 x 2 through it) as a laminar
# pimpleFoam case with a ramped omega and a non-rotating stator, 5 steps,
# and as the simpleFoam k-epsilon case, 10 iterations. The coupled faces of
# the zone take the relative flux (OpenFOAM's excluded faces).
c="$WORK/mixerMRFPimple"
newCase "$TUT/incompressible/simpleFoam/mixerVessel2D" "$c"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
c2="$WORK/mixerMRFSimple"
rm -rf "$c2" && cp -r "$c" "$c2"
tight "$c2" p U k epsilon
fd -entry runTimeModifiable -set false "$c2/system/controlDict"
fd -entry endTime -set 10 "$c2/system/controlDict"
fd -entry writeInterval -set 10 "$c2/system/controlDict"
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$c2/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$c2/system/fvSchemes"
cases+=("mixerMRFSimple simpleFoam 10 2_2_1 4 U p phi k epsilon nut")
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
rm -f "$c/0/k" "$c/0/epsilon" "$c/0/nut"
fd -entry application -set pimpleFoam "$c/system/controlDict"
fd -entry deltaT -set 0.0005 "$c/system/controlDict"
fd -entry endTime -set 0.0025 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry runTimeModifiable -set false "$c/system/controlDict"
cat > "$c/system/fvSchemes" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss limitedLinearV 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
cat > "$c/system/fvSolution" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "(U|UFinal)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF2
sed -i 's/omega *104.72;/omega table ((0 50) (0.01 150));/; s/nonRotatingPatches ();/nonRotatingPatches (stator);/' \
    "$c/constant/MRFProperties"
grep -q "nonRotatingPatches (stator);" "$c/constant/MRFProperties" || { echo "$c: MRF edit failed"; exit 1; }
cases+=("mixerMRFPimple pimpleFoam 0.0025 2_2_1 4 U p phi")

# MRF across a cyclicAMI rotating interface, decomposed: mixerVesselAMI2D's
# rotor frozen as an MRF zone (simpleFoam, laminar, 20 iterations), the AMI
# patches cut by the processor boundary.
c="$WORK/mixerAMIMRFSimple"
newCase "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$c"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && LD_PRELOAD="$OFENV" topoSet > log.topoSet 2>&1) ||
    { echo "$c: blockMesh/topoSet failed"; exit 1; }
rm -f "$c/constant/dynamicMeshDict"
cat > "$c/constant/MRFProperties" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1 { cellZone rotor; active yes; nonRotatingPatches (); origin (0 0 0); axis (0 0 1); omega 6.2832; }
EOD
sed -i '/^ *rotor/,/}/ s/movingWallVelocity/fixedValue/' "$c/0/U"
fd -entry application -set simpleFoam "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry runTimeModifiable -set false "$c/system/controlDict"
cat > "$c/system/fvSchemes" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss limitedLinearV 1; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
cat > "$c/system/fvSolution" <<'EOD'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {
 p { solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
 U { solver smoothSolver; smoother GaussSeidel; nSweeps 2; tolerance 1e-13; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.5; } }
EOD
cases+=("mixerAMIMRFSimple simpleFoam 20 2_1_1 2 U p phi")

# Kinetic theory with Schaeffer friction across processor patches: the RAS
# LBend tutorial with a seeded solids fraction 0.2-0.51 (as the
# LBendFriction case of the reacting two-phase gate), 3 steps of 1e-6 s.
# v1912's JohnsonJacksonParticleSlip reads partialSlip's uninitialised
# refValue, so OpenFOAM's run preloads a zero-filling operator new.
# OpenFOAM's decomposed run differs from its serial one by 2e-7 here (VelaCFD's
# serial run matches OpenFOAM's serial one to 3e-9).
declare -A ofExtra
if [ -n "$OFENV" ]; then
    printf '%s\n' '#include <cstdlib>' '#include <new>' \
        'void* operator new(std::size_t n) { void* p = std::calloc(n ? n : 1, 1); if (!p) throw std::bad_alloc(); return p; }' \
        'void* operator new[](std::size_t n) { return ::operator new(n); }' \
        'void operator delete(void* p) noexcept { std::free(p); }' \
        'void operator delete[](void* p) noexcept { std::free(p); }' \
        'void operator delete(void* p, std::size_t) noexcept { std::free(p); }' \
        'void operator delete[](void* p, std::size_t) noexcept { std::free(p); }' > "$WORK/shim/zeronew.cpp"
    c++ -shared -fPIC -O2 -o "$WORK/shim/libzeronew.so" "$WORK/shim/zeronew.cpp"
    ofExtra[LBendFriction]="$WORK/shim/libzeronew.so"
fi
c="$WORK/LBendFriction"
newCase "$TUT/multiphase/reactingTwoPhaseEulerFoam/RAS/LBend" "$c"
fd -entry writeCompression -set off "$c/system/controlDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
fd -entry functions -remove "$c/system/controlDict" || true
fd -entry deltaT -set 1e-06 "$c/system/controlDict"
fd -entry endTime -set 3e-06 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry timePrecision -set 8 "$c/system/controlDict"
for k in p_rgh p_rghFinal; do
    fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
done
for k in $(foamDictionary -keywords -entry solvers "$c/system/fvSolution" | grep -v 'p_rgh\|alpha\|(h|e)'); do
    fd -entry "solvers/$k" -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; minIter 1; }' "$c/system/fvSolution"
done
fd -entry 'solvers/"(h|e).*"' -set '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-30; relTol 0; maxIter 10; minIter 1; }' "$c/system/fvSolution"
for k in muF sigma; do
    fd -entry "boundaryField/wall.*/$k" -remove "$c/0/U.solids"
    fd -entry "boundaryField/wall.*/$k" -remove "$c/0/Theta.solids"
done
fd -entry 'boundaryField/wall.*/restitutionCoefficient' -remove "$c/0/U.solids"
fd -entry blending/default/residualAlpha -remove "$c/constant/phaseProperties"
fd -entry mixture/equationOfState -remove "$c/constant/thermophysicalProperties.gas"
python3 "$HERE/../multiphase/lbend_seed.py" "$c" 0.2 0.155 > /dev/null || { echo "$c: seeding failed"; exit 1; }
cases+=("LBendFriction reactingTwoPhaseEulerFoam 3e-06 2_2_1 4 alpha.solids p_rgh p U.gas U.solids T.gas T.solids Theta.solids nut.solids phi.gas phi.solids")

# Moving meshes: mixerVesselAMI2D (solidBody rotation of the rotor zone,
# cyclicAMI between rotor and stator), with the AMI pair on one processor
# and split between processors (the AMI weights and halo rebuilt after each
# move), 0.1 s at the tutorial's adjustable time step.
c30="$WORK/mixerVesselAMI2D"
newCase "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$c30"
(cd "$c30" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1) ||
    { echo "mixerVesselAMI2D: mesh generation failed"; exit 1; }
tight "$c30" p pFinal U UFinal '"pcorr.*"'
fd -entry endTime -set 0.1 "$c30/system/controlDict"
fd -entry writeInterval -set 0.1 "$c30/system/controlDict"
cases+=("mixerVesselAMI2D pimpleFoam 0.1 2_1_1 2 U p phi meshPhi")
cases+=("mixerVesselAMI2D pimpleFoam 0.1 2_2_1 4 U p phi meshPhi")

# cyclicPeriodicAMI split between processors: oscillatingInletPeriodicAMI2D
# (k-epsilon, the moving block sliding past the inlet), the AMI pair and
# the periodic cyclic that repeats it both cut. Every process gathers the
# pair and both halves of the periodic cyclic (with their processorCyclic
# faces) and searches the periodic images on the whole pair, after each
# move.
c32="$WORK/oscillatingInletPeriodicAMI2D"
newCase "$TUT/incompressible/pimpleFoam/RAS/oscillatingInletPeriodicAMI2D" "$c32"
tight "$c32" pcorr p pFinal '"(U|k|epsilon)"' '"(U|k|epsilon)Final"'
fd -entry endTime -set 0.25 "$c32/system/controlDict"
fd -entry writeInterval -set 0.25 "$c32/system/controlDict"
cases+=("oscillatingInletPeriodicAMI2D pimpleFoam 0.25 2_2_1 4 U p k epsilon nut phi meshPhi")

# movingCone translated as a solid body (the whole mesh, every processor
# face moving), wedge geometry; p has fixed values, so the decomposed runs
# must also match the serial one.
c31="$WORK/movingConeSolidBody"
newCase "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$c31"
tight "$c31" p pFinal U UFinal '"pcorr.*"'
fd -entry functions -remove "$c31/system/controlDict" || true
fd -entry endTime -set 2e-4 "$c31/system/controlDict"
fd -entry writeInterval -set 40 "$c31/system/controlDict"
fd -entry writeFormat -set ascii "$c31/system/controlDict"
rm -f "$c31/0/pointMotionUx"
cat > "$c31/constant/dynamicMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver    solidBody;
solidBodyMotionFunction linearMotion;
linearMotionCoeffs { velocity (1 0.5 0); }
DICT
cases+=("movingConeSolidBody pimpleFoam 0.0002 2_1_1 2 U p phi meshPhi")
cases+=("movingConeSolidBody pimpleFoam 0.0002 3_1_1 3 U p phi meshPhi")
# The same with backward: fvMesh writes V0 (the cells only, which
# reconstructPar checks) and the old-old volumes take part.
c31b="$WORK/movingConeSolidBodyBackward"
newCase "$c31" "$c31b"
fd -entry ddtSchemes/default -set backward "$c31b/system/fvSchemes"
fd -entry endTime -set 3e-5 "$c31b/system/controlDict"
fd -entry writeInterval -set 6 "$c31b/system/controlDict"
cases+=("movingConeSolidBodyBackward pimpleFoam 3e-05 2_1_1 2 U p phi meshPhi")
# The tutorial's own Laplacian motion with pointLinear: each processor moves
# its copy of a processor point itself, so the copies differ by round-off
# and the point interpolation must still treat them as one point.
c31c="$WORK/movingConePointLinear"
newCase "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$c31c"
tight "$c31c" p pFinal U UFinal '"pcorr.*"' cellMotionUx
fd -entry functions -remove "$c31c/system/controlDict" || true
fd -entry endTime -set 1.5e-5 "$c31c/system/controlDict"
fd -entry writeInterval -set 3 "$c31c/system/controlDict"
fd -entry writeFormat -set ascii "$c31c/system/controlDict"
fd -entry gradSchemes/default -set "Gauss pointLinear" "$c31c/system/fvSchemes"
cases+=("movingConePointLinear pimpleFoam 1.5e-05 2_1_1 2 U p phi")

# Rigid bodies moved by the flow (sixDoFRigidBodyMotion, rigidBodyMotion)
# on the floatingObject mesh, the body split between the processors: the
# patch force is summed over them and each point's motion weight comes from
# OpenFOAM's point-edge distance wave, carried across the processor patches. The closed box leaves p without
# a fixed level: pRefPoint (an interior point, the same cell whatever the
# decomposition) sets it. A body free to turn about every axis amplifies
# round-off (OpenFOAM's own decomposed run then differs from its serial one
# by 2e-4), so the sixDoF body is held to a line and an axis. The flow
# starting from rest still amplifies round-off: the decomposition alone
# moves it by ~1e-5 in both codes, so the comparison with the serial run is
# for information (decompRef), and 5 steps keep VelaCFD and OpenFOAM, each
# decomposed the same way, within the gate.
bodyBase() {  # name "dynamicMeshDict entries"
    local c="$WORK/$1"
    rm -rf "$c" && mkdir -p "$c/constant" "$c/system" "$c/0"
    cp "$TUT/multiphase/interFoam/RAS/floatingObject/system/"{blockMeshDict,topoSetDict} "$c/system/"
    cat > "$c/system/controlDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.025; deltaT 0.005;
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
PIMPLE { correctPhi yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefPoint (0.13 0.17 0.21); pRefValue 0; }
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
        { echo "$1: mesh generation failed"; exit 1; }
}
bodyBase sixDoFBody "motionSolverLibs (sixDoFRigidBodyMotion);
motionSolver sixDoFRigidBodyMotion;
sixDoFRigidBodyMotionCoeffs
{
    patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
    centreOfMass (0.5 0.45 0.35); mass 15; momentOfInertia (0.36 0.425 0.1625);
    velocity (0.1 0 0); angularMomentum (0.01 0.02 0.03); g (0 0 -9.81);
    rho rhoInf; rhoInf 1000; report on;
    solver { type Newmark; } accelerationRelaxation 0.7; accelerationDamping 0.9;
    constraints { fixedLine { sixDoFRigidBodyMotionConstraint line; centreOfRotation (0.5 0.45 0.1); direction (0 0.6 0.8); }
                  fixedAxis { sixDoFRigidBodyMotionConstraint axis; axis (0 0.6 0.8); } }
    restraints { spring { sixDoFRigidBodyMotionRestraint linearSpring; anchor (0.5 0.45 0.9); refAttachmentPt (0.5 0.45 0.6); stiffness 500; damping 3; restLength 0.2; } }
}"
cases+=("sixDoFBody pimpleFoam 0.025 2_1_1 2 U p phi meshPhi Uf pointDisplacement")
bodyBase rigidBodyBody "motionSolverLibs (rigidBodyMeshMotion);
motionSolver rigidBodyMotion;
rhoInf 1000;
rigidBodyMotionCoeffs
{
    report on; rho rhoInf; g (1 -3 -9.81);
    solver { type symplectic; } accelerationRelaxation 0.8;
    restraints { spring { type linearSpring; body floatingObject; anchor (0.6 0.45 0.9); refAttachmentPt (0.05 0 0.5); stiffness 500; damping 3; restLength 0.2; } }
    bodies
    {
        floatingObject
        {
            type rigidBody; mass 15; centreOfMass (0.02 -0.01 0.25); inertia (0.36 0.01 -0.02 0.425 0.015 0.1625); parent root;
            transform (0.936 0.352 0 -0.352 0.936 0 0 0 1) (0.5 0.45 0.1);
            joint { type composite; joints ( { type Pa; axis (0.6 0 0.8); } { type Ra; axis (0 0.8 0.6); } { type Rz; } ); }
            patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
        }
    }
}"
cases+=("rigidBodyBody pimpleFoam 0.025 1_2_1 2 U p phi meshPhi Uf pointDisplacement")

# The deforming channel (tests/solvers/deforming_channel.sh): the top wall
# moved down by displacementLaplacian, so the cell displacement equation is
# solved across the processor patches and the points on them take their
# cells (and boundary faces) from every processor that holds them (without
# that, U differs by 3e-4 on 4 processors).
source "$SOLVERS/deforming_channel.sh"
deformingChannel "$WORK/movingChannelLaminar"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$WORK/movingChannelLaminar/constant/turbulenceProperties"
cases+=("movingChannelLaminar pimpleFoam 0.02 2_1_1 2 U p phi meshPhi cellDisplacement pointDisplacement")
cases+=("movingChannelLaminar pimpleFoam 0.02 2_2_1 4 U p phi meshPhi cellDisplacement pointDisplacement")
# The same channel with the inverseDistance (to the moving wall) and
# inverseVolume diffusivities, interpolated linearly across the processor
# faces. inverseDistance puts 1/SMALL on the wall faces, which makes the
# normalised residual meaningless, so the displacement solver runs a fixed
# 400 iterations there.
for d in inverseDistance inverseVolume; do
    cd_="$WORK/movingChannel_$d"
    rm -rf "$cd_" && cp -r "$WORK/movingChannelLaminar" "$cd_"
    sed -i "s/diffusivity uniform;/diffusivity $d (top);/" "$cd_/constant/dynamicMeshDict"
    [ $d = inverseDistance ] && sed -i 's/"cellDisplacement(|Final)" {.*}/"cellDisplacement(|Final)" { solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 400; maxIter 400; }/' \
        "$cd_/system/fvSolution"
    cases+=("movingChannel_$d pimpleFoam 0.02 2_2_1 4 U p phi meshPhi cellDisplacement pointDisplacement")
done
# The periodic channel (tests/solvers/cyclic_channel.sh): the cyclic split
# between processors (processorCyclic, cut in x), local cyclics meeting the
# processor faces (cut in y), and both (velocityComponentLaplacian on 6).
# The cuts in x avoid x = 0.25 and 0.5, where the moving top wall meets the
# fixed one: a point there belongs to both patches only in the serial mesh.
# The points of a cyclic and of the processor faces take one value however
# many copies they have.
source "$SOLVERS/cyclic_channel.sh"
cyclicChannelCase "$WORK/movingChannelCyclicP" \
    "motionSolver displacementLaplacian; displacementLaplacianCoeffs { diffusivity uniform; }" pointDisplacement
cyclicChannelCase "$WORK/movingChannelCyclicVelocityP" \
    "motionSolver velocityComponentLaplacian; velocityComponentLaplacianCoeffs { component y; diffusivity uniform; }" \
    pointMotionUy
cases+=("movingChannelCyclicP pimpleFoam 0.02 3_1_1 3 U p phi meshPhi cellDisplacement pointDisplacement")
cases+=("movingChannelCyclicP pimpleFoam 0.02 1_2_1 2 U p phi meshPhi cellDisplacement pointDisplacement")
cases+=("movingChannelCyclicVelocityP pimpleFoam 0.02 3_2_1 6 U p phi meshPhi cellMotionUy pointMotionUy")
# Cut in x at 0.25 and 0.5 (4 processors) instead, for both solvers: the points where the
# moving wall meets the fixed one are on the moving patch on one processor
# and on the fixed one on the other. OpenFOAM evaluates the point conditions
# on each processor and then syncs the shared points to the copy of largest
# magnitude (pointConstraints::constrain), so they move, unlike in its
# serial run (the later, fixed patch wins); compared with OpenFOAM's
# decomposed run (decompRef).
rm -rf "$WORK/movingChannelCyclicSplit" && cp -r "$WORK/movingChannelCyclicP" "$WORK/movingChannelCyclicSplit"
cases+=("movingChannelCyclicSplit pimpleFoam 0.02 4_1_1 4 U p phi meshPhi cellDisplacement pointDisplacement")
rm -rf "$WORK/movingChannelCyclicVelocitySplit" && cp -r "$WORK/movingChannelCyclicVelocityP" "$WORK/movingChannelCyclicVelocitySplit"
cases+=("movingChannelCyclicVelocitySplit pimpleFoam 0.02 4_1_1 4 U p phi meshPhi cellMotionUy pointMotionUy")

# OpenFOAM v1912's own decomposed k-epsilon (and SST) runs are not decomposition
# invariant: pitzDaily k-epsilon differs from its serial run by up to 1e-3
# (k, nut), starting in the wall-function cells next to processor
# boundaries: epsilon's processor values stay those of its last solve while
# the wall function changes the wall cells, so the epsilon equation's
# convection limiter and gradients see the old ones. VelaCFD reproduces
# that (VolField::freezeGhosts), so the case is compared with OpenFOAM's
# decomposed run (decompRef, 2e-9).
#
# OpenFOAM's decomposed runs also differ from its serial ones for OpenFOAM v1912 runs where a cyclic is split between
# processors (processorCyclic) in the periodic channel (pimpleFoam, from the
# first time step, by up to 3e-3 in U; cut in y instead, without
# processorCyclic patches, it matches its serial run to 1e-11) and in the
# k-omega SST duct (1e-4 in k). Its k-epsilon duct does match, so that case
# is compared with OpenFOAM's decomposed run. Its refined AMI pipe split
# along the pipe (1_1_3) differs from its serial run by up to 3e-4
# (epsilon), from the same stale processor epsilon, so it is compared with
# OpenFOAM's decomposed run too. With
# the rotational cyclic pipe split between processors its k-omega SST run
# differs by 1e-4 (k) and its k-epsilon run on 4 processors by 2e-9.
#
# The deforming channel with the inverseDistance diffusivity: OpenFOAM v1912's
# decomposed run differs from its serial run by 1e-2 in cellDisplacement in
# the cells next to the processor faces (its displacement solve reports a
# "solution singularity" there, from the 1/SMALL wall diffusivity), while
# VelaCFD's serial run matches OpenFOAM's serial run exactly.
serialRef=" channelCyclic channelCyclicCrankNicolson pipeCyclicRotational movingChannel_inverseDistance simpleRotorOverset4 "
# Next to a cyclicAMI, OpenFOAM v1912's wall distance moves wall points by
# the face centres, which is wrong unless faces match one to one (see
# docs/solvers.md); VelaCFD's differs on purpose, so the k-omega SST AMI pipe
# is compared with VelaCFD's serial run (OpenFOAM's printed for information),
# with the serial forms of k-omega SST on the processor faces
# (VELA_SST_PROCESSOR_V1912=0, see decompRef).
# So is the k-omega SST rotational pipe: its first iteration agrees with
# OpenFOAM's serial run to round-off (4e-11 in nut, in the cells next to the
# axis), but this case amplifies round-off strongly (OpenFOAM's own
# decomposed run differs from its serial one by 1e-4), so after 10
# iterations the two serial runs are 1e-6 apart.
velaRef=" pipeCyclicAMISST pipeCyclicRotationalSST "
# (mixerAMIMRFSimple: the cyclicAMI faces of the MRF zone are rotating-wall
# faces in OpenFOAM, whose zero relative flux leaves the closed mixer's flux
# unbalanced; the imbalance lands in pRefCell, a different cell on processor 0,
# so OpenFOAM's decomposed run differs from its serial one by 100% in U.)
# Cases whose solution depends on the decomposition in OpenFOAM too, so the
# comparison with the serial run is printed for information. The mixer's
# walls leave p without a fixed level: pRefCell 0 is a different cell on
# processor 0 than in the serial mesh, and with the moving mesh's flux
# round-off the reference cell is not a mere constant (OpenFOAM's
# decomposed run differs from its serial one by 1e-3 in U, and by 2e-6 when
# its serial run uses processor 0's first cell as pRefCell). interFoam's
# local time stepping sweeps rDeltaT from the nearest interface face, and
# equidistant faces tie: which one wins depends on the order the face-cell
# wave visits them, which a processor boundary changes (OpenFOAM's damBreakLTS
# on 4 processors differs from its serial run by 8e-3 in alpha after 30
# steps). k-omega SST in v1912's decomposed runs: F1's processor-patch value
# takes the processor face's own wall distance (meshWave patchDistance),
# not the neighbour cell's, and omega's processor-patch values are those
# the last solve left, while the wall function has since changed omega in
# the wall cells (grad(omega) and CDkOmega use them); VelaCFD reproduces
# both, so its decomposed SST runs follow OpenFOAM's decomposed runs (the
# pitzDaily SST case's 7e-3 in k from the serial run, the SST duct's 1e-4).
# Cases in decompRef whose gathered solves still compare with the serial
# run: only their loose linear solves depend on the decomposition
# (cavityPBiCG, relTol 0.1).
gatherSerialRef=" cavityPBiCG "
decompRef=" movingChannelCyclicSplit movingChannelCyclicVelocitySplit pitzDailyKEpsilon pipeCyclicAMIRefined discCyclicIso aachenBombSpray mppicColumn dpmCollide coalSiwek pitzDailyKOmegaSST ductCyclicKOmegaSST filmPanel filmEvap mixerVesselAMI2D sixDoFBody rigidBodyBody mixerMRFSimple mixerMRFPimple damBreakLTS damBreakCyclicLTS cavityPBiCG mixerAMIMRFSimple pitzDailyDynamicKEqn pitzDailySmoothDelta elbowFaceMD elbowPointLinear movingConePointLinear "

# --- run and compare -------------------------------------------------------------
fail=0
velaSerial() { "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1; }
velaParallel() {  # case n
    # stdout and stderr apart: mpirun forwards the two streams separately and
    # can splice a notice (stderr) into the middle of a log line (stdout).
    # The cases compared with VelaCFD's serial run take the serial forms on
    # the processor faces (VELA_SST_PROCESSOR_V1912=0).
    local sst=1
    [[ $velaRef == *" ${name:-} "* ]] && sst=0
    (cd "$1" && VELA_SST_PROCESSOR_V1912=$sst $MPIRUN -np "$2" "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err)
}
# blockMesh, unless the case brings its own (refined) mesh.
meshIfNeeded() { [ -f "$1/constant/polyMesh/owner" ] || (cd "$1" && blockMesh > log.blockMesh 2>&1); }
decomposed() {  # src dst decomposition n
    newCase "$1" "$2"
    meshIfNeeded "$2"
    decompDict "$2" "$4" "${3//_/ }" "${decompMethod[$(basename "$1")]:-}"
    (cd "$2" && decomposePar -force > log.decomposePar 2>&1) || { echo "decomposePar failed in $2"; exit 1; }
    local rd=${regionDec[$(basename "$1")]:-}
    if [ -n "$rd" ]; then
        local rsplit=${rd#*:}
        decompDict "$2" "$4" "${rsplit//_/ }"
        mv "$2/system/decomposeParDict" "$2/system/${rd%%:*}/decomposeParDict"
        decompDict "$2" "$4" "${3//_/ }" "${decompMethod[$(basename "$1")]:-}"
        (cd "$2" && decomposePar -region "${rd%%:*}" > log.decomposePar.region 2>&1) ||
            { echo "decomposePar -region failed in $2"; exit 1; }
    fi
}
# reconstructPar, and of each mesh region (constant/<region>/polyMesh).
reconstruct() {
    (cd "$1" && reconstructPar -latestTime > log.reconstructPar 2>&1) || return 1
    local r
    for r in "$1"/constant/*/polyMesh; do
        [ -d "$r" ] || continue
        r=$(basename "$(dirname "$r")")
        (cd "$1" && reconstructPar -region "$r" -latestTime > "log.reconstructPar.$r" 2>&1) || return 1
    done
}

for entry in "${cases[@]}"; do
    read -r name ofSolver t dec n fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    base="$WORK/$name"
    tag="${name}_np${n}_${dec}"
    of="$WORK/${tag}_openfoam"
    v="$WORK/${tag}_vela"
    vc="$WORK/${tag}_vela_control"
    s="$WORK/${name}_vela_serial"
    echo "== $name: $n processors ($dec), $ofSolver, t = $t"
    decomposed "$base" "$of" "$dec" "$n"
    decomposed "$base" "$v" "$dec" "$n"
    decomposed "$base" "$vc" "$dec" "$n"
    (cd "$of" && OFEXTRA=${ofExtra[$name]:-} ofMpi "$n" $ofSolver > log.$ofSolver 2>&1) ||
        { echo "  OpenFOAM $ofSolver -parallel failed"; tail "$of/log.$ofSolver"; exit 1; }
    reconstruct "$of" || { echo "  reconstructPar (OpenFOAM) failed"; exit 1; }
    ref="$of"
    if [[ $serialRef == *" $name "* ]]; then
        ref="$WORK/${name}_openfoam_serial"
        if [ ! -d "$ref/$t" ]; then
            newCase "$base" "$ref"
            (meshIfNeeded "$ref" && cd "$ref" && ofRun $ofSolver > log.$ofSolver 2>&1) ||
                { echo "  OpenFOAM $ofSolver (serial) failed"; exit 1; }
        fi
        echo "  (information) OpenFOAM -parallel vs OpenFOAM serial:"
        python3 "$SOLVERS/compare_fields.py" "$of/$t" "$ref/$t" 1e-6 $fields | sed 's/FAILED$/differs/' || true
    fi
    if ! velaParallel "$v" "$n"; then
        echo "  vela -parallel failed"; tail -20 "$v/log.vela" "$v/log.vela.err"; fail=1; continue
    fi
    grep -q "^nProcs : $n" "$v/log.vela" || { echo "  vela did not run on $n processes"; fail=1; }
    reconstruct "$v" || { echo "  reconstructPar of VelaCFD's processor directories failed"; tail "$v/log.reconstructPar"; fail=1; continue; }
    if [ "$ref" = "$of" ]; then echo "  vs OpenFOAM -parallel:"; else echo "  vs OpenFOAM serial:"; fi
    if [[ $velaRef == *" $name "* ]]; then
        python3 "$SOLVERS/compare_fields.py" "$v/$t" "$ref/$t" 1e-6 $fields | sed 's/FAILED$/differs (information)/' || true
    else
        python3 "$SOLVERS/compare_fields.py" "$v/$t" "$ref/$t" 1e-6 $fields || fail=1
    fi
    # Clouds: the parcels of every processor (matched by origId).
    for cn in $(ls -d "$of"/processor*/"$t"/lagrangian/*/ 2>/dev/null | xargs -r -n1 basename | sort -u); do
        for ((r = 0; r < n; ++r)); do
            ofc="$of/processor$r/$t/lagrangian/$cn"
            vcl="$v/processor$r/$t/lagrangian/$cn"
            if [ -f "$ofc/positions" ] || [ -f "$vcl/positions" ]; then
                echo "  cloud $cn, processor $r:"
                # The fields the cloud has (no T in kinematic clouds).
                cfs=""
                for cf in positions U d T nParticle age; do
                    [ -f "$ofc/$cf" ] && cfs="$cfs${cfs:+,}$cf"
                done
                python3 "$HERE/../lagrangian/compare_cloud.py" "$ofc" "$vcl" 1e-6 "${cfs:-positions}" |
                    sed 's/^/    /' || fail=1
            fi
        done
    done
    # Rigid bodies: every processor writes the body state.
    for st in sixDoFRigidBodyMotionState rigidBodyMotionState; do
        [ -f "$of/processor0/$t/uniform/$st" ] || continue
        for ((r = 0; r < n; ++r)); do
            python3 "$SOLVERS/compare_body_state.py" "$v/processor$r/$t" "$of/processor$r/$t" 1e-6 || fail=1
        done
    done
    if [ ! -d "$s/$t" ]; then
        newCase "$base" "$s"
        meshIfNeeded "$s"
        velaSerial "$s" || { echo "  serial vela failed"; tail "$s/log.vela"; fail=1; continue; }
    fi
    if [[ $decompRef == *" $name "* ]]; then
        echo "  vs VelaCFD serial (information):"
        python3 "$SOLVERS/compare_fields.py" "$v/$t" "$s/$t" 1e-6 $fields | sed 's/FAILED$/differs/' || true
    else
        echo "  vs VelaCFD serial:"
        python3 "$SOLVERS/compare_fields.py" "$v/$t" "$s/$t" 1e-6 $fields || fail=1
    fi
    # The same run with every linear system gathered onto each process and
    # solved there (the small-system path of GPU runs, VELA_GATHER_SOLVE_CELLS).
    # A case whose setup depends on the decomposition is compared with the
    # distributed run instead of the serial one.
    vg="$WORK/${tag}_vela_gathered"
    gref="$s"; [[ $decompRef == *" $name "* && $gatherSerialRef != *" $name "* ]] && gref="$v"
    decomposed "$base" "$vg" "$dec" "$n"
    if VELA_GATHER_SOLVE_CELLS=100000000 velaParallel "$vg" "$n" && reconstruct "$vg"; then
        echo "  gathered linear solves vs $(basename "$gref"):"
        python3 "$SOLVERS/compare_fields.py" "$vg/$t" "$gref/$t" 1e-6 $fields || fail=1
    else
        echo "  vela -parallel with gathered linear solves failed"; tail -20 "$vg/log.vela" "$vg/log.vela.err"; fail=1
    fi
    refLog="$ref/log.$ofSolver"
    if [[ $velaRef == *" $name "* ]]; then ref="$s"; refLog="$s/log.vela"; fi
    # mpirun forwards stdout and stderr separately, so a notice (stderr) can
    # land on the same line as a "Time =" line: match the entries anywhere.
    steps() { grep -oE "(deltaT|(^|[^[:alpha:]])Time) = [-+.e0-9]+$" "$1" | sed -E 's/^[^dT]*//' || true; }
    a=$(steps "$v/log.vela")
    # The reference run's log (OpenFOAM serial for the cases in serialRef,
    # VelaCFD serial for those in velaRef).
    b=$(steps "$refLog")
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER (VelaCFD < > $(basename "$ref"))"
        diff <(echo "$a") <(echo "$b") | head -20 | sed 's/^/    /' || true
        fail=1
    fi
    # Must-fail control.
    if [ "$name" = discCyclicIso ]; then  # frozen flow: the velocity + 0.1%
        for r in "$vc"/processor*; do sed -i 's/uniform (-0.2 0 -0.05);/uniform (-0.2002 0 -0.05005);/' "$r/0/U"; done
        grep -q -- "-0.2002" "$vc/processor0/0/U" || { echo "  control edit failed"; fail=1; }
    elif [ -f "$vc/constant/surfaceFilmProperties" ]; then  # film: mu0 (kinematic) or gas-side htc + 0.1%
        if grep -q "^ *mu0 " "$vc/constant/surfaceFilmProperties"; then
            sed -i -E 's/^( *mu0 +)1e-3;/\11.001e-3;/' "$vc/constant/surfaceFilmProperties"
            grep -q "mu0 *1.001e-3;" "$vc/constant/surfaceFilmProperties" || { echo "  control edit failed"; fail=1; }
        else
            sed -i 's/constantCoeffs { c0 100; }/constantCoeffs { c0 100.1; }/' "$vc/constant/surfaceFilmProperties"
            grep -q "c0 100.1;" "$vc/constant/surfaceFilmProperties" || { echo "  control edit failed"; fail=1; }
        fi
    elif [ "$ofSolver" = interFoam ]; then
        python3 "$HERE/../multiphase/perturb_phase.py" "$vc" water nu 1.001 > /dev/null
    elif [ -f "$vc/constant/sprayCloudProperties" ]; then  # spray: parcel T0 + 0.1%
        sed -i 's/^\( *T0  *\)320;/\1320.32;/' "$vc/constant/sprayCloudProperties"
        grep -q "T0  *320.32;" "$vc/constant/sprayCloudProperties" || { echo "  control edit failed"; fail=1; }
    elif [ -f "$vc/constant/thermodynamicProperties" ]; then  # sonicLiquidFoam: psi + 0.1%
        sed -i 's/^\( *psi  *\)4.54e-07;/\14.54454e-07;/' "$vc/constant/thermodynamicProperties"
        grep -q "psi  *4.54454e-07;" "$vc/constant/thermodynamicProperties" || { echo "  control edit failed"; fail=1; }
    elif [ -f "$vc/constant/thermophysicalProperties.water" ]; then
        sed -i 's/^\( *rho0  *\)1027;/\11028;/' "$vc/constant/thermophysicalProperties.water"
        grep -q "rho0  *1028;" "$vc/constant/thermophysicalProperties.water" || { echo "  control edit failed"; fail=1; }
    elif [ -f "$vc/constant/coalCloud1Properties" ]; then  # coal: parcel rho0 + 0.1%
        sed -i 's/^\( *rho0  *\)1000;/\11001;/' "$vc/constant/coalCloud1Properties"
        grep -q "rho0  *1001;" "$vc/constant/coalCloud1Properties" || { echo "  control edit failed"; fail=1; }
    elif [ -f "$vc/constant/kinematicCloudProperties" ]; then  # MPPIC/DPM: parcel rho0 + 0.1%
        sed -i 's/^\( *rho0  *\)2526;/\12528.526;/' "$vc/constant/kinematicCloudProperties"
        grep -q "rho0  *2528.526;" "$vc/constant/kinematicCloudProperties" || { echo "  control edit failed"; fail=1; }
    elif [ -f "$vc/constant/thermophysicalProperties.solids" ]; then
        sed -i 's/^\( *rho  *\)2480;/\12482.48;/' "$vc/constant/thermophysicalProperties.solids"
        grep -q "rho  *2482.48;" "$vc/constant/thermophysicalProperties.solids" || { echo "  control edit failed"; fail=1; }
    elif [[ $ofSolver == *EulerFoam ]]; then
        python3 "$HERE/../multiphase/perturb_phase.py" "$vc" water rho 1.001 > /dev/null
    elif [ -f "$vc/constant/thermophysicalProperties" ]; then
        python3 "$HERE/../compressible/perturb_mu.py" "$vc" 1.001
    else
        python3 "$SOLVERS/perturb_nu.py" "$vc" 1.001
    fi
    if velaParallel "$vc" "$n" && reconstruct "$vc"; then
        if python3 "$SOLVERS/compare_fields.py" "$vc/$t" "$ref/$t" 1e-6 $fields > "$vc/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in the viscosity"
            cat "$vc/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    else
        echo "  must-fail control run failed"; fail=1
    fi
    # A restart at t = 0.01 from OpenFOAM's fields, decomposed and serial.
    # OpenFOAM's restart does not relax its first body solve against the
    # stored accelerations (the uninterrupted run does), so it departs from
    # the uninterrupted run; Vela follows it. The control relaxes it.
    if [ "$name" = sixDoFBody ]; then
        for mode in decomposed serial; do
            ro="$WORK/${tag}_restart_${mode}_openfoam"
            rcs=("$WORK/${tag}_restart_${mode}_vela")
            [ $mode = decomposed ] && rcs+=("$WORK/${tag}_restart_${mode}_vela_control")
            for d in "$ro" "${rcs[@]}"; do
                if [ $mode = decomposed ]; then decomposed "$base" "$d" "$dec" "$n"; else newCase "$base" "$d"; meshIfNeeded "$d"; fi
            done
            sed -i 's/endTime 0.025;/endTime 0.01;/; s/writeInterval 5;/writeInterval 1;/' "$ro/system/controlDict"
            if [ $mode = decomposed ]; then
                (cd "$ro" && ofMpi "$n" $ofSolver > log.first 2>&1) || { echo "  OpenFOAM (to the restart) failed"; exit 1; }
            else
                (cd "$ro" && ofRun $ofSolver > log.first 2>&1) || { echo "  OpenFOAM (to the restart) failed"; exit 1; }
            fi
            for d in "${rcs[@]}"; do
                if [ $mode = decomposed ]; then
                    for ((r = 0; r < n; ++r)); do cp -r "$ro/processor$r/0.01" "$d/processor$r/"; done
                else
                    cp -r "$ro/0.01" "$d/"
                fi
                sed -i 's/startFrom startTime;/startFrom latestTime;/' "$d/system/controlDict"
                grep -q "startFrom latestTime;" "$d/system/controlDict" || { echo "  restart edit failed"; fail=1; }
            done
            sed -i 's/endTime 0.01;/endTime 0.025;/; s/startFrom startTime;/startFrom latestTime;/' "$ro/system/controlDict"
            if [ $mode = decomposed ]; then
                (cd "$ro" && ofMpi "$n" $ofSolver > log.$ofSolver 2>&1) && reconstruct "$ro" ||
                    { echo "  OpenFOAM restart failed"; exit 1; }
                velaParallel "${rcs[0]}" "$n" && reconstruct "${rcs[0]}" || { echo "  vela restart failed"; fail=1; continue; }
                (VELA_SIXDOF_RESTART_RELAX=1 velaParallel "${rcs[1]}" "$n" && reconstruct "${rcs[1]}") ||
                    { echo "  vela restart control failed"; fail=1; continue; }
            else
                (cd "$ro" && ofRun $ofSolver > log.$ofSolver 2>&1) || { echo "  OpenFOAM restart failed"; exit 1; }
                velaSerial "${rcs[0]}" || { echo "  vela restart failed"; fail=1; continue; }
            fi
            echo "  $mode restart at 0.01 vs OpenFOAM's $mode restart:"
            python3 "$SOLVERS/compare_fields.py" "${rcs[0]}/$t" "$ro/$t" 1e-6 $fields || fail=1
            if [ $mode = decomposed ]; then
                for ((r = 0; r < n; ++r)); do
                    python3 "$SOLVERS/compare_body_state.py" "${rcs[0]}/processor$r/$t" "$ro/processor$r/$t" 1e-6 || fail=1
                done
                if python3 "$SOLVERS/compare_fields.py" "${rcs[1]}/$t" "$ro/$t" 1e-6 $fields > "${rcs[1]}/compare.txt"; then
                    echo "  must-fail control PASSED: the gate cannot see a relaxed first body solve"
                    cat "${rcs[1]}/compare.txt"; fail=1
                else
                    echo "  must-fail control (relaxed first body solve): detected (as required)"
                fi
            else
                python3 "$SOLVERS/compare_body_state.py" "${rcs[0]}/$t" "$ro/$t" 1e-6 || fail=1
            fi
        done
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: decomposed pitzDaily k-epsilon on 4 processes twice with
# binary output: identical bytes in every processor directory; one ULP in nu
# gives different bytes.
d="$WORK/determinism"
for k in 1 2 ulp; do
    decomposed "$c4" "$d$k" 2_2_1 4
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$SOLVERS/perturb_nu.py" "${d}ulp" ulp
echo "== determinism (pitzDailyKEpsilon, 4 processes, binary output)"
dfail=0
for k in 1 2 ulp; do velaParallel "$d$k" 4 || { echo "  run $k failed"; tail -3 "$d$k/log.vela" "$d$k/log.vela.err"; dfail=1; }; done
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    same=1
    for p in 0 1 2 3; do diff -r "${d}1/processor$p/10" "${d}2/processor$p/10" > /dev/null || same=0; done
    if [ "$same" = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run: DIFFERENT bytes"; fail=1; fi
    if diff -r -q "${d}1/processor0/10" "${d}ulp/processor0/10" > /dev/null; then
        echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  1-ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all parallel validation checks passed"
