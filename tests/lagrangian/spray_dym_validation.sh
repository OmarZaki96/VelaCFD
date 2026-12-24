#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of sprayDyMFoam (sprayFoam on a moving mesh): VelaCFD
# against a real OpenFOAM installation. v1912 has no sprayDyMFoam tutorial,
# so the cases are spray_validation.sh's reduced aachenBomb (11x11x25 cells,
# chemistry and combustion off, tight linear solvers, gas at 450 K) on a
# moving mesh, its walls movingWallVelocity:
#
#   piston     the bottom wall split off and pushed up at 5 m/s by
#              velocityComponentLaplacian (component y; the top fixed, the
#              side walls slip), so the cells are compressed (V0 != V),
#              1 ms: parcels to 1e-8, carrier to 1e-9, cloud sources to
#              1e-8 and the per-step cloud summary to 1e-8 at 0.5 and 1 ms
#   restart    piston restarted from OpenFOAM's 0.5 ms state (moved points,
#              rhoUf, parcels) by both codes, compared at 1 ms
#   translate  the whole mesh translated sideways (solidBody linearMotion
#              (2 0 0) m/s), 0.2 ms
#   parallel   piston on 2 processors (split across the spray), against
#              OpenFOAM -parallel, 1 ms
#   noCorrPhi  piston with correctPhi off, 0.2 ms (psi's old level is then
#              made in the first pressure equation, as in sprayFoam, not by
#              CorrectPhi at the start of the step)
#
# Both codes agree to round-off (~1e-13). Must-fail control: the piston
# velocity changed by 0.1% (5 -> 5.005 m/s) in a VelaCFD copy, compared with
# the piston at 0.5 ms; the comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/spray_dym_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: spray_dym_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v sprayDyMFoam >/dev/null || { echo "OpenFOAM is not sourced (sprayDyMFoam not found)"; exit 1; }
command -v chemkinToFoam >/dev/null || { echo "OpenFOAM's chemkinToFoam not found"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
CLOUD=sprayCloud
FIELDS="positions,U,d,T,nParticle,Cp,rho,mass0,sigma,mu,d0,YC7H16(l),age,ms,liquidCore,KHindex,y,yDot,tc,injector,user"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/sprayFoam/aachenBomb" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/sprayFoam/aachenBomb"
echo "== OpenFOAM: $(command -v sprayDyMFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

base="$WORK/aachenBomb"
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
edit "$base/system/blockMeshDict" "s.replace('(41 41 100)', '(11 11 25)')"
edit "$base/system/controlDict" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
edit "$base/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
edit "$base/system/controlDict" "re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', s, flags=re.S)"
edit "$base/constant/chemistryProperties" "re.sub(r'\nchemistry\s+on;', '\nchemistry off;', s)"
edit "$base/constant/combustionProperties" "re.sub(r'\ncombustionModel\s+\w+;', '\ncombustionModel none;', s)"
edit "$base/constant/thermophysicalProperties" "re.sub(r'\nCHEMKIN\w*\s+[^;]*;', '', s)"
edit "$base/constant/thermophysicalProperties" "re.sub(r'\n(inertSpecie\s)', '\nchemistryReader foamChemistryReader;\nfoamChemistryFile \"<constant>/reactions\";\nfoamChemistryThermoFile \"<constant>/thermo.compressibleGas\";\n' + r'\n\g<1>', s)"
edit "$base/system/fvSolution" "re.sub(r'solver\s+GAMG;', 'solver PCG; preconditioner DIC;', s)"
edit "$base/system/fvSolution" "re.sub(r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU;', s)"
edit "$base/system/fvSolution" "re.sub(r'smoother\s+\w+;', '', s)"
edit "$base/system/fvSolution" "re.sub(r'tolerance\s+[^;]+;', 'tolerance 1e-14;', s)"
edit "$base/system/fvSolution" "re.sub(r'relTol\s+[^;]+;', 'relTol 0;', s)"
(cd "$base" && chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
    constant/reactions constant/thermo.compressibleGas > log.chemkinToFoam 2>&1) ||
    { echo "chemkinToFoam failed"; tail "$base/log.chemkinToFoam"; exit 1; }
# Gas at 450 K: at 800 K the smallest drops evaporate away, and whether one
# goes in this step or the next is decided by round-off (the two codes'
# PCG solutions of cellMotionUy and pcorr differ by ~1e-17 m in the points),
# after which the coupled carrier drifts apart.
edit "$base/0/T" "re.sub(r'\ninternalField\s+uniform\s+800;', '\ninternalField uniform 450;', s)"
# The piston mesh: the bottom (y = 0) and top (y = 0.1) faces as their own
# wall patches.
edit "$base/system/blockMeshDict" "s.replace('        (4 5 6 7)\n', '').replace('        (3 2 1 0)\n', '')"
edit "$base/system/blockMeshDict" "s.replace('    wall walls', '    wall top\n    (\n        (4 5 6 7)\n    )\n    wall bottom\n    (\n        (3 2 1 0)\n    )\n    wall walls')"
for f in "$base"/0/*; do
    edit "$f" "re.sub(r'\n(\s+)walls(\s*\n)', r'\n\1\"(walls|top|bottom)\"\2', s)"
done
edit "$base/0/U" "re.sub(r'(\"\(walls\|top\|bottom\)\"\s*\{\s*type\s+)[^;]*;[^}]*', r'\1movingWallVelocity;\n        value           uniform (0 0 0);\n    ', s, count=1)"
edit "$base/system/controlDict" "re.sub(r'\napplication\s+[^;]*;', '\napplication sprayDyMFoam;', s)"
# OpenFOAM selects pcorrFinal; dpdt's mesh-flux term needs div(meshPhi,p).
edit "$base/system/fvSolution" "s.replace('solvers\n{', 'solvers\n{\n    \"pcorr.*\" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }\n    \"cellMotionUy.*\" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }\n', 1)"
edit "$base/system/fvSchemes" "re.sub(r'(\ndivSchemes\s*\{)', r'\1\n    div(meshPhi,p) Gauss linear;', s)"
edit "$base/system/fvSchemes" "re.sub(r'(\nlaplacianSchemes\s*\{)', r'\1\n    laplacian(diffusivity,cellMotionUy) Gauss linear uncorrected;', s)"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
grep -q "bottom" "$base/constant/polyMesh/boundary" || { echo "blockMesh: no bottom patch"; exit 1; }

setControl() {  # case endTime writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $3;', s)"
}
piston() {  # case [velocity]
    cat > "$1/0/pointMotionUy" <<EOF
FoamFile { version 2.0; format ascii; class pointScalarField; object pointMotionUy; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform 0;
boundaryField
{
    bottom { type uniformFixedValue; uniformValue constant ${2:-5}; }
    top { type fixedValue; value uniform 0; }
    walls { type slip; }
}
EOF
    cat > "$1/constant/dynamicMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver velocityComponentLaplacian;
component y;
diffusivity uniform;
EOF
}
mk() {  # name: copies the base case
    rm -rf "${WORK:?}/$1"
    cp -r "$base" "$WORK/$1"
}
mk piston
piston "$WORK/piston"
setControl "$WORK/piston" 1e-3 5e-4
mk translate
setControl "$WORK/translate" 2e-4 2e-4
cat > "$WORK/translate/constant/dynamicMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver solidBody;
solidBodyMotionFunction linearMotion;
linearMotionCoeffs { velocity (2 0 0); }
EOF
mk noCorrPhi
piston "$WORK/noCorrPhi"
setControl "$WORK/noCorrPhi" 2e-4 2e-4
edit "$WORK/noCorrPhi/system/fvSolution" "re.sub(r'(\n\s*transonic\s+no;)', r'\1\n    correctPhi      no;', s)"
for c in piston translate noCorrPhi; do
    rm -rf "${WORK:?}/${c}_vela"
    cp -r "$WORK/$c" "$WORK/${c}_vela"
done
mk control
piston "$WORK/control" 5.005
setControl "$WORK/control" 5e-4 5e-4

fail=0
runOF() {
    (cd "$1" && sprayDyMFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# compareSummary, compareCarrier, compareSources, compareTime.
# shellcheck source=tests/lagrangian/spray_compare.sh
source "$HERE/spray_compare.sh"
TOLP=1e-8 TOLC=1e-9 TOLS=1e-8 TOLSUM=1e-8
compareCase() {  # of-case vela-case times...
    local of=$1 vela=$2 ok=1
    shift 2
    for t in "$@"; do
        compareTime "$WORK/$of" "$WORK/$vela" "$t" || ok=0
    done
    compareSummary "$WORK/$of/log.of" "$WORK/$vela/log.vela" "$TOLSUM" || ok=0
    [ "$ok" = 1 ] && echo "== $vela: PASS" || { echo "== $vela: FAIL"; fail=1; }
}

runOF "$WORK/piston"
runVela "$WORK/piston_vela"
grep -q "^VelaCFD .* vela (sprayDyMFoam)" "$WORK/piston_vela/log.vela" ||
    { echo "vela did not run sprayDyMFoam"; fail=1; }
compareCase piston piston_vela 0.0005 0.001

# Restart: both codes continue OpenFOAM's 0.5 ms state.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/piston/0" "$WORK/piston/0.0005" "$WORK/piston/constant" "$WORK/piston/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
[ -f "$WORK/restart/0.0005/polyMesh/points" ] && [ -f "$WORK/restart/0.0005/rhoUf" ] ||
    { echo "OpenFOAM wrote no moved points or rhoUf at 0.5 ms"; fail=1; }
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart restart_vela 0.001

for c in translate noCorrPhi; do
    runOF "$WORK/$c"
    runVela "$WORK/${c}_vela"
    compareCase "$c" "${c}_vela" 0.0002
done

# Decomposed: the piston on 2 processors split across the spray (parcels on
# both, the processor boundary moving with the mesh), against OpenFOAM
# -parallel: the reconstructed fields, sources and parcels, each
# processor's parcels and the summaries.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
for c in parallel parallel_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/piston/0" "$WORK/piston/constant" "$WORK/piston/system" "$WORK/$c/"
    rm -rf "$WORK/$c"/0/polyMesh "$WORK/$c"/0/uniform
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$WORK/$c/system/decomposeParDict"
    (cd "$WORK/$c" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed in $c"; exit 1; }
done
(cd "$WORK/parallel" && OMP_NUM_THREADS=1 $MPIRUN -np 2 sprayDyMFoam -parallel > log.of 2>&1 < /dev/null &&
    reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed"; tail "$WORK/parallel/log.of"; exit 1; }
(OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -case "$WORK/parallel_vela" > "$WORK/parallel_vela/log.vela" 2>&1 < /dev/null &&
    cd "$WORK/parallel_vela" && reconstructPar > log.reconstructPar 2>&1) ||
    { echo "vela -parallel failed"; tail -20 "$WORK/parallel_vela/log.vela"; exit 1; }
grep -q "^nProcs : 2" "$WORK/parallel_vela/log.vela" || { echo "vela did not run on 2 processes"; fail=1; }
for p in 0 1; do
    echo "-- parallel, processor$p, t = 0.001"
    [ -f "$WORK/parallel/processor$p/0.001/lagrangian/sprayCloud/origId" ] ||
        { echo "processor$p has no parcels at 1 ms"; fail=1; }
    python3 "$HERE/compare_cloud.py" "$WORK/parallel/processor$p/0.001/lagrangian/sprayCloud" \
        "$WORK/parallel_vela/processor$p/0.001/lagrangian/sprayCloud" "$TOLP" || fail=1
done
compareCase parallel parallel_vela 0.0005 0.001

echo "-- must-fail control (piston velocity 5 -> 5.005 m/s)"
runVela "$WORK/control"
if compareTime "$WORK/piston" "$WORK/control" 0.0005 > "$WORK/control.cmp" 2>&1; then
    echo "== control: NOT detected (the comparison is blind)"
    fail=1
else
    echo "== control: detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== sprayDyMFoam validation: PASS" || echo "== sprayDyMFoam validation: FAIL"
exit "$fail"
