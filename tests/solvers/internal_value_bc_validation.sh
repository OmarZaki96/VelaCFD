#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# fixedInternalValue, mappedFixedInternalValue and
# mappedFixedPushedInternalValue against OpenFOAM v1912:
#
#   pitzDailyKEpsilonFIV simpleFoam pitzDaily kEpsilon (30 iterations):
#                epsilon fixedInternalValue on the outlet (the cells next to
#                it are held by the epsilon matrix, as the wall-function
#                cells are)
#   pitzDailySSTFIV the same with kOmegaSST and omega
#   chInternal   pimpleFoam laminar 2-D channel (40 steps) whose inlet is a
#                mappedPatch sampling the outlet (nearestPatchFace): U
#                mappedFixedInternalValue with setAverage
#   chInternalFace the same with sampleMode nearestFace
#   chPushed     the same with sampleMode nearestCell half-way down the
#                channel: U mappedFixedPushedInternalValue
#   ch*Par       the three channels decomposed over 2 processors (simple
#                2 1 1: the inlet samples the other processor), run with
#                pimpleFoam -parallel; each processor's fields compared
#   chInternalSplit  simple 2 2 1 puts the inlet's cells on a processor
#                boundary: VelaCFD must refuse it
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest deviation of the reference from its offset.
# Must-fail controls: zeroGradient (fixedInternalValue) or mapped instead
# in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/internal_value_bc_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: internal_value_bc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/RAS/TJunction" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# tight case: every solver to 1e-14 (PBiCGStab for transport equations,
# PCG for GAMG pressure solvers: neither Gauss-Seidel nor GAMG gets there).
tight() {
    for k in $(foamDictionary -entry solvers -keywords "$1/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$1/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$1/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1/system/fvSolution"
        # The alpha solution keeps its own solver (MULES settings).
        [[ $k =~ alpha ]] && continue
        if ! [[ $k =~ ^\"?\(?(p|rho|p_rgh|pcorr) ]]; then
            fd -entry "solvers/$k/solver" -set PBiCGStab "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DILU "$1/system/fvSolution"
            foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        elif [ "$(foamDictionary -entry "solvers/$k/solver" -value "$1/system/fvSolution")" = GAMG ]; then
            fd -entry "solvers/$k/solver" -set PCG "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DIC "$1/system/fvSolution"
            foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        fi
    done
}
# common case endTime writeInterval(steps)
common() {
    local c=$1
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$3" "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    # limitedLinear flips on round-off in uniform initial fields: upwind.
    sed -i -E 's/Gauss limitedLinearV? 1;/Gauss upwind;/' "$c/system/fvSchemes"
    tight "$c"
}
cases=()
declare -A appOf=() endOf=() fieldsOf=() controlOf=() tolOf=()

# --- pitzDaily (simpleFoam, kEpsilon and kOmegaSST) -------------------------------------
# pitz <case> <model> <field>
pitz() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$c"
    chmod -R u+w "$c"
    fd -entry RAS/RASModel -set "$2" "$c/constant/turbulenceProperties"
    common "$c" 30 30
    fd -entry boundaryField.outlet -set "{ type fixedInternalValue; }" "$c/0/$3"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    cases+=("$1")
    appOf[$1]=simpleFoam
    endOf[$1]=30
    fieldsOf[$1]="p U k $3"
    controlOf[$1]="0/$3 boundaryField.outlet.type zeroGradient"
}
pitz pitzDailyKEpsilonFIV kEpsilon epsilon
pitz pitzDailySSTFIV kOmegaSST omega

# --- channel with a recycled inlet (pimpleFoam, laminar) -------------------------------
# channel <case> <sampleMode> <offset> <U inlet condition>
channel() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    local hdr='FoamFile { version 2.0; format ascii;'
    local sp="samplePatch none;"
    [ "$2" = nearestPatchFace ] && sp="samplePatch outlet;"
    cat > "$c/system/blockMeshDict" <<EOF
$hdr class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.01) (1 0 0.01) (1 0.1 0.01) (0 0.1 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 8 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type mappedPatch; sampleMode $2; sampleRegion region0; $sp offsetMode uniform; offset $3;
            faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$c/system/controlDict" <<EOF
$hdr class dictionary; object controlDict; }
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.2; deltaT 0.005;
writeControl timeStep; writeInterval 40; writeFormat ascii; writePrecision 17; timeFormat general;
timePrecision 6; runTimeModifiable false;
EOF
    cat > "$c/system/fvSchemes" <<EOF
$hdr class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<EOF
$hdr class dictionary; object fvSolution; }
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    pFinal { \$p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    UFinal { \$U; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    cat > "$c/constant/transportProperties" <<EOF
$hdr class dictionary; object transportProperties; }
transportModel Newtonian; nu 0.01;
EOF
    cat > "$c/constant/turbulenceProperties" <<EOF
$hdr class dictionary; object turbulenceProperties; }
simulationType laminar;
EOF
    cat > "$c/0/U" <<EOF
$hdr class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { $4 }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    cat > "$c/0/p" <<EOF
$hdr class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    cases+=("$1")
    appOf[$1]=pimpleFoam
    endOf[$1]=0.2
    fieldsOf[$1]="p U"
    controlOf[$1]="0/U boundaryField.inlet.type mapped"
}
avg="setAverage true; average (1 0 0); value uniform (1 0 0);"
channel chInternal nearestPatchFace "(1 0 0)" "type mappedFixedInternalValue; $avg"
channel chInternalFace nearestFace "(1 0 0)" "type mappedFixedInternalValue; $avg"
channel chPushed nearestCell "(0.51 0 0)" "type mappedFixedPushedInternalValue; interpolationScheme cell; $avg"

# --- run and compare ----------------------------------------------------------
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    app=${appOf[$name]}
    t=${endOf[$name]}
    rm -rf "${v:?}" "${v:?}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    tol=${tolOf[$name]:-1e-8}
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" ${fieldsOf[$name]} || fail=1
    read -r file key val <<<"${controlOf[$name]}"
    fd -entry "$key" -set "$val" "${v}_control/$file"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" ${fieldsOf[$name]} > "${v}_control/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"
        fail=1
    elif grep -q FAILED "${v}_control/compare.txt"; then
        echo "  must-fail control: detected (as required)"
    else
        echo "  must-fail control: the comparison did not run"
        cat "${v}_control/compare.txt"
        fail=1
    fi
done
# --- decomposed channels (2 processors, inlet and outlet on different ones) --------
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
for base in chInternal chInternalFace chPushed; do
    name=${base}Par
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    for k in "$c" "$v" "${v}_control"; do
        rm -rf "${k:?}"
        cp -r "$WORK/$base" "$k"
        rm -rf "$k"/0.[0-9]* "$k"/log.* "$k"/processor*
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
            > "$k/system/decomposeParDict"
    done
    fd -entry boundaryField.inlet.type -set mapped "${v}_control/0/U"
    for k in "$c" "$v" "${v}_control"; do
        (cd "$k" && decomposePar > log.decomposePar 2>&1) || { echo "$name: decomposePar failed"; exit 1; }
    done
    (cd "$c" && $MPIRUN -np 2 pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
        { echo "$name: pimpleFoam -parallel failed"; tail "$c/log.pimpleFoam"; fail=1; continue; }
    for k in "$v" "${v}_control"; do
        (cd "$k" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err) ||
            { echo "$name: vela -parallel failed in $k"; tail "$k/log.vela" "$k/log.vela.err"; fail=1; continue 2; }
    done
    echo "== $name (pimpleFoam -parallel, 2 processors, t = 0.2)"
    for p in 0 1; do
        python3 "$COMPARE" "$v/processor$p/0.2" "$c/processor$p/0.2" 1e-8 p U || fail=1
    done
    if python3 "$COMPARE" "${v}_control/processor0/0.2" "$c/processor0/0.2" 1e-8 p U > /dev/null 2>&1; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done
# Split across the inlet (simple 2 2 1): the written cells lie on a
# processor boundary, which VelaCFD refuses (OpenFOAM's processor patches
# would keep the cells' previous values there).
name=chInternalSplit
if [ -z "${VELA_CASES:-}" ] || [[ $name =~ $VELA_CASES ]]; then
    k="$WORK/$name"
    rm -rf "${k:?}"
    cp -r "$WORK/chInternal" "$k"
    rm -rf "$k"/0.[0-9]* "$k"/log.* "$k"/processor*
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (2 2 1); delta 0.001; }\n' \
        > "$k/system/decomposeParDict"
    (cd "$k" && decomposePar > log.decomposePar 2>&1) || { echo "$name: decomposePar failed"; exit 1; }
    echo "== $name (must be refused)"
    if (cd "$k" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
        echo "  vela ran: NOT refused"
        fail=1
    elif grep -q "mappedInternalValueParallel" "$k/log.vela"; then
        echo "  refused (as required)"
    else
        echo "  vela failed without the expected refusal"
        tail "$k/log.vela"
        fail=1
    fi
fi
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi
