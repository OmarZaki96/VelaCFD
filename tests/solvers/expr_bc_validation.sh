#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Expression boundary conditions (exprFixedValue, exprMixed) against
# OpenFOAM v1912.
#
#   TJunctionAverage  the rhoPimpleFoam/RAS tutorial (k-epsilon,
#                     uniformTotalPressure inlet, outletMappedUniformInlet-
#                     HeatAddition, viscousDissipation): outlet1's pressure
#                     is the mean of the inlet's area-weighted pressure and
#                     outlet2's (remote variables). Fixed time step, 20
#                     steps, upwind, tight solvers
#   channel           pimpleFoam laminar box channel: a vector exprFixedValue
#                     inlet profile of pos() and time() scaled by a remote
#                     variable of the cells ({internalField}); an exprMixed
#                     outlet pressure (value, gradient and a fraction
#                     expression of pos() and the patch flux phi); a scalar
#                     exprMixed on a transported scalar wall
#   channelParallel   the channel decomposed into 2 processes along the flow
#                     (inlet on one, outlet on the other): average(),
#                     weightAverage() and remote variables reduce over every
#                     process (OpenFOAM's gAverage/gSum), also where a
#                     process has no faces of the patch. Both runs are
#                     decomposed and reconstructed by OpenFOAM
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest value of the reference. Must-fail control: a
# changed expression in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/expr_bc_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: expr_bc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/RAS/TJunctionAverage" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v rhoPimpleFoam), tutorials: $TUT, work dir: $WORK"

# The Ubuntu v1912 package aborts on controlDict function objects
# (dictionary::digest); see tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
fd() { foamDictionary "$@" >/dev/null; }
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'
# Every solver to 1e-14: PCG for p, PBiCGStab for the transport equations.
tight() {
    for k in $(foamDictionary -entry solvers -keywords "$1/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$1/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$1/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1/system/fvSolution"
        foamDictionary -entry "solvers/$k/smoother" -remove "$1/system/fvSolution" >/dev/null 2>&1 || true
        if [[ $k =~ ^\"?\(?p ]]; then
            fd -entry "solvers/$k/solver" -set PCG "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DIC "$1/system/fvSolution"
        else
            fd -entry "solvers/$k/solver" -set PBiCGStab "$1/system/fvSolution"
            fd -entry "solvers/$k/preconditioner" -set DILU "$1/system/fvSolution"
        fi
    done
}

cases=()  # "name|app|time|control-file|control-sed|fields"

# --- TJunctionAverage -------------------------------------------------------------------
c="$WORK/TJunctionAverage"
rm -rf "$c" && cp -r "$TUT/compressible/rhoPimpleFoam/RAS/TJunctionAverage" "$c" && chmod -R u+w "$c"
for e in "adjustTimeStep no" "deltaT 0.0005" "endTime 0.01" "writeControl timeStep" "writeInterval 20" \
    "writePrecision 12" "runTimeModifiable false"; do
    fd -entry "${e%% *}" -set "${e#* }" "$c/system/controlDict"
done
# limitedLinear on the uniform initial fields depends on the sign of round-off.
for k in U k epsilon h R; do
    fd -entry "divSchemes/div(phi,$k)" -set "Gauss upwind" "$c/system/fvSchemes"
done
cat > "$c/system/fvSolution.new" <<EOF
$H
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(rho|rhoFinal)" { solver diagonal; }
 "(U|k|epsilon|h)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; transonic no; nOuterCorrectors 1; nCorrectors 5; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
mv "$c/system/fvSolution.new" "$c/system/fvSolution"
# The tutorial's "enabled" is not a v1912 option keyword (it reads "active").
sed -i '/enabled *true;/d' "$c/constant/fvOptions"
cases+=("TJunctionAverage|rhoPimpleFoam|0.01|0/p|s/0.5\*(pInlet/0.5005*(pInlet/|U p T k epsilon nut alphat phi")

# --- laminar channel ----------------------------------------------------------------------
c="$WORK/channel"
rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
cat > "$c/system/blockMeshDict" <<EOF
$H
vertices ( (0 0 0) (1 0 0) (1 0.25 0) (0 0.25 0) (0 0 0.25) (1 0 0.25) (1 0.25 0.25) (0 0.25 0.25) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 8 8) simpleGrading (1 1 1) );
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 hot { type wall; faces ((3 7 6 2)); }
 walls { type wall; faces ((0 1 5 4) (0 3 2 1) (4 5 6 7)); }
);
EOF
cat > "$c/system/controlDict" <<EOF
$H
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.1; deltaT 0.01;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions { sTransport { type scalarTransport; libs ("libsolverFunctionObjects.so"); field s; D 0.01;
    schemesField U; } }
EOF
cat > "$c/system/fvSchemes" <<EOF
$H
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear;
             div(phi,s) Gauss upwind; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(U|UFinal|s|sFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
printf '%s\ntransportModel Newtonian; nu 1e-3;\n' "$H" > "$c/constant/transportProperties"
printf '%s\nsimulationType laminar;\n' "$H" > "$c/constant/turbulenceProperties"
cat > "$c/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0.5 0 0);
boundaryField {
    inlet { type exprFixedValue; value uniform (0.5 0 0);
        variables ( "Umean{internalField} = average(mag(U))" "w = 1 + 0.3*sin(50*time())" );
        valueExpr "vector(w*Umean*(1 - pow((pos().y() - 0.125)/0.125, 2)), 0.05*pos().z(), 0)"; }
    outlet { type zeroGradient; }
    hot { type noSlip; }
    walls { type noSlip; }
}
EOF
cat > "$c/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField {
    inlet { type zeroGradient; }
    outlet { type exprMixed; value uniform 0; refValue uniform 0;
        valueExpr "0.01*pos().y()"; gradientExpr "-0.2*phi/area()";
        fractionExpr "pos().z() > 0.1 ? 1 : 0.25"; }
    hot { type zeroGradient; }
    walls { type zeroGradient; }
}
EOF
cat > "$c/0/s" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object s; }
dimensions [0 0 0 0 0 0 0]; internalField uniform 0;
boundaryField {
    inlet { type fixedValue; value uniform 1; }
    outlet { type zeroGradient; }
    hot { type exprMixed; value uniform 0; valueExpr "2 + pos().x()"; gradientExpr "0";
        variables "Tin{inlet} = weightAverage(s)"; fractionExpr "0.5*Tin"; }
    walls { type zeroGradient; }
}
EOF
cases+=("channel|pimpleFoam|0.1|0/U|s/0.05\*pos/0.05005*pos/|U p phi s")

# --- the channel on 2 processes ---------------------------------------------------------
c="$WORK/channelParallel"
rm -rf "$c" && cp -r "$WORK/channel" "$c"
cat > "$c/system/decomposeParDict" <<EOF
$H
numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }
EOF
cases+=("channelParallel|pimpleFoam|0.1|0/U|s/0.05\*pos/0.05005*pos/|U p phi s")

# --- run and compare -------------------------------------------------------------------
fail=0
for entry in "${cases[@]}"; do
    IFS="|" read -r name app t ctlFile ctlSed fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    v="${c}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    if [ -f "$c/system/decomposeParDict" ]; then
        for d in "$c" "$v" "${v}_control"; do (cd "$d" && decomposePar > log.decomposePar 2>&1) || { echo "$name: decomposePar failed"; exit 1; }; done
        (cd "$c" && LD_PRELOAD="$PRELOAD" $MPIRUN -np 2 $app -parallel > "log.$app" 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
        velaRun() { (cd "$1" && $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null && reconstructPar -latestTime > log.reconstructPar 2>&1); }
    else
        (cd "$c" && LD_PRELOAD="$PRELOAD" $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
        velaRun() { "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1; }
    fi
    velaRun "$v" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields || fail=1
    ctl="${v}_control/$ctlFile"
    [ -f "${v}_control/system/decomposeParDict" ] && ctl="${v}_control/processor0/$ctlFile ${v}_control/processor1/$ctlFile"
    for f in $ctl; do sed -i "$ctlSed" "$f"; done
    if cmp -s "${ctl%% *}" "$c/$ctlFile"; then echo "  control edit did not apply: $ctlSed"; fail=1; fi
    velaRun "${v}_control" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" = 0 ]; then echo "== all expression boundary condition cases passed"; else echo "== FAILED"; exit 1; fi
