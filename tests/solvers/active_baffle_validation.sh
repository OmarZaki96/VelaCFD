#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Active baffles (activeBaffleVelocity, activePressureForceBaffleVelocity)
# in pimpleFoam and simpleFoam against OpenFOAM v1912. Both rescale, once
# per time step, the face areas of a wall patch and of the cyclic pair on
# the same faces as the baffle opens.
#
# Mesh: a 2-D laminar channel 1 x 0.2 m (40 x 10 cells, nu 1e-3, inlet
# 1 m/s) with a baffle across its upper half at x = 0.5, made by OpenFOAM's
# PDRMesh from a faceSet (the wall pair baffleWall and the cyclic pair
# baffleCyclic_half0/1, as in the PDRFoam tutorial):
#   activeBaffle        pimpleFoam, activeBaffleVelocity (orientation -1),
#                       30 steps of 1 ms: the baffle opens 2% per step
#   activeBaffleRestart restarted from OpenFOAM's time 0.01 of activeBaffle
#                       (the open fraction written into U is read back)
#   pressureForce       activePressureForceBaffleVelocity, area-averaged
#                       pressure, opening, inlet ramped from 0 to 1 m/s:
#                       shut until the pressure difference passes the
#                       threshold (step 16), then opens
#   pressureForceClose  force based, opening false: open until the force
#                       difference passes the threshold (step 11), then
#                       closes
#   simpleActiveBaffle  simpleFoam, activeBaffleVelocity, 30 iterations
#
# Fields of the last time (1e-8 of the largest value) and every logged
# open fraction (1e-10 relative) are compared. Solvers run to 1e-14.
# Must-fail control: openingTime x1.001 in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/active_baffle_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: active_baffle_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
command -v PDRMesh >/dev/null || { echo "OpenFOAM's PDRMesh not found"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
echo "== OpenFOAM: $(command -v pimpleFoam), work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'

# --- base case ---------------------------------------------------------------------
b="$WORK/base"
rm -rf "$b" && mkdir -p "$b/system" "$b/constant" "$b/0"
cat > "$b/system/blockMeshDict" <<EOF
$H
vertices ( (0 0 0) (1 0 0) (1 0.2 0) (0 0.2 0) (0 0 0.02) (1 0 0.02) (1 0.2 0.02) (0 0.2 0.02) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 10 1) simpleGrading (1 1 1) );
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
 blockedFaces { type wall; faces (); }
 baffleWall { type wall; faces (); }
 baffleCyclic_half0 { type cyclic; neighbourPatch baffleCyclic_half1; faces (); }
 baffleCyclic_half1 { type cyclic; neighbourPatch baffleCyclic_half0; faces (); }
);
EOF
cat > "$b/system/topoSetDict" <<EOF
$H
actions (
 { name blockedFacesSet; type faceSet; action new; source boxToFace; box (2 2 2) (3 3 3); }
 { name blockedCellsSet; type cellSet; action new; source boxToCell; box (2 2 2) (3 3 3); }
 { name coupledFacesSet; type faceSet; action new; source boxToFace; box (0.49 0.09 -1) (0.51 0.21 1); }
);
EOF
cat > "$b/system/PDRMeshDict" <<EOF
$H
blockedFaces ((blockedFacesSet blockedFaces));
coupledFaces { coupledFacesSet { wallPatch baffleWall; cyclicMasterPatch baffleCyclic_half0; } }
blockedCells blockedCellsSet;
defaultPatch walls;
EOF
cat > "$b/system/controlDict" <<EOF
$H
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.001;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
cat > "$b/system/fvSchemes" <<EOF
$H
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
cat > "$b/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
printf '%s\ntransportModel Newtonian; nu 1e-3;\n' "$H" > "$b/constant/transportProperties"
printf '%s\nsimulationType laminar;\n' "$H" > "$b/constant/turbulenceProperties"
cat > "$b/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField {
 inlet { type fixedValue; value uniform (1 0 0); }
 outlet { type zeroGradient; }
 walls { type noSlip; }
 frontAndBack { type empty; }
 blockedFaces { type noSlip; }
 baffleWall { type activeBaffleVelocity; cyclicPatch baffleCyclic_half0; orientation -1; openingTime 0.05;
     maxOpenFractionDelta 0.1; openFraction 0; value uniform (0 0 0); }
 baffleCyclic_half0 { type cyclic; }
 baffleCyclic_half1 { type cyclic; }
}
EOF
cat > "$b/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField {
 inlet { type zeroGradient; }
 outlet { type fixedValue; value uniform 0; }
 walls { type zeroGradient; }
 frontAndBack { type empty; }
 blockedFaces { type zeroGradient; }
 baffleWall { type zeroGradient; }
 baffleCyclic_half0 { type cyclic; }
 baffleCyclic_half1 { type cyclic; }
}
EOF
# PDRMesh -overwrite writes the baffled mesh into the start time.
(cd "$b" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && PDRMesh -overwrite > log.PDRMesh 2>&1) ||
    { echo "mesh preparation failed"; tail "$b"/log.*; exit 1; }
rm -rf "${b:?}/constant/polyMesh" && mv "$b/0/polyMesh" "$b/constant/"
rm -rf "${b:?}/constant/polyMesh/sets"

cases=()  # "name|app|end time|fields|restart-from"
mk() { rm -rf "$WORK/$1" && cp -r "$b" "$WORK/$1"; }
U() { fd -entry "boundaryField/baffleWall/$1" -set "$2" "$WORK/$3/0/U"; }

mk activeBaffle
cases+=("activeBaffle|pimpleFoam|0.03|U p phi|")
cases+=("activeBaffleRestart|pimpleFoam|0.03|U p phi|activeBaffle")

pf() {  # name threshold forceBased opening
    mk "$1"
    fd -entry boundaryField/baffleWall -set "{ type activePressureForceBaffleVelocity; cyclicPatch baffleCyclic_half0;
        openingTime 0.05; maxOpenFractionDelta 0.1; openFraction 0; minThresholdValue $2; forceBased $3;
        opening $4; value uniform (0 0 0); }" "$WORK/$1/0/U"
    # The inlet ramps up, so the difference crosses the threshold mid-run.
    fd -entry boundaryField/inlet -set "{ type uniformFixedValue; uniformValue table ((0 (0 0 0)) (0.03 (1 0 0)));
        value uniform (0 0 0); }" "$WORK/$1/0/U"
}
pf pressureForce 4.5 false true
cases+=("pressureForce|pimpleFoam|0.03|U p phi|")
pf pressureForceClose 0.00165 true false
cases+=("pressureForceClose|pimpleFoam|0.03|U p phi|")

mk simpleActiveBaffle
c="$WORK/simpleActiveBaffle"
for e in "application simpleFoam" "endTime 30" "deltaT 1"; do fd -entry "${e%% *}" -set "${e#* }" "$c/system/controlDict"; done
U openingTime 50 simpleActiveBaffle
fd -entry ddtSchemes/default -set steadyState "$c/system/fvSchemes"
cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
 U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
EOF
cases+=("simpleActiveBaffle|simpleFoam|30|U p phi|")

# Every logged open fraction within 1e-10 (relative); the same count.
compareFractions() {  # vela-log of-log
    python3 - "$1" "$2" <<'PY'
import re, sys
def fr(p):
    return [float(x) for x in re.findall(r"^(?:openFraction|Open fraction) = (\S+)$", open(p).read(), re.M)]
a, b = fr(sys.argv[1]), fr(sys.argv[2])
d = max((abs(x - y) / max(abs(y), 1e-300) for x, y in zip(a, b)), default=0.0)
bad = len(a) != len(b) or not a or d > 1e-10
print(f"  open fraction: {len(a)} vs {len(b)} lines, last {a[-1] if a else '-'} vs {b[-1] if b else '-'}, "
      f"max rel diff {d:.3e}" + ("  FAILED" if bad else ""))
sys.exit(1 if bad else 0)
PY
}

# --- run and compare ---------------------------------------------------------------------
fail=0
for entry in "${cases[@]}"; do
    IFS="|" read -r name app t fields from <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    if [ -n "$from" ]; then
        [ -d "$WORK/$from/0.01" ] || { echo "$name: needs $from's OpenFOAM output (run it too)"; exit 1; }
        rm -rf "$c" && mkdir -p "$c"
        cp -r "$WORK/$from/constant" "$WORK/$from/system" "$WORK/$from/0.01" "$c/"
        fd -entry startTime -set 0.01 "$c/system/controlDict"
    fi
    v="${c}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name ($app, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields || fail=1
    compareFractions "$v/log.vela" "$c/log.$app" || fail=1
    s=$(ls -d "${v}_control"/[0-9]* | sort -g | head -1)
    ot=$(foamDictionary -entry boundaryField/baffleWall/openingTime -value "$s/U")
    nt=$(python3 -c "print(repr($ot * 1.001))")
    fd -entry boundaryField/baffleWall/openingTime -set "$nt" "$s/U"
    echo "  control: openingTime $ot -> $nt"
    "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 $fields > /dev/null 2>&1 &&
        compareFractions "${v}_control/log.vela" "$c/log.$app" > /dev/null 2>&1; then
        echo "  must-fail control: NOT detected"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done
[ $fail = 0 ] && echo "== all active baffle cases passed" || { echo "== active baffle validation FAILED"; exit 1; }
