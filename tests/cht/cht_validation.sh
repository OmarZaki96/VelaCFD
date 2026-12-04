#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the multi-region solvers: VelaCFD (the `vela` command,
# as chtMultiRegionSimpleFoam and chtMultiRegionFoam) against a real
# OpenFOAM installation, on a multi-region case built the way the
# multiRegionHeater tutorial is (blockMesh, topoSet cell zones,
# splitMeshRegions -cellZones): three solid regions (heSolidThermo,
# constIso, different conductivities) side by side, coupled by mappedWall
# patches with compressible::turbulentTemperatureCoupledBaffleMixed, a hot
# wall under the heater and fixed temperatures at the two ends:
#   - steadySolids: chtMultiRegionSimpleFoam, 30 iterations, h relaxed 0.7;
#   - transientSolids: chtMultiRegionFoam, fixed time step;
#   - adaptiveSolids: chtMultiRegionFoam with adjustTimeStep and maxDi
#     (the time steps are compared too), lighter solids so heat spreads;
#   - heatSourceSolids, heatSourceTransient: fvOptions in the regions, a
#     semi-implicit heat source in the heater (system/heater/fvOptions),
#     limitTemperature and a fixedTemperatureConstraint at a point in
#     rightSolid (constant/rightSolid/fvOptions); the transient case with
#     two outer correctors, the first relaxed;
#   - jouleHeating, jouleHeatingSigmaT, jouleHeatingTransient: the
#     jouleHeatingSolid tutorial (jouleHeatingSource; electrical
#     conductivity from a field file, or a table of T), shortened.
# Linear solvers converge to 1e-12. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the conductivity of
# one region changed by 0.1% in the VelaCFD copy (in the Joule heating
# cases, the applied voltage), and must FAIL. A
# determinism gate runs the transient case twice with binary output and
# requires identical bytes; its control changes a conductivity by one unit
# in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/cht/cht_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: cht_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v chtMultiRegionFoam >/dev/null || { echo "OpenFOAM is not sourced (chtMultiRegionFoam not found)"; exit 1; }
for b in vela velaChtMultiRegion velaChtMultiRegionSimple; do
    [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }
done
COMPARE="$HERE/../solvers/compare_fields.py"
REGIONS="heater leftSolid rightSolid"
echo "== OpenFOAM: $(command -v chtMultiRegionFoam), work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'

# Scales a numeric entry of a dictionary file (factor, or "ulp" for the next
# double above it).
scaleEntry() {  # file entry how
    python3 - "$@" <<'EOF'
import math, re, sys
path, entry, how = sys.argv[1:4]
key = entry.split("/")[-1]
text = open(path).read()
m = re.search(r"(\b" + re.escape(key) + r"\s+(?:uniform\s+)?)([-+0-9.eE]+)(\s*;)", text)
if not m:
    sys.exit(f"{path}: no {key} entry")
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(path, "w").write(text[: m.start(2)] + repr(new) + text[m.end(2):])
print(f"  control: {key} {old!r} -> {new!r}")
EOF
}

# The base case: one block, three cell zones split into regions.
base="$WORK/base"
rm -rf "$base" && mkdir -p "$base/system" "$base/constant" "$base/0"
cat > "$base/system/blockMeshDict" <<EOF
$H
vertices ( (0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.1) (1 0 0.1) (1 0.5 0.1) (0 0.5 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (30 10 1) simpleGrading (1 1 1) );
boundary (
 minX { type wall; faces ((0 4 7 3)); }
 maxX { type wall; faces ((1 2 6 5)); }
 bottom { type wall; faces ((0 1 5 4)); }
 top { type wall; faces ((3 7 6 2)); }
 frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
cat > "$base/system/topoSetDict" <<EOF
$H
actions (
 { name leftSolid; type cellSet; action new; source boxToCell; sourceInfo { box (-1 -1 -1) (0.3 1 1); } }
 { name leftSolid; type cellZoneSet; action new; source setToCellZone; sourceInfo { set leftSolid; } }
 { name heater; type cellSet; action new; source boxToCell; sourceInfo { box (0.3 -1 -1) (0.6 0.3 1); } }
 { name heater; type cellZoneSet; action new; source setToCellZone; sourceInfo { set heater; } }
 { name rightSolid; type cellSet; action new; source cellToCell; sourceInfo { set leftSolid; } }
 { name rightSolid; type cellSet; action add; source cellToCell; sourceInfo { set heater; } }
 { name rightSolid; type cellSet; action invert; }
 { name rightSolid; type cellZoneSet; action new; source setToCellZone; sourceInfo { set rightSolid; } }
);
EOF
cat > "$base/system/controlDict" <<EOF
$H
application chtMultiRegionSimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 30; deltaT 1;
writeControl timeStep; writeInterval 30; purgeWrite 0; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
cat > "$base/system/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
printf '%s\n' "$H" > "$base/system/fvSolution"
printf '%s\nregions ( fluid () solid (heater leftSolid rightSolid) );\n' "$H" > "$base/constant/regionProperties"
printf 'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }\n%s\n' \
    'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);' > "$base/constant/g"
cat > "$base/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0]; internalField uniform 300;
boundaryField { minX { type fixedValue; value uniform 300; } maxX { type fixedValue; value uniform 400; }
  bottom { type zeroGradient; } top { type zeroGradient; } frontAndBack { type empty; } }
EOF
cat > "$base/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;
boundaryField { ".*" { type calculated; value uniform 1e5; } frontAndBack { type empty; } }
EOF
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1) ||
    { echo "base case: mesh generation failed"; exit 1; }
for r in $REGIONS; do
    case $r in heater) k=80 ;; leftSolid) k=8 ;; rightSolid) k=20 ;; esac
    mkdir -p "$base/system/$r"
    cat > "$base/constant/$r/thermophysicalProperties" <<EOF
$H
thermoType { type heSolidThermo; mixture pureMixture; transport constIso; thermo hConst;
  equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }
mixture { specie { molWeight 50; } transport { kappa $k; } thermodynamics { Hf 0; Cp 450; }
  equationOfState { rho 8000; } }
EOF
    cat > "$base/system/$r/fvSchemes" <<EOF
$H
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default none; laplacian(alpha,h) Gauss linear corrected; }
interpolationSchemes { default linear; } snGradSchemes { default corrected; }
EOF
    cat > "$base/system/$r/fvSolution" <<EOF
$H
solvers { "h(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; } }
SIMPLE { nNonOrthogonalCorrectors 0; }
PIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { h 0.7; } }
EOF
    rm -f "$base/0/$r/cellToRegion"
    for p in $(foamDictionary -keywords -entry boundaryField "$base/0/$r/T" | grep _to_); do
        fd -entry "boundaryField/$p" -set "{ type compressible::turbulentTemperatureCoupledBaffleMixed; Tnbr T;
            kappaMethod solidThermo; value uniform 300; }" "$base/0/$r/T"
        fd -entry "boundaryField/$p" -set "{ type calculated; value uniform 1e5; }" "$base/0/$r/p"
    done
done
rm -f "$base/0/cellToRegion" "$base/0/T" "$base/0/p" "$base/constant/cellToRegion"
# The wall under the heater is hot.
fd -entry boundaryField/bottom -set "{ type fixedValue; value uniform 500; }" "$base/0/heater/T"

# --- cases -------------------------------------------------------------------
# Each entry: name, OpenFOAM solver, compared time, then the must-fail
# control: a file of the VelaCFD copy, its entry and the factor.
cases=()
kappaCtl="constant/rightSolid/thermophysicalProperties kappa 1.001"
voltCtl="0/solid/jouleHeatingSource:V value 1.001"
TUT=${FOAM_TUTORIALS:-/usr/share/doc/openfoam-examples/examples}
newCase() { rm -rf "$2" && cp -r "$1" "$2" && rm -rf "$2"/log.*; }

c="$WORK/steadySolids"
newCase "$base" "$c"
cases+=("steadySolids chtMultiRegionSimpleFoam 30 $kappaCtl")

transient() {  # case endTime deltaT writeInterval
    fd -entry application -set chtMultiRegionFoam "$1/system/controlDict"
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry deltaT -set "$3" "$1/system/controlDict"
    fd -entry writeInterval -set "$4" "$1/system/controlDict"
    fd -entry ddtSchemes/default -set Euler "$1/system/fvSchemes"
    printf '%s\nPIMPLE { nOuterCorrectors 1; }\n' "$H" > "$1/system/fvSolution"
    for r in $REGIONS; do
        fd -entry ddtSchemes/default -set Euler "$1/system/$r/fvSchemes"
        fd -entry relaxationFactors -remove "$1/system/$r/fvSolution"
    done
}
c="$WORK/transientSolids"
newCase "$base" "$c"
transient "$c" 2000 50 40
cases+=("transientSolids chtMultiRegionFoam 2000 $kappaCtl")

c="$WORK/adaptiveSolids"
newCase "$base" "$c"
transient "$c" 40 1 20
for r in $REGIONS; do fd -entry mixture/equationOfState/rho -set 100 "$c/constant/$r/thermophysicalProperties"; done
fd -entry adjustTimeStep -add yes "$c/system/controlDict"
fd -entry maxCo -add 0.5 "$c/system/controlDict"
fd -entry maxDi -add 2 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
cases+=("adaptiveSolids chtMultiRegionFoam 40 $kappaCtl")

# Heat sources and temperature constraints in the regions.
heatSources() {
    cat > "$1/system/heater/fvOptions" <<EOF
$H
heat { type scalarSemiImplicitSource; selectionMode all; volumeMode absolute; injectionRateSuSp { h (400 -0.5); } }
EOF
    cat > "$1/constant/rightSolid/fvOptions" <<EOF
$H
lim { type limitTemperature; selectionMode all; min 300; max 395; }
fixT { type fixedTemperatureConstraint; selectionMode points; points ((0.81 0.26 0.05)); mode uniform;
       temperature constant 330; }
EOF
}
c="$WORK/heatSourceSolids"
newCase "$base" "$c"
heatSources "$c"
cases+=("heatSourceSolids chtMultiRegionSimpleFoam 30 $kappaCtl")
c="$WORK/heatSourceTransient"
newCase "$base" "$c"
transient "$c" 2000 50 40
heatSources "$c"
# Two outer correctors, the first relaxed (hFinal is not).
printf '%s\nPIMPLE { nOuterCorrectors 2; }\n' "$H" > "$c/system/fvSolution"
for r in $REGIONS; do fd -entry relaxationFactors -add "{ equations { h 0.8; } }" "$c/system/$r/fvSolution"; done
cases+=("heatSourceTransient chtMultiRegionFoam 2000 $kappaCtl")

# The jouleHeatingSolid tutorial, 20 iterations with converged linear
# solves (with the tutorial's relTol 0.1 the result depends on the
# preconditioner's ordering).
joule() {  # case
    rm -rf "$1" && cp -r "$TUT/heatTransfer/chtMultiRegionSimpleFoam/jouleHeatingSolid" "$1"
    rm -rf "$1/0" && cp -r "$1/0.orig" "$1/0"
    (cd "$1" && blockMesh -region solid > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
    fd -entry functions -remove "$1/system/controlDict"
    fd -entry endTime -set 20 "$1/system/controlDict"
    fd -entry writeInterval -set 20 "$1/system/controlDict"
    fd -entry writePrecision -set 12 "$1/system/controlDict"
    fd -entry purgeWrite -set 0 "$1/system/controlDict"
    for f in h jouleHeatingSource:V; do
        fd -entry "solvers/$f" -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" \
            "$1/system/solid/fvSolution"
    done
}
c="$WORK/jouleHeating"
joule "$c"
cases+=("jouleHeating chtMultiRegionSimpleFoam 20 $voltCtl")
c="$WORK/jouleHeatingSigmaT"
joule "$c"
fd -entry heating/jouleHeatingSourceCoeffs/sigma -add "table ((0 127599.8469) (1000 60000))" \
    "$c/system/solid/fvOptions"
cases+=("jouleHeatingSigmaT chtMultiRegionSimpleFoam 20 $voltCtl")
c="$WORK/jouleHeatingTransient"
joule "$c"
fd -entry application -set chtMultiRegionFoam "$c/system/controlDict"
fd -entry deltaT -set 20 "$c/system/controlDict"
fd -entry endTime -set 400 "$c/system/controlDict"
fd -entry ddtSchemes/default -set Euler "$c/system/solid/fvSchemes"
fd -entry relaxationFactors -remove "$c/system/solid/fvSolution"
fd -entry PIMPLE -add "{ nNonOrthogonalCorrectors 0; }" "$c/system/solid/fvSolution"
for f in hFinal jouleHeatingSource:VFinal; do
    fd -entry "solvers/$f" -add "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }" \
        "$c/system/solid/fvSolution"
done
printf '%s\nPIMPLE { nOuterCorrectors 1; }\n' "$H" > "$c/system/fvSolution"
cases+=("jouleHeatingTransient chtMultiRegionFoam 400 $voltCtl")

# --- run and compare -----------------------------------------------------------
fail=0
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
compareRegions() {  # vela-time-dir openfoam-time-dir
    local ok=0 r f
    for r in $(cd "$2" && ls -d -- */ | tr -d / | grep -v '^uniform$'); do
        f=T
        [ -f "$2/$r/jouleHeatingSource:V" ] && f="T jouleHeatingSource:V"
        echo "  $r:"
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$1/$r" "$2/$r" 1e-6 $f | sed 's/^/  /' || ok=1
    done
    return $ok
}
for entry in "${cases[@]}"; do
    read -r name ofSolver t ctlFile ctlKey ctlFactor <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $ofSolver > log.$ofSolver 2>&1) || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($ofSolver)" "$v/log.vela" || { echo "$name: vela did not run $ofSolver"; fail=1; }
    echo "== $name (vela as $ofSolver, t = $t)"
    compareRegions "$v/$t" "$c/$t" || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$ofSolver" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical ($(grep -c "^Time =" <<<"$a"))"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    scaleEntry "${v}_control/$ctlFile" "$ctlKey" "$ctlFactor"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if compareRegions "${v}_control/$t" "$c/$t" > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% conductivity change"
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
# output); one ULP in a conductivity gives different bytes.
d="$WORK/transientSolids_determinism"
for k in 1 2 ulp; do
    newCase "$WORK/transientSolids" "$d$k"
    rm -rf "$d$k"/[1-9]*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
scaleEntry "${d}ulp/constant/leftSolid/thermophysicalProperties" kappa ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (transientSolids, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/2000" "${d}2/2000" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/2000" "${d}ulp/2000" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all multi-region validation gates passed"
