#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of solidFoam (OpenFOAM v2412's single-region solid energy
# solver) and of the betavSolid field of the solid regions. OpenFOAM v1912
# has no solidFoam, but its chtMultiRegion solvers solve the same energy
# equation in a solid region,
#   ddt(betav*rho, h) - laplacian(betav*alpha, h) = fvOptions(rho, h),
# so each case is written as a one-solid-region chtMultiRegion case (run by
# OpenFOAM, and by VelaCFD as a check of its multi-region solid path) and as
# a solidFoam case (the case root is the solid; run by VelaCFD):
#   - transient: chtMultiRegionFoam vs solidFoam with PIMPLE, 2 outer
#     correctors, a fixed time step;
#   - steady: chtMultiRegionSimpleFoam vs solidFoam with SIMPLE,
#     1 non-orthogonal corrector, h relaxed by 0.7, 20 iterations.
# The mesh is a sheared block (non-orthogonal), with fixed temperatures on two
# sides, a semi-implicit heat source and a non-uniform betavSolid.
# Must-fail controls: solidFoam without betavSolid (transient) and without the
# non-orthogonal corrector (steady).
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: solid_foam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v chtMultiRegionFoam >/dev/null || { echo "OpenFOAM is not sourced (chtMultiRegionFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
echo "== OpenFOAM: $(command -v chtMultiRegionFoam), work dir: $WORK"

header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

# solid <dir> <mode>: the solid's mesh, fields and models in <dir> (a
# region's or the case root's layout below <dir>/{0,constant,system}).
solidFiles() {  # constantDir systemDir zeroDir mode(transient|steady)
    local cdir=$1 sdir=$2 zdir=$3 mode=$4
    mkdir -p "$cdir" "$sdir" "$zdir"
    cat > "$cdir/thermophysicalProperties" <<EOF
$(header dictionary thermophysicalProperties)
thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIso;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie { molWeight 50; }
    transport { kappa 40; }
    thermodynamics { Hf 0; Cp 500; }
    equationOfState { rho 7800; }
}
EOF
    cat > "$cdir/fvOptions" <<EOF
$(header dictionary fvOptions)
heater
{
    type            scalarSemiImplicitSource;
    selectionMode   all;
    volumeMode      specific;
    injectionRateSuSp { h (2e8 -1e3); }
}
EOF
    local ddt=Euler
    [ "$mode" = steady ] && ddt=steadyState
    cat > "$sdir/fvSchemes" <<EOF
$(header dictionary fvSchemes)
ddtSchemes { default $ddt; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    local relax='"h.*" 1;'
    [ "$mode" = steady ] && relax='h 0.7;'
    cat > "$sdir/fvSolution" <<EOF
$(header dictionary fvSolution)
solvers
{
    "h|hFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
SIMPLE { nNonOrthogonalCorrectors 1; }
relaxationFactors { equations { $relax } }
EOF
    for f in T p; do
        local v=300 hot='type fixedValue; value uniform 500;' cold='type fixedValue; value uniform 300;'
        [ $f = p ] && { v=1e5; hot='type calculated; value uniform 1e5;'; cold=$hot; }
        cat > "$zdir/$f" <<EOF
$(header volScalarField $f)
dimensions [$([ $f = T ] && echo '0 0 0 1 0 0 0' || echo '1 -1 -2 0 0 0 0')];
internalField uniform $v;
boundaryField
{
    hot { $hot }
    cold { $cold }
    walls { $([ $f = T ] && echo 'type zeroGradient;' || echo 'type calculated; value uniform 1e5;') }
    frontAndBack { type empty; }
}
EOF
    done
    python3 - "$zdir/betavSolid" <<'EOF'
import math, sys
n = 30 * 15
vals = "\n".join(f"{0.55 + 0.4 * math.sin(0.37 * i):.6f}" for i in range(n))
with open(sys.argv[1], "w") as f:
    f.write(f"""FoamFile {{ version 2.0; format ascii; class volScalarField; object betavSolid; }}
dimensions [0 0 0 0 0 0 0];
internalField nonuniform List<scalar> {n}
(
{vals}
);
boundaryField
{{
    hot {{ type zeroGradient; }}
    cold {{ type zeroGradient; }}
    walls {{ type zeroGradient; }}
    frontAndBack {{ type empty; }}
}}
""")
EOF
}

controlDict() {  # file app endTime deltaT writeInterval
    cat > "$1" <<EOF
$(header dictionary controlDict)
application     $2;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         $3;
deltaT          $4;
writeControl    timeStep;
writeInterval   $5;
writeFormat     ascii;
writePrecision  17;
timeFormat      general;
timePrecision   6;
adjustTimeStep  no;
EOF
}

makeCases() {  # name mode chtApp endTime deltaT writeInterval
    local name=$1 mode=$2 app=$3 c="$WORK/$1"
    rm -rf "${WORK:?}/$name" "$WORK/${name}_vela" "$WORK/${name}_vela_control" "$WORK/${name}_cht_vela"
    # The mesh: a sheared 30 x 15 block, 2-D.
    mkdir -p "$c/system" "$c/constant"
    controlDict "$c/system/controlDict" "$app" "$4" "$5" "$6"
    cat > "$c/system/blockMeshDict" <<EOF
$(header dictionary blockMeshDict)
convertToMeters 0.01;
vertices ((0 0 0) (6 0 0) (8 3 0) (2 3 0) (0 0 1) (6 0 1) (8 3 1) (2 3 1));
blocks (hex (0 1 2 3 4 5 6 7) (30 15 1) simpleGrading (1 1 1));
boundary
(
    hot { type wall; faces ((0 4 7 3)); }
    cold { type wall; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
    # solidFoam layout (VelaCFD).
    local v="${c}_vela"
    mkdir -p "$v/constant" "$v/system"
    cp -r "$c/constant/polyMesh" "$v/constant/"
    solidFiles "$v/constant" "$v/system" "$v/0" "$mode"
    controlDict "$v/system/controlDict" solidFoam "$4" "$5" "$6"
    [ "$mode" = steady ] && sed -i '/^PIMPLE/d' "$v/system/fvSolution"
    [ "$mode" = transient ] && sed -i '/^SIMPLE/d' "$v/system/fvSolution"
    cp -r "$v" "${v}_control"
    # One-solid-region chtMultiRegion layout (OpenFOAM v1912).
    mkdir -p "$c/constant/solid"
    mv "$c/constant/polyMesh" "$c/constant/solid/"
    solidFiles "$c/constant/solid" "$c/system/solid" "$c/0/solid" "$mode"
    if [ "$mode" = steady ]; then
        sed -i 's/^PIMPLE.*/PIMPLE { nNonOrthogonalCorrectors 1; }/' "$c/system/solid/fvSolution"
    fi
    cat > "$c/constant/regionProperties" <<EOF
$(header dictionary regionProperties)
regions (fluid () solid (solid));
EOF
    cat > "$c/system/fvSolution" <<EOF
$(header dictionary fvSolution)
PIMPLE { nOuterCorrectors 2; }
EOF
    cat > "$c/constant/g" <<EOF
$(header uniformDimensionedVectorField g)
dimensions [0 1 -2 0 0 0 0];
value (0 -9.81 0);
EOF
    cp "$c/system/solid/fvSchemes" "$c/system/fvSchemes"
    cp -r "$c" "${c}_cht_vela"
}

makeCases transient transient chtMultiRegionFoam 0.5 0.01 50
rm "$WORK/transient_vela_control/0/betavSolid"
makeCases steady steady chtMultiRegionSimpleFoam 20 1 20
sed -i 's/^SIMPLE.*/SIMPLE { nNonOrthogonalCorrectors 0; }/' "$WORK/steady_vela_control/system/fvSolution"

fail=0
run() {  # name app end tolerance
    local name=$1 app=$2 end=$3 tol=$4
    local c="$WORK/$name"
    echo "== $name"
    (cd "$c" && $app > log.$app 2>&1) || { echo "  $name: $app failed"; tail "$c/log.$app"; fail=1; return; }
    for v in "${c}_vela" "${c}_vela_control" "${c}_cht_vela"; do
        "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 ||
            { echo "  $name: vela failed ($v)"; tail "$v/log.vela"; fail=1; return; }
    done
    echo "  solidFoam:"
    python3 "$COMPARE" "${c}_vela/$end" "$c/$end/solid" "$tol" T || fail=1
    echo "  $app (VelaCFD):"
    python3 "$COMPARE" "${c}_cht_vela/$end/solid" "$c/$end/solid" "$tol" T || fail=1
    if python3 "$COMPARE" "${c}_vela_control/$end" "$c/$end/solid" "$tol" T > "${c}_vela_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}
run transient chtMultiRegionFoam 0.5 1e-11
run steady chtMultiRegionSimpleFoam 20 1e-11

if [ "$fail" -ne 0 ]; then
    echo "solidFoam gates FAILED"
    exit 1
fi
echo "solidFoam gates passed"
