#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2606's fused incompressible models and
# schemes (pitzDaily_fused): RASModel incompressibleKOmegaSST and
# incompressibleKEpsilon (libfusedTurbulenceModels), and fusedGauss /
# fusedLeastSquares gradient, divergence and Laplacian schemes
# (libfusedFiniteVolume). v2606 gives bit-identical fields to kOmegaSST,
# kEpsilon and Gauss for them; VelaCFD runs them as those.
# Case: a 2-D channel with a step-like wall layout (blockMesh, 30x12 cells,
# graded to the walls), simpleFoam, wall functions, 4 SIMPLE iterations with
# tight solver tolerances.
# Checked against stored OpenFOAM v2606 (2606.0~rc2) fields, relative 1e-9,
# and the fused run must give the same fields as the plain-name run.
# Must-fail control: incompressibleKOmegaSST with alphaK1 0.86.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2606_fused_models_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2606_fused_models_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2606_fused_models_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2606FusedModels"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

header() {  # <class> <object>
    printf '/*  | \\\\    /   O peration     | Version:  v2606                                 |  */\n'
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

field() {  # <dir> <name> <class> <dims> <internal> <inlet> <wall> <outlet>
    { header "$3" "$2"; cat <<X
dimensions      $4;
internalField   $5;
boundaryField
{
    inlet { $6 }
    outlet { $8 }
    walls { $7 }
    frontAndBack { type empty; }
}
X
    } > "$1/0/$2"
}

setup() {  # <dir> <model> <grad/div/laplacian prefix> [alphaK1]
    local d=$1 model=$2 G=$3 LS=leastSquares
    [ "$G" = fusedGauss ] && LS=fusedLeastSquares
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<X
application     simpleFoam;
libs            (fusedFiniteVolume fusedTurbulenceModels);
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         4;
deltaT          1;
writeControl    timeStep;
writeInterval   4;
writeFormat     ascii;
writePrecision  16;
timePrecision   6;
runTimeModifiable false;
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
scale 0.01;
vertices
(
    (0 0 0) (6 0 0) (6 1 0) (0 1 0)
    (0 0 0.1) (6 0 0.1) (6 1 0.1) (0 1 0.1)
);
blocks ( hex (0 1 2 3 4 5 6 7) (30 12 1) simpleGrading (1 ((0.5 0.5 3) (0.5 0.5 0.333333)) 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<X
ddtSchemes { default steadyState; }
gradSchemes { default $G linear; grad(k) $LS; }
divSchemes
{
    default         none;
    div(phi,U)      bounded $G linearUpwind grad(U);
    div(phi,k)      bounded $G limitedLinear 1;
    div(phi,epsilon) bounded $G limitedLinear 1;
    div(phi,omega)  bounded $G limitedLinear 1;
    div((nuEff*dev2(T(grad(U))))) $G linear;
}
laplacianSchemes { default $G linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "(U|k|epsilon|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; pRefCell 0; pRefValue 0; }
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
X
    } > "$d/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } > "$d/constant/transportProperties"
    local coeffs=""
    [ -n "$4" ] && coeffs="${model}Coeffs { alphaK1 $4; }"
    { header dictionary turbulenceProperties; cat <<X
simulationType RAS;
RAS { RASModel $model; turbulence on; printCoeffs on; $coeffs }
X
    } > "$d/constant/turbulenceProperties"
    field "$d" U volVectorField "[0 1 -1 0 0 0 0]" "uniform (10 0 0)" \
        "type fixedValue; value uniform (10 0 0);" "type noSlip;" "type zeroGradient;"
    field "$d" p volScalarField "[0 2 -2 0 0 0 0]" "uniform 0" \
        "type zeroGradient;" "type zeroGradient;" "type fixedValue; value uniform 0;"
    field "$d" k volScalarField "[0 2 -2 0 0 0 0]" "uniform 0.375" \
        "type fixedValue; value uniform 0.375;" "type kqRWallFunction; value uniform 0.375;" \
        "type inletOutlet; inletValue uniform 0.375; value uniform 0.375;"
    field "$d" epsilon volScalarField "[0 2 -3 0 0 0 0]" "uniform 14.855" \
        "type fixedValue; value uniform 14.855;" "type epsilonWallFunction; value uniform 14.855;" \
        "type inletOutlet; inletValue uniform 14.855; value uniform 14.855;"
    field "$d" omega volScalarField "[0 0 -1 0 0 0 0]" "uniform 440.15" \
        "type fixedValue; value uniform 440.15;" "type omegaWallFunction; value uniform 440.15;" \
        "type inletOutlet; inletValue uniform 440.15; value uniform 440.15;"
    field "$d" nut volScalarField "[0 2 -1 0 0 0 0]" "uniform 0" \
        "type calculated; value uniform 0;" "type nutkWallFunction; value uniform 0;" \
        "type calculated; value uniform 0;"
}

FIELDS="U p k nut epsilon omega"

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    for m in incompressibleKOmegaSST incompressibleKEpsilon; do
        setup "$WORK/of_$m" "$m" fusedGauss
        (cd "$WORK/of_$m" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1)
        mkdir -p "$REF/$m"
        for f in $FIELDS; do [ -f "$WORK/of_$m/4/$f" ] && gzip -9nc "$WORK/of_$m/4/$f" > "$REF/$m/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

run() {  # <dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare_ref() {  # <dir> <model>
    local tmp n=0
    tmp="$1/ref4"; rm -rf "${tmp:?}"; mkdir -p "$tmp"
    for f in "$REF/$2"/*.gz; do [ -f "$f" ] || continue; gunzip -c "$f" > "$tmp/$(basename "$f" .gz)"; n=$((n + 1)); done
    [ "$n" -gt 0 ] || { echo "no stored reference for $2"; return 1; }
    python3 "$COMPARE" "$1/4" "$tmp" 1e-9 $(ls "$tmp")
}

echo "== reference: $REF, work dir: $WORK"
status=0
for m in incompressibleKOmegaSST incompressibleKEpsilon; do
    plain=${m#incompressible}; plain=$(echo "$plain" | sed 's/^KOmegaSST/kOmegaSST/; s/^KEpsilon/kEpsilon/')
    echo "-- $m with fusedGauss schemes (4 SIMPLE iterations)"
    setup "$WORK/fused_$m" "$m" fusedGauss
    run "$WORK/fused_$m"
    if compare_ref "$WORK/fused_$m" "$m"; then echo "   PASS"; else echo "   FAIL"; status=1; fi
    echo "-- $plain with Gauss schemes: must give the same fields"
    setup "$WORK/plain_$m" "$plain" Gauss
    run "$WORK/plain_$m"
    if python3 "$COMPARE" "$WORK/plain_$m/4" "$WORK/fused_$m/4" 0 $(cd "$REF/$m" && ls | sed 's/\.gz$//'); then echo "   PASS"; else echo "   FAIL"; status=1; fi
done
echo "-- control: incompressibleKOmegaSST with alphaK1 0.86 (must FAIL)"
setup "$WORK/control" incompressibleKOmegaSST fusedGauss 0.86
run "$WORK/control"
if compare_ref "$WORK/control" incompressibleKOmegaSST > "$WORK/control.log" 2>&1; then
    echo "   control: PASSED, but it must fail"; status=1
else
    echo "   control: FAILED as it must"
fi
[ $status = 0 ] && echo "== OpenFOAM v2606 fused models validation: PASS" || echo "== OpenFOAM v2606 fused models validation: FAIL"
exit $status
