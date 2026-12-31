#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the text layout of written lists against OpenFOAM v1912
# (run live).
#   fields  icoFoam, one step on a 3x1x1 box: U (internal and patches) are
#           short vector lists, which OpenFOAM writes on one line
#           ("nonuniform List<vector> 3((a b c) ...)"); p and phi alike.
#           The lines holding the lists are compared, numbers masked.
#   cloud   icoUncoupledKinematicParcelFoam, one step, three parcels from two
#           manual injectors: short cloud fields on one line ("3(0 1 2)",
#           "3((u v w) ...)"), "N{v}" for equal values, then one blank line
#           before the closing divider; positions/coordinates directly
#           after the header's blank line. Whole file bodies are compared.
# Must-fail control: the second injector's U0 changed in the Vela run only.
#
# Usage: tests/io/v1912_list_layout_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v1912_list_layout_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: v1912_list_layout_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v icoFoam > /dev/null || { echo "OpenFOAM v1912 not found (source its bashrc)"; exit 1; }

header() {  # class object [location]
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "$1"
    [ -n "${3:-}" ] && printf '    location    "%s";\n' "$3"
    printf '    object      %s;\n}\n' "$2"
}

blockMeshDict() {  # dir nx ny Lx Ly
    { header dictionary blockMeshDict system
      cat <<EOF
convertToMeters 1;
vertices ( (0 0 0) ($4 0 0) ($4 $5 0) (0 $5 0) (0 0 0.004) ($4 0 0.004) ($4 $5 0.004) (0 $5 0.004) );
blocks ( hex (0 1 2 3 4 5 6 7) ($2 $3 1) simpleGrading (1 1 1) );
boundary
(
    lid { type wall; faces ( (3 7 6 2) ); }
    walls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) ); }
    frontAndBack { type wall; faces ( (0 3 2 1) (4 5 6 7) ); }
);
EOF
    } > "$1/system/blockMeshDict"
}

controlDict() {  # dir app deltaT
    { header dictionary controlDict system
      printf 'application %s;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime %s;\n' "$2" "$3"
      printf 'deltaT %s;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 8;\n' "$3"
      printf 'writeCompression off;\ntimeFormat general;\n'
    } > "$1/system/controlDict"
}

schemes() {  # dir
    { header dictionary fvSchemes system
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$1/system/fvSchemes"
    { header dictionary fvSolution system
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$1/system/fvSolution"
}

volField() {  # file class dims internal lid walls frontAndBack
    { header "$2" "$(basename "$1")" 0
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    lid { %s }\n    walls { %s }\n    frontAndBack { %s }\n}\n' "$5" "$6" "$7"
    } > "$1"
}

fieldsCase() {  # dir
    mkdir -p "$1/system" "$1/constant" "$1/0"
    blockMeshDict "$1" 3 1 0.03 0.01
    controlDict "$1" icoFoam 0.001
    schemes "$1"
    { header dictionary transportProperties constant; printf 'nu [0 2 -1 0 0 0 0] 0.001;\n'; } \
        > "$1/constant/transportProperties"
    volField "$1/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        'type fixedValue; value uniform (1 0 0);' 'type noSlip;' 'type empty;'
    volField "$1/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' \
        'type zeroGradient;' 'type zeroGradient;' 'type empty;'
    sed -i 's/frontAndBack { type wall;/frontAndBack { type empty;/' "$1/system/blockMeshDict"
}

cloudCase() {  # dir U0-of-the-second-injector
    mkdir -p "$1/system" "$1/constant" "$1/0"
    blockMeshDict "$1" 4 4 0.04 0.04
    controlDict "$1" icoUncoupledKinematicParcelFoam 5e-5
    schemes "$1"
    { header dictionary transportProperties constant; printf 'rhoInf 1.2;\ntransportModel Newtonian;\nnu 1e-5;\n'; } \
        > "$1/constant/transportProperties"
    { header dictionary turbulenceProperties constant; printf 'simulationType laminar;\n'; } \
        > "$1/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g constant; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$1/constant/g"
    { header vectorField positionsA constant; printf '(\n(0.012 0.021 0.002)\n(0.027 0.031 0.002)\n)\n'; } \
        > "$1/constant/positionsA"
    { header vectorField positionsB constant; printf '(\n(0.031 0.012 0.002)\n)\n'; } \
        > "$1/constant/positionsB"
    injector() {  # name file U0
        cat <<EOF
        $1
        {
            type manualInjection; massTotal 0; parcelBasisType fixed; nParticle 1; SOI 0;
            positionsFile "$2"; U0 $3;
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.002; } }
        }
EOF
    }
    { header dictionary kinematicCloudProperties constant
      cat <<'EOF'
solution
{
    active true; coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 964; youngsModulus 6e8; poissonsRatio 0.35; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
EOF
      injector inA positionsA '(0.1 0 0)'
      injector inB positionsB "$2"
      cat <<'EOF'
    }
    dispersionModel none;
    patchInteractionModel none;
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel none;
}
cloudFunctions {}
EOF
    } > "$1/constant/kinematicCloudProperties"
    volField "$1/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        'type noSlip;' 'type noSlip;' 'type noSlip;'
}

# The list layout of every file in $2 must be the same in $1: with
# LISTS_ONLY=1 the lines holding a "List<" with numbers masked (field files:
# Vela writes its own banner and blank lines around the entries), otherwise
# everything after the header's "// * * *" divider line.
body() {  # file
    if [ "${LISTS_ONLY:-}" = 1 ]; then
        sed '1,/^\/\/ \* \*/d' "$1" | grep -A1 'List<' | grep -v '^--$' |
            sed -E 's/[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?/#/g'
    else
        sed '1,/^\/\/ \* \*/d' "$1"
    fi
}

sameText() {  # vela-dir openfoam-dir label
    local ok=0 f n=0
    for f in "$2"/*; do
        [ -f "$f" ] || continue
        n=$((n + 1))
        if [ ! -f "$1/$(basename "$f")" ]; then
            echo "  $3: $(basename "$f") not written by Vela"; ok=1; continue
        fi
        if ! diff <(body "$1/$(basename "$f")") <(body "$f") > "$WORK/diff.txt"; then
            echo "  $3: $(basename "$f") differs:"; head -n 6 "$WORK/diff.txt" | sed 's/^/    /'; ok=1
        fi
    done
    [ "$n" -gt 0 ] || { echo "  $3: OpenFOAM wrote no files"; return 1; }
    return $ok
}

fail=0

rm -rf "$WORK/fieldsOF" "$WORK/fieldsVE"
fieldsCase "$WORK/fieldsOF"; cp -r "$WORK/fieldsOF" "$WORK/fieldsVE"
(cd "$WORK/fieldsOF" && blockMesh > log.blockMesh 2>&1 && icoFoam > log.icoFoam 2>&1) ||
    { tail -n 20 "$WORK"/fieldsOF/log.*; exit 1; }
(cd "$WORK/fieldsVE" && blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
    { tail -n 20 "$WORK"/fieldsVE/log.*; exit 1; }
if LISTS_ONLY=1 sameText "$WORK/fieldsVE/0.001" "$WORK/fieldsOF/0.001" fields; then
    echo "PASS short field lists (U, p, phi) laid out as v1912"
else
    echo "FAIL short field lists (U, p, phi) laid out as v1912"; fail=1
fi

rm -rf "$WORK/cloudOF" "$WORK/cloudVE" "$WORK/cloudCtl"
cloudCase "$WORK/cloudOF" '(0 0.1 0)'; cp -r "$WORK/cloudOF" "$WORK/cloudVE"
cloudCase "$WORK/cloudCtl" '(0 0.2 0)'
(cd "$WORK/cloudOF" && blockMesh > log.blockMesh 2>&1 && icoUncoupledKinematicParcelFoam > log.of 2>&1) ||
    { tail -n 20 "$WORK"/cloudOF/log.*; exit 1; }
for c in cloudVE cloudCtl; do
    (cd "$WORK/$c" && blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
        { tail -n 20 "$WORK/$c"/log.*; exit 1; }
done
L=5e-05/lagrangian/kinematicCloud
if sameText "$WORK/cloudVE/$L" "$WORK/cloudOF/$L" cloud; then
    echo "PASS cloud files of three parcels laid out as v1912"
else
    echo "FAIL cloud files of three parcels laid out as v1912"; fail=1
fi
if sameText "$WORK/cloudCtl/$L" "$WORK/cloudOF/$L" control > /dev/null; then
    echo "must-fail control PASSED: the text comparison cannot see the parcel velocity"; fail=1
else
    echo "PASS must-fail control (second injector U0 0.1 -> 0.2)"
fi

[ "$fail" = 0 ] && echo "== v1912 list layout validation: PASS" ||
    { echo "== v1912 list layout validation: FAIL"; exit 1; }
