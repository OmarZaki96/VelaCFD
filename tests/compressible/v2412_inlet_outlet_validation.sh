#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the start value of inletOutlet in OpenFOAM v2412 cases.
# Without a "value" entry, v2412's inletOutlet (and outletInlet) starts from
# the cell values (extrapolateInternal) while v1912's starts from inletValue
# (outletValue). The start value counts wherever a field's boundary is used
# before the first update with a flux: here a rhoSimpleFoam channel whose
# outlet temperature is inletOutlet with inletValue 400 K and no value,
# with 300 K inside. The first flux, linearInterpolate(rho U) & Sf, takes
# the outlet density from the outlet temperature, so the start value moves
# the whole solution. OpenFOAM v1912, which CI installs, has no v2412, so
# the results are compared with what OpenFOAM v2412 computed for the same
# case, stored in tests/compressible/data/v2412InletOutlet (17 digits).
#
# 5 SIMPLE iterations; U, p and T (T relative to its largest change from
# 300 K) must agree within 1e-8.
# Checks: the same case with a v1912 banner must FAIL against the reference,
# and with an outlet "value 300" (the cell value, so both releases start
# alike) the v1912 banner must match the v2412 reference again.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/compressible/v2412_inlet_outlet_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_inlet_outlet_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_inlet_outlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412InletOutlet"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
END=5
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {  # <release>
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  $1                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOF
}
header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}
field() {  # <class> <name> <dimensions> <internal> <inlet> <wall> <outlet>
    { header "$1" "$2"
      cat <<EOF
dimensions $3;
internalField uniform $4;
boundaryField
{
    inlet { $5 }
    walls { $6 }
    outlet { $7 }
    frontAndBack { type empty; }
}
EOF
    }
}

makeCase() {  # <dir> <release> <outlet T entries>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (0.2 0 0) (0.2 0.02 0) (0 0.02 0)
    (0 0 0.01) (0.2 0 0.01) (0.2 0.02 0.01) (0 0.02 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (30 12 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { banner "$2"
      header dictionary controlDict
      cat <<EOF
application rhoSimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,h) bounded Gauss upwind;
    div(phi,K) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|h)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; h 0.7; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary thermophysicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/thermophysicalProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } \
        > "$c/constant/turbulenceProperties"
    field volVectorField U '[0 1 -1 0 0 0 0]' '(1 0 0)' 'type fixedValue; value uniform (1 0 0);' \
        'type noSlip;' 'type zeroGradient;' > "$c/0/U"
    field volScalarField p '[1 -1 -2 0 0 0 0]' 1e5 'type zeroGradient;' 'type zeroGradient;' \
        'type fixedValue; value uniform 1e5;' > "$c/0/p"
    field volScalarField T '[0 0 0 1 0 0 0]' 300 'type fixedValue; value uniform 300;' \
        'type zeroGradient;' "type inletOutlet; inletValue uniform 400; $3" > "$c/0/T"
}

c="$WORK/v2412"
makeCase "$c" v2412 ""
if [ -n "$MAKE_REFERENCE" ]; then
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && rhoSimpleFoam > log.rhoSimpleFoam 2>&1)
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    cp "$c/$END/U" "$c/$END/p" "$c/$END/T" "$REF/"
    echo "reference written to $REF"
    exit 0
fi

run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1/log.vela"; exit 1; }
}

fail=0
run "$c"
echo "== v2412 banner, outlet T without value: fields at $END against OpenFOAM v2412"
$FIELDS "$c/$END" "$REF" $TOL U p T@300 || fail=1

echo "== controls"
o="$WORK/v1912"
makeCase "$o" v1912 ""
run "$o"
if $FIELDS "$o/$END" "$REF" $TOL U p T@300 > /dev/null; then
    echo "  v1912 banner (outlet starts at inletValue): matches the v2412 reference  FAILED"; fail=1
else
    echo "  v1912 banner (outlet starts at inletValue): differs, as it should"
fi
v="$WORK/v1912value"
makeCase "$v" v1912 "value uniform 300;"
run "$v"
$FIELDS "$v/$END" "$REF" $TOL U p T@300 > /dev/null ||
    { echo "  v1912 banner with outlet value 300: misses the v2412 reference  FAILED"; fail=1; }

[ $fail -eq 0 ] && echo "v2412 inletOutlet start value: matches OpenFOAM v2412" ||
    { echo "v2412 inletOutlet start value: FAILED"; exit 1; }
