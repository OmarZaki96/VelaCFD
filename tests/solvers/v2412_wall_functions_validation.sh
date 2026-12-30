#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM release switch for ESI cases: a case whose
# controlDict banner names v2412 runs with v2412's forms (io::v2412Dialect()),
# any other with v1912's. The case is a 2-D channel with a very fine first
# cell at the lower wall, kEpsilon and nutUBlendedWallFunction, whose
# log-law term v2412 bounds (log(max(E y+, 1 + 1e-4))) and v1912 does not;
# the bound acts on most wall faces here. OpenFOAM v1912, which CI installs,
# has no v2412, so the results are compared with what OpenFOAM v2412
# computed for the same case, stored in tests/solvers/data/v2412WallFunctions
# (17 digits).
#
# 5 SIMPLE iterations; the lower-wall nut must agree within 1e-8 of its
# largest reference value, and U, p, k, epsilon and nut within 1e-10 (they
# agree to about 4e-14 with the stored v2412 reference; the 1.4e-7 in nut
# near the inlet top is only against OpenFOAM v1912).
# Checks: the log names the v2412 forms; the same case with a v1912 banner,
# and with VELA_OPENFOAM_DIALECT=v1912, must give a lower-wall nut that
# FAILS against the reference (it is 99% off) and agree with each other.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_wall_functions_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_wall_functions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_wall_functions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412WallFunctions"
FIELDS="$HERE/compare_fields.py"
TOL=1e-10
WALLTOL=1e-8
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
    lowerWall { $6 }
    outlet { $7 }
    top { type symmetryPlane; }
    frontAndBack { type empty; }
}
EOF
    }
}

makeCase() {  # <dir> <release>
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (0.5 0 0) (0.5 0.05 0) (0 0.05 0)
    (0 0 0.01) (0.5 0 0.01) (0.5 0.05 0.01) (0 0.05 0.01)
);
blocks ( hex (0 1 2 3 4 5 6 7) (20 30 1) simpleGrading (1 2000 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    lowerWall { type wall; faces ((0 1 5 4)); }
    top { type symmetryPlane; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { banner "$2"
      header dictionary controlDict
      cat <<EOF
application simpleFoam;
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
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }
relaxationFactors { equations { U 0.9; ".*" 0.8; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-05;'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo 'simulationType RAS; RAS { RASModel kEpsilon; turbulence on; printCoeffs on; }'
    } > "$c/constant/turbulenceProperties"
    field volVectorField U '[0 1 -1 0 0 0 0]' '(1 0 0)' 'type fixedValue; value uniform (1 0 0);' \
        'type noSlip;' 'type zeroGradient;' > "$c/0/U"
    field volScalarField p '[0 2 -2 0 0 0 0]' 0 'type zeroGradient;' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' > "$c/0/p"
    field volScalarField k '[0 2 -2 0 0 0 0]' 0.00375 'type fixedValue; value uniform 0.00375;' \
        'type kqRWallFunction; value uniform 0.00375;' 'type zeroGradient;' > "$c/0/k"
    field volScalarField epsilon '[0 2 -3 0 0 0 0]' 0.014855 'type fixedValue; value uniform 0.014855;' \
        'type epsilonWallFunction; value uniform 0.014855;' 'type zeroGradient;' > "$c/0/epsilon"
    field volScalarField nut '[0 2 -1 0 0 0 0]' 0 'type calculated; value uniform 0;' \
        'type nutUBlendedWallFunction; value uniform 0;' 'type calculated; value uniform 0;' > "$c/0/nut"
}

c="$WORK/v2412"
makeCase "$c" v2412
if [ -n "$MAKE_REFERENCE" ]; then
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1)
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    cp "$c/$END/U" "$c/$END/p" "$c/$END/k" "$c/$END/epsilon" "$c/$END/nut" "$REF/"
    echo "reference written to $REF"
    exit 0
fi

run() {  # <case dir> [env assignments]
    local d=$1
    shift
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && env "$@" "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $d"; tail -5 "$d/log.vela"; exit 1; }
}
cmpwall() {  # <a> <b>: largest lower-wall nut difference relative to b's largest
    python3 - "$1" "$2" <<'PY'
import re, sys
def wall(p):
    s = open(p).read()
    s = s[s.index("lowerWall", s.index("boundaryField")):]
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", s)
    return [float(x) for x in m.group(2).split()]
a, b = wall(sys.argv[1]), wall(sys.argv[2])
ref = max(abs(x) for x in b) or 1
print(f"{max(abs(x - y) for x, y in zip(a, b)) / ref:.3e}")
PY
}

fail=0
run "$c"
echo "== v2412 banner: fields at $END against OpenFOAM v2412"
grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
    { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
$FIELDS "$c/$END" "$REF" $TOL U p k epsilon nut || fail=1
d=$(cmpwall "$c/$END/nut" "$REF/nut")
echo "  lowerWall nut: rel $d"
python3 -c "import sys; sys.exit(0 if $d <= $WALLTOL else 1)" || { echo "  FAILED"; fail=1; }

echo "== controls: v1912 forms (must fail)"
o="$WORK/v1912"
makeCase "$o" v1912
run "$o"
if grep -q "forms" "$o/log.vela"; then echo "  a v1912 banner printed a forms line  FAILED"; fail=1; fi
d=$(cmpwall "$o/$END/nut" "$REF/nut")
if python3 -c "import sys; sys.exit(0 if $d <= $WALLTOL else 1)"; then
    echo "  v1912 banner: lowerWall nut matches the v2412 reference  FAILED"; fail=1
else
    echo "  v1912 banner: lowerWall nut rel $d, fails as it should"
fi
f="$WORK/forced"
makeCase "$f" v2412
run "$f" VELA_OPENFOAM_DIALECT=v1912
grep -q "^OpenFOAM v1912 forms (VELA_OPENFOAM_DIALECT)" "$f/log.vela" ||
    { echo "  log does not name the forced v1912 forms  FAILED"; fail=1; }
$FIELDS "$f/$END" "$o/$END" 1e-14 U p k epsilon nut > /dev/null ||
    { echo "  VELA_OPENFOAM_DIALECT=v1912 differs from a v1912 banner  FAILED"; fail=1; }

[ $fail -eq 0 ] && echo "v2412 wall functions: matches OpenFOAM v2412" || { echo "v2412 wall functions: FAILED"; exit 1; }
