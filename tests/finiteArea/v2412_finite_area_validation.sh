#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 forms of the finite-area solvers:
# surfactantFoam on a v2412 case, whose finite-area files live under
# finite-area/ (system/finite-area/{faSchemes,faSolution,faMeshDefinition},
# constant/finite-area/faMesh, <time>/finite-area/<area field>), on a curved
# area mesh, where v2412's point area normals ("face dual method") differ
# from v1912's and change the edge normals, edge length vectors and the
# non-orthogonal correction. OpenFOAM v1912, which CI installs, has neither,
# so the results are compared with what OpenFOAM v2412 computed for the same
# case, stored in tests/finiteArea/data/v2412FiniteArea (17 digits).
#
# The case: a 3 x 1 x 0.1 box (30 x 10 x 1 cells) made with blockMesh, its
# points then moved in z by 0.3 sin(pi x / 3) cos(pi (y - 0.5)) (the same for
# every point of a column, so the cells stay valid), which bends the top
# patch, the area mesh, in both directions. Cs comes in at the inlet edges and
# is carried by a uniform surface velocity (1, 0, 0) and diffused (Ds 0.01);
# 10 steps of 0.05. Cs and the surfaceCourantNumber field (finite-area), Cvf
# and U must agree within 1e-10 of their largest reference value (they agree
# to ~1e-15), and the function object's surfaceCourantNumber.dat must be the
# same file.
# Must-fail control: the same case with VELA_OPENFOAM_DIALECT=v1912 (v1912
# point normals) must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/finiteArea/v2412_finite_area_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_finite_area_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_finite_area_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412FiniteArea"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FA2412_TOL:-1e-10}
END=0.5
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

# The v2412 banner: Vela picks the v2412 forms from it.
header() {
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
\\*---------------------------------------------------------------------------*/
EOF
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0/finite-area" "$c/constant" "$c/system/finite-area"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (3 0 0) (3 1 0) (0 1 0)
    (0 0 0.1) (3 0 0.1) (3 1 0.1) (0 1 0.1)
);
blocks ( hex (0 1 2 3 4 5 6 7) (30 10 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    sides { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    bottom { type patch; faces ((0 3 2 1)); }
    top { type patch; faces ((4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application surfactantFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.05;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
functions
{
    courant
    {
        type surfaceCourantNumber; libs (regionFaModels); area region0;
        result surfaceCourantNumberField; phis phis; writePrecision 8;
        executeControl timeStep; executeInterval 1; writeControl writeTime;
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default none; }
gradSchemes { default none; }
divSchemes { default none; }
laplacianSchemes { default none; }
interpolationSchemes { default none; }
snGradSchemes { default none; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; echo; } > "$c/system/fvSolution"
    { header dictionary faMeshDefinition
      cat <<'EOF'
polyMeshPatches ( top );
boundary
{
    inlet { type patch; neighbourPolyPatch inlet; }
    outlet { type patch; neighbourPolyPatch outlet; }
    sides { type patch; neighbourPolyPatch sides; }
}
EOF
    } > "$c/system/finite-area/faMeshDefinition"
    { header dictionary faSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phis,Cs) Gauss linear; }
laplacianSchemes { default none; laplacian(Ds,Cs) Gauss linear corrected; }
interpolationSchemes { default linear; }
lnGradSchemes { default corrected; }
fluxRequired { Cs; }
EOF
    } > "$c/system/finite-area/faSchemes"
    { header dictionary faSolution
      cat <<'EOF'
solvers { Cs { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; } }
EOF
    } > "$c/system/finite-area/faSolution"
    { header dictionary transportProperties; echo "Ds Ds [0 2 -1 0 0 0 0] 0.01;"; } > "$c/constant/transportProperties"
    { header areaScalarField Cs
      cat <<'EOF'
dimensions [1 -2 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type fixedValue; value uniform 1; }
    outlet { type zeroGradient; }
    sides { type zeroGradient; }
}
EOF
    } > "$c/0/finite-area/Cs"
    { header areaVectorField Us
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    sides { type slip; }
}
EOF
    } > "$c/0/finite-area/Us"
}

# Bends the mesh: every point moves in z by 0.3 sin(pi x/3) cos(pi (y-0.5)).
bend() {
    python3 - "$1/constant/polyMesh/points" <<'EOF'
import math, re, sys
p = sys.argv[1]
text = open(p).read()
pat = re.compile(r"\(([-+0-9.eE]+) ([-+0-9.eE]+) ([-+0-9.eE]+)\)")
def move(m):
    x, y, z = (float(v) for v in m.groups())
    z += 0.3 * math.sin(math.pi * x / 3) * math.cos(math.pi * (y - 0.5))
    return "(%.17g %.17g %.17g)" % (x, y, z)
head, sep, body = text.partition("\n(\n")
open(p, "w").write(head + sep + pat.sub(move, body))
EOF
}

AREA_FIELDS="Cs surfaceCourantNumberField"
DAT=postProcessing/courant/0/surfaceCourantNumber.dat
VOL_FIELDS="Cvf U"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of"
    (cd "$of" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed (see $of)"; exit 1; }
    bend "$of"
    (cd "$of" && makeFaMesh > log.makeFaMesh 2>&1 && surfactantFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/finite-area"
    for f in $VOL_FIELDS; do cp "$of/$END/$f" "$REF/"; done
    for f in $AREA_FIELDS; do cp "$of/$END/finite-area/$f" "$REF/finite-area/"; done
    cp "$of/$DAT" "$REF/"
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed in $c"; return 1; }
    bend "$c"
    (cd "$c" && "$BUILD/vela" makeFaMesh > log.makeFaMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
compareCase() {  # label case-dir
    local label=$1 d=$2 ok=0
    echo "-- $label"
    [ -f "$d/$END/finite-area/Cs" ] || { echo "$label: no $END/finite-area/Cs (the v2412 layout)"; return 1; }
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END" "$REF" "$TOL" $VOL_FIELDS || ok=1
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$d/$END/finite-area" "$REF/finite-area" "$TOL" $AREA_FIELDS || ok=1
    if cmp -s "$d/$DAT" "$REF/surfaceCourantNumber.dat"; then
        echo "  surfaceCourantNumber.dat: same file"
    else
        echo "  surfaceCourantNumber.dat: differs"; diff "$d/$DAT" "$REF/surfaceCourantNumber.dat" | head -5; ok=1
    fi
    [ $ok = 0 ] && echo "$label: PASS" || { echo "$label: FAIL"; return 1; }
}
fail=0
makeCase "$WORK/bent"
runCase "$WORK/bent" -strict || fail=1
grep -q "OpenFOAM v2412 forms" "$WORK/bent/log.run" || { echo "the log does not name the v2412 forms"; fail=1; }
[ $fail = 0 ] && { compareCase "bent area mesh" "$WORK/bent" || fail=1; }

ctl=$WORK/bent_v1912
makeCase "$ctl"
if VELA_OPENFOAM_DIALECT=v1912 runCase "$ctl"; then
    if compareCase "control (v1912 point normals)" "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (v1912 point normals) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (v1912 point normals): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 finite-area validation: PASS" || { echo "v2412 finite-area validation: FAIL"; exit 1; }
