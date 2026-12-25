#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of rhoPimpleAdiabaticFoam with SpalartAllmarasDDES and the
# vanDriest delta in the OpenFOAM v2412 dialect (the acousticFoam
# obliqueAirJet precursor's setup), which OpenFOAM v1912 (CI's) differs
# from. The results are compared with what OpenFOAM v2412 computed for the
# same case, stored in tests/solvers/data/v2412AdiabaticDDES (17 digits).
# It covers:
#   - rhoPimpleAdiabaticFoam never validates the turbulence model: the first
#     step runs with nut as read (all versions),
#   - pressureInletOutletVelocity in that solver (HbyA takes the condition's
#     assignment),
#   - v2412's vanDriest delta (wallDistAddressing: every cell takes the y* of
#     its nearest wall face, y+ above 500 means no damping),
#   - v2412's SpalartAllmaras base: the ft2 term is off by default.
#
# The case: a 0.1 x 0.05 x 0.05 m box (12 x 8 x 8 cells, graded to the two
# walls), an inlet face at 5 m/s, pressureInletOutletVelocity and
# waveTransmissive on the other faces, starting from a moving flow
# (sheared across the channel; from rest the vanDriest y* of the walls is
# decided by round-off of the wall-cell velocity, in either code). 8 steps of 1e-5 s, backward.
# U, p, T, rho, nuTilda and nut within 1e-8 of their largest reference value.
# A second case sets lowReCorrection false, where v2412 leaves psi at 0 (its
# stored reference is in lowRe/).
# Must-fail control: ft2 true (the term v1912 always has) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_adiabatic_ddes_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_adiabatic_ddes_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_adiabatic_ddes_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412AdiabaticDDES"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_ADIABATIC_DDES_TOL:-1e-8}
END=8e-05
FIELDS_LIST="U p T rho nuTilda nut"
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <ft2 switch> [lowReCorrection switch]
    local c=$1 ft2=$2 lowRe=${3:-true}
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    {
        hdr dictionary blockMeshDict
        cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (0.1 0 0) (0.1 0.05 0) (0 0.05 0) (0 0 0.05) (0.1 0 0.05) (0.1 0.05 0.05) (0 0.05 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (12 8 8) simpleGrading (1 ((0.5 0.5 3) (0.5 0.5 0.333333)) 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    box { type patch; faces ((1 2 6 5) (0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    {
        hdr dictionary controlDict
        cat <<'X'
application rhoPimpleAdiabaticFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 8e-05;
deltaT 1e-05; writeControl timeStep; writeInterval 8; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
X
    } > "$c/system/controlDict"
    {
        hdr dictionary fvSchemes
        cat <<'X'
ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss LUST grad(U);
    div(phi,h) Gauss LUST grad(h);
    div(phi,K) Gauss linear;
    div(phi,nuTilda) Gauss limitedLinear 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
X
    } > "$c/system/fvSchemes"
    {
        hdr dictionary fvSolution
        cat <<'X'
solvers
{
    "(p|rho).*" { solver PBiCGStab; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|h|nuTilda).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
X
    } > "$c/system/fvSolution"
    {
        hdr dictionary thermophysicalProperties
        cat <<'X'
thermoType
{
    type hePsiThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    equationOfState { p0 1e5; T0 293; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1e-03; Pr 0.71; }
}
X
    } > "$c/constant/thermophysicalProperties"
    {
        hdr dictionary turbulenceProperties
        cat <<X
simulationType LES;
LES
{
    LESModel SpalartAllmarasDDES;
    turbulence on;
    printCoeffs on;
    delta vanDriest;
    vanDriestCoeffs { delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 2; } }
    SpalartAllmarasDDESCoeffs { ft2 $ft2; lowReCorrection $lowRe; }
}
X
    } > "$c/constant/turbulenceProperties"
    fld() { # name class dims internal inlet walls box
        {
            hdr "$2" "$1"
            cat <<X
dimensions $3;
internalField $4;
boundaryField
{
    inlet { $5 }
    walls { $6 }
    box { $7 }
}
X
        } > "$c/0/$1"
    }
    # A sheared start (per cell, blockMesh order: x fastest, then y, z), so
    # that the DDES shielding and the vanDriest damping both act.
    local u0
    u0=$(python3 -c '
import math
v = []
for k in range(8):
    for j in range(8):
        for i in range(12):
            v.append("(%.6f %.6f %.6f)" % (1 + 9 * (1 - abs(j - 3.5) / 3.5), 0.3 * math.sin(i), 0.2 * math.cos(k)))
print("nonuniform List<vector> %d (%s)" % (len(v), " ".join(v)))')
    fld U volVectorField "[0 1 -1 0 0 0 0]" "$u0" "type fixedValue; value uniform (5 0 0);" \
        "type noSlip;" "type pressureInletOutletVelocity; value uniform (2 0.5 0.3);"
    fld p volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type zeroGradient;" "type zeroGradient;" \
        "type waveTransmissive; field p; phi phi; rho rho; psi thermo:psi; gamma 1.4; fieldInf 1e5; lInf 0.5; value uniform 1e5;"
    fld T volScalarField "[0 0 0 1 0 0 0]" "uniform 293" "type fixedValue; value uniform 300;" "type zeroGradient;" \
        "type inletOutlet; inletValue uniform 293; value uniform 293;"
    fld nuTilda volScalarField "[0 2 -1 0 0 0 0]" "uniform 2e-3" "type fixedValue; value uniform 2e-3;" \
        "type zeroGradient;" "type inletOutlet; inletValue uniform 2e-3; value uniform 2e-3;"
    fld nut volScalarField "[0 2 -1 0 0 0 0]" "uniform 1e-5" "type calculated; value uniform 1e-5;" \
        "type nutUSpaldingWallFunction; value uniform 1e-5;" "type calculated; value uniform 1e-5;"
    fld alphat volScalarField "[1 -1 -1 0 0 0 0]" "uniform 0" "type calculated; value uniform 0;" \
        "type compressible::alphatWallFunction; Prt 0.85; value uniform 0;" "type calculated; value uniform 0;"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" false
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && rhoPimpleAdiabaticFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    ofl=$WORK/ofLowRe
    makeCase "$ofl" false false
    (cd "$ofl" && blockMesh > log.blockMesh 2>&1 && rhoPimpleAdiabaticFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $ofl)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/$END" "$REF/lowRe/$END"
    for f in $FIELDS_LIST; do cp "$of/$END/$f" "$REF/$END/"; cp "$ofl/$END/$f" "$REF/lowRe/$END/"; done
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

fail=0
c=$WORK/case
makeCase "$c" false
if runCase "$c" -strict; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
else
    fail=1
fi
# lowReCorrection false: v2412 leaves psi at 0 (v1912: 1).
cl=$WORK/lowRe
makeCase "$cl" false false
if runCase "$cl" -strict; then
    echo "lowReCorrection false:"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$cl/$END" "$REF/lowRe/$END" "$TOL" $FIELDS_LIST || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" true
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/$END" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (ft2 true, the v1912 form): PASSED but should FAIL"
        fail=1
    else
        echo "must-fail control (ft2 true, the v1912 form): FAIL as required"
    fi
else
    fail=1
fi
[ $fail -eq 0 ] || { echo "v2412 rhoPimpleAdiabaticFoam DDES validation: FAIL"; exit 1; }
echo "v2412 rhoPimpleAdiabaticFoam DDES validation: PASS"
