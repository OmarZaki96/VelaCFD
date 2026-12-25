#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's propellerDisk fvModel (incompressibleVoF)
# against stored OpenFOAM 14 results. A water channel (no free surface, no
# gravity) flows at 1 m/s through a cylindrical disk zone; the thrust and
# torque follow a Kt/Kq table at the corrected advance ratio and spread over
# the disk cells with the radial force distribution. With `adjustment` the
# rotation speed follows the drag of the channel floor (forces) after
# startTime. 6 time steps. The mesh points are OpenFOAM 14 blockMesh's
# (stored).
# Must-fail controls: n 16 -> 16.1, sfc 0.2 -> 2 (the adjustment).
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/of14_propeller_disk_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_propeller_disk_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_propeller_disk_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14PropellerDisk"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF14_PROPELLER_TOL:-1e-9}
END=0.006
NAMES="U p_rgh propellerDisk:force"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet hull sides
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    hull { %s }\n    sides { %s }\n}\n' "$5" "$6" "$7" "$8"
    } > "$1"
}

setUp() {  # dir n sfc
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.6 0 0) (0.6 0.3 0) (0 0.3 0) (0 0 0.3) (0.6 0 0.3) (0.6 0.3 0.3) (0 0.3 0.3) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 12 12) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    hull { type wall; faces ((1 5 4 0)); }
    sides { type wall; faces ((3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 6; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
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
    "alpha.water.*" { nCorrectors 1; nSubCycles 1; MULESCorr no; MULES { nIter 1; } }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 0 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary fvModels
      cat <<EOF
disk
{
    type propellerDisk;
    cellZone { type cylinder; point1 (0.32 0.15 0.15); point2 (0.28 0.15 0.15); radius 0.08; }
    normal (1 0 0);
    n $2;
    dPropeller 0.15;
    dHub 0.0264;
    adjustment yes;
    startTime 0.0025;
    deltaTStar 1;
    nFraction 0.01;
    Tmin 1;
    sfc $3;
    forces { type forces; patches (hull); CofR (0 0 0); }
    propellerCurve
    {
        type table;
        values ( (0.0 (0.51 0.071)) (0.2 (0.43 0.061)) (0.4 (0.33 0.049)) (0.6 (0.22 0.037)) (0.8 (0.12 0.023))
                 (1.0 (-0.01 0.0065)) );
    }
}
EOF
    } > "$c/constant/fvModels"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (1 0 0)' \
        'type fixedValue; value uniform (1 0 0);' 'type zeroGradient;' 'type noSlip;' 'type slip;'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' \
        'type fixedFluxPressure; value uniform 0;' 'type fixedValue; value uniform 0;' \
        'type fixedFluxPressure; value uniform 0;' 'type fixedFluxPressure; value uniform 0;'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 1' \
        'type fixedValue; value uniform 1;' 'type zeroGradient;' 'type zeroGradient;' 'type zeroGradient;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 16 0.2
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; tail -n 30 "$WORK"/ref/log.*; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/$END/propellerDisk:n" > "$REF/propellerDisk:n.gz"
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        VELA_NATURAL_DIC=1 OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

# The adjusted rotation speed of the last step (propellerDisk:n's value).
nValue() { sed -n 's/^value *\([-+0-9.eE]*\);.*/\1/p' "$1"; }

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES propellerDisk:n; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/case" 16 0.2
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS propellerDisk with adjustment (incompressibleVoF)"
else
    echo "FAIL propellerDisk with adjustment (incompressibleVoF)"; fail=1
fi
if python3 - "$(nValue "$WORK/case/$END/propellerDisk:n")" "$(nValue "$r/propellerDisk:n")" "$TOL" <<'EOF'
import sys
a, b, t = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
print(f"  propellerDisk:n: {a!r} vs {b!r}")
sys.exit(0 if abs(a - b) <= t * abs(b) else 1)
EOF
then
    echo "PASS adjusted rotation speed"
else
    echo "FAIL adjusted rotation speed"; fail=1
fi

control() {  # name n sfc
    setUp "$WORK/control-$1" "$2" "$3"
    runVela "$WORK/control-$1"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/control-$1/$END" "$r" "$TOL" $NAMES > "$WORK/control-$1/compare.log" 2>&1; then
        cat "$WORK/control-$1/compare.log"
        echo "must-fail control PASSED: the comparison cannot see $1"; fail=1
    else
        echo "PASS must-fail control ($1)"
    fi
}
control "n 16 -> 16.1" 16.1 0.2
control "sfc 0.2 -> 2" 16 2

[ "$fail" = 0 ] && echo "== OpenFOAM 14 propellerDisk validation: PASS" ||
    { echo "== OpenFOAM 14 propellerDisk validation: FAIL"; exit 1; }
