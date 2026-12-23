#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a floating body in OpenFOAM 13's incompressibleVoF
# against stored OpenFOAM 13 results: the floatingObject tutorial's box tank
# on a coarse mesh (blockMesh, subsetMesh around the body, setFields), the
# cuboid moved by rigidBodyMotion (Newmark, a Py + Ry composite joint,
# accelerationRelaxation) with 3 outer correctors that move the mesh,
# laminar, 2 steps. The body turns by a few microradians per step, where
# OpenFOAM's septernion slerp (pow through acos) is ill-conditioned: the
# moved points follow it operation for operation. Between outer correctors
# the body's viscous force reads the mixture viscosity of the last alpha
# solve. Fields and the rigidBodyMotionState are compared.
# Must-fail control: the cuboid mass 15 -> 15.03 kg (density 500 -> 501).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/of13_floating_body_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_floating_body_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_floating_body_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13FloatingBody"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_FLOATING_TOL:-1e-9}
END=0.02
NAMES="U p_rgh alpha.water phi meshPhi pointDisplacement"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '}\n'
    } > "$f"
}

setUp() {  # dir mass
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (12 12 18) simpleGrading (1 1 1));
boundary
(
    stationaryWalls { type wall; faces ((0 3 2 1) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 4 7 3)); }
    atmosphere { type patch; faces ((4 5 6 7)); }
    floatingObject { type wall; faces (); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary subsetMeshDict
      echo 'zone { type box; select outside; box (0.35 0.35 0.1) (0.65 0.55 0.6); }'
      echo 'patch floatingObject;'
    } > "$c/system/subsetMeshDict"
    { header dictionary setFieldsDict
      echo 'defaultValues { alpha.water 0; }'
      echo 'zones'
      echo '{'
      echo '    water { type box; box (-100 -100 -100) (100 100 0.5368); values { alpha.water 1; } }'
      echo '    bump { type box; box (0.7 0.8 -100) (100 100 0.651); values { alpha.water 1; } }'
      echo '}'
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.01;
writeControl timeStep; writeInterval 2; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
adjustTimeStep no; maxCo 1; maxAlphaCo 1; maxDeltaT 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss vanLeerV;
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
    "alpha.water.*"
    {
        nCorrectors 2; nSubCycles 1; MULESCorr yes; MULES { nIter 5; }
        solver PBiCGStab; preconditioner DILU; tolerance 1e-300; relTol 0; maxIter 6; minIter 1;
    }
    "(cellDisplacement|pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-300; relTol 0; maxIter 1000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-300; relTol 0; maxIter 6; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    correctPhi yes; moveMeshOuterCorrectors yes;
}
relaxationFactors { equations { ".*" 1; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver;
    libs ("librigidBodyMeshMotion.so");
    motionSolver rigidBodyMotion;
    report on;
    solver { type Newmark; }
    accelerationRelaxation 0.7;
    bodies
    {
        floatingObject
        {
            type cuboid;
            parent root;
            L (0.3 0.2 0.5);
            mass $2;
            centreOfMass (0 0 0.25);
            transform (1 0 0 0 1 0 0 0 1) (0.5 0.45 0.1);
            joint { type composite; joints ({ type Py; } { type Ry; }); }
            patches (floatingObject);
            innerDistance 0.05;
            outerDistance 0.35;
        }
    }
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 998.2;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);'; } \
        > "$c/constant/g"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
        'stationaryWalls { type noSlip; }' \
        'atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }' \
        'floatingObject { type movingWallVelocity; value uniform (0 0 0); }'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' \
        '"(stationaryWalls|floatingObject)" { type fixedFluxPressure; value uniform 0; }' \
        'atmosphere { type prghTotalPressure; p0 uniform 0; value uniform 0; }'
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' \
        '"(stationaryWalls|floatingObject)" { type zeroGradient; }' \
        'atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }'
    field "$c/0/pointDisplacement" pointVectorField '[0 1 0 0 0 0 0]' 'uniform (0 0 0)' \
        '"(stationaryWalls|atmosphere)" { type fixedValue; value uniform (0 0 0); }' \
        'floatingObject { type calculated; }'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 15
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
        setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; tail -n 30 "$WORK/ref"/log.*; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    cp "$WORK/ref/$END/uniform/rigidBodyMotionState" "$REF/rigidBodyMotionState"
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" setFields > log.setFields 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

compareState() {  # vela-state ref-state
    python3 - "$1" "$2" "$TOL" <<'EOF'
import re, sys
def read(f):
    s = open(f).read(); out = {}
    for k in ("q", "qDot", "qDdot"):
        m = re.search(r"\n%s\s+\d+\s*\(([^)]*)\)" % k, s)
        out[k] = [float(x) for x in m.group(1).split()]
    return out
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
ok = True
for k in a:
    d = max(abs(x - y) for x, y in zip(a[k], b[k]))
    r = max(abs(y) for y in b[k])
    bad = d > tol * max(r, 1e-300)
    ok &= not bad
    print("  body %s: max |diff| = %.3e (max |ref| = %.3e)%s" % (k, d, r, "  FAILED" if bad else ""))
sys.exit(0 if ok else 1)
EOF
}

fail=0
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
setUp "$WORK/case" 15
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES &&
    compareState "$WORK/case/$END/uniform/rigidBodyMotionState" "$REF/rigidBodyMotionState"; then
    echo "PASS floating body"
else
    echo "FAIL floating body"; fail=1
fi

setUp "$WORK/control" 15.03
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the body density"; fail=1
else
    echo "PASS must-fail control (cuboid mass 15 -> 15.03)"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 floating body validation: PASS" ||
    { echo "== OpenFOAM 13 floating body validation: FAIL"; exit 1; }
