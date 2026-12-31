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
# solve. Fields and the rigidBodyMotionState (values and layout) are compared.
# A second case adds the waveForcing fvModel (Stokes5 waves, four forcing
# regions, lambdaCoeff and lambdaBoundaryCoeff from the wave speed) and
# Crank-Nicolson time stepping: the forcing scale follows the moving cell
# centres, and the continuity term uses the moving-mesh forms of
# fvc::ddt(rho) and div(phi + meshPhi).
# A third case shakes the whole tank (solidBody oscillatingLinearMotion,
# Crank-Nicolson, 3 steps): OpenFOAM 13's noSlip walls take the normal
# mesh-flux velocity, rhoPhi is built from the end-of-step flux phi, and the
# mesh flux's old level only exists once the Crank-Nicolson mesh flux first
# asks for it (a copy of the current one in the second step).
# A fourth case keeps the mesh still and runs local time stepping
# (localEuler, OpenFOAM 13's reciprocal time step from |phi|) with
# kOmegaSST and a nutkRoughWallFunction on the body (OpenFOAM 13's limits),
# 3 steps.
# A fifth case runs the first on a mesh whose inner points are shifted by up
# to a third of a cell (stored points), with a thin motion band (inner and
# outer distance 0.02 and 0.15) and converged alpha solves: warped faces,
# non-orthogonal corrections and the moving-mesh flux of warped faces.
# A sixth case is the first in OpenFOAM 14's form (a controlDict banner of
# Version 14, `type rigidBodyMotion` with an `exterior` body, no
# pointDisplacement): OpenFOAM 14's multiRigidBody point motion, whose
# weights w/(1 - w)^0.62 of the body and the exterior are averaged.
# A seventh case moves the box with OpenFOAM 14's sixDoFRigidBodyMotion
# point mover (symplectic, a line and an axis constraint through a centre of
# rotation below and beside the centre of mass, an axial angular spring): the body and
# a still exterior averaged per point, and the weight's moment taken at the
# state the solve starts from; the sixDoFRigidBodyMotionState is compared.
# Must-fail control: the cuboid mass 15 -> 15.03 kg (density 500 -> 501).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference;
# MAKE_REFERENCE14=1 with OpenFOAM 14 sourced the OpenFOAM 14 cases' (of14/,
# of14sixDoF/).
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
DT=0.01
END3=0.03
NAMES="U p_rgh alpha.water phi meshPhi pointDisplacement"
NAMES3="U p_rgh alpha.water phi meshPhi"
NAMESL="U p_rgh alpha.water phi k omega nut"
NAMES14="U p_rgh alpha.water phi Uf"
# The rigid-body function objects' files (stored as <function>.dat).
DATS14="rigidBodyState/0/floatingObject.dat rigidBodyStateRad/0/floatingObject.dat rigidBodyForces/0/rigidBodyForces.dat"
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

setUp() {  # dir mass [forced|shaken]
    local c=$1 ddt=Euler
    case "${3:-}" in forced|shaken) ddt="CrankNicolson 0.9" ;; esac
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
      echo "ddtSchemes { default $ddt; }"
      cat <<'EOF'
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
    if [ "${3:-}" = shaken ]; then
        { header dictionary dynamicMeshDict
          cat <<'EOF'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction oscillatingLinearMotion;
    amplitude (0.02 0.01 0);
    omega 20;
}
EOF
        } > "$c/constant/dynamicMeshDict"
        sed -i "s/endTime $END;/endTime $END3;/; s/writeInterval 2;/writeInterval 3;/" "$c/system/controlDict"
    fi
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
    if [ "${3:-}" = lts ]; then
        rm -f "$c/constant/dynamicMeshDict"
        sed -i "s/endTime $END;/endTime $END3;/; s/writeInterval 2;/writeInterval 3;/; s/deltaT 0.01;/deltaT 1;/" \
            "$c/system/controlDict"
        sed -i "s/endTime $END3;/endTime 3;/" "$c/system/controlDict"
        sed -i 's/^ddtSchemes .*/ddtSchemes { default localEuler; }/' "$c/system/fvSchemes"
        sed -i 's/^    div(rhoPhi,U) Gauss vanLeerV;/&\n    div(phi,k) Gauss upwind;\n    div(phi,omega) Gauss upwind;/' \
            "$c/system/fvSchemes"
        echo 'wallDist { method meshWave; }' >> "$c/system/fvSchemes"
        sed -i 's/^adjustTimeStep no; maxCo 1; maxAlphaCo 1; maxDeltaT 1;/adjustTimeStep no;/' "$c/system/controlDict"
        sed -i 's/tolerance 1e-300; relTol 0; maxIter 6;/tolerance 1e-16; relTol 0; maxIter 100;/g; s/^    "U.\*" {/    "(U|k|omega).*" {/; s/correctPhi yes; moveMeshOuterCorrectors yes;/maxCo 10; maxAlphaCo 1; rDeltaTSmoothingCoeff 0.05; rDeltaTDampingCoeff 0.5; nAlphaSpreadIter 0; nAlphaSweepIter 0; maxDeltaT 1;/; s/nOuterCorrectors 3;/nOuterCorrectors 1;/' \
            "$c/system/fvSolution"
        { header dictionary momentumTransport
          echo 'simulationType RAS; RAS { model kOmegaSST; turbulence on; printCoeffs off; }'; } \
            > "$c/constant/momentumTransport"
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0.3 0.1 0)' \
            'stationaryWalls { type noSlip; }' \
            'atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }' \
            'floatingObject { type movingWallVelocity; value uniform (0 0 0); }'
        field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 1.5e-4' \
            '"(stationaryWalls|floatingObject)" { type kqRWallFunction; value uniform 1.5e-4; }' \
            'atmosphere { type inletOutlet; inletValue uniform 1.5e-4; value uniform 1.5e-4; }'
        field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 2' \
            '"(stationaryWalls|floatingObject)" { type omegaWallFunction; value uniform 2; }' \
            'atmosphere { type inletOutlet; inletValue uniform 2; value uniform 2; }'
        field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 7.5e-5' \
            'stationaryWalls { type nutkWallFunction; value uniform 7.5e-5; }' \
            'floatingObject { type nutkRoughWallFunction; Ks uniform 2e-3; Cs uniform 0.5; value uniform 7.5e-5; }' \
            'atmosphere { type calculated; value uniform 7.5e-5; }'
        return 0
    fi
    if [ "${3:-}" = warped ]; then
        # Converged alpha solves: six fixed iterations leave different
        # iterates on the warped mesh (Vela's DILU is multicolour).
        sed -i 's/tolerance 1e-300; relTol 0; maxIter 6; minIter 1;/tolerance 1e-16; relTol 0; maxIter 100; minIter 1;/' \
            "$c/system/fvSolution"
        sed -i 's/innerDistance 0.05;/innerDistance 0.02;/; s/outerDistance 0.35;/outerDistance 0.15;/' \
            "$c/constant/dynamicMeshDict"
        return 0
    fi
    if [ "${3:-}" = of14 ] || [ "${3:-}" = of14sixDoF ]; then
        # The banner tells OpenFOAM 14 cases apart.
        { printf '/*  =========  | Website:  https://openfoam.org\n    Version:  14\n*/\n'
          cat "$c/system/controlDict"; } > "$c/system/controlDict.14"
        mv "$c/system/controlDict.14" "$c/system/controlDict"
        # OpenFOAM 13/14 rigid-body function objects (both unit forms).
        [ "${3:-}" = of14 ] && cat >> "$c/system/controlDict" <<'EOF'
functions
{
    rigidBodyState { type rigidBodyState; libs ("librigidBodyState.so"); angleUnits [deg]; angularVelocityUnits [deg/s]; }
    rigidBodyStateRad { type rigidBodyState; libs ("librigidBodyState.so"); }
    rigidBodyForces
    {
        type rigidBodyForces; libs ("librigidBodyForces.so"); body floatingObject; patches (floatingObject);
        log on; writeControl timeStep; writeInterval 1;
    }
}
EOF
        rm -f "$c/0/pointDisplacement"
        { header dictionary dynamicMeshDict
          cat <<EOF
mover
{
    type rigidBodyMotion;
    libs ("librigidBodyMeshMotion.so");
    report on;
    solver { type Newmark; }
    accelerationRelaxation 0.7;
    exterior { innerDistance 0.05; outerDistance 0.35; }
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
        [ "${3:-}" = of14sixDoF ] || return 0
        # One body solve per step (moving the mesh in later outer correctors
        # would start each solve from the last one's state, where the
        # weight's moment arm hardly differs).
        sed -i 's/moveMeshOuterCorrectors yes;/moveMeshOuterCorrectors no;/' "$c/system/fvSolution"
        { header dictionary dynamicMeshDict
          cat <<EOF
mover
{
    type sixDoFRigidBodyMotion;
    libs ("libsixDoFRigidBodyMotion_pointMeshMovers.so");
    patches (floatingObject);
    innerDistance 0.05;
    outerDistance 0.35;
    mass $2;
    centreOfMass (0.5 0.45 0.35);
    momentOfInertia (0.36 0.425 0.1625);
    angularMomentum (0 0.02 0);
    report on;
    solver { type symplectic; }
    constraints
    {
        zLine { sixDoFRigidBodyMotionConstraint line; centreOfRotation (0.45 0.45 0.25); direction (0 0 1); }
        yAxis { sixDoFRigidBodyMotionConstraint axis; axis (0 1 0); }
    }
    restraints
    {
        axial
        {
            sixDoFRigidBodyMotionRestraint linearAxialAngularSpring;
            axis (0 1 0);
            stiffness 7;
            damping 0.5;
            referenceOrientation (1 0 0 0 1 0 0 0 1);
        }
    }
}
EOF
        } > "$c/constant/dynamicMeshDict"
        return 0
    fi
    [ "${3:-}" = forced ] || return 0
    { header dictionary waveProperties
      cat <<'EOF'
origin (0 0 0.5);
direction (1 1 0);
waves (Stokes5 { length 0.5; amplitude 0.03; depth 0.5; phase 0; angle 0; });
UMean (0 0 0);
EOF
    } > "$c/constant/waveProperties"
    { header dictionary fvModels
      cat <<'EOF'
forcing
{
    type waveForcing;
    libs ("libwaves.so");
    liquidPhase water;
    origins ((0 0.75 0.5) (0 0.25 0.5) (0.25 0 0.5) (0.75 0 0.5));
    directions ((0 1 0) (0 -1 0) (-1 0 0) (1 0 0));
    scale { type halfCosineRamp; start 0; duration 0.25; }
    lambdaCoeff 5;
    lambdaBoundaryCoeff 25;
}
EOF
    } > "$c/constant/fvModels"
}

warpPoints() {  # polyMesh dir: shift the points not on the boundary
    python3 - "$1" <<'EOF'
import math, re, sys
d = sys.argv[1]
def body(f):
    s = open(f).read()
    i = s.index("\n(\n")
    return s[:i], int(s[:i].split()[-1]), s[i + 3:]
head, n, rest = body(d + "/points")
pts = [[float(x) for x in m.split()] for m in re.findall(r"\(([^()]*)\)", rest)[:n]]
_, nf, frest = body(d + "/faces")
faces = [[int(x) for x in m.split()] for m in re.findall(r"\d+\(([^()]*)\)", frest)[:nf]]
_, nInt, _ = body(d + "/neighbour")
onBoundary = set(v for f in faces[nInt:] for v in f)
h = 1.0 / 12
with open(d + "/points", "w") as out:
    out.write(head + "\n(\n")
    for i, p in enumerate(pts):
        if i not in onBoundary:
            p = [p[k] + 0.35 * h * math.sin(1.7 * i + 2.3 * k) for k in range(3)]
        out.write("(%s)\n" % " ".join("%.17g" % x for x in p))
    out.write(")\n")
EOF
}

if [ "${MAKE_REFERENCE14:-}" = 1 ]; then
    for v in of14 of14sixDoF; do
        rm -rf "${REF:?}/$v"; mkdir -p "$REF/$v"
        setUp "$WORK/ref-$v" 15 $v
        (cd "$WORK/ref-$v" && blockMesh > log.blockMesh 2>&1 && subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
            setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed"; tail -n 30 "$WORK/ref-$v"/log.*; exit 1; }
        for f in $NAMES14; do gzip -9 -n -c "$WORK/ref-$v/$END/$f" > "$REF/$v/$f.gz"; done
        if [ $v = of14 ]; then
            cp "$WORK/ref-$v/$END/uniform/rigidBodyMotionState" "$REF/$v/rigidBodyMotionState"
            for f in $DATS14; do cp "$WORK/ref-$v/postProcessing/$f" "$REF/$v/$(dirname "$(dirname "$f")").dat"; done
        else
            cp "$WORK/ref-$v/$END/uniform/sixDoFRigidBodyMotionState" "$REF/$v/sixDoFRigidBodyMotionState"
        fi
        gzip -9 -n -c "$WORK/ref-$v/$END/polyMesh/points" > "$REF/$v/movedPoints.gz"
    done
    # The OpenFOAM 14 sixDoF body restarted after one step.
    v=of14restart
    rm -rf "${REF:?}/$v"; mkdir -p "$REF/$v"
    setUp "$WORK/ref-$v" 15 of14sixDoF
    sed -i "s/endTime $END;/endTime $DT;/; s/writeInterval 2;/writeInterval 1;/" "$WORK/ref-$v/system/controlDict"
    (cd "$WORK/ref-$v" && blockMesh > log.blockMesh 2>&1 && subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
        setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1 &&
        sed -i "s/endTime $DT;/endTime $END;/; s/startFrom startTime;/startFrom latestTime;/" system/controlDict &&
        foamRun > log.restart 2>&1) || { echo "OpenFOAM failed"; tail -n 30 "$WORK/ref-$v"/log.*; exit 1; }
    for f in $NAMES14; do gzip -9 -n -c "$WORK/ref-$v/$END/$f" > "$REF/$v/$f.gz"; done
    gzip -9 -n -c "$WORK/ref-$v/$END/polyMesh/points" > "$REF/$v/movedPoints.gz"
    echo "OpenFOAM 14 references written to $REF/of14, of14sixDoF, of14restart ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

# MAKE_REFERENCE13R=1 with OpenFOAM 13 sourced: the first case restarted
# after one step (of13restart/) alone.
if [ "${MAKE_REFERENCE13R:-}" = 1 ]; then
    v=of13restart
    rm -rf "${REF:?}/$v"; mkdir -p "$REF/$v"
    setUp "$WORK/ref-$v" 15
    sed -i "s/endTime $END;/endTime $DT;/; s/writeInterval 2;/writeInterval 1;/" "$WORK/ref-$v/system/controlDict"
    (cd "$WORK/ref-$v" && blockMesh > log.blockMesh 2>&1 && subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1 &&
        sed -i "s/endTime $DT;/endTime $END;/; s/startFrom startTime;/startFrom latestTime;/" system/controlDict &&
        foamRun > log.restart 2>&1) || { echo "OpenFOAM failed"; tail -n 30 "$WORK/ref-$v"/log.*; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref-$v/$END/$f" > "$REF/$v/$f.gz"; done
    cp "$WORK/ref-$v/$END/uniform/rigidBodyMotionState" "$REF/$v/rigidBodyMotionState"
    echo "OpenFOAM 13 restart reference written to $REF/$v ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF/forced"
    mkdir -p "$REF/shaken" "$REF/lts" "$REF/warped"
    for v in plain forced shaken lts warped; do
        d="$REF"; [ $v != plain ] && d="$REF/$v"
        setUp "$WORK/ref-$v" 15 $v
        (cd "$WORK/ref-$v" && blockMesh > log.blockMesh 2>&1 && subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
            { [ $v != warped ] || warpPoints constant/polyMesh; } &&
            setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed"; tail -n 30 "$WORK/ref-$v"/log.*; exit 1; }
        if [ $v = shaken ]; then
            for f in $NAMES3; do gzip -9 -n -c "$WORK/ref-$v/$END3/$f" > "$d/$f.gz"; done
            continue
        fi
        if [ $v = lts ]; then
            for f in $NAMESL; do gzip -9 -n -c "$WORK/ref-$v/3/$f" > "$d/$f.gz"; done
            continue
        fi
        for f in $NAMES; do gzip -9 -n -c "$WORK/ref-$v/$END/$f" > "$d/$f.gz"; done
        cp "$WORK/ref-$v/$END/uniform/rigidBodyMotionState" "$d/rigidBodyMotionState"
        [ $v = warped ] && gzip -9 -n -c "$WORK/ref-$v/constant/polyMesh/points" > "$d/points.gz"
    done
    gzip -9 -n -c "$WORK/ref-plain/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir [points.gz]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" subsetMesh -noFields -overwrite > log.subsetMesh 2>&1 &&
        gunzip -c "${2:-$REF/points.gz}" > constant/polyMesh/points &&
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
# The layout below the header (entries, blank lines), numbers left out.
def layout(f):
    s = open(f).read()
    s = s[s.index("// * *"):]
    return re.sub(r"[-+]?[0-9][0-9.eE+-]*", "#", s)
if layout(sys.argv[1]) != layout(sys.argv[2]):
    print("  body state file: layout differs from OpenFOAM's  FAILED"); ok = False
sys.exit(0 if ok else 1)
EOF
}

compareSixDoFState() {  # vela-state ref-state
    python3 - "$1" "$2" "$TOL" <<'EOF'
import re, sys
def read(f):
    s = open(f).read(); out = {}
    for k in ("centreOfRotation", "orientation", "velocity", "acceleration", "angularMomentum", "torque"):
        m = re.search(r"\n%s\s*\(([^)]*)\)" % k, s)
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

compareDat() {  # vela-file ref-file: same text, numbers to TOL (relative above 1)
    python3 - "$1" "$2" "$TOL" <<'EOF'
import re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
a, b = (open(f).read() for f in sys.argv[1:3])
tol = float(sys.argv[3])
if num.sub("#", a) != num.sub("#", b):
    print("  %s: the text differs from OpenFOAM's" % sys.argv[1]); sys.exit(1)
xa, xb = [float(x) for x in num.findall(a)], [float(x) for x in num.findall(b)]
d = max((abs(x - y) / max(1.0, abs(y)) for x, y in zip(xa, xb)), default=0.0)
print("  %s: %d numbers, max difference %.3g" % (sys.argv[1].split("postProcessing/")[-1], len(xa), d))
sys.exit(0 if d <= tol else 1)
EOF
}

compareDats() {  # case: every DATS14 file against the stored ones
    local f ok=0
    for f in $DATS14; do
        compareDat "$1/postProcessing/$f" "$REF/of14/$(dirname "$(dirname "$f")").dat" || ok=1
    done
    return $ok
}

comparePoints() {  # vela-points ref-points
    python3 - "$1" "$2" "$TOL" <<'EOF'
import re, sys
def read(f):
    s = open(f).read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    return [[float(x) for x in m.split()] for m in re.findall(r"\(([^()]*)\)", s[s.index("(") + 1:])]
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
d = max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q))
ok = len(a) == len(b) and d <= tol
print("  points: %d, max |diff| = %.3e%s" % (len(a), d, "" if ok else "  FAILED"))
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

r="$WORK/reference-forced/$END"
rm -rf "$WORK/reference-forced"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/forced/$f.gz" > "$r/$f"; done
setUp "$WORK/forced" 15 forced
runVela "$WORK/forced"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/forced/$END" "$r" "$TOL" $NAMES &&
    compareState "$WORK/forced/$END/uniform/rigidBodyMotionState" "$REF/forced/rigidBodyMotionState"; then
    echo "PASS floating body with waveForcing"
else
    echo "FAIL floating body with waveForcing"; fail=1
fi

r="$WORK/reference-shaken/$END3"
rm -rf "$WORK/reference-shaken"; mkdir -p "$r"
for f in $NAMES3; do gunzip -c "$REF/shaken/$f.gz" > "$r/$f"; done
setUp "$WORK/shaken" 15 shaken
runVela "$WORK/shaken"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/shaken/$END3" "$r" "$TOL" $NAMES3; then
    echo "PASS shaken tank"
else
    echo "FAIL shaken tank"; fail=1
fi

r="$WORK/reference-lts/3"
rm -rf "$WORK/reference-lts"; mkdir -p "$r"
for f in $NAMESL; do gunzip -c "$REF/lts/$f.gz" > "$r/$f"; done
setUp "$WORK/lts" 15 lts
runVela "$WORK/lts"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/lts/3" "$r" "$TOL" $NAMESL; then
    echo "PASS local time stepping, kOmegaSST, rough wall"
else
    echo "FAIL local time stepping, kOmegaSST, rough wall"; fail=1
fi

r="$WORK/reference-warped/$END"
rm -rf "$WORK/reference-warped"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/warped/$f.gz" > "$r/$f"; done
setUp "$WORK/warped" 15 warped
runVela "$WORK/warped" "$REF/warped/points.gz"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/warped/$END" "$r" "$TOL" $NAMES &&
    compareState "$WORK/warped/$END/uniform/rigidBodyMotionState" "$REF/warped/rigidBodyMotionState"; then
    echo "PASS floating body on a warped mesh"
else
    echo "FAIL floating body on a warped mesh"; fail=1
fi

r="$WORK/reference-of14/$END"
rm -rf "$WORK/reference-of14"; mkdir -p "$r/polyMesh"
for f in $NAMES14; do gunzip -c "$REF/of14/$f.gz" > "$r/$f"; done
gunzip -c "$REF/of14/movedPoints.gz" > "$r/polyMesh/points"
setUp "$WORK/of14" 15 of14
runVela "$WORK/of14"
# GPU builds compare this case's flow fields, body state and rigid-body files
# at 2e-5 relative (the points stay at their own limit): scaling the mesh
# points by 1+1e-12 moves OpenFOAM 14's own U, Uf and phi by up to 9e-6 and
# p_rgh by 5.6e-3 Pa, the bodies' q by 4.5e-6, qDot 1.2e-5 and qDdot 7.7e-7,
# and the rigidBodyState and rigidBodyForces files by about 5e-6. An RTX 4090
# run (2026-12-30) was 9.5e-6 off in the fields and 4e-6, 1e-5 and 8e-7 in
# q, qDot and qDdot. CPU builds keep TOL.
cpuTol=$TOL
grep -q "(cuda backend)" "$WORK/of14/log.vela" && TOL=2e-5
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/of14/$END" "$r" "$TOL" $NAMES14 &&
    TOL=$cpuTol comparePoints "$WORK/of14/$END/polyMesh/points" "$r/polyMesh/points" &&
    compareState "$WORK/of14/$END/uniform/rigidBodyMotionState" "$REF/of14/rigidBodyMotionState" &&
    compareDats "$WORK/of14"; then
    echo "PASS OpenFOAM 14 floating body (multiRigidBody points, exterior, rigidBodyState and rigidBodyForces)"
else
    echo "FAIL OpenFOAM 14 floating body (multiRigidBody points, exterior)"; fail=1
fi
TOL=$cpuTol

r="$WORK/reference-of14sixDoF/$END"
rm -rf "$WORK/reference-of14sixDoF"; mkdir -p "$r/polyMesh"
for f in $NAMES14; do gunzip -c "$REF/of14sixDoF/$f.gz" > "$r/$f"; done
gunzip -c "$REF/of14sixDoF/movedPoints.gz" > "$r/polyMesh/points"
setUp "$WORK/of14sixDoF" 15 of14sixDoF
runVela "$WORK/of14sixDoF"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/of14sixDoF/$END" "$r" "$TOL" $NAMES14 &&
    comparePoints "$WORK/of14sixDoF/$END/polyMesh/points" "$r/polyMesh/points" &&
    compareSixDoFState "$WORK/of14sixDoF/$END/uniform/sixDoFRigidBodyMotionState" \
        "$REF/of14sixDoF/sixDoFRigidBodyMotionState"; then
    echo "PASS OpenFOAM 14 sixDoF body (point mover, weight moment)"
else
    echo "FAIL OpenFOAM 14 sixDoF body (point mover, weight moment)"; fail=1
fi

# A restart: OpenFOAM 14 measures the body's point distances on the mesh of
# the start time (the moved mesh).
restart14() {  # dir
    setUp "$1" 15 of14sixDoF
    sed -i "s/endTime $END;/endTime $DT;/; s/writeInterval 2;/writeInterval 1;/" "$1/system/controlDict"
    runVela "$1"
    sed -i "s/endTime $DT;/endTime $END;/; s/startFrom startTime;/startFrom latestTime;/" "$1/system/controlDict"
    grep -q "startFrom latestTime;" "$1/system/controlDict"
    (cd "$1" && "$BUILD/vela" > log.restart 2>&1) || { tail -n 20 "$1/log.restart"; exit 1; }
}
r="$WORK/reference-of14restart/$END"
rm -rf "$WORK/reference-of14restart"; mkdir -p "$r/polyMesh"
for f in $NAMES14; do gunzip -c "$REF/of14restart/$f.gz" > "$r/$f"; done
gunzip -c "$REF/of14restart/movedPoints.gz" > "$r/polyMesh/points"
restart14 "$WORK/of14restart"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/of14restart/$END" "$r" "$TOL" $NAMES14 &&
    comparePoints "$WORK/of14restart/$END/polyMesh/points" "$r/polyMesh/points"; then
    echo "PASS OpenFOAM 14 sixDoF body restarted after one step"
else
    echo "FAIL OpenFOAM 14 sixDoF body restarted after one step"; fail=1
fi
VELA_BODY_DISTANCE_INITIAL=1 restart14 "$WORK/control-restart"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control-restart/$END" "$r" "$TOL" $NAMES14 > "$WORK/control-restart/compare.log" 2>&1; then
    cat "$WORK/control-restart/compare.log"
    echo "must-fail control PASSED: the comparison cannot see where the restart measures distances"; fail=1
else
    echo "PASS must-fail control (restart distances on the initial points)"
fi

# An OpenFOAM 13 restart after one step: OpenFOAM 13 marks the mesh as
# moving only at its first motion, so the moving body wall keeps the
# velocity read (no initial correctUphiBCs, unlike v2412).
restart13() {  # dir
    setUp "$1" 15
    sed -i "s/endTime $END;/endTime $DT;/; s/writeInterval 2;/writeInterval 1;/" "$1/system/controlDict"
    runVela "$1"
    sed -i "s/endTime $DT;/endTime $END;/; s/startFrom startTime;/startFrom latestTime;/" "$1/system/controlDict"
    grep -q "startFrom latestTime;" "$1/system/controlDict"
    (cd "$1" && "$BUILD/vela" > log.restart 2>&1) || { tail -n 20 "$1/log.restart"; exit 1; }
}
r="$WORK/reference-of13restart/$END"
rm -rf "$WORK/reference-of13restart"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/of13restart/$f.gz" > "$r/$f"; done
restart13 "$WORK/of13restart"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/of13restart/$END" "$r" "$TOL" $NAMES &&
    compareState "$WORK/of13restart/$END/uniform/rigidBodyMotionState" "$REF/of13restart/rigidBodyMotionState"; then
    echo "PASS OpenFOAM 13 floating body restarted after one step"
else
    echo "FAIL OpenFOAM 13 floating body restarted after one step"; fail=1
fi
VELA_FOUNDATION_RESTART_WALL_FLUX=1 restart13 "$WORK/control-restart13"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control-restart13/$END" "$r" "$TOL" $NAMES > "$WORK/control-restart13/compare.log" 2>&1; then
    cat "$WORK/control-restart13/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the restart's wall velocity"; fail=1
else
    echo "PASS must-fail control (v2412's initial wall velocity on an OpenFOAM 13 restart)"
fi

r="$WORK/reference/$END"
setUp "$WORK/control" 15.03
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the body density"; fail=1
else
    echo "PASS must-fail control (cuboid mass 15 -> 15.03)"
fi

# The state file compared with the one in [rad] must fail (angle units).
if compareDat "$WORK/of14/postProcessing/rigidBodyState/0/floatingObject.dat" "$REF/of14/rigidBodyStateRad.dat" \
    > "$WORK/of14/compare-units.log" 2>&1; then
    echo "must-fail control PASSED: rigidBodyState in [deg] matches [rad]"; fail=1
else
    echo "PASS must-fail control (rigidBodyState [deg] against [rad])"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 13 floating body validation: PASS" ||
    { echo "== OpenFOAM 13 floating body validation: FAIL"; exit 1; }
