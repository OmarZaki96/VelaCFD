#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's multiValveEngine mesh mover and engine
# user time against stored OpenFOAM 13 results (OpenFOAM v1912, which CI
# installs, has neither). A 2-D closed box (20 x 20 cells, 1 x 1 m): the
# bottom is a piston on a crank and connecting rod (stroke 0.4, rod 1,
# moving frozen layer 0.05, travelInterval 0.01, cosineScale 0.5), the top
# has a valve head in its middle (x 0.4 to 0.6) driven by a lift table that
# opens it (minLift 0.01) at the first step (static frozen layer 0.05,
# travelInterval 0.03, cosineScale 1); the side walls are the sliding liner.
# controlDict `userTime { type engine; rpm 500; }`: the times are crank-angle
# degrees, 60 to 70 by 1. Compressible laminar `fluid` (perfect gas, the
# valve head at 350 K), 2 outer and 2 pressure correctors with correctPhi:
# the moved points, U, p, T, rho, phi and meshPhi at 70 CAD. It also checks
# OpenFOAM 13's mesh-motion pressure work, div(interpolate(rho)*meshPhi,
# p/rho), in the energy equation (without it T is off by 0.2 K after one
# step), and that the piston's fixedFluxExtrapolatedPressure gradient comes
# from the absolute phiHbyA (OpenFOAM 13 constrains the pressure before
# making the flux mesh-relative; v1912 after). Must-fail control: rpm 500 ->
# 505.
#
# Case "head": the liner stops at 0.8 (static side walls above it) and the
# piston freezes the points of the cylinderHeadPoints zone (constant/
# zonesGenerator; the points above the lowest point shared by the liner and
# a static patch), with a moveUpdate cell zone in the frozen head that the
# motion must not change; adjustTimeStep off and OpenFOAM 13's setTimeStep
# function object with a step table in crank-angle degrees (1 CAD, 0.5 CAD
# from 64 CAD on). Must-fail control: 0.5 CAD -> 0.25 CAD.
#
# Case "maxDeltaT": adjustTimeStep on with OpenFOAM 13's fluidMaxDeltaT
# function object (maxCo and maxDeltaT as Function1s of crank angle:
# maxDeltaT 1 CAD, maxCo 0.06 falling to 0.03 at 66 CAD), the steps growing by
# at most 1.2 and landing on the write time, and OpenFOAM 13's
# multiValveEngineState function object (piston and valve state per step).
# Must-fail control: maxCo at 66 CAD 0.03 -> 0.033.
#
# Mover-only cases (solver movingMesh; the moved points at 70 CAD):
# "of14" and "of14head" are the first two with an OpenFOAM 14 banner, whose
# distance waves end at the other object's points (OpenFOAM 13's run
# through them: the points differ by 4e-2 m). Must-fail control: of14
# without the banner (OpenFOAM 13's form). "couple": the top 0.2 m (the
# valve, static side walls) is a separate block joined to the cylinder by a
# static non-conformal couple, which movingMesh runs as a cyclicAMI pair:
# its original patches stay static patches of the valve (6e-2 m apart
# otherwise). Must-fail control: rpm 500 -> 505.
#
# Case "restart" (movingMesh): the piston also carries a point zone of
# constant/zonesGenerator (box, the points below z 0.15) as a movingZone. The
# case runs 60 to 65 CAD, then restarts from 65 to 70: OpenFOAM 13 generates
# the zones on the mesh it starts from (the moved points of 65 CAD), so the
# zone and the points at 70 differ from the uninterrupted run's (Vela took
# constant/polyMesh's points until 0.13). Must-fail control: the
# uninterrupted run against the restart's reference.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference;
# MAKE_REFERENCE14=1 with OpenFOAM 14 sourced the of14 cases' (data/
# foundationMultiValveEngine/of14); MAKE_REFERENCE_RESTART=1 with OpenFOAM
# 13 sourced the restart case's (data/foundationMultiValveEngine/restart).
#
# Usage: tests/io/foundation_multi_valve_engine_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_multi_valve_engine_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_multi_valve_engine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMultiValveEngine"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_MULTI_VALVE_ENGINE_TOL:-1e-10}
END=70
FLUIDFIELDS="U p T rho phi meshPhi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

engineCase() {  # dir rpm
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/60"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.4 0 0) (0.6 0 0) (1 0 0)
    (0 0 1) (0.4 0 1) (0.6 0 1) (1 0 1)
    (0 0.1 0) (0.4 0.1 0) (0.6 0.1 0) (1 0.1 0)
    (0 0.1 1) (0.4 0.1 1) (0.6 0.1 1) (1 0.1 1)
);
blocks
(
    hex (0 1 9 8 4 5 13 12) (8 1 20) simpleGrading (1 1 1)
    hex (1 2 10 9 5 6 14 13) (4 1 20) simpleGrading (1 1 1)
    hex (2 3 11 10 6 7 15 14) (8 1 20) simpleGrading (1 1 1)
);
boundary
(
    piston { type wall; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10)); }
    head { type wall; faces ((4 12 13 5) (6 14 15 7)); }
    valveHead { type wall; faces ((5 13 14 6)); }
    liner { type wall; faces ((0 8 12 4) (3 7 15 11)); }
    frontAndBack
    {
        type empty;
        faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14));
    }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver fluid;
userTime { type engine; rpm $2; }
startFrom startTime;
startTime 60;
stopAt endTime;
endTime $END;
deltaT 1;
writeControl timeStep;
writeInterval 10;
writeFormat ascii;
writePrecision 17;
timeFormat general;
timePrecision 8;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,K) Gauss linear;
    div(phi,h) Gauss upwind;
    div(phi,(p|rho)) Gauss linear;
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
    "(rho|rhoFinal)" { solver diagonal; }
    "(p|pFinal|pcorr|pcorrFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    "(U|h|UFinal|hFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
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
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo "simulationType laminar;"; } > "$c/constant/momentumTransport"
    { header dictionary dynamicMeshDict
      cat <<'EOF'
mover
{
    type multiValveEngine;
    libs ("libfvMeshMoversMultiValveEngine.so");
    slidingPatches (liner);
    linerPatches (liner);
    piston
    {
        patches (piston);
        axis (0 0 1);
        motion { type crankConnectingRodMotion; conRodLength 1; stroke 0.4; }
        movingFrozenLayerThickness 0.05;
        travelInterval 0.01;
        cosineScale 0.5;
    }
    valves
    {
        v
        {
            patches (valveHead);
            axis (0 0 1);
            staticFrozenLayerThickness 0.05;
            travelInterval 0.03;
            cosineScale 1;
            minLift 0.01;
            motion
            {
                type table;
                values ((0 0) (60 0) (70 0.1) (100 0.1));
                outOfBounds clamp;
                interpolationScheme linear;
            }
        }
    }
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    piston { type movingWallVelocity; value uniform (0 0 0); }
    valveHead { type movingWallVelocity; value uniform (0 0 0); }
    head { type noSlip; }
    liner { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/60/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 1e5;
boundaryField
{
    ".*" { type zeroGradient; }
    piston { type fixedFluxExtrapolatedPressure; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/60/p"
    { header volScalarField T
      cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    ".*" { type zeroGradient; }
    valveHead { type fixedValue; value uniform 350; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/60/T"
}

headCase() {  # dir second-time-step
    engineCase "$1" 500
    python3 - "$1" "$2" <<'PYEOF'
import sys

c, dt2 = sys.argv[1], sys.argv[2]


def sub(path, old, new):
    with open(c + "/" + path) as f:
        s = f.read()
    assert old in s, (path, old)
    with open(c + "/" + path, "w") as f:
        f.write(s.replace(old, new))


H = "FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n"
xs = (0, 0.4, 0.6, 1)
zs = (0, 0.8, 1)
verts = [(x, y, z) for y in (0, 0.1) for z in zs for x in xs]


def v(i, j, k):  # x index, z index, y index
    return k * 12 + j * 4 + i


blocks = []
for j, nz in ((0, 16), (1, 4)):
    for i, nx in ((0, 8), (1, 4), (2, 8)):
        blocks.append("hex (%d %d %d %d %d %d %d %d) (%d 1 %d) simpleGrading (1 1 1)" % (
            v(i, j, 0), v(i + 1, j, 0), v(i + 1, j, 1), v(i, j, 1),
            v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j + 1, 1), v(i, j + 1, 1), nx, nz))


def quad(a, b, cc, d):
    return "(%d %d %d %d)" % (a, b, cc, d)


piston = " ".join(quad(v(i, 0, 0), v(i + 1, 0, 0), v(i + 1, 0, 1), v(i, 0, 1)) for i in range(3))
head = quad(v(0, 2, 0), v(0, 2, 1), v(1, 2, 1), v(1, 2, 0)) + " " + quad(v(2, 2, 0), v(2, 2, 1), v(3, 2, 1), v(3, 2, 0))
valve = quad(v(1, 2, 0), v(1, 2, 1), v(2, 2, 1), v(2, 2, 0))
liner = quad(v(0, 0, 0), v(0, 0, 1), v(0, 1, 1), v(0, 1, 0)) + " " + quad(v(3, 0, 0), v(3, 1, 0), v(3, 1, 1), v(3, 0, 1))
sides = quad(v(0, 1, 0), v(0, 1, 1), v(0, 2, 1), v(0, 2, 0)) + " " + quad(v(3, 1, 0), v(3, 2, 0), v(3, 2, 1), v(3, 1, 1))
empty = " ".join(quad(v(i, j, 0), v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j, 0)) + " " +
                 quad(v(i, j, 1), v(i + 1, j, 1), v(i + 1, j + 1, 1), v(i, j + 1, 1))
                 for j in range(2) for i in range(3))
with open(c + "/system/blockMeshDict", "w") as f:
    f.write(H % "blockMeshDict" + "convertToMeters 1;\nvertices\n(\n" +
            "".join("    (%g %g %g)\n" % p for p in verts) + ");\nblocks\n(\n" +
            "".join("    %s\n" % b for b in blocks) + ");\nboundary\n(\n" +
            "    piston { type wall; faces (%s); }\n" % piston +
            "    head { type wall; faces (%s); }\n" % head +
            "    headSides { type wall; faces (%s); }\n" % sides +
            "    valveHead { type wall; faces (%s); }\n" % valve +
            "    liner { type wall; faces (%s); }\n" % liner +
            "    frontAndBack { type empty; faces (%s); }\n);\n" % empty)
sub("60/U", "    head { type noSlip; }", "    head { type noSlip; }\n    headSides { type noSlip; }")
sub("system/controlDict", "runTimeModifiable false;",
    "runTimeModifiable false;\nadjustTimeStep no;\nfunctions\n{\n    setDeltaT\n    {\n"
    "        type setTimeStep;\n        libs (\"libutilityFunctionObjects.so\");\n"
    "        deltaT { type table; values ((60 1) (64 %s)); interpolationScheme step; outOfBounds clamp; }\n"
    "    }\n}" % dt2)
sub("system/controlDict", "writeControl timeStep;", "writeControl runTime;")
sub("constant/dynamicMeshDict", "        cosineScale 0.5;\n", "        cosineScale 0.5;\n        frozenZones (cylinderHead);\n")
with open(c + "/constant/zonesGenerator", "w") as f:
    f.write(H % "zonesGenerator" + "cylinderHead { type cylinderHeadPoints; }\n"
            "probe { type sphere; zoneType cell; moveUpdate true; centre (0.125 0.05 0.875); radius 0.03; }\n")
PYEOF
}

maxDtCase() {  # dir maxCo-at-66
    engineCase "$1" 500
    python3 - "$1" "$2" <<'PYEOF'
import sys

c, co = sys.argv[1], sys.argv[2]
p = c + "/system/controlDict"
with open(p) as f:
    s = f.read()
s = s.replace("writeControl timeStep;", "writeControl adjustableRunTime;")
s = s.replace("deltaT 1;", "deltaT 0.25;")
s += ("adjustTimeStep yes;\nfunctions\n{\n    maxDeltaT\n    {\n        type fluidMaxDeltaT;\n"
      "        maxCo { type table; values ((60 0.06) (63 0.06) (66 %s)); outOfBounds clamp; "
      "interpolationScheme linear; }\n        maxDeltaT 1;\n    }\n"
      "    multiValveEngineState\n    {\n        type multiValveEngineState;\n"
      "        libs (\"libfvMeshMoversMultiValveEngine.so\");\n        writeControl timeStep;\n    }\n}\n" % co)
with open(p, "w") as f:
    f.write(s)
PYEOF
}

# A mover-only case (solver movingMesh) from a fluid case: dir builder
# builder-argument [of14|couple ...].
moverCase() {
    local c=$1 opt
    "$2" "$c" "$3"
    sed -i 's/^solver fluid;/solver movingMesh;/' "$c/system/controlDict"
    sed -i 's/^PIMPLE .*/PIMPLE { correctMeshPhi no; }/' "$c/system/fvSolution"
    for opt in "${@:4}"; do
        case $opt in
        of14)
            { printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
                  '  =========                 |' \
                  '  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox' \
                  '   \\    /   O peration     | Website:  https://openfoam.org' \
                  '    \\  /    A nd           | Version:  14' \
                  '     \\/     M anipulation  |' \
                  '\*---------------------------------------------------------------------------*/'
              cat "$c/system/controlDict"; } > "$c/system/controlDict.new"
            mv "$c/system/controlDict.new" "$c/system/controlDict" ;;
        couple)
            { header dictionary blockMeshDict
              cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.4 0 0) (0.6 0 0) (1 0 0)
    (0 0 0.8) (0.4 0 0.8) (0.6 0 0.8) (1 0 0.8)
    (0 0.1 0) (0.4 0.1 0) (0.6 0.1 0) (1 0.1 0)
    (0 0.1 0.8) (0.4 0.1 0.8) (0.6 0.1 0.8) (1 0.1 0.8)
    (0 0 0.8) (0.4 0 0.8) (0.6 0 0.8) (1 0 0.8)
    (0 0 1) (0.4 0 1) (0.6 0 1) (1 0 1)
    (0 0.1 0.8) (0.4 0.1 0.8) (0.6 0.1 0.8) (1 0.1 0.8)
    (0 0.1 1) (0.4 0.1 1) (0.6 0.1 1) (1 0.1 1)
);
blocks
(
    hex (0 1 9 8 4 5 13 12) (8 1 16) simpleGrading (1 1 1)
    hex (1 2 10 9 5 6 14 13) (4 1 16) simpleGrading (1 1 1)
    hex (2 3 11 10 6 7 15 14) (8 1 16) simpleGrading (1 1 1)
    hex (16 17 25 24 20 21 29 28) (10 1 5) simpleGrading (1 1 1)
    hex (17 18 26 25 21 22 30 29) (5 1 5) simpleGrading (1 1 1)
    hex (18 19 27 26 22 23 31 30) (10 1 5) simpleGrading (1 1 1)
);
boundary
(
    piston { type wall; faces ((0 1 9 8) (1 2 10 9) (2 3 11 10)); }
    head { type wall; faces ((20 28 29 21) (22 30 31 23) (16 24 28 20) (19 23 31 27)); }
    valveHead { type wall; faces ((21 29 30 22)); }
    liner { type wall; faces ((0 8 12 4) (3 7 15 11)); }
    nonCouple1 { type patch; faces ((4 12 13 5) (5 13 14 6) (6 14 15 7)); }
    nonCouple2 { type patch; faces ((16 17 25 24) (17 18 26 25) (18 19 27 26)); }
    frontAndBack
    {
        type empty;
        faces ((0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)
               (16 20 21 17) (17 21 22 18) (18 22 23 19) (24 25 29 28) (25 26 30 29) (26 27 31 30));
    }
);
EOF
            } > "$c/system/blockMeshDict"
            for f in U p T; do
                sed -i 's/^    frontAndBack { type empty; }/&\n    "nonCouple.*" { type zeroGradient; }/' "$c/60/$f"
            done
            touch "$c/.couple" ;;
        esac
    done
}

# The restart case: engineCase as a mover with a moving box zone.
restartCase() {  # dir
    moverCase "$1" engineCase 500
    sed -i 's/^        cosineScale 0.5;$/&\n        movingZones (bowl);/' "$1/constant/dynamicMeshDict"
    grep -q "movingZones (bowl)" "$1/constant/dynamicMeshDict" || { echo "restartCase: no movingZones"; exit 1; }
    { header dictionary zonesGenerator
      echo "bowl { type box; zoneType point; box (-1 -1 -1) (2 2 0.15); }"; } > "$1/constant/zonesGenerator"
}
# runTo dir end [vela]: (re)start from the latest time and run to end.
runTo() {
    sed -i "s/^endTime .*/endTime $2;/; s/^writeInterval .*/writeInterval 1;/" "$1/system/controlDict"
    grep -q "^startFrom" "$1/system/controlDict" && sed -i 's/^startFrom .*/startFrom latestTime;/' "$1/system/controlDict" ||
        sed -i '1a startFrom latestTime;' "$1/system/controlDict"
    if [ -n "${3:-}" ]; then
        (cd "$1" && "$BUILD/vela" -strict > "log.vela.$2" 2>&1) || { echo "vela failed for $1 to $2"; tail -20 "$1/log.vela.$2"; exit 1; }
    else
        (cd "$1" && foamRun > "log.foamRun.$2" 2>&1) || { echo "OpenFOAM failed ($1 to $2)"; exit 1; }
    fi
}

if [ "${MAKE_REFERENCE_RESTART:-}" = 1 ]; then
    rm -rf "${REF:?}/restart"; mkdir -p "$REF/restart"
    restartCase "$WORK/refrestart"
    (cd "$WORK/refrestart" && blockMesh > log.blockMesh 2>&1) || { echo "OpenFOAM blockMesh failed"; exit 1; }
    runTo "$WORK/refrestart" 65
    runTo "$WORK/refrestart" 70
    gzip -9 -n -c "$WORK/refrestart/$END/polyMesh/points" > "$REF/restart/points.gz"
    echo "reference written to $REF/restart ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if [ "${MAKE_REFERENCE14:-}" = 1 ]; then
    rm -rf "${REF:?}/of14"; mkdir -p "$REF/of14/head"
    moverCase "$WORK/ref14" engineCase 500 of14
    moverCase "$WORK/ref14head" headCase 0.5 of14
    for c in ref14 ref14head; do
        (cd "$WORK/$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed ($c)"; exit 1; }
    done
    gzip -9 -n -c "$WORK/ref14/$END/polyMesh/points" > "$REF/of14/points.gz"
    gzip -9 -n -c "$WORK/ref14head/$END/polyMesh/points" > "$REF/of14/head/points.gz"
    gzip -9 -n -c "$WORK/ref14head/constant/polyMesh/points" > "$REF/of14/head/meshPoints.gz"
    echo "reference written to $REF/of14 ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"/{head,maxDeltaT,couple} "${REF:?}"/*.gz; mkdir -p "$REF/head" "$REF/maxDeltaT" "$REF/couple"
    engineCase "$WORK/ref" 500
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $FLUIDFIELDS; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/$END/polyMesh/points" > "$REF/points.gz"
    headCase "$WORK/refhead" 0.5
    (cd "$WORK/refhead" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed (head)"; exit 1; }
    for f in $FLUIDFIELDS; do gzip -9 -n -c "$WORK/refhead/$END/$f" > "$REF/head/$f.gz"; done
    gzip -9 -n -c "$WORK/refhead/$END/polyMesh/points" > "$REF/head/points.gz"
    grep "^Time = " "$WORK/refhead/log.foamRun" > "$REF/head/times.txt"
    maxDtCase "$WORK/refmaxdt" 0.03
    (cd "$WORK/refmaxdt" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed (maxDeltaT)"; exit 1; }
    for f in $FLUIDFIELDS; do gzip -9 -n -c "$WORK/refmaxdt/$END/$f" > "$REF/maxDeltaT/$f.gz"; done
    grep "^deltaT = " "$WORK/refmaxdt/log.foamRun" > "$REF/maxDeltaT/deltaT.txt"
    gzip -9 -n -c "$WORK/refmaxdt/postProcessing/multiValveEngineState/60/multiValveEngineState.dat" \
        > "$REF/maxDeltaT/multiValveEngineState.dat.gz"
    moverCase "$WORK/refcouple" engineCase 500 couple
    (cd "$WORK/refcouple" && blockMesh > log.blockMesh 2>&1 &&
        createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed (couple)"; exit 1; }
    gzip -9 -n -c "$WORK/refcouple/$END/polyMesh/points" > "$REF/couple/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $FLUIDFIELDS; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
gunzip -c "$REF/points.gz" > "$WORK/reference/points"

comparePoints() {  # vela-points ref-points tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
def read(p):
    s = open(p).read()
    m = re.search(r"\n(\d+)\s*\n\(", s)
    n = int(m.group(1))
    v = re.findall(r"\(([^()]*)\)", s[m.end() - 1:])[:n]
    return [[float(x) for x in t.split()] for t in v]
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
if len(a) != len(b):
    print("  points: %d, reference %d" % (len(a), len(b))); sys.exit(1)
d = max(abs(x - y) for p, q in zip(a, b) for x, y in zip(p, q))
print("  points: max |diff| = %.3e (domain 1 m)" % d)
sys.exit(0 if d <= tol else 1)
PY
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed for $1"; exit 1; }
    # (OpenFOAM 14's blockMesh points where they differ from Vela's in the
    # last digit: the distance waves amplify that.)
    if [ -f "$1/.meshPoints.gz" ]; then gunzip -c "$1/.meshPoints.gz" > "$1/constant/polyMesh/points"; fi
    if [ -f "$1/.couple" ]; then
        (cd "$1" && "$BUILD/vela" createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1) ||
            { echo "vela createNonConformalCouples failed for $1"; exit 1; }
    fi
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
engineCase "$WORK/case" 500
runVela "$WORK/case"
if comparePoints "$WORK/case/$END/polyMesh/points" "$WORK/reference/points" "$TOL" &&
    python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $FLUIDFIELDS; then
    echo "PASS multiValveEngine piston and valve (fluid)"
else
    echo "FAIL multiValveEngine piston and valve (fluid)"
    fail=1
fi

engineCase "$WORK/control" 505
runVela "$WORK/control"
if comparePoints "$WORK/control/$END/polyMesh/points" "$WORK/reference/points" "$TOL" > /dev/null 2>&1 &&
    python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $FLUIDFIELDS > /dev/null 2>&1; then
    echo "FAIL must-fail control (rpm 500 -> 505) passed"
    fail=1
else
    echo "PASS must-fail control (rpm 500 -> 505)"
fi

rh="$WORK/reference/head/$END"
mkdir -p "$rh"
for f in $FLUIDFIELDS; do gunzip -c "$REF/head/$f.gz" > "$rh/$f"; done
gunzip -c "$REF/head/points.gz" > "$WORK/reference/head/points"
for v in head headControl; do
    if [ "$v" = head ]; then headCase "$WORK/$v" 0.5; else headCase "$WORK/$v" 0.25; fi
    runVela "$WORK/$v"
done
# shellcheck disable=SC2086
if comparePoints "$WORK/head/$END/polyMesh/points" "$WORK/reference/head/points" "$TOL" &&
    python3 "$FIELDS" "$WORK/head/$END" "$rh" "$TOL" $FLUIDFIELDS &&
    grep "^Time = " "$WORK/head/log.vela" | sed 's/$/CAD/' | cmp -s - "$REF/head/times.txt"; then
    echo "PASS cylinder head zone, setTimeStep and moveUpdate zone (fluid)"
else
    echo "FAIL cylinder head zone, setTimeStep and moveUpdate zone (fluid)"
    fail=1
fi
# shellcheck disable=SC2086
if comparePoints "$WORK/headControl/$END/polyMesh/points" "$WORK/reference/head/points" "$TOL" > /dev/null 2>&1 &&
    python3 "$FIELDS" "$WORK/headControl/$END" "$rh" "$TOL" $FLUIDFIELDS > /dev/null 2>&1; then
    echo "FAIL must-fail control (setTimeStep 0.5 -> 0.25 CAD) passed"
    fail=1
else
    echo "PASS must-fail control (setTimeStep 0.5 -> 0.25 CAD)"
fi

rm="$WORK/reference/maxDeltaT/$END"
mkdir -p "$rm"
for f in $FLUIDFIELDS; do gunzip -c "$REF/maxDeltaT/$f.gz" > "$rm/$f"; done
for v in maxDeltaT maxDeltaTControl; do
    if [ "$v" = maxDeltaT ]; then maxDtCase "$WORK/$v" 0.03; else maxDtCase "$WORK/$v" 0.033; fi
    runVela "$WORK/$v"
done
# The steps to 1e-12 (OpenFOAM writes them with 17 digits).
stepsMatch() {  # log reference
    python3 - "$1" "$2" <<'PY'
import sys
a = [float(l.split()[2]) for l in open(sys.argv[1]) if l.startswith("deltaT = ")]
b = [float(l.split()[2]) for l in open(sys.argv[2]) if l.startswith("deltaT = ")]
ok = len(a) == len(b) and all(abs(x - y) <= 1e-12 * abs(y) for x, y in zip(a, b))
print("  time steps: %d, reference %d%s" % (len(a), len(b), "" if ok else " (differ)"))
sys.exit(0 if ok else 1)
PY
}
# shellcheck disable=SC2086
if stepsMatch "$WORK/maxDeltaT/log.vela" "$REF/maxDeltaT/deltaT.txt" &&
    python3 "$FIELDS" "$WORK/maxDeltaT/$END" "$rm" "$TOL" $FLUIDFIELDS; then
    echo "PASS fluidMaxDeltaT time steps (fluid)"
else
    echo "FAIL fluidMaxDeltaT time steps (fluid)"
    fail=1
fi
# multiValveEngineState: the header exactly, a row per step (and the
# start), each value within 1e-9 of its column's largest value.
if python3 - "$WORK/maxDeltaT/postProcessing/multiValveEngineState/60/multiValveEngineState.dat" \
    "$REF/maxDeltaT/multiValveEngineState.dat.gz" <<'PY'; then
import gzip, sys
a = open(sys.argv[1]).read().splitlines()
b = gzip.open(sys.argv[2], "rt").read().splitlines()
ha, hb = [l for l in a if l.startswith("#")], [l for l in b if l.startswith("#")]
ra = [[float(x) for x in l.split()] for l in a if l.strip() and not l.startswith("#")]
rb = [[float(x) for x in l.split()] for l in b if l.strip() and not l.startswith("#")]
ok = ha == hb and len(ra) == len(rb) and all(len(x) == len(y) for x, y in zip(ra, rb))
worst = 0.0
if ok:
    for j in range(len(rb[0])):
        scale = max(abs(r[j]) for r in rb) or 1.0
        worst = max(worst, max(abs(x[j] - y[j]) for x, y in zip(ra, rb)) / scale)
print("  multiValveEngineState: %d rows, reference %d, header %s, max relative difference %.2e"
      % (len(ra), len(rb), "identical" if ha == hb else "differs", worst))
sys.exit(0 if ok and worst <= 1e-9 else 1)
PY
    echo "PASS multiValveEngineState function object"
else
    echo "FAIL multiValveEngineState function object"
    fail=1
fi
if stepsMatch "$WORK/maxDeltaTControl/log.vela" "$REF/maxDeltaT/deltaT.txt" > /dev/null 2>&1; then
    echo "FAIL must-fail control (maxCo 0.03 -> 0.033) passed"
    fail=1
else
    echo "PASS must-fail control (maxCo 0.03 -> 0.033)"
fi

# Mover-only cases: the points.
moverCheck() {  # name dir reference-points label must-fail(0|1)
    if comparePoints "$2/$END/polyMesh/points" "$3" "$TOL" > "$2/compare.log" 2>&1; then
        cat "$2/compare.log"
        if [ "$5" = 1 ]; then echo "FAIL must-fail control ($4) passed"; fail=1; else echo "PASS $4"; fi
    else
        cat "$2/compare.log"
        if [ "$5" = 1 ]; then echo "PASS must-fail control ($4)"; else echo "FAIL $4"; fail=1; fi
    fi
}
mkdir -p "$WORK/reference/of14/head" "$WORK/reference/couple"
gunzip -c "$REF/of14/points.gz" > "$WORK/reference/of14/points"
gunzip -c "$REF/of14/head/points.gz" > "$WORK/reference/of14/head/points"
gunzip -c "$REF/couple/points.gz" > "$WORK/reference/couple/points"
moverCase "$WORK/of14" engineCase 500 of14
moverCase "$WORK/of14head" headCase 0.5 of14
cp "$REF/of14/head/meshPoints.gz" "$WORK/of14head/.meshPoints.gz"
moverCase "$WORK/of14control" engineCase 500
moverCase "$WORK/couple" engineCase 500 couple
moverCase "$WORK/coupleControl" engineCase 505 couple
for c in of14 of14head of14control couple coupleControl; do runVela "$WORK/$c"; done
moverCheck of14 "$WORK/of14" "$WORK/reference/of14/points" "OpenFOAM 14 multiValveEngine distance waves (piston and valve)" 0
moverCheck of14head "$WORK/of14head" "$WORK/reference/of14/head/points" \
    "OpenFOAM 14 multiValveEngine distance waves (cylinderHead zone)" 0
moverCheck of14control "$WORK/of14control" "$WORK/reference/of14/points" "OpenFOAM 14 -> 13 banner" 1
moverCheck couple "$WORK/couple" "$WORK/reference/couple/points" \
    "multiValveEngine with a static non-conformal couple run as cyclicAMI (movingMesh)" 0
moverCheck coupleControl "$WORK/coupleControl" "$WORK/reference/couple/points" "couple rpm 500 -> 505" 1

mkdir -p "$WORK/reference/restart"
gunzip -c "$REF/restart/points.gz" > "$WORK/reference/restart/points"
restartCase "$WORK/restart"
(cd "$WORK/restart" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (restart)"; exit 1; }
cp -a "$WORK/restart" "$WORK/restartControl"
runTo "$WORK/restart" 65 vela
runTo "$WORK/restart" 70 vela
runTo "$WORK/restartControl" 70 vela
if comparePoints "$WORK/restart/$END/polyMesh/points" "$WORK/reference/restart/points" "$TOL"; then
    echo "PASS multiValveEngine restart: zones generated on the restart time's moved points"
else
    echo "FAIL multiValveEngine restart: zones generated on the restart time's moved points"
    fail=1
fi
if comparePoints "$WORK/restartControl/$END/polyMesh/points" "$WORK/reference/restart/points" "$TOL" > /dev/null; then
    echo "FAIL must-fail control (uninterrupted run matches the restart's reference)"
    fail=1
else
    echo "PASS must-fail control (restart: uninterrupted run)"
fi

[ $fail = 0 ] && echo "== foundation multiValveEngine validation: PASS" || echo "== foundation multiValveEngine validation: FAIL"
exit $fail
