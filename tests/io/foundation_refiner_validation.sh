#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's refiner topology changer
# (fvMeshTopoChangers::refiner) in incompressibleVoF against stored
# OpenFOAM 13 results: a 3-D laminar dam break (8x8x2 cells, gravity, the
# OpenFOAM 13 interface compression), refined on alpha.water every step up
# to two levels with one buffer layer, so that cells are refined and
# unrefined as the water column falls. OpenFOAM 13's rules differ from
# v1912's dynamicRefineFvMesh: the candidates are the cells whose own value
# lies in the band (no point averaging), the buffer layers grow before the
# refinement, the first step of a run does not refine, the unrefinement
# keeps the split points next to any marked cell, and the face velocity
# Uf is re-interpolated from the mapped U on the faces the change touched
# (the hexRef8 master faces too), which the flux phi carries. A second
# case closes the box and turns it (a solidBody mover, rotatingMotion, with
# the refiner): the mesh is refined at its moved points, a new point's
# initial position is the inverse of the last motion of its position, and
# the pressure keeps its reference level through the rebuild. A third case
# floats a cube in the open box (a rigidBodyMotion mover, the cube free to
# rise and turn, with the refiner): a new point's initial position comes
# from the body's motion scaled by its weight (OpenFOAM 13's
# rigidBodyMeshMotion::topoChange, three passes of the point-edge distance,
# which stops beyond outerDistance), a kept point keeps its weight, a point
# of zero weight keeps the displacement mapped from its hexRef8 master
# point, the body continues from its state, and the new faces start where
# OpenFOAM's do (their first points name those masters). Fields
# (alpha.water, U, p_rgh, phi) are compared cell by cell matched by position
# (compare_refined.py), after 40 steps (0.04 s); the floating case to 3e-8
# (U differs by about 1e-8 in a few cells next to split faces).
# Must-fail controls: nBufferLayers 1 -> 0 (a different refined mesh), and
# the floating cube's outerDistance 0.05 -> 0.06 (other mesh motion).
# The floating case restarted at 0.02 s against OpenFOAM 13's restart
# (MAKE_REFERENCE_RESTART=1 writes it): the refinement replayed at points0,
# zero-weight points keeping their displacement (control
# VELA_RIGID_BODY_HOLD_READ=0).
# Decomposed restart (where mpirun is present): the static case on a
# 16x16x2 mesh on 2 processors matches the serial run on each processor,
# and restarted at 0.02 s it matches the serial restart (OpenFOAM 13's
# refiner does not refine in a run's first step, so a restart is not the
# uninterrupted run). The refiner picks faces by their order in the whole
# mesh, so a restart must rebuild the whole mesh in the run's order: each
# processor writes its part of it, velaCellAddressing, velaPointAddressing
# and velaFaceAddressing, beside its mesh. Without those files the restart
# rebuilds its own order, says so in a notice and departs at the processor
# boundary (the must-fail control).
# Decomposed with non-conformal couples (two blocks joined by a couple, on
# 2 processors cut across it): each processor refines its own cells, numbering
# the faces as the serial mesh's engine does (the couple's stitch takes that
# order), and writes the same files as the whole mesh on every processor.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (OpenFOAM 13 runs on VelaCFD's blockMesh and setFields output).
# Late in the run: the static case run on to 0.6 s (600 steps, about 480
# refinements and unrefinements while the water column falls, hits the wall
# and sloshes back) against stored OpenFOAM 14 results at 0.6 s, with the
# same refinement history. OpenFOAM 14 against itself with the points moved
# by 1e-12 of their size differs there by U 4e-11, p_rgh 3e-8. MAKE_REFERENCE_LATE=1
# with OpenFOAM 14 sourced rewrites that reference.
#
# Usage: tests/io/foundation_refiner_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_refiner_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_refiner_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRefiner"
COMPARE="$HERE/../solvers/compare_refined.py"
TOL=${VELA_REFINER_TOL:-1e-8}
FLOAT_TOL=${VELA_REFINER_FLOAT_TOL:-3e-8}
TIMES="0.04"
FIELDS="alpha.water U p_rgh phi"
CASES="static moving floating"
MESH="points faces owner neighbour boundary"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal wall-condition atmosphere-condition [body-condition]
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    walls { %s }\n    atmosphere { %s }\n' "$5" "$6"
      if [ -n "${7:-}" ]; then printf '    body { %s }\n' "$7"; fi
      printf '}\n'
    } > "$1"
}

floatingMesh() {  # blockMeshDict: the box with a cube cut out of its middle (26 blocks)
    python3 - <<'EOF'
X, Z, N, NZ = [0, 0.06, 0.10, 0.16], [0, 0.02, 0.06, 0.08], [3, 2, 3], [1, 2, 1]
v = lambda i, j, k: i + 4 * j + 16 * k
blocks, patches = [], {"atmosphere": [], "walls": [], "body": []}
for k in range(3):
    for j in range(3):
        for i in range(3):
            if (i, j, k) == (1, 1, 1):
                continue
            c = [v(i, j, k), v(i + 1, j, k), v(i + 1, j + 1, k), v(i, j + 1, k)]
            c += [p + 16 for p in c]
            blocks.append("hex (%s) (%d %d %d) simpleGrading (1 1 1)" % (" ".join(map(str, c)), N[i], N[j], NZ[k]))
            for d, f in (((-1, 0, 0), (0, 4, 7, 3)), ((1, 0, 0), (1, 2, 6, 5)), ((0, -1, 0), (0, 1, 5, 4)),
                         ((0, 1, 0), (3, 7, 6, 2)), ((0, 0, -1), (0, 3, 2, 1)), ((0, 0, 1), (4, 5, 6, 7))):
                n = (i + d[0], j + d[1], k + d[2])
                name = "body" if n == (1, 1, 1) else None
                if min(n) < 0 or max(n) > 2:
                    name = "atmosphere" if d[1] == 1 else "walls"
                if name:
                    patches[name].append("(%s)" % " ".join(str(c[q]) for q in f))
print("convertToMeters 1;")
print("vertices ( %s );" % " ".join("(%g %g %g)" % (X[i], X[j], Z[k])
                                     for k in range(4) for j in range(4) for i in range(4)))
print("blocks ( %s );" % " ".join(blocks))
print("boundary\n(")
for name, t in (("atmosphere", "patch"), ("walls", "wall"), ("body", "wall")):
    print("    %s { type %s; faces (%s); }" % (name, t, " ".join(patches[name])))
print(");")
EOF
}

setUp() {  # dir nBufferLayers static|moving|floating
    local c=$1 top=patch
    [ "$3" = moving ] && top=wall
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      if [ "$3" = floating ]; then floatingMesh; else cat <<EOF
convertToMeters 1;
vertices ( (0 0 0) (0.16 0 0) (0.16 0.16 0) (0 0.16 0) (0 0 0.04) (0.16 0 0.04) (0.16 0.16 0.04) (0 0.16 0.04) );
blocks ( hex (0 1 2 3 4 5 6 7) (8 8 2) simpleGrading (1 1 1) );
boundary
(
    atmosphere { type $top; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); }
);
EOF
      fi
    } > "$c/system/blockMeshDict"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; }
zones { column { type box; box (-1 -1 -1) (0.061 0.101 1); values { alpha.water 1; } } }
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary controlDict
      cat <<'EOF'
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.04; deltaT 0.001;
writeControl timeStep; writeInterval 20; purgeWrite 0;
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
    div(rhoPhi,U) Gauss upwind;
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
    "alpha.water.*" { nAlphaCorr 2; nAlphaSubCycles 1; MULESCorr yes; nLimiterIter 5;
                      solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
    correctPhi yes;
}
EOF
      if [ "$3" = moving ]; then echo 'PIMPLE { pRefPoint (0.071 0.151 0.011); pRefValue 0; }'; fi
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; echo 'viscosityModel constant; nu 1e-06; rho 1000;'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; echo 'viscosityModel constant; nu 1.48e-05; rho 1;'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } \
        > "$c/constant/g"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary dynamicMeshDict
      if [ "$3" = floating ]; then
          cat <<'EOF'
mover
{
    type motionSolver;
    libs ("librigidBodyMeshMotion.so");
    motionSolver rigidBodyMotion;
    rigidBodyMotionCoeffs
    {
        report on;
        solver { type Newmark; }
        accelerationRelaxation 0.7;
        bodies
        {
            cube
            {
                type cuboid;
                parent root;
                L (0.04 0.04 0.04);
                mass 0.032;
                centreOfMass (0 0 0);
                transform (1 0 0 0 1 0 0 0 1) (0.08 0.08 0.04);
                joint { type composite; joints ( { type Py; } { type Rz; } ); }
                patches (body);
                innerDistance 0.01;
                outerDistance 0.05;
            }
        }
    }
}
EOF
      fi
      if [ "$3" = moving ]; then
          cat <<'EOF'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction rotatingMotion;
    origin (0.08 0.08 0.02);
    axis (0 0 1);
    omega 2;
}
EOF
      fi
      cat <<EOF
topoChanger
{
    type refiner;
    libs ("libfvMeshTopoChangers.so");
    refineInterval 1;
    field alpha.water;
    lowerRefineLevel 0.001;
    upperRefineLevel 0.999;
    nBufferLayers $2;
    maxRefinement 2;
    maxCells 200000;
    dumpLevel false;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    if [ "$3" = floating ]; then
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
            'type pressureInletOutletVelocity; value uniform (0 0 0);' 'type movingWallVelocity; value uniform (0 0 0);'
        field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
            'type prghTotalPressure; p0 uniform 0; value uniform 0;' 'type fixedFluxPressure; value uniform 0;'
        field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
            'type inletOutlet; inletValue uniform 0; value uniform 0;' 'type zeroGradient;'
        field "$c/0/pointDisplacement" pointVectorField '[0 1 0 0 0 0 0]' 'uniform (0 0 0)' \
            'type fixedValue; value uniform (0 0 0);' 'type fixedValue; value uniform (0 0 0);' 'type calculated;'
    elif [ "$3" = moving ]; then
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' \
            'type movingWallVelocity; value uniform (0 0 0);' 'type movingWallVelocity; value uniform (0 0 0);'
        field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
            'type fixedFluxPressure; value uniform 0;'
        field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' 'type zeroGradient;'
    else
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' \
            'type pressureInletOutletVelocity; value uniform (0 0 0);'
        field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'type fixedFluxPressure; value uniform 0;' \
            'type prghTotalPressure; p0 uniform 0; value uniform 0;'
        field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
            'type inletOutlet; inletValue uniform 0; value uniform 0;'
    fi
}

prepare() {  # dir: VelaCFD's mesh and initial alpha
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

coupled() {  # dir: two blocks joined by a non-conformal couple, decomposed (1 2 1)
    setUp "$1" 1 static
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 1;
vertices
(
(0 0 0) (0.08 0 0) (0.08 0.16 0) (0 0.16 0) (0 0 0.04) (0.08 0 0.04) (0.08 0.16 0.04) (0 0.16 0.04)
(0.08 0 0) (0.16 0 0) (0.16 0.16 0) (0.08 0.16 0) (0.08 0 0.04) (0.16 0 0.04) (0.16 0.16 0.04) (0.08 0.16 0.04)
);
blocks ( hex (0 1 2 3 4 5 6 7) (8 16 2) simpleGrading (1 1 1) hex (8 9 10 11 12 13 14 15) (8 12 2) simpleGrading (1 1 1) );
boundary
(
atmosphere { type patch; faces ((3 7 6 2) (11 15 14 10)); }
walls
{
    type wall;
    faces ((0 4 7 3) (1 5 4 0) (0 3 2 1) (4 5 6 7) (10 14 13 9) (9 13 12 8) (8 11 10 9) (12 13 14 15));
}
nonCouple1 { type wall; faces ((1 2 6 5)); }
nonCouple2 { type wall; faces ((8 12 15 11)); }
);
EOF2
    } > "$1/system/blockMeshDict"
    local f
    for f in U p_rgh alpha.water; do
        sed -i 's/^    walls {/    #includeEtc "caseDicts\/setConstraintTypes"\n    "(walls|nonCouple.*)" {/' "$1/0/$f"
    done
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/log.blockMesh"; exit 1; }
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object createNonConformalCouplesDict; }' \
        'fields yes;' 'nonConformalCouples { nonConformalCyclic { patches (nonCouple1 nonCouple2); transform none; } }' \
        > "$1/system/createNonConformalCouplesDict"
    (cd "$1" && "$BUILD/vela" createNonConformalCouples -overwrite > log.createNonConformalCouples 2>&1 &&
        "$BUILD/vela" setFields > log.setFields 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'simpleCoeffs { n (1 2 1); }' > "$1/system/decomposeParDict"
    (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { tail -n 20 "$1/log.decomposePar"; exit 1; }
}
turbulent() {  # dir: kEpsilon with wall functions on the walls and the couple's original patches
    sed -i 's/^simulationType .*/simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs on; }/' \
        "$1/constant/momentumTransport"
    grep -q "simulationType RAS" "$1/constant/momentumTransport" || { echo "turbulent: no simulationType"; exit 1; }
    local w='#includeEtc "caseDicts/setConstraintTypes"\n    "(walls|nonCouple.*)"'
    field "$1/0/k" volScalarField "[0 2 -2 0 0 0 0]" "uniform 1e-4" "type kqRWallFunction; value uniform 1e-4;" \
        "type inletOutlet; inletValue uniform 1e-4; value uniform 1e-4;"
    field "$1/0/epsilon" volScalarField "[0 2 -3 0 0 0 0]" "uniform 1e-5" \
        "type epsilonWallFunction; value uniform 1e-5;" "type inletOutlet; inletValue uniform 1e-5; value uniform 1e-5;"
    field "$1/0/nut" volScalarField "[0 2 -1 0 0 0 0]" "uniform 0" "type nutkWallFunction; value uniform 0;" \
        "type calculated; value uniform 0;"
    local f
    for f in k epsilon nut; do sed -i "s@^    walls {@    $w {@" "$1/0/$f"; done
    python3 - "$1/system/fvSchemes" "$1/system/fvSolution" <<'EOF3'
import re, sys
s = open(sys.argv[1]).read()
s = re.sub(r"divSchemes\s*\{", "divSchemes\n{\n    div(phi,k) Gauss upwind;\n    div(phi,epsilon) Gauss upwind;", s, count=1)
if "wallDist" not in s:
    s += "\nwallDist { method meshWave; }\n"
open(sys.argv[1], "w").write(s)
s = open(sys.argv[2]).read()
assert '"U.*" {' in s
open(sys.argv[2], "w").write(s.replace('"U.*" {', '"(U|k|epsilon).*" {', 1))
EOF3
}

LATE_END=0.6
late() {  # dir: the static case run on to LATE_END, written only at the end
    setUp "$1" 1 static
    sed -i "s/endTime 0.04;/endTime $LATE_END;/; s/writeInterval 20;/writeInterval 600;/" "$1/system/controlDict"
    grep -q "endTime $LATE_END;" "$1/system/controlDict" || { echo "FAIL: late endTime edit"; exit 1; }
    prepare "$1"
}
# The floating case written at 0.02 s and restarted from there to 0.04 s
# (runner: foamRun or VelaCFD). OpenFOAM 13's restart is not its
# uninterrupted run: rho's old level is made lazily on the first step, also
# when the refiner changes the mesh first.
floatRestart() {  # dir runner...
    local d=$1; shift
    setUp "$d" 1 floating
    prepare "$d"
    sed -i "s/endTime 0.04;/endTime 0.02;/" "$d/system/controlDict"
    (cd "$d" && "$@" > log.first 2>&1) || { tail -n 20 "$d/log.first"; exit 1; }
    sed -i "s/endTime 0.02;/endTime 0.04;/; s/startFrom startTime;/startFrom latestTime;/" "$d/system/controlDict"
    grep -q "startFrom latestTime;" "$d/system/controlDict" || { echo "FAIL: restart edit"; exit 1; }
    (cd "$d" && "$@" > log.restart 2>&1) || { tail -n 20 "$d/log.restart"; exit 1; }
}
if [ "${MAKE_REFERENCE_RESTART:-}" = 1 ]; then
    rm -rf "${REF:?}/floatingRestart"; mkdir -p "$REF/floatingRestart/0.04/polyMesh"
    floatRestart "$WORK/ref-floatingRestart" foamRun
    for f in $FIELDS; do gzip -9 -n -c "$WORK/ref-floatingRestart/0.04/$f" > "$REF/floatingRestart/0.04/$f.gz"; done
    for f in $MESH; do gzip -9 -n -c "$WORK/ref-floatingRestart/0.04/polyMesh/$f" > "$REF/floatingRestart/0.04/polyMesh/$f.gz"; done
    echo "restart reference written to $REF/floatingRestart ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE_LATE:-}" = 1 ]; then
    rm -rf "${REF:?}/late"; mkdir -p "$REF/late/$LATE_END/polyMesh"
    late "$WORK/ref-late"
    (cd "$WORK/ref-late" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (late)"; exit 1; }
    for f in $FIELDS; do gzip -9 -n -c "$WORK/ref-late/$LATE_END/$f" > "$REF/late/$LATE_END/$f.gz"; done
    for f in $MESH; do gzip -9 -n -c "$WORK/ref-late/$LATE_END/polyMesh/$f" > "$REF/late/$LATE_END/polyMesh/$f.gz"; done
    grep -E "^(Refined|Unrefined) " "$WORK/ref-late/log.foamRun" > "$REF/late/changes.txt"
    echo "late reference written to $REF/late ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in $CASES; do
        setUp "$WORK/ref-$k" 1 "$k"
        prepare "$WORK/ref-$k"
        (cd "$WORK/ref-$k" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$k/$t/polyMesh"
            for f in $FIELDS; do gzip -9 -n -c "$WORK/ref-$k/$t/$f" > "$REF/$k/$t/$f.gz"; done
            for f in $MESH; do
                src="$WORK/ref-$k/constant/polyMesh/$f"
                for s in $TIMES; do  # the newest written at or before t
                    if [ -f "$WORK/ref-$k/$s/polyMesh/$f" ]; then src="$WORK/ref-$k/$s/polyMesh/$f"; fi
                    if [ "$s" = "$t" ]; then break; fi
                done
                gzip -9 -n -c "$src" > "$REF/$k/$t/polyMesh/$f.gz"
            done
        done
        grep -E "^(Refined|Unrefined) " "$WORK/ref-$k/log.foamRun" > "$REF/$k/changes.txt"
    done
    coupled "$WORK/ref-coupled"
    (cd "$WORK/ref-coupled" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (coupled)"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$REF/coupled/$t/polyMesh"
        for f in $FIELDS; do gzip -9 -n -c "$WORK/ref-coupled/$t/$f" > "$REF/coupled/$t/$f.gz"; done
        for f in $MESH; do
            src="$WORK/ref-coupled/$t/polyMesh/$f"
            [ -f "$src" ] || src="$WORK/ref-coupled/constant/polyMesh/$f"
            gzip -9 -n -c "$src" > "$REF/coupled/$t/polyMesh/$f.gz"
        done
    done
    grep -E "^(Refined|Unrefined) " "$WORK/ref-coupled/log.foamRun" > "$REF/coupled/changes.txt"
    coupled "$WORK/ref-coupled-kEpsilon"
    rm -rf "${WORK:?}"/ref-coupled-kEpsilon/processor*
    turbulent "$WORK/ref-coupled-kEpsilon"
    (cd "$WORK/ref-coupled-kEpsilon" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed (coupled kEpsilon)"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$REF/coupled-kEpsilon/$t/polyMesh"
        for f in $FIELDS k epsilon nut; do gzip -9 -n -c "$WORK/ref-coupled-kEpsilon/$t/$f" > "$REF/coupled-kEpsilon/$t/$f.gz"; done
        for f in $MESH; do
            src="$WORK/ref-coupled-kEpsilon/$t/polyMesh/$f"
            [ -f "$src" ] || src="$WORK/ref-coupled-kEpsilon/constant/polyMesh/$f"
            gzip -9 -n -c "$src" > "$REF/coupled-kEpsilon/$t/polyMesh/$f.gz"
        done
    done
    grep -E "^(Refined|Unrefined) " "$WORK/ref-coupled-kEpsilon/log.foamRun" > "$REF/coupled-kEpsilon/changes.txt"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
}

compareAll() {  # dir reference [tolerance]
    local t ok=0
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$2" "$t" "$1" "$t" "${3:-$TOL}" $FIELDS || ok=1
    done
    return $ok
}

fail=0
for k in $CASES; do
    r="$WORK/reference-$k"
    rm -rf "$r"; mkdir -p "$r/constant"
    for t in $TIMES; do
        mkdir -p "$r/$t/polyMesh"
        for f in $FIELDS; do gunzip -c "$REF/$k/$t/$f.gz" > "$r/$t/$f"; done
        for f in $MESH; do gunzip -c "$REF/$k/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
    done
    setUp "$WORK/case-$k" 1 "$k"
    prepare "$WORK/case-$k"
    runVela "$WORK/case-$k"
    grep -E "^(Refined|Unrefined) " "$WORK/case-$k/log.vela" > "$WORK/case-$k/changes.txt" || true
    if ! cmp -s "$REF/$k/changes.txt" "$WORK/case-$k/changes.txt"; then
        echo "  $k: refinement history differs from OpenFOAM 13's:"
        diff "$REF/$k/changes.txt" "$WORK/case-$k/changes.txt" | head -n 10
        fail=1
    fi
    grep -q "Unrefined" "$REF/$k/changes.txt" || { echo "  $k: the reference has no unrefinement"; fail=1; }
    tol=$TOL
    [ "$k" = floating ] && tol=$FLOAT_TOL
    if compareAll "$WORK/case-$k" "$r" "$tol"; then
        echo "PASS refiner dam break, $k ($(wc -l < "$REF/$k/changes.txt") mesh changes)"
    else
        echo "FAIL refiner dam break, $k"; fail=1
    fi
done

# The floating case restarted at 0.02 s (a mover with the refiner): the
# refinement is replayed at the initial points (points0), the body continues
# from its state, and points of zero weight keep the displacement read
# (points the refiner added while they moved are not at their points0).
r="$WORK/reference-floatingRestart"
rm -rf "$r"; mkdir -p "$r/0.04/polyMesh"
for f in $FIELDS; do gunzip -c "$REF/floatingRestart/0.04/$f.gz" > "$r/0.04/$f"; done
for f in $MESH; do gunzip -c "$REF/floatingRestart/0.04/polyMesh/$f.gz" > "$r/0.04/polyMesh/$f"; done
floatRestart "$WORK/floating-restart" "$BUILD/vela" -strict
# shellcheck disable=SC2086
if python3 "$COMPARE" "$r" 0.04 "$WORK/floating-restart" 0.04 "$FLOAT_TOL" $FIELDS; then
    echo "PASS refiner dam break, floating, restarted at 0.02 s"
else
    echo "FAIL refiner dam break, floating, restarted at 0.02 s"; fail=1
fi
VELA_RIGID_BODY_HOLD_READ=0 floatRestart "$WORK/control-floating-restart" "$BUILD/vela" -strict
# shellcheck disable=SC2086
if python3 "$COMPARE" "$r" 0.04 "$WORK/control-floating-restart" 0.04 "$FLOAT_TOL" $FIELDS \
    > "$WORK/control-floating-restart/compare.log" 2>&1; then
    cat "$WORK/control-floating-restart/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the displacement of zero-weight points"; fail=1
else
    echo "PASS must-fail control (restart: points of zero weight back at points0)"
fi

# correctPhi no: OpenFOAM 13 corrects the flux after every topology change
# anyway (correctPhi || mesh.topoChanged()) and keeps rAU, so its result is
# the static case's, bit for bit.
setUp "$WORK/static-nocorrectphi" 1 static
sed -i 's/correctPhi yes;/correctPhi no;/' "$WORK/static-nocorrectphi/system/fvSolution"
grep -q "correctPhi no;" "$WORK/static-nocorrectphi/system/fvSolution" || { echo "FAIL: correctPhi edit"; exit 1; }
prepare "$WORK/static-nocorrectphi"
runVela "$WORK/static-nocorrectphi"
if compareAll "$WORK/static-nocorrectphi" "$WORK/reference-static"; then
    echo "PASS refiner dam break, correctPhi no = OpenFOAM 13 (which corrects after a change anyway)"
else
    echo "FAIL refiner dam break, correctPhi no"; fail=1
fi

# Serial with the couple: after a change OpenFOAM 13's stitcher re-interpolates
# the face velocity Uf of the stitched faces from U. Must-fail control: the
# stitched faces keep their mapped Uf (VELA_REFINER_STITCHED_UF=mapped).
r="$WORK/reference-coupled"
rm -rf "$r"; mkdir -p "$r/constant"
for t in $TIMES; do
    mkdir -p "$r/$t/polyMesh"
    for f in $FIELDS; do gunzip -c "$REF/coupled/$t/$f.gz" > "$r/$t/$f"; done
    for f in $MESH; do gunzip -c "$REF/coupled/$t/polyMesh/$f.gz" > "$r/$t/polyMesh/$f"; done
done
coupled "$WORK/serial-coupled"
rm -rf "${WORK:?}"/serial-coupled/processor*  # a serial run
runVela "$WORK/serial-coupled"
grep -E "^(Refined|Unrefined) " "$WORK/serial-coupled/log.vela" > "$WORK/serial-coupled/changes.txt" || true
if ! cmp -s "$REF/coupled/changes.txt" "$WORK/serial-coupled/changes.txt"; then
    echo "  coupled: refinement history differs from OpenFOAM 13's"; fail=1
fi
if compareAll "$WORK/serial-coupled" "$r"; then
    echo "PASS refiner with a non-conformal couple, serial = OpenFOAM 13 ($(wc -l < "$REF/coupled/changes.txt") mesh changes)"
else
    echo "FAIL refiner with a non-conformal couple, serial"; fail=1
fi
coupled "$WORK/serial-coupled-control"
rm -rf "${WORK:?}"/serial-coupled-control/processor*  # a serial run
VELA_REFINER_STITCHED_UF=mapped runVela "$WORK/serial-coupled-control"
if compareAll "$WORK/serial-coupled-control" "$r" > "$WORK/serial-coupled-control/compare.log" 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the stitched faces' Uf"; fail=1
else
    echo "PASS must-fail control (stitched faces keep their mapped Uf: differs)"
fi

# kEpsilon with the couple: a solver rebuilt after a change keeps the mapped
# old level of epsilon, as OpenFOAM 13 (whose start-of-run rule, the first
# old level made after the wall functions, does not apply again). Must-fail
# control: the rule replayed after each change (VELA_REBUILT_WALL_OLD_TIME=1).
rk="$WORK/reference-coupled-kEpsilon"
rm -rf "$rk"; mkdir -p "$rk/constant"
for t in $TIMES; do
    mkdir -p "$rk/$t/polyMesh"
    for f in $FIELDS k epsilon nut; do gunzip -c "$REF/coupled-kEpsilon/$t/$f.gz" > "$rk/$t/$f"; done
    for f in $MESH; do gunzip -c "$REF/coupled-kEpsilon/$t/polyMesh/$f.gz" > "$rk/$t/polyMesh/$f"; done
done
compareTurbulent() {  # dir
    local t ok=0
    for t in $TIMES; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$rk" "$t" "$1" "$t" "$TOL" $FIELDS k epsilon nut || ok=1
    done
    return $ok
}
for v in "" control; do
    d="$WORK/serial-coupled-kEpsilon${v:+-$v}"
    coupled "$d"
    rm -rf "${d:?}"/processor*  # a serial run
    turbulent "$d"
    if [ -z "$v" ]; then
        runVela "$d"
        grep -E "^(Refined|Unrefined) " "$d/log.vela" > "$d/changes.txt" || true
        cmp -s "$REF/coupled-kEpsilon/changes.txt" "$d/changes.txt" ||
            { echo "  coupled kEpsilon: refinement history differs from OpenFOAM 13's"; fail=1; }
        if compareTurbulent "$d"; then
            echo "PASS refiner with a couple and kEpsilon wall functions, serial = OpenFOAM 13 ($(wc -l < "$REF/coupled-kEpsilon/changes.txt") mesh changes)"
        else
            echo "FAIL refiner with a couple and kEpsilon wall functions, serial"; fail=1
        fi
    else
        VELA_REBUILT_WALL_OLD_TIME=1 runVela "$d"
        if compareTurbulent "$d" > "$d/compare.log" 2>&1; then
            echo "must-fail control PASSED: the comparison cannot see epsilon's old level after a change"; fail=1
        else
            echo "PASS must-fail control (start-of-run old level of epsilon after each change: differs)"
        fi
    fi
done

setUp "$WORK/control" 0 static
prepare "$WORK/control"
runVela "$WORK/control"
if compareAll "$WORK/control" "$WORK/reference-static" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the buffer layers"; fail=1
else
    echo "PASS must-fail control (nBufferLayers 1 -> 0)"
fi

setUp "$WORK/control-floating" 1 floating
sed -i 's/outerDistance 0.05;/outerDistance 0.06;/' "$WORK/control-floating/constant/dynamicMeshDict"
grep -q "outerDistance 0.06;" "$WORK/control-floating/constant/dynamicMeshDict"
prepare "$WORK/control-floating"
runVela "$WORK/control-floating"
if compareAll "$WORK/control-floating" "$WORK/reference-floating" "$FLOAT_TOL" > "$WORK/control-floating/compare.log" 2>&1; then
    cat "$WORK/control-floating/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the body's mesh motion"; fail=1
else
    echo "PASS must-fail control (outerDistance 0.05 -> 0.06)"
fi

if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    # The static case on a finer mesh (16x16x2), whose refined cells meet
    # the processor boundary where the face order decides the refinement.
    fineRestart() {  # dir
        setUp "$1" 1 static
        sed -i 's/(8 8 2) simpleGrading/(16 16 2) simpleGrading/' "$1/system/blockMeshDict"
        grep -q "(16 16 2) simpleGrading" "$1/system/blockMeshDict"
        prepare "$1"
    }
    restartFrom() {  # from-dir dir [processors]: the meshes and fields at 0.02 s
        rm -rf "$2"; mkdir -p "$2"
        cp -r "$1/constant" "$1/system" "$2/"
        if [ -n "${3:-}" ]; then
            for p in 0 1; do
                mkdir -p "$2/processor$p"
                cp -r "$1/processor$p/constant" "$1/processor$p/0.02" "$2/processor$p/"
            done
        else
            cp -r "$1/0.02" "$2/"
        fi
        sed -i 's/^startFrom startTime;/startFrom latestTime;/' "$2/system/controlDict"
        grep -q "startFrom latestTime;" "$2/system/controlDict"
    }
    runParRestart() {  # dir [vela options]
        local d=$1; shift
        # shellcheck disable=SC2086
        (cd "$d" && $MPIRUN -np 2 "$BUILD/vela" -parallel "$@" > log.vela 2>&1) || { tail -n 20 "$d/log.vela"; exit 1; }
    }
    compareProcs() {  # dir serial-dir: each processor against the serial run, at 0.04 s
        local p ok=0
        for p in 0 1; do
            # shellcheck disable=SC2086
            python3 "$COMPARE" --part "$1/processor$p" 0.04 "$2" 0.04 "$TOL" $FIELDS || ok=1
        done
        return $ok
    }
    fineRestart "$WORK/serial"
    runVela "$WORK/serial"
    restartFrom "$WORK/serial" "$WORK/serial-restart"
    runVela "$WORK/serial-restart"
    fineRestart "$WORK/par"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'simpleCoeffs { n (2 1 1); }' > "$WORK/par/system/decomposeParDict"
    (cd "$WORK/par" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { tail -n 20 "$WORK/par/log.decomposePar"; exit 1; }
    cp -a "$WORK/par" "$WORK/par-whole"
    runParRestart "$WORK/par" -strict
    VELA_LOCAL_REFINER=0 runParRestart "$WORK/par-whole" -strict
    # Each processor refining its own cells writes its cells' serial labels;
    # the whole mesh on every processor writes its whole-mesh order too.
    [ -f "$WORK/par/processor0/0.02/polyMesh/velaCellAddressing" ] &&
        [ ! -f "$WORK/par/processor0/0.02/polyMesh/velaFaceAddressing" ] ||
        { echo "FAIL decomposed refiner: velaCellAddressing alone not written"; fail=1; }
    [ -f "$WORK/par-whole/processor0/0.02/polyMesh/velaFaceAddressing" ] ||
        { echo "FAIL decomposed refiner (whole mesh): no velaFaceAddressing written"; fail=1; }
    if compareProcs "$WORK/par" "$WORK/serial"; then
        echo "PASS refiner dam break (16x16x2) on 2 processors = serial"
    else
        echo "FAIL refiner dam break (16x16x2) on 2 processors"; fail=1
    fi
    restartFrom "$WORK/par" "$WORK/par-restart" processors
    runParRestart "$WORK/par-restart" -strict
    if compareProcs "$WORK/par-restart" "$WORK/serial-restart"; then
        echo "PASS decomposed refiner restart at 0.02 s = the serial restart"
    else
        echo "FAIL decomposed refiner restart at 0.02 s"; fail=1
    fi
    # The whole-mesh restart (VELA_LOCAL_REFINER=0) from its own run gives
    # the same files, byte for byte.
    restartFrom "$WORK/par-whole" "$WORK/par-whole-restart" processors
    VELA_LOCAL_REFINER=0 runParRestart "$WORK/par-whole-restart" -strict
    same=0 n=0
    for p in 0 1; do
        for f in $(cd "$WORK/par-restart/processor$p/0.04" && find . -type f ! -name refinementHistory ! -name 'vela*Addressing' | sort); do
            cmp -s "$WORK/par-restart/processor$p/0.04/$f" "$WORK/par-whole-restart/processor$p/0.04/$f" ||
                { echo "  differs: processor$p/0.04/$f"; same=1; break 2; }
            n=$((n + 1))
        done
    done
    if [ "$same" = 0 ] && [ "$n" -gt 0 ]; then
        echo "PASS decomposed refiner restart, each processor refining its own cells = the whole mesh ($n files)"
    else
        echo "FAIL decomposed refiner restart: per-processor refinement differs from the whole-mesh one"; fail=1
    fi
    restartFrom "$WORK/par" "$WORK/par-fallback" processors
    rm "$WORK"/par-fallback/processor*/0.02/polyMesh/vela*Addressing
    runParRestart "$WORK/par-fallback"
    if ! grep -q "velaFaceAddressing" "$WORK/par-fallback/log.vela"; then
        echo "FAIL decomposed refiner restart without the addressing: no notice"; fail=1
    elif compareProcs "$WORK/par-fallback" "$WORK/serial-restart" > "$WORK/par-fallback/compare.log" 2>&1; then
        cat "$WORK/par-fallback/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the restart's face order"; fail=1
    else
        echo "PASS must-fail control (restart without the run's face order: notice, and it departs)"
    fi
    # Decomposed: the static case on a 16x16x2 mesh, whose refined cells
    # meet the processor boundary, on 2 processors. Each processor refines
    # its own cells (in the serial mesh's face order, from the serial cell
    # labels it keeps) and writes the same fields and meshes, byte for byte,
    # as the refinement of the whole mesh on every processor
    # (VELA_LOCAL_REFINER=0); both match the serial run.
    fine() {  # dir static|moving [processors]
        local np=${3:-2}
        setUp "$1" 1 "$2"
        sed -i 's/(8 8 2) simpleGrading/(16 16 2) simpleGrading/' "$1/system/blockMeshDict"
        grep -q "(16 16 2) simpleGrading" "$1/system/blockMeshDict"
        prepare "$1"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            "numberOfSubdomains $np;" 'method simple;' "simpleCoeffs { n ($np 1 1); }" > "$1/system/decomposeParDict"
        (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { tail -n 20 "$1/log.decomposePar"; exit 1; }
    }
    runPar() {  # dir [processors]
        (cd "$1" && $MPIRUN -np "${2:-2}" "$BUILD/vela" -parallel -strict > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
    }
    sameFiles() {  # dir dir: every file of every processor at 0.04 s but refinementHistory
        local p f n=0
        for p in $(cd "$1" && ls -d processor* | sed 's/processor//'); do
            for f in $(cd "$1/processor$p/0.04" && find . -type f ! -name refinementHistory | sort); do
                cmp -s "$1/processor$p/0.04/$f" "$2/processor$p/0.04/$f" || { echo "  differs: processor$p/0.04/$f"; return 1; }
                n=$((n + 1))
            done
        done
        echo "  $n files identical"
    }
    for kind in static moving; do
        fine "$WORK/serial-$kind" $kind
        rm -rf "$WORK"/serial-"$kind"/processor*
        runVela "$WORK/serial-$kind"
        fine "$WORK/par-local-$kind" $kind
        runPar "$WORK/par-local-$kind"
        fine "$WORK/par-whole-$kind" $kind
        VELA_LOCAL_REFINER=0 runPar "$WORK/par-whole-$kind"
        if sameFiles "$WORK/par-local-$kind" "$WORK/par-whole-$kind"; then
            echo "PASS refiner ($kind) on 2 processors: each refining its own cells = the whole mesh on every processor"
        else
            echo "FAIL refiner ($kind) on 2 processors: per-processor refinement differs from the whole-mesh one"; fail=1
        fi
        # (The moving case to 1e-6: one processor holds only a trace of
        # water, alpha below 5e-7, which differs from serial at 2e-14.)
        ok=0 tol=$TOL
        [ "$kind" = moving ] && tol=1e-6
        for p in 0 1; do
            # shellcheck disable=SC2086
            python3 "$COMPARE" --part "$WORK/par-local-$kind/processor$p" 0.04 "$WORK/serial-$kind" 0.04 "$tol" $FIELDS || ok=1
        done
        [ "$ok" = 0 ] && echo "PASS refiner ($kind) on 2 processors = serial" ||
            { echo "FAIL refiner ($kind) on 2 processors vs serial"; fail=1; }
    done
    # The static case on 3 processors (cut in x into three slabs, so the
    # middle processor meets two others): each refining its own cells = the
    # whole mesh on every processor, and = serial (to 1e-5: the third
    # processor holds only a trace of water, alpha below 2e-8, 5e-14 off).
    fine "$WORK/par-local-static3" static 3
    runPar "$WORK/par-local-static3" 3
    fine "$WORK/par-whole-static3" static 3
    VELA_LOCAL_REFINER=0 runPar "$WORK/par-whole-static3" 3
    if sameFiles "$WORK/par-local-static3" "$WORK/par-whole-static3"; then
        echo "PASS refiner (static) on 3 processors: each refining its own cells = the whole mesh on every processor"
    else
        echo "FAIL refiner (static) on 3 processors: per-processor refinement differs from the whole-mesh one"; fail=1
    fi
    ok=0
    for p in 0 1 2; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" --part "$WORK/par-local-static3/processor$p" 0.04 "$WORK/serial-static" 0.04 1e-5 $FIELDS || ok=1
    done
    [ "$ok" = 0 ] && echo "PASS refiner (static) on 3 processors = serial" ||
        { echo "FAIL refiner (static) on 3 processors vs serial"; fail=1; }
    # Non-conformal couples: the box in two blocks, 8 x 16 and 8 x 12 cells,
    # joined by a couple at x = 0.08 m, on 2 processors cut across it. The
    # couple's stitch takes the serial mesh's face order, so each processor
    # numbers its refined faces as the serial mesh's engine does; it writes
    # the same files as the whole mesh on every processor. Must-fail
    # control: the couple patch faces in the reverse order
    # (VELA_REFINER_COUPLE_ORDER=reversed).
    coupled "$WORK/par-local-coupled"
    runPar "$WORK/par-local-coupled"
    coupled "$WORK/par-whole-coupled"
    VELA_LOCAL_REFINER=0 runPar "$WORK/par-whole-coupled"
    [ -f "$WORK/par-local-coupled/processor0/0.04/polyMesh/velaFaceAddressing" ] &&
        { echo "FAIL refiner with couples on 2 processors: refined the whole mesh"; fail=1; }
    nearCouple=$(grep -c "Refined from" "$WORK/par-local-coupled/log.vela" || true)
    if sameFiles "$WORK/par-local-coupled" "$WORK/par-whole-coupled"; then
        echo "PASS refiner with couples on 2 processors ($nearCouple refinements): each refining its own cells = the whole mesh on every processor"
    else
        echo "FAIL refiner with couples on 2 processors: per-processor refinement differs from the whole-mesh one"; fail=1
    fi
    partOk=0
    for p in 0 1; do
        # shellcheck disable=SC2086
        python3 "$COMPARE" --part "$WORK/par-local-coupled/processor$p" "$TIMES" "$WORK/reference-coupled" "$TIMES" \
            "$TOL" $FIELDS > "$WORK/par-local-coupled/compare$p.log" 2>&1 || partOk=1
    done
    if [ "$partOk" = 0 ]; then
        echo "PASS refiner with couples on 2 processors = OpenFOAM 13 serial"
    else
        echo "FAIL refiner with couples on 2 processors differs from OpenFOAM 13 serial"; cat "$WORK"/par-local-coupled/compare*.log; fail=1
    fi
    coupled "$WORK/par-control-coupled"
    VELA_REFINER_COUPLE_ORDER=reversed runPar "$WORK/par-control-coupled"
    if sameFiles "$WORK/par-control-coupled" "$WORK/par-whole-coupled" > /dev/null; then
        echo "must-fail control PASSED: the comparison cannot see the couple patches' face order"; fail=1
    else
        echo "PASS must-fail control (couple patch faces in the reverse order: differs)"
    fi
    fine "$WORK/par-control" static
    VELA_REFINER_SERIAL_ORDER=0 runPar "$WORK/par-control"
    if sameFiles "$WORK/par-control" "$WORK/par-whole-static" > /dev/null; then
        echo "must-fail control PASSED: the comparison cannot see the serial face order"; fail=1
    else
        echo "PASS must-fail control (each processor in its own face order: differs)"
    fi
else
    echo "SKIP decomposed refiner: no mpirun"
fi

# Late in the run, against OpenFOAM 14 (see the header).
r="$WORK/reference-late"
rm -rf "$r"; mkdir -p "$r/constant" "$r/$LATE_END/polyMesh"
for f in $FIELDS; do gunzip -c "$REF/late/$LATE_END/$f.gz" > "$r/$LATE_END/$f"; done
for f in $MESH; do gunzip -c "$REF/late/$LATE_END/polyMesh/$f.gz" > "$r/$LATE_END/polyMesh/$f"; done
late "$WORK/case-late"
runVela "$WORK/case-late"
grep -E "^(Refined|Unrefined) " "$WORK/case-late/log.vela" > "$WORK/case-late/changes.txt" || true
if ! cmp -s "$REF/late/changes.txt" "$WORK/case-late/changes.txt"; then
    echo "  late: refinement history differs from OpenFOAM 14's:"
    diff "$REF/late/changes.txt" "$WORK/case-late/changes.txt" | head -n 10
    fail=1
fi
# shellcheck disable=SC2086
if python3 "$COMPARE" "$r" "$LATE_END" "$WORK/case-late" "$LATE_END" "$TOL" $FIELDS; then
    echo "PASS refiner dam break late in the run, 0.6 s = OpenFOAM 14 ($(wc -l < "$REF/late/changes.txt") mesh changes)"
else
    echo "FAIL refiner dam break late in the run (0.6 s)"; fail=1
fi

[ "$fail" = 0 ] && echo "== foundation refiner validation: PASS" ||
    { echo "== foundation refiner validation: FAIL"; exit 1; }
