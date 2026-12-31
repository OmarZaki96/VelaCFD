#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleVoF with a flow-driven
# rigid body (rigidBodyMotion mover) and the rigidBodyForces function
# object, after the DTCHullMoving tutorial (the hull heaves and pitches on a
# composite Pz + Ry joint, damped by linearDamper and
# sphericalAngularDamper restraints, with moveMeshOuterCorrectors,
# correctPhi and cached grad(U)). OpenFOAM v1912, which CI installs, runs
# no Foundation cases, so the case is compared with results OpenFOAM 13's
# foamRun computed for it, stored gzipped in
# tests/multiphase/data/foundationRigidBodyVoF.
#
# Case: a 2-D tank (x-z, 2 m x 1 m, 0.05 m cells, 768 cells) half full of
# water with a 0.4 m x 0.2 m box floating in the free surface, lighter than
# the water it displaces and with its centre of mass off centre, so it rises
# and pitches. 10 time steps of 1 ms.
# Compared: U, p_rgh, alpha.water and the point displacement at the end,
# the rigidBodyForces file (CofR = the body origin, and the pressure and
# viscous forces and moments) and the rigidBodyState file (origin,
# orientation, velocity and angular velocity, in degrees) of every step.
# Must-fail control: the body 1% heavier against the reference must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, setFields, foamRun)
# rewrites the stored reference.
#
# Usage: tests/multiphase/foundation_rigid_body_vof_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_rigid_body_vof_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_rigid_body_vof_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRigidBodyVoF"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_RBVOF_TOL:-1e-9}
END=0.01
COMPARED="U p_rgh alpha.water pointDisplacement"
FORCES=postProcessing/rigidBodyForces/0/rigidBodyForces.dat
STATE=postProcessing/rigidBodyState/0/hull.dat
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# Vertex index of (i, k, j): x = 0 0.8 1.2 2, z = 0 0.4 0.6 1, y = 0 0.1.
v() { echo $(($3 * 16 + $2 * 4 + $1)); }
hexOf() {  # i k nx nz
    local i=$1 k=$2
    echo "hex ($(v $i $k 0) $(v $((i + 1)) $k 0) $(v $((i + 1)) $k 1) $(v $i $k 1)" \
        "$(v $i $((k + 1)) 0) $(v $((i + 1)) $((k + 1)) 0) $(v $((i + 1)) $((k + 1)) 1) $(v $i $((k + 1)) 1)) ($3 1 $4) simpleGrading (1 1 1)"
}
# Boundary faces of block (i, k), outward.
faceZp() { echo "($(v $1 $(($2 + 1)) 0) $(v $(($1 + 1)) $(($2 + 1)) 0) $(v $(($1 + 1)) $(($2 + 1)) 1) $(v $1 $(($2 + 1)) 1))"; }
faceZm() { echo "($(v $1 $2 0) $(v $1 $2 1) $(v $(($1 + 1)) $2 1) $(v $(($1 + 1)) $2 0))"; }
faceXm() { echo "($(v $1 $2 0) $(v $1 $(($2 + 1)) 0) $(v $1 $(($2 + 1)) 1) $(v $1 $2 1))"; }
faceXp() { echo "($(v $(($1 + 1)) $2 0) $(v $(($1 + 1)) $2 1) $(v $(($1 + 1)) $(($2 + 1)) 1) $(v $(($1 + 1)) $(($2 + 1)) 0))"; }
faceYm() { echo "($(v $1 $2 0) $(v $(($1 + 1)) $2 0) $(v $(($1 + 1)) $(($2 + 1)) 0) $(v $1 $(($2 + 1)) 0))"; }
faceYp() { echo "($(v $1 $2 1) $(v $1 $(($2 + 1)) 1) $(v $(($1 + 1)) $(($2 + 1)) 1) $(v $(($1 + 1)) $2 1))"; }

BLOCKS="0,0 1,0 2,0 0,1 2,1 0,2 1,2 2,2"

blockMeshDict() {
    header dictionary blockMeshDict
    echo "convertToMeters 1;"
    echo "vertices ("
    local xs=(0 0.8 1.2 2) zs=(0 0.4 0.6 1) ys=(0 0.1)
    for j in 0 1; do for k in 0 1 2 3; do for i in 0 1 2 3; do
        echo "    (${xs[$i]} ${ys[$j]} ${zs[$k]})"
    done; done; done
    echo ");"
    echo "blocks ("
    local nx=(16 8 16) nz=(8 4 8) b i k
    for b in $BLOCKS; do i=${b%,*}; k=${b#*,}; echo "    $(hexOf "$i" "$k" "${nx[$i]}" "${nz[$k]}")"; done
    echo ");"
    echo "boundary ("
    echo "    atmosphere { type patch; faces ($(faceZp 0 2) $(faceZp 1 2) $(faceZp 2 2)); }"
    echo "    walls { type wall; faces ($(faceZm 0 0) $(faceZm 1 0) $(faceZm 2 0)" \
        "$(faceXm 0 0) $(faceXm 0 1) $(faceXm 0 2) $(faceXp 2 0) $(faceXp 2 1) $(faceXp 2 2)); }"
    echo "    hull { type wall; faces ($(faceZp 1 0) $(faceZm 1 2) $(faceXp 0 1) $(faceXm 2 1)); }"
    if [ "$FB" = empty ]; then
        echo "    frontAndBack { type empty; faces ("
        for b in $BLOCKS; do i=${b%,*}; k=${b#*,}; echo "        $(faceYm "$i" "$k") $(faceYp "$i" "$k")"; done
        echo "    ); }"
    else
        # A symmetry plane must be planar: one per side.
        echo "    frontAndBack0 { type $FB; faces ("
        for b in $BLOCKS; do i=${b%,*}; k=${b#*,}; echo "        $(faceYm "$i" "$k")"; done
        echo "    ); }"
        echo "    frontAndBack1 { type $FB; faces ("
        for b in $BLOCKS; do i=${b%,*}; k=${b#*,}; echo "        $(faceYp "$i" "$k")"; done
        echo "    ); }"
    fi
    echo ");"
}

makeCase() {  # dir mass
    local c=$1 mass=$2
    mkdir -p "$c/0" "$c/constant" "$c/system"
    blockMeshDict > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleVoF;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 10;
writeFormat ascii; writePrecision 15; writeCompression off; timeFormat general; timePrecision 6;
adjustTimeStep no; maxCo 0.5; maxAlphaCo 0.5; maxDeltaT 1;
functions
{
    rigidBodyForces
    {
        type rigidBodyForces; libs ("librigidBodyForces.so");
        body hull; patches (hull); log on; writeControl timeStep; writeInterval 1;
    }
    rigidBodyState
    {
        type rigidBodyState; libs ("librigidBodyState.so");
        angleUnits [deg]; angularVelocityUnits [deg/s];
    }
}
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
    "alpha.water.*"
    {
        nCorrectors 3; nSubCycles 1; MULESCorr yes; alphaApplyPrevCorr yes;
        MULES { nIter 1; }
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; minIter 1;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    p_rghFinal { $p_rgh; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; nSweeps 1; tolerance 1e-14; relTol 0; minIter 1; }
}
PIMPLE
{
    momentumPredictor no; nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    correctPhi yes; moveMeshOuterCorrectors yes; transportCorrectionFinal yes;
}
relaxationFactors { equations { ".*" 1; } }
cache { grad(U); }
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues { alpha.water 0; }
zones { cells { type box; box (-999 -999 -999) (999 999 0.5); values { alpha.water 1; } } }
EOF
    } > "$c/system/setFieldsDict"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport"
    { header dictionary phaseProperties
      echo "phases (water air); sigma 0;"
    } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water
      echo "viscosityModel constant; nu 1.09e-06; rho 998.8;"
    } > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air
      echo "viscosityModel constant; nu 1.48e-05; rho 1;"
    } > "$c/constant/physicalProperties.air"
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver;
    libs ("librigidBodyMeshMotion.so");
    motionSolver rigidBodyMotion;
    report on;
    solver { type Newmark; }
    accelerationRelaxation 0.4;
    bodies
    {
        hull
        {
            type rigidBody;
            parent root;
            centreOfMass (0.02 0 0);
            mass $mass;
            inertia (0.05 0 0 0.05 0 0.05);
            // Tilted, with the rounded rotation of the planingHullW3 tutorial
            // (not orthogonal by 3e-11): OpenFOAM moves points by its quaternion.
            transform (0.9981507467 0 0.06078722637 0 1 0 -0.06078722637 0 0.9981507467) (1 0.05 0.5);
            joint { type composite; joints ({ type Pz; } { type Ry; }); }
            patches (hull);
            innerDistance 0.1;
            outerDistance 0.35;
        }
    }
    restraints
    {
        translationDamper { type linearDamper; body hull; coeff 5; }
        rotationDamper { type sphericalAngularDamper; body hull; coeff 0.5; }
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
    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }
    walls { type noSlip; }
    hull { type movingWallVelocity; value uniform (0 0 0); }
    frontAndBack { type $FB; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p_rgh
      cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    atmosphere { type prghTotalPressure; p0 uniform 0; }
    walls { type fixedFluxPressure; value uniform 0; }
    hull { type fixedFluxPressure; value uniform 0; }
    frontAndBack { type $FB; }
}
EOF
    } > "$c/0/p_rgh"
    { header volScalarField alpha.water
      cat <<'EOF'
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }
    walls { type zeroGradient; }
    hull { type zeroGradient; }
    frontAndBack { type $FB; }
}
EOF
    } > "$c/0/alpha.water"
    { header pointVectorField pointDisplacement
      cat <<'EOF'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    atmosphere { type fixedValue; value uniform (0 0 0); }
    walls { type fixedValue; value uniform (0 0 0); }
    hull { type calculated; }
    frontAndBack { type $FB; }
}
EOF
    } > "$c/0/pointDisplacement"
    # (The field files above are written verbatim.)
    sed -i "s/\$FB/$FB/g" "$c"/0/*
    [ "$FB" = empty ] || sed -i 's/^\( *\)frontAndBack {/\1"frontAndBack.*" {/' "$c"/0/*
}

MASS=3
FB=empty

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    # The 2-D tank, and the same with symmetry planes instead of the empty
    # front and back (a one-cell 3-D case, run decomposed below).
    rm -rf "${REF:?}"; mkdir -p "$REF/symmetry"
    for FB in empty symmetryPlane; do
        c=$WORK/floatingBox-$FB
        r=$REF; [ "$FB" = empty ] || r=$REF/symmetry
        rm -rf "${c:?}"; makeCase "$c" "$MASS"
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed"; exit 1; }
        for f in $COMPARED; do gzip -9 -c "$c/$END/$f" > "$r/$f.gz"; done
        cp "$c/$FORCES" "$r/rigidBodyForces.dat"
        cp "$c/$STATE" "$r/rigidBodyState.dat"
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

refDir() {  # [reference] an unpacked copy of the reference
    local d=$WORK/ref r=${1:-$REF}
    rm -rf "${d:?}"; mkdir -p "$d"
    for f in $COMPARED; do gunzip -c "$r/$f.gz" > "$d/$f"; done
    echo "$d"
}

# The rows of a function object table (numbers only), relative to the
# largest magnitude of each group of three columns after the time; with
# headers, the comment lines must be identical too.
tableCompare() {  # label vela-file ref-file [headers]
    python3 - "$1" "$2" "$3" "$TOL" "${4:-}" <<'PY'
import re, sys
label, va, vb, tol, headers = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5]
def rows(p):
    out = []
    for line in open(p):
        if line.startswith("#"):
            continue
        out.append([float(x) for x in re.findall(r"[-+0-9.eE]+", line.replace("(", " ").replace(")", " "))])
    return out
a, b = rows(va), rows(vb)
# Vela has no row at the start time yet; compare the rows of equal times.
bt = {r[0]: r for r in b}
ok = len(a) > 0
if headers:
    ha = [l for l in open(va) if l.startswith("#")]
    hb = [l for l in open(vb) if l.startswith("#")]
    if ha != hb:
        print(f"  {label}: header differs:\n" + "".join(ha) + "  reference:\n" + "".join(hb)); ok = False
worst = 0.0
for r in a:
    s = bt.get(r[0])
    if s is None or len(s) != len(r):
        print(f"  {label}: no reference row for time {r[0]}"); ok = False; continue
    # rigidBodyForces: time, CofR, force p, force v, moment p, moment v;
    # rigidBodyState: time, origin, orientation, velocity, angular velocity.
    for lo in range(1, len(r), 3):
        hi = lo + 3
        ref = max(max(abs(x) for x in q[lo:hi]) for q in b)
        d = max(abs(x - y) for x, y in zip(r[lo:hi], s[lo:hi]))
        worst = max(worst, d / ref if ref else d)
print(f"  {label}: {len(a)} rows, max relative difference {worst:.2e}" + ("" if ok and worst <= tol else "  FAILED"))
sys.exit(0 if ok and worst <= tol else 1)
PY
}

fail=0
run() {  # dir mass label
    rm -rf "${1:?}"; makeCase "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $3"; tail -20 "$1/log.vela"; exit 1; }
}
compare() {  # dir label [reference]
    local r=${3:-$REF}
    if python3 "$FIELDS" "$1/$END" "$(refDir "$r")" "$TOL" $COMPARED &&
        tableCompare rigidBodyForces "$1/$FORCES" "$r/rigidBodyForces.dat" &&
        { [ ! -f "$r/rigidBodyState.dat" ] || tableCompare rigidBodyState "$1/$STATE" "$r/rigidBodyState.dat" headers; }; then
        echo "PASS $2"
    else
        echo "FAIL $2"; return 1
    fi
}

run "$WORK/floatingBox" "$MASS" floatingBox
compare "$WORK/floatingBox" floatingBox || fail=1

# Symmetry planes instead of the empty front and back, decomposed (2
# processors, the cut through both planes and the body): the planes'
# normals and the constraints of their edge points (where they meet the
# walls and the body) are the whole patches', also at points on the
# processor boundary. Skipped where mpirun is missing.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    d=$WORK/symmetryParallel
    rm -rf "${d:?}"; FB=symmetryPlane makeCase "$d" "$MASS"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'simpleCoeffs { n (2 1 1); }' > "$d/system/decomposeParDict"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "vela failed for symmetryParallel"; for l in "$d"/log.*; do tail -n 20 "$l"; done; exit 1; }
    compare "$d" "symmetryParallel (2 processors)" "$REF/symmetry" || fail=1
fi

# Must-fail control: the body 1% heavier.
run "$WORK/heavier" 3.03 heavier
if compare "$WORK/heavier" "control (mass 3.03)" > "$WORK/heavier/compare.log" 2>&1; then
    cat "$WORK/heavier/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the body's mass"; fail=1
else
    echo "PASS must-fail control (mass 3.03)"
fi

[ $fail = 0 ] && echo "foundationRigidBodyVoF: all cases passed" || { echo "foundationRigidBodyVoF: FAILED"; exit 1; }
