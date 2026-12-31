#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the overset solvers in the OpenFOAM v2412 dialect
# (selected by the controlDict banner): v2412's overset differs from
# v1912's (holeLayers/useLayer, POROUS cells, the coupled overset patch,
# one acceptor interpolation pass per field operation, ...). CI installs
# OpenFOAM v1912, so the meshes come from its tools (the v1912 tutorials'
# Allrun.pre steps, which v2412 shares) and the results are compared with
# what OpenFOAM v2412 computed on the same cases, stored (12 digits, gzip)
# in tests/solvers/data/oversetV2412/<case>.
#
# Cases (all linear solvers tightened to 1e-15, relTol 0; fixed time steps;
# limitedLinear convection replaced by linear, whose limiter flips on
# round-off where fields start uniform):
#   heatTransfer     overLaplacianDyMFoam heatTransfer, 3 steps
#   fluxCorrection   the same on a staticOversetFvMesh with the overset
#                    patch's fluxCorrection, 3 steps
#   simpleRotor      overPimpleDyMFoam simpleRotor (laminar), 12 steps
#                    (cells change type from the 5th)
#   twoRotorsInter   overInterDyMFoam twoSimpleRotors (laminar), 5 steps
#   twoRotorsCavit   overInterPhaseChangeDyMFoam: the same mesh with water
#                    and vapour (SchnerrSauer), kEpsilon, rotors at 2000
#                    rad/s, 10 steps of 1e-5 s (twoRotorsCavitRestart:
#                    5 steps, then 5 restarted from them)
#   twoRotorsRho     overRhoPimpleDyMFoam twoSimpleRotors, 5 steps
#   twoRotorsComp    overCompressibleInterDyMFoam: the twoSimpleRotors mesh
#                    with the v2412 tutorial's water and air thermo (as in
#                    compressibleTwoSimpleRotors), kEpsilon, 5 steps
#   movingBox        overBuoyantPimpleDyMFoam movingBox, 5 steps
#   rotatingSquare   overPimpleDyMFoam rotatingSquare (v2412 tutorial; stored
#                    mesh, own dictionaries), 3 steps; rotatingSquareLimited
#                    the same with limitedLinear, 2 steps; rotatingSquareSymmetry
#                    with the walls a symmetry patch, 3 steps;
#                    rotatingSquareRestart: 1 step, then 2 restarted from it;
#                    rotatingSquareCN(Restart): Crank-Nicolson + cellCoBlended
# (The tutorial meshes: on coarser ones acceptors tie between donors.)
# The listed fields must agree within 1e-8 of their largest reference value
# (they agree to ~1e-11). VelaCFD runs with -strict.
# Must-fail control: twoRotorsInter with the first rotor's speed raised by
# 0.1% must FAIL against its reference.
#
# MAKE_REFERENCE=1 OF2412=<v2412 etc/bashrc> rewrites the stored references
# (OpenFOAM v1912 sourced for the mesh tools, v2412 for the solvers).
#
# Usage: source <OpenFOAM v1912>/etc/bashrc
#        tests/solvers/overset_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "overset_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: overset_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/oversetV2412"
COMPARE="$HERE/compare_fields.py"
TOL=${VELA_OV24_TOL:-1e-8}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v blockMesh >/dev/null || { echo "OpenFOAM is not sourced (blockMesh not found)"; exit 1; }
if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    [ -f "${OF2412:-}" ] || { echo "MAKE_REFERENCE=1 needs OF2412=<OpenFOAM v2412 etc/bashrc>"; exit 1; }
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/overInterDyMFoam/twoSimpleRotors" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }

# Tighten every linear solver, fix the time step and the output.
# tighten case dt nSteps
tighten() {
    local c=$1 dt=$2 n=$3
    python3 - "$c" "$dt" "$n" <<'EOF'
import re, sys
c, dt, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
p = f"{c}/system/fvSolution"
s = open(p).read()
s = re.sub(r"\btolerance\s+[^;]+;", "tolerance 1e-15;", s)
s = re.sub(r"\brelTol\s+[^;]+;", "relTol 0;", s)
s = re.sub(r"\bmaxIter\s+[^;]+;", "maxIter 5000;", s)
s = re.sub(r"\bnLimiterIter\s+[^;]+;", "nLimiterIter 5;", s)
open(p, "w").write(s)
# A misspelt tutorial entry that OpenFOAM ignores (-strict reports it).
p = f"{c}/system/fvSchemes"
s = open(p).read()
s = re.sub(r"^oversetInterpolationSuppresed\s*\{[^}]*\}", "", s, flags=re.M)
# limitedLinear limiters flip on round-off where a field starts uniform:
# central differencing instead.
s = re.sub(r"Gauss\s+limitedLinear(V|01)?\s+[0-9.]+", "Gauss linear", s)
open(p, "w").write(s)
p = f"{c}/system/controlDict"
s = open(p).read()
# The v2412 dialect: OpenFOAM's banner version.
s = re.sub(r"Version:\s+\S+", "Version:  v2412", s, count=1)
if "Version:" not in s:
    s = "/*  Version:  v2412  */\n" + s
end = float(dt) * n
for k, v in (("deltaT", dt), ("endTime", repr(end)), ("writeControl", "timeStep"),
             ("writeInterval", str(n)), ("writePrecision", "12"), ("writeFormat", "ascii"),
             ("adjustTimeStep", "no"), ("startFrom", "startTime"), ("startTime", "0")):
    if re.search(rf"^{k}\s", s, re.M):
        s = re.sub(rf"^{k}\s+[^;]*;", f"{k} {v};", s, flags=re.M)
    else:
        s += f"\n{k} {v};\n"
s = re.sub(r"^functions\s*\{.*?^\}", "functions {}", s, flags=re.M | re.S)
open(p, "w").write(s)
EOF
}

# The tutorial's mesh steps: blockMesh, topoSet, subsetMesh box -patch
# hole, topoSet again (on the subset mesh), 0.orig -> 0, setFields.
# prep case tutorial
prep() {
    local c=$1 t=$2
    rm -rf "$c"
    cp -r "$TUT/$t" "$c"
    chmod -R u+w "$c"
    (cd "$c" && of blockMesh > log.blockMesh 2>&1 &&
        of topoSet > log.topoSet1 2>&1 &&
        of subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 &&
        of topoSet > log.topoSet2 2>&1 &&
        rm -rf 0 && cp -r 0.orig 0 && of setFields > log.setFields 2>&1) ||
        { echo "mesh generation of $c failed"; tail "$c"/log.*; exit 1; }
}

# run case application: OpenFOAM v2412 (MAKE_REFERENCE) or VelaCFD.
run() {
    local c=$1 app=$2
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        (cd "$c" && bash -c "source '$OF2412' >/dev/null 2>&1 && $app" > log.of 2>&1) ||
            { echo "v2412 $app failed in $c"; tail -20 "$c/log.of"; exit 1; }
    else
        # Tutorial leftovers that OpenFOAM's flow solvers do not read either
        # (-strict reports them).
        if [ "$app" != overLaplacianDyMFoam ] && [ -f "$c/constant/transportProperties" ]; then
            sed -i '/^DT\s/d' "$c/constant/transportProperties"
        fi
        (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) ||
            { echo "vela failed in $c"; tail -20 "$c/log.vela"; exit 1; }
    fi
}

FAILED=0
# check case time fields...
check() {
    local c=$1 t=$2
    shift 2
    local name
    name=${CHECK_NAME:-$(basename "$c")}
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        rm -rf "${REF:?}/$name"
        mkdir -p "$REF/$name"
        for f in "$@"; do gzip -9 -n -c "$c/$t/$f" > "$REF/$name/$f.gz"; done
        echo "  reference $name written ($*)"
        return
    fi
    mkdir -p "$WORK/ref/$name/$t"
    for f in "$@"; do gunzip -c "$REF/$name/$f.gz" > "$WORK/ref/$name/$t/$f"; done
    if python3 "$COMPARE" "$c/$t" "$WORK/ref/$name/$t" "${CASE_TOL:-$TOL}" "$@"; then
        echo "  $name: PASS"
    else
        echo "  $name: FAIL"
        FAILED=1
    fi
}

# ---- overLaplacianDyMFoam heatTransfer (moving and static with fluxCorrection)
C="$WORK/heatTransfer"
echo "== heatTransfer"
prep "$C" basic/overLaplacianDyMFoam/heatTransfer
tighten "$C" 0.1 3
rm -rf "$WORK/fluxCorrection"
cp -r "$C" "$WORK/fluxCorrection"
run "$C" overLaplacianDyMFoam
check "$C" 0.3 T cellTypes

C="$WORK/fluxCorrection"
echo "== fluxCorrection"
sed -i 's/^dynamicFvMesh .*/dynamicFvMesh staticOversetFvMesh;/' "$C/constant/dynamicMeshDict"
python3 - "$C" <<'EOF'
import re, sys
c = sys.argv[1]
b = open(f"{c}/constant/polyMesh/boundary").read()
name = re.search(r"(\w+)\s*\{[^}]*type\s+overset;", b).group(1)
p = f"{c}/0/T"
s = open(p).read()
i = s.rindex("}")
s = s[:i] + f"    {name}\n    {{\n        type overset;\n        fluxCorrection true;\n    }}\n" + s[i:]
open(p, "w").write(s)
EOF
grep -q "fluxCorrection true" "$C/0/T" || { echo "fluxCorrection not set in $C/0/T"; exit 1; }
run "$C" overLaplacianDyMFoam
check "$C" 0.3 T

# ---- overPimpleDyMFoam simpleRotor
C="$WORK/simpleRotor"
echo "== simpleRotor"
prep "$C" incompressible/overPimpleDyMFoam/simpleRotor
tighten "$C" 0.00025 12
run "$C" overPimpleDyMFoam
check "$C" 0.003 U p cellTypes

# ---- overPimpleDyMFoam rotatingSquare (v2412 only, so not in CI's v1912
# tutorials): the mesh v2412's Allrun.pre made (stored), VelaCFD's own case
# dictionaries for the tutorial's set-up, with the overset patch of U
# setting a hole value. It has POROUS cells, holes that become calculated
# cells, a moving wall around the hole and acceptors that are donors of
# other acceptors.
# rotatingSquare case divScheme nSteps [ddtScheme] [gradScheme]
RSQ_MESH="$REF/rotatingSquareMesh"
rotatingSquare() {
local c=$1 div=$2 n=$3 ddt=${4:-Euler} grad=${5:-Gauss linear} end
end=$(python3 -c "print(repr(0.02 * $n))")
rm -rf "$c"
mkdir -p "$c/constant/polyMesh" "$c/system" "$c/0"
for f in points faces owner neighbour boundary cellZones; do gunzip -c "$RSQ_MESH/$f.gz" > "$c/constant/polyMesh/$f"; done
gunzip -c "$RSQ_MESH/zoneID.gz" > "$c/0/zoneID"
rsqHeader() { printf '/*  Version:  v2412  */\nFoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"; }
{ rsqHeader dictionary controlDict; cat <<EOF
application overPimpleDyMFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime $end;
deltaT 0.02;
writeControl timeStep;
writeInterval $n;
writeFormat ascii;
writePrecision 12;
timePrecision 6;
runTimeModifiable false;
adjustTimeStep no;
EOF
} > "$c/system/controlDict"
{ rsqHeader dictionary fvSchemes; cat <<EOF
ddtSchemes { default $ddt; }
gradSchemes { default $grad; }
divSchemes
{
    default none;
    div(phi,U) $div;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
oversetInterpolation
{
    method inverseDistance;
    searchBoxDivisions (200 200 1);
    searchBox (0 -0.0021 -0.0001) (0.00701 0.00401 0.0101);
}
fluxRequired { default no; pcorr; p; }
EOF
} > "$c/system/fvSchemes"
{ rsqHeader dictionary fvSolution; cat <<'EOF'
solvers
{
    p { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    pFinal { $p; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes;
    correctPhi no;
    nOuterCorrectors 1;
    nCorrectors 2;
    nNonOrthogonalCorrectors 0;
    pRefPoint (0.0001 0.0001 0.001);
    pRefValue 0;
}
relaxationFactors { equations { ".*" 1; } }
EOF
} > "$c/system/fvSolution"
{ rsqHeader dictionary dynamicMeshDict; cat <<'EOF'
dynamicFvMesh dynamicOversetFvMesh;
solver multiSolidBodyMotionSolver;
multiSolidBodyMotionSolverCoeffs
{
    movingZone
    {
        solidBodyMotionFunction rotatingMotion;
        origin (0.005 0 0.005);
        axis (0 0 1);
        omega 20;
    }
}
EOF
} > "$c/constant/dynamicMeshDict"
{ rsqHeader dictionary transportProperties; echo "transportModel Newtonian;"; echo "nu 1e-05;"; } > "$c/constant/transportProperties"
{ rsqHeader dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$c/constant/turbulenceProperties"
{ rsqHeader volVectorField U; cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    overset { type overset; setHoleCellValue true; holeCellValue (0.5 0.25 0); }
    walls { type fixedValue; value uniform (0 0 0); }
    hole { type movingWallVelocity; value uniform (0 0 0); }
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (1 0 0); }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/U"
{ rsqHeader volScalarField p; cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    overset { type overset; }
    walls { type zeroGradient; }
    hole { type zeroGradient; }
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
} > "$c/0/p"
}

C="$WORK/rotatingSquare"
echo "== rotatingSquare"
rotatingSquare "$C" "Gauss linear" 3
run "$C" overPimpleDyMFoam
check "$C" 0.06 U p cellTypes

# A restart: one step written, then two more from it. v2412's stencil reads
# the start time's cellTypes as its old-time cell types (former holes that
# become calculated turn interpolated or stay holes, as in a run that never
# stopped). Must-fail control: the same restart without 0.02/cellTypes.
C="$WORK/rotatingSquareRestart"
echo "== rotatingSquareRestart"
rotatingSquare "$C" "Gauss linear" 1
run "$C" overPimpleDyMFoam
sed -i 's/^startFrom .*/startFrom latestTime;/; s/^endTime .*/endTime 0.06;/; s/^writeInterval .*/writeInterval 1;/' \
    "$C/system/controlDict"
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    rm -rf "$WORK/rotatingSquareRestartNoTypes"
    cp -r "$C" "$WORK/rotatingSquareRestartNoTypes"
    rm -f "$WORK/rotatingSquareRestartNoTypes/0.02/cellTypes"
fi
run "$C" overPimpleDyMFoam
check "$C" 0.06 U p cellTypes
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    D="$WORK/rotatingSquareRestartNoTypes"
    run "$D" overPimpleDyMFoam
    mkdir -p "$WORK/ref/rotatingSquareRestart/0.06"
    if python3 "$COMPARE" "$D/0.06" "$WORK/ref/rotatingSquareRestart/0.06" "$TOL" U p cellTypes > "$D/compare.txt"; then
        echo "  must-fail control (restart without cellTypes): PASSED, so the gate cannot see them"
        cat "$D/compare.txt"
        FAILED=1
    else
        echo "  must-fail control (restart without cellTypes): detected (as required)"
    fi
fi

# The same on 2 processors, against v2412's own 2-processor run (which
# differs from its serial one by 2e-2). Decomposed, v2412 computes the
# processor values of field operations patch by patch (rAU, HbyA, the
# viscous stress miss the acceptor passes), keeps U's and p's processor
# values from the solve through the hole copy and the next mesh update, and
# its segregated vector solve adds the stale processor values as a source.
# The second case has no hole value (holes keep their own value).
# MAKE_REFERENCE runs v2412 on VelaCFD's decomposition (v2412's own
# decomposePar wants values on the overset patches; the result is the same).
# Control: VELA_OVERSET_PROCESSOR_FRESH=1 (fresh processor values) fails.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    rsqParallel() {  # dir name [env...]; RSQ_NP processors (2)
        local d=$1 name=$2 np=${RSQ_NP:-2}
        shift 2
        (cd "$d" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
            { echo "decomposePar failed in $d"; tail -20 "$d/log.decomposePar"; exit 1; }
        if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
            (cd "$d" && bash -c "source '$OF2412' >/dev/null 2>&1 && $MPIRUN -np $np overPimpleDyMFoam -parallel &&
                reconstructPar -latestTime" > log.of 2>&1 < /dev/null) ||
                { echo "v2412 failed in $d"; tail -20 "$d/log.of"; exit 1; }
        else
            (cd "$d" && env "$@" OMP_NUM_THREADS=1 $MPIRUN -np $np "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
                "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
                { echo "decomposed vela failed in $d"; tail -20 "$d"/log.*; exit 1; }
        fi
        CHECK_NAME=$name check "$d" 0.06 U p cellTypes
    }
    for variant in holeValue ownValue; do
        D="$WORK/rotatingSquareParallel-$variant"
        echo "== rotatingSquareParallel ($variant)"
        rotatingSquare "$D" "Gauss linear" 3
        [ $variant = ownValue ] && sed -i 's/ setHoleCellValue true; holeCellValue (0.5 0.25 0);//' "$D/0/U"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' > "$D/system/decomposeParDict"
        rsqParallel "$D" "rotatingSquareParallel-$variant"
    done
    # On 3 processors (three slabs in x, so the square's donors and
    # acceptors meet across two cuts and the middle processor searches for
    # donors on both neighbours), against v2412's own 3-processor run.
    D="$WORK/rotatingSquareParallel3"
    echo "== rotatingSquareParallel3 (3 processors)"
    rotatingSquare "$D" "Gauss linear" 3
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 3;' 'method simple;' 'coeffs { n (3 1 1); }' > "$D/system/decomposeParDict"
    RSQ_NP=3 rsqParallel "$D" rotatingSquareParallel3
    if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
        D="$WORK/rotatingSquareParallel-control"
        echo "== rotatingSquareParallel control (fresh processor values, must fail)"
        rotatingSquare "$D" "Gauss linear" 3
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' > "$D/system/decomposeParDict"
        SAVED=$FAILED
        FAILED=0
        rsqParallel "$D" "rotatingSquareParallel-holeValue" VELA_OVERSET_PROCESSOR_FRESH=1
        if [ $FAILED = 0 ]; then
            echo "  control: PASSED BUT SHOULD FAIL"
            FAILED=1
        else
            echo "  control: fails as it should"
            FAILED=$SAVED
        fi
    fi

    # vanLeer on 2 processors: the limited field magSqr(U) takes its
    # processor values from U's (held since the mesh update's first
    # interpolation pass), and grad(magSqr(U)) and the limiter read those,
    # not the other processor's interpolated value. One linear step first
    # (from the uniform start the limiter ties on round-off), then one
    # vanLeer step from the decomposed time. Control:
    # VELA_OVERSET_LIMITED_FRESH=1 (the other processor's values) fails.
    rsqLegs() {
        local d=$1 name=$2
        shift 2
        rotatingSquare "$d" "Gauss linear" 1
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); }' > "$d/system/decomposeParDict"
        (cd "$d" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
            { echo "decomposePar failed in $d"; tail -20 "$d/log.decomposePar"; exit 1; }
        for leg in 1 2; do
            if [ $leg = 2 ]; then
                sed -i 's/div(phi,U) Gauss linear;/div(phi,U) Gauss vanLeer;/' "$d/system/fvSchemes"
                sed -i 's/^startFrom startTime;/startFrom latestTime;/; s/^endTime .*/endTime 0.04;/' "$d/system/controlDict"
            fi
            if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
                (cd "$d" && bash -c "source '$OF2412' >/dev/null 2>&1 && $MPIRUN -np 2 overPimpleDyMFoam -parallel" \
                    > log.of$leg 2>&1 < /dev/null) || { echo "v2412 failed in $d"; tail -20 "$d/log.of$leg"; exit 1; }
            else
                (cd "$d" && env "$@" OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict \
                    > log.vela$leg 2>&1 < /dev/null) || { echo "decomposed vela failed in $d"; tail -20 "$d/log.vela$leg"; exit 1; }
            fi
        done
        if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
            (cd "$d" && bash -c "source '$OF2412' >/dev/null 2>&1 && reconstructPar -latestTime" > log.rec 2>&1 < /dev/null)
        else
            (cd "$d" && "$BUILD/vela" reconstructPar -latestTime > log.rec 2>&1)
        fi || { echo "reconstructPar failed in $d"; tail -20 "$d/log.rec"; exit 1; }
        CHECK_NAME=$name check "$d" 0.04 U p cellTypes
    }
    echo "== rotatingSquareParallelVanLeer"
    rsqLegs "$WORK/rotatingSquareParallelVanLeer" rotatingSquareParallelVanLeer
    if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
        echo "== rotatingSquareParallelVanLeer control (other processor's limited values, must fail)"
        SAVED=$FAILED
        FAILED=0
        rsqLegs "$WORK/rotatingSquareParallelVanLeer-control" rotatingSquareParallelVanLeer VELA_OVERSET_LIMITED_FRESH=1
        if [ $FAILED = 0 ]; then
            echo "  control: PASSED BUT SHOULD FAIL"
            FAILED=1
        else
            echo "  control: fails as it should"
            FAILED=$SAVED
        fi
    fi
fi

# limitedLinear limits on magSqr(U), a field result that v2412 interpolates
# at the acceptors; 2 steps (from the 3rd a limiter flips on round-off).
C="$WORK/rotatingSquareLimited"
echo "== rotatingSquareLimited"
rotatingSquare "$C" "Gauss limitedLinear 1" 2
run "$C" overPimpleDyMFoam
check "$C" 0.04 U p cellTypes

# leastSquares and the cell limiters take the overset patch's
# patchNeighbourField, which v2412's overset condition returns as zero
# (leastSquares with the vectors of an uncoupled patch). One Gauss linear
# step first (the uniform start ties), then one step with the gradient
# scheme. Controls: VELA_OVERSET_LS_CELL=1 / VELA_OVERSET_LIMIT_CELL=1 (the
# cell value, as the Gauss interpolation uses) fail.
rsqGradLegs() {
    local c=$1 grad=$2
    rotatingSquare "$c" "Gauss linear" 1
    run "$c" overPimpleDyMFoam
    sed -i "s/^gradSchemes { default Gauss linear; }/gradSchemes { default $grad; }/" "$c/system/fvSchemes"
    sed -i 's/^startFrom startTime;/startFrom latestTime;/; s/^endTime .*/endTime 0.04;/' "$c/system/controlDict"
    run "$c" overPimpleDyMFoam
}
for gc in "rotatingSquareLeastSquares:cellLimited leastSquares 1:VELA_OVERSET_LS_CELL" \
    "rotatingSquareCellLimited:cellLimited Gauss linear 1:VELA_OVERSET_LIMIT_CELL"; do
    IFS=: read -r name grad control <<< "$gc"
    echo "== $name ($grad)"
    rsqGradLegs "$WORK/$name" "$grad"
    check "$WORK/$name" 0.04 U p cellTypes
    if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
        echo "== $name control ($control=1, must fail)"
        SAVED=$FAILED
        FAILED=0
        (export "$control=1"; rsqGradLegs "$WORK/$name-control" "$grad")
        CHECK_NAME=$name check "$WORK/$name-control" 0.04 U p cellTypes
        if [ $FAILED = 0 ]; then
            echo "  control: PASSED BUT SHOULD FAIL"
            FAILED=1
        else
            echo "  control: fails as it should"
            FAILED=$SAVED
        fi
    fi
done

# Crank-Nicolson with cellCoBlended (linearUpwind below Co 1, upwind above
# 10), 3 steps, then the same restarted after its first step. v2412:
# fvc::surfaceIntegrate of the explicit correction and fvc::surfaceSum of
# cellCoBlended's Courant number build fields, so both take donor values
# at the acceptors; Crank-Nicolson's ddt0 and meshPhiCN_0 advance once per
# step (evaluate() sets their time index); the mesh update interpolates U's
# old-old level always and ddt0(U) once it exists (not in a run's first
# step, a restart reads it at the first momentum equation); the moving
# wall takes its velocity at every overset move.
C="$WORK/rotatingSquareCN"
echo "== rotatingSquareCN"
rotatingSquare "$C" "Gauss cellCoBlended 1 linearUpwind grad(U) 10 upwind" 3 "CrankNicolson 1"
run "$C" overPimpleDyMFoam
check "$C" 0.06 U p cellTypes
C="$WORK/rotatingSquareCNRestart"
echo "== rotatingSquareCNRestart"
rotatingSquare "$C" "Gauss cellCoBlended 1 linearUpwind grad(U) 10 upwind" 1 "CrankNicolson 1"
run "$C" overPimpleDyMFoam
sed -i 's/^startFrom .*/startFrom latestTime;/; s/^endTime .*/endTime 0.06;/; s/^writeInterval .*/writeInterval 1;/' \
    "$C/system/controlDict"
run "$C" overPimpleDyMFoam
check "$C" 0.06 U p cellTypes

# The walls as a symmetry patch: HbyA is a copy of U assigned rAU*H, so the
# symmetry condition evaluates and carries no normal flux.
# linearUpwind: its correction enters as fvc::surfaceIntegrate, whose result
# interpolates its interpolated cells.
C="$WORK/rotatingSquareLinearUpwind"
echo "== rotatingSquareLinearUpwind"
rotatingSquare "$C" "Gauss linearUpwind grad(U)" 2
run "$C" overPimpleDyMFoam
check "$C" 0.04 U p cellTypes

# leastSquares and cellLimited take the overset patch's neighbour value,
# which is zero (oversetFvPatchField::patchNeighbourField).
C="$WORK/rotatingSquareLeastSquaresLimitedLinear"
echo "== rotatingSquareLeastSquaresLimitedLinear"
rotatingSquare "$C" "Gauss limitedLinear 1" 2 Euler "cellLimited leastSquares 1"
run "$C" overPimpleDyMFoam
check "$C" 0.04 U p cellTypes

C="$WORK/rotatingSquareSymmetry"
echo "== rotatingSquareSymmetry"
rotatingSquare "$C" "Gauss linear" 3
python3 "$HERE/make_symmetry_patch.py" "$C" walls
run "$C" overPimpleDyMFoam
check "$C" 0.06 U p cellTypes

# ---- overInterDyMFoam / overInterPhaseChangeDyMFoam twoSimpleRotors
C="$WORK/twoRotorsInter"
echo "== twoRotorsInter"
rm -rf "$WORK/rotorsTut"
cp -r "$TUT/multiphase/overInterDyMFoam/twoSimpleRotors" "$WORK/rotorsTut"
chmod -R u+w "$WORK/rotorsTut"
TUTSAVE=$TUT
TUT=$WORK
prep "$C" rotorsTut
TUT=$TUTSAVE
rm -rf "$WORK/rotorsBase"
cp -r "$C" "$WORK/rotorsBase"
tighten "$C" 0.0002 5
sed -i 's/^simulationType.*/simulationType laminar;/' "$C/constant/turbulenceProperties"
# One thread: v2412's moving-wall velocity of a rotor at rest is round-off
# (face::centre of the old points), and the solvers' threaded sums of it
# can tip the result by 1e-5 (with 4 threads; 1 to 3 match to 1e-10).
OMP_NUM_THREADS=1 run "$C" overInterDyMFoam
check "$C" 0.001 alpha.water U p_rgh p cellTypes

# The same decomposed (2 processors, the cut through both rotors), against
# the same v2412 results: VelaCFD's decomposed overset runs follow its
# serial ones (start-up stencil, overset patches found by name, old-time
# values interpolated at the acceptors). Skipped where mpirun is missing.
if [ "${MAKE_REFERENCE:-0}" != 1 ] && command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    D="$WORK/twoRotorsInterParallel"
    echo "== twoRotorsInterParallel"
    rm -rf "$D"
    cp -r "$WORK/rotorsBase" "$D"
    tighten "$D" 0.0002 5
    sed -i 's/^simulationType.*/simulationType laminar;/' "$D/constant/turbulenceProperties"
    sed -i '/^DT\s/d' "$D/constant/transportProperties" 2> /dev/null || true
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method hierarchical;' 'coeffs { n (2 1 1); order xyz; }' > "$D/system/decomposeParDict"
    (cd "$D" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "decomposed vela failed in $D"; tail -20 "$D"/log.*; exit 1; }
    CHECK_NAME=twoRotorsInter check "$D" 0.001 alpha.water U p_rgh p cellTypes

fi

# Each processor searches its own cells (the default for decomposed
# inverseDistance runs): the same results as the whole-mesh search
# (VELA_OVERSET_WHOLE_MESH=1), every written field bitwise, on 3
# processors. Two squares in a channel, meshed at 12 digits, so that 3
# background cells have centres on faces shared by two donor candidates and
# only the order of the face-cell walk decides their donor (checked with
# VELA_OVERSET_WALK_REPORT). Control: VELA_OVERSET_WALK_LOWEST=1 (the lowest
# candidate, without the walk) must differ.
if [ "${MAKE_REFERENCE:-0}" != 1 ] && command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    searchCase() {
        local d=$1
        rm -rf "$d"
        mkdir -p "$d/system" "$d/constant" "$d/0"
        cat > "$d/system/blockMeshDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.01;
vertices ( (0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 1) (2 0 1) (2 1 1) (0 1 1)
  (0.15 0.35 0) (0.85 0.35 0) (0.85 0.65 0) (0.15 0.65 0) (0.15 0.35 1) (0.85 0.35 1) (0.85 0.65 1) (0.15 0.65 1)
  (1.15 0.15 0) (1.45 0.15 0) (1.45 0.85 0) (1.15 0.85 0) (1.15 0.15 1) (1.45 0.15 1) (1.45 0.85 1) (1.15 0.85 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (140 70 1) simpleGrading (1 1 1)
  hex (8 9 10 11 12 13 14 15) zone1 (60 24 1) simpleGrading (1 1 1)
  hex (16 17 18 19 20 21 22 23) zone2 (24 60 1) simpleGrading (1 1 1) );
boundary (
  overset1 { type overset; faces ( (8 12 15 11) (10 14 13 9) (11 15 14 10) (9 13 12 8) ); }
  overset2 { type overset; faces ( (16 20 23 19) (18 22 21 17) (19 23 22 18) (17 21 20 16) ); }
  walls { type wall; faces ( (3 7 6 2) (1 5 4 0) ); }
  inlet { type wall; faces ( (0 4 7 3) ); }
  outlet { type wall; faces ( (2 6 5 1) ); }
  hole { type wall; faces (); }
  frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }
  frontAndBack1 { type empty; faces ( (8 11 10 9) (12 13 14 15) ); }
  frontAndBack2 { type empty; faces ( (16 19 18 17) (20 21 22 23) ); }
);
EOF
        cat > "$d/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
  { name keep; type cellSet; action new; source zoneToCell; zones (zone1 zone2); }
  { name keep; type cellSet; action subset; source boxToCell; boxes ( (0.0025 0.0045 -1) (0.0075 0.0055 1) (0.0125 0.0025 -1) (0.0135 0.0075 1) ); }
  { name keep; type cellSet; action invert; }
);
EOF
        cat > "$d/system/controlDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application overInterDyMFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.003; deltaT 0.001;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 6;
adjustTimeStep no; maxCo 1; maxAlphaCo 1; maxDeltaT 1;
EOF
        cat > "$d/system/fvSchemes" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(rhoPhi,U) Gauss upwind; div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
oversetInterpolation { method trackingInverseDistance; searchBox (-0.01 -0.01 0) (0.03 0.02 0.01); searchBoxDivisions 3{(264 264 1)}; allowInterpolatedDonors false; }
oversetInterpolationSuppressed { grad(p_rgh); surfaceIntegrate(phiHbyA); }
fluxRequired { default no; pcorr; p_rgh; alpha.water; }
EOF
        cat > "$d/system/fvSolution" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {
  "alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 1; cAlpha 1; MULESCorr no; nLimiterIter 3; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
  "(p_rgh|pcorr)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
  "U(Final)?" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
}
PIMPLE { momentumPredictor no; correctPhi no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefPoint (0.0002 0.0099 0.001); pRefValue 0; }
relaxationFactors { equations { ".*" 1; } }
EOF
        cat > "$d/system/setFieldsDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volScalarFieldValue zoneID 0 volScalarFieldValue alpha.water 0 );
regions ( zoneToCell { zone zone1; fieldValues ( volScalarFieldValue zoneID 1 ); }
          zoneToCell { zone zone2; fieldValues ( volScalarFieldValue zoneID 2 ); }
          boxToCell { box (-1 -1 -1) (1 0.005 1); fieldValues ( volScalarFieldValue alpha.water 1 ); } );
EOF
        cat > "$d/system/decomposeParDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 3; method hierarchical; coeffs { n (3 1 1); order xyz; }
EOF
        cat > "$d/constant/dynamicMeshDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicOversetFvMesh;
solver multiSolidBodyMotionSolver;
multiSolidBodyMotionSolverCoeffs {
  zone1 { solidBodyMotionFunction multiMotion; multiMotionCoeffs {
      a { solidBodyMotionFunction linearMotion; velocity (-0.1 -0.1 0); }
      b { solidBodyMotionFunction rotatingMotion; origin (0.005 0.005 0.005); axis (0 0 1); omega 20; } } }
}
EOF
        cat > "$d/constant/transportProperties" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
phases (water air);
water { transportModel Newtonian; nu 1e-06; rho 1000; }
air { transportModel Newtonian; nu 1.48e-05; rho 1; }
sigma 0;
EOF
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }' \
            'simulationType laminar;' > "$d/constant/turbulenceProperties"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }' \
            'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);' > "$d/constant/g"
        (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
            "$BUILD/vela" subsetMesh keep -patch hole -overwrite > log.subsetMesh 2>&1) ||
            { echo "meshing failed in $d"; tail -20 "$d"/log.*; exit 1; }
        local bc='"overset.*" { type overset; } "(walls|inlet|outlet|hole)" { type zeroGradient; } "frontAndBack.*" { type empty; }'
        local h='FoamFile { version 2.0; format ascii; class'
        echo "$h volScalarField; object zoneID; } dimensions [0 0 0 0 0 0 0]; internalField uniform 0; boundaryField { $bc }" > "$d/0/zoneID"
        echo "$h volScalarField; object alpha.water; } dimensions [0 0 0 0 0 0 0]; internalField uniform 0; boundaryField { $bc }" > "$d/0/alpha.water"
        echo "$h volScalarField; object p_rgh; } dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField { \"overset.*\" { type overset; } \"(walls|inlet|outlet|hole)\" { type fixedFluxPressure; value uniform 0; } \"frontAndBack.*\" { type empty; } }" > "$d/0/p_rgh"
        echo "$h volScalarField; object p; } dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0; boundaryField { \"overset.*\" { type overset; } \"(walls|inlet|outlet|hole)\" { type calculated; value uniform 0; } \"frontAndBack.*\" { type empty; } }" > "$d/0/p"
        echo "$h volVectorField; object U; } dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField { \"overset.*\" { type overset; } \"(walls|inlet|outlet|hole)\" { type movingWallVelocity; value uniform (0 0 0); } \"frontAndBack.*\" { type empty; } }" > "$d/0/U"
        echo "$h pointVectorField; object pointDisplacement; } dimensions [0 1 0 0 0 0 0]; internalField uniform (0 0 0); boundaryField { \"overset.*\" { type calculated; value uniform (0 0 0); } \"(walls|inlet|outlet)\" { type fixedValue; value uniform (0 0 0); } hole { type calculated; value uniform (0 0 0); } \"frontAndBack.*\" { type empty; } }" > "$d/0/pointDisplacement"
        (cd "$d" && "$BUILD/vela" setFields > log.setFields 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
            { echo "setFields/decomposePar failed in $d"; tail -20 "$d"/log.*; exit 1; }
    }
    searchRun() {
        local d=$1
        shift
        rm -rf "$d"
        cp -r "$WORK/searchBase" "$d"
        (cd "$d" && env "$@" OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err < /dev/null) ||
            { echo "decomposed vela failed in $d"; tail -20 "$d"/log.vela*; exit 1; }
    }
    sameFields() {
        local a=$1 b=$2 n=0 bad=0 f
        for f in $(cd "$a" && find processor* -path '*/[0-9]*' -type f ! -path '*/0/*' | sort); do
            n=$((n + 1))
            cmp -s "$a/$f" "$b/$f" || bad=$((bad + 1))
        done
        echo "  $n written files, $bad differ"
        [ "$n" -gt 0 ] && [ "$bad" = 0 ]
    }
    echo "== twoSquaresSearch (per-processor search = whole-mesh search)"
    searchCase "$WORK/searchBase"
    searchRun "$WORK/twoSquaresSearch-local" VELA_OVERSET_WHOLE_MESH=0 VELA_OVERSET_WALK_REPORT=1
    searchRun "$WORK/twoSquaresSearch-whole" VELA_OVERSET_WHOLE_MESH=1
    nWalk=$(grep 'overset walk' "$WORK/twoSquaresSearch-local/log.vela.err" | awk '{s += $8} END {print s + 0}')
    echo "  $nWalk acceptor donors decided by the walk order"
    if sameFields "$WORK/twoSquaresSearch-local" "$WORK/twoSquaresSearch-whole" && [ "$nWalk" -gt 0 ]; then
        echo "  PASS"
    else
        echo "  FAIL"
        FAILED=1
    fi
    echo "== twoSquaresSearch control (lowest candidate, must differ)"
    searchRun "$WORK/twoSquaresSearch-lowest" VELA_OVERSET_WALK_LOWEST=1
    if sameFields "$WORK/twoSquaresSearch-lowest" "$WORK/twoSquaresSearch-whole"; then
        echo "  control: PASSED BUT SHOULD FAIL"
        FAILED=1
    else
        echo "  control: fails as it should"
    fi
    # The same case with cellVolumeWeight: each processor computes its own
    # cells' overlaps (with the other zones' cells copied in from any
    # processor) and replays the overlap walk, whose order sets each cell's
    # donor order and so the round-off of its weights. The whole-mesh run
    # checks every update's stencil against the per-processor one
    # (VELA_OVERSET_PART_CHECK); the control takes the donors in cell order.
    echo "== twoSquaresCellVolumeWeight (per-processor search = whole-mesh search)"
    rm -rf "$WORK/searchBaseCvw"
    cp -r "$WORK/searchBase" "$WORK/searchBaseCvw"
    python3 - "$WORK/searchBaseCvw/system/fvSchemes" << 'EOF2'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"^oversetInterpolation .*$", "oversetInterpolation { method cellVolumeWeight; }", s, flags=re.M)
open(p, "w").write(s)
EOF2
    grep -q "method cellVolumeWeight;" "$WORK/searchBaseCvw/system/fvSchemes" || { echo "  FAIL: no cellVolumeWeight"; exit 1; }
    cvwRun() {
        local d=$1
        shift
        rm -rf "$d"
        cp -r "$WORK/searchBaseCvw" "$d"
        (cd "$d" && env "$@" OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err < /dev/null) ||
            { echo "decomposed vela failed in $d"; tail -20 "$d"/log.vela*; exit 1; }
    }
    stencilChecks() {  # dir: "checks differing"
        grep 'overset stencil check' "$1/log.vela.err" | awk '{n++; if ($6 + $8 + $10 + $12 > 0) b++} END {print n + 0, b + 0}'
    }
    cvwRun "$WORK/twoSquaresCvw-local" VELA_OVERSET_WHOLE_MESH=0
    cvwRun "$WORK/twoSquaresCvw-whole" VELA_OVERSET_WHOLE_MESH=1 VELA_OVERSET_PART_CHECK=1
    read -r nChk nBad <<< "$(stencilChecks "$WORK/twoSquaresCvw-whole")"
    nInterp=$(grep 'overset stencil check' "$WORK/twoSquaresCvw-whole/log.vela.err" | awk '{gsub("\\(", "", $16); s += $16} END {print s + 0}')
    echo "  $nChk stencil checks, $nBad differ ($nInterp interpolated cells over all checks)"
    if sameFields "$WORK/twoSquaresCvw-local" "$WORK/twoSquaresCvw-whole" && [ "$nChk" -gt 0 ] && [ "$nBad" = 0 ] &&
        [ "$nInterp" -gt 0 ]; then
        echo "  PASS"
    else
        echo "  FAIL"
        FAILED=1
    fi
    echo "== twoSquaresCellVolumeWeight control (donors in cell order, must differ)"
    cvwRun "$WORK/twoSquaresCvw-sorted" VELA_OVERSET_WHOLE_MESH=1 VELA_OVERSET_PART_CHECK=1 VELA_OVERSET_CVW_SORTED=1
    read -r nChk nBad <<< "$(stencilChecks "$WORK/twoSquaresCvw-sorted")"
    if [ "$nBad" -gt 0 ]; then
        echo "  control: fails as it should ($nBad of $nChk stencil checks differ)"
    else
        echo "  control: PASSED BUT SHOULD FAIL"
        FAILED=1
    fi
fi

C="$WORK/twoRotorsCavit"
echo "== twoRotorsCavit"
rm -rf "$C"
cp -r "$WORK/rotorsBase" "$C"
tighten "$C" 0.00001 10
sed -i 's/^application .*/application overInterPhaseChangeDyMFoam;/' "$C/system/controlDict"
# overInterPhaseChangeDyMFoam has no interface Courant number control.
sed -i '/^maxAlphaCo\s/d' "$C/system/controlDict"
python3 - "$C" <<'EOF'
import re, sys
c = sys.argv[1]
# Water and its vapour (the second phase keeps the air's name) at 1 bar,
# a saturation pressure below it: condensation in the vapour; faster
# rotors (cells change type within the run).
p = f"{c}/constant/transportProperties"
s = open(p).read()
s = re.sub(r"^sigma\s+[^;]*;", "", s, flags=re.M)
s = s.replace("phases", "phaseChangeTwoPhaseMixture SchnerrSauer;\n\npSat 9e4;\n\nsigma 0.07;\n\n"
              "SchnerrSauerCoeffs\n{\n    n 1.6e13;\n    dNuc 2e-6;\n    Cc 1;\n    Cv 1;\n}\n\nphases", 1)
s = re.sub(r"(air\s*\{[^}]*nu\s+)[^;]+;", r"\g<1>4.273e-4;", s)
s = re.sub(r"(air\s*\{[^}]*rho\s+)[^;]+;", r"\g<1>0.02308;", s)
s = re.sub(r"(water\s*\{[^}]*nu\s+)[^;]+;", r"\g<1>9e-7;", s)
open(p, "w").write(s)
for f in ("p_rgh", "p"):
    p = f"{c}/0/{f}"
    s = open(p).read()
    s = re.sub(r"dimensions\s+\[[^]]*\];", "dimensions [1 -1 -2 0 0 0 0];", s)
    s = re.sub(r"internalField\s+uniform\s+[^;]+;", "internalField uniform 1e5;", s)
    open(p, "w").write(s)
# Water everywhere but in the tutorial's box of the second phase.
p = f"{c}/0/alpha.water"
s = open(p).read()
m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\)", s)
vals = " ".join(repr(1 - float(x)) if float(x) in (0.0, 1.0) else x for x in m.group(1).split())
s = s[:m.start(1)] + "\n" + vals.replace(" ", "\n") + "\n" + s[m.end(1):]
open(p, "w").write(s)
p = f"{c}/system/fvSolution"
s = open(p).read()
s = re.sub(r"pRefValue\s+[^;]+;", "pRefValue 1e5;", s)
open(p, "w").write(s)
p = f"{c}/constant/dynamicMeshDict"
s = open(p).read()
s = re.sub(r"omega(\s+)(-?)20(\.0)?;", r"omega\g<1>\g<2>2000;", s)
open(p, "w").write(s)
EOF
grep -q "2000;" "$C/constant/dynamicMeshDict" || { echo "rotor speed not set in $C"; exit 1; }
run "$C" overInterPhaseChangeDyMFoam
# Vapour cells next to the rotor hole walls clip alpha to 0 +- 1e-20; the
# sign of that round-off decides the MULES outflow test on the wall faces,
# so the two codes stay ~1e-7 apart here (not growing over the 10 steps).
CASE_TOL=1e-6 check "$C" 0.0001 alpha.water U p_rgh p k epsilon

# The same restarted after 5 steps. v2412's transient overset solvers load
# the stencil without updating it at start-up, so the turbulence model's
# validation evaluates nut with no donors: former acceptors keep Cmu k^2/eps,
# not the interpolated nut that was written. Must-fail control: Vela
# interpolating there (VELA_V2412_VALIDATE_INTERPOLATES=1).
C="$WORK/twoRotorsCavitRestart"
echo "== twoRotorsCavitRestart"
rm -rf "$C"
cp -r "$WORK/twoRotorsCavit" "$C"
find "$C" -maxdepth 1 -name "0.0*" -exec rm -rf {} +
sed -i 's/^endTime .*/endTime 5e-05;/; s/^writeInterval .*/writeInterval 5;/' "$C/system/controlDict"
run "$C" overInterPhaseChangeDyMFoam
sed -i 's/^startFrom .*/startFrom latestTime;/; s/^endTime .*/endTime 0.0001;/' "$C/system/controlDict"
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    rm -rf "$WORK/twoRotorsCavitRestartInterp"
    cp -r "$C" "$WORK/twoRotorsCavitRestartInterp"
fi
run "$C" overInterPhaseChangeDyMFoam
CASE_TOL=1e-6 check "$C" 0.0001 alpha.water U p_rgh p k epsilon nut
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    D="$WORK/twoRotorsCavitRestartInterp"
    (cd "$D" && VELA_V2412_VALIDATE_INTERPOLATES=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed in $D"; tail -20 "$D/log.vela"; exit 1; }
    if python3 "$COMPARE" "$D/0.0001" "$WORK/ref/twoRotorsCavitRestart/0.0001" 1e-6 U k nut > "$D/compare.txt"; then
        echo "  must-fail control (nut interpolated at start-up): PASSED, so the gate cannot see it"
        cat "$D/compare.txt"
        FAILED=1
    else
        echo "  must-fail control (nut interpolated at start-up): detected (as required)"
    fi
fi

# ---- overCompressibleInterDyMFoam (v2412's compressibleTwoSimpleRotors set-up
# on the overInterDyMFoam tutorial's mesh, which it shares)
C="$WORK/twoRotorsComp"
echo "== twoRotorsComp"
rm -rf "$C"
cp -r "$WORK/rotorsBase" "$C"
tighten "$C" 0.0001 5
sed -i 's/^application .*/application overCompressibleInterDyMFoam;/' "$C/system/controlDict"
python3 - "$C" <<'EOF'
import re, sys
c = sys.argv[1]
def write(path, body, cls="dictionary", obj=None):
    obj = obj or path.split("/")[-1]
    open(f"{c}/{path}", "w").write(
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class " + cls + ";\n    object " + obj + ";\n}\n\n" + body)
import os
os.remove(f"{c}/constant/transportProperties")
write("constant/thermophysicalProperties",
      "phases (water air);\n\npMin 10000;\n\nsigma\n{\n    type constant;\n    sigma 0.07;\n}\n")
def phase(eos, mw, extra, cp, mu, pr):
    return ("thermoType\n{\n    type heRhoThermo;\n    mixture pureMixture;\n    transport const;\n"
            "    thermo hConst;\n    equationOfState " + eos + ";\n    specie specie;\n"
            "    energy sensibleInternalEnergy;\n}\n\nmixture\n{\n    specie\n    {\n        molWeight " + mw +
            ";\n    }\n" + extra + "    thermodynamics\n    {\n        Cp " + cp + ";\n        Hf 0;\n    }\n"
            "    transport\n    {\n        mu " + mu + ";\n        Pr " + pr + ";\n    }\n}\n")
write("constant/thermophysicalProperties.water",
      phase("perfectFluid", "18.0", "    equationOfState\n    {\n        R 3000;\n        rho0 1027;\n    }\n",
            "4195", "3.645e-4", "2.289"))
write("constant/thermophysicalProperties.air", phase("perfectGas", "28.9", "", "1007", "1.84e-05", "0.7"))
p = f"{c}/constant/turbulenceProperties"
s = open(p).read()
s = re.sub(r"^simulationType\s+[^;]*;", "simulationType RAS;", s, flags=re.M)
open(p, "w").write(s)
cons = '    #includeEtc "caseDicts/setConstraintTypes"\n'
ov = "    overset\n    {\n        type overset;\n    }\n"
write("0/T", "dimensions [0 0 0 1 0 0 0];\n\ninternalField uniform 300;\n\nboundaryField\n{\n" + cons +
      '    "(hole|outlet|inlet)"\n    {\n        type fixedValue;\n        value $internalField;\n    }\n'
      "    walls\n    {\n        type fixedValue;\n        value uniform 400;\n    }\n" + ov + "}\n", "volScalarField")
write("0/p", "dimensions [1 -1 -2 0 0 0 0];\n\ninternalField uniform 1e5;\n\nboundaryField\n{\n" + cons +
      '    "(walls|hole|outlet|inlet)"\n    {\n        type calculated;\n        value $internalField;\n    }\n' +
      ov + "}\n", "volScalarField")
write("0/alphat", "dimensions [1 -1 -1 0 0 0 0];\n\ninternalField uniform 0;\n\nboundaryField\n{\n" + cons +
      '    "(outlet|inlet)"\n    {\n        type calculated;\n        value $internalField;\n    }\n'
      '    "(walls|hole)"\n    {\n        type compressible::alphatWallFunction;\n        value $internalField;\n    }\n' +
      ov + "}\n", "volScalarField")
p = f"{c}/0/p_rgh"
s = open(p).read()
s = re.sub(r"internalField\s+uniform\s+[^;]+;", "internalField uniform 1e5;", s)
open(p, "w").write(s)
p = f"{c}/system/fvSchemes"
s = open(p).read()
s = s.replace("div(phi,epsilon)", "div(rhoPhi,epsilon)").replace("div(phi,k)", "div(rhoPhi,k)")
s = re.sub(r"(divSchemes\s*\{)", r"\1\n    div(rhoPhi,T) Gauss upwind;\n    div(rhoPhi,K) Gauss upwind;\n"
           r"    div((phi+meshPhi),p) Gauss linear;", s, count=1)
s = re.sub(r"(oversetInterpolation\s*\{[^}]*method\s+)\w+;", r"\1inverseDistance;", s)
open(p, "w").write(s)
p = f"{c}/system/fvSolution"
s = open(p).read()
s = s.replace('"(U|k|epsilon)"', '"(U|k|epsilon|T)"').replace('"(U|k|epsilon)Final"', '"(U|k|epsilon|T)Final"')
for k in ("correctPhi", "ddtCorr", "pRefPoint", "pRefValue"):
    s = re.sub(rf"^\s*{k}\s+[^;]*;\n", "", s, flags=re.M)
open(p, "w").write(s)
EOF
grep -q "inverseDistance" "$C/system/fvSchemes" || { echo "overset method not set in $C"; exit 1; }
run "$C" overCompressibleInterDyMFoam
# The interface curvature (-div of the normalised alpha gradient) turns
# round-off in alpha (cells at 0 or 1 +- 1e-14, and the alpha predictor's
# smoother, which takes one more sweep here than v2412's) into ~1e-3 of
# the tiny curvature of nearly uniform cells: the codes stay ~2e-7 apart
# (flat over the steps). With sigma 0 they agree to 1e-9.
CASE_TOL=1e-6 check "$C" 0.0005 alpha.water U p_rgh T k epsilon

# ---- overRhoPimpleDyMFoam twoSimpleRotors
C="$WORK/twoRotorsRho"
echo "== twoRotorsRho"
rm -rf "$WORK/rhoTut"
cp -r "$TUT/compressible/overRhoPimpleDyMFoam/twoSimpleRotors" "$WORK/rhoTut"
chmod -R u+w "$WORK/rhoTut"
TUT=$WORK
prep "$C" rhoTut
TUT=$TUTSAVE
tighten "$C" 2e-5 5
run "$C" overRhoPimpleDyMFoam
check "$C" 0.0001 U p T cellTypes

# ---- overBuoyantPimpleDyMFoam movingBox
C="$WORK/movingBox"
echo "== movingBox"
rm -rf "$WORK/boxTut"
cp -r "$TUT/heatTransfer/overBuoyantPimpleDyMFoam/movingBox" "$WORK/boxTut"
chmod -R u+w "$WORK/boxTut"
TUT=$WORK
prep "$C" boxTut
TUT=$TUTSAVE
tighten "$C" 0.001 5
rm -rf "$WORK/movingBoxBase"
cp -r "$C" "$WORK/movingBoxBase"
run "$C" overBuoyantPimpleDyMFoam
check "$C" 0.005 U p_rgh T cellTypes
# v2412 interpolates rho*U at the acceptors before correctRhoUf. Faces between
# an acceptor and a hole keep a 4e-8 round-off difference, so rhoUf has its
# own tolerance (without the rule it is 5e-5 off).
CHECK_NAME=movingBoxRhoUf CASE_TOL=1e-7 check "$C" 0.005 rhoUf

# The same on 4 processors, the cuts through hole cells next to acceptors,
# against the same v2412 results. v2412 keeps p_rgh's processor values from
# its solve, and its field algebra carries them through p = p_rgh + rho*gh,
# the closed-domain shift and p_rgh = p - rho*gh; rho = thermo.rho() gives
# rho the thermo's. Without the first, the processor values miss the level
# shifts and p drifts 3.6 Pa in 5 steps; without the second, the gravity
# flux differs across the cuts. T is not compared: a limiter on the flat
# initial field is decided by round-off there (v2412's own 4-processor run
# is 8e-3 K off its serial one). Controls: VELA_OVERSET_HELD_PRESSURE=0 and
# VELA_RHO_THERMO_HELD=1 must fail.
if [ "${MAKE_REFERENCE:-0}" != 1 ] && command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    for leg in fixed heldPressure staleRho; do
        D="$WORK/movingBoxParallel-$leg"
        echo "== movingBox on 4 processors ($leg)"
        rm -rf "$D"
        cp -r "$WORK/movingBoxBase" "$D"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 4;' 'method hierarchical;' 'coeffs { n (2 2 1); order xyz; }' > "$D/system/decomposeParDict"
        envs=()
        [ $leg = heldPressure ] && envs=(VELA_OVERSET_HELD_PRESSURE=0)
        [ $leg = staleRho ] && envs=(VELA_RHO_THERMO_HELD=1)
        (cd "$D" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            env "${envs[@]}" OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { echo "decomposed vela failed in $D"; tail -20 "$D"/log.*; exit 1; }
        if [ $leg = fixed ]; then
            CHECK_NAME=movingBox CASE_TOL=1e-7 check "$D" 0.005 U p_rgh cellTypes
        else
            mkdir -p "$WORK/ref/movingBox/0.005"
            for f in U p_rgh; do gunzip -c "$REF/movingBox/$f.gz" > "$WORK/ref/movingBox/0.005/$f"; done
            if python3 "$COMPARE" "$D/0.005" "$WORK/ref/movingBox/0.005" 1e-7 U p_rgh > "$D/log.compare" 2>&1; then
                echo "  must-fail control ($leg): PASSED, so the gate cannot see it"
                FAILED=1
            else
                echo "  must-fail control ($leg): detected (as required)"
            fi
        fi
    done
fi

# ---- must-fail control: a faster first rotor
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    echo "== must-fail control (twoRotorsInter, rotor 1 speed +0.1%)"
    C="$WORK/twoRotorsInterFast"
    rm -rf "$C"
    cp -r "$WORK/rotorsBase" "$C"
    tighten "$C" 0.0002 5
    sed -i 's/^simulationType.*/simulationType laminar;/' "$C/constant/turbulenceProperties"
    python3 - "$C/constant/dynamicMeshDict" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
m = re.search(r"omega\s+([-0-9.eE+]+)\s*;", s)
s = s[:m.start(1)] + repr(float(m.group(1)) * 1.001) + s[m.end(1):]
open(p, "w").write(s)
EOF
    OMP_NUM_THREADS=1 run "$C" overInterDyMFoam
    mkdir -p "$WORK/ref/twoRotorsInterFast/0.001"
    cp "$WORK/ref/twoRotorsInter/0.001/"* "$WORK/ref/twoRotorsInterFast/0.001/"
    if python3 "$COMPARE" "$C/0.001" "$WORK/ref/twoRotorsInterFast/0.001" "$TOL" alpha.water U p_rgh > /dev/null; then
        echo "  must-fail control: NOT detected"
        FAILED=1
    else
        echo "  must-fail control: detected (as required)"
    fi
fi

# ---- Cases written by the ESI releases before v2412 (the banner says
# which). ESI v2212 rewrote overset (the coupled overset patch, POROUS
# cells, the over* solvers as v2412 has them); v2312 added
# GeometricField::correctLocalBoundaryConditions, from which every field
# result is interpolated at the acceptors (v2212-v2306 leave results as
# computed; fvMatrix::A/H still interpolate, as they evaluate their
# boundaries). v2206 and older keep v1912's overset. References: OpenFOAM
# v2306 (rotatingSquareV2306) and v2212 (twoRotorsInterV2212,
# movingBoxV2212) on these cases, written with MAKE_REFERENCE_ESI=1
# OF2306=<v2306 etc/bashrc> OF2212=<v2212 etc/bashrc>. Must-fail controls:
# the same cases with the next release's banner (v2312, v2206) must FAIL.
setBanner() {
    grep -rl "Version:  v2412" "$1" --include='*' | while read -r f; do sed -i "s/Version:  v2412/Version:  $2/" "$f"; done
}
esiRun() {
    local c=$1 app=$2 rc=$3
    if [ "${MAKE_REFERENCE_ESI:-0}" = 1 ]; then
        [ -f "$rc" ] || { echo "MAKE_REFERENCE_ESI=1 needs OF2306 and OF2212"; exit 1; }
        (cd "$c" && bash -c "source '$rc' >/dev/null 2>&1 && $app" > log.of 2>&1) ||
            { echo "$app failed in $c"; tail -20 "$c/log.of"; exit 1; }
    else
        run "$c" "$app"
    fi
}
esiCheck() {
    if [ "${MAKE_REFERENCE_ESI:-0}" = 1 ]; then MAKE_REFERENCE=1 check "$@"; else check "$@"; fi
}
# esiControl case time ref fields...: a run that must differ from ref.
esiControl() {
    local c=$1 t=$2 ref=$3
    shift 3
    [ "${MAKE_REFERENCE_ESI:-0}" = 1 ] && return
    if python3 "$COMPARE" "$c/$t" "$WORK/ref/$ref/$t" "$TOL" "$@" > /dev/null; then
        echo "  must-fail control ($(basename "$c")): NOT detected"
        FAILED=1
    else
        echo "  must-fail control ($(basename "$c")): detected (as required)"
    fi
}
if [ "${MAKE_REFERENCE:-0}" != 1 ]; then
    echo "== rotatingSquareV2306 (control: v2312 banner)"
    for b in v2306 v2312; do
        C="$WORK/rotatingSquare${b^^}"
        rotatingSquare "$C" "Gauss linear" 3
        setBanner "$C" "$b"
        if [ "$b" = v2306 ]; then
            esiRun "$C" overPimpleDyMFoam "${OF2306:-}"
            esiCheck "$C" 0.06 U p cellTypes
        else
            [ "${MAKE_REFERENCE_ESI:-0}" = 1 ] || run "$C" overPimpleDyMFoam
            esiControl "$C" 0.06 rotatingSquareV2306 U p
        fi
    done
    echo "== twoRotorsInterV2212 and movingBoxV2212 (control: v2206 banner)"
    for b in v2212 v2206; do
        C="$WORK/twoRotorsInter${b^^}"
        rm -rf "$C"
        cp -r "$WORK/rotorsBase" "$C"
        tighten "$C" 0.0002 5
        sed -i 's/^simulationType.*/simulationType laminar;/' "$C/constant/turbulenceProperties"
        setBanner "$C" "$b"
        if [ "$b" = v2212 ]; then
            esiRun "$C" overInterDyMFoam "${OF2212:-}"
            esiCheck "$C" 0.001 alpha.water U p_rgh p cellTypes
        else
            # v1912's start-up flux correction solves pcorr through the
            # overset solve (an asymmetric matrix): no PCG.
            python3 - "$C/system/fvSolution" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"(\n\s*pcorr\s*\{[^}]*?)solver\s+PCG;([^}]*?)preconditioner\s+DIC;",
           r"\1solver PBiCGStab;\2preconditioner DILU;", s, count=1)
open(p, "w").write(s)
EOF
            [ "${MAKE_REFERENCE_ESI:-0}" = 1 ] || run "$C" overInterDyMFoam
            esiControl "$C" 0.001 twoRotorsInterV2212 alpha.water U p_rgh
        fi
    done
    C="$WORK/movingBoxV2212"
    rm -rf "$C"
    cp -r "$WORK/movingBoxBase" "$C"
    setBanner "$C" v2212
    esiRun "$C" overBuoyantPimpleDyMFoam "${OF2212:-}"
    esiCheck "$C" 0.005 U p_rgh T cellTypes
fi

if [ "$FAILED" != 0 ]; then
    echo "== overset v2412 validation FAILED"
    exit 1
fi
echo "== all overset v2412 validation gates passed"
