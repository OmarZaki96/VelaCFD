#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's potential free surface in the
# isothermalFluid module (`solver isothermalFluid;` with a waveSurfacePressure
# p_rgh and a pressureInletOutletParSlipVelocity U on the free surface),
# after the potentialFreeSurfaceOscillatingBox and
# potentialFreeSurfaceMovingOscillatingBox tutorials. OpenFOAM v1912, which
# CI installs, has potentialFreeSurfaceFoam instead (other algorithm: no
# energy, a v1912 zeta old-time store, its own time-step rule), so the cases
# are compared with results OpenFOAM 13's foamRun computed for the same
# cases, stored gzipped in tests/multiphase/data/foundationPotentialFreeSurface.
#
# The tutorials cut the box out of a graded mesh with subsetMesh and
# createPatch; here the same geometry, shortened to 2 m, is built directly
# by blockMesh (5 blocks around the box, 0.05 m cells, 776 cells).
#
# Cases (water, rho 1000, laminar, adjustable time step maxCo 0.4):
#   static  the box is fixed; its faces blow and suck with a ramped sine
#           normal velocity (fixedNormalInletOutletVelocity, OpenFOAM 13's
#           sine Function1: amplitude, frequency, start, level), 1.5 s
#   moving  the box bottom oscillates (oscillatingDisplacement, 0.05 m,
#           1 Hz), displacementLaplacian motion with inverseDistance
#           diffusivity, correctPhi, movingWallVelocity on the box, 1.5 s:
#           rhoUf, divrhoU and pcorr of OpenFOAM 13's moving fluid, and
#           the free-surface velocity's snGrad from its coefficients when
#           the flux at a face turns inward
# Both compare U, p_rgh, p and the free-surface height zeta (its
# freeSurface values; the internal field stays zero) at 1.5 s, and
# the time steps (OpenFOAM 13's foamRun rule) of the whole run. The
# poolHeight surfaceFieldValue (a box of free-surface faces from a zone
# generator) and forces function objects run too.
# Must-fail controls: the static box blowing 1% harder (amplitude 0.025 ->
# 0.02525) and the moving box oscillating 1% further (0.05 -> 0.0505)
# against the references must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/multiphase/foundation_potential_free_surface_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_potential_free_surface_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_potential_free_surface_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPotentialFreeSurface"
FIELDS="$HERE/../solvers/compare_fields.py"
# VelaCFD agrees with OpenFOAM 13 to round-off (1e-14 in U, 1e-13 in p_rgh
# relative).
TOL=${VELA_PFS13_TOL:-1e-9}
END=1.5
COMPARED="U p_rgh p zeta"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# Vertex index of (i, j, k): x = 0 0.1 0.4 2, y = 0 0.8 1, z = 0 0.1.
v() { echo $(($3 * 12 + $2 * 4 + $1)); }
hexOf() {  # i j nx ny
    local i=$1 j=$2
    echo "hex ($(v $i $j 0) $(v $((i + 1)) $j 0) $(v $((i + 1)) $((j + 1)) 0) $(v $i $((j + 1)) 0)" \
        "$(v $i $j 1) $(v $((i + 1)) $j 1) $(v $((i + 1)) $((j + 1)) 1) $(v $i $((j + 1)) 1)) ($3 $4 1) simpleGrading (1 1 1)"
}
top() { echo "($(v $1 $2 0) $(v $1 $2 1) $(v $(($1 + 1)) $2 1) $(v $(($1 + 1)) $2 0))"; }      # +y face at row j
bottom() { echo "($(v $(($1 + 1)) $2 0) $(v $(($1 + 1)) $2 1) $(v $1 $2 1) $(v $1 $2 0))"; }   # -y face at row j
left() { echo "($(v $1 $2 0) $(v $1 $2 1) $(v $1 $(($2 + 1)) 1) $(v $1 $(($2 + 1)) 0))"; }     # -x face at column i
right() { echo "($(v $1 $(($2 + 1)) 0) $(v $1 $(($2 + 1)) 1) $(v $1 $2 1) $(v $1 $2 0))"; }    # +x face at column i
front() { echo "($(v $1 $2 0) $(v $1 $(($2 + 1)) 0) $(v $(($1 + 1)) $(($2 + 1)) 0) $(v $(($1 + 1)) $2 0))"; }
back() { echo "($(v $1 $2 1) $(v $(($1 + 1)) $2 1) $(v $(($1 + 1)) $(($2 + 1)) 1) $(v $1 $(($2 + 1)) 1))"; }

blockMeshDict() {  # moving(yes|no)
    header dictionary blockMeshDict
    echo "convertToMeters 1;"
    echo "vertices ("
    for k in 0 1; do for j in 0 1 2; do for i in 0 1 2 3; do
        local xs=(0 0.1 0.4 2) ys=(0 0.8 1) zs=(0 0.1)
        echo "    (${xs[$i]} ${ys[$j]} ${zs[$k]})"
    done; done; done
    echo ");"
    echo "blocks ("
    echo "    $(hexOf 0 0 2 16)"; echo "    $(hexOf 1 0 6 16)"; echo "    $(hexOf 2 0 32 16)"
    echo "    $(hexOf 0 1 2 4)"; echo "    $(hexOf 2 1 32 4)"
    echo ");"
    echo "boundary ("
    echo "    freeSurface { type wall; faces ($(top 0 2) $(top 2 2)); }"
    echo "    leftWall { type wall; faces ($(left 0 0) $(left 0 1)); }"
    echo "    rightWall { type wall; faces ($(right 3 0) $(right 3 1)); }"
    echo "    bottomWall { type wall; faces ($(bottom 0 0) $(bottom 1 0) $(bottom 2 0)); }"
    if [ "$1" = yes ]; then
        echo "    floatingObject { type wall; faces ($(right 1 1) $(left 2 1)); }"
        echo "    floatingObjectBottom { type wall; faces ($(top 1 1)); }"
    else
        echo "    floatingObject { type wall; faces ($(right 1 1) $(left 2 1) $(top 1 1)); }"
    fi
    echo "    frontAndBack { type empty; faces ("
    for b in "0 0" "1 0" "2 0" "0 1" "2 1"; do echo "        $(front $b) $(back $b)"; done
    echo "    ); }"
    echo ");"
}

scalarField() {  # name dims value freeSurfaceType wallType objectType
    header volScalarField "$1"
    cat <<EOF
dimensions $2;
internalField uniform $3;
boundaryField
{
    freeSurface { type $4; value uniform $3; }
    ".*Wall" { type $5; value uniform $3; }
    "floatingObject.*" { type $6; value uniform $3; }
    frontAndBack { type empty; }
}
EOF
}

makeCase() {  # dir moving(yes|no)
    local c=$1 moving=$2
    mkdir -p "$c/0" "$c/constant" "$c/system"
    blockMeshDict "$moving" > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver isothermalFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl adjustableRunTime; writeInterval 0.5;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
adjustTimeStep yes; maxCo 0.4; maxDeltaT 1;
functions
{
    forces
    {
        type forces; libs ("libforces.so"); writeControl writeTime;
        patches (floatingObject); rho rhoInf; log yes; rhoInf 1000; CofR (0 0 0);
    }
    poolHeight
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; log yes; writeFields no;
        faceZone { type box; box (-100 0.9 -100) (0.2 100 100); zone { type patch; patch freeSurface; } }
        operation areaAverage; fields (zeta);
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
    default none;
    div(phi,U) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(meshPhi,p) Gauss linear;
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
    "cellDisplacement.*" { solver GAMG; tolerance 1e-14; relTol 0; smoother GaussSeidel; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }
    "rho.*" { solver diagonal; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
}
PIMPLE { correctPhi yes; momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary momentumTransport
      echo "simulationType laminar;"
    } > "$c/constant/momentumTransport"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { rho 1000; }
    thermodynamics { Cv 4184; hf 0; }
    transport { mu 1e-3; Pr 1; }
}
EOF
    } > "$c/constant/physicalProperties"
    scalarField T "[0 0 0 1 0 0 0]" 300 calculated calculated calculated > "$c/0/T"
    scalarField p "[1 -1 -2 0 0 0 0]" 0 calculated calculated calculated > "$c/0/p"
    scalarField p_rgh "[1 -1 -2 0 0 0 0]" 0 waveSurfacePressure fixedFluxPressure fixedFluxPressure > "$c/0/p_rgh"
    if [ "$moving" = yes ]; then
        { header volVectorField U
          cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    freeSurface { type pressureInletOutletParSlipVelocity; value uniform (0 0 0); }
    ".*Wall" { type noSlip; }
    "floatingObject.*" { type movingWallVelocity; value uniform (0 0 0); }
    frontAndBack { type empty; }
}
EOF
        } > "$c/0/U"
        { header pointVectorField pointDisplacement
          cat <<'EOF'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    freeSurface { type uniformFixedValue; uniformValue (0 0 0); }
    leftWall { type fixedNormalSlip; n (-1 0 0); }
    rightWall { type uniformFixedValue; uniformValue (0 0 0); }
    bottomWall { type uniformFixedValue; uniformValue (0 0 0); }
    floatingObject { type fixedNormalSlip; n (1 0 0); }
    floatingObjectBottom { type oscillatingDisplacement; amplitude (0 -0.05 0); omega 6.2831853; value uniform (0 0 0); }
    frontAndBack { type empty; }
}
EOF
        } > "$c/0/pointDisplacement"
        { header dictionary dynamicMeshDict
          cat <<'EOF'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver displacementLaplacian;
    diffusivity inverseDistance 1(floatingObjectBottom);
}
EOF
        } > "$c/constant/dynamicMeshDict"
    else
        { header volVectorField U
          cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    freeSurface { type pressureInletOutletParSlipVelocity; value uniform (0 0 0); }
    ".*Wall" { type noSlip; }
    floatingObject
    {
        type fixedNormalInletOutletVelocity;
        fixTangentialInflow false;
        normalVelocity
        {
            type uniformFixedValue;
            uniformValue
            {
                type scale;
                scale { type linearRamp; start 0; duration 10; }
                value { type sine; amplitude (0 0.025 0); frequency 1; start 0; level (0 0 0); }
            }
            value uniform (0 0 0);
        }
        value uniform (0 0 0);
    }
    frontAndBack { type empty; }
}
EOF
        } > "$c/0/U"
    fi
}

deltaTs() {  # log -> the deltaT values, one per line
    sed -n 's/^deltaT = //p' "$1"
}

CASES="static moving"
movingOf() { [ "$1" = moving ] && echo yes || echo no; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for name in $CASES; do
        c=$WORK/$name
        rm -rf "${c:?}"; makeCase "$c" "$(movingOf "$name")"
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $name"; exit 1; }
        mkdir -p "$REF/$name"
        deltaTs "$c/log.foamRun" > "$REF/$name/deltaT"
        for f in $COMPARED; do gzip -9 -c "$c/$END/$f" > "$REF/$name/$f.gz"; done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

refDir() {  # name -> an unpacked copy of the reference
    local d=$WORK/ref/$1
    rm -rf "$d"; mkdir -p "$d"
    for f in $COMPARED; do gunzip -c "$REF/$1/$f.gz" > "$d/$f"; done
    echo "$d"
}

fail=0
zetaCompare() {  # vela-time-dir ref-time-dir: zeta's freeSurface values
    python3 - "$1/zeta" "$2/zeta" "$TOL" <<'PY'
import re, sys
def patch(path, name="freeSurface"):
    s = open(path).read()
    i = s.index("\n    " + name + "\n")
    blk = s[i:s.index("\n    }", i)]
    m = re.search(r"value\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", blk)
    if not m:
        m = re.search(r"value\s+uniform\s+\(([^)]*)\)", blk)
        return [[float(x) for x in m.group(1).split()]]
    return [[float(x) for x in t.split()] for t in re.findall(r"\(([^()]*)\)", blk[m.end():])][: int(m.group(1))]
a, b, tol = patch(sys.argv[1]), patch(sys.argv[2]), float(sys.argv[3])
ref = max(max(abs(x) for x in v) for v in b)
d = max(max(abs(x - y) for x, y in zip(u, v)) for u, v in zip(a, b))
ok = len(a) == len(b) and ref > 0 and d <= tol * ref
print(f"  zeta (freeSurface): max |diff| = {d:.3e} (max |ref| = {ref:.3e}, rel {d / ref if ref else 0:.2e})"
      + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}
compare() {  # label vela-time-dir ref-name
    local r
    r=$(refDir "$3")
    if python3 "$FIELDS" "$2" "$r" "$TOL" U p_rgh p && zetaCompare "$2" "$r"; then
        echo "PASS $1"
    else
        echo "FAIL $1"; return 1
    fi
}
runVela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

for name in $CASES; do
    c=$WORK/$name
    rm -rf "${c:?}"; makeCase "$c" "$(movingOf "$name")"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed for $name"; exit 1; }
    runVela "$c"
    compare "$name" "$c/$END" "$name" || fail=1
    if diff <(deltaTs "$c/log.vela") "$REF/$name/deltaT" > "$c/deltaT.diff"; then
        echo "PASS $name time steps ($(wc -l < "$REF/$name/deltaT") as OpenFOAM 13)"
    else
        echo "FAIL $name: time steps differ from OpenFOAM 13"; head "$c/deltaT.diff"; fail=1
    fi
done

# Must-fail controls: 1% stronger forcing.
control() {  # name sed-expression file label
    local c=$WORK/${1}Control
    rm -rf "${c:?}"; cp -r "$WORK/$1" "$c"; rm -rf "${c:?}"/[1-9]* "${c:?}"/0.[0-9]*
    sed -i "$2" "$c/$3"
    runVela "$c"
    if compare "control ($4)" "$c/$END" "$1" > "$c/compare.log" 2>&1; then
        cat "$c/compare.log"
        echo "must-fail control PASSED: the comparison cannot see $4"; fail=1
    else
        echo "PASS must-fail control ($4)"
    fi
}
control static 's/amplitude (0 0.025 0)/amplitude (0 0.02525 0)/' 0/U "static amplitude 0.02525"
control moving 's/amplitude (0 -0.05 0)/amplitude (0 -0.0505 0)/' 0/pointDisplacement "moving amplitude 0.0505"

[ $fail = 0 ] && echo "foundationPotentialFreeSurface: all cases passed" || { echo "foundationPotentialFreeSurface: FAILED"; exit 1; }
