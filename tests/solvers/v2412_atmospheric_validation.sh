#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's atmospheric boundary layer conditions
# and actuation disks, which OpenFOAM v1912, which CI installs, has in
# other forms or not at all: atmBoundaryLayerInlet{Velocity,K,Epsilon,
# Omega} with the ground at the lowest patch point plus `d` and the k and
# epsilon factor sqrt(C1 ln((z - ground + z0)/z0) + C2); atmNutkWallFunction;
# epsilonWallFunction and omegaWallFunction with their own Cmu and kappa
# (v1912 takes the nut wall function's); nut wall functions with kappa 0.4;
# actuationDiskSource variants Froude and variableScaling, monitored at
# points, with Cp and Ct Function1s of the reference speed, and their
# postProcessing/<disk>/0/actuationDiskSource.dat. The results are compared
# with what OpenFOAM v2412 computed for the same cases, stored in
# tests/solvers/data/v2412Atmospheric (17 digits).
#
# The cases: simpleFoam over a 2-D 300 x 60 m strip (60 x 24 x 1 cells,
# graded towards the ground, the ground at z = 3 m), Uref 10 m/s at Zref
# 20 m, z0 0.1 m, d 0.2 m, 8 SIMPLE iterations; kEpsilon with two disks
# (Froude and variableScaling) and kOmegaSST with one (variableScaling).
# Fields within 1e-9 of their largest reference value, the disk tables
# within 1e-9 of each row's largest value.
# The kEpsilon case also runs decomposed (simple 5 1 1: each disk and its
# monitor points on other processes; reconstructPar), against v2412's
# decomposed run.
# Must-fail control: the first disk's Ct 0.58 -> 0.59 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_atmospheric_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_atmospheric_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_atmospheric_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Atmospheric"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_ATM_TOL:-1e-9}
END=8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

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

abl() {  # the inlet profile entries
    cat <<'EOF'
        flowDir (1 0 0); zDir (0 0 1); Uref 10; Zref 20; z0 uniform 0.1; d uniform 0.2;
        kappa 0.4; Cmu 0.09; C1 0.2; C2 1.1;
EOF
}

boundaryOf() {  # inlet ground top outlet front/back entries for a field
    printf 'boundaryField\n{\n    inlet\n    {\n%s\n    }\n    ground { %s }\n    top { %s }\n    outlet { %s }\n    frontAndBack { type empty; }\n}\n' \
        "$1" "$2" "$3" "$4"
}

makeCase() {  # dir model(kEpsilon|kOmegaSST) Ct1
    local c=$1 model=$2 ct=$3
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ( (0 0 3) (300 0 3) (300 10 3) (0 10 3) (0 0 63) (300 0 63) (300 10 63) (0 10 63) );
blocks ( hex (0 1 2 3 4 5 6 7) (60 1 24) simpleGrading (1 1 8) );
edges ();
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    ground { type wall; faces ((0 3 2 1)); }
    top { type patch; faces ((4 5 6 7)); }
    frontAndBack { type empty; faces ((0 1 5 4) (3 7 6 2)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(U|k|epsilon|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent no; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; "(k|epsilon|omega)" 0.7; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1.5e-5;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo "simulationType RAS; RAS { RASModel $model; turbulence on; printCoeffs off; }"; } \
        > "$c/constant/turbulenceProperties"
    { header dictionary fvOptions
      cat <<EOF
disk1
{
    type actuationDiskSource;
    variant Froude;
    selectionMode points;
    points ((100 5 15) (100 5 18) (100 5 21));
    diskArea 40;
    diskDir constant (1 0 0);
    Cp 0.386;
    Ct $ct;
    monitorMethod points;
    monitorCoeffs { points ((50 5 15) (50 5 20)); }
}
disk2
{
    type actuationDiskSource;
    variant variableScaling;
    selectionMode points;
    points ((200 5 25) (200 5 28));
    diskArea 30;
    diskDir (1 0 0);
    Cp table ((0 0.4) (20 0.5));
    Ct 0.6;
    upstreamPoint (150 5 25);
}
EOF
    } > "$c/constant/fvOptions"
    if [ "$model" = kOmegaSST ]; then sed -i '/^disk1/,/^}/d' "$c/constant/fvOptions"; fi
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (8 0 0);"
      boundaryOf "        type atmBoundaryLayerInletVelocity;
$(abl)" "type noSlip;" "type slip;" "type inletOutlet; inletValue uniform (0 0 0); value uniform (8 0 0);"
    } > "$c/0/U"
    { header volScalarField p
      echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;"
      boundaryOf "        type zeroGradient;" "type zeroGradient;" "type slip;" "type fixedValue; value uniform 0;"
    } > "$c/0/p"
    { header volScalarField k
      echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 1;"
      boundaryOf "        type atmBoundaryLayerInletK;
$(abl)" "type kqRWallFunction; value uniform 1;" "type slip;" "type inletOutlet; inletValue uniform 1; value uniform 1;"
    } > "$c/0/k"
    { header volScalarField nut
      echo "dimensions [0 2 -1 0 0 0 0]; internalField uniform 0;"
      boundaryOf "        type calculated; value uniform 0;" \
          "type atmNutkWallFunction; kappa 0.4; Cmu 0.09; z0 uniform 0.1; value uniform 0;" "type slip;" \
          "type calculated; value uniform 0;"
    } > "$c/0/nut"
    if [ "$model" = kEpsilon ]; then
        { header volScalarField epsilon
          echo "dimensions [0 2 -3 0 0 0 0]; internalField uniform 0.01;"
          boundaryOf "        type atmBoundaryLayerInletEpsilon;
$(abl)" "type epsilonWallFunction; kappa 0.4; Cmu 0.09; value uniform 0.01;" "type slip;" \
              "type inletOutlet; inletValue uniform 0.01; value uniform 0.01;"
        } > "$c/0/epsilon"
    else
        { header volScalarField omega
          echo "dimensions [0 0 -1 0 0 0 0]; internalField uniform 0.1;"
          boundaryOf "        type atmBoundaryLayerInletOmega;
$(abl)" "type omegaWallFunction; kappa 0.4; Cmu 0.09; value uniform 0.1;" "type slip;" \
              "type inletOutlet; inletValue uniform 0.1; value uniform 0.1;"
        } > "$c/0/omega"
    fi
}

decomposeDict() {
    { header dictionary decomposeParDict
      echo "numberOfSubdomains 5; method simple; coeffs { n (5 1 1); }"; } > "$1/system/decomposeParDict"
    # (decomposePar reads the inlet conditions with their library)
    echo "libs (atmosphericModels);" >> "$1/system/controlDict"
}

fieldsOf() { [ "$1" = kEpsilon ] && echo "U p k epsilon nut" || echo "U p k omega nut"; }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for model in kEpsilon kOmegaSST; do
        of=$WORK/of_$model
        makeCase "$of" $model 0.58
        (cd "$of" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.run 2>&1) ||
            { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
        mkdir -p "$REF/$model/$END"
        for f in $(fieldsOf $model); do cp "$of/$END/$f" "$REF/$model/$END/"; done
        cp -r "$of/postProcessing" "$REF/$model/"
    done
    of=$WORK/of_par
    makeCase "$of" kEpsilon 0.58
    decomposeDict "$of"
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 5 simpleFoam -parallel > log.run 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    mkdir -p "$REF/kEpsilonPar/$END"
    for f in $(fieldsOf kEpsilon); do cp "$of/$END/$f" "$REF/kEpsilonPar/$END/"; done
    cp -r "$of/postProcessing" "$REF/kEpsilonPar/"
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
runPar() {
    local c=$1
    decomposeDict "$c"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        ${MPIRUN:-mpirun --oversubscribe} -np 5 "$BUILD/vela" -case . -parallel -strict > log.run 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
fail=0
for model in kEpsilon kOmegaSST kEpsilonPar; do
    c=$WORK/$model
    makeCase "$c" ${model%Par} 0.58
    if if [ "$model" = kEpsilonPar ]; then runPar "$c"; else runCase "$c" -strict; fi; then
        echo "-- $model"
        # shellcheck disable=SC2046
        python3 "$FIELDS" "$c/$END" "$REF/$model/$END" "$TOL" $(fieldsOf ${model%Par}) || fail=1
        python3 - "$c" "$REF/$model" "$TOL" <<'PY' || fail=1
import re, sys
from pathlib import Path
# The disk tables: the same lines, words and numbers within rtol of each
# row's largest value.
vela, ref, tol = Path(sys.argv[1]), Path(sys.argv[2]), float(sys.argv[3])
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
bad = 0
refs = sorted(ref.glob("postProcessing/*/0/*.dat"))
if not refs:
    print(f"  no stored disk tables under {ref}/postProcessing"); bad = 1
for rf in refs:
    vf = vela / rf.relative_to(ref)
    if not vf.exists():
        print(f"  {rf.relative_to(ref)}: missing"); bad = 1; continue
    a, b = vf.read_text().splitlines(), rf.read_text().splitlines()
    worst = 0.0
    if len(a) != len(b):
        print(f"  {rf.relative_to(ref)}: {len(a)} lines, reference {len(b)}"); bad = 1; continue
    for la, lb in zip(a, b):
        if lb.startswith("#"):
            if la != lb:
                print(f"  {rf.relative_to(ref)}: header {la!r} vs {lb!r}"); bad = 1
            continue
        xa, xb = [float(x) for x in num.findall(la)], [float(x) for x in num.findall(lb)]
        if len(xa) != len(xb) or num.sub("", la).split() != num.sub("", lb).split():
            print(f"  {rf.relative_to(ref)}: row layout {la!r} vs {lb!r}"); bad = 1; continue
        m = max(max(abs(x) for x in xb), 1e-300)
        worst = max(worst, max(abs(x - y) for x, y in zip(xa, xb)) / m)
    ok = worst <= tol
    print(f"  {rf.relative_to(ref)}: rel {worst:.2e}" + ("" if ok else "  FAILED"))
    bad |= not ok
sys.exit(bad)
PY
    else
        fail=1
    fi
done
ctl=$WORK/kEpsilon_control
makeCase "$ctl" kEpsilon 0.59
if runCase "$ctl"; then
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$ctl/$END" "$REF/kEpsilon/$END" "$TOL" $(fieldsOf kEpsilon) > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (Ct 0.58 -> 0.59) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (Ct 0.58 -> 0.59): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "v2412 atmospheric validation: PASS" ||
    { echo "v2412 atmospheric validation: FAIL"; exit 1; }
