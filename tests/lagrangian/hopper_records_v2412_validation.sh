#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of v2412's manualInjection timing and the pair-collision
# records that depend on it (the setup of v2412's hopper tutorial). v2412's
# manualInjection ends at SOI + SMALL (v1912: ROOTVSMALL), so the parcels'
# injection times spread over 1e-15 s in parcel order: their ages, first
# step lengths and so velocities differ in the last digits, and with
# parcels that start exactly touching, which contacts the collision model
# records follows those digits.
#
# Case: a 0.03 x 0.06 x 0.0064 m box (5 x 10 x 1 cells, walls) of still air
# (icoUncoupledKinematicParcelFoam); 32 parcels of 6 mm on a touching
# lattice (4 columns of 8), gravity, sphereDrag, pairSpringSliderDashpot and
# wallLocalSpringSliderDashpot; 40 steps of 5e-5 s, written at 1e-3 and
# 2e-3 s with 17 digits. Checked against the stored v2412 output: positions,
# U and age (relative 1e-13), and every collisionRecords field (the same
# records in the same order, values relative 1e-13).
# Must-fail control: the same case in the v1912 dialect
# (VELA_OPENFOAM_DIALECT=v1912), whose ages differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/hopper_records_v2412_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "hopper_records_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: hopper_records_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/hopperRecordsV2412"
CLOUD="$HERE/compare_cloud.py"
TIMES="0.001 0.002"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.001;
vertices ((0 0 0) (30 0 0) (30 60 0) (0 60 0) (0 0 6.4) (30 0 6.4) (30 60 6.4) (0 60 6.4));
blocks (hex (0 1 2 3 4 5 6 7) (5 10 1) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
    frontAndBack { type wall; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict; cat <<'X'
application     icoUncoupledKinematicParcelFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.002;
deltaT          5e-05;
writeControl    runTime;
writeInterval   0.001;
purgeWrite      0;
writeFormat     ascii;
writePrecision  17;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
X
    } > "$c/system/controlDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default none; }
gradSchemes { default none; }
divSchemes { default none; }
laplacianSchemes { default none; }
interpolationSchemes { default linear; }
X
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; echo; } > "$c/system/fvSolution"
    { header dictionary transportProperties; printf 'rhoInf 1.2;\ntransportModel Newtonian;\nnu 1e-05;\n'; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { walls { type noSlip; } frontAndBack { type noSlip; } }
X
    } > "$c/0/U"
    { header vectorField kinematicCloudPositions
      echo "32"; echo "("
      for i in 0 1 2 3; do
          for j in 0 1 2 3 4 5 6 7; do
              printf '(%s %s 0.0032)\n' "$(awk -v i=$i 'BEGIN{printf "%.3f", 0.006 + 0.006*i}')" \
                  "$(awk -v j=$j 'BEGIN{printf "%.3f", 0.004 + 0.006*j}')"
          done
      done
      echo ")"; } > "$c/constant/kinematicCloudPositions"
    { header dictionary kinematicCloudProperties; cat <<'X'
solution
{
    active true;
    coupled false;
    transient yes;
    cellValueSourceCorrection off;
    maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 964; youngsModulus 6e8; poissonsRatio 0.35; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        lattice
        {
            type manualInjection;
            massTotal 0;
            parcelBasisType fixed;
            nParticle 1;
            SOI 0;
            positionsFile "kinematicCloudPositions";
            U0 (0 0 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.006; } }
        }
    }
    dispersionModel none;
    patchInteractionModel none;
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel pairCollision;
    pairCollisionCoeffs
    {
        maxInteractionDistance 0.006;
        writeReferredParticleCloud no;
        pairModel pairSpringSliderDashpot;
        pairSpringSliderDashpotCoeffs
        {
            useEquivalentSize no;
            alpha 0.12;
            b 1.5;
            mu 0.52;
            cohesionEnergyDensity 0;
            collisionResolutionSteps 12;
        }
        wallModel wallLocalSpringSliderDashpot;
        wallLocalSpringSliderDashpotCoeffs
        {
            useEquivalentSize no;
            collisionResolutionSteps 12;
            walls { youngsModulus 1e10; poissonsRatio 0.23; alpha 0.12; b 1.5; mu 0.43; cohesionEnergyDensity 0; }
            frontAndBack { youngsModulus 1e10; poissonsRatio 0.23; alpha 0.12; b 1.5; mu 0.1; cohesionEnergyDensity 0; }
        }
    }
}
cloudFunctions {}
X
    } > "$c/constant/kinematicCloudProperties"
}

RECORDS="collisionRecordsPairAccessed collisionRecordsPairData collisionRecordsPairOrigIdOfOther collisionRecordsPairOrigProcOfOther collisionRecordsWallAccessed collisionRecordsWallData collisionRecordsWallPRel"

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v icoUncoupledKinematicParcelFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/of"
    (cd "$WORK/of" && blockMesh > log.blockMesh 2>&1 && icoUncoupledKinematicParcelFoam > log.run 2>&1)
    rm -rf "${REF:?}"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        cp "$WORK/of/$t/lagrangian/kinematicCloud/"* "$REF/$t/"
    done
    echo "reference written: $REF"
    exit 0
fi

# Records: the same lists item by item, numbers within 1e-13 (relative to
# the field's largest magnitude).
records() {  # ref-dir vela-dir
    python3 - "$1" "$2" $RECORDS <<'P'
import re, sys
def items(p):
    t = open(p).read()
    t = re.sub(r"//[^\n]*", "", t)
    t = re.sub(r"FoamFile\s*\{.*?\}", "", t, flags=re.S).strip()
    if re.match(r"^\d+\{[^}]*\}$", t):
        n, v = re.match(r"^(\d+)\{([^}]*)\}$", t).groups()
        return ["1{%s}" % v] * int(n) if False else ["%s" % v] * int(n)
    b = t[t.index("(") + 1:t.rindex(")")]
    return re.findall(r"\d+\{[^}]*\}|\d+\((?:[^()]|\([^()]*\))*\)", b)
def nums(s):
    return [float(x) for x in re.findall(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", s)]
ok = True
for f in sys.argv[3:]:
    a, b = items(sys.argv[1] + "/" + f), items(sys.argv[2] + "/" + f)
    if len(a) != len(b):
        print("  %s: %d parcels vs %d  FAILED" % (f, len(a), len(b))); ok = False; continue
    shape = sum(1 for x, y in zip(a, b) if re.sub(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", "#", x[x.find("("):] if "(" in x else x) != re.sub(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", "#", y[y.find("("):] if "(" in y else y) or nums(x)[:1] != nums(y)[:1])
    scale = max([abs(v) for x in a for v in nums(x)[1:]] + [1e-300])
    worst = 0.0
    for x, y in zip(a, b):
        u, v = nums(x), nums(y)
        if len(u) == len(v):
            worst = max([worst] + [abs(p - q) / scale for p, q in zip(u, v)])
    exact = "OrigId" in f or "OrigProc" in f or "Accessed" in f
    bad = shape > 0 or (worst > 0 if exact else worst > 1e-13)
    print("  %s: %d parcels, %d with other records, values %.2e%s" % (f, len(a), shape, worst, "  FAILED" if bad else ""))
    ok = ok and not bad
sys.exit(0 if ok else 1)
P
}

run() {  # dir dialect
    makeCase "$1"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        VELA_OPENFOAM_DIALECT=$2 OMP_NUM_THREADS=${OMP_NUM_THREADS:-2} "$BUILD/vela" -strict > log.run 2>&1) ||
        { echo "  vela failed in $1:"; tail -5 "$1/log.run"; return 1; }
}

check() {  # dir -> 0 if it matches the reference
    local d=$1 bad=0
    for t in $TIMES; do
        echo " t = $t"
        python3 "$CLOUD" "$REF/$t" "$d/$t/lagrangian/kinematicCloud" 1e-13 positions,U,age || bad=1
        records "$REF/$t" "$d/$t/lagrangian/kinematicCloud" || bad=1
    done
    return $bad
}

fail=0
echo "== v2412 dialect (must PASS)"
run "$WORK/v2412" v2412
check "$WORK/v2412" || fail=1

echo "== v1912 dialect: manualInjection ends at ROOTVSMALL (must FAIL)"
run "$WORK/v1912" v1912
if check "$WORK/v1912" > "$WORK/control.log" 2>&1; then
    echo "  control matched the v2412 reference: the check is blind  FAILED"; fail=1
else
    echo "  detected (as required)"
fi

[ $fail = 0 ] && echo "hopperRecordsV2412 gate: PASS" || { echo "hopperRecordsV2412 gate: FAIL"; exit 1; }
