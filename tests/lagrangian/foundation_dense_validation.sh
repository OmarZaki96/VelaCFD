#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's incompressibleDenseParticleFluid module
# with an MPPIC cloud against stored OpenFOAM 13 results. It checks the
# module's own coupling (drag force and coefficient fields, momentum
# predictor and pressure equation with the particle flux phid), the MPPIC
# predictor-corrector motion (a predictor clone moves first, then packing and
# damping corrections, then the corrector move and the stochastic isotropy
# with the cloud's random generator), and the volumeFraction, massFlux,
# numberFlux and volumeFlux cloud functions.
# The case: a square settling column, 1 x 1 x 40 cells, 300 glass parcels
# placed at fixed pseudo-random points, implicit packing, relaxation damping,
# stochastic isotropy, 40 time steps. The cloud's written localInteraction
# counters must have OpenFOAM 13's per-patch list form, which OpenFOAM reads
# back on a restart.
# Stored references name cloud:x as cloud_x.
# Must-fail control: particle density 2526 -> 2528.526.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation_dense_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_dense_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_dense_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationDense"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_DENSE13_TOL:-1e-11}
END=0.04
NAMES="U.air p alpha.air cloud:alpha cloud:massFlux cloud:numberFlux cloud:volumeFlux"
# Function objects of the cloud-function fields (volIntegrate, and the sum
# and the orientedSum of cloud:massFlux over a flipped faceZone: OpenFOAM 13
# signs the values in orientedSum only), every time step.
FOFILES="alphaIntegral/0/volFieldValue.dat midSum/0/surfaceFieldValue.dat midFlow/0/surfaceFieldValue.dat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir rho0
    local c=$1 rho0=$2
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ( (-9 -9 0) (9 -9 0) (9 9 0) (-9 9 0) (-9 -9 240) (9 -9 240) (9 9 240) (-9 9 240) );
blocks ( hex (0 1 2 3 4 5 6 7) (1 1 40) simpleGrading (1 1 1) );
boundary
(
    walls { type symmetry; faces ((0 1 5 4) (1 2 6 5) (2 3 7 6) (3 0 4 7)); }
    lid { type wall; faces ((4 5 6 7)); }
    base { type wall; faces ((0 1 2 3)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleDenseParticleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.001;
writeControl timeStep; writeInterval 40; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    alphaIntegral
    {
        type volFieldValue; libs ("libfieldFunctionObjects.so"); writeControl timeStep; writeInterval 1;
        writeFields false; cellZone all; operation volIntegrate; fields (cloud:alpha);
    }
    midSum
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); writeControl timeStep; writeInterval 1;
        writeFields false; faceZone mid; operation sum; fields (cloud:massFlux);
    }
    midFlow
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); writeControl timeStep; writeInterval 1;
        writeFields false; faceZone mid; operation orientedSum; fields (cloud:massFlux);
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary createZonesDict
      echo 'mid { type plane; point (0 0 0.123); normal (0 0 -1); }'
    } > "$c/system/createZonesDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(alphaPhi.air,U.air) Gauss linearUpwindV unlimited;
    div(((alpha.air*nuEff.air)*dev2(T(grad(U.air))))) Gauss linear;
    div(phiGByA,cloud:alpha) Gauss linear;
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
    alpha.air { max 0.9; }
    "p(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.air(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; minIter 1; }
    "cloud:alpha.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; momentumPredictor yes; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);'; } \
        > "$c/constant/g"
    { header dictionary physicalProperties
      echo 'continuousPhaseName air; rho.air 1.2; viscosityModel constant; nu 1e-05;'
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport.air; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport.air"
    { header dictionary cloudProperties
      cat <<EOF
type MPPICCloud;
solution
{
    coupled true; transient yes; cellValueSourceCorrection off;
    interpolationSchemes { rho.air cell; U.air cellPoint; mu.air cell; alpha.air cell; }
    averagingMethod dual;
    integrationSchemes { U Euler; }
    sourceTerms { schemes { U semiImplicit 1; } }
}
constantProperties { rho0 $rho0; }
subModels
{
    particleForces { ErgunWenYuDrag { alphac alpha.air; } gravity; }
    injectionModels
    {
        fill
        {
            type manualInjection; nParticle 400; SOI 0; positionsFile "fillPoints"; U0 (0 0 0);
            sizeDistribution { type fixedValue; value 0.0004; }
        }
    }
    dispersionModel none;
    patchInteractionModel localInteraction;
    localInteractionCoeffs
    {
        patches ( walls { type rebound; e 1; mu 0; } "(lid|base)" { type rebound; e 0.9; mu 0; } );
    }
    heatTransferModel none;
    surfaceFilmModel none;
    packingModel implicit;
    implicitCoeffs
    {
        alphaMin 0.0001; rhoMin 1.0; applyLimiting true; applyGravity true;
        particleStressModel { type HarrisCrighton; alphaPacked 0.6; pSolid 10.0; beta 2.0; eps 1.0e-2; }
    }
    dampingModel relaxation;
    relaxationCoeffs { timeScaleModel { type nonEquilibrium; alphaPacked 0.6; e 0.9; } }
    isotropyModel stochastic;
    stochasticCoeffs { timeScaleModel { type isotropic; alphaPacked 0.6; e 0.9; } }
    stochasticCollisionModel none;
    radiation off;
}
cloudFunctions
{
    fraction { type volumeFraction; }
    mass { type massFlux; }
    number { type numberFlux; }
    volume { type volumeFlux; }
}
EOF
    } > "$c/constant/cloudProperties"
    # 300 fixed points, a linear congruential sequence over the upper half
    python3 - "$c/constant/fillPoints" <<'EOF'
import sys
s = 12345
def r():
    global s
    s = (1103515245 * s + 12345) % 2147483648
    return s / 2147483648.0
with open(sys.argv[1], "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object fillPoints; }\n300\n(\n")
    for _ in range(300):
        f.write("(%.6f %.6f %.6f)\n" % (-0.0085 + 0.017 * r(), -0.0085 + 0.017 * r(), 0.12 + 0.11 * r()))
    f.write(")\n")
EOF
    { header volVectorField U.air
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n'
      printf 'boundaryField { walls { type symmetry; } lid { type noSlip; } base { type noSlip; } }\n'
    } > "$c/0/U.air"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n'
      printf 'boundaryField { walls { type symmetry; } lid { type fixedFluxPressure; value uniform 0; }\n'
      printf '    base { type fixedFluxPressure; value uniform 0; } }\n'
    } > "$c/0/p"
}

# The patchInteractionModel block of the cloud's written properties, one
# entry per line with the spacing collapsed. OpenFOAM 13 LocalInteraction
# keeps per-patch lists there and reads them back on a restart.
patchFate() {  # time-dir
    python3 - "$1/uniform/lagrangian/cloud/cloudOutputProperties" <<'EOF'
import re, sys
s = open(sys.argv[1]).read()
i = s.index("patchInteractionModel")
depth, j = 0, s.index("{", i)
for k in range(j, len(s)):
    depth += {"{": 1, "}": -1}.get(s[k], 0)
    if depth == 0:
        break
for line in s[i:k + 1].splitlines():
    line = re.sub(r"\s+", " ", line).strip()
    if line:
        print(line)
EOF
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 2526
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && createZones > log.createZones 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/${f//:/_}.gz"; done
    for f in $FOFILES; do gzip -9 -n -c "$WORK/ref/postProcessing/$f" > "$REF/${f%%/*}.dat.gz"; done
    patchFate "$WORK/ref/$END" > "$REF/patchInteractionModel.txt"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1 &&
        OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}
# Function-object files: the same header and times, every value within TOL
# of the file's largest value (with OpenFOAM 13's row at the start time).
compareFo() {  # vela-file ref-file
    python3 - "$1" "$2" "$TOL" <<'EOF'
import sys
def rd(p):
    head, rows = [], {}
    for l in open(p):
        if l.startswith("#"):
            head.append(l.rstrip("\n"))
        elif l.strip():
            x = l.split()
            rows[float(x[0])] = [float(v) for v in x[1:]]
    return head, rows
hv, v = rd(sys.argv[1])
hr, r = rd(sys.argv[2])
tol = float(sys.argv[3])
if hv != hr:
    print("header differs:", hv, hr)
    sys.exit(1)
if sorted(v) != sorted(r):
    print("times differ:", len(v), len(r))
    sys.exit(1)
scale = max([abs(x) for row in r.values() for x in row] + [1e-300])
worst = max(abs(a - b) for t in r for a, b in zip(v[t], r[t]))
print("  %d rows, largest difference %.3g of the largest %.3g" % (len(r), worst, scale))
sys.exit(0 if worst <= tol * scale and scale > 1e-30 else 1)
EOF
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/${f//:/_}.gz" > "$r/$f"; done

fail=0
setUp "$WORK/column" 2526
runVela "$WORK/column"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/column/$END" "$r" "$TOL" $NAMES; then
    echo "PASS settling column"
else
    echo "FAIL settling column"; fail=1
fi
for f in $FOFILES; do
    gunzip -c "$REF/${f%%/*}.dat.gz" > "$WORK/reference/${f%%/*}.dat"
    if compareFo "$WORK/column/postProcessing/$f" "$WORK/reference/${f%%/*}.dat"; then
        echo "PASS ${f%%/*}"
    else
        echo "FAIL ${f%%/*}"; fail=1
    fi
done

if diff "$REF/patchInteractionModel.txt" <(patchFate "$WORK/column/$END"); then
    echo "PASS localInteraction per-patch counters"
else
    echo "FAIL localInteraction per-patch counters"; fail=1
fi

setUp "$WORK/control" 2528.526
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the particle density"; fail=1
else
    echo "PASS must-fail control (rho0 2526 -> 2528.526)"
fi

[ "$fail" = 0 ] && echo "== foundation incompressibleDenseParticleFluid validation: PASS" ||
    { echo "== foundation incompressibleDenseParticleFluid validation: FAIL"; exit 1; }
