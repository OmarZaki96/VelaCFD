#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of DPMDyMFoam on a mesh with a rotating cyclicAMI couple,
# parcels thrown up across the AMI (two-way coupled, cellPoint carrier
# velocity).
#
# Case: the mixerVesselAMI2D mesh as CI installs it (v1912
# icoUncoupledKinematicParcelDyMFoam tutorial, made by `vela blockMesh`),
# only the rotor turning (solidBody rotatingMotion, 6.2832 rad/s); 120
# manually injected parcels (2.5 mm, rho 2526, ErgunWenYu drag, gravity)
# start just below the AMI in the stator, thrown up at 1 m/s on chords
# that pass through the rotor ring outside the impeller blades, so about
# half of them cross the AMI into the rotor; walls rebound. Laminar air (nu 1e-5), PIMPLE 1
# outer x 2 correctors, converged linear solvers; 6 steps of 5e-4 s, the
# parcels compared after every step and the carrier fields at the end.
# Why so short: on a mesh turning about z, the leading coefficient of
# OpenFOAM's moving-tet hit cubic is round-off sized, and its cubic solver
# then finds or misses a real face hit by round-off (a parcel moves on
# past the face, clamped back into the tet). Over a longer run that
# happens to some parcel and no other code can follow it bit for bit
# (faster parcels, which cross back out within a few steps, already meet
# it in the first step: the cubic term there comes from a 1-ulp change of
# a cell centre's z as the rotor turns).
# What it checks, besides the AMI coupling of the carrier:
# - a parcel crossing the AMI (v2412 hitCyclicAMIPatch: the ray from the hit point over
#   the neighbour faces the AMI weights name, the parcel moved to the hit
#   point, and the patch `fraction` of the step (0.05 here) left
#   untracked);
# - cellPoint interpolation next to the AMI (volPointInterpolation adds
#   the other side's point values through the AMI, v1912 too; v2412 normalises
#   those points by the interpolated one);
# - no ddtCorr on AMI faces (ddtCouplingCoeff 0 there), and the carrier's
#   old alpha taken after the first motion when correctPhi is off.
# v2412 banner: compared with what OpenFOAM v2412 computed for the same
# case, stored in tests/lagrangian/data/dpmAmi (17 digits); OpenFOAM
# v1912, which CI installs, crosses the AMI otherwise (it loses parcels
# "outside of the mesh" here), and a v1912 banner must be refused.
# Must-fail control: the v2412 case without the AMI `fraction` differs from
# the v2412 reference.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (FOAM_TUTORIALS pointing at the v1912 tutorials, the mesh CI uses).
#
# Usage: tests/lagrangian/dpm_ami_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "dpm_ami_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: dpm_ami_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/dpmAmi"
TOL=1e-8
TIMES="0.0005 0.001 0.0015 0.002 0.0025 0.003"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/icoUncoupledKinematicParcelDyMFoam/mixerVesselAMI2D" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
MIXER="$TUT/lagrangian/icoUncoupledKinematicParcelDyMFoam/mixerVesselAMI2D"

banner() {
    printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Version:  %-38s|\n' "$1"
    printf '\\*---------------------------------------------------------------------------*/\n'
}
header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir version fraction
makeCase() {
    local c=$1 ver=$2 frac=$3
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    cp "$MIXER/system/blockMeshDict.m4" "$MIXER/constant/g" "$c/"
    mv "$c/blockMeshDict.m4" "$c/system/"
    mv "$c/g" "$c/constant/"
    # Parcels injected in the stator (a parcel injected inside the turning
    # rotor is placed otherwise by v2412; not checked here) just below the
    # AMI (r 0.06) at |x| 0.0575..0.0595, 0.5 to 4.5 mm below it, thrown
    # up at 1 m/s: those that start close enough cross the AMI into the
    # rotor ring outside the impeller blades (r 0.05). Away from faces (a
    # parcel on a face is a tie between two cells).
    python3 - "$c/constant/kinematicCloudPositions" <<'PY'
import math, sys
pts = []
for i in range(120):
    x = 0.0575 + 0.002 * ((i * 0.6180339887498949) % 1)
    if i % 2:
        x = -x
    yIn = -math.sqrt(0.06**2 - x * x)
    y = yIn - 0.0005 - 0.004 * ((i * 0.7548776662466927) % 1)
    z = 0.0012 + 0.0076 * ((i * 0.5698402909980532) % 1)
    pts.append((x, y, z))
with open(sys.argv[1], "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n")
    f.write("%d\n(\n" % len(pts))
    for x, y, z in pts:
        f.write("(%.17g %.17g %.17g)\n" % (x, y, z))
    f.write(")\n")
PY
    chmod -R u+w "$c"
    { banner "$ver"; header dictionary controlDict
      cat <<'EOD'
application DPMDyMFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.003; deltaT 0.0005;
writeControl timeStep; writeInterval 1; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(alphaPhi.air,U.air) Gauss linearUpwindV unlimited;
             div(((alpha.air*nuEff.air)*dev2(T(grad(U.air))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.air(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; momentumPredictor yes; nNonOrthogonalCorrectors 0;
         pRefCell 0; pRefValue 0; correctPhi no; }
relaxationFactors { }
EOD
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<'EOD'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver solidBody;
cellZone rotor;
solidBodyMotionFunction rotatingMotion;
rotatingMotionCoeffs { origin (0 0 0); axis (0 0 1); omega 6.2832; }
EOD
    } > "$c/constant/dynamicMeshDict"
    { header dictionary transportProperties
      echo 'continuousPhase air; rho.air 1.2; transportModel Newtonian; nu 1e-05;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties.air; echo 'simulationType laminar;'; } \
        > "$c/constant/turbulenceProperties.air"
    { header dictionary kinematicCloudProperties
      cat <<'EOD'
solution
{
    active true; coupled true; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho.air cell; U.air cellPoint; mu.air cell; }
    integrationSchemes { U Euler; }
    sourceTerms { schemes { U semiImplicit 1; } }
}
constantProperties
{
    parcelTypeId 1; rhoMin 1e-15; minParcelMass 1e-15; rho0 2526; youngsModulus 1e8;
    poissonsRatio 0.35; constantVolume false; alphaMax 0.99;
}
subModels
{
    particleForces { ErgunWenYuDrag { alphac alpha.air; } gravity; }
    injectionModels
    {
        model1
        {
            type manualInjection; massTotal 0; parcelBasisType fixed; nParticle 1; SOI 0;
            positionsFile "kinematicCloudPositions"; U0 (0 1 0.2);
            sizeDistribution { type fixedValue; fixedValueDistribution { value 0.0025; } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }
    heatTransferModel none;
    surfaceFilmModel none;
    collisionModel none;
    stochasticCollisionModel none;
    radiation off;
}
cloudFunctions { }
EOD
    } > "$c/constant/kinematicCloudProperties"
    { header volVectorField U.air
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);'
      echo 'boundaryField { "(rotor|stator)" { type movingWallVelocity; value uniform (0 0 0); }'
      echo '  "(front|back)" { type movingWallVelocity; value uniform (0 0 0); }'
      echo '  "AMI.*" { type cyclicAMI; value uniform (0 0 0); } }'; } > "$c/0/U.air"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { "(rotor|stator|front|back)" { type fixedFluxPressure; value uniform 0; }'
      echo '  "AMI.*" { type cyclicAMI; value uniform 0; } }'; } > "$c/0/p"
    # 3-D: 4 cells through the slab, front and back walls (a 2-D case
    # turning about z leaves the moving-tet hit cubics with a round-off
    # leading term, so whether a tet face is hit is round-off).
    sed -i 's/^define(Nz, 1)/define(Nz, 4)/; s/^\( *type *\)empty;/\1wall;/' "$c/system/blockMeshDict.m4"
    (cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) ||
        { cat "$c/log.blockMesh"; exit 1; }
    if [ -n "$frac" ]; then
        python3 - "$c/constant/polyMesh/boundary" "$frac" <<'PY'
import re, sys
p, frac = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = re.sub(r"(type\s+cyclicAMI;)", r"\1\n        fraction        %s;" % frac, s)
assert s2.count("fraction") == 2, "AMI patches not found"
open(p, "w").write(s2)
PY
    fi
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v DPMDyMFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2412 0.05
    (cd "$WORK/ref" && DPMDyMFoam > log.DPMDyMFoam 2>&1) || { tail -30 "$WORK/ref/log.DPMDyMFoam"; exit 1; }
    rm -rf "${REF:?}"
    # The parcels after every step; the carrier fields at the end only, to
    # 13 significant digits (the tolerance is 1e-8).
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in U d positions; do gzip -9n -c "$WORK/ref/$t/lagrangian/kinematicCloud/$f" > "$REF/$t/parcel_$f.gz"; done
    done
    last=${TIMES##* }
    for f in U.air p alpha.air; do
        python3 -c 'import re, sys; print(re.sub(r"(?<![\w.])[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", lambda m: "%.13g" % float(m.group(0)), open(sys.argv[1]).read()), end="")' \
            "$WORK/ref/$last/$f" | gzip -9n > "$REF/$last/$f.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

runVela() {
    (cd "$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$1/log.vela"; exit 1; }
}

# compare <case> <ref dir with <t>/<field>[.gz]>: fields and parcels, the
# largest |diff| relative to the largest reference value; prints WORST.
compare() {
    python3 - "$1" "$2" "$TIMES" <<'PY'
import gzip, os, re, sys
case, ref, times = sys.argv[1], sys.argv[2], sys.argv[3].split()
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def text(p):
    if os.path.exists(p + ".gz"):
        return gzip.open(p + ".gz", "rt").read()
    return open(p).read()
def internal(s):
    s = s[s.index("internalField"):]
    m = re.match(r"internalField\s+uniform\s+\(?([^;)]*)\)?;", s)
    if m:
        return [float(x) for x in m.group(1).split()]
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s)
    return [float(x) for x in re.findall(num, s[m.end():].split("\n)\n", 1)[0])]
def cloud(s):
    s = s[s.index("FoamFile"):]
    s = s[s.index("}") + 1:]
    u = re.search(r"\n(\d+)\s*\{([^}]*)\}", s)
    if u:
        return [float(u.group(2))] * int(u.group(1))
    m = re.search(r"\n(\d+)\s*\n?\(", s)
    body = s[m.end():].split("\n)\n", 1)[0]
    return [float(x) for x in re.findall(num, body)]
worst = 0.0
def check(name, a, b):
    global worst
    if len(a) != len(b):
        print("  %s: %d values, reference %d  FAILED" % (name, len(a), len(b)))
        worst = max(worst, 1.0)
        return
    r = max(max(abs(v) for v in b), 1e-300)
    d = max(abs(x - y) for x, y in zip(a, b)) / r
    print("  %s: rel %.2e" % (name, d))
    worst = max(worst, d)
for t in times:
    for f in ("U.air", "p", "alpha.air"):
        if t == times[-1] or os.path.exists("%s/%s/%s" % (ref, t, f)):
            check("%s %s" % (t, f), internal(text("%s/%s/%s" % (case, t, f))), internal(text("%s/%s/%s" % (ref, t, f))))
    for f in ("U", "d", "positions"):  # positions: x y z and the cell
        rp = "%s/%s/parcel_%s" % (ref, t, f)
        if not os.path.exists(rp + ".gz") and not os.path.exists(rp):
            rp = "%s/%s/lagrangian/kinematicCloud/%s" % (ref, t, f)
        a = cloud(text("%s/%s/lagrangian/kinematicCloud/%s" % (case, t, f)))
        check("%s parcel %s" % (t, f), a, cloud(text(rp)))
print("WORST %.3e" % worst)
PY
}

fail=0
within() { python3 -c "import sys; sys.exit(0 if $1 <= $TOL else 1)"; }

echo "== v1912 banner: refused (v1912's AMI crossing is not matched)"
makeCase "$WORK/v1912" v1912 0.05
if (cd "$WORK/v1912" && "$BUILD/vela" -strict -case . > log.vela 2>&1); then
    echo "  ran  FAILED"; fail=1
elif grep -q "coupledPatches" "$WORK/v1912/log.vela"; then
    echo "  refused, as it must be"
else
    tail -5 "$WORK/v1912/log.vela"; echo "  failed without the refusal  FAILED"; fail=1
fi

echo "== v2412 banner: Vela against the stored OpenFOAM v2412 results"
makeCase "$WORK/v2412" v2412 0.05
runVela "$WORK/v2412"
grep -q "^OpenFOAM v2412 forms (controlDict header)" "$WORK/v2412/log.vela" ||
    { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
out=$(compare "$WORK/v2412" "$REF")
echo "$out" | grep -v WORST
within "$(echo "$out" | sed -n 's/^WORST //p')" || { echo "  FAILED"; fail=1; }

python3 - "$WORK/v2412" "$TIMES" <<'PY' || { echo "  no parcel crossed the AMI  FAILED"; fail=1; }
import math, re, sys
c = sys.argv[1]
vec = r"\(([-+0-9.eE]+) ([-+0-9.eE]+) [-+0-9.eE]+\)"
def xy(t):
    return [(float(x), float(y)) for x, y in re.findall(vec, open(c + "/%s/lagrangian/kinematicCloud/positions" % t).read())]
times = sys.argv[2].split()
went = set(i for t in times for i, (x, y) in enumerate(xy(t)) if math.hypot(x, y) < 0.06)
inw = len(went)
print("  %d parcels crossed into the rotor" % inw)
sys.exit(0 if inw > 0 else 1)
PY

echo "== control: v2412 banner without the AMI fraction (must differ)"
makeCase "$WORK/nofrac" v2412 ""
runVela "$WORK/nofrac"
w=$(compare "$WORK/nofrac" "$REF" | sed -n 's/^WORST //p')
if within "$w"; then
    echo "  control matches the reference  FAILED"; fail=1
else
    echo "  control differs (rel $w), as it must"
fi

[ $fail -eq 0 ] && echo "PASS: dpmAmi" || { echo "FAIL: dpmAmi"; exit 1; }
