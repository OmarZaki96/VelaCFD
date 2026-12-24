#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of simpleReactingParcelFoam (steady carrier, steady
# cloud): VelaCFD (the `vela` command) against a real OpenFOAM installation
# on the verticalChannel tutorial's physics: water droplets (general size
# distribution, patchInjection at 40 m/s) sprayed into hot air, two-way
# coupled with semi-implicit sources, RAS kOmegaSST carrier with
# stochasticDispersionRAS, evolved every 10 SIMPLE iterations
# (calcFrequency) over maxTrackTime 5 s and then restored (steady cloud).
#
# The tutorial's own mesh is not usable: v1912 diverges on it at the first
# iteration (potentialFoam leaves a non-conservative flux at the skewed
# inlet junction and the unbounded multivariate upwind drives T below
# zero). The gate keeps the tutorial's constant/ and 0/ files but meshes a
# 25 x 400 x 10 mm channel of three blocks (inletSides, inletCentral,
# inletSides; 11 x 40 x 4 cells) with walls instead of the symmetry planes,
# and converges every linear solver to 1e-14.
#
#   full       30 iterations (the cloud evolves at 10, 20 and 30): carrier
#              (U, T, H2O, air, p, rho, k, omega, nut, alphat) to 1e-7,
#              cloud sources (UTrans, UCoeff, hsTrans, hsCoeff,
#              rhoTrans_<specie>) to 1e-4 of their largest value per cell
#              and 1e-6 in their sum of magnitudes, the cloud summaries and
#              the T and p min/max lines to 1e-7. (Typical differences are
#              1e-10 in the carrier and 1e-7 in the sources: 5 s of tracking
#              with random turbulent dispersion amplifies round-off, and a
#              parcel leaving through the outlet near a cell's edge moves
#              1e-5 of a source between cells.) Also runs cloud functions
#              on the steady cloud (the tutorial's patchPostProcessing and
#              particleTracks, voidFraction, particleErosion,
#              patchCollisionDensity, two particleCollectors): their output
#              to 1e-4 (typical 5e-6), collector totals to 1e-6.
#   explicit   as full with explicit source terms
#   restart    restarted at iteration 10 from OpenFOAM's output, to 30
#   spray      simpleSprayFoam (v1912 has no tutorial for it): full with the
#              cloud turned into a spray cloud (sprayCloud1: singlePhase-
#              Mixture water, ReitzDiwakar breakup, no atomization). The
#              spray is far more sensitive: OpenFOAM's own result moves by
#              5e-5 when T0 changes by 1e-10 (relative), and VelaCFD differs
#              from it by 7e-7, so this case allows carrier 1e-5, sources
#              1e-3 per cell and 1e-5 in their sums, logs 1e-5; must-fail
#              control: the injection temperature changed by 0.1%
#
# Must-fail controls (VelaCFD copies of `full`): the injection temperature
# changed by 0.1% (350 -> 350.35 K), and stochasticDispersionRAS replaced by
# none; both comparisons must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/simple_reacting_validation.sh <build-dir> [work-dir]

set -eo pipefail

BUILD=$(cd "${1:?usage: simple_reacting_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleReactingParcelFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (simpleReactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
CLOUD=reactingCloud1

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/simpleReactingParcelFoam/verticalChannel" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/simpleReactingParcelFoam/verticalChannel"
echo "== OpenFOAM: $(command -v simpleReactingParcelFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

base="$WORK/channel"
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "${base:?}/0" "$base"/log.* "$base/constant/polyMesh"
cp -r "$base/0.orig" "$base/0"
for f in "$base"/0/*; do
    edit "$f" "re.sub(r'\n\s*(back|front)\s*\{[^}]*\}', '', s)"
done
cat > "$base/system/blockMeshDict" <<'EOF'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}
scale 0.001;
vertices
(
    (0 0 0) (9 0 0) (16 0 0) (25 0 0)
    (0 400 0) (9 400 0) (16 400 0) (25 400 0)
    (0 0 10) (9 0 10) (16 0 10) (25 0 10)
    (0 400 10) (9 400 10) (16 400 10) (25 400 10)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (4 40 4) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) (3 40 4) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) (4 40 4) simpleGrading (1 1 1)
);
defaultPatch
{
    name walls;
    type wall;
}
boundary
(
    inletCentral { type patch; faces ((1 2 10 9)); }
    inletSides { type patch; faces ((0 1 9 8) (2 3 11 10)); }
    outlet { type patch; faces ((4 12 13 5) (5 13 14 6) (6 14 15 7)); }
);
EOF
# 30 iterations, written every 10, full precision, no function objects and
# no cloud function objects (post-processing only).
cd_=$base/system/controlDict
edit "$cd_" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 30;', s)"
edit "$cd_" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 10;', s)"
edit "$cd_" "re.sub(r'\npurgeWrite\s+[^;]*;', '\npurgeWrite 0;', s)"
edit "$cd_" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
edit "$cd_" "re.sub(r'\nfunctions\s*\{.*', '\n', s, flags=re.S)"
edit "$base/constant/${CLOUD}Properties" \
    "re.sub(r'\ncloudFunctions\s*\{.*', '\ncloudFunctions\n{\n}\n', s, flags=re.S)"
# Every linear solver to 1e-14 (absolute, normalised), no relative tolerance.
fs=$base/system/fvSolution
edit "$fs" "re.sub(r'solver\s+GAMG;', 'solver PCG; preconditioner DIC;', s)"
edit "$fs" "re.sub(r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU;', s)"
edit "$fs" "re.sub(r'smoother\s+\w+;', '', s)"
edit "$fs" "re.sub(r'tolerance\s+[^;]+;', 'tolerance 1e-14;', s)"
edit "$fs" "re.sub(r'relTol\s+[^;]+;', 'relTol 0;', s)"
edit "$fs" "re.sub(r'maxIter\s+[^;]+;', 'maxIter 5000;', s)"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
(cd "$base" && potentialFoam > log.potentialFoam 2>&1) || { echo "potentialFoam failed"; exit 1; }

mk() {  # name: copies the base case
    rm -rf "${WORK:?}/$1"
    cp -r "$base" "$WORK/$1"
}
mk full
mk explicit
mk spray
# The full case also runs cloud functions on its steady cloud: the
# tutorial's patchPostProcessing and particleTracks (a steady cloud samples
# only in the evolves at write times) and the field-writing and collecting
# ones (voidFraction, particleErosion, patchCollisionDensity, polygon and
# concentric-circle particleCollectors). Their output is compared to 1e-4
# (typical 5e-6: the tracks follow the randomly dispersed parcels).
cat > "$WORK/cloudFunctions.txt" <<'EOF'
cloudFunctions
{
    patchPostProcessing1 { type patchPostProcessing; maxStoredParcels 100; patches ( outlet ); }
    particleTracks1 { type particleTracks; trackInterval 5; maxSamples 1000000; resetOnWrite yes; }
    voidFraction1 { type voidFraction; }
    erosion { type particleErosion; patches ( walls ); p 5.4e8; }
    collisions { type patchCollisionDensity; }
    halves { type particleCollector; mode polygon; normal (0 1 0); negateParcelsOppositeNormal yes; removeCollected no;
        surfaceFormat vtk; resetOnWrite no; log yes;
        polygons ( ((-0.01 0.2005 -0.01) (0.0125 0.2005 -0.01) (0.0125 0.2005 0.02) (-0.01 0.2005 0.02))
                   ((0.0125 0.2005 -0.01) (0.03 0.2005 -0.01) (0.03 0.2005 0.02) (0.0125 0.2005 0.02)) ); }
    rings { type particleCollector; mode concentricCircle; origin (0.0125 0.3005 0.005); radius (0.003 0.008 0.05);
        nSector 3; refDir (1 0 0); normal (0 1 0); negateParcelsOppositeNormal no; removeCollected no;
        surfaceFormat vtk; resetOnWrite yes; log yes; }
}
EOF
edit "$WORK/full/constant/${CLOUD}Properties" \
    "re.sub(r'\ncloudFunctions\n\{\n\}\n', lambda m: '\n' + open('$WORK/cloudFunctions.txt').read(), s)"
grep -q particleCollector "$WORK/full/constant/${CLOUD}Properties" || { echo "cloud functions not added"; exit 1; }
sp=$WORK/spray/constant
mv "$sp/${CLOUD}Properties" "$sp/sprayCloud1Properties"
edit "$sp/sprayCloud1Properties" "s.replace('object      ${CLOUD}Properties;', 'object      sprayCloud1Properties;')"
edit "$sp/sprayCloud1Properties" "re.sub(r'compositionModel\s+singleMixtureFraction;', 'compositionModel singlePhaseMixture;', s)"
edit "$sp/sprayCloud1Properties" "re.sub(r'\n\s*(devolatilisationModel|surfaceReactionModel)\s+none;', '', s)"
edit "$sp/sprayCloud1Properties" \
    "re.sub(r'singleMixtureFractionCoeffs\s*\{.*?YSolidTot0\s+0;\s*\}', 'singlePhaseMixtureCoeffs\n    {\n        phases\n        (\n            liquid\n            {\n                H2O 1;\n            }\n        );\n    }', s, flags=re.S)"
edit "$sp/sprayCloud1Properties" \
    "re.sub(r'(\n\s*radiation\s+off;)', r'\1\n    atomizationModel none;\n    breakupModel ReitzDiwakar;\n    ReitzDiwakarCoeffs\n    {\n        solveOscillationEq false;\n        Cbag 6;\n        Cb 0.785;\n        Cstrip 0.5;\n        Cs 10;\n    }', s)"
edit "$WORK/spray/system/controlDict" "re.sub(r'\napplication\s+\w+;', '\napplication simpleSprayFoam;', s)"
edit "$WORK/explicit/constant/${CLOUD}Properties" \
    "re.sub(r'(\n\s*(?:rho|U|Yi|h|radiation)\s+)semiImplicit', r'\g<1>explicit', s)"

fail=0
runOF() {  # case-dir [application]
    (cd "$1" && "${2:-simpleReactingParcelFoam}" > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# The cloud summaries, and the T gas and p min/max lines, of every
# iteration, to a tolerance relative to each number.
compareLog() {  # of-log vela-log tol
    python3 - "$1" "$2" "$3" <<'PY'
import re, sys
num = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
def lines(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: ") and "injector" not in line:
            on = True
            continue
        if line.startswith(("ExecutionTime", "DILU", "DIC", "time step", "Time =")):
            on = False
        if line.startswith(("T gas min/max", "p min/max")) or (on and line.strip()):
            out.append((line.split("=")[0].strip(), [float(x) for x in re.findall(num, line.split("=", 1)[-1])]))
    return out
a, b = lines(sys.argv[1]), lines(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("logs differ in length: %d vs %d lines" % (len(a), len(b)))
worst, where, nCloud = 0.0, "", 0
for (la, x), (lb, y) in zip(a, b):
    if la != lb or len(x) != len(y):
        sys.exit("log lines differ: %s %s vs %s %s" % (la, x, lb, y))
    nCloud += la.startswith("Current number of parcels")
    for u, v in zip(x, y):
        d = abs(u - v) / max(abs(u), abs(v), 1e-300)
        if d > worst:
            worst, where = d, la
print("log: %d lines (%d cloud summaries), max relative difference %.3e (%s)" % (len(a), nCloud, worst, where))
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
# Carrier fields (internal values), each to a tolerance relative to its
# largest magnitude, and the cloud source fields to a tolerance relative to
# their largest value.
compareFields() {  # of-time-dir vela-time-dir carrier-tol source-tol source-sum-tol
    python3 - "$1" "$2" "$3" "$4" "${CASE_CLOUD:-$CLOUD}" "$5" <<'PY'
import glob, os, re, sys
num = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
def read(p, key):
    s = open(p).read()
    s = s[s.index(key):]
    m = re.match(key + r"\s+uniform\s+\(?([^;()]+)\)?;", s)
    if m:
        return [float(x) for x in m.group(1).split()], True
    j = s.index("(")
    k = s.index("\n)", j)
    return [float(x) for x in re.findall(num, s[j + 1:k])], False
def cmp(name, key, tol, sumTol=None):
    (a, ua), (b, ub) = read(sys.argv[1] + "/" + name, key), read(sys.argv[2] + "/" + name, key)
    if ua and not ub:
        a = a * (len(b) // len(a))
    if ub and not ua:
        b = b * (len(a) // len(b))
    if len(a) != len(b):
        sys.exit("%s: %d vs %d values" % (name, len(a), len(b)))
    scale = max([abs(x) for x in a] + [1e-300])
    d = max(abs(x - y) for x, y in zip(a, b)) / scale
    if sumTol is None:
        print("  %-30s max difference %.3e of its largest value %.3e" % (name, d, scale))
        return d / tol
    sa, sb = sum(abs(x) for x in a), sum(abs(x) for x in b)
    ds = abs(sa - sb) / max(sa, 1e-300)
    print("  %-30s max difference %.3e of its largest value %.3e, sum of magnitudes %.3e" % (name, d, scale, ds))
    return max(d / tol, ds / sumTol)
worst = 0.0
for f in ("U", "T", "H2O", "air", "p", "rho", "k", "omega", "nut", "alphat"):
    worst = max(worst, cmp(f, "internalField", float(sys.argv[3])))
names = sorted(os.path.basename(p) for p in glob.glob(sys.argv[1] + "/" + sys.argv[5] + ":*"))
if not names:
    sys.exit("no cloud source fields in " + sys.argv[1])
for n in names:
    worst = max(worst, cmp(n, "value", float(sys.argv[4]), float(sys.argv[6])))
sys.exit(0 if worst <= 1 else 1)
PY
}
# OpenFOAM writes no parcels for the restored steady cloud: neither may
# VelaCFD.
noParcels() {  # vela-time-dir (a particleTracks cloud <cloud>Tracks may be there)
    if [ -e "$1/lagrangian/${CASE_CLOUD:-$CLOUD}" ]; then
        echo "$1: VelaCFD wrote a lagrangian directory for an empty (restored) cloud"
        return 1
    fi
}
compareCase() {  # name [carrier-tol source-tol source-sum-tol log-tol]
    local name=$1 ok=1 t
    for t in 10 20 30; do
        [ -d "$WORK/$name/$t" ] || continue
        echo "-- $name, iteration $t"
        compareFields "$WORK/$name/$t" "$WORK/${name}_vela/$t" "${2:-1e-7}" "${3:-1e-4}" "${4:-1e-6}" || ok=0
        noParcels "$WORK/${name}_vela/$t" || ok=0
    done
    compareLog "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" "${5:-1e-7}" || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

for c in full explicit spray; do
    rm -rf "${WORK:?}/${c}_vela"
    cp -r "$WORK/$c" "$WORK/${c}_vela"
done
for c in control_T0 control_dispersion; do
    rm -rf "${WORK:?}/$c"
    cp -r "$WORK/full" "$WORK/$c"
done
edit "$WORK/control_T0/constant/${CLOUD}Properties" "re.sub(r'(\n\s*T0\s+)350;', r'\g<1>350.35;', s)"
edit "$WORK/control_dispersion/constant/${CLOUD}Properties" \
    "re.sub(r'(\n\s*dispersionModel\s+)stochasticDispersionRAS;', r'\g<1>none;', s)"

runOF "$WORK/full"
runOF "$WORK/explicit"
for c in full explicit; do
    runVela "$WORK/${c}_vela"
done
grep -q "^VelaCFD .* vela (simpleReactingParcelFoam)" "$WORK/full_vela/log.vela" ||
    { echo "vela did not run simpleReactingParcelFoam"; fail=1; }
grep -qE "Mass transfer phase change +=  *[0.]*[1-9]" "$WORK/full/log.of" ||
    { echo "full case: no phase change (the case does not test evaporation)"; fail=1; }
compareCase full
compareCase explicit
echo "-- full: cloud functions"
cfOk=1
python3 "$(dirname "$0")/compare_post.py" "$WORK/full" "$WORK/full_vela" 1e-4 3 || cfOk=0
python3 "$(dirname "$0")/compare_cloud_fn_fields.py" "$WORK/full" "$WORK/full_vela" 1e-4 12 || cfOk=0
# The collectors' outputProperties entries (written at 10, 20, 30) and
# their log lines.
python3 - "$WORK/full" "$WORK/full_vela" "$CLOUD" <<'PY' || cfOk=0
import re, sys
num = r"-?\d+\.?\d*(?:e[-+]?\d+)?"
def props(case, t):
    s = open("%s/%s/uniform/lagrangian/%s/%sOutputProperties" % (case, t, sys.argv[3], sys.argv[3])).read()
    return [float(x) for x in re.findall(num, s[s.index("cloudFunctionObject"):])]
def logs(case):
    log = open(case + ("/log.of" if not case.endswith("_vela") else "/log.vela")).read()
    return [float(x) for x in re.findall(r"sum\((?:total mass|average mass flow rate)\) = (" + num + ")", log)]
pairs = [(props(sys.argv[1], t), props(sys.argv[2], t)) for t in (10, 20, 30)] + [(logs(sys.argv[1]), logs(sys.argv[2]))]
w = 0.0
for a, b in pairs:
    if len(a) != len(b) or not a:
        sys.exit("  collectors: %d vs %d numbers" % (len(a), len(b)))
    scale = max(abs(x) for x in a) or 1.0
    w = max(w, max(abs(x - y) for x, y in zip(a, b)) / scale)
print("  collectors (outputProperties, log): max difference %.3e of the largest value" % w)
sys.exit(0 if w <= 1e-6 else 1)
PY
[ "$cfOk" = 1 ] && echo "== full cloud functions: PASS" || { echo "== full cloud functions: FAIL"; fail=1; }

# simpleSprayFoam.
runOF "$WORK/spray" simpleSprayFoam
runVela "$WORK/spray_vela"
grep -q "^VelaCFD .* vela (simpleSprayFoam)" "$WORK/spray_vela/log.vela" ||
    { echo "vela did not run simpleSprayFoam"; fail=1; }
CASE_CLOUD=sprayCloud1 compareCase spray 1e-5 1e-3 1e-5 1e-5
rm -rf "${WORK:?}/control_spray"
mkdir "$WORK/control_spray"
cp -r "$WORK/spray/0" "$WORK/spray/constant" "$WORK/spray/system" "$WORK/control_spray/"
edit "$WORK/control_spray/constant/sprayCloud1Properties" "re.sub(r'(\n\s*T0\s+)350;', r'\g<1>350.35;', s)"
runVela "$WORK/control_spray"
echo "-- control_spray (VelaCFD), must FAIL"
if CASE_CLOUD=sprayCloud1 compareFields "$WORK/spray/30" "$WORK/control_spray/30" 1e-5 1e-3 1e-5 >/dev/null; then
    echo "== control_spray: the comparison did not detect the change"
    fail=1
else
    echo "== control_spray: detected (PASS)"
fi

# Decomposed runs: full without cloud functions (parallel) and spray
# (parallelSpray) on two processors split across the channel (the central
# inlet split between them: 4 and 8 faces), against
# OpenFOAM's own -parallel runs (random numbers are per processor, so its
# serial run differs). v1912 forms reproduced there: the steady injection's
# parcel count and averageParcelMass from the master's draw, the restored
# generator reseeded with the processor number, and kOmegaSST's processor-
# patch values (F1 from the face's wall distance and omega as the last solve
# left it, before the wall function). Must-fail control: parallel with
# dispersionModel none.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
decomposeCase() {  # source name
    rm -rf "${WORK:?}/$2"
    mkdir "$WORK/$2"
    cp -r "$1/0" "$1/constant" "$1/system" "$WORK/$2/"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$WORK/$2/system/decomposeParDict"
    (cd "$WORK/$2" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed in $2"; exit 1; }
}
runParallel() {  # name application: OpenFOAM in <name>, VelaCFD in <name>_vela
    (cd "$WORK/$1" && $MPIRUN -np 2 "$2" -parallel > log.of 2>&1 < /dev/null &&
        reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed in $1"; tail "$WORK/$1/log.of"; exit 1; }
    runVelaParallel "$1_vela"
}
runVelaParallel() {  # case
    ($MPIRUN -np 2 "$BUILD/vela" -parallel -case "$WORK/$1" > "$WORK/$1/log.vela" 2>&1 < /dev/null &&
        cd "$WORK/$1" && reconstructPar > log.reconstructPar 2>&1) ||
        { echo "vela -parallel failed in $1"; tail -20 "$WORK/$1/log.vela"; exit 1; }
}
for c in parallel parallel_vela control_parallel; do decomposeCase "$WORK/channel" "$c"; done
for c in parallelSpray parallelSpray_vela; do decomposeCase "$WORK/spray" "$c"; done
edit "$WORK/control_parallel/constant/${CLOUD}Properties" \
    "re.sub(r'(\n\s*dispersionModel\s+)stochasticDispersionRAS;', r'\g<1>none;', s)"
runParallel parallel simpleReactingParcelFoam
grep -q "^nProcs : 2" "$WORK/parallel_vela/log.vela" || { echo "vela did not run on 2 processes"; fail=1; }
compareCase parallel
runParallel parallelSpray simpleSprayFoam
CASE_CLOUD=sprayCloud1 compareCase parallelSpray 1e-5 1e-3 1e-5 1e-5
runVelaParallel control_parallel
echo "-- control_parallel (VelaCFD), must FAIL"
if compareFields "$WORK/parallel/30" "$WORK/control_parallel/30" 1e-7 1e-4 1e-6 >/dev/null; then
    echo "== control_parallel: the comparison did not detect the change"
    fail=1
else
    echo "== control_parallel: detected (PASS)"
fi

# Restart from OpenFOAM's iteration 10.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/full/0" "$WORK/full/10" "$WORK/full/constant" "$WORK/full/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart

for c in control_T0 control_dispersion; do
    runVela "$WORK/$c"
    echo "-- $c (VelaCFD), must FAIL"
    if compareFields "$WORK/full/30" "$WORK/$c/30" 1e-7 1e-4 1e-6 >/dev/null; then
        echo "== $c: the comparison did not detect the change"
        fail=1
    else
        echo "== $c: detected (PASS)"
    fi
done

[ "$fail" = 0 ] && echo "== simpleReactingParcelFoam validation: PASS" || echo "== simpleReactingParcelFoam validation: FAIL"
exit "$fail"
