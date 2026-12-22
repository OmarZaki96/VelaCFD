#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of engineFoam (sprayFoam on a layered engine mesh with a
# crank-angle time): VelaCFD against a real OpenFOAM installation. v1912 has
# no engineFoam tutorial, so the case is XiEngineFoam's kivaTest engine
# (kivaToFoam mesh, layered piston motion, 1500 rpm, k-epsilon) filled with
# aachenBomb's gas (N2/O2 at 450 K and 50 bar, chemistry and combustion off)
# and aachenBomb's n-heptane spray cloud, the injector moved into the
# cylinder head and its times written in crank-angle degrees (SOI -179.9
# CAD, duration 11.25 CAD, the flow-rate table times scaled by 9000 deg/s):
#
#   engine     -180 -> -179 CAD (40 steps of 0.025 CAD): parcels to 1e-8,
#              carrier to 1e-9, cloud sources to 1e-8, the per-step cloud
#              summary to 1e-8 at -179.5 and -179 CAD, and logSummary
#              (mean p, T, u' per step) to 1e-10
#   restart    both codes continue OpenFOAM's -179.5 CAD state (moved
#              points, rhoUf, parcels) to -179 CAD
#   parallel   engine on 2 processors, the injector moved next to the
#              processor boundary, against OpenFOAM -parallel
#
# Both codes agree to round-off (~1e-11). Must-fail control: the start of
# injection moved by 0.025 CAD (one time step) in a VelaCFD copy; the
# comparison at -179.5 CAD must FAIL (it does if the injection times were
# read in seconds, too).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/engine_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: engine_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
for app in engineFoam kivaToFoam chemkinToFoam; do
    command -v "$app" >/dev/null || { echo "OpenFOAM is not sourced ($app not found)"; exit 1; }
done
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
CLOUD=sprayCloud
FIELDS="positions,U,d,T,nParticle,Cp,rho,mass0,sigma,mu,d0,YC7H16(l),age,ms,liquidCore,KHindex,y,yDot,tc,injector,user"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/sprayFoam/aachenBomb" ] && [ -d "$d/combustion/XiEngineFoam/kivaTest" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
SPRAY="$TUT/lagrangian/sprayFoam/aachenBomb"
KIVA="$TUT/combustion/XiEngineFoam/kivaTest"
echo "== OpenFOAM: $(command -v engineFoam), tutorials: $TUT, work dir: $WORK"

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

# aachenBomb's gas and spray: chemistry and combustion off, the CHEMKIN
# files converted with chemkinToFoam.
spray="$WORK/aachenBomb"
rm -rf "${spray:?}"
cp -r "$SPRAY" "$spray"
chmod -R u+w "$spray"
edit "$spray/constant/chemistryProperties" "re.sub(r'\nchemistry\s+on;', '\nchemistry off;', s)"
edit "$spray/constant/combustionProperties" "re.sub(r'\ncombustionModel\s+\w+;', '\ncombustionModel none;', s)"
edit "$spray/constant/thermophysicalProperties" "re.sub(r'\nCHEMKIN\w*\s+[^;]*;', '', s)"
edit "$spray/constant/thermophysicalProperties" "re.sub(r'\n(inertSpecie\s)', '\nchemistryReader foamChemistryReader;\nfoamChemistryFile \"<constant>/reactions\";\nfoamChemistryThermoFile \"<constant>/thermo.compressibleGas\";\n' + r'\n\g<1>', s)"
(cd "$spray" && chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
    constant/reactions constant/thermo.compressibleGas > log.chemkinToFoam 2>&1) ||
    { echo "chemkinToFoam failed"; tail "$spray/log.chemkinToFoam"; exit 1; }
P="$spray/constant/sprayCloudProperties"
edit "$P" "re.sub(r'(\n\s+position\s+)\([^)]*\);', r'\1(0.012 0.007 0.09);', s)"
edit "$P" "re.sub(r'(\n\s+direction\s+)\([^)]*\);', r'\1(0 0 -1);', s)"
edit "$P" "re.sub(r'(\n\s+massTotal\s+)[^;]*;', r'\g<1>6e-7;', s)"
edit "$P" "re.sub(r'(\n\s+parcelsPerSecond\s+)[^;]*;', r'\g<1>4000000;', s)"
# Injection times in crank-angle degrees (OpenFOAM's userTimeToTime: the
# SOI, the duration and the Function1 table times).
edit "$P" "re.sub(r'(\n\s+SOI\s+)[^;]*;', r'\g<1>-179.9;', s)"
edit "$P" "re.sub(r'(\n\s+duration\s+)[^;]*;', r'\g<1>11.25;', s)"
python3 - "$P" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
a = s.index("flowRateProfile")
b = s.index(");", a)
body = re.sub(r"\(\s*([-+0-9.eE]+)\s+([-+0-9.eE]+)\s*\)",
              lambda m: "(%r %s)" % (float(m.group(1)) * 9000, m.group(2)), s[a:b])
open(p, "w").write(s[:a] + body + s[b:])
PY

# The engine: kivaTest's mesh, motion, time and schemes.
base="$WORK/engine"
rm -rf "${base:?}"
mkdir -p "$base"
cp -r "$KIVA/system" "$KIVA/constant" "$KIVA/otape17" "$KIVA/-180" "$base/"
chmod -R u+w "$base"
(cd "$base" && kivaToFoam -file otape17 > log.kivaToFoam 2>&1) || { echo "kivaToFoam failed"; exit 1; }
for f in Su Tu Xi b ft fu; do rm -f "$base/-180/$f"; done
edit "$base/-180/T" "re.sub(r'\ninternalField\s+uniform\s+[^;]*;', '\ninternalField uniform 450;', s)"
edit "$base/-180/p" "re.sub(r'\ninternalField\s+uniform\s+[^;]*;', '\ninternalField uniform 5e6;', s)"
for sp in N2 O2 Ydefault; do
    v=$(sed -n 's/^internalField *uniform *\([^;]*\);.*/\1/p' "$SPRAY/0/$sp")
    cat > "$base/-180/$sp" <<EOF
FoamFile { version 2.0; format ascii; class volScalarField; location "-180"; object $sp; }
dimensions [0 0 0 0 0 0 0];
internalField uniform $v;
boundaryField { ".*" { type zeroGradient; } }
EOF
done
rm -f "$base/constant/combustionProperties" "$base/constant/thermophysicalProperties"
for f in chemistryProperties combustionProperties g radiationProperties reactions sprayCloudProperties \
    thermo.compressibleGas thermophysicalProperties; do
    cp "$spray/constant/$f" "$base/constant/"
done
C="$base/system/controlDict"
edit "$C" "re.sub(r'\napplication\s+[^;]*;', '\napplication engineFoam;', s)"
edit "$C" "re.sub(r'\nfunctions\s*\{.*\}\s*\n', '\n', s, flags=re.S)"
edit "$C" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime -179;', s)"
edit "$C" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.25;', s)"
edit "$C" "re.sub(r'\ndeltaT\s+[^;]*;', '\ndeltaT 0.025;', s)"
edit "$C" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
edit "$C" "re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat ascii;', s)"
edit "$base/system/fvSchemes" "re.sub(r'(\ndivSchemes\s*\{)', r'\1\n    div(phi,Yi_h) Gauss upwind;', s)"
cat > "$base/system/fvSolution" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "(rho|rhoFinal)" { solver diagonal; }
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|Yi|h|k|epsilon)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
$(sed -n '/^PIMPLE/,/^}/p' "$SPRAY/system/fvSolution")
$(sed -n '/^relaxationFactors/,/^}/p' "$SPRAY/system/fvSolution")
EOF

rm -rf "${WORK:?}/engine_vela" "${WORK:?}/control"
cp -r "$base" "$WORK/engine_vela"
cp -r "$base" "$WORK/control"
edit "$WORK/control/constant/sprayCloudProperties" "re.sub(r'(\n\s+SOI\s+)[^;]*;', r'\g<1>-179.875;', s)"

fail=0
runOF() {
    (cd "$1" && engineFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {
    "$BUILD/vela" -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# compareSummary, compareCarrier, compareSources, compareTime.
# shellcheck source=tests/lagrangian/spray_compare.sh
source "$HERE/spray_compare.sh"
TOLP=1e-8 TOLC=1e-9 TOLS=1e-8 TOLSUM=1e-8
# logSummary.<start>.dat: crank angle, mean p, T and u' per step.
compareEngineSummary() {  # of-file vela-file tol
    python3 - "$1" "$2" "$3" <<'PY'
import sys
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.startswith("#")]
a, b = rows(sys.argv[1]), rows(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("logSummary: %d vs %d rows" % (len(a), len(b)))
worst = max(abs(u - v) / max(abs(u), abs(v), 1e-300) for x, y in zip(a, b) for u, v in zip(x, y))
print("logSummary: %d rows, max relative difference %.3e" % (len(a), worst))
sys.exit(0 if worst <= float(sys.argv[3]) else 1)
PY
}
compareCase() {  # of-case vela-case start times...
    local of=$1 vela=$2 start=$3 ok=1
    shift 3
    for t in "$@"; do
        compareTime "$WORK/$of" "$WORK/$vela" "$t" || ok=0
    done
    compareSummary "$WORK/$of/log.of" "$WORK/$vela/log.vela" "$TOLSUM" || ok=0
    compareEngineSummary "$WORK/$of/logSummary.$start.dat" "$WORK/$vela/logSummary.$start.dat" 1e-10 || ok=0
    [ "$ok" = 1 ] && echo "== $vela: PASS" || { echo "== $vela: FAIL"; fail=1; }
}

runOF "$base"
runVela "$WORK/engine_vela"
grep -q "^VelaCFD .* vela (engineFoam)" "$WORK/engine_vela/log.vela" || { echo "vela did not run engineFoam"; fail=1; }
grep -q "^Engine time = -179.47.* CAD" "$WORK/engine_vela/log.vela" || { echo "vela printed no engine time"; fail=1; }
[ -d "$WORK/engine_vela/-179/lagrangian/$CLOUD" ] || { echo "vela wrote no cloud at -179 CAD"; fail=1; }
compareCase engine engine_vela -180 -179.5 -179

# Restart: both codes continue OpenFOAM's -179.5 CAD state.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$base/-180" "$base/-179.5" "$base/constant" "$base/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
[ -f "$WORK/restart/-179.5/polyMesh/points" ] && [ -f "$WORK/restart/-179.5/rhoUf" ] ||
    { echo "OpenFOAM wrote no moved points or rhoUf at -179.5 CAD"; fail=1; }
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart restart_vela -179.5 -179

# Decomposed: 2 processors, the injector moved next to the processor
# boundary (x = 2.6 mm) so the parcels are on both, against OpenFOAM
# -parallel.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
for c in parallel parallel_vela; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$base/-180" "$base/constant" "$base/system" "$WORK/$c/"
    edit "$WORK/$c/constant/${CLOUD}Properties" "re.sub(r'(\n\s+position\s+)\([^)]*\);', r'\1(0.0026 0.007 0.09);', s)"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$WORK/$c/system/decomposeParDict"
    (cd "$WORK/$c" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed in $c"; exit 1; }
done
(cd "$WORK/parallel" && OMP_NUM_THREADS=1 $MPIRUN -np 2 engineFoam -parallel > log.of 2>&1 < /dev/null &&
    reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed"; tail "$WORK/parallel/log.of"; exit 1; }
(OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -case "$WORK/parallel_vela" > "$WORK/parallel_vela/log.vela" 2>&1 < /dev/null &&
    cd "$WORK/parallel_vela" && reconstructPar > log.reconstructPar 2>&1) ||
    { echo "vela -parallel failed"; tail -20 "$WORK/parallel_vela/log.vela"; exit 1; }
grep -q "^nProcs : 2" "$WORK/parallel_vela/log.vela" || { echo "vela did not run on 2 processes"; fail=1; }
for p in 0 1; do
    echo "-- parallel, processor$p, -179 CAD"
    [ -f "$WORK/parallel/processor$p/-179/lagrangian/$CLOUD/origId" ] ||
        { echo "processor$p has no parcels at -179 CAD"; fail=1; }
    python3 "$HERE/compare_cloud.py" "$WORK/parallel/processor$p/-179/lagrangian/$CLOUD" \
        "$WORK/parallel_vela/processor$p/-179/lagrangian/$CLOUD" "$TOLP" || fail=1
done
# v1912 writes logSummary in every processor directory.
for p in 0 1; do
    compareEngineSummary "$WORK/parallel/processor$p/logSummary.-180.dat" \
        "$WORK/parallel_vela/processor$p/logSummary.-180.dat" 1e-10 || fail=1
    cp "$WORK/parallel/processor$p/logSummary.-180.dat" "$WORK/parallel/logSummary.-180.dat"
    cp "$WORK/parallel_vela/processor$p/logSummary.-180.dat" "$WORK/parallel_vela/logSummary.-180.dat"
done
compareCase parallel parallel_vela -180 -179.5 -179

echo "-- must-fail control (SOI -179.9 -> -179.875 CAD)"
runVela "$WORK/control"
if compareTime "$base" "$WORK/control" -179.5 > "$WORK/control.cmp" 2>&1; then
    echo "== control: NOT detected (the comparison is blind)"
    fail=1
else
    echo "== control: detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== engineFoam validation: PASS" || echo "== engineFoam validation: FAIL"
exit "$fail"
