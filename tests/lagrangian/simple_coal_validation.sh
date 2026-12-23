#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of simpleCoalParcelFoam (steady carrier, steady coal
# cloud): VelaCFD (the `vela` command) against a real OpenFOAM installation.
# v1912 has no simpleCoalParcelFoam tutorial, so the gate builds one: the
# verticalChannel tutorial's channel and steady cloud controls (patch
# injection at 40 m/s, calcFrequency 10, maxTrackTime 5 s, relaxed
# semi-implicit sources, kOmegaSST with stochasticDispersionRAS) with the
# simplifiedSiwek tutorial's coal physics: its thermophysical properties
# (heRhoThermo, CH4/H2 mechanism with laminar chemistry, H2O liquid, C and
# ash solids), its coal cloud (constantRateDevolatilisation,
# COxidationKineticDiffusionLimitedRate, liquidEvaporation, parcel
# radiation) and its P1 radiation with cloud absorption and emission. The
# mesh is the simpleReactingParcelFoam gate's 3-block channel (25 x 400 x
# 10 mm, 11 x 40 x 4 cells, walls) and every linear solver converges to
# 1e-14.
#
#   full       30 iterations (the cloud evolves at 10, 20 and 30): carrier
#              fields (U, T, p, rho, k, omega, nut, alphat, G) to 1e-7, the
#              species and the absorption coefficient a to 1e-6 (stiff
#              chemistry and the cloud's area: typical 2e-7), cloud sources
#              (including the radiation sums) to 1e-4 of their largest
#              value per cell and 1e-6 in their sum
#              of magnitudes, the cloud summaries and the T and p min/max
#              lines to 1e-7. (Typical: 1e-10 carrier, 1e-7 sources: 5 s of
#              tracking with random turbulent dispersion amplifies
#              round-off.)
#   restart    restarted at iteration 10 from OpenFOAM's output (the
#              relaxed sources and radiation sums read back), to 30
#
# Must-fail controls (VelaCFD copies of `full`): the char burnout rate
# constant C2 0.002 -> 0.0021 and the parcel emissivity epsilon0 1 -> 0.99;
# both comparisons must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/simple_coal_validation.sh <build-dir> [work-dir]

set -eo pipefail

BUILD=$(cd "${1:?usage: simple_coal_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleCoalParcelFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (simpleCoalParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
CLOUD=reactingCloud1

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/simpleReactingParcelFoam/verticalChannel" ] &&
        [ -d "$d/lagrangian/coalChemistryFoam/simplifiedSiwek" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
V="$TUT/lagrangian/simpleReactingParcelFoam/verticalChannel"
S="$TUT/lagrangian/coalChemistryFoam/simplifiedSiwek"
echo "== OpenFOAM: $(command -v simpleCoalParcelFoam), tutorials: $V, $S, work dir: $WORK"

base="$WORK/channel"
rm -rf "${base:?}"
cp -r "$V" "$base"
chmod -R u+w "$base"
rm -rf "${base:?}/0" "$base"/log.* "$base/constant/polyMesh" "$base/constant/reactions" \
    "$base/constant/thermo.incompressiblePoly" "$base/constant/particleTrackDict"
cp -r "$base/0.orig" "$base/0"
rm -f "$base/0/air"
for f in thermophysicalProperties foam.dat foam.inp chemistryProperties combustionProperties \
    boundaryRadiationProperties radiationProperties; do
    cp "$S/constant/$f" "$base/constant/"
done
cp "$S/constant/coalCloud1Properties" "$base/constant/${CLOUD}Properties"
chmod -R u+w "$base"
# 30 iterations written every 10; heRhoThermo; laminar chemistry (VelaCFD's
# PaSR needs a k-epsilon model); species O2 0.23, N2 0.76, H2O 0.01; G with
# Marshak conditions; the 3-block channel; tight solvers; the coal cloud
# with verticalChannel's solution controls and injection.
(cd "$base" && python3 - 30 10 "$V" <<'PY'
import re, sys
end, wi, V = sys.argv[1:4]
def rd(p): return open(p).read()
def wr(p, s): open(p, 'w').write(s)
def edit(p, f):
    s = rd(p); s2 = f(s)
    assert s2 != s, p
    wr(p, s2)
import os
for f in os.listdir('0'):
    edit('0/' + f, lambda s: re.sub(r'\n\s*(back|front)\s*\{[^}]*\}', '', s))
h2o = rd('0/H2O')
for sp, v in (('O2', 0.23), ('N2', 0.76), ('CH4', 0), ('H2', 0), ('CO2', 0), ('CO', 0)):
    s = h2o.replace('object      H2O;', 'object      %s;' % sp).replace('uniform 0.01', 'uniform %g' % v)
    wr('0/' + sp, s)
wr('0/G', h2o.replace('object      H2O;', 'object      G;').replace('[0 0 0 0 0 0 0]', '[1 0 -3 0 0 0 0]')
   .replace('uniform 0.01', 'uniform 0'))
edit('0/G', lambda s: re.sub(r'(\n    (walls|outlet|inletSides|inletCentral)\s*\{)[^}]*\}', r'\1\n        type            MarshakRadiation;\n        value           uniform 0;\n    }', s))
wr('system/blockMeshDict', '''FoamFile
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
''')
def cd(s):
    for k, v in (('application', 'simpleCoalParcelFoam'), ('endTime', end), ('writeInterval', wi), ('purgeWrite', '0'),
                 ('writePrecision', '17')):
        s = re.sub(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, v), s)
    return re.sub(r'\nfunctions\s*\{.*', '\n', s, flags=re.S)
edit('system/controlDict', cd)
edit('constant/thermophysicalProperties', lambda s: s.replace('hePsiThermo', 'heRhoThermo'))
edit('constant/combustionProperties', lambda s: re.sub(r'combustionModel\s+PaSR;', 'combustionModel laminar;', s))
edit('constant/radiationProperties', lambda s: re.sub(r'coalCloud1\s+limestoneCloud1', 'reactingCloud1', s))
def fs(s):
    s = re.sub(r'solver\s+GAMG;', 'solver PCG; preconditioner DIC;', s)
    s = re.sub(r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU;', s)
    s = re.sub(r'smoother\s+\w+;', '', s)
    s = re.sub(r'tolerance\s+[^;]+;', 'tolerance 1e-14;', s)
    s = re.sub(r'relTol\s+[^;]+;', 'relTol 0;', s)
    s = re.sub(r'maxIter\s+[^;]+;', 'maxIter 5000;', s)
    s = re.sub(r'(\n    Phi\s*\{[^}]*\})', r'\1\n    G\n    {\n        $p;\n    }', s)
    return s
edit('system/fvSolution', fs)
# The coal cloud: the tutorial's coal physics with verticalChannel's
# steady solution controls and patch injection.
vc = rd(V + '/constant/reactingCloud1Properties')
def block(s, key):
    m = re.search(r'\n(\s*)%s\s*\n\s*\{' % key, s)
    i = s.index('{', m.end() - 1); depth = 0; j = i
    while True:
        if s[j] == '{': depth += 1
        elif s[j] == '}':
            depth -= 1
            if depth == 0: break
        j += 1
    return m.start(), j + 1
def swap(dst, src, key):
    a, b = block(dst, key); c, e = block(src, key)
    return dst[:a] + src[c:e] + dst[b:]
s = rd('constant/reactingCloud1Properties')
s = swap(s, vc, 'solution')
s = swap(s, vc, 'injectionModels')
s = re.sub(r'(\n\s*p\s+cell;)', r'\1\n        G               cell;', s, count=1)
s = re.sub(r'\ncloudFunctions\s*\{.*', '\ncloudFunctions\n{\n}\n', s, flags=re.S)
wr('constant/reactingCloud1Properties', s)
PY
) || { echo "case setup failed"; exit 1; }
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
(cd "$base" && potentialFoam > log.potentialFoam 2>&1) || { echo "potentialFoam failed"; exit 1; }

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
mk() {  # name: copies the base case
    rm -rf "${WORK:?}/$1"
    cp -r "$base" "$WORK/$1"
}

fail=0
runOF() {
    (cd "$1" && simpleCoalParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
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
        # (an absolute floor: momentum components of 1e-35 are round-off)
        d = abs(u - v) / max(abs(u), abs(v), 1e-30)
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
    python3 - "$1" "$2" "$3" "$4" "$CLOUD" "$5" <<'PY'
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
# The species go through the stiff laminar chemistry solver (seulex), whose
# step control amplifies round-off, and the absorption coefficient a holds
# the cloud's projected area (a cloud source): 1e-6 for them, the carrier
# tolerance for the rest.
loose = ("O2", "N2", "H2O", "CH4", "H2", "CO2", "a")
for f in ("U", "T", "O2", "N2", "H2O", "CH4", "H2", "CO2", "p", "rho", "k", "omega", "nut", "alphat", "G", "a"):
    tol = float(sys.argv[3])
    worst = max(worst, cmp(f, "internalField", max(tol, 1e-6) if f in loose else tol))
names = sorted(os.path.basename(p) for p in glob.glob(sys.argv[1] + "/" + sys.argv[5] + ":*"))
if not names:
    sys.exit("no cloud source fields in " + sys.argv[1])
for n in names:
    worst = max(worst, cmp(n, "value", float(sys.argv[4]), float(sys.argv[6])))
sys.exit(0 if worst <= 1 else 1)
PY
}
compareCase() {  # name
    local name=$1 ok=1 t
    for t in 10 20 30; do
        [ -d "$WORK/$name/$t" ] || continue
        echo "-- $name, iteration $t"
        compareFields "$WORK/$name/$t" "$WORK/${name}_vela/$t" 1e-7 1e-4 1e-6 || ok=0
    done
    compareLog "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" 1e-7 || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

mk full
mk full_vela
for c in control_C2 control_epsilon0; do
    mk "$c"
done
edit "$WORK/control_C2/constant/${CLOUD}Properties" "re.sub(r'(\n\s*C2\s+)0\.002;', r'\g<1>0.0021;', s)"
edit "$WORK/control_epsilon0/constant/${CLOUD}Properties" "re.sub(r'(\n\s*epsilon0\s+)1;', r'\g<1>0.99;', s)"

runOF "$WORK/full"
runVela "$WORK/full_vela"
grep -q "^VelaCFD .* vela (simpleCoalParcelFoam)" "$WORK/full_vela/log.vela" ||
    { echo "vela did not run simpleCoalParcelFoam"; fail=1; }
for m in "Mass transfer devolatilisation" "Mass transfer surface reaction"; do
    grep "$m" "$WORK/full/log.of" | tail -1 | grep -qE "= +[0.]*[1-9]" ||
        { echo "full case: $m is zero (the case does not test it)"; fail=1; }
done
compareCase full

# Decomposed: full on two processors split across the channel (the
# central inlet split between them), against OpenFOAM's own -parallel run
# (random numbers are per processor). Must-fail control: C2 changed, run
# decomposed.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
for c in parallel parallel_vela control_parallel; do
    rm -rf "${WORK:?}/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/full/0" "$WORK/full/constant" "$WORK/full/system" "$WORK/$c/"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$WORK/$c/system/decomposeParDict"
    (cd "$WORK/$c" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed in $c"; exit 1; }
done
edit "$WORK/control_parallel/constant/${CLOUD}Properties" "re.sub(r'(\n\s*C2\s+)0\.002;', r'\g<1>0.0021;', s)"
(cd "$WORK/parallel" && $MPIRUN -np 2 simpleCoalParcelFoam -parallel > log.of 2>&1 < /dev/null &&
    reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed"; tail "$WORK/parallel/log.of"; exit 1; }
for c in parallel_vela control_parallel; do
    ($MPIRUN -np 2 "$BUILD/vela" -parallel -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 < /dev/null &&
        cd "$WORK/$c" && reconstructPar > log.reconstructPar 2>&1) ||
        { echo "vela -parallel failed in $c"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
grep -q "^nProcs : 2" "$WORK/parallel_vela/log.vela" || { echo "vela did not run on 2 processes"; fail=1; }
compareCase parallel
echo "-- control_parallel (VelaCFD), must FAIL"
if compareFields "$WORK/parallel/30" "$WORK/control_parallel/30" 1e-7 1e-4 1e-6 >/dev/null &&
    compareLog "$WORK/parallel/log.of" "$WORK/control_parallel/log.vela" 1e-7 >/dev/null; then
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

for c in control_C2 control_epsilon0; do
    runVela "$WORK/$c"
    echo "-- $c (VelaCFD), must FAIL"
    if compareFields "$WORK/full/30" "$WORK/$c/30" 1e-7 1e-4 1e-6 >/dev/null &&
        compareLog "$WORK/full/log.of" "$WORK/$c/log.vela" 1e-7 >/dev/null; then
        echo "== $c: the comparison did not detect the change"
        fail=1
    else
        echo "== $c: detected (PASS)"
    fi
done

[ "$fail" = 0 ] && echo "== simpleCoalParcelFoam validation: PASS" || echo "== simpleCoalParcelFoam validation: FAIL"
exit "$fail"
