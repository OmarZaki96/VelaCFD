#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the kinematic particle cloud: VelaCFD (the `vela`
# command, as icoUncoupledKinematicParcelFoam) against a real OpenFOAM
# installation, on the hopperInitialState tutorial (3300 glass beads falling
# in a 2-D hopper) with the collision model switched off (collisions have
# their own gate, collision_validation.sh) and the walls rebounding the
# parcels instead. Parcels are matched by origId and every one is compared
# (position, velocity, diameter, age); the parcel sets must be equal. The
# cloud is deterministic (manual injection, no random numbers), so the match
# is to round-off.
#
# Cases:
#   rebound   walls rebound (e 0.97, mu 0.09), to 0.25 s
#   escape    a moving carrier (uniform U, noSlip walls: cellPoint point
#             values differ at the walls), the side walls turned into a
#             plain patch (parcels escape), rho by cellPoint, analytical
#             integration, to 0.1 s
#   stick     standardWallInteraction stick, to 0.2 s
#   restart   escape, restarted at 0.05 s from OpenFOAM's own output
#             (lagrangian and uniform/lagrangian state), to 0.1 s
#   icoTracks the icoUncoupledKinematicCloud function object in pimpleFoam
#             (lid-driven cavity, cellPoint U), to 0.3 s, with its own
#             must-fail control (rho0 x1.001)
# The cloud summary of the log (parcel count, mass, momentum, escape and
# stick statistics) must match too. The rebound case also runs the cloud
# function objects (cloudInfo, dataCloud, vtkCloud with parcel selections,
# particleDistribution):
# their files and functionObjectProperties entries must match.
#
# Must-fail control: the rebound comparison is repeated with the particle
# density changed by 0.1% in the VelaCFD copy, and that comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/kinematic_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: kinematic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v icoUncoupledKinematicParcelFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (icoUncoupledKinematicParcelFoam not found)"; exit 1; }
for b in vela velaIcoUncoupledKinematicParcel; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/compare_cloud.py"
TOL=${VELA_CLOUD_TOL:-1e-9}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState"
echo "== OpenFOAM: $(command -v icoUncoupledKinematicParcelFoam), tutorial: $TUT, work dir: $WORK"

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
setControl() {  # case endTime writeInterval
    edit "$1/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime $2;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval $3;', s)"
    edit "$1/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
}

base="$WORK/hopper"
rm -rf "$base"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base"/[1-9]* "$base"/0.[0-9]* "$base/constant/polyMesh"
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
edit "$base/constant/kinematicCloudProperties" "re.sub(r'collisionModel\s+\w+;', 'collisionModel none;', s)"
# The tutorial resolves wall contact with the collision model; without it,
# the walls rebound the parcels.
edit "$base/constant/kinematicCloudProperties" "re.sub(r'patchInteractionModel\s+none;', \
    'patchInteractionModel standardWallInteraction;\\n    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }', s)"

mk() {  # name: copies the base case
    rm -rf "$WORK/$1"
    cp -r "$base" "$WORK/$1"
}
mk rebound
setControl "$WORK/rebound" 0.25 0.05
# The cloud function objects on the rebound case: cloudInfo, dataCloud
# (label/scalar/vector fields, stride and field selections), vtkCloud
# (ascii with field and stride selections and a field list; binary
# cellData with every field) and particleDistribution (raw and csv).
python3 - "$WORK/rebound/system/controlDict" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
fo = """functions
{
    info1 { type cloudInfo; libs (lagrangianFunctionObjects); clouds (kinematicCloud); writeControl writeTime; }
    data1 { type dataCloud; libs (lagrangianFunctionObjects); cloud kinematicCloud; field d; precision 10;
        writeControl writeTime; selection { s { action add; source stride; stride 3; } } }
    data2 { type dataCloud; libs (lagrangianFunctionObjects); cloud kinematicCloud; field U; writeControl writeTime; }
    data3 { type dataCloud; libs (lagrangianFunctionObjects); cloud kinematicCloud; field origId; writeControl writeTime;
        selection { a { action all; } b { action subtract; source field; field U; accept (greater 0.5); } } }
    vtk1 { type vtkCloud; libs (lagrangianFunctionObjects); format ascii; precision 12; cloud kinematicCloud;
        fields (U d "orig.*"); writeControl writeTime;
        selection { all { action all; } low { action subtract; source field; field origId; accept (less 100) or (ge 3000); }
            slow { action subset; source field; field U; accept (greater 0.05); }
            big { action subset; source field; field d; accept (greater 0) and (less 1); }
            s4 { action subset; source stride; stride 4; } } }
    vtk2 { type vtkCloud; libs (lagrangianFunctionObjects); clouds (".*"); cellData true; writeControl writeTime; }
    pd1 { type particleDistribution; libs (fieldFunctionObjects); cloud kinematicCloud; writeControl writeTime;
        nameVsBinWidth ((d 0.0007) (U 0.05) (age 0.003) (origId 100)); tagField typeId; setFormat raw; }
    pd2 { type particleDistribution; libs (fieldFunctionObjects); cloud kinematicCloud; writeControl writeTime;
        nameVsBinWidth ((U 0.02)); setFormat csv; }
}

"""
i = s.rindex("// ****")
open(p, "w").write(s[:i] + fo + s[i:])
PY
mk escape
setControl "$WORK/escape" 0.1 0.05
edit "$WORK/escape/0/U" "re.sub(r'internalField\s+uniform\s*\([^)]*\);', 'internalField uniform (0.3 -0.5 0);', s)"
edit "$WORK/escape/constant/polyMesh/boundary" \
    "re.sub(r'(walls\s*\{\s*type\s+)wall;\s*inGroups\s+(1|List<word> 1)\s*\(wall\);', r'\1patch;', s)"
edit "$WORK/escape/constant/kinematicCloudProperties" "re.sub(r'U(\s+)Euler;', r'U\1analytical;', s)"
edit "$WORK/escape/constant/kinematicCloudProperties" "re.sub(r'rho(\s+)cell;', r'rho\1cellPoint;', s)"
mk stick
setControl "$WORK/stick" 0.2 0.1
edit "$WORK/stick/constant/kinematicCloudProperties" \
    "re.sub(r'type rebound; e 0.97; mu 0.09;', 'type stick;', s)"

fail=0
# Ubuntu's v1912 package aborts in dictionary::digest() with function
# objects: a preloaded stub returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
runOF() {
    (cd "$1" && LD_PRELOAD="$PRELOAD" icoUncoupledKinematicParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
runVela() {  # case [binary]
    local bin=${2:-vela}
    "$BUILD/$bin" -strict -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
# Cloud summary lines of the log (all time steps), without timings.
summary() {
    awk '/^Cloud: /{on=1} /^ExecutionTime|^Timing/{on=0} on' "$1" |
        grep -vE "^Cloud: .* injector:|^    Added|^$" || true
}
compareCase() {  # name times...
    local name=$1
    shift
    local ok=1
    for t in "$@"; do
        echo "-- $name, t = $t"
        python3 "$COMPARE" "$WORK/$name/$t/lagrangian/kinematicCloud" "$WORK/${name}_vela/$t/lagrangian/kinematicCloud" \
            "$TOL" || ok=0
    done
    if ! diff -q <(summary "$WORK/$name/log.of") <(summary "$WORK/${name}_vela/log.vela") >/dev/null; then
        # Round-off in the last printed digit is accepted; anything else is not.
        python3 - "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" <<'PY' || ok=0
import re, sys
def nums(p):
    out, on = [], False
    for line in open(p):
        if line.startswith("Cloud: ") and "injector" not in line:
            on = True
        elif line.startswith(("ExecutionTime", "Timing")):
            on = False
        elif on:
            out.append([float(x) for x in re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", line)])
    return out
a, b = nums(sys.argv[1]), nums(sys.argv[2])
if len(a) != len(b):
    sys.exit("cloud summaries differ in length: %d vs %d lines" % (len(a), len(b)))
worst = 0.0
for x, y in zip(a, b):
    if len(x) != len(y):
        sys.exit("cloud summary lines differ: %s vs %s" % (x, y))
    for u, v in zip(x, y):
        worst = max(worst, abs(u - v) / max(abs(u), abs(v), 1e-300))
print("cloud summary: max relative difference %.3e" % worst)
sys.exit(0 if worst < 1e-9 else 1)
PY
    else
        echo "cloud summary: identical"
    fi
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

for name in rebound escape stick; do
    rm -rf "$WORK/${name}_vela"
    cp -r "$WORK/$name" "$WORK/${name}_vela"
done
rm -rf "$WORK/rebound_control"
cp -r "$WORK/rebound" "$WORK/rebound_control"
edit "$WORK/rebound_control/constant/kinematicCloudProperties" "re.sub(r'rho0(\s+)964;', r'rho0\g<1>964.964;', s)"

for name in rebound escape stick; do runOF "$WORK/$name"; done
runVela "$WORK/rebound_vela"
grep -q "^VelaCFD .* vela (icoUncoupledKinematicParcelFoam)" "$WORK/rebound_vela/log.vela" ||
    { echo "vela did not run icoUncoupledKinematicParcelFoam"; fail=1; }
runVela "$WORK/escape_vela" velaIcoUncoupledKinematicParcel
runVela "$WORK/stick_vela"
runVela "$WORK/rebound_control"

compareCase rebound 0.05 0.1 0.15 0.2 0.25
# Cloud function objects of the rebound case.
FO="$HERE/../functionObjects"
echo "-- rebound: cloudInfo, dataCloud, vtkCloud and particleDistribution"
python3 "$FO/compare_clouds.py" --tree "$WORK/rebound_vela/postProcessing" "$WORK/rebound/postProcessing" "$TOL" || fail=1
for v in vtk1 vtk2; do
    python3 "$FO/compare_vtk.py" "$WORK/rebound_vela/postProcessing/$v" "$WORK/rebound/postProcessing/$v" "$TOL" \
        rebound_vela rebound clouds || fail=1
done
for t in 0.05 0.1 0.15 0.2 0.25; do
    p=uniform/functionObjects/functionObjectProperties
    if ! diff -q <(sed '1,/^}/d' "$WORK/rebound/$t/$p") <(sed '1,/^}/d' "$WORK/rebound_vela/$t/$p") > /dev/null; then
        echo "  $t/$p differs  FAILED"
        fail=1
    fi
done
grep -q "After filtering using [1-9][0-9]*/3300 parcels" "$WORK/rebound/log.of" ||
    { echo "rebound: the vtkCloud selection kept no parcel (the case does not test it)"; fail=1; }
compareCase escape 0.05 0.1
compareCase stick 0.1 0.2
grep -q "escape                      = [1-9]" "$WORK/escape/log.of" ||
    { echo "escape case: no parcel escaped (the case does not test escape)"; fail=1; }
grep -q "stick                       = [1-9]" "$WORK/stick/log.of" ||
    { echo "stick case: no parcel stuck (the case does not test stick)"; fail=1; }

# Restart from OpenFOAM's 0.05 s output.
for c in restart restart_vela; do
    rm -rf "$WORK/$c"
    mkdir "$WORK/$c"
    cp -r "$WORK/escape/0" "$WORK/escape/0.05" "$WORK/escape/constant" "$WORK/escape/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart 0.1
for f in cloudProperties kinematicCloudOutputProperties; do
    a="$WORK/restart/0.1/uniform/lagrangian/kinematicCloud/$f"
    b="$WORK/restart_vela/0.1/uniform/lagrangian/kinematicCloud/$f"
    if ! diff -q <(sed '1,/^\/\/ \*/d' "$a") <(sed '1,/^\/\/ \*/d' "$b") >/dev/null; then
        echo "uniform/lagrangian/kinematicCloud/$f differs:"
        diff <(sed '1,/^\/\/ \*/d' "$a") <(sed '1,/^\/\/ \*/d' "$b") | head -10
        fail=1
    fi
done

# icoUncoupledKinematicCloud: the same kind of cloud tracked by a function
# object inside pimpleFoam (the lid-driven cavity, one cell thick with wall
# front and back faces, U slip there), cellPoint U updated every step, with
# cloudInfo after it; to 0.3 s.
CAV="$(dirname "$(dirname "$TUT")")/../../incompressible/icoFoam/cavity/cavity"
ico="$WORK/icoTracks"
rm -rf "$ico" && cp -r "$CAV" "$ico" && chmod -R u+w "$ico"
rm -rf "$ico"/log.* "$ico"/0.[0-9]* "$ico/constant/polyMesh"
python3 - "$ico" "$base/constant/kinematicCloudProperties" <<'PY'
import re, sys
c, props = sys.argv[1], sys.argv[2]
def sub(path, pat, rep, count=1):
    s = open(path).read()
    s2 = re.sub(pat, rep, s, count=count, flags=re.S)
    if s2 == s:
        sys.exit("no effect on " + path + ": " + pat)
    open(path, "w").write(s2)
sub(c + "/system/blockMeshDict", r"(frontAndBack\s*\{\s*type\s+)empty;", r"\1wall;")
sub(c + "/0/U", r"(frontAndBack\s*\{\s*type\s+)empty;", r"\1slip;")
sub(c + "/0/p", r"(frontAndBack\s*\{\s*type\s+)empty;", r"\1zeroGradient;")
sub(c + "/system/fvSchemes", r"div\(phi,U\)[^;]*;", "div(phi,U) Gauss linear;\n    div((nuEff*dev2(T(grad(U))))) Gauss linear;")
hdr = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
open(c + "/system/fvSolution", "w").write(hdr % ("dictionary", "fvSolution") + """solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; momentumPredictor yes; }
""")
open(c + "/constant/transportProperties", "w").write(hdr % ("dictionary", "transportProperties") +
                                                     "transportModel Newtonian;\nnu 0.01;\nrho 1.2;\n")
open(c + "/constant/turbulenceProperties", "w").write(hdr % ("dictionary", "turbulenceProperties") +
                                                      "simulationType laminar;\n")
open(c + "/constant/g", "w").write(hdr % ("uniformDimensionedVectorField", "g") +
                                   "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n")
s = open(props).read()
s = re.sub(r"rho0\s+964;", "rho0 2000;", s)
s = re.sub(r"value\s+0\.006;", "value 0.0005;", s)
s = re.sub(r"maxInteractionDistance\s+0\.006;", "maxInteractionDistance 0.0005;", s)
open(c + "/constant/kinematicCloudProperties", "w").write(s)
pos = ["(%g %g 0.005)" % (0.015 + 0.017 * i, 0.02 + 0.017 * j) for i in range(5) for j in range(5)]
open(c + "/constant/kinematicCloudPositions", "w").write(hdr % ("vectorField", "kinematicCloudPositions") +
                                                         "(\n" + "\n".join(pos) + "\n)\n")
s = open(c + "/system/controlDict").read()
for k, v in (("application", "pimpleFoam"), ("endTime", "0.3"), ("writeControl", "timeStep"),
             ("writeInterval", "20"), ("writePrecision", "15")):
    s = re.sub(r"\n%s\s+[^;]*;" % k, "\n%s %s;" % (k, v), s)
i = s.rindex("// ****")
s = s[:i] + """functions
{
    tracks { type icoUncoupledKinematicCloud; libs (lagrangianFunctionObjects); }
    info { type cloudInfo; libs (lagrangianFunctionObjects); clouds (kinematicCloud); }
}

""" + s[i:]
open(c + "/system/controlDict", "w").write(s)
PY
(cd "$ico" && blockMesh > log.blockMesh 2>&1) || { echo "icoTracks: blockMesh failed"; exit 1; }
for c in icoTracks_vela icoTracks_control; do rm -rf "$WORK/$c" && cp -r "$ico" "$WORK/$c"; done
edit "$WORK/icoTracks_control/constant/kinematicCloudProperties" "re.sub(r'rho0 2000;', 'rho0 2002;', s)"
(cd "$ico" && LD_PRELOAD="$PRELOAD" pimpleFoam > log.of 2>&1) || { echo "OpenFOAM failed in $ico"; tail "$ico/log.of"; exit 1; }
for c in icoTracks_vela icoTracks_control; do
    "$BUILD/vela" -strict -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 ||
        { echo "vela failed in $c"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
ok=1
for t in 0.1 0.2 0.3; do
    echo "-- icoTracks, t = $t"
    python3 "$COMPARE" "$ico/$t/lagrangian/kinematicCloud" "$WORK/icoTracks_vela/$t/lagrangian/kinematicCloud" "$TOL" || ok=0
done
python3 "$HERE/../functionObjects/compare_clouds.py" --tree "$WORK/icoTracks_vela/postProcessing" "$ico/postProcessing" "$TOL" || ok=0
[ "$ok" = 1 ] && echo "== icoTracks: PASS" || { echo "== icoTracks: FAIL"; fail=1; }
if python3 "$COMPARE" "$ico/0.3/lagrangian/kinematicCloud" "$WORK/icoTracks_control/0.3/lagrangian/kinematicCloud" \
    "$TOL" >/dev/null; then
    echo "== icoTracks control (rho0 x1.001): PASSED the comparison: FAIL"
    fail=1
else
    echo "== icoTracks control (rho0 x1.001): detected (as it must be)"
fi

echo "-- must-fail control (rho0 changed by 0.1%)"
if python3 "$COMPARE" "$WORK/rebound/0.25/lagrangian/kinematicCloud" \
    "$WORK/rebound_control/0.25/lagrangian/kinematicCloud" "$TOL" >/dev/null; then
    echo "== control: the perturbed run PASSED the comparison (the gate cannot detect a change): FAIL"
    fail=1
else
    echo "== control: detected (as it must be)"
fi
if python3 "$HERE/../functionObjects/compare_clouds.py" --tree "$WORK/rebound_control/postProcessing" \
    "$WORK/rebound/postProcessing" "$TOL" >/dev/null; then
    echo "== control (function objects): the perturbed run PASSED the comparison: FAIL"
    fail=1
else
    echo "== control (function objects): detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== kinematic cloud validation: PASS" || { echo "== kinematic cloud validation: FAIL"; exit 1; }
