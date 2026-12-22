#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# simpleFoam turbulentFlatPlate against OpenFOAM v1912: the tutorial's
# level-3 mesh (blockMeshDict.template with 24+113 x 97 cells and wall
# grading 175, y+ about 30), 5 SIMPLE iterations, with
#
#   kOmegaSST   the tutorial's 0.kOmegaSST (omegaWallFunction, nutkWallFunction)
#   kEpsilon    the tutorial's 0.kEpsilon (epsilonWallFunction)
#
# and its function objects: yPlus, writeCellCentres and wallShearStress
# (the tutorial's #includeFunc entries written out). Compared at the last
# iteration: every field below 1e-8 times its largest value, and the
# bottomWall values of yPlus, nut and wallShearStress below 1e-8.
#
# The Debian OpenFOAM v1912 build computes wallShearStress with its
# defective `vector & symmTensor` product (the result written into the
# vector's storage; see docs/solvers.md): VelaCFD runs with
# VELA_EMULATE_V1912_ALIASING=1, which reproduces it on every odd face of
# the patch, when the reference is that build.
#
# The tutorial's finer meshes (grading 1500 and 9300) amplify round-off past
# 1e-6 within 5 iterations in both codes alike, and longer runs drift the
# same way (1e-6 after 20 iterations), so the gate stays short.
#
# Must-fail control: kOmegaSST with nu changed by 0.1% in VelaCFD's copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/turbulent_flat_plate_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: turbulent_flat_plate_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/turbulentFlatPlate" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

# Ubuntu's OpenFOAM v1912 aborts in functionObjectList::read()
# (dictionary::digest() fails on its SHA1 stream), so simpleFoam preloads a
# library returning a fixed digest. That build also has the aliasing defect.
PRELOAD=""
ALIASING=0
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
    ALIASING=1
fi

ITERS=5

# plate <dir> <model>: the tutorial on the level-3 mesh, tight solvers.
plate() {
    rm -rf "${1:?}"
    cp -r "$TUT/incompressible/simpleFoam/turbulentFlatPlate" "$1"
    chmod -R u+w "$1"
    rm -f "$1/Allrun" "$1/Allclean"
    cp "$1/constant/turbulenceProperties.orig" "$1/constant/turbulenceProperties"
    fd -entry RAS/RASModel -set "$2" "$1/constant/turbulenceProperties"
    rm -rf "$1/0"
    cp -r "$1/0.$2" "$1/0"
    python3 - "$1" <<'PY'
import sys
d = sys.argv[1]
s = open(f"{d}/system/blockMeshDict.template").read().replace("GRADING", "175")
s = s.replace("( 96 385 1)", "( 24 97 1)", 1).replace("(449 385 1)", "(113 97 1)", 1)
open(f"{d}/system/blockMeshDict", "w").write(s)

p = f"{d}/system/controlDict"
s = open(p).read()
# The tutorial's #includeFunc entries, as v1912 expands them.
for name in ("writeCellCentres", "wallShearStress"):
    s = s.replace(f'#includeFunc "{name}"',
                  f'{name} {{ type {name}; libs ("libfieldFunctionObjects.so"); '
                  'executeControl writeTime; writeControl writeTime; }')
open(p, "w").write(s)

p = f"{d}/system/fvSolution"
s = open(p).read()
i, j = s.index("solvers"), s.index("SIMPLE")
s = (s[:i] + "solvers\n{\n"
     "    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 20000; }\n"
     '    "(U|k|epsilon|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }\n'
     "}\n\n" + s[j:])
open(p, "w").write(s)
PY
    fd -entry SIMPLE/residualControl -remove "$1/system/fvSolution" || true
    # yPlus's `patches` entry: v1912's yPlus does not read it (every wall).
    fd -entry functions/yPlus/patches -remove "$1/system/controlDict"
    for e in "endTime $ITERS" "writeControl timeStep" "writeInterval $ITERS" "writePrecision 17" \
        "writeFormat ascii" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$1/system/controlDict"
    done
    (cd "$1" && blockMesh > log.blockMesh 2>&1)
}

# Boundary values of one patch, scalar or vector, below rtol of the largest
# reference value.
cmp_patch() {
    python3 - "$@" <<'PY'
import re, sys
a, b, patch, rtol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
def vals(path):
    s = open(path).read()
    s = s[s.index("boundaryField"):]
    m = re.search(r"\n\s*" + patch + r"\s*\{(.*?)\n\s*\}", s, re.S)
    v = re.search(r"value\s+nonuniform\s+List<\w+>\s*\d+\s*\((.*?)\)\s*;", m.group(1), re.S)
    if not v:  # uniform: compared as one value
        v = re.search(r"value\s+uniform\s+(\S[^;]*);", m.group(1))
    return [float(x) for x in re.findall(r"[-+0-9.eE]+", v.group(1))]
ok = True
for f in sys.argv[5:]:
    x, y = vals(f"{b}/{f}"), vals(f"{a}/{f}")
    d = max(abs(p - q) for p, q in zip(x, y)) / (max(abs(v) for v in x) or 1.0) if len(x) == len(y) else float("inf")
    good = d <= rtol
    ok &= good
    print(f"  {f} on {patch}: {len(x)} values, rel {d:.2e}" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

fail=0
run_case() { # <model> <turbulence fields>
    local m=$1 o="$WORK/$1" v="$WORK/$1_vela"
    plate "$o" "$m"
    cp -r "$o" "$v"
    (cd "$o" && LD_PRELOAD="$PRELOAD" simpleFoam > log.simpleFoam 2>&1) || { echo "simpleFoam failed: $o"; exit 1; }
    (cd "$v" && VELA_EMULATE_V1912_ALIASING=$ALIASING "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$v/log.vela"; echo "vela failed: $v"; exit 1; }
    echo "== $m: $ITERS iterations"
    python3 "$COMPARE" "$v/$ITERS" "$o/$ITERS" 1e-8 U p phi $2 nut || fail=1
    cmp_patch "$v/$ITERS" "$o/$ITERS" bottomWall 1e-8 yPlus nut wallShearStress || fail=1
}

run_case kOmegaSST "k omega"
run_case kEpsilon "k epsilon"

echo "== control: kOmegaSST with nu changed by 0.1% (must fail)"
c="$WORK/kOmegaSST_control"
rm -rf "${c:?}"
cp -r "$WORK/kOmegaSST_vela" "$c"
rm -rf "${c:?}/$ITERS"
python3 - "$c/constant/transportProperties" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
m = re.search(r"(\nnu\s+(?:\[[^\]]*\]\s*)?)([-+0-9.eE]+)", s)
s = s[:m.start(2)] + repr(float(m.group(2)) * 1.001) + s[m.end(2):]
open(p, "w").write(s)
PY
(cd "$c" && VELA_EMULATE_V1912_ALIASING=$ALIASING "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed: $c"; exit 1; }
if python3 "$COMPARE" "$c/$ITERS" "$WORK/kOmegaSST/$ITERS" 1e-8 U k omega > /dev/null; then
    echo "control passed: the comparison cannot tell nu apart"
    fail=1
else
    echo "  control fails as it should"
fi

[ $fail = 0 ] && echo "turbulentFlatPlate: all cases match OpenFOAM" || { echo "turbulentFlatPlate: FAILED"; exit 1; }
