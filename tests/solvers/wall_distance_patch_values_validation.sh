#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The wall distance on non-wall patches, in both OpenFOAM dialects.
# OpenFOAM v2412's meshWave wall distance ends with
# y.correctBoundaryConditions(): the zeroGradient y on the patches that are
# neither walls nor coupled holds its cells' distance. OpenFOAM v1912 keeps
# the wave's face distance there. kOmegaSST reads y in F2 on the inlet faces
# beside a wall, which sets nut there (the inlet's calculated nut is
# a1 k/max(a1 omega, b1 F2 sqrt(S2))), and that nut enters the momentum
# equation of the first step: with v1912's face distances in a v2412 case U
# is 1e-3 off after one step.
#
# Case (authored for this gate): a 2-D channel, 12 x 16 cells graded towards
# both walls, inlet and outlet patches meeting the walls, simpleFoam with
# kOmegaSST (nutkWallFunction, kqRWallFunction, omegaWallFunction), 3 SIMPLE
# iterations with tight solvers. Variants:
#
#   sst        uniform start
#   sstProfile non-uniform start (a parabolic U profile), linearUpwind U
#
# v2412: both variants with the v2412 banner against what OpenFOAM v2412
# computed, stored in tests/solvers/data/v2412WallDistPatchValues (17
# digits). Must-fail control: sst without the banner (v1912 forms).
# v1912 (when OpenFOAM v1912 is sourced, as in CI): both variants without the
# banner against a live run. Must-fail control: sst with nu changed by 0.1%.
# Compared at the last iteration: every field and the inlet and outlet nut
# below 1e-8 times the largest value.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/wall_distance_patch_values_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "wall_distance_patch_values_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: wall_distance_patch_values_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412WallDistPatchValues"
COMPARE="$HERE/compare_fields.py"
FIELDS_LIST="U p phi k omega nut"
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

ITERS=3

# channel <dir> <variant> <banner 0|1> <mesher command...>
channel() {
    rm -rf "${1:?}"
    mkdir -p "$1/system" "$1/constant" "$1/0"
    python3 - "$1" "$2" "$ITERS" "$3" <<'PY'
import sys
d, variant, iters, banner = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4] == "1"
# The v2412 banner makes VelaCFD read the case in the v2412 dialect.
H = ("/*---*\\\n| Version:  v2412 |\n\\*---*/\n" if banner else "") + \
    "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
def w(path, cls, obj, body):
    open(f"{d}/{path}", "w").write(H % (cls, obj) + body)

w("system/blockMeshDict", "dictionary", "blockMeshDict", """
scale 1;
vertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 0.1) (2 0 0.1) (2 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (12 16 1) simpleGrading (1.5 ((0.5 0.5 3) (0.5 0.5 0.333333333333)) 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
""")
w("system/controlDict", "dictionary", "controlDict", f"""
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime {iters}; deltaT 1;
writeControl timeStep; writeInterval {iters}; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
""")
div_u = "bounded Gauss linearUpwind grad(U)" if variant == "sstProfile" else "bounded Gauss upwind"
w("system/fvSchemes", "dictionary", "fvSchemes", f"""
ddtSchemes {{ default steadyState; }}
gradSchemes {{ default Gauss linear; }}
divSchemes
{{
    default none;
    div(phi,U) {div_u};
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear corrected; }}
interpolationSchemes {{ default linear; }}
snGradSchemes {{ default corrected; }}
wallDist {{ method meshWave; }}
""")
w("system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 20000; }
    "(U|k|omega)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 0; consistent no; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; k 0.7; omega 0.7; } }
""")
w("constant/transportProperties", "dictionary", "transportProperties",
  "transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] 1e-4;\n")
w("constant/turbulenceProperties", "dictionary", "turbulenceProperties",
  "simulationType RAS;\nRAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }\n")

def field(name, cls, dims, internal, patches):
    body = f"dimensions {dims};\ninternalField {internal};\nboundaryField\n{{\n"
    for p, bc in patches:
        body += f"    {p} {{ {bc} }}\n"
    body += "    frontAndBack { type empty; }\n}\n"
    w(f"0/{name}", cls, name, body)

if variant == "sstProfile":
    # Parabolic profile in the 16 cell rows (centres from the graded mesh are
    # not needed: a per-cell list in cell order, rows of 12 cells).
    import math
    r, n = 3.0, 8
    g = r ** (1.0 / (n - 1))
    h = [g ** i for i in range(n)]
    h = [x / sum(h) * 0.5 for x in h]
    edges = [0.0]
    for x in h + list(reversed(h)):
        edges.append(edges[-1] + x)
    ys = [(edges[j] + edges[j + 1]) / 2 for j in range(16)]
    cells = []
    for y in ys:
        for i in range(12):
            u = 1.5 * 4 * y * (1 - y)
            cells.append(f"({u:.17g} {0.01 * math.sin(3.0 * i + 7.0 * y):.17g} 0)")
    uint = "nonuniform List<vector> %d (\n%s\n)" % (len(cells), "\n".join(cells))
else:
    uint = "uniform (1 0 0)"
field("U", "volVectorField", "[0 1 -1 0 0 0 0]", uint,
      [("inlet", "type fixedValue; value uniform (1 0 0);"),
       ("outlet", "type zeroGradient;"),
       ("walls", "type noSlip;")])
field("p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
      [("inlet", "type zeroGradient;"),
       ("outlet", "type fixedValue; value uniform 0;"),
       ("walls", "type zeroGradient;")])
field("k", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0.01",
      [("inlet", "type fixedValue; value uniform 0.01;"),
       ("outlet", "type zeroGradient;"),
       ("walls", "type kqRWallFunction; value uniform 0.01;")])
field("omega", "volScalarField", "[0 0 -1 0 0 0 0]", "uniform 10",
      [("inlet", "type fixedValue; value uniform 10;"),
       ("outlet", "type zeroGradient;"),
       ("walls", "type omegaWallFunction; value uniform 10;")])
field("nut", "volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0",
      [("inlet", "type calculated; value uniform 0;"),
       ("outlet", "type calculated; value uniform 0;"),
       ("walls", "type nutkWallFunction; value uniform 0;")])
PY
    local c=$1
    shift 3
    (cd "$c" && "$@" > log.blockMesh 2>&1) || { echo "blockMesh failed: $c"; exit 1; }
}

# Boundary values of one patch below rtol of the largest reference value.
cmp_patch() {
    python3 - "$@" <<'PY'
import re, sys
a, b, patch, rtol = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
def vals(path):
    s = open(path).read()
    s = s[s.index("boundaryField"):]
    m = re.search(r"\n\s*" + patch + r"\s*\{(.*?)\n\s*\}", s, re.S)
    v = re.search(r"value\s+nonuniform\s+List<\w+>\s*\d+\s*\((.*?)\)\s*;", m.group(1), re.S)
    if not v:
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
check() {  # <vela time dir> <reference time dir>
    python3 "$COMPARE" "$1" "$2" 1e-8 $FIELDS_LIST || fail=1
    cmp_patch "$1" "$2" inlet 1e-8 nut || fail=1
    cmp_patch "$1" "$2" outlet 1e-8 nut || fail=1
}
vela_run() {  # <case dir>
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; echo "vela failed: $1"; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    for v in sst sstProfile; do
        o="$WORK/ref_$v"
        channel "$o" "$v" 1 blockMesh
        (cd "$o" && simpleFoam > log.simpleFoam 2>&1) || { tail -20 "$o/log.simpleFoam"; exit 1; }
        grep -q "Version: *2412" "$o/log.simpleFoam" || { echo "not OpenFOAM v2412"; exit 1; }
        mkdir -p "$REF/$v/$ITERS"
        for f in $FIELDS_LIST; do cp "$o/$ITERS/$f" "$REF/$v/$ITERS/"; done
    done
    echo "references written to $REF"
    exit 0
fi

for v in sst sstProfile; do
    c="$WORK/v2412_$v"
    channel "$c" "$v" 1 "$BUILD/vela" blockMesh
    vela_run "$c"
    grep -q "OpenFOAM v2412 forms" "$c/log.vela" || { echo "$c: not read in the v2412 dialect"; fail=1; }
    echo "== v2412 $v: $ITERS iterations against the stored v2412 output"
    check "$c/$ITERS" "$REF/$v/$ITERS"
done
echo "== v2412 control: sst in the v1912 dialect (must fail)"
c="$WORK/v2412_control"
channel "$c" sst 0 "$BUILD/vela" blockMesh
vela_run "$c"
if python3 "$COMPARE" "$c/$ITERS" "$REF/sst/$ITERS" 1e-8 $FIELDS_LIST > "$c/compare.log" 2>&1; then
    echo "control passed: the comparison cannot tell the dialects apart"
    fail=1
else
    echo "  control fails as it should"
fi

if command -v simpleFoam > /dev/null && [ -z "${VELA_WALLDIST_SKIP_V1912:-}" ]; then
    for v in sst sstProfile; do
        o="$WORK/v1912_$v" c="$WORK/v1912_${v}_vela"
        channel "$o" "$v" 0 blockMesh
        cp -r "$o" "$c"
        (cd "$o" && simpleFoam > log.simpleFoam 2>&1) || { tail -20 "$o/log.simpleFoam"; echo "simpleFoam failed: $o"; exit 1; }
        vela_run "$c"
        echo "== v1912 $v: $ITERS iterations against $(command -v simpleFoam)"
        check "$c/$ITERS" "$o/$ITERS"
    done
    echo "== v1912 control: sst with nu changed by 0.1% (must fail)"
    c="$WORK/v1912_control"
    rm -rf "${c:?}"
    cp -r "$WORK/v1912_sst_vela" "$c"
    rm -rf "${c:?}/$ITERS"
    sed -i 's/^nu \[0 2 -1 0 0 0 0\] 1e-4;/nu [0 2 -1 0 0 0 0] 1.001e-4;/' "$c/constant/transportProperties"
    vela_run "$c"
    if python3 "$COMPARE" "$c/$ITERS" "$WORK/v1912_sst/$ITERS" 1e-8 U k omega > /dev/null; then
        echo "control passed: the comparison cannot tell nu apart"
        fail=1
    else
        echo "  control fails as it should"
    fi
else
    echo "== v1912: OpenFOAM is not sourced, skipped"
fi

[ $fail = 0 ] && echo "wall distance on non-wall patches: all cases match OpenFOAM" || {
    echo "wall distance on non-wall patches: FAILED"
    exit 1
}
