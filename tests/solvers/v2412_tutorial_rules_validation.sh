#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 rules that v2412 tutorials rely on
# (io::v2412Dialect(): a case whose controlDict banner names v2306 or
# later), run on tutorials that OpenFOAM v1912 ships as well: the 2026-12-23
# coverage sweep found these tutorials match v2412 only with v2412's rules
# (the same run with v1912's rules differs from v2412 by 7e-6 to 2):
#   - backwardFacingStep2D: simpleFoam, kOmegaSST, wall functions;
#   - circuitBoardCooling: buoyantSimpleFoam, kEpsilon, thermal baffles
#     between touching wall patches;
#   - freePiston: coldEngineFoam, kEpsilon, moving piston;
#   - flamePropagationWithObstacles: PDRFoam, PDR kEpsilon, obstacles.
#   - verticalChannel: simpleReactingParcelFoam (coarsened 5x, laminar,
#     cloud off); its outlet inletOutlet H2O and T have no "value" entry,
#     which v2412 starts from the cell values (v1912 from inletValue).
#   - cavityCrankNicolson: icoFoam cavity with CrankNicolson 0.9, two steps:
#     v2412 evaluates the old-time ddt0 fields once per time step (v1912
#     at each use), so the second step's ddtCorr differs.
#   - damBreakCrankNicolson: interFoam damBreak with CrankNicolson 0.9,
#     three steps: v2412's alpha equation takes the high-order flux with
#     phi and alpha (v1912 with the Crank-Nicolson blends), and the ddt0
#     rule above.
#   - airFoil2DRoughWall: simpleFoam SpalartAllmaras with
#     nutkRoughWallFunction walls: v2412's SpalartAllmaras estimates k from
#     nuTilda and the strain rate for k-based wall functions (v1912: zero).
#   - squareBumpCrankNicolson, mixerSRF, throttle3D, rectangularDuct: the
#     2026-12-30 check of solvers whose v2412 tutorials match but had only
#     v1912 gates; with a v2412 banner these four differ from their v1912
#     runs (shallowWaterFoam's CrankNicolson ddt0 rule; SRFSimpleFoam,
#     reactingHeterogenousParcelFoam kOmegaSST walls; cavitatingFoam LES
#     walls), so v2412's rules need their own check in these solvers. Meshes
#     coarsened 4x (blockMesh only). throttle3D compares U, p and rho: its
#     k sits at round-off at the quiet inlet (OpenFOAM's own spread there
#     is 1.8e-6, Vela 9e-7).
#   - kivaTest (XiEngineFoam, crank-angle time), angledDuctImplicit
#     (porousSimpleFoam, pressure-implicit porosity, coarsened 2x) and
#     twoPhasePachuka (MPPICInterFoam, made small): the same check, which
#     these three also fail with v1912's rules. kivaTest is compared within 1e-5: OpenFOAM v2412's own spread
#     (mesh scaled by 1 + 1e-12) is 1.8e-6 in T there, Vela 1.6e-6, while
#     v1912's rules are 7e-2 off in k.
# Each case is the v1912 tutorial (copied at run time from $FOAM_TUTORIALS,
# its mesh made with the v1912 utilities CI installs) with a v2412 banner,
# one time step (two or three for the CrankNicolson cases), every linear solver converged to 1e-14 (PCG DIC for
# symmetric matrices, PBiCGStab DILU otherwise). OpenFOAM v1912, which CI
# installs, has no v2412, so the fields are compared with what OpenFOAM
# v2412 computed for the same cases, stored gzipped in
# tests/solvers/data/v2412TutorialRules (internal fields, 17 digits). The
# fields must agree within 1e-9 of their largest reference value (the
# largest difference is 4e-11, PDRFoam's).
# Must-fail control: each case with a v1912 banner (v1912's rules) must
# differ from the v2412 reference.
#
# MAKE_REFERENCE=1 rewrites the stored reference; it needs OF2412_RUN, a
# command that runs an OpenFOAM v2412 application in a case directory:
# "$OF2412_RUN <case dir> <application>".
#
# Usage: tests/solvers/v2412_tutorial_rules_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_tutorial_rules_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_tutorial_rules_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412TutorialRules"
FIELDS="$HERE/compare_fields.py"
TOL=1e-9
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/backwardFacingStep2D" ]; then
        TUT=$d
        break
    fi
done
if [ -z "$TUT" ]; then
    echo "v2412_tutorial_rules_validation.sh: OpenFOAM v1912 tutorials not found (set FOAM_TUTORIALS)" >&2
    exit 1
fi
if [ "${MAKE_REFERENCE:-0}" = 1 ] && [ -z "${OF2412_RUN:-}" ]; then
    echo "v2412_tutorial_rules_validation.sh: MAKE_REFERENCE=1 needs OF2412_RUN" >&2
    exit 1
fi

# name | tutorial | application | mesh commands (OpenFOAM v1912) | fields [| time steps [| tolerance]]
cases=(
    "backwardFacingStep2D|incompressible/simpleFoam/backwardFacingStep2D|simpleFoam|blockMesh|U omega nut"
    "circuitBoardCooling|heatTransfer/buoyantSimpleFoam/circuitBoardCooling|buoyantSimpleFoam|blockMesh; rm -rf 0; cp -r 0.orig 0; createBaffles -overwrite|U epsilon nut p_rgh"
    "freePiston|combustion/coldEngineFoam/freePiston|coldEngineFoam|blockMesh|U epsilon nut"
    "flamePropagationWithObstacles|combustion/PDRFoam/flamePropagationWithObstacles|PDRFoam|rm -rf 0; cp -r 0.orig 0; blockMesh; changeDictionary; topoSet; PDRMesh -overwrite|U epsilon b"
    "verticalChannel|lagrangian/simpleReactingParcelFoam/verticalChannel|simpleReactingParcelFoam|small_vertical_channel|U T p H2O"
    "cavityCrankNicolson|incompressible/icoFoam/cavity/cavity|icoFoam|blockMesh; crank_nicolson|U p|2"
    "damBreakCrankNicolson|multiphase/interFoam/laminar/damBreak/damBreak|interFoam|blockMesh; cp 0/alpha.water.orig 0/alpha.water; setFields; crank_nicolson|U p_rgh alpha.water|3"
    "airFoil2DRoughWall|incompressible/simpleFoam/airFoil2D|simpleFoam|rough_walls|U p nut"
    "squareBumpCrankNicolson|incompressible/shallowWaterFoam/squareBump|shallowWaterFoam|blockMesh; setFields|h hU U|2"
    "mixerSRF|incompressible/SRFSimpleFoam/mixer|SRFSimpleFoam|coarse 4; blockMesh|Urel p k omega|2"
    "throttle3D|multiphase/cavitatingFoam/LES/throttle3D|cavitatingFoam|rm -rf 0; cp -r 0.orig 0; coarse 4; blockMesh|U p rho|2"
    "rectangularDuct|lagrangian/reactingHeterogenousParcelFoam/rectangularDuct|reactingHeterogenousParcelFoam|coarse 4; blockMesh|U T k omega|2"
    "kivaTest|combustion/XiEngineFoam/kivaTest|XiEngineFoam|kivaToFoam -file otape17|T k|2|1e-5"
    "angledDuctImplicit|incompressible/porousSimpleFoam/angledDuct/implicit|porousSimpleFoam|angled_duct|U p epsilon|2"
    "twoPhasePachuka|multiphase/MPPICInterFoam/twoPhasePachuka|MPPICInterFoam|small_pachuka|U alpha.water p_rgh|2"
)

# angledDuct: the shared 0/, constant/ and blockMeshDict.m4 of its Allrun,
# coarsened 2x.
angled_duct() {
    rm -rf 0 constant
    cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/common/0.orig" 0
    cp -r "$TUT/incompressible/porousSimpleFoam/angledDuct/common/constant" constant
    rm -f system/blockMeshDict.m4 system/blockMeshDict
    m4 "$TUT/incompressible/porousSimpleFoam/angledDuct/common/blockMeshDict.m4" > system/blockMeshDict
    coarse 2
    blockMesh
}

# twoPhasePachuka made small (fewer cells along the column and the
# perimeter), meshed as in its Allrun.
small_pachuka() {
    sed -i 's/^define(NPS1, 25)/define(NPS1, 10)/; s/^define(NPD, 8)/define(NPD, 4)/; s/^define(NPE, 8)/define(NPE, 4)/' system/pachuka.m4
    m4 system/pachuka.m4 > system/blockMeshDict
    blockMesh
    cp 0/alpha.water.orig 0/alpha.water
    topoSet
    createPatch -overwrite
    setFields
}

# Every blockMesh block's cell count c >= 2n becomes c/n (the same rule for
# every block, so matching block faces keep matching).
coarse() {
    perl -0pi -e 's/(hex\s*\([^)]*\)\s*(?:\w+\s*)?)\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)/$1 . "(" . join(" ", map { $_ >= 2*'"$1"' ? int($_\/'"$1"') : $_ } ($2,$3,$4)) . ")"/ge' system/blockMeshDict
}

# verticalChannel made small: every block's cell count over 5, potentialFoam
# as in its Allrun, laminar, the cloud switched off (the inletOutlet rule is a gas-side one).
small_vertical_channel() {
    rm -rf 0
    cp -r 0.orig 0
    perl -pi -e 's/^(\s*)\((\d+) (\d+) (\d+)\)\s*$/sprintf("%s(%d %d %d)\n",$1,($2>9?int($2\/5):2),($3>9?int($3\/5):2),($4>9?int($4\/5):2))/e' system/blockMeshDict
    blockMesh
    potentialFoam
    sed -i 's/^\( *simulationType *\).*/\1laminar;/' constant/turbulenceProperties
    sed -i '0,/^\( *active *\)yes;/s//\1no;/; s/^\( *dispersionModel *\).*/\1none;/' constant/reactingCloud1Properties
}

# CrankNicolson 0.9 (no tutorial of either release uses it with icoFoam or
# in damBreak).
crank_nicolson() {
    sed -i 's/^\( *default *\)Euler;/\1CrankNicolson 0.9;/' system/fvSchemes
}

# airFoil2D's walls with nutkRoughWallFunction (the tutorial has nutUSpaldingWallFunction).
rough_walls() {
    python3 - <<'PYEOF'
import re
s = open("0/nut").read()
s = re.sub(r"(walls\s*\{)[^}]*\}", r"\1 type nutkRoughWallFunction; Ks uniform 1e-4; Cs uniform 0.5; value uniform 0; }", s)
open("0/nut", "w").write(s)
PYEOF
}

# The case's controlDict: $3 steps (default one) written in ASCII with 17 digits, no
# function objects, the banner of release $2; fvSolution: converged solvers.
prepare() {
    python3 - "$1" "$2" "${3:-1}" <<'EOF'
import glob, re, sys
case, release, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
p = case + "/system/controlDict"
s = open(p).read()
def val(k, d):
    m = re.findall(r"^\s*" + k + r"\s+([^;]+);", s, re.M)
    return m[-1].strip() if m else d
start = float(val("startTime", "0"))
dt = float(val("deltaT", "1").split()[0])
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
for k, v in [("endTime", repr(start + steps * dt)), ("stopAt", "endTime"), ("writeControl", "timeStep"),
             ("writeInterval", "1"), ("adjustTimeStep", "no"), ("writeFormat", "ascii"),
             ("writePrecision", "17"), ("writeCompression", "off"), ("startFrom", "startTime")]:
    s = setk(s, k, v)
s = re.sub(r"\n\s*functions\s*\{.*\Z", "\nfunctions {}\n", s, flags=re.S)
s = re.sub(r"Version:\s*\S+", "Version:  " + release, s, count=1)
open(p, "w").write(s)
for p in glob.glob(case + "/system/fvSolution"):
    t = open(p).read()
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    t = re.sub(r"//[^\n]*", "", t)
    t = re.sub(r"(\brelTol\s+)[^;(]+;", r"\g<1>0;", t)
    def block(m):
        b = m.group(0)
        sm = re.search(r"\bsolver\s+(\w+)\s*;", b)
        if not sm or sm.group(1) == "diagonal":
            return b
        sym = sm.group(1) in ("GAMG", "PCG", "PPCG", "PPCR")
        b = re.sub(r"^\s*(smoother|preconditioner|nCellsInCoarsestLevel|agglomerator|mergeLevels|"
                   r"cacheAgglomeration|nSweeps|nPreSweeps|nPostSweeps|nFinestSweeps|maxIter|minIter|"
                   r"tolerance|directSolveCoarsest)\b[^;]*;\s*$", "", b, flags=re.M)
        new = "solver PCG; preconditioner DIC;" if sym else "solver PBiCGStab; preconditioner DILU;"
        return re.sub(r"\bsolver\s+\w+\s*;", new + " tolerance 1e-14; maxIter 3000;", b, count=1)
    t = re.sub(r"\{[^{}]*\}", block, t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-14;", t)
    open(p, "w").write(t)
EOF
}

# The internal field of an OpenFOAM field file (the reference keeps only it).
internal_only() {
    python3 - "$1" <<'EOF'
import re, sys
s = open(sys.argv[1]).read()
i = s.index("boundaryField")
sys.stdout.write(s[:i] + "boundaryField\n{\n}\n")
EOF
}

# The latest time directory (crank-angle times can be negative).
newest() { (cd "$1" && for d in *; do [ -d "$d" ] && [[ $d =~ ^-?[0-9.]+(e-?[0-9]+)?$ ]] && echo "$d" || true; done | sort -g | tail -1); }

fail=0
for spec in "${cases[@]}"; do
    IFS='|' read -r name tut app mesh fields steps tol <<<"$spec"
    # VELA_RULES_CASES: run (or MAKE_REFERENCE) only these cases.
    if [ -n "${VELA_RULES_CASES:-}" ] && [[ " $VELA_RULES_CASES " != *" $name "* ]]; then continue; fi
    base="$WORK/$name"
    rm -rf "$base" "$base.v2412" "$base.v1912"
    cp -r "$TUT/$tut" "$base"
    (cd "$base" && eval "$mesh") >"$base.mesh.log" 2>&1 || {
        echo "  $name: the mesh commands failed (log $base.mesh.log)"
        fail=1
        continue
    }
    for rel in v2412 v1912; do
        cp -r "$base" "$base.$rel"
        prepare "$base.$rel" "$rel" "${steps:-1}"
    done
    if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
        cp -r "$base.v2412" "$base.of"
        # shellcheck disable=SC2086
        $OF2412_RUN "$base.of" "$app" >"$base.of/log.$app" 2>&1
        t=$(newest "$base.of")
        mkdir -p "$REF/$name"
        for f in $fields; do internal_only "$base.of/$t/$f" | gzip -n -9 >"$REF/$name/$f.gz"; done
        echo "$t" >"$REF/$name/time"
        echo "  $name: reference written (time $t)"
    fi
    t=$(cat "$REF/$name/time")
    mkdir -p "$base.ref/$t"
    for f in $fields; do gunzip -c "$REF/$name/$f.gz" >"$base.ref/$t/$f"; done
    for rel in v2412 v1912; do
        (cd "$base.$rel" && VELA_SOLVER_SELECTION=exact "$BUILD/vela" -solver "$app" -case . >log.vela 2>&1) || {
            echo "  $name ($rel banner): vela failed (log $base.$rel/log.vela)"
            fail=1
            continue 2
        }
    done
    if ! grep -q "OpenFOAM v2412 forms" "$base.v2412/log.vela"; then
        echo "  $name: the log does not name the v2412 forms"
        fail=1
    fi
    echo "== $name ($app), v2412 banner: fields at $t against OpenFOAM v2412"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$base.v2412/$t" "$base.ref/$t" "${tol:-$TOL}" $fields || fail=1
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$base.v1912/$t" "$base.ref/$t" "${tol:-$TOL}" $fields >"$base.v1912.cmp" 2>&1; then
        echo "  $name, v1912 banner: matches the v2412 reference, but must differ (must-fail control)"
        fail=1
    else
        echo "  $name, v1912 banner: the fields differ from the v2412 reference, as they should"
    fi
done

if [ "$fail" != 0 ]; then
    echo "v2412 tutorial rules: FAILED"
    exit 1
fi
echo "v2412 tutorial rules: match OpenFOAM v2412"
