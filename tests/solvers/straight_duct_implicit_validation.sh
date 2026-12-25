#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# porousSimpleFoam straightDuctImplicit against OpenFOAM v1912, the whole
# tutorial: its Allrun.pre meshes the duct with foamyHexMesh, then collapses
# the indirect patch faces and small faces with collapseEdges, and Allrun
# runs porousSimpleFoam (kEpsilon, implicit DarcyForchheimer porosity in the
# porosity cellZone).
#
# The Debian OpenFOAM v1912 build has no foamyHexMesh (it needs CGAL), so
# VelaCFD's foamyHexMesh makes the mesh for both codes (it is gated against
# v1912's own algorithm by utilities-4). From there each code runs its own
# collapseEdges (both steps) and its own porousSimpleFoam, 20 iterations
# with tight solvers. Compared: the collapsed meshes (points, face counts,
# zones) exactly, the fields below 1e-8 times their largest value.
#
# Must-fail control: the porosity's d changed by 0.1% in VelaCFD's copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/straight_duct_implicit_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: straight_duct_implicit_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v porousSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (porousSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/porousSimpleFoam/straightDuctImplicit" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v porousSimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
ITERS=20

m="$WORK/mesh"
rm -rf "${m:?}"
cp -r "$TUT/incompressible/porousSimpleFoam/straightDuctImplicit" "$m"
chmod -R u+w "$m"
rm -f "$m/Allrun" "$m/Allrun.pre" "$m/Allclean"
(cd "$m" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1) || { echo "surfaceFeatureExtract failed"; exit 1; }
echo "== foamyHexMesh (VelaCFD)"
(cd "$m" && "$BUILD/vela" foamyHexMesh > log.foamyHexMesh 2>&1) || { tail -20 "$m/log.foamyHexMesh"; echo "foamyHexMesh failed"; exit 1; }
tail -3 "$m/log.foamyHexMesh" | head -1

# collapse <dir> <command...>: Allrun.pre's two collapseEdges steps, then
# the latest time's mesh moved to constant/ and the time removed.
collapse() {
    local d=$1
    shift
    (cd "$d" && "$@" collapseEdges -collapseFaceSet indirectPatchFaces -latestTime -overwrite > log.collapseEdges.indirectPatchFaces 2>&1 &&
        "$@" collapseEdges -collapseFaces -latestTime -overwrite > log.collapseEdges.collapseFaces 2>&1) ||
        { echo "collapseEdges failed in $d"; exit 1; }
    local t
    t=$(cd "$d" && ls -d [1-9]* | sort -g | tail -1)
    rm -rf "${d:?}/constant/polyMesh"
    mv "$d/$t/polyMesh" "$d/constant/"
    rm -rf "${d:?}/$t"
}

o="$WORK/duct"
v="$WORK/duct_vela"
rm -rf "${o:?}" "${v:?}"
cp -r "$m" "$o"
cp -r "$m" "$v"
collapse "$o"
collapse "$v" "$BUILD/vela"

echo "== collapsed meshes"
python3 - "$o/constant/polyMesh" "$v/constant/polyMesh" <<'PY'
import re, sys
a, b = sys.argv[1], sys.argv[2]
def body(p):
    s = open(p).read()
    s = re.sub(r"/\*.*?\*/|//[^\n]*", "", s, flags=re.S)
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    return s.split()
ok = True
for f in ("points", "faces", "owner", "neighbour", "cellZones", "faceZones"):
    x, y = body(f"{a}/{f}"), body(f"{b}/{f}")
    same = x == y
    if not same and f == "points":
        nx = [float(t) for t in re.findall(r"[-+0-9.eE]+", " ".join(x))]
        ny = [float(t) for t in re.findall(r"[-+0-9.eE]+", " ".join(y))]
        same = len(nx) == len(ny) and max(abs(p - q) for p, q in zip(nx, ny)) <= 1e-12
    print(f"  {f}: " + ("identical" if same else "DIFFERENT"))
    ok &= same
sys.exit(0 if ok else 1)
PY

for d in "$o" "$v"; do
    python3 - "$d/system/fvSolution" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i, j = s.index("solvers"), s.index("SIMPLE")
s = (s[:i] + "solvers\n{\n"
     "    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 20000; }\n"
     '    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }\n'
     "}\n\n" + s[j:])
open(p, "w").write(s)
PY
    for e in "endTime $ITERS" "writeControl timeStep" "writeInterval $ITERS" "writePrecision 17" \
        "writeFormat ascii" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$d/system/controlDict"
    done
done

c="${v}_control"
rm -rf "${c:?}"
cp -r "$v" "$c"
fd -entry porosity1/d -set "(5.005e7 -1000 -1000)" "$c/constant/porosityProperties"

(cd "$o" && porousSimpleFoam > log.porousSimpleFoam 2>&1) || { echo "porousSimpleFoam failed"; exit 1; }
(cd "$v" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -20 "$v/log.vela"; echo "vela failed"; exit 1; }
fail=0
echo "== porousSimpleFoam: $ITERS iterations"
python3 "$COMPARE" "$v/$ITERS" "$o/$ITERS" 1e-8 U p k epsilon nut phi || fail=1

echo "== control: porosity d changed by 0.1% (must fail)"
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed: $c"; exit 1; }
if python3 "$COMPARE" "$c/$ITERS" "$o/$ITERS" 1e-8 U p > /dev/null; then
    echo "control passed: the comparison cannot tell the porosity apart"
    fail=1
else
    echo "  control fails as it should"
fi

[ $fail = 0 ] && echo "straightDuctImplicit: matches OpenFOAM" || { echo "straightDuctImplicit: FAILED"; exit 1; }
