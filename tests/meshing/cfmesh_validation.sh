#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for the cfMesh-compatible tools (docs/meshing.md):
#   - surfaceToFMS writes the same FMS file as OpenFOAM v2412's (byte for
#     byte), and FMSToSurface the same STL, OBJ and VTK files (apart from the
#     date line). References in tests/meshing/data/cfmesh were written by
#     v2412: regions.stl has solids in two runs of one name, a solid without
#     a name, points within the merge tolerance and odd number formats;
#     channel.stl is the 2-D channel below.
#   - cartesian2DMesh, which builds its own mesh (not cfMesh's), on a 2-D
#     channel with a tilted square obstacle and boundary layers on the
#     walls: checkMesh passes, the mesh is one cell thick with every cell on
#     both empty patches, its area is the channel's (to 2e-3), at least 95%
#     of the wall faces get layers, and two runs give identical files.
#   - must-fail control: a surface that is not a 2-D extrusion is refused.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/meshing/cfmesh_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DATA=$HERE/data/cfmesh
BUILD=$(cd "${1:?usage: cfmesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v checkMesh >/dev/null || { echo "OpenFOAM is not sourced (checkMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA=$BUILD/vela
fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*"; fail=1; }

# FMS files and surfaces written from them.
for name in regions channel; do
    d=$WORK/fms_$name
    rm -rf "${d:?}" && mkdir -p "$d"
    if [ $name = regions ]; then cp "$DATA/regions.stl" "$d/"; out=out; else
        python3 "$HERE/cfmesh_cases.py" channel "$d/channel.stl" >/dev/null; out=channel.out; fi
    "$VELA" surfaceToFMS "$d/$name.stl" >"$d/log.surfaceToFMS" 2>&1 || bad "surfaceToFMS $name: exit status"
    if cmp -s "$d/$name.fms" "$DATA/$name.fms"; then ok "surfaceToFMS $name: identical to v2412"; else
        bad "surfaceToFMS $name: differs from v2412"; fi
    for x in stl obj vtk; do
        "$VELA" FMSToSurface "$DATA/$name.fms" "$d/$out.$x" >"$d/log.FMSToSurface.$x" 2>&1 ||
            bad "FMSToSurface $name .$x: exit status"
        if diff <(grep -v ' written ' "$d/$out.$x") <(grep -v ' written ' "$DATA/$name.out.$x") >/dev/null; then
            ok "FMSToSurface $name .$x: identical to v2412"
        else
            bad "FMSToSurface $name .$x: differs from v2412"
        fi
    done
done

# cartesian2DMesh.
make_case() {  # dir
    local dir=$1
    rm -rf "${dir:?}" && mkdir -p "$dir/system" "$dir/constant"
    AREA=$(python3 "$HERE/cfmesh_cases.py" channel "$dir/channel.stl")
    "$VELA" surfaceToFMS "$dir/channel.stl" >/dev/null
    sed -i 's/^inlet empty/inlet patch/; s/^outlet empty/outlet patch/; s/ empty$/ wall/' "$dir/channel.fms"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }' \
        'application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;' \
        'writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;' >"$dir/system/controlDict"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }' \
        'ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; }' \
        'divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; }' \
        'interpolationSchemes { default linear; } snGradSchemes { default corrected; }' >"$dir/system/fvSchemes"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' >"$dir/system/fvSolution"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }' \
        'maxCellSize 0.05;' 'surfaceFile channel.fms;' 'boundaryCellSize 0.02;' \
        'boundaryCellSizeRefinementThickness 0.05;' \
        'boundaryLayers { patchBoundaryLayers { "obstacle|.*Wall" { nLayers 3; thicknessRatio 1.3; } } }' \
        >"$dir/system/meshDict"
}
C=$WORK/channel2D
make_case "$C"
if (cd "$C" && "$VELA" cartesian2DMesh >log.cartesian2DMesh 2>&1); then
    (cd "$C" && checkMesh >log.checkMesh 2>&1) || true
    if grep -q '^Mesh OK' "$C/log.checkMesh"; then ok "cartesian2DMesh: checkMesh"; else
        bad "cartesian2DMesh: checkMesh"; grep -E '\*\*\*' "$C/log.checkMesh" || true; fi
    python3 - "$C/constant/polyMesh" "$AREA" <<'PY' && ok "cartesian2DMesh: one cell thick, area" || bad "cartesian2DMesh: one cell thick, area"
import re, sys
d, area = sys.argv[1], float(sys.argv[2])
def body(n):
    s = open(d + "/" + n).read()
    return s[s.index("}", s.index("FoamFile")) + 1:]
pts = [tuple(map(float, x.split())) for x in re.findall(r"\(([^()]+)\)", body("points"))]
faces = [list(map(int, x.split())) for x in re.findall(r"\d+\(([^()]*)\)", body("faces"))]
own = list(map(int, re.findall(r"-?\d+", body("owner").split("(", 1)[1])))
nCells = max(own) + 1
patches = {m.group(1): (int(m.group(2)), int(m.group(3))) for m in
           re.finditer(r"(\S+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", body("boundary"))}
ok = True
for p in ("bottomEmptyFaces", "topEmptyFaces"):
    n, s = patches[p]
    cells = sorted(own[s:s + n])
    if cells != list(range(nCells)):
        print(p, "does not hold one face of every cell"); ok = False
    a = 0.0
    for f in faces[s:s + n]:
        v = [pts[i] for i in f]
        a += 0.5 * sum(v[k][0] * v[(k + 1) % len(v)][1] - v[(k + 1) % len(v)][0] * v[k][1] for k in range(len(v)))
    if abs(abs(a) - area) > 2e-3 * area:
        print(p, "area", abs(a), "expected", area); ok = False
zs = sorted({round(p[2], 12) for p in pts})
if len(zs) != 2:
    print("points on", len(zs), "z planes"); ok = False
sys.exit(0 if ok else 1)
PY
    cov=$(sed -n 's/^Layers: .*(\([0-9.]*\)%).*/\1/p' "$C/log.cartesian2DMesh")
    if python3 -c "import sys; sys.exit(0 if float('${cov:-0}') >= 95 else 1)"; then ok "cartesian2DMesh: layers on $cov% of the walls"; else
        bad "cartesian2DMesh: layers on ${cov:-0}% of the walls (want 95%)"; fi
    cp -r "$C/constant/polyMesh" "$WORK/polyMesh.first"
    (cd "$C" && "$VELA" cartesian2DMesh >log.cartesian2DMesh.2 2>&1)
    if diff -r "$WORK/polyMesh.first" "$C/constant/polyMesh" >/dev/null; then ok "cartesian2DMesh: deterministic"; else
        bad "cartesian2DMesh: two runs differ"; fi
else
    bad "cartesian2DMesh: exit status"; tail -5 "$C/log.cartesian2DMesh"
fi

# Must-fail control: a surface that is not a 2-D extrusion.
M=$WORK/not2D
make_case "$M"
sed -i '0,/vertex \([0-9.e-]*\) \([0-9.e-]*\) 0.1$/s//vertex \1 \2 0.05/' "$M/channel.stl"
"$VELA" surfaceToFMS "$M/channel.stl" >/dev/null
sed -i 's/^inlet empty/inlet patch/; s/^outlet empty/outlet patch/; s/ empty$/ wall/' "$M/channel.fms"
set +e
(cd "$M" && "$VELA" cartesian2DMesh >log.cartesian2DMesh 2>&1)
st=$?
set -e
if [ $st -eq 2 ]; then ok "must-fail: a surface that is not 2-D is refused"; else
    bad "must-fail: a surface that is not 2-D gave exit status $st (want 2)"; fi

[ $fail -eq 0 ] && echo "cfMesh tools gate passed" || echo "cfMesh tools gate FAILED"
exit $fail
