#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for vela delaunayMesh (docs/delaunay-mesh.md): the space
# between a box (12 triangles, refined to the cell size) and a sphere
# inside it (data/delaunay_mesh/shapes.py), cell size 0.25:
#   - checkMesh passes, every cell is a tetrahedron, both patches are
#     closed and the mesh volume is the box's minus the sphere's to 1e-9;
#   - no tetrahedron has a dihedral angle below 3 degrees;
#   - two runs write identical meshes;
#   - with a refinement sphere (cell size 0.0625 within 0.6 of the
#     centre) checkMesh passes, the volume is exact and there are more
#     than 4 times the cells;
#   - with 4 prism layers on the sphere (cell size 0.1 within 0.6 of it):
#     checkMesh passes, the volume is exact, there are 4 prisms per sphere
#     wall face and the wall patch is closed;
#   - with layers on the sphere's top half only (they end where it meets
#     the bottom half): checkMesh passes, the volume is exact and the
#     patches are singly connected;
#   - must-fail controls: a sphere with a missing triangle (not closed) is
#     refused (exit 1), and an unknown dictionary entry, refinement
#     region type or layer entry too (exit 2).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/meshing/delaunay_mesh_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
DATA=$HERE/data/delaunay_mesh
BUILD=$(cd "${1:?usage: delaunay_mesh_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v checkMesh >/dev/null || { echo "OpenFOAM is not sourced (checkMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA=$BUILD/vela
fail=0
ok() { echo "ok   $*"; }
bad() { echo "FAIL $*"; fail=1; }

setup() {  # <dir> <extra dict lines> [open]
    rm -rf "${1:?}" && mkdir -p "$1/system" "$1/constant/triSurface"
    vol=$(python3 "$DATA/shapes.py" "$1/constant/triSurface" $3)
    cat > "$1/system/controlDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
DICT
    cat > "$1/system/fvSchemes" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }
DICT
    cat > "$1/system/fvSolution" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
DICT
    cat > "$1/system/delaunayMeshDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object delaunayMeshDict; }
geometry (box.stl sphere.stl);
cellSize 0.25;
$2
DICT
}

d=$WORK/mesh
setup "$d" ""
if "$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1; then ok "delaunayMesh ran"; else bad "delaunayMesh failed"; cat "$d/log"; fi
checkMesh -case "$d" > "$d/log.checkMesh" 2>&1 || true
grep -q "Mesh OK" "$d/log.checkMesh" && ok "checkMesh: Mesh OK" || { bad "checkMesh"; grep -E "\*\*\*" "$d/log.checkMesh"; }
ncells=$(sed -n 's/^ *cells: *\([0-9]*\)/\1/p' "$d/log.checkMesh" | head -1)
ntets=$(sed -n 's/^ *tetrahedra: *\([0-9]*\)/\1/p' "$d/log.checkMesh" | head -1)
[ -n "$ncells" ] && [ "$ncells" = "$ntets" ] && ok "all $ncells cells are tetrahedra" || bad "cells $ncells, tetrahedra $ntets"
[ "$(grep -c "ok (closed singly connected)" "$d/log.checkMesh")" = 2 ] && ok "both patches closed" || bad "patches not closed"
mvol=$(sed -n 's/.*Total volume = \([^ ]*\)\..*/\1/p' "$d/log.checkMesh")
awk -v a="$mvol" -v b="$vol" 'BEGIN { r = (a - b) / b; if (r < 0) r = -r; exit !(r < 1e-9) }' \
    && ok "volume $mvol (expected $vol)" || bad "volume $mvol, expected $vol"
dmin=$(sed -n 's/.*minimum dihedral angle \([^ ]*\) degrees.*/\1/p' "$d/log")
awk -v x="$dmin" 'BEGIN { exit !(x > 3) }' && ok "minimum dihedral angle $dmin degrees" || bad "minimum dihedral angle $dmin"
cp -r "$d/constant/polyMesh" "$WORK/first"
"$VELA" delaunayMesh -case "$d" > /dev/null 2>&1
same=1
for f in points faces owner neighbour boundary; do cmp -s "$WORK/first/$f" "$d/constant/polyMesh/$f" || same=0; done
[ $same = 1 ] && ok "deterministic" || bad "two runs differ"

# Refinement region.
d=$WORK/refined
setup "$d" "refinementRegions { near { type sphere; centre (0 0 0); radius 0.6; cellSize 0.0625; } }"
if "$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1; then ok "delaunayMesh with a refinement region ran"; else bad "delaunayMesh with a refinement region failed"; cat "$d/log"; fi
checkMesh -case "$d" > "$d/log.checkMesh" 2>&1 || true
grep -q "Mesh OK" "$d/log.checkMesh" && ok "refined: Mesh OK" || { bad "refined: checkMesh"; grep -E "\*\*\*" "$d/log.checkMesh"; }
rcells=$(sed -n 's/^ *cells: *\([0-9]*\)/\1/p' "$d/log.checkMesh" | head -1)
rvol=$(sed -n 's/.*Total volume = \([^ ]*\)\..*/\1/p' "$d/log.checkMesh")
awk -v a="$rvol" -v b="$vol" 'BEGIN { r = (a - b) / b; if (r < 0) r = -r; exit !(r < 1e-9) }' \
    && ok "refined: volume $rvol" || bad "refined: volume $rvol, expected $vol"
[ -n "$rcells" ] && [ "$rcells" -gt $((4 * ncells)) ] && ok "refined: $rcells cells (unrefined $ncells)" || bad "refined: $rcells cells (unrefined $ncells)"

# Prism layers on the sphere.
d=$WORK/layers
setup "$d" "refinementRegions { near { type sphere; centre (0 0 0); radius 0.6; cellSize 0.1; } }
layers { sphere_wall { nLayers 4; firstLayerThickness 0.004; expansionRatio 1.3; } }"
if "$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1; then ok "delaunayMesh with layers ran"; else bad "delaunayMesh with layers failed"; cat "$d/log"; fi
checkMesh -case "$d" > "$d/log.checkMesh" 2>&1 || true
grep -q "Mesh OK" "$d/log.checkMesh" && ok "layers: Mesh OK" || { bad "layers: checkMesh"; grep -E "\*\*\*" "$d/log.checkMesh"; }
lvol=$(sed -n 's/.*Total volume = \([^ ]*\)\..*/\1/p' "$d/log.checkMesh")
awk -v a="$lvol" -v b="$vol" 'BEGIN { r = (a - b) / b; if (r < 0) r = -r; exit !(r < 1e-9) }' \
    && ok "layers: volume $lvol" || bad "layers: volume $lvol, expected $vol"
nprism=$(sed -n 's/^ *prisms: *\([0-9]*\)/\1/p' "$d/log.checkMesh" | head -1)
nwall=$(awk '/sphere_wall/ { f = 1 } f && /nFaces/ { gsub(";", ""); print $2; exit }' "$d/constant/polyMesh/boundary")
[ -n "$nprism" ] && [ -n "$nwall" ] && [ "$nprism" = $((4 * nwall)) ] && ok "layers: $nprism prisms on $nwall wall faces" \
    || bad "layers: $nprism prisms on $nwall wall faces"
[ "$(grep -c "ok (closed singly connected)" "$d/log.checkMesh")" = 2 ] && ok "layers: patches closed" || bad "layers: patches not closed"

# Layers that end: on the sphere's top half only, the columns collapse
# where it meets the bottom half.
d=$WORK/layerEnd
setup "$d" "refinementRegions { near { type sphere; centre (0 0 0); radius 0.6; cellSize 0.1; } }
layers { sphere_top { nLayers 3; firstLayerThickness 0.004; expansionRatio 1.3; } }" halves
if "$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1; then ok "layers ending at a patch edge ran"; else bad "layers ending at a patch edge failed"; cat "$d/log"; fi
checkMesh -case "$d" > "$d/log.checkMesh" 2>&1 || true
grep -q "Mesh OK" "$d/log.checkMesh" && ok "layer end: Mesh OK" || { bad "layer end: checkMesh"; grep -E "\*\*\*" "$d/log.checkMesh"; }
evol=$(sed -n 's/.*Total volume = \([^ ]*\)\..*/\1/p' "$d/log.checkMesh")
awk -v a="$evol" -v b="$vol" 'BEGIN { r = (a - b) / b; if (r < 0) r = -r; exit !(r < 1e-9) }' \
    && ok "layer end: volume $evol" || bad "layer end: volume $evol, expected $vol"
nend=$(sed -n 's/.*layers end at \([0-9]*\) points.*/\1/p' "$d/log")
[ -n "$nend" ] && [ "$nend" -gt 0 ] && ok "layer end: layers end at $nend points" || bad "layer end: no points where layers end"
[ "$(grep -cE "ok \((non-)?closed singly connected\)" "$d/log.checkMesh")" = 3 ] && ok "layer end: patches singly connected" || bad "layer end: patch topology"

# Must-fail: an open surface, and an unknown entry.
d=$WORK/open
setup "$d" "" open
set +e
"$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1
rc=$?
set -e
[ $rc = 1 ] && grep -q "not closed" "$d/log" && ok "open surface refused" || bad "open surface not refused (rc $rc)"
d=$WORK/refuse
setup "$d" "maxCellSize 2;"
set +e
"$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1
rc=$?
set -e
[ $rc = 2 ] && ok "unknown entry refused" || bad "unknown entry not refused (rc $rc)"
setup "$d" "refinementRegions { a { type cylinder; cellSize 0.1; } }"
set +e
"$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1
rc=$?
set -e
[ $rc = 2 ] && ok "unknown region type refused" || bad "unknown region type not refused (rc $rc)"
setup "$d" "layers { sphere_wall { nLayers 2; firstLayerThickness 0.01; featureAngle 60; } }"
set +e
"$VELA" delaunayMesh -case "$d" > "$d/log" 2>&1
rc=$?
set -e
[ $rc = 2 ] && ok "unknown layer entry refused" || bad "unknown layer entry not refused (rc $rc)"

if [ $fail = 0 ]; then echo "== delaunayMesh gate passed"; else echo "== delaunayMesh gate FAILED"; exit 1; fi
