#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate for `vela polyHexcoreMesh` (docs/meshing.md). There is no
# OpenFOAM mesher to match, so each mesh is checked on its own:
#   - OpenFOAM's checkMesh passes ("Mesh OK."): topology, closed cells, no
#     inverted face pyramids, no highly skewed faces;
#   - the fluid volume is the box minus the surface's enclosed volume (to
#     5e-3 for the staircase of cubes, 1e-3 for cut cells, whose snapped points sit
#     on the surface between its facets), every cell closed;
#   - the same input gives the same mesh (two runs, identical files).
# Cases: an icosphere in a box with a refinement box, staircase (cutCells
# off) and cut cells, 2 and 3 levels, both with 3 prism layers too (at
# least 80% of the staircase's wall faces and 95% of the cut cells' must get
# them; 55% with layerMethod cells); a must-fail control keeps the
# inside of the sphere (locationInMesh in it), whose volume must not pass.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/meshing/poly_hexcore_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: poly_hexcore_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v checkMesh >/dev/null || { echo "OpenFOAM is not sourced (checkMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
fail=0

make_case() {  # dir subdivisions level cutCells location
    local dir=$1
    rm -rf "${dir:?}" && mkdir -p "$dir/system"
    SPHERE_VOLUME=$(python3 "$HERE/poly_hexcore_cases.py" sphere "$dir" "$2")
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }' \
        'application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;' \
        'writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;' >"$dir/system/controlDict"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }' \
        'ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; }' \
        'divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; }' \
        'interpolationSchemes { default linear; } snGradSchemes { default corrected; }' >"$dir/system/fvSchemes"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' >"$dir/system/fvSolution"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { sphere.obj { type triSurfaceMesh; name sphere; }' \
        '           wake { type searchableBox; min (0 -0.7 -0.7); max (3 0.7 0.7); } }' \
        'domain { min (-2 -2 -2); max (6 2 2); cellSize 0.5; }' \
        "locationInMesh $5;" \
        "refinement { surfaces { sphere { level ($3 $3); } } regions { wake { mode inside; level 2; } }" \
        '             resolveFeatureAngle 30; nCellsBetweenLevels 2; }' \
        "cutCells $4;" >"$dir/system/polyHexcoreMeshDict"
}

check() {  # name dir tolerance expect(pass|fail) inside(0|1)
    local name=$1 dir=$2 tol=$3 expect=$4 inside=$5 ok=1 why=""
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL $name: vela failed"; tail -3 "$dir/log.mesh"; fail=1; return; }
    cp -r "$dir/constant/polyMesh" "$dir/first"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh2 2>&1)
    diff -r "$dir/first" "$dir/constant/polyMesh" >/dev/null || { ok=0; why="$why; second run differs"; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "Mesh OK\.\|Failed [0-9]* mesh checks" "$dir/log.checkMesh" || { ok=0; why="$why; checkMesh did not run"; }
    for bad in "Boundary definition" "Cell to face" "Point usage" "Upper triangular" "Face vertices" "openness" \
        "face pyramids" "Number of regions"; do
        if grep -q "\*\*\*.*$bad\|$bad.*\*\*\*" "$dir/log.checkMesh"; then ok=0; why="$why; checkMesh: $bad"; fi
    done
    if grep -q "^ \*\*\*Error in face pyramids" "$dir/log.checkMesh"; then ok=0; why="$why; inverted face pyramids"; fi
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || { ok=0; why="$why; checkMesh: $(grep -c '\*\*\*' "$dir/log.checkMesh") failed checks"; }
    read -r vol area open < <(python3 "$HERE/poly_hexcore_cases.py" volume "$dir")
    local res
    res=$(python3 -c "
v=$vol; s=$SPHERE_VOLUME; want = s if $inside else 128 - s
e=abs(v-want)/want
print('ok' if e <= $tol and $open < 1e-9 else 'volume %.17g, wanted %.17g (rel %.3g), openness %s' % (v, want, e, '$open'))")
    [ "$res" = ok ] || { ok=0; why="$why; $res"; }
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name ($(sed -n 's/^Mesh: //p' "$dir/log.mesh"))"; else echo "FAIL $name:$why"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

make_case "$WORK/stair" 3 3 false "(-1.9 -1.9 -1.9)"
check staircase "$WORK/stair" 5e-3 pass 0
make_case "$WORK/cut3" 3 3 true "(-1.9 -1.9 -1.9)"
check cutCells_level3 "$WORK/cut3" 1e-3 pass 0
make_case "$WORK/cut4" 4 4 true "(-1.9 -1.9 -1.9)"
check cutCells_level4 "$WORK/cut4" 1e-3 pass 0
# Prism layers: checkMesh and volume as above, and most of the wall covered.
add_layers() {  # dir [extra layerControls]
    printf '%s\n' 'addLayers true;' 'layers { sphere { nSurfaceLayers 3; } }' \
        "layerControls { expansionRatio 1.2; finalLayerThickness 0.3; ${2:-} }" >>"$1/system/polyHexcoreMeshDict"
}
coverage() {  # name dir min-percent
    local pct
    pct=$(sed -n 's/^Layers: [0-9]* on [0-9]* of [0-9]* wall faces (\([0-9.]*\)%).*/\1/p' "$2/log.mesh")
    if [ -z "$pct" ] || ! python3 -c "import sys; sys.exit(0 if $pct >= $3 else 1)"; then
        echo "FAIL $1: layers on ${pct:-no} % of the wall, wanted at least $3"; fail=1
    else
        echo "ok   $1 ($pct % of the wall faces have layers)"
    fi
}
make_case "$WORK/stairL" 3 3 false "(-1.9 -1.9 -1.9)"
add_layers "$WORK/stairL"
check staircase_layers "$WORK/stairL" 5e-3 pass 0
coverage staircase_layers_coverage "$WORK/stairL" 80
make_case "$WORK/cut3L" 3 3 true "(-1.9 -1.9 -1.9)"
add_layers "$WORK/cut3L"
check cutCells_layers "$WORK/cut3L" 1e-3 pass 0
# Layers grown from the surface (the default with cut cells) cover the
# whole sphere.
coverage cutCells_layers_coverage "$WORK/cut3L" 95
make_case "$WORK/cut3C" 3 3 true "(-1.9 -1.9 -1.9)"
add_layers "$WORK/cut3C" "layerMethod cells;"
check cutCells_cellLayers "$WORK/cut3C" 1e-3 pass 0
# Layers grown out of the cut cells, with stepped ends (no wedge cells),
# leave about 61% of the sphere layered.
coverage cutCells_cellLayers_coverage "$WORK/cut3C" 55
make_case "$WORK/inside" 3 3 true "(0.01 0.02 0.03)"
check control_inside "$WORK/inside" 1e-3 fail 0

if [ $fail = 0 ]; then echo "== all polyHexcoreMesh checks passed"; else echo "== polyHexcoreMesh checks FAILED"; fi
exit $fail
