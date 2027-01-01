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
# Thin sheets (a surface and its reversed copy) are meshed with walls on
# both sides (see the case below).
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
# The same sphere read from a legacy VTK file (as snappyHexMesh reads one),
# its upper half in a second region (CELL_DATA field "region"): the same
# volume, and both regions become patches.
make_case "$WORK/vtk3" 3 3 true "(-1.9 -1.9 -1.9)"
python3 - "$WORK/vtk3/constant/triSurface" <<'EOF2'
import os, sys
d = sys.argv[1]
L = open(os.path.join(d, 'sphere.obj')).read().split('\n')
V = [l.split()[1:] for l in L if l.startswith('v ')]
F = [[int(x) - 1 for x in l.split()[1:]] for l in L if l.startswith('f ')]
up = [1 if sum(float(V[i][2]) for i in f) > 0 else 0 for f in F]
with open(os.path.join(d, 'sphere.vtk'), 'w') as o:
    o.write('# vtk DataFile Version 2.0\nsphere\nASCII\nDATASET POLYDATA\nPOINTS %d double\n' % len(V))
    o.write('\n'.join(' '.join(v) for v in V) + '\n')
    o.write('POLYGONS %d %d\n' % (len(F), 4 * len(F)))
    o.write('\n'.join('3 %d %d %d' % tuple(f) for f in F) + '\n')
    o.write('CELL_DATA %d\nFIELD attributes 1\nregion 1 %d float\n' % (len(F), len(F)))
    o.write('\n'.join(str(u) for u in up) + '\n')
os.remove(os.path.join(d, 'sphere.obj'))
EOF2
sed -i 's/sphere\.obj/sphere.vtk/' "$WORK/vtk3/system/polyHexcoreMeshDict"
check cutCells_vtkSurface "$WORK/vtk3" 1e-3 pass 0
n=$(grep -cE '^\s*sphere[A-Za-z0-9_]*\s*$' "$WORK/vtk3/constant/polyMesh/boundary" || true)
if [ "$n" -ge 2 ]; then echo "ok   vtkRegions ($n sphere patches)"; else echo "FAIL vtkRegions: $n sphere patches"; fail=1; fi
make_case "$WORK/cut4" 4 4 true "(-1.9 -1.9 -1.9)"
check cutCells_level4 "$WORK/cut4" 1e-3 pass 0
# A closed body with a hole (sphere_gapClosure; 20 triangles missing): it is
# closed, so the body stays solid (it vanished before: the inside/outside
# parity leaked through the hole).
make_case "$WORK/hole3" 3 3 true "(-1.9 -1.9 -1.9)"
python3 - "$WORK/hole3/constant/triSurface/sphere.obj" <<'EOF'
import math, sys
L = open(sys.argv[1]).read().split('\n')
V = [list(map(float, l.split()[1:])) for l in L if l.startswith('v ')]
def centre(l):
    i = [int(x) - 1 for x in l.split()[1:]]
    return [sum(V[j][k] for j in i) / 3 for k in range(3)]
# The 20 triangles nearest the first point (edges 0.069): a hole two edges across.
open(sys.argv[1], 'w').write('\n'.join(l for l in L if not (l.startswith('f ') and math.dist(centre(l), V[0]) < 0.124)))
EOF
check cutCells_holedBody "$WORK/hole3" 1e-3 pass 0
grep -q "^Gaps closed: 1 holes" "$WORK/hole3/log.mesh" || { echo "FAIL cutCells_holedBody: hole not reported closed"; fail=1; }
# CAD-export defects: every tenth triangle split a hair (1e-9 of an edge)
# from a corner, so its neighbour across that edge does not share the new
# corner (a T-junction). Repaired on reading (corners merged, slivers
# dropped); the body vanished before (its parts had free edges everywhere).
make_case "$WORK/tjun3" 3 3 true "(-1.9 -1.9 -1.9)"
python3 - "$WORK/tjun3/constant/triSurface/sphere.obj" <<'EOF'
import sys
L = open(sys.argv[1]).read().split('\n')
V = [l for l in L if l.startswith('v ')]
F = [l for l in L if l.startswith('f ')]
P = [list(map(float, l.split()[1:])) for l in V]
out = []
for k, l in enumerate(F):
    a, b, c = l.split()[1:]
    if k % 10:
        out.append(l)
        continue
    pa, pb = P[int(a) - 1], P[int(b) - 1]
    P.append([pa[i] + 1e-9 * (pb[i] - pa[i]) for i in range(3)])
    m = str(len(P))
    out += ['f %s %s %s' % (a, m, c), 'f %s %s %s' % (m, b, c)]
open(sys.argv[1], 'w').write('\n'.join(['v %.17g %.17g %.17g' % tuple(p) for p in P] + out) + '\n')
EOF
check cutCells_cadDefects "$WORK/tjun3" 1e-3 pass 0
grep -q "repaired: .* collapsed triangles dropped" "$WORK/tjun3/log.mesh" || { echo "FAIL cutCells_cadDefects: no repair reported"; fail=1; }
# Box-shaped (non-cubic) background cells, as turbineSiting's blockMesh:
# meshed as cubes in stretched coordinates, same checks.
make_case "$WORK/box3" 3 3 true "(-1.9 -1.9 -1.9)"
sed -i 's/cellSize 0.5;/cellSize (0.5 0.4 0.5);/' "$WORK/box3/system/polyHexcoreMeshDict"
check cutCells_boxCells "$WORK/box3" 1e-3 pass 0
# No domain box (a mesh inside the surface, as for foamyHexMesh's cases):
# the surface's bounding box grown by 1.5 cells.
make_case "$WORK/inside3" 3 3 true "(0.01 0.02 0.03)"
sed -i 's/domain { min (-2 -2 -2); max (6 2 2); cellSize 0.5; }/domain { cellSize 0.5; }/' "$WORK/inside3/system/polyHexcoreMeshDict"
check cutCells_noDomainBox "$WORK/inside3" 1e-2 pass 1  # 0.9% off at r/h 8 (absolute error as level3 above)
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
# Layers round convex edges: a cube in place of the sphere. With the
# default featureAngle (60) the layers stop at its twelve 90-degree edges
# and taper off next to them; with convexFeatureAngle 100 they fan round
# the edges and cover the whole cube. The default case is the control: it
# must stay below that.
SPHERE_VOLUME_SAVED=$SPHERE_VOLUME
for variant in default convex; do
    make_case "$WORK/cube_$variant" 3 3 true "(-1.9 -1.9 -1.9)"
    SPHERE_VOLUME=$(python3 "$HERE/poly_hexcore_cases.py" box "$WORK/cube_$variant" 8)
done
add_layers "$WORK/cube_default"
add_layers "$WORK/cube_convex" "convexFeatureAngle 100;"
check cutCells_cubeLayers "$WORK/cube_convex" 1e-3 pass 0
coverage cutCells_cubeLayers_coverage "$WORK/cube_convex" 95
check cutCells_cubeLayers_default "$WORK/cube_default" 1e-3 pass 0
pct=$(sed -n 's/^Layers: [0-9]* on [0-9]* of [0-9]* wall faces (\([0-9.]*\)%).*/\1/p' "$WORK/cube_default/log.mesh")
if python3 -c "import sys; sys.exit(0 if ${pct:-100} < 90 else 1)"; then
    echo "ok   control_cubeLayers_featureAngle (default stops at the edges: $pct % of the wall faces)"
else
    echo "FAIL control_cubeLayers_featureAngle: default layers cover ${pct:-?} % of the cube"; fail=1
fi
SPHERE_VOLUME=$SPHERE_VOLUME_SAVED
# Zone surfaces: the sphere as faceZone and cellZone (as snappyHexMesh's
# refinementSurfaces keys), meshed with fluid on both sides. checkMesh and
# the volume (now the whole box) as above; the cell zone holds the sphere's
# volume (within the cut's error, as the wall sphere's) and is closed off
# by the face zone exactly, whose orientation points out of it. With
# cellZoneInside outside the zone is the rest of the box. Must fail: a
# zone surface with a hole is refused.
zone_case() {  # dir side
    make_case "$1" 3 3 true "(-1.9 -1.9 -1.9)"
    sed -i "s/sphere { level (3 3); }/sphere { level (3 3); faceZone rotor; cellZone rotor; cellZoneInside $2; }/" \
        "$1/system/polyHexcoreMeshDict"
}
zone_check() {  # name dir want-volume [sides: 2 for baffles, both in the face zone]
    local res
    read -r zvol zenc zarea < <(python3 "$HERE/poly_hexcore_cases.py" zone "$2")
    res=$(python3 -c "
v, e, w = $zvol, $zenc, $3
ok = abs(v - w) <= 1e-2 * w and abs(e - ${4:-1} * abs(v)) <= 1e-9 * abs(v) if w < 1 else abs(v - w) <= 1e-4 * w
print('ok' if ok else 'zone volume %.17g (wanted %.17g), enclosed by the face zone %.17g' % (v, w, e))")
    if [ "$res" = ok ]; then echo "ok   $1 (cell zone volume $zvol, face zone area $zarea)"; else echo "FAIL $1: $res"; fail=1; fi
}
SPHERE_VOLUME_SAVED=$SPHERE_VOLUME
zone_case "$WORK/zoneIn" inside
ZONE_SPHERE=$SPHERE_VOLUME
SPHERE_VOLUME=0
check zoneSurface "$WORK/zoneIn" 1e-9 pass 0
zone_check zoneSurface_zones "$WORK/zoneIn" "$ZONE_SPHERE"
zone_case "$WORK/zoneOut" outside
SPHERE_VOLUME=0
check zoneSurface_outside "$WORK/zoneOut" 1e-9 pass 0
zone_check zoneSurface_outside_zones "$WORK/zoneOut" "$(python3 -c "print(128 - $ZONE_SPHERE)")"
# Must-fail control: an open zone surface (the sphere's upper half
# removed) that nothing closes off has no inside, and is refused.
zone_case "$WORK/zoneOpen" inside
python3 - "$WORK/zoneOpen/constant/triSurface/sphere.obj" <<'PY'
import sys
lines = open(sys.argv[1]).read().split("\n")
pts = [list(map(float, l.split()[1:4])) for l in lines if l.startswith("v ")]
keep = []
for l in lines:
    if l.startswith("f "):
        ids = [int(x.split("/")[0]) - 1 for x in l.split()[1:]]
        if sum(pts[i][2] for i in ids) / len(ids) > 0:
            continue
    keep.append(l)
open(sys.argv[1], "w").write("\n".join(keep))
PY
if (cd "$WORK/zoneOpen" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1); then
    echo "FAIL control_zoneOpen: an open zone surface was meshed"; fail=1
else
    echo "ok   control_zoneOpen (refused: $(grep -A1 FATAL "$WORK/zoneOpen/log.mesh" | tail -1))"
fi
# cellZoneInside insidePoint: the side holding the point (inside here,
# outside for a point out of the sphere), as with inside / outside.
zone_case "$WORK/zonePoint" "insidePoint; insidePoint (0.01 0.02 0.03)"
SPHERE_VOLUME=0
check zoneSurface_insidePoint "$WORK/zonePoint" 1e-9 pass 0
zone_check zoneSurface_insidePoint_zones "$WORK/zonePoint" "$ZONE_SPHERE"
zone_case "$WORK/zonePointOut" "insidePoint; insidePoint (1.5 1.5 1.5)"
SPHERE_VOLUME=0
check zoneSurface_insidePointOut "$WORK/zonePointOut" 1e-9 pass 0
zone_check zoneSurface_insidePointOut_zones "$WORK/zonePointOut" "$(python3 -c "print(128 - $ZONE_SPHERE)")"
# faceType baffle / boundary: the two sides stay walls, sphere (on the
# zone's cells) and sphere_slave, both closed and in the face zone (so it
# encloses the zone twice); boundary also gives the sides their own points.
baffle_check() {  # name dir split(0|1)
    local res
    res=$(python3 - "$2" "$3" <<'PY'
import re, sys
d = sys.argv[1] + '/constant/polyMesh'
def body(p):
    t = re.sub(r'/\*.*?\*/', '', open(p).read(), flags=re.S)
    t = re.sub(r'FoamFile\s*\{[^}]*\}', '', t, count=1)
    return re.sub(r'//[^\n]*', '', t)
faces = [list(map(int, x.split())) for x in re.findall(r'\d+\s*\(([\d\s]+)\)', body(d + '/faces'))]
own = list(map(int, re.findall(r'-?\d+', body(d + '/owner'))))[1:]
bnd = {n: (int(s), int(c)) for n, c, s in re.findall(r'\n\s*(\S+)\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);', open(d + '/boundary').read())}
cz = open(d + '/cellZones').read()
m = re.search(r'cellLabels\s+List<label>\s*(\d+)\s*\((.*?)\)', cz, re.S)
cells = set(map(int, m.group(2).split()))
why = []
if 'sphere' not in bnd or 'sphere_slave' not in bnd: why.append('patches %s' % sorted(bnd))
else:
    pts = {}
    for n in ('sphere', 'sphere_slave'):
        s, c = bnd[n]
        if not c: why.append(n + ' empty')
        inz = sum(own[f] in cells for f in range(s, s + c))
        if (inz != c) if n == 'sphere' else inz: why.append('%s: %d of %d faces on zone cells' % (n, inz, c))
        pts[n] = {p for f in range(s, s + c) for p in faces[f]}
    shared = len(pts['sphere'] & pts['sphere_slave'])
    if sys.argv[2] == '1' and shared: why.append('%d points shared by the sides' % shared)
    if sys.argv[2] == '0' and not shared: why.append('no point shared by the sides')
    if any('zoneOut' in n or 'zoneIn' in n for n in bnd): why.append('zone side patches left')
print('ok' if not why else '; '.join(why))
PY
)
    if [ "$res" = ok ]; then echo "ok   $1"; else echo "FAIL $1: $res"; fail=1; fi
}
for ft in baffle boundary; do
    zone_case "$WORK/zone_$ft" "inside; faceType $ft"
    SPHERE_VOLUME=0
    check "zoneSurface_$ft" "$WORK/zone_$ft" 1e-9 pass 0
    zone_check "zoneSurface_${ft}_zones" "$WORK/zone_$ft" "$ZONE_SPHERE" 2
    baffle_check "zoneSurface_${ft}_sides" "$WORK/zone_$ft" "$([ $ft = boundary ] && echo 1 || echo 0)"
done
# Zones inside zones: an analytic sphere zone of radius 1.5 around the
# sphere zone (the cut must find the fluid behind both). Each cell is in
# one zone, the inner one: the outer zone is the shell between them.
zone_case "$WORK/zoneNested" inside
sed -i 's/^geometry { sphere.obj/geometry { outer { type sphere; centre (0.0123 0.0071 -0.0049); radius 1.5; } sphere.obj/;
        s/surfaces { sphere/surfaces { outer { level (3 3); faceZone outerZone; cellZone outerZone; cellZoneInside inside; } sphere/' \
    "$WORK/zoneNested/system/polyHexcoreMeshDict"
SPHERE_VOLUME=0
check zoneSurface_nested "$WORK/zoneNested" 1e-9 pass 0
read -r nin nout < <(python3 - "$WORK/zoneNested" <<'PY'
import re, sys
d = sys.argv[1] + '/constant/polyMesh'
t = open(d + '/cellZones').read()
z = {m.group(1): set(map(int, m.group(3).split())) for m in re.finditer(r'(\w+)\s*\{\s*type\s+cellZone;\s*cellLabels\s+List<label>\s*(\d+)\s*\((.*?)\)', t, re.S)}
print(len(z.get('rotor', ())), len(z.get('outerZone', ())) if not z.get('rotor', set()) & z.get('outerZone', set()) else -1)
PY
)
read -r nvol _ < <(python3 "$HERE/poly_hexcore_cases.py" zone "$WORK/zoneNested")
want=$(python3 -c "import math; print(4 / 3 * math.pi * 1.5 ** 3)")
# (The first cell zone is the outer one: its volume is the shell's.)
shell=$(python3 -c "print($want - $ZONE_SPHERE)")
if [ "${nout:--1}" -gt 0 ] && [ "${nin:-0}" -gt 0 ] && python3 -c "import sys; sys.exit(0 if abs($nvol - $shell) <= 1e-2 * $shell else 1)"; then
    echo "ok   zoneSurface_nested_zones (inner $nin cells; outer shell $nout cells, volume $nvol, wanted $shell; no cell in both)"
else
    echo "FAIL zoneSurface_nested_zones: inner ${nin:-?} cells, outer ${nout:-?} cells (-1: cells in both), shell volume $nvol (wanted $shell)"; fail=1
fi
# An open zone surface with insidePoint: a sheet across the whole box at
# x = 1.234 (off the lattice; its edges out of the box); the cell zone is
# the cells reached from the point without crossing it: the box's part
# x < 1.234, exactly, and the face zone is the sheet (area 16).
zone_case "$WORK/zoneSheet" "insidePoint; insidePoint (0.01 0.02 0.03)"
python3 - "$WORK/zoneSheet/constant/triSurface/sphere.obj" <<'PY'
import sys
n, a = 4, 2.3
with open(sys.argv[1], 'w') as f:
    for j in range(n + 1):
        for k in range(n + 1):
            f.write('v 1.234 %.17g %.17g\n' % (-a + 2 * a * j / n, -a + 2 * a * k / n))
    for j in range(n):
        for k in range(n):
            v = 1 + j * (n + 1) + k
            f.write('f %d %d %d\nf %d %d %d\n' % (v, v + n + 1, v + n + 2, v, v + n + 2, v + 1))
PY
SPHERE_VOLUME=0
check zoneSurface_openSheet "$WORK/zoneSheet" 1e-9 pass 0
read -r svol _ sarea < <(python3 "$HERE/poly_hexcore_cases.py" zone "$WORK/zoneSheet")
if python3 -c "import sys; sys.exit(0 if abs($svol - 3.234 * 16) <= 1e-9 * 51.744 and abs($sarea - 16) <= 1e-9 * 16 else 1)"; then
    echo "ok   zoneSurface_openSheet_zones (cell zone volume $svol, face zone area $sarea)"
else
    echo "FAIL zoneSurface_openSheet_zones: cell zone volume $svol (wanted 51.744), face zone area $sarea (wanted 16)"; fail=1
fi
SPHERE_VOLUME=$SPHERE_VOLUME_SAVED
# Background mesh as the domain: blockMesh's box of side 2, turned 30
# degrees about z and 20 about x (so off the lattice), with its six
# patches; polyHexcoreMesh with domain { background true; } meshes inside
# its boundary. checkMesh passes, the six patches (and no box sides) come
# out, and the volume is the box's within 1% (0.7% low: without feature
# snapping the cut rounds its edges and corners).
bg=$WORK/background
rm -rf "${bg:?}" && mkdir -p "$bg/system"
python3 - "$bg" <<'PY'
import math, sys
d = sys.argv[1]
c, s = math.cos(math.radians(30)), math.sin(math.radians(30))
cx, sx = math.cos(math.radians(20)), math.sin(math.radians(20))
V = []
for z in (-1, 1):
    for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
        x1, y1 = c * x - s * y, s * x + c * y
        V.append((x1 + 0.0123, cx * y1 - sx * z + 0.0071, sx * y1 + cx * z - 0.0049))
open(d + '/system/blockMeshDict', 'w').write(
    'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n'
    'vertices (' + ' '.join('(%.17g %.17g %.17g)' % v for v in V) + ');\n'
    'blocks ( hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1) );\n'
    'boundary ( left { type patch; faces ((0 4 7 3)); } right { type patch; faces ((1 2 6 5)); }\n'
    ' front { type wall; faces ((0 1 5 4)); } back { type wall; faces ((3 7 6 2)); }\n'
    ' bottom { type wall; faces ((0 3 2 1)); } top { type wall; faces ((4 5 6 7)); } );\n')
PY
printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }' \
    'application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;' \
    'writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;' >"$bg/system/controlDict"
cp "$WORK/cut3/system/fvSchemes" "$WORK/cut3/system/fvSolution" "$bg/system/"
printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
    'geometry { } domain { background true; cellSize 0.25; level (1 1); }' 'locationInMesh (0.01 0.02 0.03);' \
    'refinement { surfaces { } resolveFeatureAngle 30; nCellsBetweenLevels 2; }' 'cutCells true;' \
    >"$bg/system/polyHexcoreMeshDict"
bg_ok=1 bg_why=""
for run in 1 2; do
    (cd "$bg" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) ||
        { bg_ok=0; bg_why="$bg_why; vela failed ($(tail -1 "$bg/log.mesh" 2>/dev/null))"; }
    [ $run = 1 ] && rm -rf "$bg/first" && cp -r "$bg/constant/polyMesh" "$bg/first"
done
diff -r "$bg/first" "$bg/constant/polyMesh" >/dev/null || { bg_ok=0; bg_why="$bg_why; second run differs"; }
(cd "$bg" && checkMesh >log.checkMesh 2>&1) || true
grep -q "^Mesh OK\." "$bg/log.checkMesh" || { bg_ok=0; bg_why="$bg_why; checkMesh failed"; }
names=$(python3 "$HERE/poly_hexcore_cases.py" areas "$bg" | awk '$2 > 0 {print $1}' | sort | tr '\n' ' ')
[ "$names" = "back bottom front left right top " ] || { bg_ok=0; bg_why="$bg_why; patches: $names"; }
read -r bvol _ bopen < <(python3 "$HERE/poly_hexcore_cases.py" volume "$bg")
python3 -c "import sys; sys.exit(0 if abs($bvol - 8) <= 0.01 * 8 and $bopen < 1e-9 else 1)" ||
    { bg_ok=0; bg_why="$bg_why; volume $bvol (wanted 8), openness $bopen"; }
if [ $bg_ok = 1 ]; then echo "ok   backgroundDomain (volume $bvol; $(sed -n 's/^Mesh: //p' "$bg/log.mesh"))"; else echo "FAIL backgroundDomain:$bg_why"; fail=1; fi
make_case "$WORK/inside" 3 3 true "(0.01 0.02 0.03)"
check control_inside "$WORK/inside" 1e-3 fail 0
# locationInMesh in a cube the sphere cuts (just outside the sphere): the
# seed is the nearest uncut cube reached without crossing the surface, so
# the same mesh as from far away.
make_case "$WORK/seedCut" 3 3 true "(0.295 0.296 0.297)"
check cutCells_seedInCutCube "$WORK/seedCut" 1e-3 pass 0

# Thin sheets: a curved plate given as a surface and its reversed copy (a
# zero-thickness part, as motorBike's fairing) is meshed with fluid on both
# sides: checkMesh and the volume as above (the plate has none), and each
# side is a wall of its own patch covering the plate but for its rim (at
# least 95% of its area: the cubes the plate's edge ends in get no wall, and
# the plate is extended past its edge by half a cube to make up for them),
# the two sides with opposite area vectors. The must-fail control moves the
# copy off the plate by 1e-4, so it is no longer a sheet.
sheet_walls() {  # name dir plate-area expect(pass|fail)
    local res
    res=$(python3 "$HERE/poly_hexcore_cases.py" areas "$2" | python3 -c "
import sys
a = {l.split()[0]: list(map(float, l.split()[2:])) for l in sys.stdin}
p, s = a.get('sphere_plate', [0] * 4), a.get('sphere_plate-shadow', [0] * 4)
want = $3
gap = max(abs(x + y) for x, y in zip(p[1:], s[1:]))
ok = 0.95 * want <= p[0] <= want and abs(p[0] - s[0]) <= 1e-12 * want and gap <= 1e-12 * want
print('ok' if ok else 'plate walls %.6g and %.6g of %.6g, area vectors differ by %.3g' % (p[0], s[0], want, gap))")
    if [ "$4" = pass ]; then
        if [ "$res" = ok ]; then echo "ok   $1"; else echo "FAIL $1: $res"; fail=1; fi
    else
        if [ "$res" != ok ]; then echo "ok   $1 (must-fail control failed as it should)"; else echo "FAIL $1: must-fail control passed"; fail=1; fi
    fi
}
make_case "$WORK/sheet" 3 3 true "(-1.9 -1.9 -1.9)"
PLATE_AREA=$(python3 "$HERE/poly_hexcore_cases.py" sheet "$WORK/sheet" 0)
check thinSheet "$WORK/sheet" 1e-3 pass 0
sheet_walls thinSheet_walls "$WORK/sheet" "$PLATE_AREA" pass
make_case "$WORK/sheetGap" 3 3 true "(-1.9 -1.9 -1.9)"
python3 "$HERE/poly_hexcore_cases.py" sheet "$WORK/sheetGap" 1e-4 >/dev/null
(cd "$WORK/sheetGap" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || true
sheet_walls control_sheetGap "$WORK/sheetGap" "$PLATE_AREA" fail
# Must fail: no extension past the free edge (the plate loses its rim).
make_case "$WORK/sheetNoExt" 3 3 true "(-1.9 -1.9 -1.9)"
python3 "$HERE/poly_hexcore_cases.py" sheet "$WORK/sheetNoExt" 0 >/dev/null
echo 'sheetEdgeExtension 0;' >>"$WORK/sheetNoExt/system/polyHexcoreMeshDict"
(cd "$WORK/sheetNoExt" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || true
sheet_walls control_sheetNoExtension "$WORK/sheetNoExt" "$PLATE_AREA" fail

# Case set-up that carries over to the case's 0/ files (bugs that checkMesh
# does not see, found by running tutorials on both meshers): an igloo-like
# dome on the ground with two fridge boxes standing in it, from a
# searchableSurfaceCollection, with layers.
#   - patch names as snappyHexMesh gives them: the collection's regions
#     <instance>_<index> (mergeSubRegions true; <instance>_region0 without),
#     no patch left without faces (the box sides outside the dome);
#   - the ground keeps the faces round the boxes' feet and under the
#     dome's layers: ground, dome and box areas against the exact ones;
#   - wall layers grow on the boxes, not only on the dome.
flow_case() {  # dir
    rm -rf "${1:?}" && mkdir -p "$1/system"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }' \
        'application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;' \
        'writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;' >"$1/system/controlDict"
    cp "$WORK/cut3/system/fvSchemes" "$WORK/cut3/system/fvSolution" "$1/system/"
}
igloo_dict() {  # dir mergeSubRegions (iglooWithFridges' geometry)
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { igloo { type sphere; origin (3 3 0); radius 4; }' \
        '  box1 { type searchableBox; min (0 0 0); max (1 1 1); }' \
        "  fridges { type searchableSurfaceCollection; mergeSubRegions $2;" \
        '    seal { surface box1; scale (1 1 2.1); transform { origin (2 2 0); e1 (1 0 0); e3 (0 0 1); } }' \
        '    herring { surface box1; scale (1 1 2.1); transform { origin (3.5 3 0); e1 (1 0 0); e3 (0 0 1); } } } }' \
        'domain { min (-2.03 -2 0); max (8.03 8 5); cellSize 0.5;' \
        '  patches { zMin { name ground; type wall; } } }' \
        'locationInMesh (3.12 0.2833 0.4322);' \
        'refinement { surfaces { fridges { level (2 2); patchInfo { type wall; } } igloo { level (1 1); patchInfo { type wall; } } }' \
        '  resolveFeatureAngle 60; nCellsBetweenLevels 1; }' \
        'cutCells true; addLayers true; layers { "fridges.*" { nSurfaceLayers 2; } igloo { nSurfaceLayers 2; } }' \
        'layerControls { expansionRatio 1.0; finalLayerThickness 0.5; minThickness 0.05; }' >"$1/system/polyHexcoreMeshDict"
}
flow_case "$WORK/igloo"
igloo_dict "$WORK/igloo" true
SPHERE_VOLUME=$(python3 -c "import math; print(2 / 3 * math.pi * 4 ** 3 - 2 * 2.1)")
check flowSetup_igloo "$WORK/igloo" 1e-2 pass 1  # fluid: the half dome less the boxes
res=$(python3 "$HERE/poly_hexcore_cases.py" areas "$WORK/igloo" | python3 -c "
import sys, math
a = {l.split()[0]: float(l.split()[2]) for l in sys.stdin}
want = {'ground': math.pi * 16 - 2, 'igloo': 2 * math.pi * 16, 'fridges_seal_0': 9.4, 'fridges_herring_1': 9.4}
why = []
if sorted(a) != sorted(want): why.append('patches %s, wanted %s' % (' '.join(sorted(a)), ' '.join(sorted(want))))
for k, w in want.items():
    if k in a and abs(a[k] - w) > 0.04 * w: why.append('%s area %.4g, wanted %.4g' % (k, a[k], w))
print('ok' if not why else '; '.join(why))")
if [ "$res" = ok ]; then echo "ok   flowSetup_igloo_patches (names and areas as the case's 0/ expects)"; else echo "FAIL flowSetup_igloo_patches: $res"; fail=1; fi
coverage flowSetup_igloo_layers "$WORK/igloo" 75
flow_case "$WORK/iglooRegions"
igloo_dict "$WORK/iglooRegions" false
(cd "$WORK/iglooRegions" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || true
names=$(python3 "$HERE/poly_hexcore_cases.py" areas "$WORK/iglooRegions" | awk '{print $1}' | sort | tr '\n' ' ')
if [ "$names" = "fridges_herring_region0 fridges_seal_region0 ground igloo " ]; then echo "ok   flowSetup_collectionRegions"; else
    echo "FAIL flowSetup_collectionRegions: patches $names"; fail=1; fi
# injectorPipe's geometry (OpenFOAM tutorial, rhoSimpleFoam/gasMixing): its
# thin-walled air pipe is closed by the inlet_air disc; the pipe's wall
# beside the disc must stay wall (it took the inlet's patch: 82% too much
# inlet). Its layers entry ("blade.") matches no patch.
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -d "$d/compressible/rhoSimpleFoam/gasMixing/injectorPipe" ] && { TUT=$d; break; }
done
if [ -z "$TUT" ]; then echo "FAIL flowSetup_pipeInlet: OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; fail=1; else
    flow_case "$WORK/pipe"
    mkdir -p "$WORK/pipe/constant/triSurface"
    for f in inlet_air inlet_fuel outlet entrainment walls; do
        cp "$TUT/compressible/rhoSimpleFoam/gasMixing/injectorPipe/constant/triSurface/$f.stl" "$WORK/pipe/constant/triSurface/"
    done
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { inlet_air.stl { type triSurfaceMesh; name inlet_air; } inlet_fuel.stl { type triSurfaceMesh; name inlet_fuel; }' \
        '  outlet.stl { type triSurfaceMesh; name outlet; } entrainment.stl { type triSurfaceMesh; name inlet_entrainment; }' \
        '  walls.stl { type triSurfaceMesh; name walls; } }' \
        'domain { min (-0.5 -0.125 -0.25); max (1.5 0.125 0.25); cellSize 0.0625; }' \
        'locationInMesh (0.5 0.01 0.01);' \
        'refinement { surfaces { inlet_air { level (3 3); patchInfo { type patch; } } inlet_fuel { level (5 5); patchInfo { type patch; } }' \
        '  outlet { level (3 3); patchInfo { type patch; } } inlet_entrainment { level (3 3); patchInfo { type patch; } }' \
        '  walls { level (3 3); regions { pipe_fuel { level (5 5); } } patchInfo { type wall; } } } resolveFeatureAngle 30; nCellsBetweenLevels 3; }' \
        'cutCells true; addLayers true; layers { "blade." { nSurfaceLayers 2; } }' >"$WORK/pipe/system/polyHexcoreMeshDict"
    (cd "$WORK/pipe" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL flowSetup_pipeInlet: vela failed"; fail=1; }
    WANT=$(python3 "$HERE/poly_hexcore_cases.py" stlArea "$WORK/pipe/constant/triSurface/inlet_air.stl")
    res=$(python3 "$HERE/poly_hexcore_cases.py" axisAreas "$WORK/pipe" 0 | python3 -c "
import sys
a = {l.split()[0]: list(map(float, l.split()[2:])) for l in sys.stdin}
t, along = a.get('inlet_air', [0, 0])
w = $WANT
ok = abs(t - w) <= 0.06 * w and along >= 0.75 * t  # rim faces step round the disc edge
print('ok' if ok else 'inlet_air area %.4g (%.4g of it facing along the pipe), STL %.4g' % (t, along, w))")
    if [ "$res" = ok ]; then echo "ok   flowSetup_pipeInlet"; else echo "FAIL flowSetup_pipeInlet: $res"; fail=1; fi
fi

# edgeRefinement: a ledge narrower than the cubes puts two sharp edges in one
# cube, and a cut without sharp edges goes straight across it (a chamfer).
# With one round of edgeRefinement, or with the corner cubes split, the
# slanted wall area must almost vanish and the wall area match the
# surface's; with sharp edges off (the control) the chamfers stay.
ledge_check() {  # name refine(0|1) expect(pass|fail) [straight: sharp edges off]
    local name=$1 dir=$WORK/$1 res
    make_case "$dir" 2 3 true "(-1.5 0.01 0.01)"
    python3 "$HERE/poly_hexcore_cases.py" ledge "$dir" >/dev/null
    if [ "$2" = 1 ]; then sed -i 's/nCellsBetweenLevels 2; }/nCellsBetweenLevels 2; edgeRefinement { levels 1; } }/' "$dir/system/polyHexcoreMeshDict"; fi
    if [ "${4:-}" = straight ]; then echo 'sharpEdgeAngle 0;' >>"$dir/system/polyHexcoreMeshDict"; fi
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
    res=$(python3 "$HERE/poly_hexcore_cases.py" slanted "$dir" sphere | awk '{ok = $2 < 0.15 && $1 > 0.98 * 7.7456 && $1 < 1.02 * 7.7456; printf "%s area %.4f slanted %.4f", ok ? "ok" : "bad", $1, $2}')
    case "$3:$res" in
        pass:ok*) echo "ok   $name (${res#ok })" ;;
        fail:bad*) echo "ok   $name (must-fail control failed as it should: ${res#bad })" ;;
        *) echo "FAIL $name: $res"; fail=1 ;;
    esac
}
ledge_check edgeRefinement 1 pass
# Without refinement the cubes holding a corner are split in two along it
# (two convex cells, each with a flat wall), which keeps the ledge too.
ledge_check cornerSplit 0 pass
ledge_check control_noSharpEdges 0 fail straight

# Wall layers on a box (off the lattice): the core is cut against the
# offset surface. Mitred corners (layerControls mitreEdges) keep its edges
# sharp, so the corner cubes are split and the layer columns end on the
# real edges: wall area within 1% of the box's, under 2% of it slanted.
# The control (columns bent round the edges, convexFeatureAngle alone)
# chamfers every edge.
box_layer_check() {  # name mitre(0|1) expect(pass|fail)
    local name=$1 dir=$WORK/$1 res mc=""
    make_case "$dir" 2 3 true "(-1.9 -1.9 -1.9)"
    python3 "$HERE/poly_hexcore_cases.py" box "$dir" 4 >/dev/null
    [ "$2" = 1 ] && mc="mitreEdges true;"
    printf '%s\n' 'addLayers true; layers { sphere { nSurfaceLayers 3; } } sharpEdgeAngle 45;' \
        "layerControls { convexFeatureAngle 120; $mc }" >>"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    res=$(python3 "$HERE/poly_hexcore_cases.py" slanted "$dir" sphere | awk '{ok = $2 < 0.02 * 3.84 && $1 > 0.99 * 3.84 && $1 < 1.01 * 3.84; printf "%s area %.4f slanted %.4f", ok ? "ok" : "bad", $1, $2}')
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="bad checkMesh: $(grep -m1 '\*\*\*' "$dir/log.checkMesh" | tr -s ' ')"
    case "$3:$res" in
        pass:ok*) echo "ok   $name (${res#ok })" ;;
        fail:bad*) echo "ok   $name (must-fail control failed as it should: ${res#bad })" ;;
        *) echo "FAIL $name: $res"; fail=1 ;;
    esac
}
box_layer_check layersMitre 1 pass
box_layer_check control_layersNoMitre 0 fail

# skewRefinement: the propeller tip's thin blade edge leaves a skewed wall
# face at this level (checkMesh's skewness above 4); with skewRefinement
# the cubes next to it are refined and the cut redone, and checkMesh
# passes. The control (the default, off) must keep the skewed face. Both
# with the collapse of short edges off, which by default clears it too
# (collapseSkewedEdges: the default must pass).
skew_check() {  # name levels(default|N) expect(pass|fail) [extra dict entries]
    local name=$1 dir=$WORK/$1 res
    rm -rf "${dir:?}" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    if [ -z "$TUT" ] || [ ! -f "$TUT/resources/geometry/propellerTip.obj.gz" ]; then
        echo "FAIL $name: propellerTip.obj.gz not found (set FOAM_TUTORIALS)"; fail=1; return
    fi
    gunzip -c "$TUT/resources/geometry/propellerTip.obj.gz" >"$dir/constant/triSurface/tip.obj"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }' \
        'application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;' \
        'writeControl timeStep; writeInterval 1; writeFormat binary; writePrecision 8;' >"$dir/system/controlDict"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }' \
        'ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; }' \
        'divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; }' \
        'interpolationSchemes { default linear; } snGradSchemes { default corrected; }' >"$dir/system/fvSchemes"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' >"$dir/system/fvSolution"
    local sr=""
    [ "$2" != default ] && sr="skewRefinement { levels $2; }"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { tip.obj { type triSurfaceMesh; name body; } }' \
        'domain { min (-0.172173912 -0.110243192 -0.172175382); max (0.172173912 0.0982431917 0.172180282); cellSize 0.00812159583; }' \
        'locationInMesh (-0.169168921 -0.106847552 -0.168359044);' \
        "refinement { surfaces { body { level (2 2); patchInfo { type wall; } } } resolveFeatureAngle 30; nCellsBetweenLevels 3; $sr }" \
        'cutCells true;' "${4:-}" >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    if grep -q "^Mesh OK\." "$dir/log.checkMesh"; then res=ok; else res="bad: $(grep -m1 -E 'skew' "$dir/log.checkMesh" | tr -s ' ')"; fi
    case "$3:$res" in
        pass:ok) echo "ok   $name" ;;
        fail:bad*) echo "ok   $name (must-fail control failed as it should: ${res#bad: })" ;;
        *) echo "FAIL $name: $res"; fail=1 ;;
    esac
}
skew_check skewRefinement 4 pass "collapseSkewedEdges false;"
skew_check control_noSkewRefinement default fail "collapseSkewedEdges false;"
skew_check collapseSkewedEdges default pass

# Refinement regions on shapes other than boxes (snappyHexMesh's shells):
# a sphere region in mode inside must take the cubes inside it to level 2,
# and a distance band on the wall sphere the cubes within 0.4 of it, where
# the surface alone asks for level 1. Must-fail control: without the
# regions those cubes stay larger.
region_check() {  # name with-regions(0|1) expect(pass|fail)
    local name=$1 dir="$WORK/$1"
    make_case "$dir" 2 1 true "(-1.5 -1.5 -1.5)"
    local regs="" geo=""
    if [ "$2" = 1 ]; then
        geo=' ball { type sphere; origin (3.5 0 0); radius 0.6; }'
        regs='ball { mode inside; levels ((1e15 2)); } sphere { mode distance; levels ((0.4 2)); }'
    fi
    sed -i "s|wake { type searchableBox; min (0 -0.7 -0.7); max (3 0.7 0.7); } }|wake { type searchableBox; min (0 -0.7 -0.7); max (3 0.7 0.7); }$geo }|; s|regions { wake { mode inside; level 2; } }|regions { $regs }|" "$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL $name: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    local res=ok
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    read -r n1 e1 <<<"$(python3 "$HERE/poly_hexcore_cases.py" cellSizes "$dir" 3.5 0 0 0 0.45)"
    read -r n2 e2 <<<"$(python3 "$HERE/poly_hexcore_cases.py" cellSizes "$dir" 0 0 0 0.6 0.75)"
    python3 -c "import sys; sys.exit(0 if $n1 > 0 and $n2 > 0 and $e1 <= 0.1251 and $e2 <= 0.1251 else 1)" ||
        res="cells inside the ball up to $e1 across ($n1 cells), beside the sphere up to $e2 ($n2), want 0.125"
    case "$3:$res" in
        pass:ok) echo "ok   $name" ;;
        fail:ok) echo "FAIL $name: must-fail control passed"; fail=1 ;;
        fail:*) echo "ok   $name (must-fail control failed as it should: $res)" ;;
        *) echo "FAIL $name: $res"; fail=1 ;;
    esac
}
region_check regionShapes 1 pass
region_check control_noRegionShapes 0 fail

# tangentCylinder: a pipe whose wall touches four sides of the box along a
# line (propeller's outer cylinder in its blockMesh box). The slivers of box
# side left on those lines must take the pipe's patch, so the four sides
# end up with no faces and the field files need no entry for them.
tangent_check() {
    local dir="$WORK/tangentCylinder" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    # A closed pipe of 50 facets with corners on the box sides, ending
    # 0.1 short of the box (the slivers form by the end caps).
    mkdir -p "$dir/constant/triSurface"
    python3 - "$dir/constant/triSurface/pipe.obj" <<'PY'
import math, sys
n, L = 50, 1.9
with open(sys.argv[1], "w") as f:
    for y in (-L, L):
        for k in range(n):
            a = 2 * math.pi * k / n
            f.write(f"v {math.cos(a):.17g} {y} {math.sin(a):.17g}\n")
    f.write(f"v 0 {-L} 0\nv 0 {L} 0\n")
    for k in range(n):
        a, b = k + 1, (k + 1) % n + 1
        f.write(f"f {a} {b} {b + n}\nf {a} {b + n} {a + n}\nf {2 * n + 1} {b} {a}\nf {2 * n + 2} {a + n} {b + n}\n")
PY
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { pipe.obj { type triSurfaceMesh; name pipe; } }' \
        'domain { min (-1 -2 -1); max (1 2 1); cellSize 0.2; }' \
        'locationInMesh (0.1 0.1 0.1);' \
        'refinement { surfaces { pipe { level (1 1); patchInfo { type wall; } } } resolveFeatureAngle 30; nCellsBetweenLevels 2; }' \
        'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL tangentCylinder: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    local left
    left=$(python3 - "$dir/constant/polyMesh/boundary" <<'PY'
import re, sys
b = open(sys.argv[1]).read()
n = 0
for name, body in re.findall(r"\n\s*(\w+)\s*\{([^}]*)\}", b):
    if name in ("xMin", "xMax", "zMin", "zMax"):
        n += int(re.search(r"nFaces\s+(\d+)", body).group(1))
print(n)
PY
)
    [ "$left" = 0 ] || res="$left faces left on the box sides the pipe touches"
    grep -q "slivers of box side on a tangent surface" "$dir/log.mesh" || res="no slivers found (the case no longer tests the tangent sides)"
    if [ "$res" = ok ]; then echo "ok   tangentCylinder"; else echo "FAIL tangentCylinder: $res"; fail=1; fi
}
tangent_check

# openZoneInside: a cell zone inside an open surface with no insidePoint
# (annularThermalMixer's "couple": a tube whose ends meet other walls). The
# side comes from the normals: the zone must be the cells inside the tube,
# all of them and no others.
open_zone_check() {
    local dir="$WORK/openZoneInside" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    python3 - "$dir/constant/triSurface/tube.obj" <<'PY'
import math, sys
n, L, r = 48, 2.0, 0.5
with open(sys.argv[1], "w") as f:
    for y in (-L, L):
        for k in range(n):
            a = 2 * math.pi * (k + 0.5) / n
            f.write(f"v {r * math.cos(a):.17g} {y} {r * math.sin(a):.17g}\n")
    for k in range(n):  # normals out of the tube
        a, b = k + 1, (k + 1) % n + 1
        f.write(f"f {a} {b + n} {b}\nf {a} {a + n} {b + n}\n")
PY
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { tube.obj { type triSurfaceMesh; name tube; } }' \
        'domain { min (-1 -2 -1); max (1 2 1); cellSize 0.25; }' \
        'locationInMesh (0.8 0.1 0.8);' \
        'refinement { surfaces { tube { level (2 2); faceZone tube; cellZone core; cellZoneInside inside; } } resolveFeatureAngle 30; nCellsBetweenLevels 2; }' \
        'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL openZoneInside: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    local got
    got=$(python3 "$HERE/poly_hexcore_cases.py" zoneRadius "$dir" core)
    read -r nz rin rout <<<"$got"
    # (the tube's facets sit up to 0.0011 inside r = 0.5)
    python3 -c "import sys; sys.exit(0 if $nz > 0 and $rin <= 0.5 and $rout >= 0.49 else 1)" ||
        res="zone core: $nz cells, centres out to $rin; other cells from $rout (want <= 0.5 and >= 0.49)"
    if [ "$res" = ok ]; then echo "ok   openZoneInside"; else echo "FAIL openZoneInside: $res"; fail=1; fi
}
open_zone_check

# rotatedZone: a cube faceZone turned off the lattice (v2412's
# rotated_block). A merged cell along one of its edges kept a tiny wall
# face of the zone facing back; it was dropped, leaving a hole walled by
# 25 zone faces with no partner and a skewed face. Such a cell now merges
# across the zone: at most a few small unpartnered faces at two corners.
rotated_zone_check() {
    local dir="$WORK/rotatedZone" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    printf '%s\n' 'v 0 0 0' 'v -0.5773502691896258 -0.2113248654051871 0.7886751345948129' \
        'v -1.154700538379252 0.5773502691896258 0.5773502691896258' 'v -0.5773502691896258 0.7886751345948129 -0.2113248654051871' \
        'v 0.5773502691896258 0.5773502691896258 0.5773502691896258' 'v 0 1.366025403784439 0.3660254037844388' \
        'v -0.5773502691896258 1.154700538379252 1.154700538379252' 'v 0 0.3660254037844388 1.366025403784439' \
        'f 4 3 7 6' 'f 1 2 3 4' 'f 1 4 6 5' 'f 5 6 7 8' 'f 2 8 7 3' 'f 1 5 8 2' >"$dir/constant/triSurface/block.obj"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { block { type triSurfaceMesh; file "block.obj"; } }' \
        'domain { min (-2 -1 -1); max (1 2 2); cellSize 0.15; }' \
        'locationInMesh (-0.3 0.6 0.6);' \
        'refinement { surfaces { block { level (2 2); faceZone block; } } resolveFeatureAngle 30; nCellsBetweenLevels 1; }' \
        'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL rotatedZone: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir/log.checkMesh" | head -1)"
    grep -q "merged across the surface" "$dir/log.mesh" || res="no cell merged across the zone"
    local un
    un=$(grep -oE "[0-9]+ wall faces without a partner" "$dir/log.mesh" | grep -oE "^[0-9]+" | head -1)
    [ "${un:-0}" -le 8 ] || res="$un zone faces without a partner (want <= 8)"
    if [ "$res" = ok ]; then echo "ok   rotatedZone (${un:-0} small zone faces without a partner)"; else echo "FAIL rotatedZone: $res"; fail=1; fi
}
rotated_zone_check

# curvatureLevel and limits: a sphere of radius 0.3 at level (0 0) with
# curvatureLevel (2 0 4 -1) on cubes of 0.5 needs level
# ceil(log2(0.5 * 2 / 0.3)) = 2; a limit box over x < 0 holds that half's
# triangles at level 0. Mesh OK, and more cells than without curvature.
curvature_check() {
    local dir="$WORK/curvature" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    for v in plain curv; do
        local c=""
        [ $v = curv ] && c=' curvatureLevel (2 0 4 -1);'
        local l=""
        [ $v = curv ] && l=' limits { left { mode inside; level 0; } }'
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
            'geometry { ball { type sphere; origin (0.013 0.007 -0.004); radius 0.3; } left { type box; min (-2 -2 -2); max (0 2 2); } }' \
            'domain { min (-1 -1 -1); max (1 1 1); cellSize 0.5; }' \
            'locationInMesh (0.8 0.81 0.82);' \
            "refinement { surfaces { ball { level (0 0);$c } }$l resolveFeatureAngle 30; nCellsBetweenLevels 1; }" \
            'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
        rm -rf "$dir/constant/polyMesh"
        (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh.$v 2>&1) || { echo "FAIL curvature: vela failed ($v): $(grep -A1 FATAL "$dir/log.mesh.$v" | tail -1)"; fail=1; return; }
    done
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    grep -qE "curvatureLevel raises [1-9][0-9]* of [0-9]+ triangles, up to level 2$" "$dir/log.mesh.curv" || res="curvature level not 2: $(grep curvatureLevel "$dir/log.mesh.curv")"
    grep -qE "Refinement limit left: [1-9][0-9]* surface triangles held to level 0" "$dir/log.mesh.curv" || res="limit box not applied"
    local a b
    a=$(sed -n 's/^Mesh: \([0-9]*\) cells.*/\1/p' "$dir/log.mesh.plain")
    b=$(sed -n 's/^Mesh: \([0-9]*\) cells.*/\1/p' "$dir/log.mesh.curv")
    [ "${b:-0}" -gt "${a:-0}" ] || res="curvature did not refine ($a -> $b cells)"
    if [ "$res" = ok ]; then echo "ok   curvature ($a -> $b cells)"; else echo "FAIL curvature: $res"; fail=1; fi
}
curvature_check

# curvatureNeighbours (snappyHexMesh's curvature test between neighbouring
# cells, on when reading a snappyHexMeshDict): a sphere of radius 0.7 on
# cubes of 0.25 turns by about 20 degrees per cube, less than
# resolveFeatureAngle 30 within any one cube, so only the test between
# neighbouring cubes refines it toward level 2. Off (the control) marks
# nothing; on marks cubes, gives more cells and stays Mesh OK.
curvature_neighbours_check() {
    local dir="$WORK/curvatureNeighbours" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    for v in off on; do
        local c=""
        [ $v = on ] && c=' curvatureNeighbours true;'
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
            'geometry { ball { type sphere; origin (0.013 0.007 -0.004); radius 0.7; } }' \
            'domain { min (-1 -1 -1); max (1 1 1); cellSize 0.25; }' \
            'locationInMesh (0.9 0.91 0.92);' \
            "refinement { surfaces { ball { level (0 2); } } resolveFeatureAngle 30; nCellsBetweenLevels 1;$c }" \
            'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
        rm -rf "$dir/constant/polyMesh"
        (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh.$v 2>&1) || { echo "FAIL curvatureNeighbours: vela failed ($v): $(grep -A1 FATAL "$dir/log.mesh.$v" | tail -1)"; fail=1; return; }
    done
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    grep -qE "^Curvature between neighbouring cubes: [1-9][0-9]* cubes marked" "$dir/log.mesh.on" || res="no cubes marked: $(grep Curvature "$dir/log.mesh.on")"
    ! grep -q "^Curvature between neighbouring cubes" "$dir/log.mesh.off" || res="control: the test ran while off"
    local a b
    a=$(sed -n 's/^Mesh: \([0-9]*\) cells.*/\1/p' "$dir/log.mesh.off")
    b=$(sed -n 's/^Mesh: \([0-9]*\) cells.*/\1/p' "$dir/log.mesh.on")
    [ "${b:-0}" -gt "${a:-0}" ] || res="did not refine ($a -> $b cells)"
    if [ "$res" = ok ]; then echo "ok   curvatureNeighbours ($a -> $b cells)"; else echo "FAIL curvatureNeighbours: $res"; fail=1; fi
}
curvature_neighbours_check

# snapOff2D: a snappyHexMeshDict with snap false on a one-cell-thick slab
# whose front and back are empty (cylinder2D-style). The translation keeps
# the sides empty and writes the staircase core (cutCells false), as
# snappyHexMesh's castellated mesh: OpenFOAM's 2-D checks pass.
snap_off_check() {
    local dir="$WORK/snapOff2D" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }' \
        'vertices ((-1 -1 -0.05) (1 -1 -0.05) (1 1 -0.05) (-1 1 -0.05) (-1 -1 0.05) (1 -1 0.05) (1 1 0.05) (-1 1 0.05));' \
        'blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));' \
        'boundary ( sides { type patch; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }' \
        '  frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); } );' >"$dir/system/blockMeshDict"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }' \
        'castellatedMesh true; snap false; addLayers false;' \
        'geometry { cyl { type cylinder; point1 (0.01 0.02 -0.05); point2 (0.01 0.02 0.05); radius 0.33; } }' \
        'castellatedMeshControls { maxLocalCells 100000; maxGlobalCells 1000000; minRefinementCells 0; nCellsBetweenLevels 1;' \
        '  features (); refinementSurfaces { cyl { level (0 0); patchInfo { type wall; } } } resolveFeatureAngle 30;' \
        '  refinementRegions { } locationInMesh (-0.9 -0.85 0); allowFreeStandingZoneFaces true; }' \
        'snapControls { nSmoothPatch 3; tolerance 2; nSolveIter 30; nRelaxIter 5; }' \
        'addLayersControls { layers { } relativeSizes true; expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1; }' \
        'meshQualityControls { }' 'mergeTolerance 1e-6;' >"$dir/system/snappyHexMeshDict"
    (cd "$dir" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1) || { echo "FAIL snapOff2D: blockMesh failed"; fail=1; return; }
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh -writeDict system/translated >log.translate 2>&1) || res="translation failed"
    grep -q "^cutCells false;" "$dir/system/translated" || res="snap false not translated to cutCells false"
    grep -q "frontAndBack; type empty;" "$dir/system/translated" || res="empty sides not kept"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL snapOff2D: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir/log.checkMesh" | head -1)"
    grep -q "All edges aligned with or perpendicular to non-empty directions" "$dir/log.checkMesh" || res="mesh not 2-D"
    if [ "$res" = ok ]; then echo "ok   snapOff2D"; else echo "FAIL snapOff2D: $res"; fail=1; fi
    # Cut cells in 2-D (snap on): a merged cell must keep one face on each
    # empty side (cylinder2D left two, so checkMesh called it not 2-D).
    local dir2="$WORK/cut2D"
    rm -rf "$dir2" && cp -r "$dir" "$dir2" && rm -rf "$dir2/constant/polyMesh" "$dir2/system/translated"
    sed -i 's/snap false;/snap true;/; s/(20 20 1)/(41 37 1)/' "$dir2/system/snappyHexMeshDict" "$dir2/system/blockMeshDict"
    res=ok
    (cd "$dir2" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$dir2/log.mesh" | tail -1)"
    if [ "$res" = ok ]; then
        (cd "$dir2" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$dir2/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir2/log.checkMesh" | head -1)"
        grep -q "not 1D or 2D" "$dir2/log.checkMesh" && res="mesh not 2-D (two faces of one cell on an empty side)"
    fi
    if [ "$res" = ok ]; then echo "ok   cut2D"; else echo "FAIL cut2D: $res"; fail=1; fi
    # Several locationsInMesh in 2-D (a multi-region mesh): both regions are
    # kept as cell zones, with the face zone between them, and the mesh
    # stays 2-D.
    local dir3="$WORK/multiRegion2D"
    rm -rf "$dir3" && cp -r "$dir2" "$dir3" && rm -rf "$dir3/constant/polyMesh"
    sed -i 's/locationInMesh (-0.9 -0.85 0);/locationsInMesh (((-0.9 -0.85 0) fluid) ((0.01 0.02 0) solid));/' "$dir3/system/snappyHexMeshDict"
    res=ok
    (cd "$dir3" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$dir3/log.mesh" | tail -1)"
    if [ "$res" = ok ]; then
        grep -qE "^Region fluid: [1-9][0-9]* cells" "$dir3/log.mesh" || res="no fluid cells"
        grep -qE "^Region solid: [1-9][0-9]* cells" "$dir3/log.mesh" || res="no solid cells"
        grep -qE "^Region faces fluid_to_solid: [1-9]" "$dir3/log.mesh" || res="no fluid_to_solid faces"
        (cd "$dir3" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$dir3/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir3/log.checkMesh" | head -1)"
        grep -q "not 1D or 2D" "$dir3/log.checkMesh" && res="mesh not 2-D"
    fi
    if [ "$res" = ok ]; then echo "ok   multiRegion2D"; else echo "FAIL multiRegion2D: $res"; fail=1; fi
}
snap_off_check

# fromSnappy: an OpenFOAM tutorial's own snappyHexMeshDict (flange: a
# blockMesh background, features, a refinement sphere, layers off) drives
# polyHexcoreMesh with no polyHexcoreMeshDict (the inside of the flange).
# The mesh must pass checkMesh, keep the surface's patch names, use the
# sphere, report the settings it cannot use (features) as notices, and
# equal the mesh from the dictionary that
# -writeDict writes. Must-fail control: castellatedMesh false is refused.
FL=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -f "$d/mesh/snappyHexMesh/flange/system/snappyHexMeshDict" ] && [ -f "$d/resources/geometry/flange.stl.gz" ] && { FL=$d; break; }
done
if [ -z "$FL" ]; then echo "FAIL fromSnappy: flange tutorial not found (set FOAM_TUTORIALS)"; fail=1; else
    rm -rf "$WORK/fromSnappy" "$WORK/fromSnappyDict"
    cp -r "$FL/mesh/snappyHexMesh/flange" "$WORK/fromSnappy"
    mkdir -p "$WORK/fromSnappy/constant/triSurface"
    cp "$FL/resources/geometry/flange.stl.gz" "$WORK/fromSnappy/constant/triSurface/"
    res=ok
    (cd "$WORK/fromSnappy" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && true) || res="blockMesh failed"
    cp -r "$WORK/fromSnappy" "$WORK/fromSnappyDict"
    if [ $res = ok ]; then
        (cd "$WORK/fromSnappy" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$WORK/fromSnappy/log.mesh" | tail -1)"
    fi
    if [ "$res" = ok ]; then
        grep -q "No system/polyHexcoreMeshDict: reading system/snappyHexMeshDict" "$WORK/fromSnappy/log.mesh" || res="did not say it read snappyHexMeshDict"
        grep -q "Refinement region refineHole: inside, level 3" "$WORK/fromSnappy/log.mesh" || res="the refinement sphere was not used"
        grep -q "notice \[ignored\].*castellatedMeshControls/features" "$WORK/fromSnappy/log.mesh" || res="no notice for features"
    fi
    if [ "$res" = ok ]; then
        (cd "$WORK/fromSnappy" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$WORK/fromSnappy/log.checkMesh" || res="checkMesh: $(grep -m1 '\*\*\*' "$WORK/fromSnappy/log.checkMesh" | tr -s ' ')"
        grep -qE '^ {4}flange_patch[0-9]+ *$' "$WORK/fromSnappy/constant/polyMesh/boundary" || res="the flange's patches are missing"
    fi
    if [ "$res" = ok ]; then
        (cd "$WORK/fromSnappyDict" && "$BUILD/vela" polyHexcoreMesh -writeDict system/polyHexcoreMeshDict >log.dict 2>&1 &&
            "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="-writeDict or the written dictionary failed"
        for f in points faces owner neighbour boundary; do
            cmp -s "$WORK/fromSnappy/constant/polyMesh/$f" "$WORK/fromSnappyDict/constant/polyMesh/$f" || res="the written dictionary gives a different mesh ($f)"
        done
    fi
    # snappyHexMesh's surface refinement: both cells of every face whose
    # centre-to-centre line crosses the surface (surfaceMarking centreLines).
    # Control: surfaceMarking crossed (only the cubes the surface crosses)
    # must mark fewer cubes.
    if [ "$res" = ok ]; then
        grep -q "surfaceMarking centreLines;" "$WORK/fromSnappyDict/system/polyHexcoreMeshDict" ||
            res="the written dictionary lacks surfaceMarking centreLines"
        # and its curvature test between neighbouring cells.
        grep -q "curvatureNeighbours true;" "$WORK/fromSnappyDict/system/polyHexcoreMeshDict" ||
            res="the written dictionary lacks curvatureNeighbours true"
    fi
    if [ "$res" = ok ]; then
        rm -rf "$WORK/fromSnappyCrossed" && cp -r "$WORK/fromSnappyDict" "$WORK/fromSnappyCrossed"
        sed -i 's/surfaceMarking centreLines;/surfaceMarking crossed;/' "$WORK/fromSnappyCrossed/system/polyHexcoreMeshDict"
        (cd "$WORK/fromSnappyCrossed" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="surfaceMarking crossed failed"
    fi
    if [ "$res" = ok ]; then
        mc=$(sed -n 's/^Refinement iteration 0: \([0-9]*\) cubes marked.*/\1/p' "$WORK/fromSnappyDict/log.mesh")
        mx=$(sed -n 's/^Refinement iteration 0: \([0-9]*\) cubes marked.*/\1/p' "$WORK/fromSnappyCrossed/log.mesh")
        { [ -n "$mc" ] && [ -n "$mx" ] && [ "$mx" -lt "$mc" ]; } || res="centreLines marked $mc cubes, crossed marked $mx (expected fewer)"
    fi
    if [ "$res" = ok ]; then echo "ok   fromSnappy"; else echo "FAIL fromSnappy: $res"; fail=1; fi
    rm -rf "$WORK/fromSnappyOff" && cp -r "$WORK/fromSnappyDict" "$WORK/fromSnappyOff" && rm -f "$WORK/fromSnappyOff/system/polyHexcoreMeshDict"
    sed -i 's/^castellatedMesh .*/castellatedMesh false;/' "$WORK/fromSnappyOff/system/snappyHexMeshDict"
    rc=0; (cd "$WORK/fromSnappyOff" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || rc=$?
    if [ $rc = 2 ] && grep -q "castellatedMesh false" "$WORK/fromSnappyOff/log.mesh"; then
        echo "ok   control_fromSnappyCastellatedOff (must-fail control refused as it should)"
    else
        echo "FAIL control_fromSnappyCastellatedOff: exit $rc"; fail=1
    fi
fi

# Refinement regions on shapes other than boxes (snappyHexMesh's shells):
# a sphere region in mode inside must take the cubes inside it to level 2,
# and a distance band on the wall sphere the cubes within 0.4 of it, where
# the surface alone asks for level 1. Must-fail control: without the
# regions those cubes stay larger.
region_check() {  # name with-regions(0|1) expect(pass|fail)
    local name=$1 dir="$WORK/$1"
    make_case "$dir" 2 1 true "(-1.5 -1.5 -1.5)"
    local regs="" geo=""
    if [ "$2" = 1 ]; then
        geo=' ball { type sphere; origin (3.5 0 0); radius 0.6; }'
        regs='ball { mode inside; levels ((1e15 2)); } sphere { mode distance; levels ((0.4 2)); }'
    fi
    sed -i "s|wake { type searchableBox; min (0 -0.7 -0.7); max (3 0.7 0.7); } }|wake { type searchableBox; min (0 -0.7 -0.7); max (3 0.7 0.7); }$geo }|; s|regions { wake { mode inside; level 2; } }|regions { $regs }|" "$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL $name: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    local res=ok
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    read -r n1 e1 <<<"$(python3 "$HERE/poly_hexcore_cases.py" cellSizes "$dir" 3.5 0 0 0 0.45)"
    read -r n2 e2 <<<"$(python3 "$HERE/poly_hexcore_cases.py" cellSizes "$dir" 0 0 0 0.6 0.75)"
    python3 -c "import sys; sys.exit(0 if $n1 > 0 and $n2 > 0 and $e1 <= 0.1251 and $e2 <= 0.1251 else 1)" ||
        res="cells inside the ball up to $e1 across ($n1 cells), beside the sphere up to $e2 ($n2), want 0.125"
    case "$3:$res" in
        pass:ok) echo "ok   $name" ;;
        fail:ok) echo "FAIL $name: must-fail control passed"; fail=1 ;;
        fail:*) echo "ok   $name (must-fail control failed as it should: $res)" ;;
        *) echo "FAIL $name: $res"; fail=1 ;;
    esac
}
region_check regionShapes 1 pass
region_check control_noRegionShapes 0 fail

# tangentCylinder: a pipe whose wall touches four sides of the box along a
# line (propeller's outer cylinder in its blockMesh box). The slivers of box
# side left on those lines must take the pipe's patch, so the four sides
# end up with no faces and the field files need no entry for them.
tangent_check() {
    local dir="$WORK/tangentCylinder" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    # A closed pipe of 50 facets with corners on the box sides, ending
    # 0.1 short of the box (the slivers form by the end caps).
    mkdir -p "$dir/constant/triSurface"
    python3 - "$dir/constant/triSurface/pipe.obj" <<'PY'
import math, sys
n, L = 50, 1.9
with open(sys.argv[1], "w") as f:
    for y in (-L, L):
        for k in range(n):
            a = 2 * math.pi * k / n
            f.write(f"v {math.cos(a):.17g} {y} {math.sin(a):.17g}\n")
    f.write(f"v 0 {-L} 0\nv 0 {L} 0\n")
    for k in range(n):
        a, b = k + 1, (k + 1) % n + 1
        f.write(f"f {a} {b} {b + n}\nf {a} {b + n} {a + n}\nf {2 * n + 1} {b} {a}\nf {2 * n + 2} {a + n} {b + n}\n")
PY
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { pipe.obj { type triSurfaceMesh; name pipe; } }' \
        'domain { min (-1 -2 -1); max (1 2 1); cellSize 0.2; }' \
        'locationInMesh (0.1 0.1 0.1);' \
        'refinement { surfaces { pipe { level (1 1); patchInfo { type wall; } } } resolveFeatureAngle 30; nCellsBetweenLevels 2; }' \
        'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL tangentCylinder: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    local left
    left=$(python3 - "$dir/constant/polyMesh/boundary" <<'PY'
import re, sys
b = open(sys.argv[1]).read()
n = 0
for name, body in re.findall(r"\n\s*(\w+)\s*\{([^}]*)\}", b):
    if name in ("xMin", "xMax", "zMin", "zMax"):
        n += int(re.search(r"nFaces\s+(\d+)", body).group(1))
print(n)
PY
)
    [ "$left" = 0 ] || res="$left faces left on the box sides the pipe touches"
    grep -q "slivers of box side on a tangent surface" "$dir/log.mesh" || res="no slivers found (the case no longer tests the tangent sides)"
    if [ "$res" = ok ]; then echo "ok   tangentCylinder"; else echo "FAIL tangentCylinder: $res"; fail=1; fi
}
tangent_check

# openZoneInside: a cell zone inside an open surface with no insidePoint
# (annularThermalMixer's "couple": a tube whose ends meet other walls). The
# side comes from the normals: the zone must be the cells inside the tube,
# all of them and no others.
open_zone_check() {
    local dir="$WORK/openZoneInside" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    python3 - "$dir/constant/triSurface/tube.obj" <<'PY'
import math, sys
n, L, r = 48, 2.0, 0.5
with open(sys.argv[1], "w") as f:
    for y in (-L, L):
        for k in range(n):
            a = 2 * math.pi * (k + 0.5) / n
            f.write(f"v {r * math.cos(a):.17g} {y} {r * math.sin(a):.17g}\n")
    for k in range(n):  # normals out of the tube
        a, b = k + 1, (k + 1) % n + 1
        f.write(f"f {a} {b + n} {b}\nf {a} {a + n} {b + n}\n")
PY
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { tube.obj { type triSurfaceMesh; name tube; } }' \
        'domain { min (-1 -2 -1); max (1 2 1); cellSize 0.25; }' \
        'locationInMesh (0.8 0.1 0.8);' \
        'refinement { surfaces { tube { level (2 2); faceZone tube; cellZone core; cellZoneInside inside; } } resolveFeatureAngle 30; nCellsBetweenLevels 2; }' \
        'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL openZoneInside: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    local got
    got=$(python3 "$HERE/poly_hexcore_cases.py" zoneRadius "$dir" core)
    read -r nz rin rout <<<"$got"
    # (the tube's facets sit up to 0.0011 inside r = 0.5)
    python3 -c "import sys; sys.exit(0 if $nz > 0 and $rin <= 0.5 and $rout >= 0.49 else 1)" ||
        res="zone core: $nz cells, centres out to $rin; other cells from $rout (want <= 0.5 and >= 0.49)"
    if [ "$res" = ok ]; then echo "ok   openZoneInside"; else echo "FAIL openZoneInside: $res"; fail=1; fi
}
open_zone_check

# rotatedZone: a cube faceZone turned off the lattice (v2412's
# rotated_block). A merged cell along one of its edges kept a tiny wall
# face of the zone facing back; it was dropped, leaving a hole walled by
# 25 zone faces with no partner and a skewed face. Such a cell now merges
# across the zone: at most a few small unpartnered faces at two corners.
rotated_zone_check() {
    local dir="$WORK/rotatedZone" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    printf '%s\n' 'v 0 0 0' 'v -0.5773502691896258 -0.2113248654051871 0.7886751345948129' \
        'v -1.154700538379252 0.5773502691896258 0.5773502691896258' 'v -0.5773502691896258 0.7886751345948129 -0.2113248654051871' \
        'v 0.5773502691896258 0.5773502691896258 0.5773502691896258' 'v 0 1.366025403784439 0.3660254037844388' \
        'v -0.5773502691896258 1.154700538379252 1.154700538379252' 'v 0 0.3660254037844388 1.366025403784439' \
        'f 4 3 7 6' 'f 1 2 3 4' 'f 1 4 6 5' 'f 5 6 7 8' 'f 2 8 7 3' 'f 1 5 8 2' >"$dir/constant/triSurface/block.obj"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
        'geometry { block { type triSurfaceMesh; file "block.obj"; } }' \
        'domain { min (-2 -1 -1); max (1 2 2); cellSize 0.15; }' \
        'locationInMesh (-0.3 0.6 0.6);' \
        'refinement { surfaces { block { level (2 2); faceZone block; } } resolveFeatureAngle 30; nCellsBetweenLevels 1; }' \
        'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL rotatedZone: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir/log.checkMesh" | head -1)"
    grep -q "merged across the surface" "$dir/log.mesh" || res="no cell merged across the zone"
    local un
    un=$(grep -oE "[0-9]+ wall faces without a partner" "$dir/log.mesh" | grep -oE "^[0-9]+" | head -1)
    [ "${un:-0}" -le 8 ] || res="$un zone faces without a partner (want <= 8)"
    if [ "$res" = ok ]; then echo "ok   rotatedZone (${un:-0} small zone faces without a partner)"; else echo "FAIL rotatedZone: $res"; fail=1; fi
}
rotated_zone_check

# curvatureLevel and limits: a sphere of radius 0.3 at level (0 0) with
# curvatureLevel (2 0 4 -1) on cubes of 0.5 needs level
# ceil(log2(0.5 * 2 / 0.3)) = 2; a limit box over x < 0 holds that half's
# triangles at level 0. Mesh OK, and more cells than without curvature.
curvature_check() {
    local dir="$WORK/curvature" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    for v in plain curv; do
        local c=""
        [ $v = curv ] && c=' curvatureLevel (2 0 4 -1);'
        local l=""
        [ $v = curv ] && l=' limits { left { mode inside; level 0; } }'
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }' \
            'geometry { ball { type sphere; origin (0.013 0.007 -0.004); radius 0.3; } left { type box; min (-2 -2 -2); max (0 2 2); } }' \
            'domain { min (-1 -1 -1); max (1 1 1); cellSize 0.5; }' \
            'locationInMesh (0.8 0.81 0.82);' \
            "refinement { surfaces { ball { level (0 0);$c } }$l resolveFeatureAngle 30; nCellsBetweenLevels 1; }" \
            'cutCells true;' >"$dir/system/polyHexcoreMeshDict"
        rm -rf "$dir/constant/polyMesh"
        (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh.$v 2>&1) || { echo "FAIL curvature: vela failed ($v): $(grep -A1 FATAL "$dir/log.mesh.$v" | tail -1)"; fail=1; return; }
    done
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed"
    grep -qE "curvatureLevel raises [1-9][0-9]* of [0-9]+ triangles, up to level 2$" "$dir/log.mesh.curv" || res="curvature level not 2: $(grep curvatureLevel "$dir/log.mesh.curv")"
    grep -qE "Refinement limit left: [1-9][0-9]* surface triangles held to level 0" "$dir/log.mesh.curv" || res="limit box not applied"
    local a b
    a=$(sed -n 's/^Mesh: \([0-9]*\) cells.*/\1/p' "$dir/log.mesh.plain")
    b=$(sed -n 's/^Mesh: \([0-9]*\) cells.*/\1/p' "$dir/log.mesh.curv")
    [ "${b:-0}" -gt "${a:-0}" ] || res="curvature did not refine ($a -> $b cells)"
    if [ "$res" = ok ]; then echo "ok   curvature ($a -> $b cells)"; else echo "FAIL curvature: $res"; fail=1; fi
}
curvature_check

# snapOff2D: a snappyHexMeshDict with snap false on a one-cell-thick slab
# whose front and back are empty (cylinder2D-style). The translation keeps
# the sides empty and writes the staircase core (cutCells false), as
# snappyHexMesh's castellated mesh: OpenFOAM's 2-D checks pass.
snap_off_check() {
    local dir="$WORK/snapOff2D" res=ok
    rm -rf "$dir" && mkdir -p "$dir/system" "$dir/constant/triSurface"
    cp "$WORK/regionShapes/system/controlDict" "$WORK/regionShapes/system/fvSchemes" "$WORK/regionShapes/system/fvSolution" "$dir/system/"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }' \
        'vertices ((-1 -1 -0.05) (1 -1 -0.05) (1 1 -0.05) (-1 1 -0.05) (-1 -1 0.05) (1 -1 0.05) (1 1 0.05) (-1 1 0.05));' \
        'blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));' \
        'boundary ( sides { type patch; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }' \
        '  frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); } );' >"$dir/system/blockMeshDict"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }' \
        'castellatedMesh true; snap false; addLayers false;' \
        'geometry { cyl { type cylinder; point1 (0.01 0.02 -0.05); point2 (0.01 0.02 0.05); radius 0.33; } }' \
        'castellatedMeshControls { maxLocalCells 100000; maxGlobalCells 1000000; minRefinementCells 0; nCellsBetweenLevels 1;' \
        '  features (); refinementSurfaces { cyl { level (0 0); patchInfo { type wall; } } } resolveFeatureAngle 30;' \
        '  refinementRegions { } locationInMesh (-0.9 -0.85 0); allowFreeStandingZoneFaces true; }' \
        'snapControls { nSmoothPatch 3; tolerance 2; nSolveIter 30; nRelaxIter 5; }' \
        'addLayersControls { layers { } relativeSizes true; expansionRatio 1; finalLayerThickness 0.3; minThickness 0.1; }' \
        'meshQualityControls { }' 'mergeTolerance 1e-6;' >"$dir/system/snappyHexMeshDict"
    (cd "$dir" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1) || { echo "FAIL snapOff2D: blockMesh failed"; fail=1; return; }
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh -writeDict system/translated >log.translate 2>&1) || res="translation failed"
    grep -q "^cutCells false;" "$dir/system/translated" || res="snap false not translated to cutCells false"
    grep -q "frontAndBack; type empty;" "$dir/system/translated" || res="empty sides not kept"
    (cd "$dir" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || { echo "FAIL snapOff2D: vela failed: $(grep -A1 FATAL "$dir/log.mesh" | tail -1)"; fail=1; return; }
    (cd "$dir" && checkMesh >log.checkMesh 2>&1) || true
    grep -q "^Mesh OK\." "$dir/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir/log.checkMesh" | head -1)"
    grep -q "All edges aligned with or perpendicular to non-empty directions" "$dir/log.checkMesh" || res="mesh not 2-D"
    if [ "$res" = ok ]; then echo "ok   snapOff2D"; else echo "FAIL snapOff2D: $res"; fail=1; fi
    # Cut cells in 2-D (snap on): a merged cell must keep one face on each
    # empty side (cylinder2D left two, so checkMesh called it not 2-D).
    local dir2="$WORK/cut2D"
    rm -rf "$dir2" && cp -r "$dir" "$dir2" && rm -rf "$dir2/constant/polyMesh" "$dir2/system/translated"
    sed -i 's/snap false;/snap true;/; s/(20 20 1)/(41 37 1)/' "$dir2/system/snappyHexMeshDict" "$dir2/system/blockMeshDict"
    res=ok
    (cd "$dir2" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$dir2/log.mesh" | tail -1)"
    if [ "$res" = ok ]; then
        (cd "$dir2" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$dir2/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir2/log.checkMesh" | head -1)"
        grep -q "not 1D or 2D" "$dir2/log.checkMesh" && res="mesh not 2-D (two faces of one cell on an empty side)"
    fi
    if [ "$res" = ok ]; then echo "ok   cut2D"; else echo "FAIL cut2D: $res"; fail=1; fi
    # Several locationsInMesh in 2-D (a multi-region mesh): both regions are
    # kept as cell zones, with the face zone between them, and the mesh
    # stays 2-D.
    local dir3="$WORK/multiRegion2D"
    rm -rf "$dir3" && cp -r "$dir2" "$dir3" && rm -rf "$dir3/constant/polyMesh"
    sed -i 's/locationInMesh (-0.9 -0.85 0);/locationsInMesh (((-0.9 -0.85 0) fluid) ((0.01 0.02 0) solid));/' "$dir3/system/snappyHexMeshDict"
    res=ok
    (cd "$dir3" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$dir3/log.mesh" | tail -1)"
    if [ "$res" = ok ]; then
        grep -qE "^Region fluid: [1-9][0-9]* cells" "$dir3/log.mesh" || res="no fluid cells"
        grep -qE "^Region solid: [1-9][0-9]* cells" "$dir3/log.mesh" || res="no solid cells"
        grep -qE "^Region faces fluid_to_solid: [1-9]" "$dir3/log.mesh" || res="no fluid_to_solid faces"
        (cd "$dir3" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$dir3/log.checkMesh" || res="checkMesh failed: $(grep '\*\*\*' "$dir3/log.checkMesh" | head -1)"
        grep -q "not 1D or 2D" "$dir3/log.checkMesh" && res="mesh not 2-D"
    fi
    if [ "$res" = ok ]; then echo "ok   multiRegion2D"; else echo "FAIL multiRegion2D: $res"; fail=1; fi
}
snap_off_check

# fromSnappy: an OpenFOAM tutorial's own snappyHexMeshDict (flange: a
# blockMesh background, features, a refinement sphere, layers off) drives
# polyHexcoreMesh with no polyHexcoreMeshDict (the inside of the flange).
# The mesh must pass checkMesh, keep the surface's patch names, use the
# sphere, report the settings it cannot use (features) as notices, and
# equal the mesh from the dictionary that
# -writeDict writes. Must-fail control: castellatedMesh false is refused.
FL=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -f "$d/mesh/snappyHexMesh/flange/system/snappyHexMeshDict" ] && [ -f "$d/resources/geometry/flange.stl.gz" ] && { FL=$d; break; }
done
if [ -z "$FL" ]; then echo "FAIL fromSnappy: flange tutorial not found (set FOAM_TUTORIALS)"; fail=1; else
    rm -rf "$WORK/fromSnappy" "$WORK/fromSnappyDict"
    cp -r "$FL/mesh/snappyHexMesh/flange" "$WORK/fromSnappy"
    mkdir -p "$WORK/fromSnappy/constant/triSurface"
    cp "$FL/resources/geometry/flange.stl.gz" "$WORK/fromSnappy/constant/triSurface/"
    res=ok
    (cd "$WORK/fromSnappy" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1 && true) || res="blockMesh failed"
    cp -r "$WORK/fromSnappy" "$WORK/fromSnappyDict"
    if [ $res = ok ]; then
        (cd "$WORK/fromSnappy" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$WORK/fromSnappy/log.mesh" | tail -1)"
    fi
    if [ "$res" = ok ]; then
        grep -q "No system/polyHexcoreMeshDict: reading system/snappyHexMeshDict" "$WORK/fromSnappy/log.mesh" || res="did not say it read snappyHexMeshDict"
        grep -q "Refinement region refineHole: inside, level 3" "$WORK/fromSnappy/log.mesh" || res="the refinement sphere was not used"
        grep -q "notice \[ignored\].*castellatedMeshControls/features" "$WORK/fromSnappy/log.mesh" || res="no notice for features"
    fi
    if [ "$res" = ok ]; then
        (cd "$WORK/fromSnappy" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$WORK/fromSnappy/log.checkMesh" || res="checkMesh: $(grep -m1 '\*\*\*' "$WORK/fromSnappy/log.checkMesh" | tr -s ' ')"
        grep -qE '^ {4}flange_patch[0-9]+ *$' "$WORK/fromSnappy/constant/polyMesh/boundary" || res="the flange's patches are missing"
    fi
    if [ "$res" = ok ]; then
        (cd "$WORK/fromSnappyDict" && "$BUILD/vela" polyHexcoreMesh -writeDict system/polyHexcoreMeshDict >log.dict 2>&1 &&
            "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="-writeDict or the written dictionary failed"
        for f in points faces owner neighbour boundary; do
            cmp -s "$WORK/fromSnappy/constant/polyMesh/$f" "$WORK/fromSnappyDict/constant/polyMesh/$f" || res="the written dictionary gives a different mesh ($f)"
        done
    fi
    if [ "$res" = ok ]; then echo "ok   fromSnappy"; else echo "FAIL fromSnappy: $res"; fail=1; fi
    rm -rf "$WORK/fromSnappyOff" && cp -r "$WORK/fromSnappyDict" "$WORK/fromSnappyOff" && rm -f "$WORK/fromSnappyOff/system/polyHexcoreMeshDict"
    sed -i 's/^castellatedMesh .*/castellatedMesh false;/' "$WORK/fromSnappyOff/system/snappyHexMeshDict"
    rc=0; (cd "$WORK/fromSnappyOff" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || rc=$?
    if [ $rc = 2 ] && grep -q "castellatedMesh false" "$WORK/fromSnappyOff/log.mesh"; then
        echo "ok   control_fromSnappyCastellatedOff (must-fail control refused as it should)"
    else
        echo "FAIL control_fromSnappyCastellatedOff: exit $rc"; fail=1
    fi
fi

# Several locationsInMesh (snappyMultiRegionHeater, read from its
# snappyHexMeshDict): one cell zone per location and one face zone per
# pair of regions, as snappyHexMesh makes them for splitMeshRegions
# -cellZones. The heater, both solids and the top air must have
# snappyHexMesh's cell counts (640, 1040, 1040, 3300 at this resolution),
# and checkMesh must pass. Must-fail control: two locations in one region
# are refused.
MR=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    [ -n "$d" ] && [ -f "$d/heatTransfer/chtMultiRegionFoam/snappyMultiRegionHeater/system/snappyHexMeshDict" ] && { MR=$d; break; }
done
if [ -z "$MR" ]; then echo "FAIL multiRegion: snappyMultiRegionHeater tutorial not found (set FOAM_TUTORIALS)"; fail=1; else
    rm -rf "$WORK/multiRegion" && cp -r "$MR/heatTransfer/chtMultiRegionFoam/snappyMultiRegionHeater" "$WORK/multiRegion"
    res=ok
    (cd "$WORK/multiRegion" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1) || res="blockMesh failed"
    cp -r "$WORK/multiRegion" "$WORK/multiRegionSame"
    if [ $res = ok ]; then
        (cd "$WORK/multiRegion" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || res="vela failed: $(grep -A1 FATAL "$WORK/multiRegion/log.mesh" | tail -1)"
    fi
    if [ $res = ok ]; then
        for want in "heater: 640" "rightSolid: 1040" "leftSolid: 1040" "topAir: 3300"; do
            grep -q "^Region $want cells" "$WORK/multiRegion/log.mesh" || res="region $want cells expected, got: $(grep '^Region [a-zA-Z]*:' "$WORK/multiRegion/log.mesh" | tr '\n' ' ')"
        done
        n=$(grep -c "^Region faces .*_to_" "$WORK/multiRegion/log.mesh")
        [ "$n" = 8 ] || res="$n interface zones (expected 8)"
        for z in heater rightSolid leftSolid topAir bottomAir; do
            grep -qE "^$z\s*$" "$WORK/multiRegion/constant/polyMesh/cellZones" || res="cellZone $z missing"
        done
        grep -qE "^heater_to_topAir\s*$" "$WORK/multiRegion/constant/polyMesh/faceZones" || res="faceZone heater_to_topAir missing"
    fi
    if [ $res = ok ]; then
        (cd "$WORK/multiRegion" && checkMesh >log.checkMesh 2>&1) || true
        grep -q "^Mesh OK\." "$WORK/multiRegion/log.checkMesh" || res="checkMesh: $(grep -m1 '\*\*\*' "$WORK/multiRegion/log.checkMesh" | tr -s ' ')"
    fi
    if [ "$res" = ok ]; then echo "ok   multiRegion"; else echo "FAIL multiRegion: $res"; fail=1; fi
    sed -i 's/((-0.05  0.005  0.005) leftSolid)/((0.06  0.005  0.005) leftSolid)/' "$WORK/multiRegionSame/system/snappyHexMeshDict"
    rc=0; (cd "$WORK/multiRegionSame" && "$BUILD/vela" polyHexcoreMesh >log.mesh 2>&1) || rc=$?
    if [ $rc != 0 ] && grep -q "are in the same region" "$WORK/multiRegionSame/log.mesh"; then
        echo "ok   control_multiRegionSameRegion (must-fail control refused as it should)"
    else
        echo "FAIL control_multiRegionSameRegion: exit $rc"; fail=1
    fi
fi

if [ $fail = 0 ]; then echo "== all polyHexcoreMesh checks passed"; else echo "== polyHexcoreMesh checks FAILED"; fi
exit $fail
