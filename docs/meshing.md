# Meshing

VelaCFD's own meshers. They come after the OpenFOAM meshing utilities
(`blockMesh`, `snappyHexMesh`, `polyDualMesh`, ...), which Vela runs with
the same output as OpenFOAM v1912. The meshers here have no OpenFOAM
equivalent; they are judged by mesh quality and by the solutions computed
on their meshes.

## Poly-hexcore mesher

Settings by kind of geometry, a starter dictionary and the measured
accuracy: [poly-hexcore-guide.md](poly-hexcore-guide.md). This section is
the full reference.

Status: experimental. Stages 1 to 3 and a first layer stage run on the host
(`vela polyHexcoreMesh`, dictionary `system/polyHexcoreMeshDict`); quality
fixes and the GPU paths are still to come. What is implemented:

- the octree core with surface and region levels, `nCellsBetweenLevels`
  buffer layers and 2:1 balance, written as a conformal polyMesh (a face
  with hanging points is one polygon);
- cut cells: lattice points are classed fluid or solid from
  `locationInMesh` and the parity of surface crossings along cube edges;
  points closer to the surface than `snapFraction` of an edge move onto it,
  so no sliver is cut off; each cube face keeps its fluid part, and the
  wall polygons close each cut cell (one cell per connected fluid part);
- agglomeration of cut pieces under `minVolumeFraction` of their cube, or
  inverted, into the neighbour across the largest face; two faces left
  between the same pair of cells are joined, or the cells merged;
- prism layers (`addLayers true`), grown from the surface (the default
  with cut cells, `layerMethod surface`): the layered triangles of the input
  surface are moved into the fluid by the total layer thickness (the
  offset surface, see "Prism layers from the surface" below), the core and
  its cut cells are meshed against the offset surface, and each wall point
  then drops back onto the real surface (the closest point on the offset
  triangles, mapped by its barycentric weights onto the same input
  triangle). The gap is filled by `nSurfaceLayers` prisms per wall face,
  thinnest at the wall, so the cells next to the wall keep the shape they
  were meshed with. A wall face gets layer cells only when all its points
  have a column; its neighbours step over the layer end. A column that
  makes a bad cell (inverted face pyramid, new inverted face tet, face over
  `maxNonOrtho`, volume ratio over `maxVolumeRatio`) goes: its point stays
  on the real surface and the cell above grows down to it, or, if that
  cell is bad too, the point goes back to the offset surface.
  `layerMethod cells` (and always with `cutCells false`) grows the layers
  out of the mesh instead: wall points move into the fluid and the cells
  next to the wall shrink; thicknesses halve where cells go bad.
  Results (3 layers, `finalLayerThickness 0.3`, `expansionRatio 1.2`):
  sphere 100% of the wall faces layered (61% with `layerMethod cells`).
  motorBike: 61% of the wall faces without thin sheets, 474k cells in 42 s;
  OpenFOAM simpleFoam runs 100 iterations stably and velaSimple k-omega SST
  300 (Cd 0.427 over the last 50 iterations; the same mesh without
  layers 0.427; before thin sheets were kept, 0.455 and 0.438, see "Thin
  sheets" below). With `layerMethod cells` 2 or 3 layers diverge on motorBike;
  1 layer runs (48% of the wall faces, Cd 0.429; snappyHexMesh tutorial
  mesh 0.414). Tapered (wedge) layer ends, `mixedFaceLayers 1`, still
  make OpenFOAM diverge with either method.

The dictionary keys read so far: `geometry` (`triSurfaceMesh` OBJ/STL/VTK;
`box`, `sphere`, `cylinder` (or `searchableBox`, `searchableSphere`,
`searchableCylinder`) and `searchableSurfaceCollection` of those, scaled
and placed by `transform { origin e1 e3 }`, with OpenFOAM's region names
(`mergeSubRegions true`: one per instance, `<instance>_<index>`, e.g.
`twoFridgeFreezers_seal_0`; otherwise `<instance>_region0`): walls,
triangulated to a third of the finest cube, when listed under refinement
surfaces; a box otherwise is a refinement region), `domain { min max cellSize patches { zMin { name ground; type wall; } } }` (cellSize h, or (hx hy hz)
for box-shaped cells: meshed as cubes in coordinates stretched per axis and
stretched back; layer thicknesses are then relative to the cell's extent
along the wall normal), `locationInMesh`, surfaces `{ type triSurfaceMesh;
file <name>; regions { <region> { name <patch>; } } }` as in
snappyHexMesh,
`refinement { surfaces regions limits resolveFeatureAngle nCellsBetweenLevels surfaceMarking curvatureNeighbours }`
(surfaceMarking `crossed`, the default: a surface refines the cubes it crosses; `centreLines`: also
both cubes of every face whose centre-to-centre line it crosses, as snappyHexMesh, which the
snappyHexMeshDict reader sets; a cube whose surface normals differ by more than
resolveFeatureAngle goes to the surface's finest level, and with `curvatureNeighbours true`,
which the reader also sets, so do two neighbouring cubes whose surface normals differ by
that much, as snappyHexMesh's curvature test: a surface curving gently over a few cubes then
gets its finest level too. On the propeller tutorial this puts the blades' inner half at
level 5 as snappyHexMesh does, for 2% more cells)
(a surface may add `curvatureLevel (n start max ignore)`, as snappyHexMesh:
its cubes are refined until n of them span the surface's radius of
curvature, up to level max, radii below a cube of level ignore not counted
(-1: all) and points on sharp edges (past resolveFeatureAngle) left to the
surface's level; `limits { <box> { mode inside|outside; level l; } }` holds
the surface triangles inside, or outside, the box to level l;
a region may add `gapLevel (n min max)` and `gapMode mixed|inside|outside`:
cubes of level min up to max are split until a gap between facing walls
holds n cubes, measured from the surface across to the facing one as
snappyHexMesh's small-gap refinement; a max above 12 means 12;
`thinRefinement { levels 2; minLostFraction 0.1; }` refines where the cut lost surface, below;
`edgeRefinement { levels 1; angle 30; }` refines the cubes where a wall face came out turned more than
`angle` from the surface under it, a sharp edge cut across, and redoes the cut, `levels` times;
`skewRefinement { levels 4; }` refines the cubes next to cells left with a skewed face (checkMesh's
skewness above 4, mostly parts smaller than the cubes) and redoes the cut, up to `levels` times;
off by default, and the mesher prints a note naming it when the finished mesh has such faces),
and `cutCells` (true), `collapseSkewedEdges` (true: faces left skewed have their short edges collapsed
where no face around gets more skewed or non-orthogonal; box sides and zone surfaces keep their points), `snapFraction` (0.3), `minVolumeFraction` (0.2),
`crossingClamp` (0.02), `sheetEdgeExtension` (0.5) at the top level; `addLayers` (false),
`layers { <surface, patch or quoted patch regex> { nSurfaceLayers n; } }` (one n for all) and
`layerControls { layerMethod surface; expansionRatio 1.2;
finalLayerThickness 0.3; minThickness 0.05; nSmoothThickness 10;
maxEdgeFraction 0.5; maxNonOrtho 70; maxVolumeRatio 1000; minFaceWeight 0;
mixedFaceLayers 0; featureAngle 60; convexFeatureAngle 60; maxGapFraction 0.4;
nSmoothNormals 3; maxSlope 0.25; mitreEdges false; mitreAngle 30; slidePatches (); }` (featureAngle to mitreAngle: the offset surface; mitreEdges: below, with convexFeatureAngle 120 and sharpEdgeAngle 45 unless set;
slidePatches: box sides that layers slide along, for meshes one cell thick). The
Inputs section below is the full design.

No domain box: `domain { cellSize h; }` without `min`/`max` takes the
surfaces' bounding box grown by 1.5 cells, for a mesh inside the surfaces
(foamyHexMesh's blob and flange: Mesh OK, volume within 0.15% and 0.04%
of the STL's at levels (2 3) and (1 2)).

Tutorials poly-hexcore does not mesh: annularCombustorTurbine's sector
sides are a rotational cyclic pair (createPatch runs before
snappyHexMesh), and the cut cannot keep two rotated sides' faces matched
on a cube lattice; addLayersToFaceZone only adds layers to an existing
blockMesh mesh (castellatedMesh false), which is snappyHexMesh's job, not
a mesher's.

Background meshes of any shape: `domain { background true; cellSize h;
level (a b); }` meshes inside the mesh already in `constant/polyMesh` (as
blockMesh makes it for snappyHexMesh) instead of a box: its boundary faces
become a surface (fan triangles) whose patches keep their names and types,
refined to `level` (default (0 0)); the box is its bounding box grown by
0.6 of a cell, and the box sides, outside it, go. Patches of other types
than patch, wall and symmetry(Plane) are refused (cyclics would need
matching cuts on both sides). The cut rounds the mesh's sharp edges and
corners as it does a wall's: a turned 2 m block meshed at 12.5 cm keeps
99.3% of its volume, the curved squareBend duct 99.9%. Block cell zones
are not carried over.

Zone surfaces: `refinement { surfaces { <name> { level (a b); faceZone
<fz>; cellZone <cz>; cellZoneInside inside; faceType internal; } } }`
(snappyHexMesh's keys) makes a surface a zone instead of a wall, for MRF,
porous zones, AMI and the like. It is meshed as a thin sheet (below),
then the two walls on each of its faces are joined into one internal
face. On a closed surface the cell zone is the cells whose centre it
encloses (`cellZoneInside inside`), or the rest (`outside`), or the side
holding `insidePoint` (`cellZoneInside insidePoint; insidePoint (x y z);`).
An open surface (a membrane across a pipe, an AMI cylinder ending on the
walls) needs `insidePoint`: the cell zone is then the cells reached from
it without crossing the surface, which with the walls must close it off
(else it is refused). The face zone is the zone surface's faces, oriented
along its normals (out of the inside); cube faces lying on the surface
(as where a flat surface snaps onto a cell-face plane) belong to it too.
`faceType baffle` then makes each zone face two walls, `<patch>` on the
inside cell and `<patch>_slave` on the other, copies of each other, of
the surface's patchInfo type (wall by default), both in the face zone;
`faceType boundary` (for AMI) also gives the two sides their own points.
A zone inside another (relativeMotion's dualWing inside its rotor): each
cell is in one zone, the inner one. Walls left without a partner that lie
on another surface, as where an AMI cylinder ends on the inlets, take that
surface's patch. Gate checks: a sphere zone holds the wall sphere's
volume (to 1e-6), with insidePoint inside and outside, as baffles and
boundaries, nested in a second sphere zone, and an open sheet across the
box (exact volume). Against snappyHexMesh, the cell zone's share of the
domain: membrane 24.37% (snappy 24.41%), annularThermalMixer 21.99%
(21.97%); relativeMotion's rotor zone is the exact cylinder's to six
digits. Limits: along a sharp zone edge (a cylinder's rim) the cut leaves
some cubes whole, so there the face zone steps along cell faces (3% of an
MRF cylinder's zone faces at three levels), and checkMesh may report its
edges there as shared by more than two zone faces; baffle and boundary
zones need a surface of one region; no prism layers on zone surfaces.
Surfaces' `patchInfo { type patch; inGroups (inlet); }` (and per
region) sets their patches' types and groups, as in snappyHexMesh. Faces
on the domain box's sides that lie on a surface (an inlet given on the
block's side), or that snapping moved onto one, take that surface's patch,
and box-side patches left without faces are dropped, so a snappyHexMesh
case's 0/ files fit.

Sharp edges (`sharpEdgeAngle`, default 45 degrees; 0 turns it off):
triangle edges where the surface turns by more than that angle, or where
two patches meet, are kept in the cut. Where such an edge crosses a cube
face, the face's chord between the two crossings is bent through the
point where the edge crosses, on both cubes of the face; the wall in the
cube is then split along the edge into one face on each side, where the
cell stays convex across it. Around a convex solid corner (a box's
vertical edge inside a cube) the fluid cell is reflex there, and one
cell with a wall bent across the edge acts as a chamfer up to a cube
wide; instead, where the edge crosses two opposite faces of the cube, the
runs on both faces are split from the edge's point to the face's corner
opposite the solid one (both cubes of each face split it the same way),
and the cube becomes two convex cells, each with a flat wall, joined by
the quad between the edge and that cube edge. A cube split this way next
to a cell that ends up with a skewed face (a thin half merged into a long
cell) is left whole on a retry. On a 28 m box at 16 cubes across, this
took the drag's spread over four positions on the lattice from ±4% to
±0.9% (48.1-49.0 kN, snappyHexMesh 48.1-48.4 kN), one level finer from
46.5 to 49.6 kN (snappyHexMesh 49.4), and windAroundBuildings from 856k
to 886k N (snappyHexMesh 893k). It is on wherever sharp edges
are (`sharpEdgeAngle` > 0, the default without surface layers or with mitred corners). A lattice point snapped onto the surface beside a sharp corner,
whose crossings lie on two faces of the corner (a box's roof and side),
moves onto the corner itself rather than to the mean of the crossings,
which lies on neither and tilted the walls next to it across the corner.
On a 28 m box this took the slanted wall area next to the roof from
about 100 m² to almost none where the roof lies on a cube plane, and
narrowed the drag's dependence on where the box sits on the lattice
(windAroundBuildings 852k to 856k N). Zone surfaces get the same
treatment on both sides, but their points keep the mean. With layers
grown from the surface (`layerMethod surface`) the option is off by
default. Set explicitly, it keeps only the edges where the solid is
concave, because where it is convex the bent wall keeps the layer columns
from forming (the gate's cube fell from 99% to 75% coverage). Even so, on
motorBike it raised Cd from 0.425 to 0.444 (snappyHexMesh: 0.414) and the
skewed faces from 2 to 6.

Surface points lying on a side of the domain box (an inlet given on the
block's side) are moved just outside it before the lattice shift, so
walls ending there reach the side.

After meshing, the area of every surface patch is compared with its
triangles' area inside the mesh's bounding box; the five patches furthest
short (more than 10%) are named in a warning. Thin parts and edges
smaller than the cells are what is lost: refine there.

Solver checks (2026-12-23), against snappyHexMesh:

- membrane (cell and face zones): inlet and outlet areas within 1% of the
  STL. Where the open membrane ends on the pipe and sleeve walls, the cut
  can leave a cell on both sides of its end; faces between a cell zone's
  cells and the rest that the surface missed therefore join its face zone
  (membrane 7.70 against the STL's 7.53, a few faces stepping along the
  cells). Sleeve outlet 2.64 kg/s against snappyHexMesh's 2.67, pipe outlet
  0.54 against 0.52.
- rotatingFanInRoom (rotating AMI zone): a closed zone's cells are found
  by flooding from the cells on either side of its joined faces (each
  connected region taking the side most of its centres are on), not by a
  test of each cell centre, so its faces are exactly the surface's. At the
  cylinder's rims the zone's walls bend through the rim instead of being
  split there (a split leaves cells with inverted face pyramids on the
  reflex side), so the rims' tiny faces are gone and the run needs no
  `lowWeightCorrection` (tutorial mesh: 0.5 s; level 3: 0.1 s, both meshers).
  Fan torque over 0.05-0.1 s: tutorial levels (2) poly-hexcore -0.476 N m
  against snappyHexMesh's -0.592 (the thin blades come out 15% short of the
  STL's area, snappyHexMesh 10%); the tutorial's suggested level 3,
  -0.667 against -0.656 (+1.7%; blade area 5% short, snappyHexMesh 10%).
  Poly-hexcore needs the finer level on the blades. (13.5% of the STL's
  blade area is inside the hub, see Overlapping parts below; leaving it out,
  the tutorial-level blades are 11% short. The level 3 torque did not
  change with that fix: -0.667.)

Analytic cylinders are sampled only where they can reach the domain box
(their caps cut to two cells beyond it), along their axis at the cell
size there, so a 20 m cylinder through a 0.1 m thick 2-D domain is not
sampled along its whole length (3.6M triangles before, 64k now).

Overlapping parts: a surface made of closed parts pushed into each other
(rotatingFanInRoom's four box blades sunk into the hub) has regions
inside two parts. Flipping inside/outside on every crossing would make
those fluid, so crossings of a closed part (every edge used twice) count
in and out instead, oriented by the part's signed volume: a lattice point
is fluid only when it is inside no part and has crossed open surfaces an
even number of times. Open parts, sheets and zones still flip the parity.
The area check leaves out triangles whose centre is inside another closed
part (13.5% of the fan's STL area is inside the hub); a part around
locationInMesh (the room) holds the fluid and does not count. Fan, level
3: blade walls 1.056 m2 before (about 0.07 m2 of them around fluid cells
inside the hub), 0.981 m2 now, against about 0.96 m2 of wetted STL area.

Thin-part refinement: a part thinner than its cubes (gap_detection's 20 mm
plates in 25 mm cubes), or a slot narrower than them, can lose a whole
side in the cut: no lattice point falls inside it, so nothing marks it as
solid or fluid. After the cut, the surface is sampled about half a cube
apart; a sample next to the fluid (an uncut kept cube beside its cube)
with no wall within half a cube counts as lost if another part of the
surface faces it across within a cube (a plate or slot thinner than the
cubes). Walls lost for other reasons are left alone: leakDetection's bike
has a hole, so its rider, seats and tank fill with fluid and lose 72-92%
of their walls, and refining those bodies (as the first version did) took
the mesh from 477k to 1.07M cells with 612 skewed faces. A patch that lost
more than `minLostFraction` (0.1) of its area this way gets a warning,
and with `refinement { thinRefinement { levels 2; } }` the cubes of its
lost samples are split that many times (only the 2:1 balance around them,
not nCellsBetweenLevels) and the cut is redone once. Zero-thickness
sheets are left out (their free edges are extended instead). It meshes
gap_detection's plates (6.7k cells with 32% of the surface lost and a
third of the solid counted as fluid; 15.5k cells, Mesh OK). It is off by
default: on across the tutorial survey it changes three cases, gap_detection
(fixed), leakDetection (2 to 20 skewed faces) and interFoam's motorBike
(Mesh OK to 3 skewed faces); simpleFoam's motorBike loses almost no wall
area (its thin parts are double-sided sheets), so it is unchanged. The
check alone costs little.

Open surfaces: a connected part of a surface with free edges (edges of one
triangle) that lie inside the domain and on no other surface, and whose
free edges are long against its size (free length at least the square root
of its area), cannot bound the fluid: fluid reaches both of its sides
around those edges. It is meshed as a baffle, a thin sheet whose reversed
copy keeps the same patch, as snappyHexMesh does (opposite_walls' plates,
the end of injectorPipe's air pipe inside the main pipe). A part whose free
edges all lie on the domain's sides or on other surfaces (terrain, an inlet
disc meeting a pipe wall) still bounds the fluid, and so does a nearly
closed body with a small gap in its triangulation (motorBike's parts, see
below). A sheet joined to a body along edges shared by three or more
triangles (cpuCabinet's fan shroud on the cabinet wall) is a part of its
own here, so it becomes a baffle without the body. The
area check counts a baffle's area once, as it may be wetted on one side
only, and leaves out triangles lying on the domain's sides (a car's bottom
on the ground is wetted by nothing).

Surface repair (CAD exports): on reading, corners closer than 1e-6 of the
surface's size are merged (float32 STL round-off, solids exported one by
one), triangles that collapse are dropped, and a corner lying on another
triangle's free edge (a T-junction, one side of a seam split finer) splits
that edge, so the surface is watertight where it was meant to be. The log
says how much was repaired.

Holes in closed bodies: a free-edge loop inside the domain and on no other
surface, whose rim triangles face roughly the way the loop does (at least
0.3 on average: the hole continues the surface around it), is closed with
a fan of triangles when the part's holes are short against its size
(total length below the square root of its area). Without this the
inside/outside test leaks through the hole and the whole body vanishes
(sphere_gapClosure, motorBike_leakDetection's rider). Loops on the domain's
sides or on another surface stay open (tyres cut flat on the ground), and
so does the open end of a duct (walls along the loop's normal: a fan
shroud). The log reports `Gaps closed: N holes`. Bigger holes make the part
a baffle, wetted inside and out.

Robustness check (2026-12-24): 37 surfaces that no tutorial meshes
with poly-hexcore (v1912 and v2412 tutorial geometry such as NACA4412,
bendJunction, cpuCabinet, rigidBodyHull, sphere_with_hole, plus a sphere
with flipped, duplicated, inverted, unwelded, overlapping, cracked, holed
and T-junction triangles): all mesh; the ones short of area are parts
thinner than their cells (fsi-bridge1's 1 cm girder plates, the hull's
propeller at the hull's cell size), which the area warning names.

Thin sheets: a zero-thickness part given as a surface and its reversed
copy (coincident triangles with opposite normals, as motorBike's fairing,
windshield, mud guards and brake disk, regions `X` and `X-shadow`) is
meshed with fluid on both sides. The sheet takes no part in the
inside/outside parity; every cube edge it crosses once (between two fluid
points) gets a crossing point, a cube face with two of them is cut along
the chord between them, and the chords of a cube that close into loops
separate its fluid into one cell per side, each with a wall face. The
cell on the side a triangle's normal points to takes that triangle's
patch. Lattice points whose sheet crossings are close (as `snapFraction`)
move onto the sheet, so no slivers are cut off. Sheet patches get no prism
layers. The cubes the sheet's free edge ends in keep one cell and no wall,
so a rim up to one cube wide would be lost (a curved test plate about 17
cubes across kept 87% of its area). To make up for it the sheets are
extended past their free edges, in their own plane, by
`sheetEdgeExtension` (0.5) of the edge's finest cube; the plate now keeps
98.5%. Before this, these parts mostly vanished:
motorBike kept 8.4 m² of its 12.1 m² of wall (snappyHexMesh 11.2 m²), and
its drag was too high, because the air passed through the fairing (with the
parts removed snappyHexMesh's mesh gives Cd 0.494 instead of 0.414). Now
10.9 m² are kept and Cd drops to 0.427, with 3 prism layers or without
(snappyHexMesh 0.414, 3% lower), and 0.422 with the edge extension. One
level finer (surface level (6 7)) poly-hexcore gives 0.404 and
snappyHexMesh 0.413: without wall layers snappyHexMesh is mesh-converged
at the tutorial's levels and poly-hexcore is not. With 3 wall layers
poly-hexcore comes within 1% at the tutorial's levels (below). The front fairing carries about 3 N
more pressure drag than on snappyHexMesh's mesh at both levels, with or
without the extension; that difference is not explained. In practice,
add wall layers, or give poly-hexcore one surface level more than a snappyHexMesh mesh of the
same body to reach the same accuracy (it meshes much faster: 140 s
against 19 min at level (6 7) on motorBike); see "Matching
snappyHexMesh's accuracy" below for the cheapest setting. A copy that is not exactly coincident
(even 1e-4 apart) is not a sheet and still vanishes.

Cells that still have an inverted face pyramid after the wall faces are
split (cells wrapped around a part thinner than a cube), and cells with
fewer than four faces or not closed (faces joined across a fold), are
dropped, as snappyHexMesh drops cells that fail its checks; their faces
with kept cells become walls (33 cells of 435k on motorBike). A `locationInMesh` in a cube a
surface crosses seeds the mesh from the nearest uncut cube that a straight
segment reaches without crossing a surface.

Survey of the v1912 snappyHexMesh tutorials (dictionaries converted
automatically: geometry, surface, box and gap levels, locationInMesh,
layers with the largest count everywhere; features, zones and other
geometry types left out): of 40 cases (the two foamyHexMesh ones need no
snappy), 38 mesh and none has an inverted face pyramid; 31 pass every
checkMesh test and the other 7 fail only on skewness (the motorBike
variants and one igloo case; 1-13 faces, maximum 4.2-16). A highly skewed wall face (above 4) is joined to an adjacent
wall face of its cell within 45 degrees when that lowers its skewness and
keeps the cell valid; if it stays skewed, its cell merges with the
neighbour that moves the centre over it, when every face of the merged
cell keeps a pyramid of at least a tenth of the cell size (so moving the
wall points for layers cannot invert it). Once the mesh is finished
(after layers, whose point moves skew more wall faces, and in the real
coordinates of box cells) the same two steps run again, measured exactly
as checkMesh does, with joins up to 70 degrees and no margin, and where no
single neighbour gives a valid cell (the merged cell would be concave), with
two neighbours at once. A skewed internal face (a thin prism-layer cell
beside a cut cell) merges its two cells, or either of them with another
neighbour (the layer cell with the cell above it), under the same checks
(adjoint motorBike: 10 skewed faces to 4). motorBike: 249 skewed faces to 2. Surfaces lying exactly on cube planes are moved 1e-9 of a cube off the
lattice. Layers grow on surfaces that run through the domain's sides (2-D
aeroFoil and wingMotion wings: 93% of wall faces). Not meshed:
annularCombustorTurbine (its cylindrical background would need over 1e9
cubes, refused) and addLayersToFaceZone (castellatedMesh false).

Speed and memory on the LES motorBike tutorial (both serial): poly-hexcore 3.63M cells in 206 s with 5.5 GB peak memory;
snappyHexMesh 3.24M cells in 1372 s with 4.6 GB. `VELA_PHC_TIMING=1` prints the time of
each cut-cell stage.

Zone faces near the surface: where a zone meets a wall (propeller's
caps), the cut leaves some faces a little off the zone surface, on the
wall's crossings of the next lattice plane. A face whose points all lie
within a tenth of its size of the zone, between cells on the zone's two
sides, joins the zone too; before, the zone's two sides met there
(propeller: 328 zone faces off the surface, now none). At a closed zone's
sharp rims the two sides can still meet (mixerVesselAMI's rotating
cylinder); the zone then falls back to the cell-centre test, which gives
the right cells but faceZone faces that step round the rims.

Skewed faces on the box's sides: a baffle ending on a side of the domain
box cuts small faces there; they join a neighbouring face of their own
patch like any skewed wall face (opposite_walls now passes checkMesh).

Flow results against snappyHexMesh (2026-12-24, same Vela solver on both
meshes, each tutorial to its normal end):

| Tutorial | Result | snappyHexMesh | poly-hexcore |
|---|---|---|---|
| rotorDisk | rotor lift / drag | 1237 / -130.6 | 1249 / -129.4 (+1.0%, -0.9%) |
| rotorDisk | inlet pressure | 0.2846 | 0.2847 |
| turbineSiting | disk 1 / disk 2 mean Ux (m/s) | 15.48 / 9.74 | 15.34 / 9.39 (-0.9%, -3.6%) |
| injectorPipe | tracer through planes 0.25 / 0.45 / 0.55 | 5.08 / 4.80 / 5.06 e-3 | 5.21 / 5.01 / 5.04 e-3 |
| injectorPipe | entrainment inlet suction | 28.0 Pa | 29.6 Pa |
| iglooWithFridges | mean air warming over 265 K | 7.6 K | 6.3 K |
| simpleCarSolarPanel | (50 steps only) peak speed | 0.1087 | 0.1099 |

The igloo is mesh sensitive: one more fridge level moves snappyHexMesh's
warming from 7.6 to 9.7 K. These runs found and fixed: side faces round the
foot of a body standing on the domain's side took the body's patch;
`searchableSurfaceCollection` regions were not named as OpenFOAM names them;
ground faces that layers lift a little were given a nearby wall's patch;
boxes had only corner points, so no layers grew on them; pipe walls beside
the inlet disc that closes them took the inlet's patch (injectorPipe's air
inlet 82% too large, now 3% short); a layers entry that matches no patch still switched
off sharp edges. Inlet discs closing thin-walled pipes are still up to 13%
short at their rims.

Known limits (11 of the 40 tutorials surveyed on 2026-12-24 fail a check;
with `skewRefinement { levels 4; }` on every case, 32 of 42 pass instead
of 29: both propeller cases and LES motorBike (23 skewed faces to none)
pass, adjoint motorBike goes from 2 to 1, but simpleFoam's motorBike from
2 to 3, and meshing takes up to 4x longer (LES motorBike 149 to 582 s),
so it is off by default. On the 7 distinct tutorial surfaces of the
robustness sweep that kept skewed faces, it clears all of them for
0.01-0.7% more cells. Each round redoes the whole cut: on simpleFoam's
motorBike a round costs about 16 s, of which the cut itself is 9 s, so
recutting only the cubes near the skewed cells could save at most about
half; two levels of refinement per round instead of one leave more
skewed faces (BLADES 15 or 8, against none after 4 single rounds). With
layers, the remaining skewed faces come from the layers themselves, which
refining the cut does not touch):

- **Skewed wall triangles** (LES motorBike: 2 faces): tiny cut triangles whose every merge makes a concave cell. These
  are boundary faces under snappyHexMesh's own `maxBoundarySkewness 20`
  (worst 16, LES motorBike), and snappyHexMesh's LES motorBike mesh has
  more of them (121 faces, worst 8.2, against 2 here).
- **annularCombustorTurbine**: a rotational cyclic sector; its sides
  cannot stay matched on a cube lattice (and its cylindrical background
  would need over 1e9 cubes).
- **addLayersToFaceZone**: `castellatedMesh false`, layers on an existing
  mesh, which is snappyHexMesh's job, not a mesher's.
- **Parts smaller than the cubes** (rigidBodyHull blades: 13 faces;
  propeller tips, fan, annularCombustorTurbine blade: 1-3): the same
  tiny wall triangles where thin parts cross cubes. Refine on the part.
- **foamyHexMesh blob and flange**: their snappyHexMeshDict works on
  foamyHexMesh's mesh; poly-hexcore meshes both surfaces directly (Mesh
  OK).

Every surface file of the v2412 and OpenFOAM 13 tutorials (199 distinct
files, 2026-12-25), meshed alone with default settings (about 100 cubes
across the body at the surface level, fluid outside it): none fails, 187
pass every check, 10 have 1-13 skewed wall faces (the limits above), and
2 VTK files hold lines only (blockMesh projection curves), which are
refused with a message.

`cutCells false` writes the staircase core only.

`vela polyHexcoreMesh` builds a mesh for the volume inside or outside a set of
closed triangulated surfaces:

- **hexahedral core:** a Cartesian octree of cubes, refined toward the
  surfaces and inside user boxes, fills most of the volume. Cubes are the
  cheapest and most accurate cells for a finite-volume solver;
- **polyhedral transition:** near the surfaces the octree cells are cut by
  the surface, giving polyhedra that fit the geometry exactly, and cells too
  small to keep are merged into a neighbour;
- **prism layers** (later stage): wall layers grown from the cut surface
  into the polyhedral transition.

The result is in the spirit of Fluent's Mosaic poly-hexcore meshes: hexes in
the volume, polyhedra only where the geometry needs them, every face shared
by exactly two cells (no hanging nodes left as non-conformal faces: a face
with a hanging point is written as one polygon, as OpenFOAM's hexRef8
writes it). The algorithm is our own.

### Meshing time and memory

motorBike (simpleFoam tutorial levels, layers on), background cubes of 1,
0.8 and 0.5 m, peak resident memory, measured 2026-12-24 on a 4-core
Intel Xeon cloud VM at 2.1 GHz with 15 GB RAM (CPU build).
snappyHexMesh is OpenFOAM v1912's, serial; poly-hexcore on 1 and 4
threads:

| Background | snappyHexMesh cells | time | memory | poly-hexcore cells | time (1 / 4 threads) | memory (1 / 4 threads) |
|---|---|---|---|---|---|---|
| 1 m | 354k | 195 s | 0.79 GB | 435k | 31 / 21 s | 0.85 / 0.88 GB |
| 0.8 m | 599k | 391 s | 1.22 GB | 719k | 52 / 33 s | 1.21 / 1.26 GB |
| 0.5 m | 1.89M | 1481 s | 3.58 GB | 2.19M | 130 / 88 s | 2.81 / 2.92 GB |

Poly-hexcore meshes 6 to 11 times faster on one thread, 9 to 17 times
on four, and needs about the same memory per cell (1.3-1.9 kB). The
mesh is the same, byte for byte, at any thread count. About a third of
the time (building the cut cells and numbering them) still runs on one
thread. `VELA_PHC_TIMING=1` prints each cut-cell stage's time and
resident memory.

Larger meshes, same machine, 4 threads, background cubes scaled down
further (measured 2026-12-25):

| poly-hexcore cells | time | peak memory |
|---|---|---|
| 3.79M | 108 s | 4.9 GB |
| 6.01M | 188 s | 7.4 GB |
| 8.99M | 258 s | 11.2 GB |

Time grows about linearly (roughly 30 s per million cells on 4 threads)
and memory at about 1.25 kB per cell, so 15 GB of RAM holds about 11M
cells. The peak is in the layer stage, which holds the core mesh and the
layered mesh at once; without layers the peak is the end of the cut-cell
stage (6.1 GB at 6M cells). snappyHexMesh was not run above 2M cells: at
1.89M it already took 25 minutes.

### Flow results against snappyHexMesh

Each tutorial was run to its normal end (or longer, where its
`residualControl` stopped the two meshes at different points while a
slow quantity still drifted) on its own snappyHexMesh mesh and on a
poly-hexcore mesh with the same levels:

| Tutorial | Compared | poly-hexcore against snappyHexMesh |
|---|---|---|
| motorBike (simpleFoam) | drag coefficient | +0.4% at the tutorial's levels (0.4172 against 0.4156) |
| windAroundBuildings | building drag | -0.8% (was -4.6% before corner cubes were split; below) |
| rotorDisk | rotor lift, drag | +1.0%, -0.9% |
| turbineSiting | flow speed at the two turbines (1500 iterations) | -1.0%, -0.1% |
| injectorPipe | tracer flow through 3 planes | within the planes' own sampling error (both meshes miss the exact 0.005 kg/s by up to 5%) |
| iglooWithFridges | air warming | 6.3 K against 7.6 K; one level finer moves snappyHexMesh's own result by 2 K |
| rotatingFanInRoom | fan torque | within 1.7% |
| mixerVessel2D membrane zone | flow through the sleeve | within about 1% |

Running the flows found faults that mesh checks did not (patch names,
layers on boxes, an inlet's area); the gate now checks what a case's
`0/` files rely on.

### When snappyHexMesh is still the better choice

- **Thin parts and plates** thinner than the local cells: cut cells lose
  their area (a warning names each patch more than 10% short). Refine
  there, use `thinRefinement`, or wrap the part.
- **Sharp-edged bodies with steps smaller than the cells:** corner cubes
  are split along the edge, but where a cube holds two edges (a ledge
  narrower than a cube) the cut can still chamfer them; `edgeRefinement`
  refines there (windAroundBuildings 0.8% low by default). With layers, as on motorBike, the tutorial's
  levels are enough without it.
- **Sharp edges at coarse levels:** with layers on, sharp edges are
  rounded off and some area is lost at them.
- **Rotational cyclic sectors** (annularCombustorTurbine) and **layers
  added to an existing mesh** (`castellatedMesh false`): not supported.
- **Rotating zones refined past the tutorial's levels** (propeller one
  level finer): the zone's rim steps off the cylinder, and the rotating
  flow can diverge. At the tutorial's levels the propeller meshes and runs,
  but its thrust comes out about 8% below snappyHexMesh's.

Otherwise poly-hexcore is the faster route, and the extra level it needs
is still cheaper to mesh than snappyHexMesh's mesh.

### Matching snappyHexMesh's accuracy

motorBike (simpleFoam tutorial, velaSimple 300 iterations on 4 CPU
threads, Cd over the last 50; converged Cd about 0.413, from
snappyHexMesh at the tutorial's levels and one level finer):

| Mesh | Cells | Meshing | Solve | Cd | vs 0.413 |
|---|---|---|---|---|---|
| snappyHexMesh, tutorial: surface (5 6), feature edges 6 | 354k | 208 s | 236 s | 0.4135 | +0.1% |
| snappyHexMesh, surface (6 7) | 999k | 19 min | 17 min | 0.4130 | 0.0% |
| poly-hexcore, surface (5 6) | 477k | 31 s | 318 s | 0.4172 | +1.0% |
| poly-hexcore, surface (6 6) | 519k | 35 s | 412 s* | 0.4145 | +0.4% |
| poly-hexcore, surface (5 6), no layers | 415k | 17 s | 356 s* | 0.4236 | +2.6% |
| poly-hexcore before 2026-12-24, surface (5 6) | 435k | 27 s | 330 s (3 threads) | 0.4262 | +3.2% |
| poly-hexcore before 2026-12-24, surface (6 6) | 520k | 29 s | 366 s | 0.4082 | -1.2% |
| poly-hexcore, surface (6 7) | 1.27M | 76 s | 978 s | 0.4103 | -0.7% |
| poly-hexcore, (6 6), nCellsBetweenLevels 1 | 301k | 31 s | 222 s | 0.4301 | +4.1% |
| poly-hexcore, (6 7), nCellsBetweenLevels 1 | 508k | 84 s | 460 s | 0.4233 | +2.5% |

(snappyHexMesh times are Vela's port; layers: 3 on both meshers. *: run
beside another job, so the solve time is high. The "before 2026-12-24" rows
had layers on fewer wall faces; the rows above them are today's mesher,
with layers on 63-67% of the wall faces. The same solver on snappyHexMesh's
tutorial mesh gave 0.4156.)

Advice: at the tutorial's levels poly-hexcore now comes within 1% of the
converged drag, as snappyHexMesh does, provided the body has wall layers.
Layers are what matter (without them the drag is 2.6% high), so check the
`Layers:` line in the log: patches meshed as thin sheets (zero-thickness
parts such as the fairing and windshield, a third of motorBike's wall)
get no layers. Giving the body its finest level everywhere, (b b)
where snappyHexMesh has (a b), gains another 0.6% for 9% more cells.
Keep nCellsBetweenLevels at 3: a thinner refined band (1) saves cells but
loses accuracy, because the wake just off the body needs the fine cells
too. Per cell the solver costs about the same on both meshes: the
pressure GAMG needs as many iterations (plain GAMG 4.35 against 4.08 per
step, OpenFOAM's GAMG 4.1 against 4.15), and a step takes 1.83 against
1.74 ms per thousand cells.

On CPU builds `solverSelection auto` (the default) is slower here than
plain GAMG: its GAMG-preconditioned CG, chosen for GPUs, took 0.87 s a
step on the snappyHexMesh mesh against 0.62 s with `solverSelection
exact`, and 1.00 s against 0.95 s on poly-hexcore (6 6). The times in
the table use the default.

windAroundBuildings (simpleFoam tutorial, 400 iterations, building drag
Fx mean over the last 100):

| Mesh | Cells | Meshing | Solve | Fx (N) |
|---|---|---|---|---|
| snappyHexMesh, tutorial: surface (3 3), feature edges 1 | 185k | 60 s | 125 s | 893k |
| snappyHexMesh, surface (4 4), feature edges 2 | 522k | 239 s | 433 s | 905k |
| poly-hexcore, surface (3 3) | 259k | 14 s | 142 s | 852k |
| poly-hexcore, surface (4 4) | 750k | 25 s | 528 s | 888k |

This case has no wall layers. The missing drag was suction over the
roofs and round the corners: many roofs have ledges and rooftop boxes set
back by less than a cube (1.5 m against 1.75 m cubes), so two sharp edges
fall in one cube and the cut goes straight across them, a 45° chamfer
about one cube deep (2235 m² of such faces, against 624 m² of real slopes
in the surface and 701 m² on snappyHexMesh's mesh). A chamfered edge
separates less, so the suction is weaker. `edgeRefinement` finds those
faces and refines their cubes:

| Mesh | Cells | Fx (N) |
|---|---|---|
| poly-hexcore, surface (3 3) | 259k | 852k |
| poly-hexcore, (3 3), corner snapping and corner cubes split (default now) | 260k | 886k |
| poly-hexcore, (3 3), `edgeRefinement { levels 1; }` (before corner splits) | 264k | 875k |
| poly-hexcore, (3 3), `edgeRefinement { levels 2; }` | 274k | 883k |
| poly-hexcore, (3 3), nCellsBetweenLevels 1 | 128k | 843k |

`edgeRefinement` is off by default: on motorBike, with layers, it lowers
the layer coverage (63% to 47% of the wall faces) and the drag gets
worse (0.4245 against 0.4172). Use it on sharp-edged bodies without
layers, such as buildings. With it off and no layers, the mesher still
counts those faces and prints a warning naming `edgeRefinement` when more
than 0.5% of the wall faces (and at least 20) are cut across an edge.

With 3 wall layers (`layers { buildings { nSurfaceLayers 3; } }`) the
layers cover 73% of the building walls. That mesh passes checkMesh, but
simpleFoam diverges on it, in OpenFOAM as well as in Vela: about a
thousand faces lie between a thin layer cell and a much larger
neighbour, where the layers end at the buildings' sharp edges (their
interpolation weight is under 0.05; snappyHexMesh's layered mesh of this
case has one). `layerControls { minFaceWeight 0.05; }`, snappyHexMesh's
limit, takes the layers back there, and the case runs:

| Mesh | Fx (N) |
|---|---|
| snappyHexMesh, 3 layers | 935k |
| poly-hexcore, 3 layers, `minFaceWeight 0.05` | 881k |
| ... and `edgeRefinement { levels 1; }` | 890k |

`minFaceWeight` stays 0 by default: on motorBike, 0.05 lowers the
layer coverage from 63% to 41% and moves Cd from 0.4172 to 0.4253. Set
it when layers on a sharp-edged body make the solver diverge.

**Mitred corners, for layers on sharp-edged bodies.** With layers the
core is cut against the offset surface, and by default that surface has
no sharp edges: the layers taper to nothing at every sharp edge, or, with
`convexFeatureAngle 120`, their columns bend round it into a 45-degree
bevel. The cut then chamfers the building corners (only 2 cubes split
along a corner on windAroundBuildings, against 1899 without layers), and
layered meshes come out lower than unlayered ones. With
`layerControls { convexFeatureAngle 120; mitreEdges true; }` and
`sharpEdgeAngle 45;`, a point on a sharp edge or corner moves to the
point one layer thickness from every face meeting there, so the offset
surface keeps the edges; the cubes holding them are split as without
layers, and the layer columns end on the real edges:

| Mesh, 3 layers | Box Fx (kN), 4 lattice positions | windAroundBuildings Fx (N) |
|---|---|---|
| snappyHexMesh | 50.3-50.8 | 935k |
| poly-hexcore, default layers | 45.7 (one position) | 881k, only with `minFaceWeight 0.05` |
| poly-hexcore, `mitreEdges` | 48.4-51.0, mean 49.7 | 910k (OpenFOAM's simpleFoam on the same mesh: 910k) |

windAroundBuildings with `mitreEdges` runs to the end without
`minFaceWeight`, in Vela and in OpenFOAM. It stays off by default: on
motorBike, whose thin fairings and rounded parts gain little from sharp
offset edges, Cd moves from 0.4172 to 0.4189 (0.4212 with
`sharpEdgeAngle 45` as well). snappyHexMesh's thicker layers
(`finalLayerThickness 0.5`) made the box worse (mean 48.3 kN).
`mitreAngle` (30 degrees) is the angle between two triangles' normals
above which they count as different faces at a point; mitres longer than
2.5 layer thicknesses (edges turning by more than about 130 degrees) keep
the smoothed normal. `mitreFlatSpan n` (0: off) mitres only points where
every face plane stays flat (within `mitreFlatAngle`, 5 degrees) out to n
layer thicknesses, and keeps only those edges sharp in the cut (results in
poly-hexcore-guide.md).

A single sharp-edged body: a 28 m cube in windAroundBuildings' domain
(no layers, 400 iterations on 4 CPU threads, a box around it one level
coarser than the surface; converged drag about 52 kN from both meshers'
finest meshes):

| Mesh | Cells | Meshing + solve | Fx (kN) |
|---|---|---|---|
| snappyHexMesh, surface level 4 | 167k | 1.8 min | 49.4 |
| snappyHexMesh, surface level 5 | 575k | 8.1 min | 51.7 |
| snappyHexMesh, surface level 6 (box region 4) | 811k | 13 min | 51.9 |
| poly-hexcore, surface level 4 | 238k | 2.3 min | 49.6 |
| poly-hexcore, surface level 5 | 753k | 9.4 min | 51.5 |
| poly-hexcore, surface level 6 (box region 4) | 1.17M | 15.6 min | 51.6 |

With corner cubes split along the box's edges (above), poly-hexcore
follows snappyHexMesh level for level: within 0.5% at every level here,
and within 1% of the converged drag from level 5, like snappyHexMesh, for
about 30% more cells and time at the same level. Before the split it was
2-6% low at every level (46.3 kN at level 4, 51.0 at level 6) and
depended on where the box sat on the lattice by ±4%. windAroundBuildings,
default levels (3 3) and one finer (4 4): 886k and 884k N, against
snappyHexMesh's 893k and 905k. `edgeRefinement` is no longer needed for
single edges; it still helps where a ledge narrower than a cube puts two
edges in one cube.

### Why cut cells rather than a tetrahedral gap

Two designs were weighed:

1. **Tetrahedral gap, then dual.** Remove the octree cells near the
   surface, fill the gap between the staircase core boundary and the surface
   with tetrahedra, and convert those to polyhedra with `polyDualMesh`. This
   needs a robust constrained tetrahedral mesher (a large project of its own,
   roadmap item 3) and a way to join the dual cells to the hex faces of the
   core, which the dual does not match: the dual's faces on the core boundary
   are made around the triangulation's points, not along the hex faces.
2. **Cut cells, then agglomeration (chosen).** Keep the octree right up to
   the surface and cut each cell that the surface crosses along the surface.
   Each cut is local to one cell, the faces of neighbouring cells match by
   construction (a shared face is cut once), and the surface is followed
   exactly, sharp edges included, once the octree is fine enough there.
   The weakness of cut cells, tiny or thin pieces, is handled by merging
   them into a neighbour, which polyhedral cells allow. Every step is a
   per-cell or per-face operation, so it suits the GPU.

`polyDualMesh` stays useful on its own: it converts tetrahedral meshes from
other meshers to polyhedra.

### Inputs

`system/polyHexcoreMeshDict`, close to `snappyHexMeshDict` so cases convert
easily. Without one, the case's `snappyHexMeshDict` is translated on the
fly (see the [user guide](poly-hexcore-guide.md#meshing-from-a-snappyhexmeshdict)):

```
geometry          // triangulated surfaces (STL, OBJ, legacy VTK), searchable boxes
{
    motorBike.obj { type triSurfaceMesh; name motorBike; }
    refinementBox { type searchableBox; min (-1 -0.7 0); max (8 0.7 2.5); }
}
domain            // the background box and its cube size
{
    min (-5 -4 0); max (15 4 8);
    cellSize 0.5;           // level 0 cube edge
}
locationInMesh (3 3 0.4);   // a point of the volume to keep
refinement
{
    surfaces { motorBike { level (5 6); regions { ... } } }
    regions  { refinementBox { mode inside; level 4; } }
    curvature 15;           // extra levels where the surface curves more
    nCellsBetweenLevels 2;
    gapLevel 3;             // cells across narrow gaps
}
transition
{
    minVolumeFraction 0.2;  // cut cells smaller than this merge away
    featureAngle 30;
}
layers                      // later stage
{
    motorBike { nLayers 3; firstLayerThickness 0.002; expansionRatio 1.2; }
}
meshQualityControls { ... } // as snappyHexMesh's
```

Patches are the surface regions plus the domain's six faces (or a single
`domain` patch), named as snappyHexMesh names them.

### Stages

1. **Octree core.** Start from the domain box cut into level-0 cubes. Refine
   by surface level (cells the surface crosses, with min/max levels by the
   angle between the surface normals inside the cell), by curvature, inside
   region shells and across narrow gaps, keeping at most one level between
   face neighbours (2:1) and `nCellsBetweenLevels` cells per level. The
   refinement reuses `HexRefinement` (hexRef8-style splitting with hanging
   points written into the neighbours' faces) and the surface search octree
   and triangle tests written for `snappyHexMesh`.
2. **Cut cells.** For each cell crossed by the surface, clip it against the
   surface triangles that cross it (exact orientation predicates for which
   side of a triangle a vertex lies on, intersection points computed once
   per edge and shared). Faces are clipped once and shared by both cells;
   the surface part inside the cell becomes a boundary face (one per surface
   region). Cells on the far side of the surface from `locationInMesh` are
   removed, together with any region not connected to it.
3. **Agglomeration.** Cut pieces with a volume under
   `minVolumeFraction` of an uncut cell of their level, or with a bad aspect
   ratio, merge into the neighbour with which they share the largest face.
   Faces between merged pieces disappear; coplanar faces left between the
   same two cells are joined. Points left on only two faces are removed.
4. **Quality.** checkMesh-style metrics (non-orthogonality, skewness,
   concave cells, face and cell volume ratios, as `meshQualityControls`
   defines them). Remaining bad cells are fixed by further merging or by
   smoothing the cut points along the surface.
5. **Prism layers.** Move the wall points into the fluid and fill the gap
   with prisms extruded from the wall faces (implemented as above: the
   displacement stays in the first cell; smoothing it deeper into the
   volume, for thicker layers, is next).

Each stage is its own PR with its own tests; stages 1 and 2 give a usable
mesher (a hex core with exact cut-cell walls).

### Prism layers from the surface

Layers grown out of the cut-cell mesh work for one layer on motorBike but
not for two or three: the cut-cell wall faces are warped, irregular
polygons, and thin layer cells on them either invert face tets (tapered
ends) or leave thin cells beside large ones that OpenFOAM and Vela both
diverge on. As in Fluent's poly-hexcore, the layers are now planned on the
surface triangulation first:

1. **Side.** The fluid side of each layered triangle comes from the cubes
   kept by the flood fill: stepping from the centroid along each normal,
   the side that reaches a kept cube first wins, and every consistently
   oriented component of the triangulation follows its majority. Components
   with no clear side (baffles) get no layers.
2. **Offset surface** (`include/vela/mesh/surface_offset.hpp`). Angle-
   weighted vertex normals over the layered triangles, smoothed
   `nSmoothNormals` times; total thickness from `finalLayerThickness`,
   `expansionRatio` and the cube edge at the triangle; at most
   `maxGapFraction` of the free distance along the normal to the nearest
   other triangle (ray cast); zero at open, non-manifold and feature edges
   (`featureAngle`; `convexFeatureAngle` instead where the surface bends
   away from the fluid, so layers can fan round outward corners: a wrapped
   motorBike at 2 cm went from 53% to 69% of its wall faces layered with
   `featureAngle 75; convexFeatureAngle 120;`, without inverted cells,
   while 90 for both inverted one cell) and next to triangles without
   layers; smoothed, then
   limited to change by at most `maxSlope` per unit length along the
   surface (so the layers end in ramps however small the triangles are);
   triangles that would flip shrink their vertices until none do.
3. **Core against the offset surface.** The octree is refined against the
   real surface, then the cut cells are built against the offset one.
4. **Columns.** Every wall point maps back to the real surface (closest
   point on the offset triangles, same barycentric weights on the input
   triangle) and the layers fill the gap (see the stage list above).
   Points whose real surface is not behind all their wall faces (a wrong
   side, or a fold) get no column.

Tried and dropped: splitting the wall faces into triangles around their
centres first (planar columns: inverted face tets went from 8759 to 37 on
motorBike, but with stepped ends nearly all columns then go, and with
tapered ends OpenFOAM diverges); imprinting the cut-cell wall faces on
prisms built on the surface triangles (step 4 of the original plan) was
not needed for stability.

### GPU

The octree refinement tests (cell against surface), the per-cell cut, the
volume and quality metrics and the smoothing are independent per cell or per
point and run on the device through Vela's `parallel_for`. Topology changes
(merging, numbering) stay on the host. The mesher is single-process at
first; decomposed meshing comes later.

### Validation

There is no OpenFOAM result to match, so each stage is tested on:

- **geometry:** total cell volume equals the enclosed volume of the surface
  (to round-off for cut cells); boundary face areas sum to the surface area;
  every cell closed (face area vectors sum to zero); every internal face
  shared by exactly two cells; no point unused;
- **quality:** `vela checkMesh` passes with `meshQualityControls` defaults,
  with the worst non-orthogonality, skewness and smallest volume ratio
  reported and kept from getting worse by a gate;
- **solutions:** the solvers run on the meshes of tutorial geometries
  (pitzDaily's step as an extruded surface, motorBike, the flange) and give
  forces and pressure drops close to those on the tutorials' snappyHexMesh
  meshes with a similar cell count, for fewer cells and/or fewer iterations
  to converge.

Determinism: the same input gives the same mesh, on CPU and GPU, so the
mesher can run in the validation gates.

## cfMesh-compatible tools

OpenFOAM v2412 ships cfMesh, and its tutorials (the adjoint topology
optimisation cases) call `surfaceToFMS`, `FMSToSurface` and
`cartesian2DMesh`. Vela runs them in place of cfMesh.

- **`vela surfaceToFMS <surface.stl>`** writes `<surface>.fms`, and
  **`vela FMSToSurface <in.fms> <out.stl|obj|vtk>`** writes a surface from
  an FMS file. Both give the same files as v2412 byte for byte (apart from
  the date line of OBJ and VTK files). Reading surfaces other than STL, and
  the `-exportSubsets` and `-exportFeatureEdges` options, are refused.
- **`vela cartesian2DMesh`** reads cfMesh's `system/meshDict`
  (`surfaceFile`, `maxCellSize`, `boundaryCellSize`,
  `boundaryCellSizeRefinementThickness`, and `boundaryLayers` with
  `patchBoundaryLayers` `nLayers` and `thicknessRatio`; other entries are
  refused) and meshes the region inside a surface extruded in z. The mesh
  is not cfMesh's: cfMesh's algorithm is its own (and GPL), so Vela builds
  an equivalent mesh with the poly-hexcore mesher. The outline of the
  surface is meshed in a slab one `maxCellSize` thick, refined to
  `boundaryCellSize` within `boundaryCellSizeRefinementThickness` of the
  walls, with layers grown along the slab's front and back
  (`layerControls slidePatches`); the slab's bottom faces are the 2-D cells,
  extruded to the surface's full height. Patches are the FMS patches (types
  from the file) plus `bottomEmptyFaces` and `topEmptyFaces` (type empty),
  as cfMesh names them. On the final surface of the adjoint
  `R_05x_NB_01x` case it makes 33,719 cells in 1.8 s (cfMesh: 33,902 cells
  in 2.4 s), layers on 99% of the wall, `Mesh OK.`

The gate `tests/meshing/cfmesh_validation.sh` checks the FMS tools against
files written by v2412 and the 2-D meshes with checkMesh.
