# Meshing

VelaCFD's own meshers. They come after the OpenFOAM meshing utilities
(`blockMesh`, `snappyHexMesh`, `polyDualMesh`, ...), which Vela runs with
the same output as OpenFOAM v1912. The meshers here have no OpenFOAM
equivalent; they are judged by mesh quality and by the solutions computed
on their meshes.

## Poly-hexcore mesher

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

The dictionary keys read so far: `geometry` (`triSurfaceMesh` OBJ/STL;
`box`, `sphere`, `cylinder` (or `searchableBox`, `searchableSphere`,
`searchableCylinder`) and `searchableSurfaceCollection` of those, scaled
and placed by `transform { origin e1 e3 }`, one region per instance: walls,
triangulated to a third of the finest cube, when listed under refinement
surfaces; a box otherwise is a refinement region), `domain { min max cellSize patches { zMin { name ground; type wall; } } }` (cellSize h, or (hx hy hz)
for box-shaped cells: meshed as cubes in coordinates stretched per axis and
stretched back; layer thicknesses are then relative to the cell's extent
along the wall normal), `locationInMesh`, surfaces `{ type triSurfaceMesh;
file <name>; regions { <region> { name <patch>; } } }` as in
snappyHexMesh,
`refinement { surfaces regions resolveFeatureAngle nCellsBetweenLevels }`
(a region may add `gapLevel (n min max)` and `gapMode mixed|inside|outside`:
cubes of level min up to max are split until a gap between facing walls
holds n cubes, measured from the surface across to the facing one as
snappyHexMesh's small-gap refinement; a max above 12 means 12),
and `cutCells` (true), `snapFraction` (0.3), `minVolumeFraction` (0.2),
`crossingClamp` (0.02), `sheetEdgeExtension` (0.5) at the top level; `addLayers` (false),
`layers { <surface, patch or quoted patch regex> { nSurfaceLayers n; } }` (one n for all) and
`layerControls { layerMethod surface; expansionRatio 1.2;
finalLayerThickness 0.3; minThickness 0.05; nSmoothThickness 10;
maxEdgeFraction 0.5; maxNonOrtho 70; maxVolumeRatio 1000; minFaceWeight 0;
mixedFaceLayers 0; featureAngle 60; maxGapFraction 0.4; nSmoothNormals 3;
maxSlope 0.25; slidePatches (); }` (featureAngle to maxSlope: the offset surface;
slidePatches: box sides that layers slide along, for meshes one cell thick). The
Inputs section below is the full design.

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
snappyHexMesh 0.413: snappyHexMesh is mesh-converged at the tutorial's
levels and poly-hexcore is not yet. The front fairing carries about 3 N
more pressure drag than on snappyHexMesh's mesh at both levels, with or
without the extension; that difference is not explained yet. In practice,
give poly-hexcore one surface level more than a snappyHexMesh mesh of the
same body to reach the same accuracy (it meshes much faster: 140 s
against 19 min at level (6 7) on motorBike). A copy that is not exactly coincident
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
two neighbours at once. motorBike: 249 skewed faces to 2. Surfaces lying exactly on cube planes are moved 1e-9 of a cube off the
lattice. Layers grow on surfaces that run through the domain's sides (2-D
aeroFoil and wingMotion wings: 93% of wall faces). Not meshed:
annularCombustorTurbine (its cylindrical background would need over 1e9
cubes, refused) and addLayersToFaceZone (castellatedMesh false).

Speed and memory on the LES motorBike tutorial (both serial): poly-hexcore 3.63M cells in 206 s with 5.5 GB peak memory;
snappyHexMesh 3.24M cells in 1372 s with 4.6 GB. `VELA_PHC_TIMING=1` prints the time of
each cut-cell stage.

Known limits: a few skewed wall triangles whose cell cannot merge without a concave cell; `cutCells
false` writes the staircase core only.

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
easily:

```
geometry          // triangulated surfaces (STL, OBJ), searchable boxes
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
   (`featureAngle`) and next to triangles without layers; smoothed, then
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
