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
- prism layers (`addLayers true`): every wall point of the layered patches
  moves into the fluid along its normal, the cells next to the wall shrink,
  and `nSurfaceLayers` prisms per wall face fill the gap, thinnest at the
  wall. The total thickness is `finalLayerThickness` (the outermost layer,
  relative to the local cube edge) grown back by `expansionRatio`, at most
  `maxEdgeFraction` of the shortest edge from the point into the fluid,
  smoothed so it tapers to points that cannot move (on a boundary without
  layers, on an open edge of the surface, or between faces facing opposite
  ways). A wall face gets layer cells only when all its points move; its
  unlayered neighbours keep their cells, which step over the layer end
  (`mixedFaceLayers 1` tapers wedge cells over such faces instead: on
  warped cut-cell wall faces those invert face tets, 2904 of the 2958
  tet-bad layer cells on motorBike). Where a cell would get an inverted
  face pyramid or a face over `maxNonOrtho` (70 degrees), the thicknesses
  of its points halve, down to `minThickness` (then 0); a new inverted face
  tet, or a joined face that leaves a cell under 4 faces, removes the
  layers at once. Faces between the same two cells are joined.
  Results: sphere 61% of the wall faces layered (3 layers). motorBike, 1
  layer: 48% of the wall faces; OpenFOAM simpleFoam and velaSimple k-omega
  SST both run 300 iterations stably (Vela Cd 0.429 over the last 50 iterations, 0.438 without layers,
  0.414 on the tutorial's snappyHexMesh mesh). Known limit: 2 or 3 thin
  layers on motorBike still diverge at the stepped ends; the next step is
  to grow the prisms from the surface triangulation first and cut the
  octree against the offset surface (Fluent-style), see the design below.

The dictionary keys read so far: `geometry` (`triSurfaceMesh` OBJ/STL,
`searchableBox`), `domain { min max cellSize }`, `locationInMesh`,
`refinement { surfaces regions resolveFeatureAngle nCellsBetweenLevels }`,
and `cutCells` (true), `snapFraction` (0.3), `minVolumeFraction` (0.2),
`crossingClamp` (0.02) at the top level; `addLayers` (false),
`layers { <surface or patch> { nSurfaceLayers n; } }` (one n for all) and
`layerControls { expansionRatio 1.2; finalLayerThickness 0.3; minThickness
0.05; nSmoothThickness 10; maxEdgeFraction 0.5; maxNonOrtho 70;
maxVolumeRatio 1000; minFaceWeight 0; mixedFaceLayers 0; }`. The
Inputs section below is the full design.

Known limits: thin or open parts of a surface (motorBike's mud guards) still
give some inverted face pyramids and skewed wall faces; `cutCells false`
writes the staircase core only.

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

### Prism layers from the surface (planned)

Layers grown out of the cut-cell mesh (stage 5) work for one layer on
motorBike but not for two or three: the cut-cell wall faces are warped,
irregular polygons, and thin layer cells on them either invert face tets
(tapered ends) or leave thin cells beside large ones (stepped ends) that
OpenFOAM and Vela both diverge on. Fluent's poly-hexcore avoids this by
growing the prisms first, from the surface triangulation, and meshing the
volume against the offset surface. The plan:

1. **Offset surface.** On the layered regions of the input triangulation:
   angle-weighted vertex normals, smoothed over a few rings; per-vertex
   total thickness from `finalLayerThickness` times the cube edge the
   octree will use there; at most a fraction of the distance to the
   nearest other surface along the normal (ray cast, so gaps and thin
   parts don't overlap); tapered to zero at open edges, at regions without
   layers and at feature edges sharper than `featureAngle`. Moving each
   vertex gives the offset triangulation with the same connectivity;
   triangles that would flip shrink their vertices until none do.
2. **Prism cells.** Each layered triangle gives `nSurfaceLayers` prisms
   between the surface and the offset surface (planar triangles top and
   bottom, so no warped faces; side quads shared between neighbouring
   triangles). Where the thickness tapers to zero the prisms degenerate
   over whole triangles, which are planar, so their face tets stay
   positive.
3. **Core against the offset surface.** Stages 1-4 run unchanged with the
   offset surface (plus the input surface where there are no layers) as
   the wall.
4. **Stitch.** The cut-cell wall faces on the offset surface are imprinted
   on the prisms' top triangles: each wall face piece is clipped against
   the offset triangles it covers (2-D polygon clipping in the triangle's
   plane), so the top prism of triangle T shares one face with every cut
   cell over it and the mesh stays conformal. The extra points on the top
   triangle edges also go into the side faces of the top prisms.

Validation: the sphere with three layers (all faces layered, Mesh OK), and
motorBike with three layers running 300 iterations in OpenFOAM simpleFoam
and velaSimple k-omega SST, Cd against the snappyHexMesh tutorial mesh.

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
