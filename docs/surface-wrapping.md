# Surface wrapping

`vela surfaceWrap` turns messy CAD triangles into one closed, manifold
surface that a volume mesher can use. Messy means: holes and gaps between
parts, overlapping or intersecting parts, duplicate and inverted
triangles, non-manifold edges, zero-thickness sheets, parts that do not
touch. The wrapper does not repair the input. It builds a new surface
around the fluid that sees the input only through triangle/cube overlap
tests and closest-point queries, so none of those defects can break it.

## How it works

1. **Cubes around the input.** A uniform grid of cubes of the wrap size
   `h` (`cellSize`) covers the input's bounding box plus two cubes each
   way. Every cube that an input triangle overlaps is marked. `h` sets
   what is closed: a gap or hole narrower than about `h` is sealed,
   anything wider is followed.
2. **Fill from the fluid.** Starting at the cube holding `locationInMesh`
   (a point in the fluid, as in snappyHexMesh; outside the grid it means
   the fluid is outside the surface, and the fill starts from the grid's
   edge), the fill spreads through face-neighbour cubes that no triangle
   touches. The cubes it reaches are the fluid; everything else (the
   parts, the marked cubes, pockets the fill cannot reach) is solid.
3. **Leak check.** If `insidePoint` (a point inside the part) is given
   and the fill reaches it, the input has a hole wider than `h`. The
   wrapper stops and writes the path of cube centres from `insidePoint`
   back to the fluid point as `constant/triSurface/<output>_leakPath.obj`,
   so the hole can be found.
4. **Cube surface.** The faces between fluid and solid cubes form a
   closed quad surface. Where fluid cubes touch only along an edge or at
   a point (the surface would be non-manifold there) those fluid cubes
   become solid, and the fill is redone without them, until none are
   left.
5. **Shrink onto the input.** Over `nSmooth` + 5 steps each point moves
   (at most one cube per step) to its closest point on the input within
   three cubes, with Laplacian smoothing of the tangential part in the
   first `nSmooth` steps. Points with no input that near (sealed gaps)
   are only smoothed. Convex edges come out sharp by themselves; for
   concave ones, points near an input edge whose triangles' normals are
   more than `featureAngle` apart snap onto it where the edge is about as
   near as the surface. Where neighbouring points would land on the same
   spot (an edge or corner) only the nearer one goes there. A move is
   taken back wherever a quad would fold or turn over.
6. **Sheets.** A zero-thickness sheet is wrapped from both sides, which
   would then lie on top of each other. Points with another point of
   opposite normal less than `minThickness` away along the normal stop
   `minThickness`/2 short of the input, on their own side.
7. **Untangle.** Quads are split into triangles along the shorter
   diagonal. Where triangles still cross each other, their points (and
   neighbours) move halfway back to the cube surface, which never crosses
   itself, repeated up to five times, then all the way. Before that,
   where the wrap folds back sharper than 60 degrees across a quad edge
   (a spike: points of one quad pulled to different input edges), the
   quads' points move to the mean of their neighbours.
8. **Short edges.** Where the wrap turns round a feature edge it leaves
   thin strips of triangles, which give a mesher needle cells. Edges
   shorter than a quarter cube collapse, shortest first, where the
   surface stays manifold and no triangle around turns more than 30
   degrees or gets an angle below 5 degrees (if that makes triangles
   cross, the collapses are undone).
9. **Regions.** Each output triangle takes the region (patch) of the
   nearest input triangle; lone triangles take their neighbours' region;
   triangles with no input near them (sealed gaps) form the region `wrap`.
10. **Output and report.** The surface (OBJ, STL or another triSurface
   format by the extension of `output`) with one group or solid per
   region, triangles facing the fluid. The report says whether it is
   closed and manifold, how many triangles cross another, the largest and
   mean distance from the input, and each region's area against the
   input's.

The result can be meshed by `vela polyHexcoreMesh` or snappyHexMesh like
any closed surface.

## Dictionary

`system/surfaceWrapDict`:

```
geometry   (motorBike.obj frame.stl); // in constant/triSurface
cellSize   0.004;            // wrap size h
locationInMesh (-1 0 0.5);   // a point in the fluid
insidePoint (0.5 0 0.5);     // optional: leak check
featureAngle 30;             // degrees (default 30)
nSmooth    10;               // smoothing steps (default 10)
minThickness 0.0004;         // sheets (default 0.1 cellSize)
output     wrapped.obj;      // in constant/triSurface (default wrapped.obj)
```

With more than one file, regions are named `<file stem>_<region>`.

## Results

- Gate `surfaceWrap` (`tests/meshing/surface_wrap_validation.sh`): two
  overlapping boxes (with duplicated and inverted triangles), a box with
  a 5 cm hole and a free sheet, wrapped at 4 cm: closed and manifold, no
  self-crossings, within 0.6 of a cube of the input, enclosed volume within
  0.3% and part areas within 1%. With a 20 cm hole the leak is found.
- motorBike (331k triangles, 67 regions, 13 zero-thickness parts) at
  1 cm: 381k triangles, closed and manifold, no self-crossings, mean
  distance 1 mm, 55 s and 0.2 GB on one core. `vela polyHexcoreMesh`
  meshes it (459k cells).
- The gate's parts (minThickness 4 cm) in a 3.8 x 3.5 x 2 m box: no fold
  sharper than 56 degrees and no triangle angle below 10 degrees (845
  before short edges collapsed); `vela delaunayMesh` meshes the space
  between them with cells of 8 cm (806k tetrahedra, checkMesh passes).

## Limits of this first version

- One wrap size everywhere; no local sizes per surface or region yet,
  and no finer cubes in narrow places.
- Internal walls (baffles) are not kept as separate parts: a sheet is
  wrapped as a thin solid.
- A wrap bends sharply wherever a part is only a few wrap cubes across,
  so prism layers that stop at `featureAngle` 60 miss much of it (47% of
  the wall faces of a motorBike wrapped at 2 cm). With
  `layerControls { featureAngle 75; convexFeatureAngle 120; }` in
  `polyHexcoreMeshDict` the layers fan round outward corners and cover
  69%.
- The closest-point search is the slow step (most of the time on
  motorBike); it runs on one core.
