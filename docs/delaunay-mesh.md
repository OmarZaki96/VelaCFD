# Tetrahedral mesher

`vela delaunayMesh` fills the space bounded by closed surfaces with
tetrahedra. It is Vela's own mesher (not a port: OpenFOAM has no
tetrahedral mesher, and cfMesh's `tetMesh` is a different algorithm under
the GPL), built on the exact-predicate Delaunay tetrahedralisation written
for foamyHexMesh. It takes the surfaces as they are, so they must be
closed: wrap messy CAD with `vela surfaceWrap` first.

## Design

0. **Cell size.** The wanted size is `cellSize`, smaller inside
   refinement regions (boxes and spheres with their own `cellSize`), and
   grows from each region by `grading` - 1 times the distance from it
   (0.3 by default) up to `cellSize`.
1. **Surfaces.** Each geometry file is read, checked to be closed (every
   edge in exactly two triangles) and refined by splitting its longest
   edges until none is longer than the wanted size at its middle
   (longest-edge bisection keeps triangle shapes bounded). Surface
   regions become patches.
2. **Interior points.** Layers of points off every surface point, on
   both sides along its normal: the first at 0.8 of the local edge
   length, each next one spaced `grading` (default 1.3) times wider, up
   to the wanted size there, so cells grow smoothly from the surface
   triangles' size. A point is left out within 0.6 of its distance of
   a surface or within 0.7 of its spacing of an earlier point. Then a
   body-centred cubic lattice (its Delaunay tetrahedra are all alike and
   well shaped) fills the surfaces' bounding box: of spacing `cellSize`,
   and of half, a quarter, ... of it where the wanted size is nearer
   that (finest first), except within one wanted size of a surface or
   0.7 of it of a point already placed.
3. **Conforming Delaunay.** The surface and interior points are
   tetrahedralised. Each surface triangle must be a face of the
   tetrahedralisation. Where one is missing, interior points inside the
   sphere on its missing edge or face are removed; if none is there, the
   missing edge is split at its midpoint (with the two triangles on it),
   or the missing face at its centroid. The tetrahedralisation is redone
   until every surface triangle is present. It refuses after 40 rounds
   (naming where: parts of the surfaces nearly touch there) or when the
   surfaces would need more than 8 times their triangles (surfaces closer
   together than the cell size).
4. **Inside and outside.** Starting outside every surface, each crossing
   of a surface triangle toggles the side: tetrahedra inside an odd
   number of surfaces are kept (inside a domain box and outside a body in
   it, inside a pipe, ...).
5. **Slivers.** Tetrahedra with four points nearly on a sphere can be
   almost flat. Of each kept tetrahedron with a dihedral angle below
   `minDihedral` (default 10 degrees), the interior point added last is
   removed and the tetrahedralisation is redone, while that removes fewer
   points each time (ten times at most). Moving such points at random, or
   away from the sliver, gave more slivers than it removed.
6. **Flips and smoothing.** The kept tetrahedra are then improved
   without changing the boundary: an interior edge shared by 3 to 7
   tetrahedra is removed (its ring triangulated by dynamic programming
   for the best smallest angle), or two tetrahedra on a face become three
   round the edge between their apexes, wherever that raises the smallest
   dihedral angle (and the new tetrahedra fill exactly the same space);
   free points of poor tetrahedra move (to the mean of their neighbours,
   or away from a poor tetrahedron's opposite face) where that raises the
   smallest angle around them. Up to eight rounds of each.
7. **Flat caps.** A tetrahedron of four surface points that is still
   nearly flat and has two or more faces on the boundary lies flat on
   the surface (two triangles of a nearly flat quad and the other
   diagonal); it is left out, and its other faces become boundary faces.
8. **Output.** `constant/polyMesh` with one cell per tetrahedron, a patch
   per surface region (type wall; change with createPatch or
   changeDictionary), and a report of cell counts and dihedral angles.

## Dictionary

`system/delaunayMeshDict`:

```
geometry (domain.stl wrapped.obj);   // in constant/triSurface
cellSize 0.05;
minDihedral 10;                      // degrees (default 10)
grading 1.3;                         // size growth away from surfaces and regions (default 1.3)
refinementRegions                    // optional
{
    near { type sphere; centre (0 0 0); radius 0.8; cellSize 0.03; }
    wake { type box; min (0.5 -0.4 -0.4); max (2.5 0.4 0.4); cellSize 0.05; }
}
```

With more than one file, patches are named `<file stem>_<region>`.

## Results

- Gate `delaunayMesh` (`tests/meshing/delaunay_mesh_validation.sh`): the
  space between a 2 m box and a sphere of radius 0.4 (320 triangles),
  cell size 0.25: checkMesh passes, volume exact to 1e-9, smallest
  dihedral angle 4.4 degrees.
- A 5 x 3 x 3 box around a sphere of radius 0.5, cell size 0.1: 553k
  tetrahedra in 60 s on one core, checkMesh passes (most 69 degrees
  non-orthogonality, skewness 3.4), volume exact, smallest dihedral angle
  8.2 degrees (52 tetrahedra below 5 degrees before flips and smoothing).
- The same with that sphere (radius 0.8, 0.03) and wake box (0.05)
  above: 1.09M tetrahedra in 98 s, checkMesh passes, smallest dihedral
  angle 8.2 degrees; median tetrahedron edge 0.024 near the sphere,
  0.045 in the wake and 0.085 far away. The gate checks a refined case
  too.
- The `surfaceWrap` gate's messy parts, wrapped at 4 cm, in a 3.8 x 3.5 x
  2 m box, cell size 8 cm: 806k tetrahedra in 185 s, checkMesh passes
  (most 78 degrees non-orthogonality, skewness 3.25), volume equal to the
  box less the wrap to 1e-5; 32 tetrahedra below 5 degrees (smallest
  4.2), all where the box's faces meet.

## First version limits

Refinement regions are boxes and spheres only (no sizes per surface
yet); surfaces finer than `cellSize` are kept as they are,
so very fine surfaces give small cells near them; no prism layers.
Surfaces that come closer than about a cell to each other (or to
themselves) need cells that small, and the mesher refuses rather than
refine that far. One core; the repeated tetrahedralisation is most of the
time (about 3 s per 140k points).
