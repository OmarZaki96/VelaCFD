# Tetrahedral mesher

`vela delaunayMesh` fills the space bounded by closed surfaces with
tetrahedra. It is Vela's own mesher (not a port: OpenFOAM has no
tetrahedral mesher, and cfMesh's `tetMesh` is a different algorithm under
the GPL), built on the exact-predicate Delaunay tetrahedralisation written
for foamyHexMesh. It takes the surfaces as they are, so they must be
closed: wrap messy CAD with `vela surfaceWrap` first.

## Design

1. **Surfaces.** Each geometry file is read, checked to be closed (every
   edge in exactly two triangles) and refined by splitting its longest
   edges until none is longer than `cellSize` (longest-edge bisection
   keeps triangle shapes bounded). Surface regions become patches.
2. **Interior points.** A layer of points off every surface point, on
   both sides along its normal, at 0.8 of the local edge length (left out
   where it would come within 0.6 of that of a surface or of another
   such point), so the tetrahedra on the surfaces are well shaped. Then a
   body-centred cubic lattice of spacing `cellSize` (its Delaunay
   tetrahedra are all alike and well shaped) fills the surfaces' bounding
   box, except within 1.3 `cellSize` of a surface or 0.7 of a layer
   point.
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
   almost flat. The interior points of kept tetrahedra with a dihedral
   angle below `minDihedral` (default 10 degrees) move by up to 0.15
   cells in a fixed pseudo-random direction (not closer than a third of a
   cell to a surface), and the tetrahedralisation is redone, five times
   at most. Moving them away from the sliver's plane instead, or
   jittering all points, gave more slivers.
6. **Output.** `constant/polyMesh` with one cell per tetrahedron, a patch
   per surface region (type wall; change with createPatch or
   changeDictionary), and a report of cell counts and dihedral angles.

## Dictionary

`system/delaunayMeshDict`:

```
geometry (domain.stl wrapped.obj);   // in constant/triSurface
cellSize 0.05;
minDihedral 10;                      // degrees (default 10)
```

With more than one file, patches are named `<file stem>_<region>`.

## Results

- Gate `delaunayMesh` (`tests/meshing/delaunay_mesh_validation.sh`): the
  space between a 2 m box and a sphere of radius 0.4 (320 triangles),
  cell size 0.25: 10,940 tetrahedra, checkMesh passes, volume exact to
  1e-9, smallest dihedral angle 1 degree.
- A 5 x 3 x 3 box around a sphere of radius 0.5, cell size 0.1: 586k
  tetrahedra in 64 s on one core, checkMesh passes (13 faces above 70
  degrees non-orthogonality, most 83), volume exact, 52 tetrahedra with a
  dihedral angle below 5 degrees (smallest 0.5).

## First version limits

One cell size everywhere (no grading away from the surfaces, no
refinement regions); surfaces finer than `cellSize` are kept as they are,
so very fine surfaces give small cells near them; no prism layers.
Surfaces that come closer than about a cell to each other (or to
themselves) need cells that small, and the mesher refuses rather than
refine that far. One core; the repeated tetrahedralisation is most of the
time (about 3 s per 140k points).
