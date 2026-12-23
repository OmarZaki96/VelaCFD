# Example: messy CAD to a flow result

This example takes a deliberately broken surface through Vela's own
meshing tools to a drag coefficient:

1. `vela surfaceWrap` turns the messy parts into one closed surface.
2. `vela delaunayMesh` fills a wind tunnel around it with tetrahedra and
   grows prism layers on the parts.
3. `velaSimple` (simpleFoam, k-omega SST) computes the drag.

The same wrapped surface meshed with `vela polyHexcoreMesh` serves as the
cross-check.

## The parts

`tests/meshing/data/surface_wrap/messy.py` writes the surface used by the
`surfaceWrap` gate:

- box A, a 1 m cube;
- box B, which overlaps A and has duplicated and inverted triangles;
- box C, with a 5 cm square hole in its top;
- a free zero-thickness sheet.

No volume mesher accepts it as it stands: it has open edges,
overlaps and a sheet with no inside. Together the parts span
2.8 x 2.4 x 1.0 m, with a frontal area of 1.05 m².

```
mkdir -p case/constant/triSurface case/system
python3 tests/meshing/data/surface_wrap/messy.py case/constant/triSurface/messy.stl 1
```

## 1. Wrap

`system/surfaceWrapDict`:

```
geometry   (messy.stl);
cellSize   0.04;             // 4 cm wrap
locationInMesh (-1 -1 -1);   // a point outside the parts
minThickness 0.04;           // the sheet is kept 4 cm thick
output     wrapped.obj;
```

`vela surfaceWrap` writes `constant/triSurface/wrapped.obj`: 17,404
triangles, closed and manifold, with no self-crossings, in about a
second. Regions are named after the input's (`boxA`, `boxB`, `holed`,
`sheet`), so the patches are `wrapped_boxA` and so on. The hole is
sealed, because it is narrower than the wrap's cells.

## 2. Tetrahedra and prism layers

The tunnel is a box from (-6 -5 -0.5) to (14 8 5.5), written as an STL
with one solid per side (`inlet`, `outlet`, `frontAndBack`, `back`,
`lowerWall`, `upperWall`) in `constant/triSurface/domain.stl`.

`system/delaunayMeshDict`:

```
geometry (domain.stl wrapped.obj);
cellSize 0.5;
refinementRegions
{
    wake { type box; min (-1 -1 -0.5); max (10 3.5 2.5); cellSize 0.125; }
    near { type box; min (-0.5 -0.5 -0.5); max (3.5 3 1.6); cellSize 0.0625; }
}
layers { "wrapped_.*" { nLayers 3; firstLayerThickness 0.005; expansionRatio 1.3; } }
```

`vela delaunayMesh` writes 2.54M cells in 3.3 minutes on one core. The
layers keep their full 2 cm thickness everywhere, and checkMesh passes.
The mesher names the box patches `domain_<side>` and makes every patch
a wall. Rename the box patches and set the open sides to `patch` in
`constant/polyMesh/boundary` before solving.

## 3. Flow

The fields, schemes and solver settings are the motorBike tutorial's,
with a 10 m/s inflow and a moving ground. forceCoeffs uses magUInf 10,
lRef 1 and Aref 1.05. On the tetrahedra, start with 30 iterations of
`bounded Gauss upwind` for `div(phi,U)`, then switch to
`linearUpwindV` and restart from the latest time. Started straight on
`linearUpwindV`, the first iterations on tetrahedra can run away.

## Results

Drag coefficient, averaged over the last 100 of 400 iterations. The
wake sheds, so Cd swings within the band shown.

| Mesh of the wrapped parts | Cells | Mesh time | Cd | Band |
|---|---|---|---|---|
| `delaunayMesh`, tetrahedra + 3 prism layers | 2.54M | 3.3 min | 1.006 | 0.97 to 1.05 |
| `polyHexcoreMesh`, surface level 3 (6.25 cm) | 156k | 3 s | 0.963 | 0.92 to 1.05 |
| `polyHexcoreMesh`, surface level 4 (3.1 cm) | 883k | 30 s | 0.990 | 0.91 to 1.05 |

The tetrahedral result is within 1.6% of the finer poly-hexcore mesh,
and well inside the swing of either.

## What this shows, and its limits

- Both meshers start from the same wrapped surface, so the comparison
  checks the volume meshes, not the wrap. The wrap itself changes the
  geometry: it seals gaps narrower than its cells and keeps thin parts at
  least `minThickness` thick. On the motorBike tutorial, wrapping lowered
  the drag by 9%: poly-hexcore gives Cd 0.398 on the wrap against 0.438 on
  the original CAD (bike lifted 3 cm off the ground in both). Wrap only
  CAD that no mesher accepts as it is. Don't wrap clean CAD: mesh it
  directly.
- Sharp-edged parts like these fix where the flow separates, which makes
  drag insensitive to the mesh. Smooth bodies need finer cells near the
  wall and more layers.
- The motorBike does not yet work with tetrahedra. Without layers, the
  run is stable for about 190 iterations, then slanted wall cells on a
  crumpled patch of the wrap make it run away. With layers, fitting the
  tetrahedra to the surfaces stalls where parts sit about 2 cm apart.
  See [delaunay-mesh.md](delaunay-mesh.md).
