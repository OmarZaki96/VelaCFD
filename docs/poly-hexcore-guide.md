# polyHexcoreMesh user guide

`vela polyHexcoreMesh` builds a hex-dominant mesh from triangulated surfaces.
The fluid volume is filled with an octree of cubes, and the cubes the surface
crosses are cut along it (cut cells). Optional prism layers can be added on
the walls. It reads `system/polyHexcoreMeshDict` and writes
`constant/polyMesh`, as snappyHexMesh does. Then run the solver as usual.

This page lists the settings to use for common kinds of geometry, with the
accuracy and speed measured for each. Every key is described in
[meshing.md](meshing.md#poly-hexcore-mesher).

## Starter dictionary

The motorBike tutorial. The keys follow `snappyHexMeshDict`'s where one
exists:

```
FoamFile { version 2.0; format ascii; class dictionary; object polyHexcoreMeshDict; }

geometry
{
    motorBike.obj { type triSurfaceMesh; name motorBike; }    // STL, OBJ or legacy VTK
    refinementBox { type searchableBox; min (-1 -0.7 0); max (8 0.7 2.5); }
}

domain                       // the background box, in place of blockMesh
{
    min (-5 -4 0); max (15 4 8);
    cellSize 1;              // level-0 cube edge; (hx hy hz) for box-shaped cells
    patches
    {
        xMin { name inlet;        type patch; }
        xMax { name outlet;       type patch; }
        yMin { name frontAndBack; type patch; }
        yMax { name frontAndBack; type patch; }
        zMin { name lowerWall;    type wall;  }
        zMax { name upperWall;    type patch; }
    }
}

locationInMesh (3.0001 3.0001 0.43);   // a point in the fluid

refinement
{
    surfaces { motorBike { level (5 6); patchInfo { type wall; inGroups (motorBikeGroup); } } }
    regions  { refinementBox { mode inside; level 4; } }
    resolveFeatureAngle 30;
    nCellsBetweenLevels 3;   // keep 3: 1 saves cells but loses 2-4% of the drag
}

cutCells true;

addLayers true;
layers { motorBike { nSurfaceLayers 3; } }
```

To use a blockMesh mesh as the background instead of a box (as
turbineSiting does), use `domain { background true; cellSize h; }`. To mesh
the inside of a closed surface, give `domain { cellSize h; }` with no
`min`/`max`.

## Meshing from a snappyHexMeshDict

With no `system/polyHexcoreMeshDict`, `vela polyHexcoreMesh` reads the
case's `system/snappyHexMeshDict` (OpenFOAM v1912, v2412 or 13 forms) and
the blockMesh background in `constant/polyMesh`, so an OpenFOAM case meshes
as it is:

```
vela blockMesh
vela polyHexcoreMesh                         # reads snappyHexMeshDict
vela polyHexcoreMesh -writeDict system/polyHexcoreMeshDict   # or write it out to edit
```

`-fromSnappy` uses the snappyHexMeshDict even when a polyHexcoreMeshDict
exists. What carries over:

- `geometry`: surface files (`triSurfaceMesh`, `triSurface`,
  `closedTriSurfaceMesh`, `distributedTriSurfaceMesh`) with their
  `regions` renames, and boxes, spheres (also `radius (rx ry rz)`),
  cylinders and collections;
- the background: a uniform box of hexes becomes `domain` (its sides
  named after the blockMesh patches on them); any other background is
  meshed inside its boundary (`domain { background true; }`) with cubes of
  its mean cell size;
- `locationInMesh` (or OpenFOAM 13's `insidePoint`), `refinementSurfaces`
  (levels, regions, `patchInfo`, zones with `cellZoneInside` or OpenFOAM
  13's `mode`), `refinementRegions` (below), `resolveFeatureAngle`,
  box gap levels, a surface's `curvatureLevel`
  and `limitRegions` boxes (they hold the surface refinement inside, or
  outside, to their level);
- snappyHexMesh's way of choosing cells: a surface refines both cells of
  every face whose centre-to-centre line it crosses, and the reader adds
  the cubes it crosses, whose wall faces need the level (`surfaceMarking
  centreLines`; polyHexcoreMesh's own default, `crossed`, refines only the
  cubes it crosses), and `nCellsBetweenLevels` n is a distance of n of the
  background's shortest edges (scaled to each level), not a count of
  cubes: it becomes polyHexcoreMesh's `nCellsBetweenLevels` 1 +
  round(n_eff / 2 - 0.25), with n_eff = n x shortest edge / longest cube
  side, and a notice says so. On the flange the four refinement passes mark
  969, 4319, 210 and 12 cubes against snappyHexMesh's 914, 4108, 408 and 12.
  Cells against snappyHexMesh's: motorBike 342k against 354k (the reader
  used to make 441k), with the same drag as before (Cd 0.425); the
  building (lumpedPointMotion) about 480k against 498k (it used to make
  1.06M); propeller 556k against 526k;
- several `locationsInMesh` (a multi-region mesh for
  `splitMeshRegions -cellZones`): every refinement surface without a zone
  of its own is meshed on both sides; the cells reached from each point
  without crossing a surface become the cell zone of that point's name,
  cells reached from none go (their faces to the kept cells become a wall
  patch named after the surface), and the faces between two regions form
  the face zone `<first>_to_<second>`, in the order of the list, as
  snappyHexMesh names them. Two points in one region are refused. On
  snappyMultiRegionHeater the heater, both solids and the top air get
  snappyHexMesh's cell counts exactly (640, 1040, 1040 and 3300 cells),
  and splitMeshRegions and chtMultiRegionFoam run on the result;
- `snap false`: the staircase core (`cutCells false`), as snappyHexMesh's
  castellated mesh; background sides of type `empty` stay empty;
- layers: `nSurfaceLayers` (the largest count on every layered patch),
  `expansionRatio` and `finalLayerThickness` with `relativeSizes true`.
  Layer entries that name no patch are skipped, as snappyHexMesh does.

What does not, reported as notices: `features` (sharp edges come from the
surface itself), `snapControls`, `meshQualityControls`,
`gapLevelIncrement`, `faceZoneControls`, gap levels on surfaces,
limitRegions of other shapes or on refinement regions, absolute
layer sizes. `castellatedMesh false` is refused. Without an OpenFOAM
installation, `#includeEtc` files are read as empty (they hold the mesh
quality defaults, which polyHexcoreMesh does not use).

On the 125 snappyHexMesh tutorials of v1912, v2412 and OpenFOAM 13
(December 2026), 109 mesh straight from their snappyHexMeshDict and 102
of them pass every checkMesh test, among them every motorBike and
propeller variant but the LES motorBike, mixerVesselAMI and
relativeMotion's box. Of the 7 others, the LES motorBike (three copies)
has 2 skewed faces, annularCombustorTurbine (two) and a rigidBodyHull
overset part 1, and airfoilWithLayers flags the aspect ratio of its 20
thin layers; snappyHexMesh's own meshes fail the same checks (v2412: LES
motorBike 13 skewed faces, overset-2 27). Of the rest, 12 are refused
(`castellatedMesh false`, the adjoint reEval cases whose dictionary
and surface come from an earlier optimisation run, and 5 multi-region
cases with several `locationsInMesh`), 2 need a surface that 13 Allrun
steps make (distributedTriSurfaceMesh), and 2 are foamyHexMesh cases
whose Allrun never runs snappyHexMesh.

## Refinement regions

`refinement { regions { ... } }` takes snappyHexMesh's modes on any closed
shape of `geometry` (a box, sphere, cylinder, collection or surface file):

```
regions
{
    refinementBox { mode inside;  level 4; }                 // cubes whose centre is inside
    rotatingZone  { mode inside;  levels ((1e15 3)); }       // snappyHexMesh's form
    farField      { mode outside; level 1; }
    hull          { mode distance; levels ((0.1 5) (0.4 3)); } // bands from the surface
}
```

A shape that is only a refinement region (not listed under `surfaces`) is
not a wall. `gapLevel` works on boxes in mode inside only.

## Recipes

### Smooth or rounded bodies with wall layers (vehicles, hulls)

Use the starter dictionary, with 3 layers on the body and snappyHexMesh's
surface levels.

| motorBike (simpleFoam) | Cells | Meshing | Cd | vs converged 0.413 |
|---|---|---|---|---|
| snappyHexMesh, tutorial levels (5 6) | 354k | 208 s | 0.4135 | +0.1% |
| poly-hexcore, (5 6), 3 layers | 477k | 31 s | 0.4172 | +1.0% |
| poly-hexcore, (6 6), 3 layers | 519k | 35 s | 0.4145 | +0.4% |
| poly-hexcore, (5 6), no layers | 415k | 17 s | 0.4236 | +2.6% |

- Layers matter. Without them the drag is 2.6% high. Check the `Layers:`
  line in the log: about 63% of motorBike's wall faces get layers.
  Zero-thickness sheets (fairings, windshields) get none.
- Giving the body its finest level everywhere, `(b b)` where
  snappyHexMesh has `(a b)`, gains another 0.6% for 9% more cells.
- Leave `sharpEdgeAngle`, `edgeRefinement` and `mitreEdges` at their
  defaults here. Each made motorBike slightly worse (Cd 0.418 to 0.425).

### Sharp-edged bodies (buildings, boxes)

**Without layers** (the windAroundBuildings tutorial's setup), the defaults
already keep sharp edges: a cube holding a corner is split into two cells
along it.

| 28 m box in windAroundBuildings' domain | Drag (kN), surface level 3 / 4 / 5 / 6 |
|---|---|
| snappyHexMesh | 48.3 / 49.4 / 51.7 / 51.9 |
| poly-hexcore | 48.4 / 49.6 / 51.5 / 51.6 |

Both meshers come within 1% of the converged drag (about 52 kN) from level
5. At the same level, poly-hexcore uses about 30% more cells and time. For
windAroundBuildings at the tutorial's levels it gives 886k N, against
snappyHexMesh's 893k.

If roofs have ledges or setbacks smaller than one cube, add
`refinement { ... edgeRefinement { levels 1; } }`. It refines where a wall
cut straight across two edges. The mesher prints a warning naming it when
many wall faces are cut that way.

**With layers**, add mitred corners, so the layers keep the edges sharp
(`mitreEdges true` also turns on `sharpEdgeAngle 45` and
`convexFeatureAngle 120` unless they are set):

```
addLayers true;
layers { buildings { nSurfaceLayers 3; } }
layerControls { mitreEdges true; }
```

| 3 layers | Box drag (kN), 4 positions on the lattice | windAroundBuildings drag (N) |
|---|---|---|
| snappyHexMesh | 50.3-50.8 | 935k |
| poly-hexcore, no layers | 48.4 | 886k |
| poly-hexcore, default layers | 43.1-45.8 | 881k (runs only with `minFaceWeight 0.05`) |
| poly-hexcore, `mitreEdges` | 48.4-51.0, mean 49.7 | 912k (OpenFOAM on the same mesh: 910k) |

Mitred corners are not the default because they cost rounded bodies:
on the motorBike starter dictionary above they raise Cd from 0.4165 to
0.4254 (converged about 0.413) and drop layer coverage from 64% to 50%.
They also need layers no thicker in total than about 0.8 of the cubes:
thicker, the columns at a convex edge fail and the edge keeps a fin of
the offset surface (on a fridge-sized box with 2 layers of 0.5, 2.1 m2
of slanted wall).

To mitre only the edges between large flat faces, add `mitreFlatSpan`:
a corner is then mitred only where every face meeting there stays flat
(triangles within `mitreFlatAngle`, default 5 degrees) out to that many
layer thicknesses, and only those edges stay sharp in the cut. It is off
(0) by default, because no single setting suited every body tested:

| 3 layers | Box (kN) | windAroundBuildings (N) | motorBike starter Cd, coverage |
|---|---|---|---|
| no mitring | 43.1-45.8 | diverges | 0.4165, 64% |
| `mitreEdges` | 49.6-51.0 | 912k | 0.4254, 50% |
| `mitreFlatSpan 4` | 49.6-51.0 | diverges | 0.4140, 63% |
| `mitreFlatSpan 2` | 49.6-51.0 | 908k | 0.4215, 57% |
| `mitreFlatSpan 2; mitreFlatAngle 1` | 49.6-51.0 | 909k | 0.4204, 65% |

(Box: 2 lattice positions; motorBike converges to about 0.413.) On an
Ahmed-like body (1 m, rounded nose, 25 degree slant) the scaled drag at
surface levels (5 6) is 0.0457 without mitring, 0.0480 with
`mitreFlatSpan 4` and 0.0488 from snappyHexMesh with 3 layers; at (6 7),
0.0438, 0.0441 and 0.0465.

Without mitring, the mesher measures how much of the surface's sharp
convex edge length lies between faces flat out to 2 layer thicknesses
(windAroundBuildings 98%, the box 100%, the Ahmed-like body 100%,
motorBike 29%). Above half it prints a note that names the flat mitring
settings.

With the default layer settings, layers on sharp-edged bodies lower the
drag and can make the solver diverge, in OpenFOAM as well as in Vela. If a
layered mesh diverges, add `layerControls { minFaceWeight 0.05; }`, which
is snappyHexMesh's limit.

### Small parts and thin blades (propellers, fan blades)

Parts smaller than the local cubes can leave a few highly skewed wall
faces. By default the mesher collapses their short edges (a tiny triangle's
shortest edge, or both ends of a thin strip) when no face around gets more
skewed and every cell stays valid (`collapseSkewedEdges true;`, top level).
On the motorBike at tutorial size that clears both skewed faces, with and
without layers, and leaves the drag unchanged (Cd 0.4252); at about 6M cells
it takes 14 skewed faces down to 1 (11 to 3 with layers). On the 42-tutorial
survey 35 now pass every check, against 29 without it. Points on the box's
sides and on zone surfaces never move, so faces at a rotating zone's rim
(the propeller tutorials) can stay skewed. For those, turn on skewRefinement:

```
refinement { ... skewRefinement { levels 4; } }
```

It refines the cubes next to each skewed cell and redoes the cut, up to
4 times. On the 7 sweep surfaces that kept skewed faces, it cleared all of
them for 0.01-0.7% more cells. It is off by default because meshing can
take up to 4 times longer (LES motorBike: 149 s to 582 s). It also does not
help meshes with layers, whose last skewed faces come from tiny wall
triangles. The mesher prints a note naming it when the finished mesh has
skewed faces.

Plates thinner than the cubes lose wall area: the cut cannot hold both
faces in one cube, and a warning names each patch more than 10% short.
Refine there, add `refinement { ... thinRefinement { levels 2; } }`, or wrap
the part first (`vela surfaceWrap`, [surface-wrapping.md](surface-wrapping.md)).

### Zones (MRF, porous, AMI, baffles)

Add snappyHexMesh's zone keys to a surface:
`refinement { surfaces { rotor { level (3 3); faceZone rotor; cellZone rotor; cellZoneInside inside; } } }`.
`faceType baffle` and `faceType boundary` are supported. In our tests the
results matched snappyHexMesh's meshes: rotatingFanInRoom's fan torque
within 1.7%, and the flow through mixerVessel2D's membrane within about 1%.

## Other flow checks

Each of these was run to its normal end on its own snappyHexMesh mesh and
on a poly-hexcore mesh with the same levels:

| Tutorial | Compared | poly-hexcore against snappyHexMesh |
|---|---|---|
| rotorDisk | rotor lift, drag | +1.0%, -0.9% |
| turbineSiting | flow speed at the two turbines | -1.0%, -0.1% |
| injectorPipe | tracer flow through 3 planes | within the planes' own sampling error |
| iglooWithFridges | air warming | 6.3 K against 7.6 K (one level finer moves snappyHexMesh's own result by 2 K) |
| cylinder2D (Re 100; walls and snapping on, 180 x 120 background) | drag, lift swing, shedding frequency | -0.7%, -0.3%, +0.1% (21k cells each; meshing 0.4 s against 1.3 s) |
| airfoilWithLayers, no layers (SA, 8 degrees) | lift, drag at surface levels 2, 3, 4 | lift +9%, +4%, +2.7%; drag within 1-2.5%; poly-hexcore is nearer the finest result at each level, with 1.3 to 2.6 times the cells |
| airfoilWithLayers, 20 layers | lift at levels 2, 3 | 0.496, 0.521 (finest unlayered 0.53); snappyHexMesh 0.376, then diverges at level 3 |
| rotatingFanInRoom, from its snappyHexMeshDict (151k against 135k cells) | fan torque over the last half second | 0.432 against 0.429-0.448 N m (snappyHexMesh's swings more) |
| iglooWithFridges, from its snappyHexMeshDict (7.5k against 10.5k cells) | air warming, 2,000 iterations | 8.4 K against 8.5 K |
| cyclone, gas only (steady k-omega SST) | pressure drop at the tutorial's cubes, then cubes half the size | 504 against 638 Pa, then 974 against about 1,010 Pa: both move 50-90%, poly-hexcore trails by about one level |
| propeller (v1912), from its snappyHexMeshDict (555k against 526k cells), half a turn at the same time step | thrust, torque | -9%, -10%; with the blades one level finer both meshes move under 1% (0.327 against 0.354 N), so the gap is not blade resolution. Run laminar the gap is the same; it grows from 0.5% in the first steps as the wake develops. Cause still open |

On coarse meshes poly-hexcore usually needs about one more level than
snappyHexMesh for the same answer (motorBike, the box, cyclone). Where a
surface has no refinement at all (cyclone's level 0), raise its level by
one: the cyclone's pressure drop then matches snappyHexMesh's at the same
level (786-815 against 761-776 Pa, with 22% more cells). OpenFOAM's own
simpleFoam on the two level-0 cyclone meshes gives 496 and 558 Pa. The
level-0 snappyHexMesh case has two steady states (558 and about 640 Pa),
and the solver's path picks one, so compare 504 with 558 there.

## Speed and memory

motorBike at the tutorial's levels with layers, on a 4-core 2.1 GHz cloud
VM, CPU build. snappyHexMesh is OpenFOAM v1912's, serial:

| Background cube | snappyHexMesh cells, time, memory | poly-hexcore cells, time (1 / 4 threads), memory |
|---|---|---|
| 1 m | 354k, 195 s, 0.79 GB | 435k, 31 / 21 s, 0.88 GB |
| 0.8 m | 599k, 391 s, 1.22 GB | 719k, 52 / 33 s, 1.26 GB |
| 0.5 m | 1.89M, 1481 s, 3.58 GB | 2.19M, 130 / 88 s, 2.92 GB |

The mesh is the same, byte for byte, at any thread count.
`VELA_PHC_TIMING=1` prints the time and memory of each cut-cell stage.

## When to use snappyHexMesh instead

- Rotational cyclic sectors (annularCombustorTurbine): not supported.
- Multi-region meshes where a solid's wall meets another surface inside
  one cube (cpuCabinet: the CPU sits on the cabinet floor, and a thin cut
  piece there joins the CPU to the air): refused with the two locations
  named ("... are in the same region"). Refine there, or use
  snappyHexMesh.
- Adding layers to an existing mesh (`castellatedMesh false`): not
  supported.
- Rotating zones: at the tutorial's levels the propeller's thrust is
  about 8% below snappyHexMesh's. One level finer, both meshers' meshes
  need a smaller time step than the tutorial's (maxCo 2 diverges on
  snappyHexMesh's mesh too, in OpenFOAM as in Vela).
- Plates much thinner than any affordable cube size, unless you wrap them.

## Reading the log

- `Layers: 3 on N of M wall faces (P%)`: the layer coverage. Below about
  60% on a body that should be layered, check the `none on ... patches
  with thin sheets` line above it.
- `Warning: patch X has ... (N% short)`: a patch lost more than 10% of its area
  (thin parts).
- `Warning: N of M wall faces are cut across a sharp edge`: use `edgeRefinement` (printed without layers).
- `Skewed faces: N short edges collapsed`: tiny cut faces removed (see above).
- `Note: N cells next to skewed faces`: use `skewRefinement`.
- `N cubes split in two along a corner`: sharp corners kept by the cut.
