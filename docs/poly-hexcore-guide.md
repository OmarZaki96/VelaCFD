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

Converting a `snappyHexMeshDict`: `geometry`, `refinementSurfaces`
(as `refinement { surfaces }`), `refinementRegions` (as
`refinement { regions }`), the gap levels and `locationInMesh` carry over
almost as they are. Zone keys (`faceZone`, `cellZone`, `cellZoneInside`,
`faceType`) carry over too. `features` (eMesh files) are not needed: sharp
edges come from the surface itself (`sharpEdgeAngle`, 45 degrees by
default). The blockMesh background is replaced by `domain`.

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

**With layers**, add mitred corners, so the layers keep the edges sharp:

```
addLayers true;
layers { buildings { nSurfaceLayers 3; } }
layerControls { convexFeatureAngle 120; mitreEdges true; }
sharpEdgeAngle 45;
```

| 3 layers | Box drag (kN), 4 positions on the lattice | windAroundBuildings drag (N) |
|---|---|---|
| snappyHexMesh | 50.3-50.8 | 935k |
| poly-hexcore, default layers | 45.7 | 881k (runs only with `minFaceWeight 0.05`) |
| poly-hexcore, `mitreEdges` | 48.4-51.0, mean 49.7 | 910k (OpenFOAM on the same mesh: 910k) |

With the default layer settings, layers on sharp-edged bodies lower the
drag and can make the solver diverge, in OpenFOAM as well as in Vela. If a
layered mesh diverges, add `layerControls { minFaceWeight 0.05; }`, which
is snappyHexMesh's limit.

### Small parts and thin blades (propellers, fan blades)

Parts smaller than the local cubes can leave a few highly skewed wall
faces. Turn on skewRefinement:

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
- Adding layers to an existing mesh (`castellatedMesh false`): not
  supported.
- Zones whose edges meet a wall at a rim (mixerVesselAMI): a few skewed
  faces remain.
- Plates much thinner than any affordable cube size, unless you wrap them.

## Reading the log

- `Layers: 3 on N of M wall faces (P%)`: the layer coverage. Below about
  60% on a body that should be layered, check the `none on ... patches
  with thin sheets` line above it.
- `Warning: patch X has ... (N% short)`: a patch lost more than 10% of its area
  (thin parts).
- `Warning: N of M wall faces are cut across a sharp edge`: use `edgeRefinement` (printed without layers).
- `Note: N cells next to skewed faces`: use `skewRefinement`.
- `N cubes split in two along a corner`: sharp corners kept by the cut.
