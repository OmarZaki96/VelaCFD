# Pre-processing utilities

`vela <utility>` runs an OpenFOAM pre-processing utility on a case, so a
case can be set up without OpenFOAM installed. Each utility reads the same
dictionaries as its OpenFOAM namesake and writes the same files, checked
against OpenFOAM v1912 by `tests/utilities/openfoam_validation.sh`.

| Utility | OpenFOAM | Status |
|---|---|---|
| `vela setFields` | setFields | done |
| `vela decomposePar`, `vela reconstructPar` | decomposePar, reconstructPar | done (methods simple, hierarchical, manual, scotch) |
| `vela mapFields` | mapFields | done (`-consistent`) |
| `vela mapFieldsPar` | mapFieldsPar | done (`-consistent`, cellVolumeWeight) |
| `vela PDRsetFields` | PDRsetFields | done (dictionary obstacle files) |
| `vela checkMesh` | checkMesh | done (default checks) |
| `vela foamToVTK` | foamToVTK | done (VTK XML) |
| `vela lumpedPointZones`, `vela lumpedPointForces`, `vela lumpedPointMovement` | lumpedPointZones, lumpedPointForces, lumpedPointMovement | done (serial) |
| `vela topoSet` | topoSet | done |
| `vela createPatch` | createPatch | done |
| `vela blockMesh` | blockMesh | done (no face projection, mergePatchPairs) |
| `vela subsetMesh` | subsetMesh | done (volume fields) |
| `vela changeDictionary` | changeDictionary | done |
| `vela splitMeshRegions` | splitMeshRegions | done (`-cellZones`, `-cellZonesOnly` with `-overwrite`) |
| `vela createBaffles` | createBaffles | done (faceZone and plate selections) |
| `vela createZones` | createZones (OpenFOAM 13) | done (the generators the tutorials use) |
| `vela mergeOrSplitBaffles` | mergeOrSplitBaffles | done (merge and `-detectOnly`; not `-split`) |
| `vela transformPoints` | transformPoints | done (no sphericalTensor fields) |
| `vela extrudeMesh` | extrudeMesh | done (`constructFrom patch`; linearNormal, linearDirection, wedge) |
| `vela extrudeToRegionMesh` | extrudeToRegionMesh | done (faceZones; linearNormal, linearDirection) |
| `vela createExternalCoupledPatchGeometry` | createExternalCoupledPatchGeometry | done |
| `vela faceAgglomerate` | faceAgglomerate | done |
| `vela viewFactorsGen` | viewFactorsGen | done |
| `vela mirrorMesh` | mirrorMesh | done |
| `vela polyDualMesh` | polyDualMesh | done (no coupled patches; volume fields only) |
| `vela refineHexMesh` | refineHexMesh | done |
| `vela mergeMeshes` | mergeMeshes | done (no coupled patches) |
| `vela reconstructParMesh` | reconstructParMesh | done (no processorCyclic patches) |
| `vela renumberMesh` | renumberMesh | done (default CuthillMcKee method, serial) |
| `vela refineMesh` | refineMesh | done (global coordinates; not hexRef8 three-direction refinement) |
| `vela setAlphaField` | setAlphaField | done (planar cut faces) |
| `vela surfaceFeatureExtract` | surfaceFeatureExtract | done (extractFromSurface; triangulated STL and OBJ) |
| `vela surfaceRefineRedGreen` | surfaceRefineRedGreen | done (OBJ/STL in; OBJ, STL, STLB, VTK out) |
| `vela foamListTimes` | foamListTimes | done (uncollated cases) |
| `vela foamListRegions` | foamListRegions | done |
| `vela patchSummary` | patchSummary | done |
| `vela createZeroDirectory` | createZeroDirectory | done |
| `vela foamDictionary` | foamDictionary | done (no #includeFunc expansion, -diff-etc, -includes, -disableFunctionEntries) |
| `vela surfaceTransformPoints` | surfaceTransformPoints | done (OBJ/STL in, also `.gz`; OBJ out) |
| `vela gmshToFoam` | gmshToFoam | done (ASCII formats 1, 2 and 4.1) |
| `vela fluentMeshToFoam` | fluentMeshToFoam | done (ASCII meshes; no polyhedra) |
| `vela datToFoam` | datToFoam | done |
| `vela boxTurb` | boxTurb | done |
| `vela applyBoundaryLayer` | applyBoundaryLayer | done (no -writeTurbulenceFields) |
| `vela engineSwirl` | engineSwirl | done |
| `vela wallFunctionTable` | wallFunctionTable | done |
| `vela foamUpgradeCyclics` | foamUpgradeCyclics | done (ASCII writeFormat) |
| `vela setExprFields` | setExprFields | done (volume expressions, dictionary form) |
| `vela setExprBoundaryFields` | setExprBoundaryFields | done (patch expressions) |
| `vela fluent3DMeshToFoam` | fluent3DMeshToFoam | done |
| `vela ideasUnvToFoam` | ideasUnvToFoam | done (no DOF sets) |
| `vela netgenNeutralToFoam` | netgenNeutralToFoam | done |
| `vela tetgenToFoam` | tetgenToFoam | done |
| `vela mshToFoam` | mshToFoam | done |
| `vela plot3dToFoam` | plot3dToFoam | done (no collapsed cells) |
| `vela gambitToFoam` | gambitToFoam | done (3-D linear elements) |
| `vela cfx4ToFoam` | cfx4ToFoam | done |
| `vela star4ToFoam` | star4ToFoam | done |
| `vela vtkUnstructuredToFoam` | vtkUnstructuredToFoam | done |
| `vela fireToFoam` | fireToFoam | done |
| `vela foamToFireMesh` | foamToFireMesh | done |
| `vela foamToStarMesh` | foamToStarMesh | done |
| `vela writeMeshObj` | writeMeshObj | done |
| `vela foamMeshToFluent` | foamMeshToFluent | done |
| `vela adiabaticFlameT` | adiabaticFlameT | done |
| `vela mixtureAdiabaticFlameT` | mixtureAdiabaticFlameT | done |
| `vela equilibriumFlameT` | equilibriumFlameT | done |
| `vela equilibriumCO` | equilibriumCO | done |
| `vela ansysToFoam` | ansysToFoam | done (not over an existing mesh) |
| `vela kivaToFoam` | kivaToFoam | done (no collocated points, no cyclic wedge) |
| `vela profilingSummary` | profilingSummary | done |
| `vela foamHelp` | foamHelp | done (lists VelaCFD's own types; no `-fixedValue`, `-browse`) |
| `vela smapToFoam` | smapToFoam | done |
| `vela engineCompRatio` | engineCompRatio | done (layered and static engine meshes) |
| `vela noise` | noise | done (pointNoise, raw graphs) |
| `vela foamToTetDualMesh` | foamToTetDualMesh | done |

## setFields

```bash
vela setFields [-case <dir>] [-dict <file>]
```

Reads `system/setFieldsDict` (or `-dict`) and sets field values in the start
time directory (controlDict `startFrom`/`startTime`):

```
defaultFieldValues ( volScalarFieldValue alpha.water 0 );
regions
(
    boxToCell
    {
        box (0 0 -1) (0.1461 0.292 1);
        fieldValues ( volScalarFieldValue alpha.water 1 );
    }
);
```

Values: `volScalarFieldValue`, `volVectorFieldValue`,
`volSphericalTensorFieldValue`, `volSymmTensorFieldValue`,
`volTensorFieldValue`. A field missing from the time directory is looked
for in `constant/` (shallowWaterFoam's `h0`) and written back there; a
field found in neither is skipped with a warning, as in OpenFOAM. Files are
written with controlDict's writeFormat, writePrecision and
writeCompression.

Sources (the topoSet sources; boundaries as v1912 treats a cell centre
exactly on them):

| Source | Keywords | Selects |
|---|---|---|
| `boxToCell` | `box (min) (max)`, `boxes ((min) (max) ...)` or `min`/`max` | cell centres in a box (boundary included) |
| `rotatedBoxToCell` | `origin`, `i`, `j`, `k` | cell centres in the parallelepiped (boundary included) |
| `sphereToCell` | `origin` or `centre`, `radius`, `innerRadius` | cell centres strictly inside the sphere (and strictly outside the inner one) |
| `cylinderToCell` | `p1`, `p2`, `radius`, `innerRadius` | cell centres strictly inside the cylinder between its end planes |
| `labelToCell` | `value (labels)` | the listed cells |
| `cellToCell` | `set` or `sets` | cells of cellSets in `constant/polyMesh/sets` |
| `zoneToCell` | `zone`, `zones` or `name` (names or quoted regular expressions) | cells of cellZones |
| `nearestToCell` | `points` | the cell with the nearest centre to each point |
| `fieldToCell` | `field`, `min`, `max` | cells with min <= value <= max (magnitude for vectors) |
| `nbrToCell` | `neighbours` | cells with at most that many neighbour cells |
| `faceToCell` | `set`/`sets`, `option owner/neighbour/any/all` | cells of a faceSet's faces |
| `boxToFace` | as `boxToCell` | faces with centre in a box |
| `patchToFace` | `patch`, `patches` or `name` (names, groups or regular expressions) | faces of patches |
| `labelToFace` | `value` | the listed faces |
| `faceToFace` | `set` or `sets` | faces of faceSets |
| `zoneToFace` | `zone`, `zones` or `name` | faces of faceZones |
| `normalToFace` | `normal`, `cos` | faces with \|1 - n.normal\| < cos |
| `cellToFace` | `set`/`sets`, `option all/both` | faces of a cellSet's cells |

Other sources (`surfaceToCell`, `regionToCell`, `shapeToCell`, ...) stop with
an `unsupported [topoSet]` error.

### Boundary values

OpenFOAM's setFields also changes some boundary values; VelaCFD follows the
same rules (found by running v1912 on each patch type):

- Every `fieldValues` entry reads the field file again, sets the values and
  writes it, so a later entry sees what an earlier one wrote.
- Reading a field evaluates `mixed` patches from the cells next to them
  (value = f refValue + (1 - f)(cell + refGradient / deltaCoeffs)), gives
  `inletOutlet`/`outletInlet` patches without a `value` their inlet/outlet
  value, and gives `fixedFluxPressure` without a `value` the cell values
  plus gradient / deltaCoeffs (and `gradient uniform 0` when missing).
- After a cell source (or the defaults), each patch takes the values of the
  cells next to it, unless it fixes or mixes its value: the fixed-value and
  mixed types of OpenFOAM's finiteVolume library (`fixedValue`,
  `uniformFixedValue`, `totalPressure`, `prghPressure`, `inletOutlet`,
  `outletInlet`, `mixed`, `movingWallVelocity`, `flowRateInletVelocity`,
  ...) keep theirs. Types that setFields does not load in OpenFOAM (wall
  functions, contact angles, `waveAlpha`, ...) take the cell values, as do
  `calculated`, `extrapolatedCalculated`, `fixedFluxPressure` and
  `pressureInletOutletVelocity`.
- A face source sets the value of the selected boundary faces on every
  patch type and leaves the cells alone; internal faces are ignored with a
  warning.
- Types that have no value entry in OpenFOAM's output (`zeroGradient`,
  `fixedGradient`, `slip`, `cyclic`, `empty`, ...) are written without one.

Other entries of a patch are kept as written in the input; OpenFOAM writes
the defaults of some types too (for example `rho`, `psi` and `gamma` of
`totalPressure`), which changes nothing when the case is read.

### Validation

`tests/utilities/openfoam_validation.sh` runs OpenFOAM's setFields and
`vela setFields` on copies of each case and compares every field OpenFOAM
set (internal values, which patches have a value, patch values; 1e-12):

- 20 tutorials that need only blockMesh (interFoam damBreak, capillaryRise,
  waterChannel (gzipped fields), weirOverflow, damBreakPorousBaffle,
  testTubeMixer, interMixingFoam and multiphaseInterFoam damBreak4phase,
  depthCharge2D (sphereToCell, fixedFluxPressure without a value),
  hotRoom (boxToFace), squareBump (`h0` in constant/), SandiaD_LTS, the
  Euler-Euler bubble columns, ...);
- `patchTypes`: damBreak with mixed, calculated, inletOutlet,
  fixedFluxPressure, contact angle, wall function, totalPressure,
  fixedValue, extrapolatedCalculated, fixedGradient, outletInlet,
  movingWallVelocity, slip and pressureInletOutletVelocity patches, and
  regions with several entries for the same field;
- `sources`: each source above on a two-block cube whose cell centres lie
  exactly on the box, sphere and cylinder boundaries;
- a must-fail control (the damBreak region value changed by 0.1%).

## decomposePar and reconstructPar

```
vela decomposePar [-case <dir>] [-decomposeParDict <file>] [-force]
                  [-time <ranges>] [-latestTime] [-noZero] [-noSets] [-cellDist]
vela reconstructPar [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]
                    [-withZero] [-newTimes] [-fields '(U p)']
```

`vela decomposePar` reads `system/decomposeParDict` and writes
`processor<N>/` the way OpenFOAM v1912 does, file for file: the processor
mesh (`constant/polyMesh` with `procBoundary<a>to<b>` patches and
`procBoundary<a>to<b>through<cyclic>` processorCyclic patches where a
cyclic is split), the four `*ProcAddressing` files, zones, cell/face/point
sets, the fields of the selected times (by default the start time only, as
OpenFOAM) and their `uniform/` directories. `vela` runs these cases with
`mpirun -np N vela -parallel`, and OpenFOAM can run them too.

Methods: `simple` and `hierarchical` (`n`, `delta`, `order`), `manual`
(`dataFile`, e.g. the `constant/cellDecomposition` that `-cellDist`
writes) and `scotch` (optional `scotchCoeffs { strategy "..."; }`), when
VelaCFD is built with Scotch (`apt install libscotch-dev`; Scotch is
CeCILL-C, linked as a shared library). metis, kahip, ptscotch, multiLevel
and structured stop with an `unsupported` error; use scotch or
hierarchical. `constraints`, `preservePatches` and the other constraint
entries are refused too.

scotch partitions the cell graph with a fixed seed in a deterministic
Scotch context, so a case always gets the same split. It is balanced and
valid but not the split OpenFOAM's scotch makes (the log says so with an
`approximated [method scotch]` note); results of the parallel run differ
from those of an OpenFOAM-decomposed run only by solver round-off.

The geometric methods give the same cell distribution as OpenFOAM on
meshes where cell centres either differ clearly or tie in a structured
grid (blockMesh meshes, pitzDaily, channel395). On a uniform cube, where
cell centres tie in all three directions, a few cells next to a split plane
can go to the neighbouring processor; both distributions are valid.

`vela reconstructPar` joins the processor fields of every time except 0
(`-withZero` includes it) back into the case. It reconstructs fields only;
meshes must not have changed (no `reconstructParMesh`).

### Validation

The `decompose` section of `tests/utilities/openfoam_validation.sh`
compares every file both tools write (`tests/utilities/compare_trees.py`,
numbers to 1e-10): cavity solved to t = 0.01 (phi, `uniform/`, sets,
`-cellDist`), pitzDaily (hierarchical), channel395 (cyclic patches split
into processorCyclic, zones; simple and hierarchical 2x2x2) and a sheared,
graded 3D box with six simple and hierarchical splits up to 24
processors; reconstructPar default, `-withZero` and `-latestTime -fields`;
a must-fail control (a different split) and the refusal of metis.
scotch is checked for being valid, balanced and reproducible: on the
cavity and pitzDaily split 6 ways, no processor holds more than 5% over
the average, a second run gives the same files, OpenFOAM's reconstructPar
gives back the original fields and OpenFOAM's icoFoam runs the decomposed
cavity.

## mapFieldsPar

```
vela mapFieldsPar <source case> -consistent [-case <dir>]
                  [-sourceTime <time|latestTime>] [-subtract] [-fields <list>]
                  [-mapMethod cellVolumeWeight] [-patchMapMethod faceAreaWeightAMI]
                  [-noLagrangian]
```

Maps the volume fields of a source case conservatively onto the target
case's start time, as OpenFOAM v1912's mapFieldsPar does (its meshToMesh
`cellVolumeWeight` and `faceAreaWeightAMI` methods). The source path is
relative to the working directory.

- Source time: the source time nearest the target's start time, or
  `-sourceTime` (nearest to the value, or `latestTime`).
- Cells: each target cell takes the overlap-volume weighted mean of the
  source cells it overlaps (weights normalised by their sum; overlaps of
  at most 1e-6 of the source cell volume dropped). An existing target value
  is scaled by 1 - sum(weights) first, as v1912 does, so it only survives in
  cells the source does not reach. `-subtract` subtracts instead of adding.
- Patches: every source patch is paired with the target patch of the same
  name (a source patch the target lacks is an error). Each target face
  takes the overlap-area weighted mean of the source faces it overlaps, for
  the value and for every per-face entry (gradient, refValue, refGradient,
  valueFraction, inletValue, outletValue). With `-subtract` the value is
  minus the mapped source value.
- A field the target time lacks is created with the source's patch types.
  Fields are mapped by type (scalar, vector, symmTensor, tensor), each by
  name, `.orig` files included; `-fields` takes a word or a list of words
  and quoted regular expressions.
- Surface and point fields of the target time are renamed
  `<name>.unmapped` (`.unmapped01` and on if taken).
- Mixed patches are re-evaluated on reading (refValue, refGradient and
  valueFraction), so their written value is not the file's.

Values equal only up to round-off are written as lists where OpenFOAM may
write `uniform` (or the other way round); the numbers agree to round-off.

Not supported yet (stop with `unsupported`): mapping without `-consistent`
(system/mapFieldsDict `patchMap` and `cuttingPatches`), the `direct`,
`mapNearest` and `correctedCellVolumeWeight` methods, other patch methods,
regions, decomposed or coupled (cyclic, processor, mapped) patches, patch
types other than calculated, fixedValue, zeroGradient, fixedGradient,
mixed, inletOutlet, outletInlet, noSlip, slip, movingWallVelocity, the
wall functions (kqR, epsilon, omega, nutk, nutU, nutLowRe, nutUSpalding,
v2, f) and constraint types, a target patch type that differs from the
source's, patches that do not cover each other (OpenFOAM aborts or maps
garbage), sphericalTensor fields, compressed field files and clouds
(pass `-noLagrangian`). `-subtract` on a case with empty patches fails as
in v1912 (it maps the empty patch's missing values).

The `mapFieldsPar` section of `tests/utilities/mesh_conversion_validation.sh`
compares every target file with OpenFOAM's (to 1e-10): a graded box onto a
uniform one and both ways with its polyhedral dual, existing fields,
`-subtract`, `-fields`, the source-time choices, the icoFoam cavity onto a
coarser mesh (phi moved to phi.unmapped) and pitzDaily after 15 simpleFoam
iterations onto a coarser mesh.

## mapFields

```
vela mapFields <source case> -consistent [-case <dir>]
               [-sourceTime <time|latestTime>]
               [-mapMethod interpolate|mapNearest|cellPointInterpolate]
```

Maps the volume fields of the source case's time (`-sourceTime`, else
the source's start time) onto the target case's start time, as OpenFOAM
v1912's mapFields does. The meshes can differ in every way; the patch
names must match (`-consistent`). A relative source path is relative to
the target case.

- Each target cell centre is located in the source cell containing it.
  `mapNearest` takes that cell's value; `interpolate` (the default) the
  inverse-distance weighted mean of the cell and its face neighbours
  (a centre closer than 1e-5 m to a source centre takes that value);
  `cellPointInterpolate` the cellPoint interpolation. Cells outside the
  source mesh keep the target's values.
- Each target patch face takes the value of the nearest face of the
  source patch with the same name. Every patch type with a value is
  mapped (fixedValue too); the others keep their entries.
- A field the target time lacks is created with the source's patch types.

Not supported yet (stop with `unsupported`): mapping without
`-consistent` (system/mapFieldsDict `patchMap` and `cuttingPatches`),
`-subtract`, regions and decomposed source or target cases.

Where a target cell centre lies exactly on a face between two source
cells at the same distance (uniform meshes that are refinements of each
other), round-off picks the cell, and it can be the other one than in
OpenFOAM. With `cellPointInterpolate` on meshes with cells below about
0.1 mm, values can differ from OpenFOAM's.

### Validation

The `map` section of `tests/utilities/openfoam_validation.sh` compares
every field both tools write (compare_trees.py, 1e-10, written with 15
digits): a cavity solved on a strongly graded mesh mapped onto a uniform
one and onto a larger one with each method, a field the target lacks,
the default source time, sub-millimetre cells, pitzDaily after 20
simpleFoam iterations mapped onto a coarser pitzDaily (wall functions,
inlet and outlet types), a solved sheared 3D box onto another 3D box, a
must-fail control and the refusal of non-consistent mapping.

## checkMesh

```
vela checkMesh [-case <dir>] [-constant]
```

Prints the same report as OpenFOAM v1912's checkMesh with its default
checks, line for line: mesh statistics, cell types, topology (boundary
definition, addressing, upper-triangular face order, regions), patch,
faceZone and cellZone tables, and geometry (bounding box, empty and wedge
directions, openness, aspect ratio, face areas, cell volumes,
non-orthogonality including cyclic faces, face pyramids, skewness).
Numbers are printed with the case's writePrecision, as OpenFOAM does. It
writes the same sets to constant/polyMesh/sets (upperTriangularFace,
nonOrthoFaces, highAspectRatioCells, nonManifoldPoints, region<i>) and
constant/cellToRegion for a mesh in several regions, and exits 0 even when
checks fail, like OpenFOAM.

Not supported yet (stop with `unsupported`): `-allGeometry`,
`-allTopology`, `-writeFields`, `-writeSets`, `-meshQuality`, `-region`,
`-time` and `-latestTime`. Quantities that are pure round-off (openness,
skewness of perfectly regular meshes, around 1e-16 to 1e-13) print other
digits than OpenFOAM's.

### Validation

The `checkMesh` section of `tests/utilities/openfoam_validation.sh`
compares the whole report (numbers to 1e-5, round-off-sized ones below
1e-10) and every set written on 15 tutorial meshes: pitzDaily, elbow
(Fluent), airFoil2D, tank3D and sphereTransport (shipped meshes),
channel395 (zones, cyclics), the SRF mixer (rotational cyclics),
backwardFacingStep2D (high aspect ratio, severely non-orthogonal faces),
twoSimpleRotors (three regions, empty patches), DLR_A_LTS (wedges),
squareBend and TJunctionArrheniusBirdCarreauTransport (controlDict
variables), nanoNozzle (nanometre cells, cellZones) and
windshieldDefrost (writePrecision 10), iglooWithFridges (snappyHexMesh,
polyhedra), plus a must-fail control (the
mesh scaled by 1.001 for VelaCFD only).

## foamToVTK

```
vela foamToVTK [-case <dir>] [-ascii] [-time <list>] [-latestTime] [-noZero]
               [-fields <list>] [-patches <list>] [-excludePatches <list>]
               [-no-internal] [-no-boundary] [-no-point-data] [-name <dir>]
               [-overwrite]
```

Writes the mesh and the volume fields (scalars, vectors, symmetric
tensors, tensors) of every time directory, or the selected ones, as
OpenFOAM v1912's foamToVTK does, byte for byte: `VTK/<case>_<index>.vtm`
with `internal.vtu` and `boundary/<patch>.vtp` (empty patches left out),
and `VTK/<case>.vtm.series` for ParaView. `<index>` is the time index from
`<time>/uniform/time`. Cell data are the cell and patch values; point
data are inverse-distance averages of the cells around each point
(patch values on patch points, both sides of cyclic patches joined) and,
on patches, of the faces around each point. Polyhedral cells (from
snappyHexMesh) are written as VTK polyhedra. Output is binary unless
`-ascii`. `-time` takes values and ranges (`0.1`, `1:5`, `:5`, `5:`,
comma separated); `-fields` and the patch options take names and quoted
regular expressions.

Not supported yet (stop with `unsupported`): `-legacy`, `-poly-decomp`,
`-one-boundary`, `-surfaceFields`, `-faceZones`, cell/face/point set and
zone subsets, `-region(s)`, `-with-ids`, `-nearCellValue`, `-constant`,
decomposed cases and lagrangian clouds.

### Validation

The `foamToVTK` section of `tests/utilities/openfoam_validation.sh`
requires every file both tools write to be identical: a cavity solved to
t = 0.1 with symmetric tensor and tensor fields (binary and ascii),
pitzDaily after 20 simpleFoam iterations with the time, field and patch
selection options and `-name`, the iglooWithFridges snappyHexMesh mesh
(polyhedra), channel395 (translational cyclics) and the SRF mixer after
5 iterations (rotational cyclics), plus a must-fail control (VelaCFD
without point data).

## topoSet

```
vela topoSet [-case <dir>] [-dict <file>]
```

Applies the `actions` of system/topoSetDict (or `-dict`) in order, as
OpenFOAM v1912's topoSet does: each action reads its set from
constant/polyMesh/sets (or its zone from the mesh), changes it and writes
it back, so later actions see the earlier results.

- Set types: cellSet, faceSet, pointSet, cellZoneSet, faceZoneSet,
  pointZoneSet. Zone sets are written as a set file and as the zone in
  constant/polyMesh/cellZones, faceZones or pointZones (other zones kept).
- Actions: new, add, subtract (delete), subset, invert, clear, remove,
  list.
- Cell sources: the setFields ones (boxToCell, rotatedBoxToCell,
  sphereToCell, cylinderToCell, labelToCell, cellToCell, zoneToCell,
  nearestToCell, fieldToCell, nbrToCell, faceToCell) plus pointToCell
  (any, edge) and regionToCell / regionsToCell (connected regions holding
  `insidePoints`, within `set` when given). Face sources: boxToFace,
  patchToFace, labelToFace, faceToFace, zoneToFace, normalToFace,
  cellToFace, pointToFace (any, all, edge). Point sources: boxToPoint,
  labelToPoint, pointToPoint, zoneToPoint, nearestToPoint, cellToPoint,
  faceToPoint. Zone sources: setToCellZone, setToFaceZone, setsToFaceZone
  (faces oriented away from `cellSet`, `flip` reverses), faceZoneToFaceZone,
  setToPointZone. A `sourceInfo` sub-dictionary is accepted too.

Set files are written sorted (OpenFOAM writes them in hash order; both
read either). Not supported yet (stop with `unsupported`): other sources
(surfaceToCell, searchableSurfaceToFace, ...), regionToCell `nErode`,
`-region`, `-time` and decomposed cases.

### Validation

The `topoSet` section of `tests/utilities/openfoam_validation.sh`
compares every set and zone both tools write (labels, face flips;
compare_topo_set.py): two pitzDaily dictionaries with every action and
every source kind, the topoSetDicts of 12 tutorials (fire, multi-region,
overset regionsToCell, baffles, porous zones, binary cases, empty zones)
and a must-fail control.

## createPatch

```
vela createPatch [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]
```

Creates patches from the faces of other patches or of face sets, as
OpenFOAM v1912's createPatch does with system/createPatchDict (or `-dict`,
or system/<region>/createPatchDict with `-region`). Each entry of `patches`
gives a `name`, a `patchInfo` dictionary (the patch type and its entries)
and `constructFrom patches` (with `patches`, names or quoted regular
expressions) or `constructFrom set` (with `set`, a faceSet in
constant/polyMesh/sets; every face must be a boundary face).

- A new patch is appended after the existing ones, in dictionary order. A
  patch that already exists only receives the faces and keeps its type.
- Faces keep their vertex order; each patch keeps the original order of
  its faces. The neighbour half of a new cyclic (the one with the higher
  patch index) is reordered and its faces rotated to match the owner half
  face by face, using the `transform` of the pair (translational,
  rotational, or worked out from the geometry when unknown).
- Internal faces are put in upper-triangular order (meshes from
  extrudeMesh may not be).
- Patches left without faces are removed.
- The mesh goes to <start time + deltaT>/polyMesh, or replaces
  constant/polyMesh with `-overwrite`, which also deletes
  constant/polyMesh/sets (set labels no longer apply). Empty cellZones,
  faceZones and pointZones files are written as OpenFOAM does. Fields are
  not changed.
- Boundary entries are written the way OpenFOAM's patch classes write
  them: groups of the type added to `inGroups`, the cyclic and cyclicAMI
  defaults (`matchTolerance 0.0001`, `transform unknown`), `sampleRegion`
  defaulting to region0 for mapped patches, and entries a known type does
  not use dropped. Types createPatch does not load (overset, ...) keep every
  entry of `patchInfo`.
- `pointSync` is read but points are not moved (they match on the
  tutorial meshes).

Not supported yet (stop with `unsupported`): `rotationAngle` on cyclicAMI
patches (OpenFOAM v1912 does not write it back consistently) and
`-parallel`.

### Validation

The `createPatch` section of `tests/utilities/openfoam_validation.sh`
compares the whole polyMesh both tools write (points, faces, owner,
neighbour, boundary and zone files; compare_create_patch.py): pitzDaily with
patches merged and a face set moved (with and without `-overwrite`), two
dictionaries covering the boundary entries of every patch type, a cyclic
pair whose neighbour faces need reordering and rotating, the
createPatchDicts of 11 tutorials (binary meshes, zones, rotational
cyclicSlip, extruded overset meshes) and a must-fail control.

## blockMesh

```
vela blockMesh [-case <dir>] [-dict <file>] [-region <name>]
```

Builds constant/polyMesh from system/blockMeshDict (or
constant/polyMesh/blockMeshDict, or `-dict`), as OpenFOAM v1912's blockMesh
does, point for point:

- `vertices`, `scale` (or `convertToMeters`), `blocks` of `hex` shape with
  an optional cell zone name, cell counts and `simpleGrading` or
  `edgeGrading`, each ratio a number or a list of (length fraction, cell
  fraction, expansion ratio) segments; collapsed vertices give wedge,
  prism and pyramid cells.
- `edges`: `arc` (three-point form), `polyLine`, `spline` (Catmull-Rom)
  and `line`.
- `boundary` (or the older `patches` list) with any patch type, and
  `defaultPatch` for the faces in no patch. Cyclic halves are ordered face
  by face as OpenFOAM orders them.
- Points are numbered block by block, a point shared by blocks keeps its
  first number; cells block by block; internal faces in upper-triangular
  order; boundary faces patch by patch in OpenFOAM's order.
- Collapsed blocks, whether a vertex is repeated or two vertices sit at the
  same place, give wedge and prism cells; a prism's faces start where
  OpenFOAM's do.
- `#eval` expressions (see io.md), with `$variables` written at
  `writePrecision` as OpenFOAM does.

- `project` vertices and edges onto `geometry` cylinders (side) and spheres:
  a vertex moves to the nearest surface point; an edge's straight points are
  projected, then spaced along the projected polyline by the edge's
  parameters and projected again, as OpenFOAM v1912 does.

Not supported yet (stop with `unsupported`): projected `faces`, other
geometry types and projection onto cylinder end caps or with `scale` other
than 1, `mergePatchPairs`, and the `-blockTopology`, `-noClean` and `-sets` options.

### Validation

The `blockMesh` section of `tests/utilities/openfoam_validation.sh` runs
both tools on 7 synthetic block layouts (numbering across blocks, the
boundary face order on every block face, 12 different edge gradings on a
distorted block, arcs, polyLine and spline edges, multi-grading cell
counts, default faces, arcs whose middle point is off the short arc) and on
every tutorial blockMeshDict, and compares the whole polyMesh (points to
1e-9 of the mesh size, everything else exactly; compare_block_mesh.py). It
matches all 281 tutorials OpenFOAM can build here; 9 use the unsupported
features above. A must-fail control changes one grading ratio.

## subsetMesh

```bash
vela subsetMesh <cellSet> [-case <dir>] [-patch <name>] [-overwrite] [-resultTime <time>]
```

Keeps the cells of a cellSet (`constant/polyMesh/sets/<cellSet>`) and the
volume fields of the start time on them, as OpenFOAM's subsetMesh does:

- Cells, the points they use and the internal faces keep their original
  order. Boundary faces stay patch by patch in their original order.
- Internal faces with only one kept cell are "exposed". They go, in their
  original order and pointing out of the kept cell, to the end of the
  `-patch` patch, or to a new last patch `oldInternalFaces` (type `empty`).
- Every per-face entry of a field's patch (`value`, `inletValue`, `p0`,
  `gradient`, ...) takes the kept cell's value on exposed faces.
  `uniformFixedValue` is re-evaluated from its constant `uniformValue`, a
  `totalPressure` patch without a value gets `p0`, and types OpenFOAM writes
  without a value (`fixedGradient`, `zeroGradient`, ...) lose it. A list
  whose values are all equal is written `uniform`, an emptied patch
  `nonuniform 0()`. `*.orig` field files are subset too.
- Zones keep their kept members (all three zone files are written), and
  the other sets in `polyMesh/sets` are subset next to the new mesh; the
  subsetting set itself is not written.
- `-overwrite` writes the mesh to `constant/polyMesh` and the fields to the
  start time. Otherwise both go to the start time plus `deltaT`, or to
  `-resultTime`. Points are written at `writePrecision`, as OpenFOAM's
  subsetMesh writes them.

Not supported yet: `-region`, `-zone`, `-patches`, `-time`, surface and
point fields.

### Validation

The `subsetMesh` section of `tests/utilities/openfoam_validation.sh` runs
both tools on a 5x5 cavity (a box of cells away from the walls, and one
touching a wall with a nonuniform field on 12 patch types, with and without
`-patch`, `-overwrite` and `-resultTime`) and on every tutorial whose
Allrun calls subsetMesh (20 runs, its Allrun replayed with OpenFOAM up to
subsetMesh). The mesh, zones and sets must match exactly and the fields by
value (`compare_subset_mesh.py`: OpenFOAM writes some patch dictionaries in
its own form, such as `totalPressure` with `rho`, `psi` and `gamma`). A
must-fail control puts the exposed faces in another patch.

## changeDictionary

```bash
vela changeDictionary [-case <dir>] [-dict <file>] [-region <name>] [-subDict <name>]
                      [-disablePatchGroups] [-time <ranges>] [-latestTime] [-noZero] [-constant]
```

Changes entries of case files as OpenFOAM's changeDictionary does. Each
dictionary at the top of `system/changeDictionaryDict` (or of its
`-subDict`) names a file: `boundary` is the mesh's `polyMesh/boundary`, any
other name a file of the time directory. The start time is changed unless
a time option is given; `-constant` adds `constant/` (alone, it selects all
times too). Entries are merged in:

- A key that exists and is named literally takes that entry alone;
  dictionaries merge recursively, other values are replaced in place. A new
  key is appended.
- Any other existing key takes, in the order written, every quoted key
  (a regular expression) that matches it and, in `boundary` and
  `boundaryField`, every patch group it belongs to (an `inGroups` entry or
  a constraint type such as `wall` or `empty`). Expressions and group names
  add no keys.
- `$variables` stay as written (OpenFOAM reads both files with function
  entries disabled). Only the changed files are written, as plain
  dictionaries without comments.

Not supported yet: `-literalRE`, `-enableFunctionEntries`, `-instance`,
`-parallel`.

### Validation

The `changeDictionary` section of `tests/utilities/openfoam_validation.sh`
runs both tools on a 5x5 cavity (literal keys, expressions and groups in
several orders, new keys, `$variables`, `-subDict`, `-constant`, the time
options and `-disablePatchGroups`) and on every changeDictionary call of
the tutorial Allruns (39 calls, each Allrun replayed with OpenFOAM's mesh
tools). Every file of the case must hold the same tokens. A must-fail
control drops the patch groups on one side.

## splitMeshRegions

```bash
vela splitMeshRegions -cellZones|-cellZonesOnly -overwrite [-defaultRegionName <name>] [-case <dir>]
```

Splits the mesh into regions for multi-region (conjugate heat transfer)
cases, as OpenFOAM's splitMeshRegions does:

- With `-cellZones` a region is a set of cells connected without crossing
  a cell zone boundary (cells in no zone count as one more zone); regions
  are numbered from the lowest cell. With `-cellZonesOnly` each cell zone is
  a region. A region takes its zone's name, else `domain<i>`; with
  OpenFOAM Foundation's `-defaultRegionName <name>` the regions outside
  every zone are `<name>1`, `<name>2`, ... (or `<name>` when there is one).
- Each pair of regions that share faces gets two `mappedWall` patches,
  `<a>_to_<b>` and `<b>_to_<a>` (`sampleMode nearestPatchFace`), after the
  original patches. Interfaces are numbered in the order OpenFOAM's
  128-bucket hash table of region pairs lists them.
- Each region mesh goes to `constant/<region>/polyMesh` with the region's
  faces of the original patches, then its side of each interface (pointing
  out of the region); patches without faces are removed. Zones keep their
  members, sorted. `pointRegionAddressing`, `faceRegionAddressing`
  (±(face+1), negative when flipped), `cellRegionAddressing` and
  `boundaryRegionAddressing` (original patch, -1 for interfaces) map back
  to the original mesh.
- Volume fields of the start time go to `<time>/<region>`: values are
  mapped as subsetMesh maps them, interface patches are `calculated` with
  value 0. `constant/cellToRegion` and `<time>/cellToRegion` hold the
  region of every cell. Regions without `system/<region>/fvSchemes` or
  `fvSolution` get empty ones.

Not supported yet: regions from connectivity alone or face zones
(`-makeCellZones`, `-blockedFaces`, `-useFaceZones`, `-largestOnly`,
`-insidePoint`, ...), writing to a new time (without `-overwrite`), surface
and point fields, more than 128 interfaces.

### Validation

The `splitMeshRegions` section of `tests/utilities/openfoam_validation.sh`
runs both tools on a 6x6 cavity with three cell zones and cells in none
(nonuniform fields on 12 patch types, `-cellZones` and `-cellZonesOnly`) and
on every tutorial whose Allrun calls splitMeshRegions (13 runs, each Allrun
replayed with OpenFOAM up to splitMeshRegions). Every file of the case must
hold the same tokens. A must-fail control splits a case with other zones.

## createBaffles

```bash
vela createBaffles [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]
```

Turns internal faces into baffles (pairs of boundary faces) as OpenFOAM's
createBaffles does, from `system/createBafflesDict`:

- A baffle selects faces with an orientation: `type faceZone` (the zone's
  faces and flipMap; a missing zone selects none) or `type
  searchableSurface; surface plate` (faces whose owner-to-neighbour centre
  segment crosses the plate). Boundary faces of a zone are converted too
  unless `internalFacesOnly` is true.
- Each internal face becomes a master face (the face, on the side the
  orientation points away from) and a slave face (reversed, first vertex
  kept, owned by the other cell). `patchPairs` makes `<baffle>_master` and
  `<baffle>_slave` (coupled types get each other as `neighbourPatch` and
  the baffle as `coupleGroup`); `patches` names them, with further
  `master2`/`slave2` pairs taking copies of converted boundary faces. New
  patches join the baffle's group; an existing patch only receives faces.
- Faces are numbered as OpenFOAM's topology change numbers them: a master
  face keeps its face's place, slave faces and copies come after all other
  faces. Selected faces leave every face zone, and a face zone of the
  baffle's name (replacing one that exists) lists the master (flip 0) and
  slave (flip 1) faces. After converting boundary faces, patches left
  without faces are removed.
- Fields: a new patch takes the baffle's `patchFields` entry for the field
  (wall functions also get the `coupleGroup`), else its constraint type,
  else `calculated` 0. Faces added to an existing patch take their cell's
  value. Every patch field is written as OpenFOAM writes it back
  (`totalPressure`/`fanPressure` with `rho`, `psi`, `gamma` and a value from
  `p0`; `fixedFluxPressure` with gradient 0 and the cell values; `fan`
  jump data on the owner half only; ...).

Not supported yet: `triSurfaceMesh` and other searchable surfaces,
internal faces with more than one master/slave pair, `-parallel`.

### OpenFOAM 13 dictionaries

A dictionary in OpenFOAM 13's form (a baffle with `owner`/`neighbour`,
directly or under `patches`, or `type surface`) is run as OpenFOAM 13 runs
it: the mesh is always overwritten, fields are only changed with `fields
true` (a missing `<field>` is read from `<field>.orig`), a new cyclic is
written with `transformType none`, its faces are ordered with OpenFOAM 13's
coupled-patch walk (the neighbour's faces follow the owner's, from each
region's largest face), every face zone keeps the faces made from its faces
(flipped on reversed faces), and zone files are written in OpenFOAM 13's
form. The `baffles` case of gate `createZones` (createZones then
createBaffles with a cyclic and a wall plate) and the `filter` tutorial give
the same mesh as OpenFOAM 13.

### Validation

The `createBaffles` section of `tests/utilities/openfoam_validation.sh`
runs both tools on a 4x4 cavity (oriented and unoriented zones, patchPairs
with patchFields, an existing patch receiving faces, cyclic with a fan
jump, a plate, ten pressure and value patch types on a nonuniform field,
with and without `-overwrite`) and on every createBaffles call of the
tutorial Allruns, each replayed with OpenFOAM's mesh tools (10 identical;
circuitBoardCooling's STL baffles are refused, and foamyHexMesh's mixer
cannot run here). Every file of the case must hold the same tokens. A
must-fail control compares against a cyclic baffle.

## createZones

```bash
vela createZones [-case <dir>] [-dict <file>] [-clear]
```

OpenFOAM 13's createZones: the zone generators of
`system/createZonesDict` make cell, face and point zones, written to
`constant/polyMesh` in OpenFOAM 13's form (no `type` entry, bools as
`true`/`false`, no flipMap on a face zone without orientation).

- Each top-level entry generates a zone named by its `name` (default: the
  entry) with its `type` (default: the entry's name). It replaces a zone of
  the same name and kind or is appended, and later generators see it.
- Inside a generator, `<zone>;` and a dictionary without `type` look up an
  existing zone (`zoneType` restricts the kind); a dictionary with `type`
  generates a zone that is not stored.
- Generators: `box` (`min`/`max`, `box`, `boxes`), `sphere`, `cylinder` and
  `annulus` (cell centres, face centres or points by `zoneType`, `select
  inside|outside`, optionally only within the zones of `zone`/`zones`),
  `containsPoints`, `lookup`, `face` (`cellFaces` all, inner, outer,
  outerInternal, oriented), `plane` (faces between cells either side of the
  plane, flipped when the owner is above it; `include closest` keeps the
  edge-connected region whose centre is nearest the point), `point`,
  `union`, `difference` and `surface` (`triSurface` OBJ/STL from
  `constant/geometry`, or `plate`: faces whose cell-centre segment crosses
  the surface, oriented by its normal).

Not supported yet: `intersection`, `invert`, `remove`, `set`, `clear`,
`hemisphere`, `truncatedCone`, `insideSurface`, `periodic`, `normal`,
`orient`, `flip`, `moveUpdate`, the oriented face generators on meshes with
coupled patches, `-region`, `-fvMesh`, `-zonesGenerator`, `-parallel`.

### Validation

`tests/utilities/create_zones_validation.sh` (gate `createZones`) compares
the zone files with the ones OpenFOAM 13 wrote for the same two-block mesh
and a dictionary using every supported generator and option (ASCII and
binary, and a second run over the written zones); they must be identical.
CI has no OpenFOAM 13, so the references are stored. A must-fail control
moves a box. The createZones calls of the OpenFOAM 13 tutorials (filter,
roomHeating, injectionChannel, TJunction, TJunctionFan, porousBlockage,
turbineSiting, venturiTube, parshallFlume, boilingBed, bubblePipe) give the
same zone files as OpenFOAM 13 on OpenFOAM 13's blockMesh mesh;
notchedRoller (`#calc` of another dictionary) and trayedPipe
(`#codeStream`) are refused.

## mergeOrSplitBaffles

```bash
vela mergeOrSplitBaffles [-case <dir>] [-region <name>] [-overwrite] [-detectOnly]
```

Merges baffles back into internal faces as OpenFOAM's mergeOrSplitBaffles
does without `-split`:

- Two boundary faces with the same points become one internal face, owned
  by the lower of their two cells and taking that cell's face. Internal
  faces are written upper-triangular; the boundary faces left keep their
  order, and patches that lose all their faces stay with no faces. Points
  and cells do not change (a cavity split by createBaffles merges back to
  the blockMesh mesh).
- The labels of the merged faces go to the faceSet `duplicateFaces` beside
  the mesh read (`constant/polyMesh/sets`), as text, in OpenFOAM's hash
  order. `-detectOnly` writes only this set.
- Face zones keep a merged face where its owner-side face was, with that
  face's flip; labels are renumbered and sorted.
- The mesh and the volume fields go to startTime + deltaT, or with
  `-overwrite` to `constant` and the start time. A patch that loses faces
  keeps the values of the faces left; an emptied patch's value is written
  `nonuniform 0()` (`nonuniform 0` in binary).

Not supported yet: `-split` (duplicating the points of baffles; its point
numbering is not decoded), duplicate faces on coupled patches, entries
other than `value` with per-face data on a patch that loses faces,
`-dict`, `-parallel`.

### Validation

The `mergeOrSplitBaffles` section of
`tests/utilities/openfoam_validation.sh` makes baffles in a 6x5 cavity
with OpenFOAM's createBaffles (on new patches, and on existing patches
with nonuniform and uniform values) and runs both tools on it with and
without `-overwrite`, with `-detectOnly`, and in binary, then replays the
tutorial merges (sphereDrop's Allrun and Allrun-parallel). Every file of
the case must hold the same tokens (the faceSet as an unordered set). A
must-fail control merges another case; `-split` must be refused.

## transformPoints

```bash
vela transformPoints [-case <dir>] [-region <name>] [-time <value>] [-translate <vector>]
                     [-origin <point>] [-rotate '((a)(b))'] [-rotate-angle '((axis) degrees)']
                     [-rollPitchYaw <vector>] [-yawPitchRoll <vector>] [-scale <scalar|vector>]
                     [-rotateFields]
```

Translates, rotates and scales the mesh points as OpenFOAM's
transformPoints does:

- The steps run in a fixed order, whatever the order on the command line:
  `-translate`, then one rotation, then `-scale`. The rotation and the
  scaling are about `-origin` when it is given.
- One rotation is used: `-rotate` (turn vector a onto vector b; b = -a
  reflects through the plane normal to a, as OpenFOAM does), else
  `-rotate-angle`, else `-rollPitchYaw` (Rx(roll) Ry(pitch) Rz(yaw)), else
  `-yawPitchRoll` (Rz(yaw) Ry(pitch) Rx(roll)), all in degrees.
- The time is `-time <value>` or the controlDict start time. The points
  come from the latest `polyMesh/points` at or before it (else
  `constant`); they are written back to `constant` if they came from there,
  else into that time. Points are written with at least 10 digits.
- `-rotateFields` rotates the volume and surface fields of the time when
  there is a rotation: internal values and patch values (other patch
  entries stay as written), every field rewritten as OpenFOAM writes it
  back. Point fields are left alone.

Not supported yet: `sphericalTensor` fields with `-rotateFields`,
`-parallel`.

### Validation

The `transformPoints` section of `tests/utilities/openfoam_validation.sh`
runs both tools on a 4x4 cavity with vector, tensor, symmTensor and
surface fields and a dozen patch types, for every rotation option, the
origin, vector scaling, translation and the `-time` and points-instance
rules; then on every tutorial case meshed by blockMesh alone, rotating,
scaling and translating its mesh and fields (217 identical; 34 refused,
mostly cases whose controlDict `libs` bring patch types written in their
own form, value-less `cyclicAMI` and inlet types evaluated from data; 18
that OpenFOAM itself cannot run here are skipped); then on the 4 tutorial
Allrun calls (identical). Every file of the case must hold the same
tokens. A must-fail control compares against another start time.

Fields are written back the way OpenFOAM writes them: types from
OpenFOAM's finiteVolume library keep only their own entries in their own
order (Function1 constants as `constant X`, values filled in from
`inletValue`, `p0`, `freestreamValue`, ...), patches without faces get
empty lists, surface fields keep only type and value, and other patch
types are written back as they are (as OpenFOAM's generic patch fields
do) unless the controlDict loads libraries, which is refused.

## extrudeMesh

```bash
vela extrudeMesh [-case <dir>] [-dict <file>]
```

Reads `system/extrudeMeshDict` (or `-dict`) and builds a new mesh by
extruding patches of the source case (`sourceCase`, `$FOAM_CASE` for the
case itself) into layers of cells, as OpenFOAM's extrudeMesh does with
`constructFrom patch`. The mesh is written to `constant/polyMesh`; fields
are not touched.

- Models: `linearNormal` (along the point normals), `linearDirection` and
  `wedge` (one layer turned from -angle/2 to angle/2 about the axis; the
  source patch and the exposed patch become `wedge` patches). Coefficients
  come from `<model>Coeffs` (`sectorCoeffs` for wedge), else from the
  dictionary itself. Layer k sits at thickness (1 - r^k)/(1 - r^n) for
  expansion ratio r.
- Layer tops go to the face's own patch, the reversed source faces to
  `exposedPatchName`, the side faces to the patch of the neighbouring
  source boundary face. `flipNormals` reverses the faces first.
- Zones carry over: cells take the zones of the source face's owner cell,
  point layers the zones of their point, faces the zones of their source
  face (side faces: the other face on the edge) with OpenFOAM's flips.
- The mesh is written in the case's `writeFormat` at the source case's
  `writePrecision` (points too).

Refused: `constructFrom mesh` and `surface`, `mergeFaces`, other models
(sector, linearRadial, ...), wedges with points on the axis (OpenFOAM
collapses those edges), and face zones on edges shared by several
source faces.

### Validation

The `extrudeMesh` section of `tests/utilities/openfoam_validation.sh`
extrudes a 4x4 cavity with cell, face and point zones (also with its wall
faces in reverse order) for every model, flips, expansion ratios, several
source patches and an exposed patch that is also a source patch; three
wedges of the climbingRod mesh; and replays every tutorial Allrun that
calls extrudeMesh (snappyHexMesh included) and compares each call (9
identical; the 3 `constructFrom surface` calls are refused). Every
file of the case must hold the same tokens. A must-fail control changes
the thickness by 3%.

## extrudeToRegionMesh

```bash
vela extrudeToRegionMesh [-case <dir>] [-region <name>] [-dict <file>] [-overwrite]
```

Reads `system/extrudeToRegionMeshDict` (or `-dict`) and extrudes the
listed `faceZones` into layers of cells that form a new region mesh
(`region`), as OpenFOAM's extrudeToRegionMesh does for wall films and
pyrolysis panels. The region mesh goes to `<time>/<region>/polyMesh`
(`constant` with `-overwrite`) with the addressing files
cellToPatchFaceAddressing, faceToPatchFaceAddressing,
faceToPatchEdgeAddressing and pointToPatchPointAddressing; empty
`system/[<mesh region>/]<region>/fvSchemes` and `fvSolution` are written if
missing. Fields are not touched.

- Zone faces (flipped members reversed) are extruded along the normalised
  sum of the unit normals of the faces at each point, or with `oneD` along
  each face's own normal (`nonManifold yes` joins columns across two-face
  edges). Layers sit at thickness (1 - r^k)/(1 - r^n) for expansion ratio
  r; `firstCellThickness` is honoured.
- Region patches: the mesh's patches (side faces go to the patch of the
  first non-extruded boundary face on their edge), the coupling patches
  (`<mesh>_to_<region>_<zone>` mappedWall and `<zone>_top` for boundary
  zones; `..._top` and `..._bottom` mappedWall for internal zones), then
  `<zone>_side`, `oneDEmptyPatch` and `<zoneA>_to_<zoneB>`
  nonuniformTransformCyclic pairs between adjacent zones. Empty patches are
  removed. mappedWall offsets are the face centre differences, as OpenFOAM
  computes them (bit for bit, binary files included).
- `adaptMesh true` turns the zone faces of the mesh into the mappedWall
  coupling patches (internal zones become baffles: a copy of each face goes
  to the `_top` patch), numbered as OpenFOAM's topology change numbers
  them, and drops the patches left empty.

Refused: `faceSets`, `faceZonesShadow`, `oneDPolyPatchType wedge` (OpenFOAM
v1912 rejects such wedges), other extrude models, decomposed meshes, zones
on or next to coupled patches, flipped boundary faces with `adaptMesh` and
`patchFaceCentres` files.

### Validation

The `extrudeToRegionMesh` section of `tests/utilities/openfoam_validation.sh`
compares whole cases (region mesh, addressing, adapted mesh, mapped
offsets) for the 7 tutorials that run extrudeToRegionMesh (cylinder,
splashPanel, rivuletPanel, hotBoxes, oppositeBurningPanels in binary,
simplePMMApanel, flameSpreadWaterSuppressionPanel's two calls; the Allrun
steps before it are run with OpenFOAM) and synthetic zones on a sheared
box: an internal plane in both orientations, two adjacent zones, an inner
patch of it, part of a wall, oneD with nonManifold and firstCellThickness,
linearDirection without adaptMesh, a new time directory and `-region`. A
must-fail control changes the thickness by 0.5%.

## createExternalCoupledPatchGeometry

```bash
vela createExternalCoupledPatchGeometry [-case <dir>] [-region <name>] [-regions '(a b)'] [-commsDir <dir>] <patchGroup>
```

Writes `patchPoints` and `patchFaces` for an externalCoupled function
object group into `<commsDir>/<regions>/<patchGroup>` (default `comms`;
the region part is the sorted region names joined by `_`, left out for the
default region alone), as OpenFOAM's utility does. The group selects the
patches whose name matches it (a word, or a regular expression in double
quotes) or, if none does, the patches of matching patch groups. Points are
each patch's in order of first use, at the case's `writePrecision`; faces
use those local numbers.

### Validation

The `createExternalCoupledPatchGeometry` section of
`tests/utilities/openfoam_validation.sh` compares the files byte for byte
for externalCoupledSquareBendLiq and externalCoupledHeater (as their Allrun
scripts call it), `-region`, `-commsDir` and regular-expression groups. A
must-fail control changes VelaCFD's writePrecision.

## faceAgglomerate

```bash
vela faceAgglomerate [-case <dir>] [-region <name>] [-dict <file>]
```

Agglomerates the faces of the boundary patches named in
`constant/[<region>/]viewFactorsDict` (or `-dict`; a relative path is taken
in the region's directory, as OpenFOAM does) for view-factor radiation.
Each entry (a patch name or a regular expression) holds
`nFacesInCoarsestLevel`, `featureAngle` (default 0) and `mergeLevels`
(default 2). Faces are paired level by level with the neighbour that shares
the longest edge length, never across a feature angle, until the patch has
no more than `nFacesInCoarsestLevel` coarse faces, following OpenFOAM
v1912's pairPatchAgglomeration (including its quirks). Writes
`constant/[<region>/]finalAgglom` (the coarse face of every face, per patch;
coupled patches and patches not listed keep their faces) and, with
`writeFacesAgglomeration true`, the field
`<startTime>/[<region>/]facesAgglomeration`. Binary writeFormat is refused.

### Validation

The `faceAgglomerate` section of `tests/utilities/openfoam_validation.sh`
compares both files with OpenFOAM v1912 for multiRegionHeaterRadiation
(bottomAir, topAir), externalSolarLoad, a curved mesh with feature angles
and mergeLevels, a graded box with cyclic patches and 2-D meshes with empty
patches. A must-fail control changes `nFacesInCoarsestLevel`.

## viewFactorsGen

```bash
vela viewFactorsGen [-case <dir>] [-region <name>]
```

Computes the view factors between the agglomerated faces (from
`vela faceAgglomerate`) of the patches named `viewFactorWall` or in the
`viewFactorWall` group, as OpenFOAM v1912 does for the `viewFactor`
radiation model. Each agglomeration is one coarse face; rays run between
the coarse faces that face each other and are blocked by the triangulated
view-factor patches (a hit on the face's own agglomeration is shot again
from the hit point, up to 10 times). Visible pairs get the area-integrated
3-D view factor over their fine faces, or the crossed-strings formula on
2-D meshes. Writes `constant/[<region>/]F`, `globalFaceFaces`,
`visibleFaceFaces` and `mapDist`, and with `writeViewFactorMatrix true` the
field `<startTime>/[<region>/]viewFactorField`; `dumpRays true` also writes
`allVisibleFaces.obj`. Serial only; refuses coupled patches with faces,
wedge and 1-D meshes, and binary writeFormat. `maxDynListLength` (default
100000) limits the number of rays, as in OpenFOAM.

Known gap: OpenFOAM finds ray hits through an octree. VelaCFD tests the
triangles in order and, like OpenFOAM, lets a later triangle win a tie
(a ray that grazes a wall or crosses a shared edge). Where OpenFOAM's
octree visits the two tied triangles in different boxes, the result can
differ for that one ray. This has not happened on any gate case.

### Validation

The `viewFactorsGen` section of `tests/utilities/openfoam_validation.sh`
compares all files with OpenFOAM v1912 after OpenFOAM's faceAgglomerate:
multiRegionHeaterRadiation (bottomAir, topAir, including rays that are shot
again), externalSolarLoad, a curved mesh, an L-shaped room where walls hide
each other, and a 2-D mesh. A must-fail control removes one patch from the
`viewFactorWall` group in VelaCFD's copy.

## mirrorMesh

```bash
vela mirrorMesh [-case <dir>] [-dict <file>] [-overwrite]
```

Mirrors the mesh about the plane of `system/mirrorMeshDict` (or `-dict`)
and joins the copy to the original, as OpenFOAM v1912 does. The plane is
`planeType pointAndNormal` (`point`/`basePoint`, `normal`/`normalVector`),
`planeEquation` (`a b c d`) or `embeddedPoints` (`point1..3`). Points
within `planeTolerance` of the plane are moved onto it and shared by both
halves; boundary faces made only of such points become internal faces.
Faces are ordered as OpenFOAM orders them: per cell its owned internal and
on-plane faces, the mirrored internal faces, then per patch its faces and
their mirrors (a patch left empty is kept). Zones are dropped (empty zone
files are written) and fields are not changed. Without `-overwrite` the
mesh goes to the next time. Refuses hexRef8 refinement data.

### Validation

The `mirrorMesh` section of `tests/utilities/openfoam_validation.sh`
compares the mesh with OpenFOAM v1912 for ellipsekkLOmega (its X then Y
mirrors, as its Allrun.pre, and a new time) and the cavity with a cell
zone mirrored about a plane equation, embedded points, a plane inside the
mesh and in binary format. A must-fail control changes the plane tolerance.

## polyDualMesh

```bash
vela polyDualMesh [-case <dir>] [-overwrite] [-splitAllFaces] [-concaveMultiCells] [-doNotPreserveFaceZones] <featureAngle>
```

Converts the mesh to its polyhedral dual, as OpenFOAM v1912 does: one cell
per mesh point, so a tetrahedral mesh becomes a polyhedral one with about a
fifth of the cells. Boundary edges between patches, non-manifold boundary
points and boundary edges whose faces meet at more than `featureAngle`
degrees are kept as features, so the dual keeps the domain's shape and its
patches. `-concaveMultiCells` gives points on concave feature edges one cell
per original cell, `-splitAllFaces` makes one dual face per original face
crossed. faceZones are preserved by treating their faces, edges and points
as features (unless `-doNotPreserveFaceZones`); cellZones, faceZones and
pointZones carry over as OpenFOAM's topology change keeps them. The points,
faces, cells, their numbering and the debugging `.obj` files are the same as
OpenFOAM's. Volume fields of the start time are mapped (a dual cell takes
the average of the cells around its point, a patch face the value of the
face it was made from) and written to the new time, or the start time with
`-overwrite`. Surface and point fields and coupled patches are refused.

### Validation

The `polyDualMesh` section of `tests/utilities/openfoam_validation.sh`
compares the mesh, zones, fields, `.obj` files and log with OpenFOAM v1912
on perturbed tetrahedral, hexahedral and L-shaped meshes
(`tests/utilities/poly_dual_cases.py`) with zones from topoSet and
nonuniform fields, every option, a binary case and pitzDaily with its
tutorial fields. A must-fail control changes the feature angle.

## refineHexMesh

```bash
vela refineHexMesh [-case <dir>] [-region <name>] [-overwrite] <cellSet>
```

Splits the hexahedra of a cellSet 2x2x2 (hexRef8) with the engine behind
adaptive mesh refinement, numbering points, faces and cells as OpenFOAM
v1912 does, and writes the mesh with `cellLevel`, `pointLevel`,
`level0Edge` and `refinementHistory` (in OpenFOAM's compacted order) to
constant (`-overwrite`) or the next time; the written mesh's `sets` are
removed. Cells that are not hexahedra may be present but not refined.
Refused: `-minSet`, meshes that are already refined, zones, and fields in
the start time (OpenFOAM would map them).

### Validation

The `refineHexMesh` section of `tests/utilities/openfoam_validation.sh`
compares the mesh files with OpenFOAM v1912 for pipeCyclic (as its Allrun,
with cyclic patches and prism cells), the 2-D cavity (in place and to a new
time) and a skewed, graded 3-D box. A must-fail control drops a cell from
VelaCFD's cellSet.

## mergeMeshes

```bash
vela mergeMeshes [-overwrite] [-masterRegion <name>] [-addRegion <name>] [-resultTime <time>]
                 <masterCase> <addCase>
```

Appends the mesh of `<addCase>` to the mesh of `<masterCase>`, as
OpenFOAM's mergeMeshes does. Nothing is stitched: coincident points and
faces stay separate.

- Points, cells and internal faces: the master's, then the added ones.
- Patches: the master's, then the added mesh's other patches. A patch of
  the same name and type is shared (the master's entry kept); one of the
  same name but another type is added as `<name>_<addCase directory>`.
  Each patch holds the master's faces, then the added ones; patches
  without faces are kept. Entries are written as OpenFOAM writes them.
- Zones: the master's, then the added mesh's new names, members
  renumbered and sorted (face flips follow).
- Fields are not touched. The mesh goes to the master's start time plus
  deltaT (or `-resultTime`), or to `constant` with `-overwrite`, in the
  master's format but at the added case's `writePrecision` (OpenFOAM's
  default precision is that of the controlDict read last).

Refused: meshes in time directories, coupled patches (cyclic, cyclicAMI,
processor), `-parallel`.

### Validation

The `mergeMeshes` section of `tests/utilities/openfoam_validation.sh`
merges two cavity meshes (both ways round), with zones on both sides,
clashing patch types, patches without faces, generic patch types, other
regions, start times, precisions, `-resultTime` and an absolute add-case
path; then replays every tutorial Allrun that calls mergeMeshes (all 6
identical). Every file of the
case must hold the same tokens. A must-fail control merges another mesh.

## reconstructParMesh

```bash
vela reconstructParMesh [-case <dir>] [-region <name>] [-constant] [-time <ranges>] [-latestTime]
                        [-withZero] [-noZero] [-mergeTol <tol>] [-fullMatch] [-cellDist]
```

Joins the processor meshes of a decomposed case into one mesh by matching
their processor faces geometrically, and writes `pointProcAddressing`,
`faceProcAddressing`, `cellProcAddressing` and `boundaryProcAddressing`
into every processor so that `reconstructPar` can then join the fields, as
OpenFOAM's reconstructParMesh does. Use it when the processor meshes were
changed in parallel (snappyHexMesh, refineMesh, ...). The merged mesh is
numbered exactly as OpenFOAM v1912 numbers it:

- the processor meshes are merged pairwise in a tree (0+1, 2+3, ..., then
  0+2, 4+6, ..., then 0+4, ...);
- in each merge the cells are the first mesh's, then the second's; the
  points are those of the matched faces (in the order they first appear
  on the first mesh's processor patches), then the first mesh's other
  points, then the second's; matched faces become internal faces with the
  first mesh's vertex order, and the internal faces are put in
  upper-triangular order;
- matched faces: the first mesh's processor patches to a processor of the
  second mesh against the second mesh's `procBoundary<a>to<b>` patches
  back; with `-fullMatch`, every boundary face of the second mesh whose
  centre lies within the matching distance of one of the first mesh;
- patches by name, the first mesh's then the second's new ones; processor
  patches left without faces are removed; zones by name, members sorted.

The matching distance is `-mergeTol` (default 1e-7) times the size of the
bounding box of all processor points; with ASCII output a `-mergeTol` finer
than the write precision stops with OpenFOAM's error (use `-mergeTol 1e-6`
at the default precision). The default times are all processor times but
`constant` and 0 (`-constant` and `-withZero` add them); a time whose
processor0 has no `polyMesh/faces` is skipped. The mesh goes to
`<time>/polyMesh` of the case (sets there removed, empty zone files
written) at the case's `writeFormat` and `writePrecision`. `-cellDist`
writes `<time>/cellDecomposition` and the `cellDist` field (time 0 for
`constant`).

Refused: processorCyclic patches (cyclics split between processors).
OpenFOAM v1912 leaves them in the merged mesh with their faces, which is
not a usable mesh; keep cyclics on one processor (`preservePatches` in
decomposeParDict) or join the original mesh with `vela reconstructPar`.

### Validation

The `reconstructParMesh` section of `tests/utilities/openfoam_validation.sh`
reconstructs a sheared, graded box with cell, face (flipped) and point
zones decomposed into 5 to 8 processors by simple and hierarchical (trees
of every shape), with `-fullMatch`, binary output and `-cellDist`; the
same box refined by `refineMesh -parallel` (split processor faces, the
mesh in a new time) with the default times, `-latestTime`, `-constant`,
`-withZero` and `-time`; a second region with a mapped wall; and
channel395 with preserved cyclics. Every file of the case (merged mesh,
zones, addressing of every processor, cellDist) must hold the same tokens.
A must-fail control reconstructs another decomposition; split cyclics must
be refused.

## renumberMesh

```bash
vela renumberMesh [-case <dir>] [-dict <file>] [-region <name>] [-overwrite]
```

Renumbers the cells to reduce the bandwidth, as OpenFOAM's renumberMesh
does with its default `CuthillMcKee` method:

- Cells are numbered breadth first from the first cell with the fewest
  neighbours (again for each separate piece of the mesh), each cell's
  neighbours taken in index order.
- Internal faces follow in upper-triangular order of the new cells, turned
  round where needed; boundary faces and points keep their order.
- Zones and sets are renumbered (zones sorted, face zone flips following
  turned faces); snappyHexMesh's `cellLevel` follows its cells.
- The start time's volume, surface and point fields are mapped (surface
  values are not negated on turned faces) and written back as OpenFOAM
  writes them. The mesh and fields go to the start time with
  `-overwrite`, else to the start time plus deltaT.

Refused: other methods and dictionary options (`random`, `reverse`,
`sortCoupledFaceCells`, ...), time options, `-parallel`, processor
patches.

### Validation

The `renumberMesh` section of `tests/utilities/openfoam_validation.sh`
renumbers the cavity with its cells shuffled (five seeds) with zones,
sets and volume, surface and point fields, a mesh of two separate pieces,
the 20x20 cavity and a case with a renumberMeshDict; then replays every
tutorial Allrun that calls renumberMesh serially (the 4 calls the replay
reaches are identical). Every file of the case
must hold the same tokens. A must-fail control renumbers another
shuffle.

## refineMesh

```bash
vela refineMesh [-case <dir>] [-dict <file>] [-all] [-region <name>] [-overwrite]
```

Splits the cells of a cellSet in one or more directions, as OpenFOAM's
refineMesh does with `system/refineMeshDict` (`set`, `coordinateSystem
global`, `globalCoeffs`, `directions`, `useHexTopology`, `geometricCut`):

- The directions are applied one at a time in the order normal, tan1,
  tan2; each pass splits every cell of the set in two and adds the new
  cells to the set.
- Topological cuts (hexahedra) go through the middle of the four edges
  parallel to the edge best aligned with the direction; geometric cuts
  (`geometricCut true`) go through the plane at the cell centre normal to
  the direction.
- Cells, faces and points are numbered as OpenFOAM numbers them; zones
  follow their cells and faces. Writes `sets/refinedCells` and
  `<time>/polyMesh/cellMap`; fields are left as they are. The mesh goes to
  `constant` with `-overwrite`, else to the start time plus deltaT.
- Without a dictionary (or with `-all`) every cell of a 2-D mesh is split
  in its two directions.

Refused: three directions with `useHexTopology true` and `-all` on 3-D
meshes (OpenFOAM uses its hexRef8 refinement there), `patchLocal` and
`fieldBased` coordinate systems, `writeMesh true`, non-hexahedral cells
for topological cuts, cuts OpenFOAM resolves in further iterations
(neighbouring cells cutting a shared edge at different places, planes
passing close to a vertex), coupled and wedge patches, `-parallel`.

### Validation

The `refineMesh` section of `tests/utilities/openfoam_validation.sh`
refines 2-D and 3-D cavities (some with shuffled cells, some graded) with
random cellSets, zones and every looper and direction combination, a
rotated coordinate system, a new time, 17-digit points, `-all` and no
dictionary; then replays every tutorial Allrun that calls refineMesh
(34 calls identical, including DTCHull, boatAndPropeller, the throttles
and discInReversedVortexFlow; the hexRef8, fieldBased, wedge and
near-vertex calls are refused). Every file of the case must hold the same
tokens. A must-fail control refines another cellSet.

## setAlphaField

```bash
vela setAlphaField [-case <dir>]
```

Sets a volume fraction field from a shape, as OpenFOAM's setAlphaField
does with `system/setAlphaFieldDict` (`field`, `type` plane, sphere,
cylinder or sin, `origin`, `direction`, `radius`, `up`, `period`,
`amplitude`):

- Every mesh point gets a signed distance-like value, positive inside the
  phase: plane `-(x - o).n`, sphere `r - |x - o|`, cylinder `r - `
  (distance to the axis), sin `A sin(2 pi (x - o).d / period) - (x - o).up`.
- Cells entirely inside get 1; cut cells get the volume fraction of their
  inside part (faces cut along their edges, closed by the cut polygon);
  cells with no point inside keep their value, as in OpenFOAM.
- Boundary values: a cut face gets its inside area fraction, a face
  entirely inside 0 (as OpenFOAM writes it), other faces keep their value.
  The field is written with 18 significant digits.

Refused: cut cells with warped faces (OpenFOAM's cut differs there by
about 1e-5), faces cut more than once, a cylinder direction that is not a
unit vector when OpenFOAM would stop with a floating point exception,
options other than `-case`.

### Validation

The `setAlphaField` section of `tests/utilities/openfoam_validation.sh`
sets fields on cubes, skewed and flat (2-D) meshes with every shape,
including surfaces passing exactly through mesh points, every common
patch type and a quoted field name; then replays every tutorial Allrun
that calls setAlphaField (6 calls identical). Values must agree to 1e-10
relative. A must-fail control uses another radius.

## surfaceFeatureExtract

```bash
vela surfaceFeatureExtract [-case <dir>]
```

Extracts the feature edges of every surface named in
`system/surfaceFeatureExtractDict`, as OpenFOAM's surfaceFeatureExtract
does, and writes `constant/triSurface/<name>.eMesh` and
`constant/extendedFeatureEdgeMesh/<name>.extendedFeatureEdgeMesh` (and the
OBJ files of `writeObj yes`). Surfaces are read from `constant/triSurface`
(ASCII or binary STL, OBJ, gzipped or not). Entries: `extractionMethod
extractFromSurface`, `includedAngle` (also in `extractFromSurfaceCoeffs`),
`subsetFeatures` (`nonManifoldEdges`, `openEdges`, `plane`),
`trimFeatures` (`minElem`, `minLen`), `baffles`, `writeObj`.

- STL points are merged as OpenFOAM merges them (single-precision
  coordinates, 1e-13 tolerance); OBJ `g` groups and STL solids are regions.
- Features: open edges, edges of more than two faces and edges between
  regions, then edges whose faces meet at an angle sharper than
  `includedAngle`, split into external and internal; points with three or
  more feature edges, or two at a sharp angle, are feature points (convex,
  concave or mixed).
- The files are written in OpenFOAM's order and layout, in the case's
  `writeFormat` and `writePrecision`.

Refused: other extraction methods, `geometricTestOnly yes`, `insideBox` and
`outsideBox` subsets, intersections, `closeness`/`curvature`/
`featureProximity`/`writeVTK`, `nonManifoldEdges no` on a surface with
edges of more than two faces, polygon faces, binary STL facet attributes,
`trimFeatures` together with a subset that removes edges, and trimming
decisions on feature lines made only of sharp corners where OpenFOAM's
rule is not known; options other than `-case`.

### Validation

The `surfaceFeatureExtract` section of
`tests/utilities/openfoam_validation.sh` runs synthetic cases
(`make_feature_surfaces.py`: STL solids and OBJ groups, mixed feature
points, a non-manifold fin, open edges, a degenerate face, merged STL
points, plane and open-edge subsets, baffles, binary output and binary STL,
trimFeatures on flat grids), then replays every tutorial Allrun that calls
surfaceFeatureExtract. The outputs must agree byte for byte after their
headers (OBJ files after their date line). A must-fail control uses
another included angle.

## foamListTimes and foamListRegions

```bash
vela foamListTimes [-case <dir>] [-time <ranges>] [-latestTime] [-constant]
    [-withZero] [-noZero] [-processor] [-rm] [-verbose]
vela foamListRegions [-case <dir>] [regionType ...]
```

What scripts such as `latestTime=$(foamListTimes -latestTime)` and
`for region in $(foamListRegions solid)` need, matching OpenFOAM v1912:

- foamListTimes lists `constant/` (when it exists) and every directory
  whose name reads as a number, sorted by value, then selects as
  OpenFOAM's time selector: all by default; `-latestTime` the last one;
  `-time` the times inside `a:b`, `:b`, `a:` ranges plus the time nearest
  each single value (and the latest one with `-latestTime`).
  `constant/` is kept only with `-constant`, and `0/` only with
  `-withZero` (never with `-noZero`), even when `-latestTime` or `-time`
  chose it: on a case with only `0/`, `-latestTime` prints nothing.
  `-processor` lists `processor0/`; `-rm` deletes the selected directories
  (in every processor directory with `-processor`).
- foamListRegions prints the region names of `constant/regionProperties`,
  region types in alphabetical order, or those of the types given in that
  order (an unknown type is reported on standard error).

### Validation

The `foamList` section of `tests/utilities/openfoam_validation.sh`
compares 13 selections (and what two `-rm` runs leave) on a case with odd
time names (`1e-05`, `1.5e+2`, `007`, `0.orig`) and processor directories,
plus a must-fail control, and foamListRegions with four argument sets on
every tutorial that has `constant/regionProperties`: all identical.

## createZeroDirectory

```bash
vela createZeroDirectory [-case <dir>] [-templateDir <dir>] [-parallel]
```

Writes the `0/` fields the case's solver and turbulence model need, from
`system/[<region>/]caseProperties` and OpenFOAM's case set-up templates,
as OpenFOAM v1912's createZeroDirectory does. The templates are
OpenFOAM's own files: `$WM_PROJECT_DIR/etc/caseDicts/createZeroDirectoryTemplates`
or `-templateDir` (VelaCFD does not ship them; without either it refuses).

- Fields: `solvers/<application>` (`fluidFields`, `solidFields` for the
  solid regions of `constant/regionProperties` when `multiRegion`), plus
  the fields of `models/turbulence/<model>` (the RAS or LES model of
  `constant/[<region>/]turbulenceProperties`, else laminar).
- Patch entries: `boundaryConditions/<fluid|solid>/<category>` merged with
  the solver type's version; `OPTIONS` pick sub-dictionaries of the
  `*Options` files by the condition's `options`; `VALUE` stands for the
  condition's `values`. A patch takes the last condition whose `patches`
  names it, matches it (quoted pattern) or names one of its groups;
  constraint patches get their own type and the internal field's value.
- Output: the dictionary re-read with the caseProperties included and every
  `${...}` expanded, written as OpenFOAM writes dictionaries (single-space
  tokens, 6 digits); other caseProperties top-level entries stay, first.
- The boundary file is rewritten: zero-face patches dropped (summed over
  processors), non-constraint, non-mapped patches typed `wall` (category
  wall) or `patch`; header format follows `writeFormat`.
- `-parallel` writes every `processor*` directory.

Refused: meshes in time directories, `writeCompression`, binary boundary
files holding numbers other than labels, dictionary entries in the
templates. Unknown categories, types and options, undefined patches and
VALUEs the condition does not set stop as in OpenFOAM.

### Validation

The `createZeroDirectory` section of `tests/utilities/openfoam_validation.sh`
compares the log, every field and the rewritten boundary files on the three
tutorials (cavity; motorBike and snappyMultiRegionHeater with boundary
files standing in for the snappyHexMesh meshes), kEpsilon and laminar
variants with pattern/group selectors and extra caseProperties entries,
`-parallel`, three cases both tools stop on, and a must-fail control: all
identical.

## PDRsetFields

```bash
vela PDRsetFields [-case <dir>] [-dict <file>] [-time <name>] [-dry-run]
```

Prepares a PDRFoam case from obstacle dictionaries, as OpenFOAM v1912's
PDRsetFields does. `system/PDRsetFieldsDict` names the obstacle files
(`obsFileDir`, `obsFileNames`; `<case>` is expanded) and the options
(`overlaps`, `Cb_r`, `Cd_s`, `blockedFacePar`, `two_d`, `yCyclic`,
`newFields`, `outerCombFac`, `deluge`, `UPatchBc` and the rest). Each
obstacle file holds groups (`groupId`, `locations`, `enabled`, `scale`)
of `box`, `cyl`/`cylinder`, `diag`/`diagbeam`, `wallbeam`,
`grating`/`grate`, `louver`/`louvre` and `patch` obstacles. The tool
places and trims the obstacles to the PDRblock of
`system/PDRblockMeshDict`, writes them to `VTK/Obstacles.vtp`, adds the
block/cylinder, block/block and triple intersection blocks, and
accumulates porosity, area blockage, drag, obstacle counts and length
scales on the i-j-k grid. It writes the PDRFoam fields of the time
directory (`betav`, `Lobs`, `Aw`, `CR`, `CT`, `Nv`, `nsv`, `Bv`, `betai`,
`Blong`, `Ep`, uniform `b`, `k`, `epsilon`, ...), the blocked face and cell
sets, `system/PDRMeshDict` and `panelList`, all laid out as OpenFOAM
writes them. The v1912 arithmetic is kept as it is, including its
order-dependent scratch arrays and the cuboid trim that measures the
overhang from the obstacle origin.

The legacy obstacle and mesh tables (`-legacy`, `legacyObsSpec`,
`legacyMeshSpec`), an `outer` region, a missing time directory (where
OpenFOAM silently writes no fields) and a mesh in a time directory are
refused.

### Validation

The `PDRsetFields` section of `tests/utilities/mesh_conversion_validation.sh`
compares every written file, the log and the VTK obstacles byte for byte
for the simplePipeCage tutorial and synthetic obstacle sets
(`tests/utilities/make_pdr_case.py`). The sets cover overlapping, porous and
partly outside boxes, gratings, x/y/z cylinders, diagonal beams, patches,
louvres, groups and every option, plus `-time`, `-dry-run` and no
obstacles: all identical. It also runs a must-fail control and three cases
both tools reject.

## PDRblockMesh

```bash
vela PDRblockMesh [-case <dir>] [-dict <file>] [-noClean] [-time <time>]
```

Writes a rectilinear polyMesh from `system/PDRblockMeshDict`, as OpenFOAM
v1912's PDRblockMesh does: for each of `x`, `y`, `z` the control `points`
(times `scale`), `nCells` per segment and optional expansion `ratios`
(negative means the inverse); `boundary` entries name a type and the block
faces they take (0/1 x-min/max, 2/3 y, 4/5 z); the faces no entry takes go
to `defaultPatch` (`defaultFaces`, `empty`). Point, face and patch order,
the boundary file and the log are OpenFOAM's (duplicate, invalid and
already-used faces are ignored with its warnings).

### Validation

The `PDRblockMesh` section of `tests/utilities/openfoam_validation.sh`
compares the mesh and the log for the three tutorials that run it and 11
variants (no ratios, uniform lists, scale, default patch, ignored faces,
one-cell segments, non-monotonic and miscounted inputs, `-time`, `-noClean`,
`-dict`): all identical.

## chemkinToFoam

```bash
vela chemkinToFoam [-newFormat] <CHEMKINFile> <CHEMKINThermodynamicsFile> \
    <CHEMKINTransport> <FOAMChemistryFile> <FOAMThermodynamicsFile>
```

Converts a CHEMKIN III mechanism and thermodynamics file (and an
OpenFOAM-format transport dictionary, e.g. `".*" { transport { As 0; Ts 0; } }`)
into the `reactions` and `thermo` files of OpenFOAM's
`foamChemistryReader`, as OpenFOAM v1912's chemkinToFoam does: the same
bytes.

- The CHEMKIN files are tokenised as OpenFOAM's scanner does (longest
  match, fixed-width thermo records, `!` comments, `&` continuations);
  ELEMENTS (with isotope weights), SPECIES, THERMO [ALL] and REACTIONS
  [units] sections, in either file.
- Reactions: irreversible `=>`, reversible `=`/`<=>`, `REV` (non-equilibrium
  reversible); `+M` third bodies with efficiencies, `(+M)`/`(+specie)`
  fall-off with `LOW` (unimolecular) or `HIGH` (chemically activated) and
  Lindemann, `TROE` (3 or 4 coefficients) or `SRI` (3 or 5); `LT`/`RLT`
  Landau-Teller, `JAN` Janev, `FIT1` power series; `FORD`/`RORD` orders,
  `UNITS`, `DUP`. A is converted to kmol/m^3 units, Ta = E/R in the
  reaction's energy units.
- Thermo: JANAF coefficients (through OpenFOAM's x R / R round trip),
  molecular weights from CHEMKIN's periodic table, Sutherland `As`/`Ts`
  from the transport dictionary, element counts; species in OpenFOAM's
  hash-table order.
- `-newFormat`: specie names may contain spaces (read as `_`).

Errors stop as in OpenFOAM (unknown species, elemental imbalance, wrong
coefficient counts, unsupported `HV`/`TDEP`/`EXCI`/`MOME`/`XSMI`). The
solvers read CHEMKIN files directly too (`chemistryReader chemkinReader`,
see [chem.md](chem.md)).

### Validation

The `chemkinToFoam` section of `tests/utilities/openfoam_validation.sh`
compares both files byte for byte on every tutorial CHEMKIN set (gri, h2,
ic8h18, nc7h16, GRI-Mech of the reactingFoam tutorials: up to 3796
reactions and 1406 species), a crafted mechanism using every rate type and
keyword in four energy units with and without `-newFormat`, and checks
that both tools stop with the same message on 11 faulty mechanisms: all
identical.

## patchSummary

```bash
vela patchSummary [-case <dir>] [-region <name>] [-time <ranges>] [-latestTime]
    [-constant] [-noZero] [-expand] [-parallel]
```

Prints the boundary condition type of every field on every patch, as
OpenFOAM v1912's patchSummary does (the same log from `Create time` on):

- Times: all time directories, `0/` included (`-noZero` drops it),
  `constant/` with `-constant`; `-time`/`-latestTime` as foamListTimes.
  With none, a warning and `constant`.
- Fields: the vol and point fields of the time directory, by file name
  (backup names such as `*~`, `*.bak`, `*.old` skipped, `.gz` stripped),
  listed class by class. Files without a `FoamFile` header get OpenFOAM's
  warning (absolute path, line of the first token, header template), in
  directory order.
- Types: the patch entry's type, or `generic` when OpenFOAM's tool does
  not know it: patchSummary links only the finiteVolume, meshTools and
  generic patch field libraries, plus the controlDict `libs` (a table of
  the types each tutorial library adds, per field class, was extracted
  from OpenFOAM). Unknown patch types print as `genericPatch`. Point
  fields whose type does not fit a constraint patch take the patch's type.
- Patches whose fields all have the same types are combined: patches not
  covered by a whole patch group are printed, then the groups (OpenFOAM's
  hash-table order of `inGroups` names: lookup3 string hash, 16 buckets,
  newest first), then the types. `-expand` prints every patch.
- `-parallel` prints `processor0`'s summary (what OpenFOAM's master
  prints).

Cases OpenFOAM stops on are refused: inconsistent patch and field types,
constraint conditions on other patch types, wall functions on non-wall
patches, unknown conditions without `value`, `turbulentDFSEMInlet`
without `constant/boundaryData`, meshes in time directories, and libraries
whose types are not in the table.

### Validation

The `patchSummary` section of `tests/utilities/openfoam_validation.sh`
compares the logs (lines OpenFOAM's libraries print while reading, such
as `Overriding DebugSwitches`, are ignored) on every fourth tutorial with
a blockMeshDict, plus cases for patch groups, `-expand`, the time options,
regions, `-parallel`, compressed and header-less files, and a must-fail
control. A sweep of the 291 blockMesh tutorials whose mesh builds: 268 identical, 17 where
both tools stop, 4 refused (time-dependent mesh, unknown libraries, a
controlDict variable VelaCFD cannot expand) and 2 coded conditions
OpenFOAM will not compile as root.

## foamDictionary

```bash
vela foamDictionary [-entry <name>] [-keywords] [-value] [-set <value>]
    [-add <value>] [-remove] [-diff <dict>] [-expand] [-precision <n>] <dict>
```

Prints, queries and changes a dictionary file as OpenFOAM's foamDictionary
does, so that tutorial `Allrun` scripts and scripts such as
`foamDictionary -entry numberOfSubdomains -value system/decomposeParDict`
give the same answers. The file is read with its `FoamFile` header kept as
the first entry, `#include` files and `$variables` expanded and comments
dropped; whatever is printed or written back is that dictionary in
OpenFOAM v1912's layout:

- an entry is its keyword (quoted if it was quoted) padded to column 16,
  its tokens separated by single spaces (`uniform ( 1 0 0 )`,
  `[ 0 1 -1 0 0 0 0 ]`), then `;`; sub-dictionaries are indented by 4;
  top-level entries are separated by blank lines;
- numbers are written at 6 significant digits (or `-precision`), so
  `-set` on a file rounds every longer number in it, as OpenFOAM does;
  integers beyond 32 bits become scalars (`2.5e+09`);
- `List<T>` values are written `N{x}` when uniform, on one line up to 10
  elements, else one element per line;
- `-entry a.b.c` (also `a/b/c`, `a:b:c`) finds an entry as OpenFOAM's
  scoped search does, regular expression keywords included; `-set`
  replaces an entry in place (a dictionary is replaced whole) or appends
  it, `-add` appends a new entry, `-remove` deletes it; the changed file
  is written back whole, with VelaCFD's banner instead of OpenFOAM's.
  `-diff` drops the entries equal to those of another dictionary.

Refused: printing or rewriting a file whose `#includeFunc` or
`#includeModel` lines OpenFOAM would expand from its own `etc` templates
(queries of other entries work), whole-file output of files with `#eval`
(OpenFOAM rounds the substituted values), `$variables` VelaCFD cannot
resolve (OpenFOAM sometimes skips them), files that are a bare list,
quotes in `-entry` names, and
`-diff-etc`, `-includes`, `-disableFunctionEntries`.

### Validation

The `foamDictionary` section of `tests/utilities/openfoam_validation.sh`
compares the output, the exit status and the rewritten file for 29
command lines on tutorial cases (every option above, missing entries,
patterns, sub-dictionary values, `-add` of an existing key), a must-fail
control, and every third tutorial dictionary printed whole. Over all
6363 tutorial dictionaries OpenFOAM can read: 6323 identical, 40 refused
(#includeFunc, #eval, nested or undefined variables, a bare list, a
malformed header), none different.

## surfaceTransformPoints

```bash
vela surfaceTransformPoints [-translate <vector>] [-origin <point>]
    [-rotate '((a)(b))'] [-rotate-angle '((axis) degrees)']
    [-rollPitchYaw <vector>] [-yawPitchRoll <vector>]
    [-scale <scalar|vector>] <input> <output.obj>
```

Moves the points of a surface as OpenFOAM's surfaceTransformPoints does.
The output OBJ matches OpenFOAM v1912 byte for byte (apart from the date
line):

- the operations run in a fixed order whatever the command line order:
  `-translate`, minus `-origin`, one rotation (`-rotate`, else
  `-rotate-angle`, else `-rollPitchYaw`, else `-yawPitchRoll`), `-scale`
  (one or three factors), plus `-origin`. The origin is taken off and put
  back even when nothing rotates or scales (this can change the last
  digit);
- OBJ input keeps polygons: `v` lines, `g` groups (faces before the first
  group form `zone0`, a group given twice is gathered by a stable sort,
  empty groups stay), `f` lines with 3 or more vertices (`a/b/c` uses
  `a`), `\` line continuations; other records are skipped;
- STL input (ASCII or binary, `.gz` too): coincident vertices are merged
  as OpenFOAM's `mergePoints` does, which numbers the points by their
  distance from the origin; solids are zones (`solid` when unnamed), each
  binary facet attribute is a zone `zone<i>`; faces are sorted by zone;
- the OBJ lists the zones in a header, the points at 6 significant digits
  and the faces of each zone after `g <name>`.

Refused: output formats other than OBJ, input formats other than OBJ and
STL, relative (negative) OBJ face indices.

### Validation

The `surfaceTransformPoints` section of
`tests/utilities/openfoam_validation.sh` runs both tutorial commands
(distributedTriSurfaceMesh on the refined box, decompositionConstraints'
`blob.stl.gz`), an OBJ with polygons, ungrouped faces, repeated and empty
groups under every rotation option and both scale forms, ASCII and binary
STL with several solids, and every tutorial OBJ/STL surface under 2 MB
with all operations combined: 105 files, all identical. A must-fail
control transforms another refinement level.

## surfaceRefineRedGreen

```bash
vela surfaceRefineRedGreen <input> <output>
```

Splits every triangle of a surface into four through its edge midpoints,
as OpenFOAM's surfaceRefineRedGreen does, and writes the result in the
format of the output's extension. The files match OpenFOAM v1912 byte for
byte (apart from the date line of OBJ and VTK files):

- points: the input's used points in order of first use by the faces,
  then the edge midpoints `0.5 (a + b)` in order of first use (face by
  face, edges `(f0 f1)`, `(f1 f2)`, `(f2 f0)`);
- each face `(f0 f1 f2)` with midpoints `m0 m1 m2` of those edges becomes
  `(m0 f1 m1) (m1 f2 m2) (m2 f0 m0) (m0 m1 m2)`, keeping its region;
- the input is read as `surfaceFeatureExtract` reads it (OBJ groups and
  STL solids are regions); regions without a name become `zone<i>` (OBJ),
  `solid` (ASCII STL) or `patch<i>` (binary STL);
- OBJ and VTK output group the faces by region; ASCII STL keeps the face
  order with one solid per run of a region; binary STL stores the region
  as the facet attribute. Numbers are written to 6 significant digits.

Refused: other surface formats (`.gz`, `.vtk` input, `.ftr`, `.gts`, ...)
and polygon faces.

### Validation

The `surfaceRefineRedGreen` section of
`tests/utilities/openfoam_validation.sh` refines a two-region OBJ into
every output format, the distributedTriSurfaceMesh tutorial's chain
(four levels and VTK output) and every tutorial OBJ and STL surface under
2 MB (every fourth also into ASCII and binary STL): 154 files, all
identical. A must-fail control refines another level.

## gmshToFoam

```bash
vela gmshToFoam [-case <dir>] [-region <name>] [-keepOrientation] <file.msh>
```

Converts a Gmsh mesh to `constant/polyMesh` as OpenFOAM v1912 does. Reads
ASCII files of format 1 (`$NOD`/`$ELM`), 2.x and 4.1 (with `$Entities`;
an entity without a physical tag takes the next number as its physical
id, as v1912 reads it). Tetrahedra, pyramids, prisms and hexahedra become
cells, triangles and quadrilaterals become faces; other element types are
skipped in formats 1 and 2 and refused in format 4, where v1912 does not
skip their lines and misreads the rest of the file. Hexahedra and prisms
whose faces point inwards are turned round unless `-keepOrientation` is
given (v1912 swaps only points 1 and 2 of a prism). Internal faces are
numbered cell by cell as v1912's polyMesh-from-shapes constructor numbers
them. Faces of a physical surface on the boundary go to a patch named
after it (`type patch`), other boundary faces to `defaultFaces` (dropped
when empty), and a physical surface made of internal faces becomes a
faceZone and faceSet (its patch stays, empty). Each physical volume becomes
a cellZone and cellSet. Binary files are refused.

### Validation

`tests/utilities/mesh_conversion_validation.sh` compares the whole
`constant/` tree with OpenFOAM v1912 for synthetic meshes
(`tests/utilities/make_gmsh_mesh.py`) in formats 1, 2.2 and 4.1: mixed
hexahedra, prisms and pyramids, tetrahedra, inside-out cells with and
without `-keepOrientation`, point and line elements, an internal faceZone,
unassigned boundary faces and `-region`. A must-fail control converts the
inside-out mesh with `-keepOrientation` in VelaCFD only; binary files and
point elements in format 4 must be refused, and two runs must write the
same bytes. The four Gmsh samples in OpenFOAM's source tree (formats 1,
2.3, 2.4, 4.1) also convert identically.

## fluentMeshToFoam

```bash
vela fluentMeshToFoam [-case <dir>] [-scale <factor>] [-2D <thickness>] [-writeSets] [-writeZones] <file.msh>
```

Converts an ASCII Fluent (or TGrid) mesh to `constant/polyMesh` as
OpenFOAM v1912 does. Points, faces and cells are read from sections 10,
13 and 12 (uniform or mixed groups; a TGrid cell group without an element
type is all triangles in 2-D and tetrahedra in 3-D), zone types and names
from sections 39/45, whose ids are decimal; other sections are skipped.
Cells become tetrahedra, hexahedra, pyramids and prisms by v1912's face
matching. A 2-D mesh is extruded into one layer of prisms and hexahedra
(`-2D` thickness, else 2% of the bounding-box diagonal) with an empty
`frontAndBackPlanes` patch. Each face zone becomes a patch: `patch` for
inlet/outlet types, `wall`, `symmetry` (also axis); interior, interface,
fan, radiator, porous-jump and similar zones stay internal, as does a zone
whose first face is internal. Boundary faces left over go to
`default_wall`. `-writeSets` writes a faceSet per face zone (none for a
zone without a name) and, with more than one cell zone, a cellSet each;
`-writeZones` (more than one cell zone) writes a cellZone and a faceZone
of its internal faces per cell zone, and `boundaryAdjacentCellZones`.
Binary sections and polyhedral cells are refused.

### Validation

The `fluentMeshToFoam` section of
`tests/utilities/mesh_conversion_validation.sh` compares the whole
`constant/` tree with OpenFOAM v1912 for the elbow tutorial (also with all
options) and synthetic meshes (`tests/utilities/make_fluent_mesh.py`):
mixed 3-D shapes, tetrahedra, 2-D quads and triangles, mixed groups, TGrid
headers, sets and zones, a zone id above 9, unnamed zones and an outlet
declared interior. A must-fail control scales VelaCFD's elbow by 1.001;
binary sections and polyhedra must be refused, and two runs must write the
same bytes.

## datToFoam

```bash
vela datToFoam [-case <dir>] <file.dat>
```

Writes `constant/points.tmp` as OpenFOAM v1912's datToFoam does, for the
biconic25-55Run35 recipe (its Allrun puts the file behind
`constant/pointsHeader` as `polyMesh/points`). The second line of the file
gives `i= <ni> j= <nj>`; then come all x values and all y values, i
fastest. The first row and column are dropped, y below 1e-7 becomes 0, and
the points are turned by 0.1 degree about x into one wedge side
(z = -sin(0.1°) y), followed by the mirrored side. The list is written in
controlDict's `writePrecision`, laid out as an OpenFOAM list (one line up
to 10 points).

### Validation

The `datToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
requires `points.tmp` byte for byte as OpenFOAM v1912 writes it for the
tutorial grid, with `writePrecision 6` and for a 3x3 grid. A must-fail
control changes one coordinate in VelaCFD's copy.

## fluent3DMeshToFoam

```bash
vela fluent3DMeshToFoam [-case <dir>] [-scale <f>] [-ignoreCellGroups '(names)']
                        [-ignoreFaceGroups '(names)'] [-cubit] <file.msh>
```

Converts a 3-D ASCII Fluent mesh with cells of any shape (polyhedra and
polygonal faces included), face by face, writing the same
`constant/polyMesh` as OpenFOAM v1912's fluent3DMeshToFoam:

- boundary faces and internal faces whose owner is the higher cell are
  flipped (first point kept), and marked flipped in face zones; `-cubit`
  swaps the cells without flipping (Cubit's orientation) and reads the
  zone ids of the name sections as hexadecimal;
- a face group becomes a patch when its first face is a boundary face or
  its zone type is wall, otherwise a faceZone (interior zones too, unless
  `-ignoreFaceGroups` names them); a boundary group without a name section
  becomes `FaceGroup<id>`. Zone types map to wall (wall), symmetry
  (symmetry, axis) or patch (all others); repeated names get `_1`, `_2`;
- cell groups become cellZones unless `-ignoreCellGroups` names them;
- an internal face group that is a patch (a baffle) gets each face once
  for each side;
- faces are numbered as OpenFOAM's polyTopoChange does: internal faces
  cell by cell in increasing neighbour order, patch faces patch by patch.

Refused: hanging nodes (face tree sections, which OpenFOAM zips up), fan
zones (OpenFOAM's old cyclic patch) and binary sections.

### Validation

The `fluent3DMeshToFoam` section of
`tests/utilities/mesh_conversion_validation.sh` compares the whole
`constant/` tree with OpenFOAM's for the synthetic meshes of
`make_fluent_mesh.py` (hexahedra, prisms and pyramids; tetrahedra with
mixed face groups; mixed cell groups with faces in no zone; an outlet
declared interior), with `-scale`, `-ignoreCellGroups` and
`-ignoreFaceGroups`, `-cubit`, and a polyhedral mesh (the polyDualMesh of
a block written by OpenFOAM's foamMeshToFluent). A must-fail control
scales VelaCFD's copy; binary sections and face trees must be refused;
two runs must write identical files.

## ideasUnvToFoam

```bash
vela ideasUnvToFoam [-case <dir>] <file.unv>
```

Converts an I-DEAS universal file to the same `constant/polyMesh` as
OpenFOAM v1912's ideasUnvToFoam:

- datasets 164 (units; points are divided by the length scale), 2411
  (points), 2412 (elements: linear and quadratic tetrahedra, prisms,
  hexahedra; triangles and quadrilaterals as boundary faces; rods and
  other types skipped) and 2452/2467 (groups) are read;
- a group made only of boundary faces, each on exactly one cell and not
  in an earlier patch, becomes a patch; any other group is a cellZone when
  its first element is a cell, else a faceZone; faces in no group go to
  `defaultFaces`;
- cells are renumbered as OpenFOAM's shape matcher does, so faces and
  points come out in the same order; zone files are written only for
  non-empty zone lists, in OpenFOAM's hash-table order.

Refused: DOF sets (dataset 757), cells with repeated points (OpenFOAM
collapses them to other shapes), face zones with boundary faces and the
`-dump` debug output.

### Validation

The `ideasUnvToFoam` section of
`tests/utilities/mesh_conversion_validation.sh` compares the whole
`constant/` tree with OpenFOAM's for synthetic files from
`tests/utilities/make_unv_mesh.py` (hexahedra with prisms, linear and
quadratic tetrahedra, millimetre units, a file without groups). A
must-fail control changes the unit scale of VelaCFD's copy; DOF sets must
be refused; two runs must write identical files.

## netgenNeutralToFoam, tetgenToFoam and mshToFoam

```bash
vela netgenNeutralToFoam [-case <dir>] <file>
vela tetgenToFoam [-case <dir>] [-noFaceFile] <prefix>
vela mshToFoam [-case <dir>] [-hex] <file.msh>
```

Convert tetrahedral meshes to the same `constant/polyMesh` as OpenFOAM
v1912:

- netgenNeutralToFoam reads a Netgen 4.4 neutral file (points; tetrahedra
  with their domain, where domains other than 1 only warn; boundary
  triangles with their region). Region `r` becomes patch `patch<r>`, and
  every patch from `patch0` to the highest region is written, empty ones
  included.
- tetgenToFoam reads `<prefix>.node`, `.ele` and, unless `-noFaceFile`,
  `.face` (with exactly one boundary marker). Lines starting with `#` are
  skipped; node ids can be in any order. Listed triangles that are
  internal faces are ignored; the markers of the others become `patch0`,
  `patch1`, ... in order of first appearance.
- mshToFoam reads an Adventure `.msh` file: the cell count, the cells
  (4 point labels, or 8 with `-hex`, counted from 0), the point count and
  the points. The file has no boundary information, so every boundary face
  goes to `defaultFaces`.

Boundary faces not listed go to `defaultFaces`. Refused: a boundary
triangle listed twice or one that no tetrahedron has.

### Validation

The `netgenNeutralToFoam`, `tetgenToFoam` and `mshToFoam` sections of
`tests/utilities/mesh_conversion_validation.sh` compare the whole
`constant/` tree with OpenFOAM's for boxes of tetrahedra written by
`tests/utilities/make_tet_mesh.py` (half of them inside out; empty and
unlisted regions; TetGen comments, shuffled node ids, attributes, internal
triangles, `-noFaceFile`; the box's hexahedra with `-hex`). Must-fail
controls move a point in VelaCFD's
copy; duplicated triangles must be refused; two runs must write identical
files.

## plot3dToFoam

```bash
vela plot3dToFoam [-case <dir>] [-scale <f>] [-noBlank] [-singleBlock]
                  [-2D <thickness>] <PLOT3D geom file>
```

Converts an ASCII (formatted) multi-block PLOT3D grid to the same
`constant/polyMesh` as OpenFOAM v1912's plot3dToFoam:

- the file holds the block count (left out with `-singleBlock`), the
  sizes of every block, then per block all x, all y and all z coordinates
  and one blanking value per point (left out with `-noBlank`); `//` and
  `/* */` comments are skipped. With `-2D` the sizes and coordinates are
  2-D and each block is extruded by the thickness in z;
- a block is left-handed when its first non-degenerate cell is, and its
  cells are then built with the k+1 layer as the bottom;
- coincident points (within 1e-15) are merged across blocks, and the
  points are numbered by their distance from the origin, as OpenFOAM's
  mergePoints does; `-scale` applies after merging;
- every boundary face goes to one `defaultFaces` patch of type wall.

Refused: cells with coincident corners (OpenFOAM collapses them to
prisms, pyramids, wedges, ...).

### Validation

The `plot3dToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares the whole `constant/` tree with OpenFOAM's for grids written by
`tests/utilities/make_plot3d_grid.py` (two curved blocks sharing a face,
one left-handed, with `-scale`; `-singleBlock -noBlank`; `-2D`). A
must-fail control scales VelaCFD's copy, and a grid with collapsed cells
must be refused.

## cfx4ToFoam

```bash
vela cfx4ToFoam [-case <dir>] [-scale <f>] <file.geo>
```

Converts a CFX-4 multi-block geometry file to the same `constant/polyMesh`
as OpenFOAM v1912's cfx4ToFoam:

- block sizes are cell counts; each block's points follow as x y z
  triples, and its handedness comes from its corner points;
- glued patch pairs merge their points block to block (to the lowest
  label, as v1912 does); the other points keep their block order;
- patch types map WALL to `wall`, SYMMET to `symmetry` and INLET, OUTLET,
  PRESS, CNDBDY and USER2D to `patch`; patches with the same name are
  merged, BLKBDY and volume patches are dropped, and the remaining outside
  faces go to `defaultFaces` (wall); `-scale` multiplies the points.

Refused: glued points without a partner, patch ranges outside their
block, cells with coincident corners and an existing
`constant/polyMesh/boundary` (v1912 then keeps its patch types).

The `cfx4ToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares the whole `constant/` tree with OpenFOAM's for three glued curved
blocks written by `tests/utilities/make_cfx4_geo.py` (one left-handed,
every 2-D patch type, a repeated name, a volume patch), also with
`-scale`; a must-fail control scales VelaCFD's copy, and a patch range
outside its block must be refused.

## star4ToFoam

```bash
vela star4ToFoam [-case <dir>] [-ascii] [-solids] [-scale <f>] <prefix>
```

Converts a PROSTAR v4 mesh (`<prefix>.vrt`, `.cel`, `.bnd`) to the same
`constant/` files as OpenFOAM v1912's star4ToFoam:

- vertices with gaps in their ids; unused vertices are dropped and the
  rest keep their file order;
- hexahedra, prisms, pyramids, tetrahedra and polyhedra (shape 255);
  solid cells only with `-solids`, shells ignored, baffles on internal
  faces split into the baffle patch;
- one patch per used boundary region, named `<type>_<region>` in lower
  case (`symplane`, `baffle`, `monitoring`, ...) and `Default_Boundary_Region`
  for unlisted faces; empty patches are removed without moving the
  physical types, so later patches carry the next region's type, as in
  v1912; monitoring regions become faceZones;
- `constant/cellTable`, `constant/polyMesh/interfaces`, `origCellId`
  (binary) and `cellTableId` (ascii) as v1912 writes them, and cellZones
  when more than one cell table is used;
- binary output unless `-ascii`; `-scale` is read and ignored, as v1912
  ignores it.

Refused: STAR-CD cyclic regions, more than one baffle region, monitoring
faces that are not mesh faces, cells with repeated vertices and an
existing `constant/cellTable`, `constant/boundaryRegion` or
`constant/polyMesh/boundary` (v1912 then takes names and types from
them).

The `star4ToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares the whole `constant/` tree with OpenFOAM's for the nacaAirfoil
example (`-ascii`) and for a synthetic mesh from
`tests/utilities/make_star_mesh.py` (mixed shapes, a polyhedron, baffles,
a monitoring zone, an empty region; also `-solids`); the binary nacaAirfoil
meshes must give the same checkMesh report, a must-fail control moves one
vertex in VelaCFD's copy, cyclic regions and an existing cellTable must be
refused, and two runs must write the same bytes.

## vtkUnstructuredToFoam

```bash
vela vtkUnstructuredToFoam [-case <dir>] <file.vtk>
```

Converts a legacy ASCII VTK unstructured grid to the same
`constant/polyMesh` as OpenFOAM v1912's vtkUnstructuredToFoam:

- tetrahedra, pyramids, wedges and hexahedra become cells, renumbered as
  OpenFOAM's shape matcher does (a wedge's two triangles swap when its top
  lies behind its bottom); vertices, lines, faces, polyhedra and other
  types are skipped;
- several CELLS/CELL_TYPES pairs append; point and cell data (SCALARS,
  VECTORS, NORMALS, FIELD, TEXTURE_COORDINATES, METADATA) are read and
  dropped, with v1912's size checks (CELL_DATA counts volume cells, faces
  and lines);
- all points are kept and every boundary face goes to `defaultFaces`
  (type `patch`).

Refused: string data arrays, cells with repeated points (v1912 collapses
them to other shapes), point labels out of range and data arrays outside
POINT_DATA/CELL_DATA. BINARY files fail, as in v1912.

The `vtkUnstructuredToFoam` section of
`tests/utilities/mesh_conversion_validation.sh` compares `constant/` with
OpenFOAM's for grids written by `tests/utilities/make_vtk_mesh.py` (every
volume type, an upside-down wedge, skipped elements, all data kinds,
split CELLS blocks); a must-fail control moves one point in VelaCFD's
copy, string arrays and repeated points must be refused, and two runs
must write the same bytes.

## fireToFoam

```bash
vela fireToFoam [-case <dir>] [-ascii] [-scale <f>] <file.fpma|file.fpmb>
```

Converts an AVL/FIRE polyhedral mesh (ASCII `.fpma` or binary `.fpmb`;
compressed files must be gunzipped first) to the same `constant/` files as
OpenFOAM v1912's fireToFoam:

- faces are flipped (FIRE normals point into the cell); the first cell
  listing a face owns it, the second is its neighbour (a third listing is
  dropped with a warning) and internal faces keep their file order;
- cell selections become cellTable entries and, when more than one is
  used, cellZones; face selections become patches (type `patch`, a later
  selection wins for a face listed twice, empty ones dropped) and
  unselected boundary faces go to `__MISSED_FACES__`; names lose invalid
  characters and get `_` before a leading digit;
- binary output unless `-ascii`, points with 10 digits, plus
  `constant/cellTable`, `interfaces`, `origCellId` and `cellTableId` as
  star4ToFoam writes them; `-scale` multiplies the points.

Refused: `-check`, two face selections with the same name, labels out of
range, faces no cell lists and cells without faces.

The `fireToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares `constant/` with OpenFOAM's for ASCII and binary files from
`tests/utilities/make_fire_mesh.py` (prisms, a polyhedron, shuffled
faces, every selection kind, a face listed by three cells), also with
`-scale` and binary output; a must-fail control scales VelaCFD's copy,
duplicate names and `-check` must be refused, and two runs must write the
same bytes.

## foamToFireMesh

```bash
vela foamToFireMesh [-case <dir>] [-ascii] [-scale <f>]
```

Writes the case's mesh as an AVL/FIRE polyhedral mesh, byte for byte as
OpenFOAM v1912's foamToFireMesh: `meshExport.fpmb` (binary) or
`meshExport.fpma` with `-ascii`, in the current directory
(`meshExport-<case name>` with `-case`). Faces are reversed (FIRE normals
point inwards), cells list their owner faces then their neighbour faces,
non-empty cell zones and non-processor patches become selections
(`BND_<patch>`; a zone whose name clashes becomes `CEL_zone<i>`), and
`-scale` multiplies the points (a factor of 0 or less means 1).

Refused: time selection options and meshes in time directories (v1912
then writes one file per changed mesh).

The `foamToFireMesh` section of
`tests/utilities/mesh_conversion_validation.sh` byte-compares the files
with OpenFOAM's for the fireToFoam test mesh and an edited copy (clashing
zone name, empty zone, empty patch), ASCII and binary, with and without
`-case` and with `-scale`; a must-fail control scales VelaCFD's copy, and
`-latestTime` and a mesh in a time directory must be refused.

## writeMeshObj

```bash
vela writeMeshObj [-case <dir>] [-patchFaces] [-patchEdges] [-cell <id>] [-face <id>] [-point <id>]
                  [-cellSet <name>] [-faceSet <name>] [-time <ranges>] [-latestTime] [-noZero] [-constant]
```

Writes the mesh as Wavefront OBJ files in the case directory for
debugging, numbered as OpenFOAM v1912 numbers points, edges, faces and
cells, byte for byte as its writeMeshObj. Without options:
`meshPoints_<time>.obj` (the points, then every edge as `l a b`),
`meshFaceCentres_<time>.obj`, `meshCellCentres_<time>.obj` and
`patch_<patch>_<time>.obj` (each patch's face centres). `-patchFaces` and
`-patchEdges` write each patch's faces and open edges on its own points,
`-cell`, `-face` and `-faceSet` write those faces, `-point` the edges of the
cells around the point and `-cellSet` the edges of the set's cells. Edges
follow OpenFOAM's numbering (sorted by points, grouped when the internal
points come first) and sets are visited in the order of the hash set
OpenFOAM reads them into. Numbers are written at `writePrecision`. Only the
first selected time is written; with no time directory, `constant` is used.

Refused: `-region` and meshes in time directories (moving meshes).

### Validation

The `writeMeshObj` section of `tests/utilities/mesh_conversion_validation.sh`
runs OpenFOAM's writeMeshObj and `vela writeMeshObj` on a graded 3-D box, a
2-D box with an empty patch, the 3-D box with its internal points numbered
first and its polyDualMesh, with every option, cell and face sets of 5 to
200 entries in random order, `-constant -noZero`, `-latestTime` and a case
without time directories. Every `.obj` file must be identical and so must
the log. A must-fail control moves one point by 1e-9 in VelaCFD's copy;
two VelaCFD runs must write identical bytes, and the refusals are checked.

## foamToStarMesh

```bash
vela foamToStarMesh [-case <dir>] [-noBnd] [-scale <f>]
```

Writes the case's mesh as PROSTAR v4 files, byte for byte as OpenFOAM
v1912's foamToStarMesh: `meshExport.vrt`, `.cel` and `.bnd` (not with
`-noBnd`) in the current directory (`meshExport-<case name>` with
`-case`).

- Points are multiplied by `-scale` (default 1000, metres to millimetres)
  and written with 10 significant digits and a decimal point.
- Hexahedra, tetrahedra, prisms and pyramids are numbered as v1912's shape
  matchers number them, including the pyramid matcher's slip that can make
  a base point the apex; every other cell is a polyhedron (face index
  table, then its faces pointing outwards).
- Cell table ids come from `constant/polyMesh/cellTableId` (with
  `constant/cellTable` for solid materials) or else from the cellZones
  (zone i is i+1, unzoned cells the next free id).
- Boundary faces carry the STAR face number, a region number per patch
  (`Default_Boundary_Region` skipped) and the `BoundaryType` from
  `constant/boundaryRegion` (else `patch`).

Refused: time selection options and meshes in time directories,
overlapping cell zones, a cellZone named `cells`, `constant/cellTable`
without a matching `cellTableId`, cells v1912's matcher aborts on, and
duplicate labels in `constant/boundaryRegion`.

The `foamToStarMesh` section of
`tests/utilities/mesh_conversion_validation.sh` byte-compares the three
files with OpenFOAM's for meshes from star4ToFoam (synthetic and
nacaAirfoil), fireToFoam (with and without cell tables) and gmshToFoam
(mixed shapes), and an edited STAR mesh (boundaryRegion types,
`Default_Boundary_Region` in the middle, solid cells), also with `-noBnd`
and `-scale` and without `-case`; a must-fail control changes the scale,
and `-latestTime` and a cellTable without cellTableId must be refused.

## gambitToFoam

```bash
vela gambitToFoam [-case <dir>] [-scale <f>] <file.neu>
```

Converts a GAMBIT neutral file to the same `constant/polyMesh` as OpenFOAM
v1912's gambitToFoam:

- the mesh counts come from CONTROL INFO, the points from NODAL
  COORDINATES (kept in file order), the cells from ELEMENTS/CELLS: bricks
  (type 4), wedges (5), tetrahedra (6) and pyramids (7), renumbered to
  OpenFOAM's models as v1912 does;
- each BOUNDARY CONDITIONS set becomes a patch of type `patch`; its faces
  are given as cell and GAMBIT face number (mapped through v1912's face
  table), and their values are ignored, as are element groups;
- points are multiplied by `-scale`; faces in no set go to `defaultFaces`
  of type `empty`.

Refused: other element types or higher-order elements, 2-D coordinates,
vertex-based boundary conditions, counts that do not match the header,
lines OpenFOAM's scanner would misread, and an existing
`constant/polyMesh/boundary` (v1912 then keeps its patch types).

### Validation

The `gambitToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares the whole `constant/` tree with OpenFOAM's for a neutral file
written by `tests/utilities/make_gambit_mesh.py` (bricks, wedges, pyramids
and tetrahedra, shuffled elements, boundary sets with values, unlisted
faces), also with `-scale`. A must-fail control scales VelaCFD's copy; a
triangle element and 2-D coordinates must be refused.

## foamMeshToFluent

```bash
vela foamMeshToFluent [-case <dir>]
```

Writes the case's mesh as an ASCII Fluent mesh,
`fluentInterface/<caseName>.msh` (`<caseName>` is the case directory's
name), byte for byte as OpenFOAM v1912's foamMeshToFluent does. The
interior faces form zone 2 and each patch zone patch index + 10, with the
patch faces reversed (Fluent boundary faces point into the domain). Cells
are typed tetrahedron, hexahedron, pyramid, prism or (anything else)
polyhedron. Patch types become Fluent `wall` (wall, mappedWall),
`symmetry` (symmetry, symmetryPlane) or `pressure-outlet` (all others,
empty included). As in OpenFOAM, the numbers of the count, point, face and
cell sections are hexadecimal, including the patch zone ids in the face
headers, while the zone name sections are decimal. No time directory is
needed.

Refused: regionCoupled wall patches (OpenFOAM writes them as walls through
their wall base class; not checked here).

Note: OpenFOAM's cell shape matcher aborts on some polyhedral meshes (for
example the polyDualMesh of a mesh with pyramids); VelaCFD writes those
cells as polyhedra.

### Validation

The `foamMeshToFluent` section of
`tests/utilities/mesh_conversion_validation.sh` requires the `.msh` file
byte for byte as OpenFOAM writes it for the elbow tutorial (after
fluentMeshToFoam), a Gmsh mesh with hexahedra, prisms and pyramids and
wall, symmetry, patch and empty patches, a graded block with a
symmetryPlane and that block's polyDualMesh (polyhedra). A must-fail
control turns a wall into a patch in VelaCFD's copy; two runs must write
identical bytes, and a regionCoupledWall patch must be refused.

## Thermophysical utilities

```bash
vela adiabaticFlameT <controlFile> [-thermoData <file>]
vela mixtureAdiabaticFlameT <controlFile> [-thermoData <file>]
vela equilibriumFlameT <controlFile> [-thermoData <file>]
vela equilibriumCO [-case <dir>]
```

OpenFOAM v1912's flame-temperature tools for janaf / perfectGas species,
with the same output:

- `adiabaticFlameT`: control file `P`, `T0`, `fuel`, `n`, `m` (the fuel is
  CnHm). For 300 equivalence ratios 0.01 ... 3 it prints the reactant,
  burnt and product mixtures and the adiabatic flame temperature.
- `mixtureAdiabaticFlameT`: `P`, `T0`, `reactants ( name volFrac ... )
  <mixture>;` and `products ( ... ) <mixture>;` (fractions summing to 1);
  prints the adiabatic flame temperature. As in OpenFOAM, the fractions
  weight the species as masses and the products count twice.
- `equilibriumFlameT`: `P`, `fuel`, `n`, `m`; prints the adiabatic and
  equilibrium (CO2 and H2O dissociation) flame temperatures for 16
  equivalence ratios times 28 initial temperatures.
- `equilibriumCO`: Kc at 1 bar and 3000 K of CO2 = CO + O2/2, O2 = 2 O,
  H2O = H2 + O2/2 and H2O = H + OH, from the case's `constant/thermoData`.

The first three read OpenFOAM's `etc/thermoData/thermoData`, found through
`$FOAM_ETC` or `$WM_PROJECT_DIR/etc` (VelaCFD does not ship it);
`-thermoData <file>` (VelaCFD only) names it directly. Species are mixed
with OpenFOAM's specie and janafThermo arithmetic, including its quirks
(the first species' Tcommon is kept when they differ, as OpenFOAM does
outside debug mode).

### Validation

`tests/utilities/thermo_utilities_validation.sh` runs each tool and
OpenFOAM's on the same input (CH4 and C3H8 for the flame temperatures, a
methane and a hydrogen mixture, equilibriumCO on a case) and requires
identical output line for line. A must-fail control gives VelaCFD a
different T0; two runs must write identical bytes.

## boxTurb

```bash
vela boxTurb [-case <dir>]
```

Fills `U` of the start time with a random divergence-free velocity field
whose energy spectrum is E(k) = Ea (k/k0)^4 exp(-2 (k/k0)^2), as OpenFOAM
v1912's boxTurb does (`Ea` and `k0` from `constant/boxTurbDict`), and
writes the spectrum of the result to `graphs/<time>/Ek.xy`. The mesh must
be a box of uniform hexahedra (the same requirement as `velaDns`). The
random numbers are OpenFOAM's `Random(0)` sequence, so the field is the
same as OpenFOAM's, not only statistically alike. The log prints
k = 3/2 average(|U|^2) in controlDict's `writePrecision`.

Refused: `U` patches other than cyclic, empty and fixedValue (whose written
form would depend on the new values) and a `graphFormat` other than raw.

### Validation

The `boxTurb` section of `tests/utilities/mesh_conversion_validation.sh`
runs OpenFOAM's boxTurb and `vela boxTurb` on the boxTurb16 tutorial and on
a 12x8x10 half-size box with other `Ea`, `k0` and `writePrecision` and
fixedValue walls: `0/U` agrees to 1e-12, `Ek.xy` to 1e-9 of its peak and
the logged k exactly. A must-fail control changes `Ea` in VelaCFD's copy;
two VelaCFD runs must write identical bytes, and `graphFormat gnuplot` must
be refused.

## applyBoundaryLayer

```bash
vela applyBoundaryLayer [-case <dir>] (-ybl <thickness> | -Cbl <factor>)
```

Turns the uniform velocity of the start time's `U` into a 1/7th-power
boundary-layer profile next to the walls, as OpenFOAM v1912's
applyBoundaryLayer does: with the wall distance y (fvSchemes `wallDist`,
meshWave, corrected near walls) and the thickness ybl given by `-ybl` or as
`-Cbl` times the mean of y over the cells, every cell with y <= ybl gets
U (y/ybl)^(1/7). `U` is written back in OpenFOAM's form: the patch values
are those of the field as read, not re-evaluated.

Refused: `-writeTurbulenceFields` (it needs the case's turbulence model to
blend nut, k, epsilon, omega and nuTilda), `-region`, wall-distance methods
other than meshWave, coupled patches and controlDict `libs`.

### Validation

The `applyBoundaryLayer` section of
`tests/utilities/mesh_conversion_validation.sh` runs OpenFOAM's
applyBoundaryLayer and `vela applyBoundaryLayer` on the pitzDaily tutorial
with a uniform `0/U` (`-ybl 0.005`, `-Cbl 0.8`) and on a copy with
uniformFixedValue, inletOutlet and slip patches and `writePrecision 12`;
the whole `0/` tree must agree. A must-fail control gives VelaCFD
`-ybl 0.00501`; two VelaCFD runs must write identical bytes, and
`-writeTurbulenceFields` and the Poisson wall distance must be refused.

## engineSwirl

```bash
vela engineSwirl [-case <dir>]
```

Sets the start-time `U` to a swirl about `swirlAxis` through `swirlCenter`,
as OpenFOAM v1912's engineSwirl does, from `constant/engineGeometry`
(`swirlAxis`, `swirlCenter`, `swirlRPMRatio`, `swirlProfile`, `bore`,
`rpm`). With a = swirlProfile and R = bore/2, every cell whose centre lies
within R of the axis gets the tangential speed omega J1(a r/R), where
omega = Vphi bore a / (8 (2 J1(a)/a - J0(a))) and
Vphi = swirlRPMRatio rpm pi/30; other cells keep their value. The log
prints the largest speed set (`Umax`) at `writePrecision`, and `U` is
written back with its patches as read.

Refused: `-region`, coupled patches, unit names inside dimensions (OpenFOAM
scales the value by them) and controlDict `libs`.

### Validation

The `engineSwirl` section of `tests/utilities/mesh_conversion_validation.sh`
runs OpenFOAM's engineSwirl and `vela engineSwirl` on the kivaTest tutorial
mesh (swirl entries added), on a box swirled about an oblique off-centre
axis with several patch types and `writePrecision 12`, and about the x axis;
`U` and the logged `Umax` must agree. A must-fail control changes
`swirlRPMRatio` in VelaCFD's copy; two VelaCFD runs must write identical
bytes, and unit names and `-region` must be refused.

## wallFunctionTable

```bash
vela wallFunctionTable [-case <dir>]
```

Writes `constant/<invertedTableName>`, the u+ against Re (or log10(Re))
table that tabulated wall functions interpolate, from
`constant/wallFunctionDict`, as OpenFOAM v1912's wallFunctionTable does:
`x0`, `dx`, `xMax`, `log10` and `bound` set the table (int(xMax - x0)/dx + 1
entries: v1912 truncates the span to an integer first) and
`tabulatedWallFunction` the model, with its coefficients in
`<model>Coeffs` or the dictionary itself:

- `SpaldingsLaw` (`kappa`, `E`): Spalding's law inverted by Newton
  iterations, each started from the previous entry;
- `general` (`interpType linear`, `log10YPlus`, `log10UPlus`,
  `inputTable`): a (y+, u+) table interpolated linearly.

The file is ASCII whatever `writeFormat` says, with scalars at
`writePrecision`, switches spelled as given and `writeCompression`
honoured. A table entry at Re = 0 makes v1912 stop on a division by zero;
VelaCFD stops with an error there too.

Refused: `-region`.

### Validation

The `wallFunctionTable` section of
`tests/utilities/mesh_conversion_validation.sh` runs OpenFOAM's
wallFunctionTable and `vela wallFunctionTable` on SpaldingsLaw tables in
log10(Re) and in Re (writePrecision 12, compressed, one-letter switches)
and on general tables (log10 y+ in `generalCoeffs`; both columns as log10
in the top-level dictionary): the files must agree byte for byte from the
`data` entry on, and in the header note. A must-fail control changes
`kappa` in VelaCFD's copy; two VelaCFD runs must write identical bytes, and
`-region` must be refused.

## foamUpgradeCyclics

```bash
vela foamUpgradeCyclics [-case <dir>] [-dry-run] [-time <ranges>] [-latestTime] [-noZero] [-constant]
```

Upgrades a case written before split cyclics, as OpenFOAM v1912's
foamUpgradeCyclics does. Every cyclic patch without `neighbourPatch` in
`constant/polyMesh/boundary` (and in `<time>/polyMesh/boundary`) becomes
`<name>_half0` and `<name>_half1`, half the faces each, each naming the
other as `neighbourPatch`. In every vol, surface and point field of the
selected times (all times, 0 included, by default) the old patch's
`boundaryField` entry is renamed to `_half0` with its `value` dropped and a
copy is appended as `_half1`; patches split earlier (`<old>_half0` and
`<old>_half1`) upgrade fields that still name `<old>`. The old patches are
taken in OpenFOAM's hash-table order, which decides where the copies land.
Each rewritten file is first moved to `<file>.old` (`.old01`, ... when that
exists) and written back in OpenFOAM's dictionary layout, numbers at
`writePrecision`. `-dry-run` (or `-test`) writes nothing.

Refused: `-region`, `writeFormat binary`, compressed field or boundary
files, fields named `*.old`, `#include`-style directives and `$` variables
in the files to rewrite (OpenFOAM keeps them verbatim), boundaryField
entries matched only by a regular expression, and split patches with only
one half.

### Validation

The `foamUpgradeCyclics` section of
`tests/utilities/mesh_conversion_validation.sh` builds a box with two
old-style cyclics (in `constant/` and `1/polyMesh`) and fields of every
kind, then runs OpenFOAM's foamUpgradeCyclics and `vela foamUpgradeCyclics`
plain and with `-latestTime`, `-time`, `-noZero` and `-dry-run`, with an
existing `boundary.old`, and on a mesh split earlier whose fields still name
the old patches. Every file must agree after its header, backups included.
A must-fail control gives VelaCFD `-noZero` only; two VelaCFD runs must
write identical bytes, and binary output, a regex-only match and `-region`
must be refused.

## setExprFields

```bash
vela setExprFields [-case <dir>] [-dict <file>] [-dry-run] [-time <ranges>] [-latestTime] [-noZero]
```

Sets fields from expressions, as OpenFOAM v1912's setExprFields does in
its dictionary form. For every selected time (all times, 0 included, by
default) and every entry of the `expressions` list in
`system/setExprFieldsDict`, `expression` is evaluated as a volume field and
written to `field`. The expression language is v1912's volume expressions:
numbers, `+ - * / %`, comparisons, `&& || !`, `? :`, the vector products
`&` and `^`, `.x()`/`.y()`/`.z()`, `vector(a,b,c)`, `pos()` (cell centres),
`vol()`, `time()`, `pi()`, `degToRad`/`radToDeg`, the scalar functions
(`exp`, `log`, `log10`, `pow`, `sqr`, `sqrt`, `cbrt`, the trigonometric and
hyperbolic ones, `atan2`, `hypot`, `floor`, `ceil`, `round`, `pos`, `neg`,
`pos0`, `neg0`, `sign`), `mag`, `magSqr`, `bool`, elementwise `min`/`max`
of two fields and the reductions `min`, `max`, `sum`, `average` of one.
`variables` ("name = expression", `;`-separated) are evaluated first;
`$[name]`, `$[(vector) name]`, `$name` and comments are expanded and
stripped as in OpenFOAM.

Without a `condition`, the cell values and the patch values of the patch
types that accept assignment (`calculated`, `inletOutlet`,
`fixedFluxPressure`) take the result, while `fixedValue`, `mixed` and the
other types that ignore it keep theirs. With a logical `condition`, only
the cells where it holds are set. `create yes` writes a new zero field with
calculated patches; `dimension` sets the dimensions. OpenFOAM's own
behaviour is kept where it is surprising: division is by
`y ± 1e-300`, `==` compares within 1e-300, variables have zero patch
values, a scalar reduction is assigned to the patches too, and the patch
values of `pos()` are the mesh's face centres themselves, so an operation
computed in `pos()`'s storage (`pos() - c`, `-pos()`, `2*pos()`, ...)
shifts them for every later `pos()` in the run. `pow` of a dimensioned
field and references to fields fail, as in OpenFOAM (setExprFields does not
read fields from files).

Refused: the command-line form (`-field`, `-expression`, ...), `-region`,
`correctResultBoundaryFields`, stored or delayed variables, tensors,
surface and point fields, cell sets and zones, `rand()`,
`weightAverage`/`weightSum` (they are patch functions), coupled patches, moving meshes, patch types
whose assignment is not decoded, and patch values `vol()` leaves
uninitialised when they would be written.

### Validation

The `setExprFields` section of
`tests/utilities/mesh_conversion_validation.sh` runs OpenFOAM's
setExprFields and `vela setExprFields` on a graded box with fixedValue,
inletOutlet, calculated, fixedFluxPressure, noSlip and symmetry patches and
two times, with expressions using every operator and function, variables,
`$[...]` expansion, conditions, created fields and `dimension`, plain and
with `-time`, `-noZero` and `-dry-run`, and on the TJunctionAverage
tutorial. Every time directory must agree (compare_trees.py) and so must
the "Set ... cells" log lines. A must-fail control changes a variable in
VelaCFD's dictionary; field references, a logical value and `pow` of a
dimensioned field must fail in both; two VelaCFD runs must write identical
bytes, and the refusals above are checked.

## setExprBoundaryFields

```bash
vela setExprBoundaryFields [-case <dir>] [-dict <file>] [-dry-run] [-backup] [-time <ranges>] [-latestTime] [-noZero]
```

Sets entries of patch fields from expressions, as OpenFOAM v1912's
setExprBoundaryFields does. For every selected time (all times, 0 included,
by default) and every dictionary entry of
`system/setExprBoundaryFieldsDict`, the file named by `field` is read as a
dictionary (`$variables` and `#include` expanded) and, for each dictionary
of its `expressions` list, `expression` is evaluated on the faces of `patch`
and written as the entry `target` of `boundaryField/<patch>`: `uniform X`
when all faces have exactly the same value, else a nonuniform list, at
`writePrecision`. An existing entry is replaced where it stands, a new one
is appended; `-backup` first renames the entry to `<target>.backup`. The
file is written back in OpenFOAM's dictionary layout; `-dry-run` prints the
evaluated entries instead.

The patch expressions are those of setExprFields with per-face values:
`pos()` is the face centres, `area()` the face area magnitudes, `face()`
the face area vectors, and `weightAverage`/`weightSum` are area-weighted.
Logical results are written as `List<bool>`. As in OpenFOAM, `$name` puts
scalars in fixed notation with `writePrecision` decimals, field names in
expressions are not found, a missing field file only prints a warning and
non-dictionary entries are skipped.

Refused: `-region`, `rand()`, point fields (`pts()`, `faceToPoint`, ...),
`pos()`/`area()`/`face()` on empty patches (OpenFOAM's sizes disagree
there), operators that OpenFOAM's typed grammar groups differently from
their precedence (`s + v & p` is `s + (v & p)` there), stored or delayed
variables, `-backup` over an existing `<target>.backup` entry, patch
entries matched only by a regular expression, compressed field files,
`writeFormat binary` and moving meshes.

### Validation

The `setExprBoundaryFields` section of
`tests/utilities/mesh_conversion_validation.sh` runs OpenFOAM's
setExprBoundaryFields and `vela setExprBoundaryFields` on a 2-D box
(patches of 2 to 6 faces and an empty patch) with fixedValue, inletOutlet,
mixed and noSlip patches and two times, with every patch function,
reductions, variables, logical results, `$name` and `$[...]` expansion,
comments, replaced and new entries, a missing field and an empty list,
plain and with `-time`, `-noZero`, `-dry-run` and `-backup -latestTime`, on
the TJunctionAverage tutorial, and on the tutorial with 25-face vector and
logical lists (also `-dry-run`). Every file must agree after its header
and so must the whole log. A must-fail control changes a factor in
VelaCFD's dictionary; field references and unknown patches must fail in
both; two VelaCFD runs must write identical bytes, and the refusals above
are checked.

## ansysToFoam

```bash
vela ansysToFoam [-case <dir>] [-scale <factor>] <file.ans>
```

Converts an ANSYS input file (I-DEAS export) to `constant/polyMesh` as
OpenFOAM v1912 does. Only lines matching v1912's patterns are read: `N`
nodes, 8-node `EN` elements (repeated nodes make tetrahedra, pyramids and
prisms), `SFE` face loads, `ET` element type names and `TYPE`. Each SFE
set number n makes a patch `patchn` (type patch) holding the set's
outside faces, and a faceZone holding all of its faces; each named element
type makes a cellZone of the elements under its `TYPE`. Faces in no set go
to `defaultFaces` (empty). Faces are numbered by v1912's table for the
cell's face count, so pyramids use the prism row. Unused nodes stay in the
mesh. Refused: SFE labels that are not four characters long (v1912 misreads
the line) and an existing `constant/polyMesh/boundary` (v1912 would keep
its patch types).

### Validation

The `ansysToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares `constant/` with OpenFOAM v1912 for the flange tutorial and
synthetic files (`tests/utilities/make_ansys_mesh.py`) with every element
shape, numbering gaps, unused nodes, cell zones and an internal face set.
A must-fail control scales VelaCFD's flange by 1.001 more.

## kivaToFoam

```bash
vela kivaToFoam [-case <dir>] [-file <name>] [-version kiva3|kiva3v] [-zHeadMin <z>]
```

Converts a KIVA-3/KIVA-3V grid (`otape17` in the case directory by
default) to `constant/polyMesh` as OpenFOAM v1912 does: points from cm to
m, one hexahedron per point with `f > 0`, boundary faces from the
left/front/bottom flags of each cell's points (bc 4: no face; bc 0 is an
error). Patches, in this order and only when they have faces: piston,
valve<n> (KIVA-3V idface), liner, cylinderHead (liner faces touching an
`fv = 6` point, and liner faces above the lowest of those), axis (bc 3),
wedge (bc 5 and 6), inflow, outflow, presin, presout and symmetryPlane
(liner faces on y = 0). `-zHeadMin` moves cylinder-head faces below it
back to the liner. A 2-D wedge (one face pair per cell) is opened to
±2.5°. Unused points are dropped and leftover faces go to `defaultFaces`
(empty). Like v1912, the cell zoning list is written to
`constant/region0/cellZoning` only when that directory exists. Refused:
collocated points (v1912 collapses those cells to other shapes), wedge
faces that do not pair up (v1912 makes an oldCyclic patch) and an existing
`constant/polyMesh/boundary`.

### Validation

The `kivaToFoam` section of `tests/utilities/mesh_conversion_validation.sh`
compares `constant/` with OpenFOAM v1912 for the kivaTest tutorial and
synthetic grids (`tests/utilities/make_kiva_grid.py`) with every bc kind,
KIVA-3 files, `-zHeadMin`, a 2-D wedge and the cellZoning file. A must-fail
control gives VelaCFD alone `-zHeadMin`; unpaired wedge faces must be
refused.

## profilingSummary

```bash
vela profilingSummary [-case <dir>] [-time <ranges>] [-latestTime] [-withZero] [-constant]
```

Summarizes the profiling of a decomposed run (controlDict `profiling {
active true; }`). For each selected time it reads
`processor<N>/<time>/uniform/profiling` and writes
`postProcessing/profiling/<time>/profiling`: processor0's `profiling` and
`memInfo` sections in which each number that differs between processors
becomes `( max avg min )`. Triggers are written in natural order and
"processor0" is removed from the end of their descriptions; a trigger or
number missing on some processor is left out, and a time with a missing
profiling file is skipped, as in v1912.

## foamHelp

```bash
vela foamHelp boundary -field <name> | boundary -constraint | functionObject | solver
```

v1912's foamHelp layout, listing what VelaCFD supports: the boundary
condition types for a field of the start time, the supported constraint
patch types in v1912's order, function object types, or applications.
`-fixedValue` and `-browse` are not supported.

## smapToFoam

```bash
vela smapToFoam [-case <dir>] <SMAP file>
```

Reads a STAR-CD SMAP data file into the fields of the start time: columns
SU/SV/SW, P, T, DENS, TE, ED and VIS go into U, p, T, rho, k, epsilon and
nuEff when that field exists. Patch values are evaluated from the new cell
values as OpenFOAM leaves them after reading. Refused: coupled patches and
CELL blocks of more than 10 columns.

## engineCompRatio

```bash
vela engineCompRatio [-case <dir>]
```

The geometric compression ratio of an engine case: moves the engine mesh to
the next bottom dead centre and then top dead centre, summing the cell
volumes, and prints Vmax, Vmin and Vmax/Vmin with v1912's time stepping and
log. Engine types crankConRod and freePiston, engine meshes layered and
static (`constant/engineGeometry`). Refused: `engineMesh fvMotionSolver`.

## noise

```bash
vela noise [-case <dir>] [-dict <file>]
```

v1912's noise utility with the `pointNoise` model: for each pressure
history (probe files or CSV), windowed spectra written as raw graphs under
`postProcessing/noise/`: Prms(f), PSD(f), PSD in dB/Hz, SPL(f) and
1/3-octave SPL, with Hanning or uniform windows. VelaCFD uses its own
Fourier transform, so values agree with OpenFOAM's FFTW results to
round-off. Refused: `surfaceNoise` and graph formats other than raw.

## foamToTetDualMesh

```bash
vela foamToTetDualMesh [-case <dir>] [-time <t>] [-latestTime] [-constant]
```

Copies the vol fields of a time onto the points of
`constant/tetDualMesh/polyMesh` (or a time directory's tetDualMesh), as
v1912 does: `pointDualAddressing` gives each point a cell (index + 1), a
boundary face (-(face + 1)) or nothing (0). A point takes its cell value,
its face's boundary value as reading the field leaves it, or zero. The
point fields go to `<time>/tetDualMesh/` with calculated patches. The
default time is the first after constant. A point mapped to an internal
face, or a map of the wrong size, fails as in v1912. Refused: a point on
an empty patch face (v1912 reads past the patch field), coupled patches,
symmetry or wedge patches on the tetDualMesh with non-scalar fields, and
patch types outside libfiniteVolume (v1912's tool loads no turbulence
library and fails on wall functions).

### Validation

`tests/utilities/postprocessing_utilities_validation.sh` (gate
`postprocessingUtilities`) runs each OpenFOAM utility and `vela <utility>`
on copies of the same case and compares the log and every written file:
profilingSummary on 2- and 3-processor cavity runs (time selections,
missing files and numbers, writePrecision), foamHelp's layout, smapToFoam
on pitzDaily with a generated SMAP file (fields to 1e-12),
engineCompRatio on kivaTest and the coldEngineFoam freePiston case, noise
on generated probe files (graphs to 1e-5, or 1e-9 at writePrecision 12)
and foamToTetDualMesh on pitzDaily after a few simpleFoam iterations with a
generated pointDualAddressing (identical files). Every section has a
must-fail control.

## lumpedPointZones, lumpedPointForces and lumpedPointMovement

```bash
vela lumpedPointZones [-case <dir>]
vela lumpedPointForces [-case <dir>] [-vtk] [-time <ranges>] [-latestTime] [-noZero]
vela lumpedPointMovement [-case <dir>] [-max N] [-span N] [-scale factor] [-slave] [-removeLock] <responseFile>
```

OpenFOAM v1912's tools for cases with `lumpedPointDisplacement` patches
(`system/lumpedPointMovement`; the patches are those of that type in
`0/pointDisplacement`). Their files match v1912 byte for byte (inline
ASCII VTK PolyData, Float32 points at `writePrecision` digits):

- `lumpedPointZones` writes `lumpedPointZones.vtp`, the patch faces of each
  pressure zone at their initial positions with a `zoneId` cell field, and
  `initialState.vtp`, the initial lumped points.
- `lumpedPointForces` prints the pressure force and moment on each zone at
  every time (all times by default, 0 included; the mesh points of a time
  where it has `polyMesh/points`, else the previous ones; `p` scaled by
  `rhoRef` unless it is in Pa). `-vtk` also writes `forces_<index>.vtp`,
  `<index>` from `<time>/uniform/time`.
- `lumpedPointMovement <responseFile>` takes every `-span`-th state of a
  response table (`response ( { time t; points ..; angles ..; } .. )`),
  relaxed against the initial state by `-scale`, and writes
  `state_<n>.vtp` (the points, with a marker square normal to the axis
  rotated by each point's rotation) and `geom_<n>.vtp` (the displaced
  patches; `geom_init.vtp` the initial ones); `-max N` stops after N + 1
  states, as v1912 does. With `-slave` it is the external program of a
  running case instead: it waits until the solver has removed
  `<commsDir>/OpenFOAM.lock`, writes the next state to the input file (in
  `inputFormat`, with its `time` in the dictionary format), creates the
  lock file again, and stops when the lock file says `done` or the table
  ends (`-removeLock`: removing the lock file; else it writes
  `status=done` into it).

Decomposed cases and `-region` are refused.

### Validation

`tests/solvers/lumped_point_validation.sh` drives VelaCFD's run of the
building case with `vela lumpedPointMovement -slave` (OpenFOAM's run with
its own) and requires the last state both slaves wrote to be identical,
then runs the three tools of both codes on OpenFOAM's results:
`lumpedPointZones`, `lumpedPointForces -vtk` (time 0 and a moved mesh) and
`lumpedPointMovement -span 25 -max 3` must give the same VTP files and
printed forces. Must-fail controls: `division` 0.8 and `-scale 0.999` in
VelaCFD's tools.
