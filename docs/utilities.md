# Pre-processing utilities

`vela <utility>` runs an OpenFOAM pre-processing utility on a case, so a
case can be set up without OpenFOAM installed. Each utility reads the same
dictionaries as its OpenFOAM namesake and writes the same files, checked
against OpenFOAM v1912 by `tests/utilities/openfoam_validation.sh`.

| Utility | OpenFOAM | Status |
|---|---|---|
| `vela setFields` | setFields | done |
| `vela decomposePar`, `vela reconstructPar` | decomposePar, reconstructPar | done (methods simple, hierarchical, manual, scotch; random on v2412 cases) |
| `vela mapFields` | mapFields | done (`-consistent`; v1912 mapFieldsDict with patchMap and cuttingPatches; v2412 mapFieldsDict with patchMap, no cuttingPatches; clouds) |
| `vela mapFieldsPar` | mapFieldsPar | done (`-consistent`, cellVolumeWeight; OpenFOAM 13 clouds) |
| `vela PDRsetFields` | PDRsetFields | done (dictionary obstacle files) |
| `vela checkMesh` | checkMesh | done (default, -allGeometry, -allTopology, -parallel per processor) |
| `vela foamToVTK` | foamToVTK | done (VTK XML) |
| `vela lumpedPointZones`, `vela lumpedPointForces`, `vela lumpedPointMovement` | lumpedPointZones, lumpedPointForces, lumpedPointMovement | done (serial) |
| `vela topoSet` | topoSet | done (-parallel per processor, local sources) |
| `vela createPatch` | createPatch | done |
| `vela blockMesh` | blockMesh | done |
| `vela subsetMesh` | subsetMesh | done (volume fields) |
| `vela changeDictionary` | changeDictionary | done |
| `vela splitMeshRegions` | splitMeshRegions | done (`-cellZones`, `-cellZonesOnly` with `-overwrite`; -parallel on the merged mesh) |
| `vela createBaffles` | createBaffles | done (faceZone and plate selections; -parallel on the merged mesh) |
| `vela createZones` | createZones (OpenFOAM 13) | done (the generators the tutorials use) |
| `vela mergeOrSplitBaffles` | mergeOrSplitBaffles | done (merge, `-detectOnly`, `-split`) |
| `vela splitBaffles` | splitBaffles (OpenFOAM 13) | done (-parallel on the merged mesh) |
| `vela createNonConformalCouples` | createNonConformalCouples (OpenFOAM 13) | done (cyclic couples, rotational and translational too, mapped walls between regions, `-fields`, patches touching rotational cyclics) |
| `vela zeroDimensionalMesh` | zeroDimensionalMesh (OpenFOAM 13) | done |
| `vela foamSetupCHT` | foamSetupCHT (OpenFOAM 13) | done |
| `vela star3ToFoam` | star3ToFoam (OpenFOAM 13) | done (hex, prism, pyramid and tet cells; not SAMM cells, couples or collapsed faces) |
| `vela setAtmBoundaryLayer` | setAtmBoundaryLayer (OpenFOAM 13) | done (inlet, wall-function, inletOutlet, freestream and stack-inlet patch types; not coupled patches) |
| `vela setWaves` | setWaves (OpenFOAM 13) | done (Airy, Stokes2, Stokes5, solitary waves) |
| `vela snappyHexMeshConfig` | snappyHexMeshConfig (OpenFOAM 13) | done (VTK surfaces refused) |
| `vela transformPoints` | transformPoints | done (no sphericalTensor fields) |
| `vela extrudeMesh` | extrudeMesh | done (`constructFrom patch`; linearNormal, linearDirection, wedge) |
| `vela extrudeToRegionMesh` | extrudeToRegionMesh | done (faceZones, OpenFOAM 13 patches; linearNormal, linearDirection) |
| `vela createExternalCoupledPatchGeometry` | createExternalCoupledPatchGeometry | done |
| `vela faceAgglomerate` | faceAgglomerate | done |
| `vela viewFactorsGen` | viewFactorsGen | done |
| `vela mirrorMesh` | mirrorMesh | done |
| `vela polyDualMesh` | polyDualMesh | done (no coupled patches; volume fields only) |
| `vela refineHexMesh` | refineHexMesh | done |
| `vela mergeMeshes` | mergeMeshes | done (no coupled patches) |
| `vela reconstructParMesh` | reconstructParMesh | done (no processorCyclic patches) |
| `vela renumberMesh` | renumberMesh | done (CuthillMcKee, random, manual; serial and -parallel) |
| `vela refineMesh` | refineMesh | done (global coordinates; OpenFOAM 13 zones and fieldBased; cuts through vertices) |
| `vela setAlphaField` | setAlphaField | done (planar cut faces) |
| `vela surfaceFeatureExtract` | surfaceFeatureExtract | done (extractFromSurface; triangulated STL and OBJ) |
| `vela surfaceFeatures` | surfaceFeatures (OpenFOAM 13) | done (STL and OBJ; not geometricTestOnly, closeness, VTK) |
| `vela foamPostProcess` | foamPostProcess (OpenFOAM 13) | done (function objects as `vela postProcess`; OpenFOAM 13 `sets` with line sets, cell/cellPoint, raw; OpenFOAM 13 `streamlines` from a line of seeds, vtk) |
| `vela surfaceRefineRedGreen` | surfaceRefineRedGreen | done (OBJ/STL in; OBJ, STL, STLB, VTK out) |
| `vela foamListTimes` | foamListTimes | done (uncollated cases) |
| `vela foamListRegions` | foamListRegions | done |
| `vela patchSummary` | patchSummary | done (-parallel per processor) |
| `vela createZeroDirectory` | createZeroDirectory | done |
| `vela foamDictionary` | foamDictionary | done (no #includeFunc expansion, -diff-etc, -includes, -disableFunctionEntries) |
| `vela surfaceTransformPoints` | surfaceTransformPoints | done (OBJ/STL in, also `.gz`; OBJ out) |
| `vela createBoxTurb` | createBoxTurb | done |
| `vela snappyHexMesh` | snappyHexMesh | castellation (with surface zones), snapping with feature attraction and layer addition with the medial-axis mover; -parallel per processor, as OpenFOAM, for castellation and snapping (zones, implicit features) with hierarchical or simple decomposition, otherwise as the serial mesh, decomposed again (double-precision builds only) |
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
| `vela makeFaMesh`, `vela checkFaMesh` | makeFaMesh, checkFaMesh | done; see [finite-area.md](finite-area.md) |
| `vela foamMeshToFluent` | foamMeshToFluent | done |
| `vela adiabaticFlameT` | adiabaticFlameT | done |
| `vela mixtureAdiabaticFlameT` | mixtureAdiabaticFlameT | done |
| `vela equilibriumFlameT` | equilibriumFlameT | done |
| `vela equilibriumCO` | equilibriumCO | done |
| `vela ansysToFoam` | ansysToFoam | done (not over an existing mesh) |
| `vela kivaToFoam` | kivaToFoam | done (no collocated points, no cyclic wedge) |
| `vela writeMorpherCPs`, `vela writeActiveDesignVariables`, `vela computeSensitivities` | writeMorpherCPs, writeActiveDesignVariables, computeSensitivities | done (volumetricBSplines); see [below](#adjoint-optimisation-utilities) |
| `vela profilingSummary` | profilingSummary | done |
| `vela foamHelp` | foamHelp | done (lists VelaCFD's own types; no `-fixedValue`, `-browse`) |
| `vela smapToFoam` | smapToFoam | done |
| `vela engineCompRatio` | engineCompRatio | done (layered and static engine meshes) |
| `vela noise` | noise | done (pointNoise, raw graphs; v2412 log, checks and -parallel) |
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
| `cylinderAnnulusToCell` | as cylinderToCell; `outerRadius` for `radius` (v2412 and later) | the same cells as cylinderToCell |
| `patchDistanceToCell` | `patch` or `patches` (names, groups or quoted regular expressions), `distance`, `minDistance` (default 0) | OpenFOAM v2606: cells whose wall distance from those patches (meshWave, walls corrected) lies in [minDistance, distance] |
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

### OpenFOAM 13 form

On an OpenFOAM Foundation case a setFieldsDict with `defaultValues` and
`zones` is run as OpenFOAM 13 does: each zone is a zone generator (a cell
zone unless `zoneType` says otherwise; every generator of `vela
createZones`), face zones set boundary values (empty patches skipped,
internal faces warned about), and the log is OpenFOAM 13's.
`extrapolatePatches { <patch or regex> (<fields or quoted regexes>); }`
sets those patches' values from their cells whatever their condition
(a fixedValue too). On a mesh with non-conformal cyclic couples
(createNonConformalCouples) the log carries OpenFOAM 13's stitcher lines
(each couple's intersection, the cells' openness and projected volume
fraction), and the couples' fields keep their own types. Gate
`setFields13` compares log and fields with stored OpenFOAM 13 output;
the rotational case of `createNonConformalCouples13` runs setFields on
a stitched mesh.

Every utility on an OpenFOAM 13 case reads non-conformal couples as they
are; only the solvers read them as cyclicAMI pairs.

### OpenFOAM v2412 form

On an OpenFOAM v2412 case (controlDict banner) setFields follows v2412:
`-region <name>` (dictionary in `system/<name>/setFieldsDict`), v2412's
log ("- set internal values of volScalarField: alpha.water = 1", the
sources' v2412 wording, "Selected n/N cells"), coupled patches evaluated
after each field is set (cyclicAMI values from the AMI weights, overset
patches from their cells, each cyclicAMI couple's creation logged once),
`fixedFluxPressure` written with its gradient, patch types setFields does
not load written as v2412's generic patch fields (tokens space-separated),
and no top-level entries other than the field's own (an `#include`d
`inletFlowRate` is not written back). A face source that catches internal faces prints v2412's warning, and
`totalPressure` is written with v2412's rho, psi and gamma defaults.
Refused: finite-area fields (`areaScalarFieldValue`), fields that are not
there, and cyclicAMI couples on curved 3-D patches (v2412's
face intersections differ from v1912's there). Of the 130 v2412 tutorials
with a setFields call, every one that runs gives the same log and files. Gate
`setFields2412` compares log and fields with stored v2412 output.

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

On an OpenFOAM v2412 case, scotch makes v2412's split, given the same
Scotch library (Ubuntu's libscotch 7.0, which the openfoam2412 package
links): the graph as v2412 builds it (per cell its internal-face then
cyclic neighbours in face order, repeats dropped, every cell weight 1),
Scotch's random state reset, a complete-graph target (weighted with
`processorWeights`, or a tree with `domains` and `domainWeights`) and
`SCOTCH_graphMap` on one Scotch thread. v2412 itself gives this split only
on one Scotch thread (`SCOTCH_PTHREAD_NUMBER=1`); on several it changes from
run to run. Checked identical on sphere7, iglooWithFridges, chokedNozzle,
nanoNozzle, cavity_parProfiling and fork-uneven. `writeGraph` is refused.

The geometric methods rotate the cell centres by geomDecomp's `delta`
tensor term for term and sort them stably, so cells whose rotated centres
tie (diagonals of a uniform grid) go where OpenFOAM puts them.

Fields are written the way v1912's decomposePar writes them: patch types of
the finiteVolume library in their own written form (for example
`zeroGradient` without a value, a `uniformInletValue` as `constant 1`, an
entry missing its `;` cut after the value), other types as read.
Time-varying Function1 entries (`table`, `csvFile`, `sine`, `square`,
`polynomial`, `scale`, the ramps; `uniformFixedValue`, `uniformTotalPressure`
`p0`, `flowRateInletVelocity` rates, ...) are written in v1912's form
(`<name> <type>;` with a `<name>Coeffs` dictionary, tables inline) and the
patch value is evaluated at the field's time. `uniformTotalPressure` and
`totalPressure` write `gamma 1` unless `psi` is given. Backup
files (`~`, `.bak`, `.old`, `.save`) are skipped; `.orig` fields are
decomposed.

`vela reconstructPar` joins the processor fields of every time except 0
(`-withZero` includes it) back into the case. It reconstructs fields,
DimensionedFields (`::Internal`) and clouds; meshes must not have changed
(no `reconstructParMesh`). Clouds are joined processor by processor as
v1912 does: each parcel's cell and tet face are mapped to the whole mesh,
`positions` are recomputed there, and the other parcel files are
concatenated. decomposePar splits clouds by cell (no `positions` file, as
v1912). Both read and write the collated form (`-fileHandler collated`,
`processors<n>/`; see [parallel.md](parallel.md)).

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

### OpenFOAM Foundation cases

On a Foundation case (the Foundation banner, `application foamRun` or
`foamMultiRun`, or a `solver` entry in `controlDict`) both tools run as
OpenFOAM 13's: its log (fields listed class by class in OpenFOAM's hash
order), processor patches without `transform`, no `boundaryProcAddressing`
(reconstructPar rebuilds it from the patch order), `constant/polyMesh/cellProc`,
`volScalarField::Internal` fields, `prghTotalPressure`/`totalPressure` in
OpenFOAM 13's written form, `.orig` fields decomposed under their plain name,
and a linked `uniform/` directory (copied with `-copyUniform`). decomposePar
also takes `-cellProc`, `-copyZero`, `-copyUniform`, `-noFields` and
`-force`; reconstructPar `-rm`, `-noFields`, `-noLagrangian`, `-noSets` and
`-cellProc`. `decomposePar -fields` decomposes the fields onto the existing
decomposition: the processor meshes and their addressing are read back as
written (they may differ from a fresh split, as after a parallel
extrudeToRegionMesh), which needs `constant/polyMesh/cellProc`. A patch
whose name is also a patch group (a patch `wall` of type wall) gets OpenFOAM
13's warning at the first field read (reconstructPar: once per processor
mesh). With no time option decomposePar takes the start time, whether or
not its directory exists. Lagrangian clouds, processorCyclic patches and `-fields` with
`-copyZero` are refused there for now.

decomposePar splits meshes with OpenFOAM 13 non-conformal couples
(createNonConformalCouples) as OpenFOAM 13 does: every pair of processors
holding faces of a couple's two original patches gets a
`procBoundary<a>to<b>through<couple>` patch of type
`nonConformalProcessorCyclic` (in OpenFOAM 13's order: towards a higher
processor owner couples first, towards a lower one neighbour couples
first), each processor gets its `constant/fvMesh/polyFaces` (the couple's
faces in the owner patch's order, sent to the processor pair they join),
and the fields' `nonConformalProcessorCyclic` values are the cells across
the couple. `refinementHistory` constraints without a refinement history
in the mesh are accepted (they constrain nothing). Refused there for now:
`-fields` on such a decomposition, non-conformal mapped walls, surface
fields, and cyclics split between processors alongside couples.
reconstructPar joins such processor meshes back: each time's moved
points and `fvMesh/polyFaces` (the couple faces merged processor pair by
processor pair, smallest complete owner and neighbour face first), the
couple patches' values, and surface fields from both sides of every
processor face (later processors last, fluxes from the neighbour side
negated), as OpenFOAM 13 does; topology changes are refused. Validated by
the decomposed and reconstructed cases of
`tests/utilities/create_non_conformal_couples13_validation.sh`;
mixerVesselHorizontal2DParticles and rotatingCube (`-cellProc`) decompose
identically to OpenFOAM 13, and rotatingCube reconstructs identically
after three parallel foamRun steps. The same cases get
OpenFOAM 13's file forms from every utility (headers without
`version`/`arch`, `[]` for dimensionless, typed empty lists, `List<word>`
groups). Validated by `tests/utilities/foundation_par_forms_validation.sh`
(gate `foundationParForms`): blockMesh, setFields and the decomposePar and
reconstructPar options on an ASCII and a binary case, every file and log
identical to OpenFOAM 13's (stored), with a must-fail control.

Regions: `-region <name>` works on `constant/<name>/polyMesh` and
`<time>/<name>`; `-allRegions` takes the regions of `controlDict`'s
`regionSolvers` in order and prints OpenFOAM 13's combined log (the header
once, every region's mesh, then per time every region's fields, each region
line prefixed by the region name padded to the longest name plus one, the
other lines by as many spaces). With reconstructPar, `-latestTime` and
`-time` drop `0/` unless `-withZero`, as OpenFOAM 13's time selector does
(so a case with only `0/` reconstructs `constant`). `extrapolatedCalculated`
patches take their cells' values on read (their constructor evaluates).
Refused with regions: `-copyZero` and `-cellProc` with `-allRegions`, uniform directories, and reconstructPar `-newTimes`
and `-rm` with `-allRegions`. Gate `foundationParRegions`
(`tests/utilities/foundation_par_regions_validation.sh`): a fluid and a
solid region, decomposePar -allRegions, reconstructPar -allRegions (also
with -latestTime), decomposePar -region, and decomposePar -allRegions
-noFields then -fields -allRegions, every file and log identical to
OpenFOAM 13's. The OpenFOAM 13 tutorials heatedDuct, wallBoiling and
rivuletPanel give identical decomposePar/reconstructPar runs, except those
decomposed with scotch.

Missing complete meshes: when the complete mesh (of the case or a region)
is missing, or the processor meshes have no `cellProcAddressing` (after a
parallel snappyHexMesh, extrudeToRegionMesh or splitMeshRegions),
reconstructPar rebuilds the complete mesh as OpenFOAM 13 does: each
processor mesh added to an empty mesh, then merged pairwise in a tree
(`Merging mesh a with b`) through the faces of `procBoundary<a>to<b>`
paired face by face, processor patches removed. It writes the complete mesh
(points at 10 digits or more), `cellProc` and the processors' point, face
and cell addressing, then reconstructs the fields. Refused: processorCyclic
patches, refinement data, processor sets (use `-noSets`) and `-cellProc`.
Gate `foundationParRebuild` (`tests/utilities/foundation_par_rebuild_validation.sh`):
both regions of the two-region case rebuilt with `-allRegions` (one without
its complete mesh, one without processor addressing) and one with `-region`,
every file and log identical to OpenFOAM 13's, with a must-fail control; the
rivuletPanel tutorial's reconstructPar of the film and panel meshes built by
a parallel extrudeToRegionMesh is identical.

### OpenFOAM v2412 cases

On a v2412 case (controlDict banner `Version: v2412` or later) decomposePar
runs as v2412's: its log (`Decomposition method ... (region region0)`, the
per-processor point counts, a zero-cell processor on one line, the summary
at the case's write precision, `Processor p: field transfer`, debug switches
printed again for every processor database), simple and hierarchical
coefficients from `<method>Coeffs`, then `coeffs`, then the dictionary
itself, v2412's coordinate rotation, typed empty field lists, long lists in
the `\nN\n(` form (ASCII and binary) and zone files with v2412's `meta`
names. Method `random` (with `agglom`) draws as v2412 does, and a `cellDist`
field in the time directory is left out. `-region`, `-allRegions`, `-copyUniform` and `-no-sets` are
accepted; a region reads `system/<region>/decomposeParDict`, where an entry
for it under `regions` sets its method, coefficients and the number of
domains its method splits into (the mesh still gets every processor).
`-allRegions` takes the regions of `constant/regionProperties` (region
types in sorted order) one after the other, as v2412 does. Uniform
directories are linked. Sets are written as v2412 writes a HashSet: in hash
table order and always in ASCII. Generic patch fields (types from libraries
decomposePar does not load) write their entries token by token, sub-dictionaries
included, and so do the boundary entries of patch types it does not load
(overset). A binary case asking for compression is written uncompressed
with v2412's warning, at every point v2412 reads the controlDict. hexRef8
refinement data is split with the mesh: `cellLevel` and `pointLevel`
through the addressing, `level0Edge` as it is, and `refinementHistory` as
v2412 clones it per processor (split entries whose 8 cells all go there,
then the processor's visible cells) and compacts it on writing, in ASCII or
binary.
Lagrangian clouds in the decomposed time are split by the cell of each
particle (in the processor's cell order), the tet face moved to the
processor's face, and `Cloud<passiveParticle>` coordinates and the labelled,
scalar and vector fields written in ASCII as v2412 writes them. Refused: more
than one cloud, binary or compact cloud files, and processors that get no
particles. Cyclic AMI/ACMI patches are refused (v2412 logs their AMI
coverage while reading the mesh). On v1912 cases clouds are refused instead
of being skipped.
Decomposition constraints: `geometric` (selections `surface` with a
closed `triSurfaceMesh`, `box`, `sphere` and `cylinder`, each keeping the
faces it encloses inside one domain; a `disk`, `plate` or `plane` surface
gets v2412's "unclosed ... ignoring" warning; `grow`) and `preserveBaffles`
(refused when the mesh has baffles). The cells joined by the kept faces are
split as one weighted region each, by Scotch as v2412 does. `-dry-run`
writes v2412's report (the domain sizes and neighbours) and, with
`-cellDist`, `cellDist.vtu`, and decomposes nothing. A v2412 case with no
time directories is decomposed at the controlDict start time.
A finite-area mesh (`constant/finite-area/faMesh`) is split with the
volume mesh as v2412's faMeshDecomposition splits it (each area face with
its volume face; the processor's internal edges, then each patch's, then
the edges shared with each other processor), with its log, processor
`faBoundary`/`faceLabels` and addressing files, and the area fields of
the time (`fixedValue`, `calculated`, `zeroGradient`, `slip`,
`inletOutlet`, `symmetry`, `empty` conditions; processor patches take the
face across). `-no-finite-area` skips it. Refused: edge fields, other
area patch types, finite-area meshes of a region, and finite-area meshes in
v1912 cases.
A mesh whose points moved (points in a time directory up to the start
time, faces in constant) is split on the moved points; each processor gets
the constant points in `constant/polyMesh` and the moved ones at that time.
A changed topology is refused, and moved points in v1912 and OpenFOAM 13
cases too.
With `libs (atmosphericModels)` the atmBoundaryLayerInlet velocity, k,
epsilon and omega conditions are evaluated as v2412 constructs them (the
log-law profile at the face centres unless `initABL` is off; uniform `z0`
and `d` only) and written in v2412's form; other atmospheric types are
refused.
reconstructPar on a v2412 case writes v2412's log and forms: `Create
time` and the controlDict reports of each processor's Time, `Reconstructing
fields` with `region=`, per time the FV fields (internal, volume, surface;
scalar to tensor) and point fields class by class with sorted names, then
the lagrangian cloud (or `No lagrangian fields`) and the finite-area
fields (or `No FA fields`). A time whose processor meshes changed topology
(a decomposed `dynamicRefineFvMesh` run, as in the oscillatingBox
tutorial's Allrun) is reconstructed after `reconstructParMesh` has written
the complete mesh and the processor addressing at that time: the meshes
and addressing are read there, and the processors' hexRef8 data
(`cellLevel`, `pointLevel`, `level0Edge`, `refinementHistory`, read twice
per processor as v2412 reports it) is combined and written with the mesh,
the refinement histories one after the other and compacted. Patch
fields keep the value where the processor fields wrote it, generic ones are
written as primitiveEntry writes them. A cloud (one, ASCII, on an unmoved
mesh) is reconstructed as lagrangianReconstructor does: processors in order,
cell and tet face mapped, tet point mirrored where the face's owner side
differs, coordinates plus positions computed in the complete mesh's tets,
IOFields by type with sorted names, each type followed by its compact
field fields (collision records, `<type>FieldField`), whose lists are
joined as written (`-0` written back as `0`, as OpenFOAM reads it as a
label). `-lagrangianFields '(a b)'` reconstructs only the named cloud
fields (coordinates and positions always); regular expressions are
refused, and the `\` a shell line continuation leaves inside a quoted
list matches no field, as in v2412. Binary clouds are joined in v2412's
binary layout; several clouds are reconstructed in directory order, and
a cloud without particles (the referredParticleCloud of a parallel
collision run) is written empty, as v2412 does (its coordinates and
positions only with a collated or masterUncollated file handler). decomposePar splits the
compact field fields too, binary clouds and several clouds (a processor
without particles of a cloud gets no directory for it), and on v2412 cases
it decomposes DimensionedFields (such as a cloud's `kinematicCloud:UCoeff`)
as well. DimensionedFields (`vol<Type>Field::Internal`) are written with
one blank line after the dimensions, as v2412. Area fields are put in place by each
processor's face and edge addressing (patch types fixedValue, calculated,
zeroGradient, slip, inletOutlet, empty, symmetry). A collated case
(`processors<N>/`, decomposedBlockData files) is read as v2412 reads it:
each processor's block, with processor 0's FoamFile header, as if it were
its own `processor<p>/` (written while reconstructPar runs, then removed).
Coded patch fields
(codedFixedValue, and coded Function1s in uniformFixedValue and the flow
rate inlets) print v2412's `Using dynamicCode for ...` line once per
processor and library, and need the library already compiled in
`dynamicCode/` (v2412 would compile it and print wmake's output);
codedFixedValue is written as v2412 writes it (type, value, name, code
entries), coded and expression Function1s as primitive entries. Refused for
now: codedMixed, processor sets, refinement data, more than one cloud,
finite-area edge fields and finite-area fields of a region. `-allRegions` runs over the regionProperties regions as v2412 does (one header, the first region also copying the time's uniform/). Gate `reconstructPar2412`
(`tests/utilities/reconstruct_par2412_validation.sh`).
`-fileHandler collated` writes `processors<N>/` as v2412 does: one
decomposedBlockData file per object (binary header with the processor
files' `data.format` and `data.class`), holding each processor's file
without banner and footer, the header on processor 0 only. Refused with
`-region`/`-allRegions`, over existing processor directories, with
compressed files or files that not every processor has (clouds).
codedFixedValue patch fields are decomposed (v2412's `Using dynamicCode
for ...` line while the field is read, written as type, value, name and the
code entries) when their library is already compiled in `dynamicCode/`;
coded Function1s are refused, since decomposePar runs their code.
A uniformFixedValue whose `uniformValue` is a patch expression (`type
expression`) is written back as read, its tokens spaced as v2412 writes
them, and keeps its `value` (refused without one).
The `constraints` dictionary is followed for `preservePatches` (cyclic
patches), `preserveFaceZones` and `refinementHistory` (no history file):
the constrained cells are grouped and the groups split by the weighted
simple or hierarchical method, as v2412 does. Refused for now: other
methods with constraints (scotch cannot be matched anyway), AMI patches in
`preservePatches`, a `refinementHistory` constraint with a history file
and file handlers other than uncollated and collated. Gate `decomposePar2412`
(`tests/utilities/decompose_par2412_validation.sh`): a cyclic case with
preservePatches and refinementHistory, a binary case with a preserved
faceZone, `-cellDist` and hexRef8 data (a two-level refinementHistory), a region case and a two-region `-allRegions` case
(mapped wall, regions entry, generic patch type), a `-fileHandler collated` case, every processor file and log
identical to stored v2412 output, with a must-fail control. The v2412
pitzDaily, pitzDaily_fused, implicitAMI-nonblocking and
discInConstantFlowCyclicBCs tutorials decompose identically, and so do the
five adjoint 3DBox topology tutorials (binary refinementHistory).

## redistributePar

```
vela redistributePar -decompose|-reconstruct [-parallel] [-case <dir>]
                     [-decomposeParDict <file>] [-cellDist] [-time <ranges>]
                     [-latestTime] [-noZero] [-withZero] [-newTimes]
```

`vela redistributePar -decompose` writes what v1912's
`mpirun -np N redistributePar -decompose -parallel` writes, without MPI
(N is `numberOfSubdomains`): the processor meshes of decomposePar plus
empty zone files, a `procAddressing` file (`mapDistributePolyMesh`, ASCII
or binary) and a `tag` on processorCyclic patches; the fields of the one
selected time (the start time, `-latestTime` or `-time`) at a write
precision of at least 10, as the turbulence, thermophysical and radiation
libraries read and write them (wall functions, `MarshakRadiation`, whose
master keeps the undecomposed `refValue`, `greyDiffusiveRadiation`,
`overset`, `cellMotion`, ...). Point fields and sets are not written. The
hierarchical method splits as in a parallel run: every split but the last
is the pivot v1912's bisection settles on, within a tolerance of
1e-3 cells per processor.

`-reconstruct` joins the fields of the selected times of a case that
redistributePar decomposed (the processor meshes must have
`faceProcAddressing`) like reconstructPar, in the libraries' written form.
Each time uses the processor meshes of that time (a mesh written to a time
directory by a redistribution, else `constant`); processors without cells
are skipped. The undecomposed mesh is not rewritten (v1912 writes its own
reconstruction, in a different cell order).

Without `-decompose` or `-reconstruct`, a decomposed case is redistributed
to the `numberOfSubdomains` of the (`-decomposeParDict`) dictionary: the
fields of the start time (`startFrom`, `-latestTime`, `-time`) are joined
on the undecomposed mesh and decomposed again. As v1912 (without
`-overwrite`) the new processor meshes and fields go to the next time
(time + deltaT), each processor that held no mesh gets an empty mesh in
`constant`, and `-cellDist` writes the wanted processor of each cell as
`cellDist` on the old processors at the time read. The new processor meshes
are decomposePar's with fvMeshDistribute's cell order (the cells as they
arrive from the old processors, each in its old order), so the pressure
reference cell and the solution match a v1912 run; faces and points keep
decomposePar's order. Under `mpirun ... -parallel` the master does the work.

With `-overwrite` the redistributed meshes replace the processor meshes in
`constant` and the fields of the time read are rewritten there; when the
new count is smaller, the processors past it keep an empty mesh and empty
fields, as OpenFOAM writes them (their `procAddressing` excepted: Vela
writes the cell, face, point and boundary ProcAddressing lists, which its
`-reconstruct` reads). A solver or utility then runs on the first
processors when `system/decomposeParDict` asks for as many as there are
ranks, as OpenFOAM does. `-region <name>` redistributes or reconstructs one
region (`constant/<name>/polyMesh`, `<time>/<name>`), v1912 and v2412.

OpenFOAM v2412 cases: `-decompose` writes what v2412's decomposePar
writes (its patch field forms and processorCyclic patches), plus empty
zone files and `procAddressing` in v2412's layout (every sub-list on one
line, the communicator after the flips); method scotch splits as v2412
does on one Scotch thread. Existing processor directories, collated
`processors<N>` included, are removed first, and `-fileHandler collated`
writes v2412's collated form. Redistributing a decomposed v2412 case with
scotch notes that the new split is serial scotch's on the whole mesh, not
v2412's parallel PT-Scotch split: the flow is the same, but a pressure
reference cell can move. v2412's redistributePar does not link
libthermoTools, so its conditions (coupled-temperature baffles,
`externalWallHeatFluxTemperature`, `lumpedMassWallTemperature` and the
others) are written generically in both directions, their entries as read
and the value last; one with a field entry (`uniform`/`nonuniform`) is
refused. Gate `redistributeParScotch2412`.
`-no-finite-area` (v2412+) leaves the finite-area mesh and fields alone
(filmPanel0 decomposes that way, then runs `makeFaMesh -parallel`).
Redistributing a decomposed case that has an area mesh to another
processor count (`-overwrite`, v2412's faMeshDistributor) decomposes the
undecomposed area mesh and the reconstructed area fields onto the new
processor meshes, with processor patches ordered by neighbour as
faMeshDistributor orders them, and notes it as an approximation (with
method simple, the area meshes and fields are v2412's file for file;
other splits are not checked). A collated case (`processors<N>`) is
redistributed into `processors<new N>`; the new processors carry their
addressing to the undecomposed mesh (cellProcAddressing and the others)
in place of v2412's `procAddressing` map. filmPanel0's whole
Allrun-parallel (4 to 12 processors) runs this way and gives v2606's film
fields. Gate `filmShell`, case manningRedist. Refused: an area mesh with
`-region`, without `-overwrite` or without the undecomposed area mesh,
and redistributing a collated case to fewer processors.

`-reconstruct` in v2412 cases also joins clouds, as v2412's
parLagrangianDistributor does: each parcel's position on its processor mesh
is located again in the whole mesh from the matching cell (new barycentric
coordinates and tet), coordinates and positions are written as
`Cloud<passivePositionParticle>`, and clouds without particles on any
processor are left out. Gate `reconstructParClouds2412`, case
`redistribute`.

Refused: no mode flag on an undecomposed case (v1912 then decomposes into a new time
and writes empty meshes to the other processors), `-allRegions`,
`-dry-run`, `-decompose -region`, `-cellDist -region`, scotch (outside v2412 cases) and other graph methods,
compressed files, Lagrangian clouds (outside v2412 cases)
and patch types whose written form is not decoded.

### Validation

The `redistributePar` section of `tests/utilities/openfoam_validation.sh`
runs OpenFOAM's redistributePar under mpirun and compares every file:
cavity (ASCII, binary, `-cellDist`), pitzDaily (hierarchical 2x2 on 4
processors), channel395 (split across the cyclic), reactingFoam SandiaD_LTS
(radiation and wall-function patches) and overLaplacianDyMFoam heatTransfer
(overset, cellMotion); `-reconstruct` default, `-latestTime` and
`-withZero`; refusals; a must-fail control (a different split).

`tests/parallel/redistribute_par_validation.sh` (gate `redistributePar`)
runs the v1912 tutorial mesh/parallel/cavity step by step under mpirun in
both codes (method simple, writePrecision 17, solvers to 1e-14, shortened
runs): decomposition, renumberMesh -parallel CuthillMcKee and random (with
writeMaps), icoFoam, redistribution 2 -> 5 processors with `-cellDist`,
icoFoam on 5 and `-reconstruct`; then 5 -> 3 processors in place
(`-overwrite`), icoFoam on 3 ranks of 5 processor directories and
`-reconstruct -latestTime`, and a region 6 -> 4 in place and back
(`-region`). Processor meshes, addressing and
renumbered fields are compared file by file, solution fields to 1e-8
(1e-14 in practice), the redistributed and reconstructed ones matched by
cell and face centre; a must-fail control changes nu by 0.1%.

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

Without `-consistent`, only an empty `patchMap` and `cuttingPatches`
(system/mapFieldsDict) with no volume field of the source in the target
time are supported (OpenFOAM 13's hopperEmptying tutorial maps only its
cloud this way).

v2412 cases without `-consistent`: a `patchMap` of (target patch, source
patch) pairs gives each face of the target patch the value of the source
patch face nearest its centre (meshToMesh0's distance to the face's
triangles about its centre; a face equally near two source faces is
refused, as OpenFOAM's octree picks one). The source value is the patch
field's value, or the face cells' for zeroGradient; a target patch that
writes no value keeps writing none. Patches named in no pair keep their
values, as in OpenFOAM, and a pair naming a source patch the source mesh
lacks is skipped. `cuttingPatches` entries are refused. The source case
is relative to the working directory, not to `-case`.

Clouds in OpenFOAM 13's format (barycentric `positions` of class
IOPosition, no `coordinates` file) are mapped as OpenFOAM 13's
mapFieldsPar does: each parcel goes to the first target cell that overlaps
its source cell and holds it in one of its tets, is located from that
cell's centre (tracking::locate) and keeps every lagrangian field
(collision records included), written at the target's precision; an
integer token in a scalar field is read as a label (`-0` becomes `0`). A
parcel no overlapping target cell holds is refused (OpenFOAM drops it but
still writes all its field values). Gate: `foundationHopper`.

Not supported yet (stop with `unsupported`): a non-empty `patchMap` or
`cuttingPatches` without `-consistent`, the `direct`,
`mapNearest` and `correctedCellVolumeWeight` methods, other patch methods,
regions, decomposed or coupled (cyclic, processor, mapped) patches, patch
types other than calculated, fixedValue, zeroGradient, fixedGradient,
mixed, inletOutlet, outletInlet, noSlip, slip, movingWallVelocity, the
wall functions (kqR, epsilon, omega, nutk, nutU, nutLowRe, nutUSpalding,
v2, f) and constraint types, a target patch type that differs from the
source's, patches that do not cover each other (OpenFOAM aborts or maps
garbage), sphericalTensor fields, compressed field files and clouds in the v1912
format (pass `-noLagrangian`). `-subtract` on a case with empty patches fails as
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

Without `-consistent` on v1912 cases (system/mapFieldsDict, meshToMesh0):

- Cells are mapped as with `-consistent`. Only the volume fields the
  target time (or an earlier one) already has are mapped, scalar fields
  first, then vector and tensor fields.
- A `patchMap` (target patch, source patch) pair gives each target face
  the value of the nearest face of the source patch; a later pair for the
  same target patch replaces an earlier one.
- A `cuttingPatches` patch takes, at each face centre, the source cell
  value (`mapNearest`) or the cellPoint interpolation in that cell
  (`interpolate`, `cellPointInterpolate`); the cell is found by
  meshToMesh0's walk from the previous face's cell, so on a face between
  two equally near source centres the same cell as OpenFOAM is taken.
  Faces outside the source keep their values; mixed cutting patches are
  refused.
- Every other patch keeps its values. The log is v1912's.

Without `-consistent` on OpenFOAM v2412 cases (the target's controlDict
banner), Vela maps as v2412's mapFields does with a system/mapFieldsDict
whose `patchMap` and `cuttingPatches` are empty, and prints its log:

- Only the volume fields both cases have are mapped, cell by cell, as
  above (`interpolate` or `mapNearest`). Patches keep what the target file
  says, as reading leaves them (a mixed patch is re-evaluated from the
  target's own cells and written with v2412's `source` entry). The
  target's surface and point fields are renamed `<name>.unmapped`.
- A Lagrangian cloud in the source time is mapped parcel by parcel: each
  parcel is tracked from the centre of each target cell that maps to its
  source cell, in ascending order, and the first track that reaches it
  places it. Its label, scalar, vector and tensor fields and field-fields
  are copied for the parcels found.

Not supported yet (stop with `unsupported`): non-empty v2412 `patchMap`
or `cuttingPatches` in this form,
`cellPointInterpolate` without `-consistent`, more than one cloud, binary
clouds, a parcel no track reaches, `-subtract`, regions and decomposed
source or target cases.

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

`tests/utilities/map_fields2412_validation.sh` (gate `mapFields2412`)
compares the log and every file of the target case with what v2412 wrote
for a skewed, graded block mapped onto a finer one (T, U and a mixed
patch, a surface field, a cloud of 40 parcels with label, scalar, vector,
label field-field and vector field-field fields), with `interpolate` and
`mapNearest`, and a must-fail control (a target vertex moved by 0.01).
The hopper tutorial's mapFields call (hopperInitialState onto
hopperEmptying, 3300 parcels) is identical as well.

## checkMesh

```
vela checkMesh [-case <dir>] [-constant] [-time <t>] [-latestTime] [-noZero] [-allGeometry] [-allTopology]
               [-writeFields '(<fields>)'] [-writeAllFields] [-writeAllSurfaceFields]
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
checks fail, like OpenFOAM. Broken meshes get OpenFOAM's error lines and
sets too: zeroAreaFaces, zeroVolumeCells, nonClosedCells,
wrongOrientedFaces, skewFaces, and non-orthogonality errors (faces at 90
degrees or more fail the check).

`-allTopology` adds the edge statistics, the zip-up check (zipUpCells),
face-face connectivity (edgeFaces), cells with one or two internal faces
(oneInternalFaceCells, twoInternalFacesCells) and the region
connectivity notes. `-allGeometry` adds the bounding-box column of the
patch table and the face-tet, edge-length, point-nearness, face-angle,
flatness, cell-determinant, concave-cell, face-weight and volume-ratio
checks with their sets (lowQualityTetFaces, shortEdges, nearPoints,
concaveFaces, warpedFaces, underdeterminedCells, concaveCells,
lowWeightFaces, lowVolRatioFaces). Cyclic faces count with the cell
across, as in OpenFOAM; cyclicAMI faces count as boundary faces (they
couple fields, not geometry). For each cyclicAMI couple `-allGeometry`
logs the AMI construction (face counts, weight sums, faces below
lowWeightCorrection, v2412's bounding-box warning) and writes the
face-area weight sums of both sides to postProcessing/checkMesh as vtk
surfaces (`<patch>-src_<time>.vtp` and `<patch>-tgt_<time>.vtp` for v2412,
`patch<i>-src_`/`-tgt_` for v1912). `-allGeometry` with cyclicPeriodicAMI
or processor patches is refused for now. On a v2412-or-later case a mesh
with cyclicACMI couples is checked as OpenFOAM reads it: each couple's AMI
is built (and its coverage logged) as the mesh is read, from the unscaled
face areas, and the checks see the coupled faces scaled by their coverage
and the blockage faces by the rest (gate `createPatchAcmi2606`; refused on
v1912 cases, with several regions or with moved points).

On an OpenFOAM v2412 case (controlDict banner) the report follows v2412:
the options listed under "Check mesh...", a `".*"` row for the whole
boundary, the pointZone table, the multiZoneFaces / multiZoneCells /
multiZonePoints sets with `-allTopology`, "Illegal cells" wording, and
old-style fvSolution solver entries printed in the new form, as v2412's
fvMesh does when it reads them. In both dialects the empty and wedge
directions come from the summed patch normals, 2-D meshes get the
edge-alignment check (nonAlignedEdges), the sets are gzipped with
writeCompression on, and their labels are in the order of OpenFOAM's hash
table.

`-writeFields '(<fields>)'` and `-writeAllFields` write the mesh-quality
fields of OpenFOAM v2412 in the checked time directory, with its patch
types and log lines: nonOrthoAngle, faceWeight, skewness,
cellDeterminant, aspectRatio, cellAspectRatio, cellShapes, cellVolume,
cellVolumeRatio, minTetVolume, minPyrVolume, cellRegion, wallDistance
(meshWave, written only when fvSchemes has a wallDist method), cellZone
and faceZone (a surfaceScalarField). On OpenFOAM v1912 cases only
nonOrthoAngle is matched. On OpenFOAM v2606 cases `-writeAllSurfaceFields`
adds the face values as surfaceScalarFields face_nonOrthoAngle,
face_faceWeight, face_skewness, face_cellVolumeRatio and face_minPyrVolume,
and the cell fields take v2606's forms (faceWeight keeps the larger value on
patch faces; minPyrVolume takes each patch face's own pyramid; gate
checkMesh2606). Meshes with AMI, ACMI, processor or overset patches, other
wallDist methods and `-writeAllSurfaceFields` on older cases are refused.

fvSchemes `geometry` (OpenFOAM v2006 and later) sets the face and cell
centres every check uses. `highAspectRatio` is ported: each centre is
blended towards an average (a face: its edge midpoints weighted by edge
length, a triangle its centroid; a cell: its face averages weighted by face
area, empty and wedge faces left out) by a weight that goes from 0 at
`minAspect` to 1 at `maxAspect` of the cell's aspect ratio (a face takes the
larger of its cells'); areas and volumes stay (gate checkMesh2606 case
aspect; airfoilWithLayers' log, sets and fields are identical to v2606's).
It is refused with coupled patches, and the other geometry types are
refused. snappyHexMesh takes `highAspectRatio` too: every quality check
of the castellation, snap and layer stages uses the blended centres, as
OpenFOAM's fvMesh does (gate snappyHexMesh2606 case har; airfoilWithLayers'
whole Allrun is identical to v2606's), except with the displacement motion
solver mesh shrinker, which is refused. The solvers refuse any geometry
other than `basic`.

Times are picked as OpenFOAM's timeSelector does: constant with
`-constant`, then every time directory (or those of `-time` /
`-latestTime`), without time 0 under `-noZero`; with none, constant and
OpenFOAM's "No time specified or available" warning. The first is
reported, read at its mesh instance (including points moved by
moveDynamicMesh); a later time whose faces changed is checked again in
full (with v2412's "Number of patches has changed" warning when they did).
A later time whose points alone moved is refused (OpenFOAM checks only
its geometry).

Not supported yet (stop with `unsupported`): `-writeSets`, `-meshQuality`, `-region` and `-noTopology`.
Quantities that are pure round-off (openness,
skewness of perfectly regular meshes, around 1e-16 to 1e-13) print other
digits than OpenFOAM's.

### Validation

The `checkMesh` section of `tests/utilities/openfoam_validation.sh`
compares the whole report (numbers to 1e-5, round-off-sized ones below
1e-10) and every set written on 16 tutorial meshes: pitzDaily, elbow
(Fluent), airFoil2D, tank3D and sphereTransport (shipped meshes),
channel395 (zones, cyclics), the SRF mixer (rotational cyclics),
backwardFacingStep2D (high aspect ratio, severely non-orthogonal faces),
twoSimpleRotors (three regions, empty patches), DLR_A_LTS (wedges),
squareBend and TJunctionArrheniusBirdCarreauTransport (controlDict
variables), nanoNozzle (nanometre cells, cellZones) and
windshieldDefrost (writePrecision 10), iglooWithFridges (snappyHexMesh,
polyhedra), pipeCyclic (cyclicAMI; the weight-sum files are compared byte
for byte), plus a must-fail control (the
mesh scaled by 1.001 for VelaCFD only). All of them are checked again with `-allGeometry -allTopology`, together with
two synthetic two-block meshes with a pulled-in corner (one with negative
volumes, one still valid), and a must-fail control. The `checkMesh2412` gate
(`tests/utilities/check_mesh2412_validation.sh`) compares the report and
sets against stored v2412 output for three synthetic cases (overlapping
zones with gzipped sets and an old-style solver entry, a mesh with
negative volumes, a 2-D mesh with edges out of plane, two blocks joined by
a partly covering cyclicAMI), with all checks, with the default ones and
with `-writeAllFields` (every field compared without its banner), and the
zones case with `-latestTime` on a time holding moved points; the v1912
section checks `-writeFields '(nonOrthoAngle)'` on pitzDaily.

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
vela topoSet [-case <dir>] [-dict <file>] [-region <name>]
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
  `insidePoints`, within `set` when given) and v2412's boundaryToCell
  (owners of the boundary faces). Face sources: boxToFace, boundaryToFace,
  patchToFace, labelToFace, faceToFace, zoneToFace, normalToFace,
  cellToFace, pointToFace (any, all, edge). Point sources: boxToPoint,
  labelToPoint, pointToPoint, zoneToPoint, nearestToPoint, cellToPoint,
  faceToPoint. Zone sources: setToCellZone, setToFaceZone, setsToFaceZone
  (faces oriented away from `cellSet`, `flip` reverses), faceZoneToFaceZone,
  setAndNormalToFaceZone (new faces oriented along `normal`), patchToCell
  (owner cells of the patches' faces), v2412's
  planeToFaceZone (faces between cells on either side of the plane,
  `option all|closest`; refused on meshes with coupled patches),
  setToPointZone. Also haloToCell (grow or shrink by `steps`),
  shapeToCell (`shape hex`), targetVolumeToCell (`volume`, `normal`,
  `set`), regionToFace (`set`/`zone`, `nearPoint`), sphereToFace,
  sphereToPoint, cylinderToFace, cylinderToPoint and, in v2412 cases,
  faceZoneToCell (`option front|back|both`), cellToFaceZone (`set`/`sets`/
  `zone`, `flip`) and cellToFace `option outside`. A source of another
  kind adds its labels as they are (a cell source on a faceSet, as
  OpenFOAM does). Face and point sets are synchronised across cyclic
  patches after each action. A `sourceInfo` sub-dictionary is accepted
  too, and an action may be named (`heater { ... }`, as v2412 reads it).
- `-region <name>`: the mesh and sets in constant/<name>/polyMesh, fields
  in <time>/<name>, and the dictionary `-dict <dir>/<file>` read from
  <dir>/<name>/<file> (system/<name>/topoSetDict by default), as OpenFOAM
  resolves it.

Set files are written sorted (OpenFOAM writes them in hash order; both
read either), gzipped with writeCompression on. regionToCell finds its
points as OpenFOAM's polyMesh::findCell does (the cell octree with its
random bounds), and log numbers use the controlDict writePrecision. Not supported yet (stop with `unsupported`): other sources
(surfaceToCell, searchableSurfaceToFace, ...), regionToCell `nErode`,
`-time`, `-constant` on a case with time directories, OpenFOAM v2412
meshes with cyclicACMI patches (reading them logs the ACMI coverage) and
decomposed cases.

The log is OpenFOAM's from `Create time` on (the `Create polyMesh` and
`Reading <dictionary>` lines; the start time's name when the case has no
time directory, as OpenFOAM's time selection gives it).

### Validation

The `topoSet` section of `tests/utilities/openfoam_validation.sh`
compares every set and zone both tools write (labels, face flips;
compare_topo_set.py): two pitzDaily dictionaries with every action and
every source kind, the topoSetDicts of 12 tutorials (fire, multi-region,
overset regionsToCell, baffles, porous zones, binary cases, empty zones)
and a must-fail control. `tests/utilities/topo_set2412_validation.sh`
(gate `topoSet2412`) compares planeToFaceZone (all, closest, a subtract),
setAndNormalToFaceZone and a dictionary with most sources and actions
with stored v2412 output, log included: in a v2412 case the messages take
v2412's wording ("cell sets: (c1)", "Using zone", "centres within
cylinder", regionToCell's region report, "Removing zone"). The squareBend
tutorials and sphereDrop give the same sets, zones and log as v2412;
setsToFaceZone orientation warnings still come in face order. A third
case ("more": cyclic ends, writePrecision 12) covers haloToCell,
targetVolumeToCell, cellToFaceZone, faceZoneToCell, regionToFace, the
sphere/cylinder face and point sources, missing-patch warnings and
searchableSurfaceToCell. searchableSurfaceToCell takes the cells whose
centre a box, sphere or cylinder encloses (boundary included, as v2412's
volume test), or a closed triangulated surface from constant/triSurface
(`triSurfaceMesh` / `closedTriSurfaceMesh`, read as triSurface reads
it; a cell is in when the nearest triangle faces away from its centre,
an open surface is refused; not in single-precision builds); other
surface types and `transform` are refused.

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
- The mesh is read from the latest time directory up to the start time
  that holds polyMesh/faces (else constant), as OpenFOAM finds it (`vela
  topoSet` does the same; `vela subsetMesh` refuses such a mesh).
- The mesh goes to <start time + deltaT>/polyMesh, or replaces the mesh
  it read with `-overwrite`, which also deletes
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

### OpenFOAM v2412 cases

On a v2412 case (the controlDict banner) `vela createPatch` follows
v2412's createPatch and prints its log (`Create mesh`, the patchSet
warnings for names or patterns that match nothing, `Adding patches to
mesh`, each new patch's dictionary with `nFaces 0; startFace 0;`,
`Repatching mesh`, `Removed zero-sized patch`, `Writing repatched mesh`):

- A name or pattern that matches no patch is matched against the patch
  groups (`wall`, ...), which can include the patches just added.
- An existing patch named in the dictionary gets the faces silently.
- Every patch left without faces is removed, the new ones and coupled
  ones too.
- A repatched face keeps only the first faceZone holding it; zones are
  written sorted, as v2412's mesh change does.
- An `AMIMethod` in `patchInfo` adds `requireMatch false`.

v2412 puts each new patch before the first processor patch, v2606 before
the first processor or empty patch, and v2606 keeps the new patches that
end up with no faces (the patch indices in the log follow). The AMI of a
cyclicACMI couple is logged from the unscaled face areas (a partly covered
face counts as blended).

Refused in v2412: `patchFields` in `patchInfo` (v2412 rewrites the fields),
`pointSync true` with coupled patches and an empty coupled patch whose
neighbour has faces.

In every dialect the mesh is written with at least 10 significant digits
(boundary scalars included), as createPatch raises the stream precision.
Gate `createPatch2412` compares log and case files with stored v2412
output on a synthetic case (with and without `-overwrite`, plus a
must-fail control).

### OpenFOAM 13 cases

On an OpenFOAM Foundation case `vela createPatch` follows OpenFOAM 13
(`-mesh <name>` for `constant/meshes/<name>`; face zones keep their face
labels, as OpenFOAM 13 does not map them): no
`pointSync`, `patches` as a dictionary (or the older list), faces from
patches (names, groups, regular expressions), a face set, a faceZone or a
zone generator (`constructFrom zone` with a `zone` dictionary, run as a
face zone: box, sphere, cylinder, patch, normal, ...), zero-sized patches
removed except constraint types, the mesh overwritten unless
`-noOverwrite`, and OpenFOAM 13's log. Coupled patches cannot be created
or changed yet. Gate `createPatch13` compares log and polyMesh with stored
OpenFOAM 13 output on synthetic cases; the hotRoomComfort, smallPoolFire2D/3D,
elipsekkLOmega and potentialFreeSurfaceMovingOscillatingBox tutorials give
identical logs and meshes.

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
- `edges`: `arc` (three-point form, and v2412's `origin` form),
  `polyLine`, `spline` (Catmull-Rom) and `line`.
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
- Named vertices and blocks (`name v0 (0 0 0)`, `name b0 hex ...`): a
  name stands for its label in blocks, edges, projected faces and patch
  faces; a patch face may also be given as `(block face)`, the block's
  face in hex-model order (a block name works as the block).

- `project` vertices, edges and faces onto `geometry` cylinders (end caps
  included), spheres and `triSurfaceMesh` surfaces (constant/geometry), with v1912's algorithms: a vertex moves to the
  nearest surface point; an edge's straight points are projected, then
  moved along the projected polyline to their parameters and projected
  again until the residual drops; a face's points are projected, then
  respaced along its i and j lines by their initial lengths, and the
  block's points follow the projected faces. v2412 cases use v2412's
  forms: spheres with a vector radius (spheroids) take the nearest point
  on the ellipsoid, `triSurfaceMesh` vertices miss nothing within the
  surface's bounding-box span, and faces may be named `(block face)`.
- `mergePatchPairs`: each pair is coupled with an integral sliding
  interface, as v1912's attachPolyTopoChanger does (zones
  `<master><slave><i>CutPointZone`, `MasterZone`, `SlaveZone`,
  `CutFaceZone`; patches left without faces are removed). Pairs whose
  patches share points are refused.

- `plate` and `extrudedCircle` geometry (a tube of a radius around a
  legacy VTK polyline in constant/geometry), projection onto several
  surfaces at once (onto the intersection line of their tangent planes,
  as v1912's multi-surface nearest), and `projectCurve` edges, started
  from points along an extrudedCircle's centre curve.

Not supported yet (stop with `unsupported`): other geometry types,
projection with `scale` other than 1, extrudedCircle files other than
ASCII VTK, and the `-blockTopology`, `-noClean` and `-sets` options.

### Validation

The `blockMesh` section of `tests/utilities/openfoam_validation.sh` runs
both tools on 15 synthetic block layouts (numbering across blocks, the
boundary face order on every block face, 12 different edge gradings on a
distorted block, arcs, polyLine and spline edges, multi-grading cell
counts, default faces, arcs whose middle point is off the short arc,
projections, mergePatchPairs, named vertices and blocks, projection onto
two surfaces) and on every tutorial blockMeshDict, and compares the whole
polyMesh (points to 1e-9 of the mesh size, everything else exactly;
compare_block_mesh.py). It matches all 290 tutorials OpenFOAM can build
here (pipe bit-identical), and a refused tutorial fails the gate. A
must-fail control changes one grading ratio.

### OpenFOAM 13 cases

On an OpenFOAM Foundation case (`foamRun` or a `solver` entry), `vela
blockMesh` follows OpenFOAM 13's blockMesh: its log (edge and face lines,
merge passes, cell sizes per block, `verbose no`, the `Default:` lines of
`writeOptionalEntries`, the defaultPatch warning, "Deleting polyMesh
directory"), its arc construction (three-point and angle-axis `arc a b
angle (axis)` forms), `-mesh <name>` (system/meshes/<name> to
constant/meshes/<name>; a `-dict` that is not a bare name is logged by its
absolute path), `-noClean`, a bare `-dict` name looked up in
system/, the `internal` and mapped patch types with their written entries,
and OpenFOAM 13's cyclics: the transform is computed on the block topology,
scaled, and written with matchTolerance, neighbourPatch and the rotational
or translational entries; the cyclic faces are reordered as OpenFOAM 13
orders them.

Validation: `tests/utilities/block_mesh13_validation.sh` (gate
`blockMesh13`) compares the log and every polyMesh file with stored
OpenFOAM 13 output for 9 synthetic cases (gradings, curved edges, the
defaultPatch warning, translational and rotational cyclics, mapped
patches with `-region`, `-mesh`, `-dict`) and a second run. All 159
OpenFOAM 13 tutorial blockMeshDicts that run here give identical logs and
meshes. A must-fail control moves one vertex by 1e-6.

### OpenFOAM v2412 cases

A case whose controlDict banner says `Version: v2412` (or later) is meshed
as v2412's blockMesh meshes it, point for point: arcs about an origin
(`arc a b origin [rMultiplier] (x y z)`: the mean radius, the centre moved
along the chord's bisector when the ends are not equidistant or a
multiplier is given), v2412's own three-point arc (a cylindrical
coordinate system at the circumcentre), reversed curved edges divided with
the inverse grading, the end points of straight edges taken as they are,
and points written with at least 10 digits. The grading may follow any
keyword (`grading`, `simpleGrading`, `edgeGrading`) or none, with 1, 3 or
12 entries. Cell counts and other integers may be integral floating-point
values (within 1e-4, as `#eval round(...)` gives), a patch face may be
named `(<block> <face>)` by its block and hex face index, and the
optional `prescale`, `transform` (a cartesian system with an `origin` and
an `axisAngle` rotation; other rotations are refused) and `scale` are
applied to the points in v2412's order. A `sphere` geometry may have a
vector `radius` (a spheroid, v2412's searchableSphere): points project to
its nearest point as v2412 finds it (the 2-D ellipse root for oblate and
prolate shapes, the 3-D ellipsoid root otherwise), so the
spheroidProjected and spheroid7Projected tutorials are identical; and
`#eval` reads `$[(vector) scoped/name]` (and `(scalar)` / `(label)`
casts) as v2412 does. A `triSurfaceMesh` geometry (STL or OBJ, read from
constant/geometry, else constant/triSurface, gzipped or not) is searched
through v2412's triSurfaceSearch octree for the nearest triangle; a
vertex projected onto it is searched within the surface's bounding-box
span and stays where it is when further away. The NACA4412 and both
aerofoilNACA0012 blockMesh meshes are identical. Without that banner, the v1912 forms apply (the
origin form is read the same way).

Validation: `tests/utilities/block_mesh2412_validation.sh` (gate
`blockMesh2412`) compares every polyMesh file with stored v2412 output for
three synthetic cases (all arc forms and gradings in binary, an ASCII
wedge built from `#eval` values, and a transformed two-block case with
`(block face)` patch faces) and two projection cases (a cube in a sphere
with projected edges and faces, the same cube in an ellipsoid with three
different radii taken through `$[(vector) ...]`, the cube projected onto a
triangulated ball (STL) with one projected vertex, and a face and edges
projected onto a cylinder). The angledDuct tutorials and the
moveDynamicMesh badMove and faceZoneBlock meshes are identical too. The arc-origin tutorials that run here
(cylinder, mixer, rotatingCylinders, offsetCylinder, plateHole,
chargedWire, oscillatingCylinder, squareBend and squareBendLiq,
pipeCyclic, the two cylinder cases of reactingParcelFoam and
liquidFilmFoam, refineFieldDirs) give the same points, faces, owner and
neighbour. The log is v2412's, compared by the gate too: the topology
statistics (with the "undefined faces" warnings when faces are left to the
default patch), the merge passes (topological, or geometric with
`mergeType points` or collapsed blocks), each block's first and last cell
sizes and the mesh summary with its bounding box; `verbose false` drops the
topology lines as v2412 does. Negative grading ratios stand for their
inverse (1/-r). cyclicAMI and cyclicACMI patches are written with v2412's
AMI entries (`AMIMethod`, `requireMatch`, `restartUncoveredSourceFace`, `fraction`),
mapped patches with `sampleWorld` and `sampleDatabase`. A `#message`
directive at the top level of the dictionary prints its expanded text with
the file and line (on stderr, as v2412 does), a controlDict `profiling`
dictionary prints "profiling initialized", and `DebugSwitches` of
lagrangian types are listed as unregistered. Refused on v2412
cases: cyclicACMI patches in blockMesh (v2412 logs their AMI), a
`coupleGroup` without `neighbourPatch`, and cyclicPeriodicAMI written forms.
Of the 438 v2412 tutorial blockMeshDicts, the ones that run give the same
mesh and log (to the last bit in binary meshes), but for the log lines
OpenFOAM prints while compiling `#codeStream` code. A must-fail
control moves one vertex by about 2e-5.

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

### OpenFOAM 13 cases

On an OpenFOAM Foundation case `vela subsetMesh` takes OpenFOAM 13's
options: the cells come from `-cellZone`, `-cellSet` or
`system/subsetMeshDict` (`zone` a zone generator or a zone name, and an
optional `patch` for the exposed faces); the mesh is overwritten unless
`-noOverwrite`; the exposed faces go to an `internal` patch
oldInternalFaces. Only `-noFields` runs are supported yet. Gate
`subsetMesh13` compares log and mesh with stored OpenFOAM 13 output; the
damBreak3D, floatingObject and both potentialFreeSurface oscillating box
tutorial runs are identical.

### OpenFOAM v2412 cases

On a v2412 case `vela subsetMesh` writes what v2412's does: the subset
mesh's `polyMesh/pointMesh/boundary` (each patch's point patch type,
`physicalType` and `inGroups`; an `overset` patch is a `patch` with the
overset library loaded, else a `genericPatch`), sets in v2412's list form,
the log line "Adding exposed internal faces to existing patch: X" (a
missing `-patch` patch is created: "new patch: X"), the mapping warnings
with v2412's source lines, and the patch types v2412 constructs in their
own written form. A `uniformFixedValue` point patch gaining points is
evaluated at the start time, its points of the internal field included.
Refused: entries other than the value on exposed faces (v2412 leaves them
uninitialised, e.g. an inletOutlet's inletValue), library types gaining
faces other than fvMotionSolvers' `cellMotion` (the warning's file path
is not decoded), a `pointMesh/boundary` already in the mesh. Gate
`subsetMesh2412` (`tests/utilities/subset_mesh2412_validation.sh`):
four runs on a case with cyclics, a cellZone, v2412 patch types, two
cellSets and a point field, every file and log identical to v2412's, a
refusal check and a must-fail control. All 24 tutorial subsetMesh calls
the v2412 sweep reaches are identical.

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

In the OpenFOAM v2412 dialect the log is v2412's (the replacements, the
boundary's patches and patch groups, the merged boundary printed as
`fieldDict:`, `Loading/Loaded/Merging` lines per file) and files are written
in v2412's spaced form with the controlDict's compression. The
`changeDictionary2412` gate (`tests/utilities/change_dictionary2412_validation.sh`)
compares files and logs with stored v2412 output for a synthetic case with
cyclics and v2412 patch types (changes by patch name, expression and group,
`-disablePatchGroups`, `-constant -dict`, a missing field); every
changeDictionary call the v2412 tutorial sweep reaches is identical.

## stitchMesh

```bash
vela stitchMesh [-case <dir>] [-overwrite] [-intermediate] [-toleranceDict <file>]
                [-perfect | -integral | -partial] <master> <slave>
vela stitchMesh [-case <dir>] [-overwrite] [-dict <file>] [-toleranceDict <file>]
```

Couples patch pairs into internal faces like OpenFOAM v1912's stitchMesh.
Without patch names the actions come from `system/stitchMeshDict` (`-dict`
for another file): entries `{ match perfect|integral|partial; master <m>;
slave <s>; }`, partial when `match` is left out; on the command line the
default is integral.

- `perfect` (perfectInterface): slave points and face centres must match
  master ones within 1e-3 of the shortest master edge. The joined faces go
  into the face zone `<master><slave>CutFaceZone`.
- `integral` and `partial` (slidingInterface in couple mode): the slave
  points are projected onto the master patch, the faces of both patches are
  cut against each other, and the cut faces become internal faces in
  `<master><slave>CutFaceZone` (partial: parts that overlap nothing stay in
  their patch). The new points go into the point zone
  `<master><slave>CutPointZone`; the face zones `<master><slave>MasterZone`
  and `<master><slave>SlaveZone` are added too. `-toleranceDict` reads the
  sliding tolerances (pointMergeTol, edgeMergeTol, nFacesPerSlaveEdge,
  edgeFaceEscapeLimit, integralAdjTol, edgeMasterCatchFraction,
  edgeCoPlanarTol, edgeEndCutoffTol) from `constant/<file>`.

The mesh, its zones, `meshModifiers` (the last action), the volume fields
(the emptied patches with empty values) and `meshPhi` (the swept volumes of
the point motion OpenFOAM does after each change) are written at the next
time (over the original with `-overwrite`) with at least 10 digits, plus
`uniform/time` when that time is a write time. Where a partial match leaves
faces in the master or slave patch, their patch values come from the face
each new face was cut from. Refused: nonuniform patch entries other than
`value` (such as a mixed `refValue`) on such patches, input point zones,
faces of the two patches already in a face zone, and `-intermediate` with
more than one action.

In the OpenFOAM v2412 dialect the sliding interface's face zones are
`<merge>Side0Zone` and `<merge>Side1Zone` (v1912: MasterZone/SlaveZone),
and `meshPhi` (arch line, short lists inline), `meshModifiers` and
`uniform/time` are written in v2412's layout. The `stitchMesh2412` gate
(`tests/utilities/stitch_mesh2412_validation.sh`) compares files and logs
with stored v2412 output for perfect, integral (`-overwrite`), partial and
binary partial stitches; the v2412 simple-cube1 tutorial is identical.

## setSet

```bash
vela setSet -batch <file> [-case <dir>] [-noVTK] [-loop] [-noSync]
                          [-time <ranges>] [-latestTime] [-noZero]
```

Runs the set commands of `<file>` (relative to the working directory) as
OpenFOAM v1912's setSet does in batch mode. Each line is echoed as
`Doing:"<line>"`, cut at `#`, and is one of `help`, `list` (the sets and
zones with their sizes), `time <t>` (go to the nearest time), `quit`, or

```
<cellSet|faceSet|pointSet|cellZoneSet|faceZoneSet|pointZoneSet> <name> <action> [<source> <arguments>]
```

with the actions new, add, subtract (delete), subset, invert, clear and
remove. Sources take their arguments in order, as OpenFOAM reads them
from a command line, for example `boxToCell (0 0 0) (1 1 1)`,
`sphereToCell (0 0 0) 0.1`, `cylinderToCell (0 0 0) (0 0 1) 0.1`,
`rotatedBoxToCell <origin> <i> <j> <k>`, `labelToFace (0 1 2)`,
`patchToFace "wall.*"`, `normalToFace (0 0 1) 0.01`,
`fieldToCell p 0 1`, `nbrToCell 3`, `nearestToPoint ((0 0 0))`,
`cellToFace c0 all`, `faceToCell f0 owner`, `pointToCell p0 any`, and
for zone sets `setToCellZone c0`, `setToFaceZone f0`,
`setsToFaceZone f0 c0`, `faceZoneToFaceZone z0` and `setToPointZone p0`.
An unknown action is ignored and an unknown command reports an error;
a failing command (a missing set, an unknown source, missing arguments)
stops the run with exit status 1 (v1912 prints `End` and exits 0 there).

Sets are read from and written to the latest `<time>/polyMesh/sets` at or
before the current time, else `constant/polyMesh/sets`; with `-loop` they
are written to the current time. Zone sets also write the zone into
`constant/polyMesh/<cell|face|point>Zones`. Unless `-noVTK`, every written
set goes to `VTK/<set>/<set>_<timeIndex>.vtp` like OpenFOAM's (binary XML
PolyData: the points of a point set, the faces of a face set, the outside
faces of a cell set with their cell). The commands run for every selected
time (all times by default, `constant` when there are none) until a
`quit`. Logs, sets, zones and VTK files match OpenFOAM's, except that set
files are written in label order (OpenFOAM: hash-table order) and
setsToFaceZone orientation warnings come in face order.

Refused: interactive mode (no `-batch`), the per-set `list` action (it
prints the set in hash-table order), `regionToCell` and the other sources
Vela lacks, sources of the wrong kind for the set, meshes that change over
time, and face or point sets on meshes with coupled patches unless
`-noSync`. Validated in the `setSet` section of
`tests/utilities/openfoam_validation.sh`, including the setSet batch files
of the hotBoxes, splashPanel and simplePMMApanel tutorials.

## surfaceCoarsen

```bash
vela surfaceCoarsen <input> <factor> <output> [-scale <s>]
```

Runs OpenFOAM's surfaceCoarsen on a surface file (paths relative to the
working directory; OBJ, STL or VTK): Stan Melax's progressive-mesh
reduction, in single precision as OpenFOAM's bundled copy computes it,
orders the vertices by cheapest edge collapse, and the first
`factor * nPoints` vertices (0 < factor <= 1) are kept, with the faces
mapped onto them. The log and the written surface (all points, one
region) match OpenFOAM's. Triangles with a repeated vertex and results
without triangles are refused. Validated in the `surfaceCoarsen` section
of `tests/utilities/openfoam_validation.sh`.

## surfaceRedistributePar

```bash
vela surfaceRedistributePar <surface> <follow|frozen> -parallel [-keepNonMapped] [-case <dir>]
```

Runs OpenFOAM v1912's surfaceRedistributePar on a decomposed case without
MPI: the processors are the `numberOfSubdomains` of
`system/decomposeParDict`. The undecomposed surface
`constant/triSurface/<surface>` starts on the master. With `follow` every
processor takes the triangles that overlap its mesh bounding box (grown as
OpenFOAM grows it, with its random numbers), in surface order with their
points in order of first use; `-keepNonMapped` leaves the master every
triangle no other processor took. With `frozen` the master keeps the whole
surface. Each processor gets `processor<N>/constant/triSurface/<surface>`
and `<surface>Dict`; the log and the files match OpenFOAM's. Already
decomposed surfaces and the `independent` and `distributed` types (which
decompose the triangles with decomposeParDict) are refused. Validated in
the `surfaceRedistributePar` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceSplitNonManifolds

```bash
vela surfaceSplitNonManifolds <input> <output>
```

Runs OpenFOAM's surfaceSplitNonManifolds on a surface file (paths relative
to the working directory; OBJ, STL or VTK). Edges with four faces are
border edges and points with two border edges are duplicated: border
edges without such a point are first split at their centre, then each
iteration walks one line of border edges around its points, moves the
duplicates a tenth of the shortest edge inwards and renumbers the faces
on one side, as OpenFOAM does, until no border edges or points are left.
The log and the written surface (also every 20 iterations) match
OpenFOAM's. `-debug` is refused. Validated in the
`surfaceSplitNonManifolds` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceInflate

```bash
vela surfaceInflate <surface> <distance> <factor> [-case <dir>]
    [-checkSelfIntersection] [-nSmooth <n>] [-featureAngle <deg>] [-debug]
```

Runs OpenFOAM's surfaceInflate on `constant/triSurface/<surface>` (OBJ,
STL or VTK). The points are pushed out by `distance` along OpenFOAM's
weighted point normals (feature edges use their face normals); each time
step of `system/controlDict` checks every point's path, extended by the
safety `factor` (1 to 10), against the moved surface, lowers the scale of
points that hit it, smooths the scale and the surface around the hits
and goes on until nothing intersects or `endTime` is reached. The moved
surface is written to `<time>/triSurface/<surface>` at write times, with
`uniform/time`; `-debug` writes `isScaledPoint.obj`. The log matches
OpenFOAM's (except the timing lines). Write controls other than
`timeStep`, a `scale` field in the start time and surfaces with unused
points are refused. Validated in the `surfaceInflate` section of
`tests/utilities/openfoam_validation.sh`.

## selectCells

```bash
vela selectCells [-case <dir>]
```

Runs OpenFOAM's selectCells on `system/selectCellsDict` (`surface`,
`outsidePoints`, `useSurface`, `selectCut`, `selectInside`,
`selectOutside`, `nearDistance`). Cells are classified against the
surface as OpenFOAM's cellClassification does (cut by the surface,
reachable from the outside points without crossing it, or inside), the
cellSets `inside`, `outside` and `cutCells` are written, and the selected
kinds, less cells too near the surface and the cells OpenFOAM's hanging
cell, multiply connected edge and point rules remove, are written as the
cellSet `selected` (in OpenFOAM's hash order). Locations on a cell face,
surface edges meeting a mesh face at one of its edges (to round-off),
mesh points at `nearDistance` from the surface to round-off and
`constant/motionProperties` are refused. Validated in the `selectCells`
section of `tests/utilities/openfoam_validation.sh`.

## snappyRefineMesh

```bash
vela snappyRefineMesh [-case <dir>]
```

Runs OpenFOAM's snappyRefineMesh on `system/snappyRefineMeshDict`. An
empty patch `oldInternalFaces` is added first. While the shortest mesh
edge is longer than `minEdgeLen`, the cells are classified against the
surface as selectCells does (cellSets `inside`, `outside`, `cutCells` and
`selected` written each round, in OpenFOAM's hash order), the cut cells
and the neighbours the `splitLevel` rule adds are refined as
multiDirRefinement does (hexahedra by hexRef8 when `useHexTopology` is on
with three directions, other cells cut one direction after the other by
the cell looper), and every cell keeps its refinement level. The mesh (if
it changed) and `refinementLevel` are written to the start time, and an
existing `refinementLevel` is read for a second run. Refused:
`nCutLayers` > 0, curvature selection (`curvatureDistance` > 0),
`selectHanging`, `writeMesh`, `geometricCut` for cells that are not
hexahedra, `constant/motionProperties`, coupled patches, zones, and cuts
OpenFOAM only completes in further iterations. Validated in the
`snappyRefineMesh` section of `tests/utilities/openfoam_validation.sh`.

## modifyMesh

```bash
vela modifyMesh [-case <dir>] [-overwrite]
```

Runs OpenFOAM's modifyMesh on `system/modifyMeshDict` (`pointsToMove`,
`edgesToSplit`, `facesToTriangulate`, `edgesToCollapse` and `cellsToSplit`,
each a list of `(location newPosition)` pairs). Every location is looked
up and logged as OpenFOAM does (nearest boundary point, edge or face with
its next nearest, or the cell holding the location), and a lookup that
OpenFOAM rejects stops the change with its message. `cellsToSplit` turns
each cell into pyramids around the new point, one per face, and writes the
mesh to the next time (or over the old one with `-overwrite`);
`edgesToCollapse` collapses the edges as OpenFOAM's edgeCollapser does
(the end point onto the start's old location, so, as in OpenFOAM, the
given new position does not survive); the boundary-cutting entries move
boundary points, add a point to each split edge (splitting the boundary
faces it cuts twice or more, with OpenFOAM's "only one edge cut" warning
otherwise) and fan-triangulate faces around a new point; an empty
dictionary rewrites the mesh unchanged. Collapses OpenFOAM warns about,
cell locations on a cell face,
meshes with zones or coupled patches and `-dict` are refused. Validated in
the `modifyMesh` section of `tests/utilities/openfoam_validation.sh`.

## removeFaces

`vela removeFaces [-case <dir>] [-overwrite] <faceSet>` removes the internal
faces of a faceSet by merging the cells on both sides, like OpenFOAM v1912's
removeFaces. Every face between cells that end up in one merged cell goes
(the faceSet `compatibleRemoves` lists them), faces that become coplanar
neighbours across removed edges are merged into one face, and points left
on two edges are removed. Volume fields of the start time are mapped as
OpenFOAM maps them: a merged cell takes the volume-weighted average of its
cells, a merged patch face the plain average of its faces. Where OpenFOAM
stops (a boundary face in the set, a face left with two points) VelaCFD
stops too. Surface fields, face or point zones, coupled patches and merges
across an edge between two patches are refused.

## attachMesh

`vela attachMesh [-case <dir>] [-overwrite]` runs the polyMesh's
`meshModifiers` like OpenFOAM v1912's attachMesh, at start + deltaT (start
with `-overwrite`). Only attachDetach modifiers on a detached interface (a
splitMesh result) are supported. Slave points are matched to master points
by patch position, the master faces become internal faces again, the slave
faces go, and empty patches are removed. A mesh read from `constant` is
rewritten there; a mesh from a time directory goes to the new time. As in
OpenFOAM, the attach only works when the master and slave patches hold
their faces in the same order: otherwise both tools stop with "Created
illegal face". Binary `meshModifiers` files stop both (v1912 cannot read the
triggerTimes it writes in binary).

## splitMesh

`vela splitMesh [-case <dir>] [-overwrite] <faceSet> <masterPatch> <slavePatch>`
detaches the internal faces of a faceSet into two patches, like OpenFOAM
v1912's splitMesh. Both patches must already exist with no faces. The faces
become the `membraneFaces` face zone and `polyMesh/meshModifiers` records the
attachDetach modifier. Points inside the set are duplicated; points on its
open edges stay shared. The mesh goes to start + deltaT, or over the original
with `-overwrite` (the modifier file then goes to `<startTime>/polyMesh`).
Where the set turns a corner, OpenFOAM re-attaches the zone faces of the
corner cells and keeps their slave copies as duplicate baffle faces; VelaCFD
does the same. A boundary face in the set stops both tools. Meshes with zones
or coupled patches are refused.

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

### OpenFOAM v2412 cases

On a v2412 case the log is v2412's in full ("Creating single patch per
inter-region interface.", the zone matching line, the cellToRegion files
with the case's absolute path, the zones of each region as a list, the
fields read per class, the interface patches added, and for each region
the dummy `system/<region>` files written, the fields mapped per class and
the mesh and addressing written). New `mappedWall` interface patches carry
only the `wall` group, the label lists (cellToRegion, the addressing
files) are laid out as v2412 writes them, and the dummy fvSchemes has
v2412's blank lines. Refused (all dialects): cyclic faces whose two sides
fall in different regions (OpenFOAM makes them interfaces too). Gate
`splitMeshRegions2412` (`tests/utilities/split_mesh_regions2412_validation.sh`):
`-cellZones` with an unzoned remainder and `-cellZonesOnly` on a case with
cyclics and v2412 patch types, every file and log identical to v2412's,
a refusal check and a must-fail control. All 13 tutorial splitMeshRegions
calls the v2412 sweep reaches are identical.

### Validation

The `splitMeshRegions` section of `tests/utilities/openfoam_validation.sh`
runs both tools on a 6x6 cavity with three cell zones and cells in none
(nonuniform fields on 12 patch types, `-cellZones` and `-cellZonesOnly`) and
on every tutorial whose Allrun calls splitMeshRegions (13 runs, each Allrun
replayed with OpenFOAM up to splitMeshRegions). Every file of the case must
hold the same tokens. A must-fail control splits a case with other zones.

## -parallel on the merged mesh

`mpirun -np N vela createBaffles -parallel`, and the same for
`splitBaffles` and `splitMeshRegions`, runs on a decomposed case as
OpenFOAM's Allrun scripts do (OpenFOAM 13's shellAndTubeHeatExchanger
Allmesh: snappyHexMesh, createBaffles, splitBaffles, snappyHexMesh layers
and splitMeshRegions, all `-parallel`). The first process merges the
processor meshes (or takes the undecomposed mesh when the processors are
its decomposition), runs the serial utility and decomposes each mesh it
writes again with every cell on its parent cell's processor: a region of
splitMeshRegions takes its cells' processors from cellRegionAddressing.
The undecomposed case gets the serial mesh too. Decomposed fields of the
mesh are refused (decomposePar -copyZero copies are left as they are). A
notice says the processor meshes can number their faces differently from
OpenFOAM's decomposed run. Gate `mergedCaseParallel13`
(`tests/utilities/merged_case_parallel13_validation.sh`).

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
it (`-mesh <name>` for `constant/meshes/<name>`, without fields): the mesh is always overwritten, fields are only changed with `fields
true` (a missing `<field>` is read from `<field>.orig`), a new cyclic is
written with `transformType none`, its faces are ordered with OpenFOAM 13's
coupled-patch walk (the neighbour's faces follow the owner's, from each
region's largest face), every face zone keeps the faces made from its faces
(flipped on reversed faces), and zone files are written in OpenFOAM 13's
form. The log is OpenFOAM 13's (the fields read, then the zones, the
patches and the conversions in blocks), the owner file has its compact
`nPoints:` note, and the fields are written in OpenFOAM 13's form
(Function1 entries such as a uniformTotalPressure `p0` table as
dictionaries; fanPressureJump with its jump and jumpTable on the owner
half only). The `baffles` case of gate `createZones` (createZones then
createBaffles with a cyclic and a wall plate; mesh and log) and the
`filter` and TJunctionFan tutorials (both dictionaries, with fields) give
the same files as OpenFOAM 13.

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

In the OpenFOAM v2412 dialect the log is v2412's (the fields per class,
zone indices that reuse an existing zone of the baffle's name, the
"already exists" lines after the zones, the baffle patches sorted and the
warning when one of them was empty), and `fan` and `fanPressure` patch
fields are written in v2412's form (`mode`, a polynomial `jumpTable` on its
own line, `fanCurve table` with `fanCurveCoeffs`). Refused in v2412: the
patch types v2412 builds itself with their own written form (such as the
permeable pressure and velocity conditions), and moving faces into an
existing non-empty patch whose fields have other per-face entries (v2412
maps them as lists). The `createBaffles2412` gate
(`tests/utilities/create_baffles2412_validation.sh`) compares files and
logs with stored v2412 output for wall and cyclic/fan pairs and baffles
into existing patches; all 8 createBaffles calls of the v2412 tutorials
that run are identical.

The log is the same in the v1912 dialect (the fields per class, the zone
indices, the baffle patches), with v1912's wording of the empty-patch
warning.

With controlDict `libs (thermalBaffleModels)` (circuitBoardCooling) the
patch fields are built as their own classes and written in their own form,
as both OpenFOAM versions do:

- `compressible::thermalBaffle1D<hConstSolidThermoPhysics>`: the mixed
  entries (`refValue` = the value, `refGradient` 0, `valueFraction` 0,
  v2412 `source` 0), the value, `sampleMode` and `coupleGroup`; on the
  owner side (the lower patch index of the pair) `thickness`, `qs` and the
  solid (`specie`, `equationOfState`, `thermodynamics`, `transport`); then
  `qrPrevious`, `qr` and `qrRelaxation`.
- `compressible::thermalBaffle`: the mixed entries with `valueFraction` 1
  and the coupled-temperature entries (v1912 writes them all; v2412 only
  those that differ from their defaults, plus its file-writer settings at
  the controlDict `writePrecision`). The first patch naming the region
  writes the region model (extrude model, `region`, `active`, `thermoType`,
  `mixture`, `radiation`), prints the model's log and extrudes the region
  mesh into `constant/<region>/polyMesh` (bottom in the master's group,
  top in its `_slave` group). v2412 also names the fluid region and the
  master patch on bottom and gives top the offsets bottom - top face
  centres, and the fluid's slave patch their negatives. Only
  `linearNormal` with `expansionRatio` 1, without `columnCells`, and with
  `-overwrite`.
- Wall functions and the other library types take their library form
  (v2412: `blending stepwise`).

The `createBafflesThermal` gate
(`tests/utilities/create_baffles_thermal_validation.sh`) builds a synthetic
case with both baffles and wall functions: v1912 (live) matches token for
token with the same log, v2412 file for file against stored v2412 output.
circuitBoardCooling's createBaffles step is identical to v2412's, and its
whole Allrun runs with Vela alone.

## createZones

```bash
vela createZones [-case <dir>] [-region <name>] [-dict <file>] [-clear]
```

OpenFOAM 13's createZones: the zone generators of
`system/[<region>/]createZonesDict` (or `-dict`: a bare name is read from
there, a path from the case) make cell, face and point zones, written to
`constant/[<region>/]polyMesh` in OpenFOAM 13's form (no `type` entry, bools as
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
  `union`, `difference`, `intersection` (elements every sub-generator
  selects), `remove` (deletes named zones) and `surface` (`triSurface`
  OBJ/STL from `constant/geometry`, `plate`, `disk` or `cylinder`: faces
  whose cell-centre segment crosses the surface, oriented by its normal;
  OpenFOAM's disk tests the segment's start against the radius).

Not supported yet: `invert`, `set`, `clear`,
`hemisphere`, `truncatedCone`, `insideSurface`, `periodic`, `normal`,
`orient`, `flip`, `moveUpdate`, the oriented face generators on meshes with
coupled patches, `-fvMesh`, `-zonesGenerator`, `-parallel`.

### Validation

`tests/utilities/create_zones_validation.sh` (gate `createZones`) compares
the zone files with the ones OpenFOAM 13 wrote for the same two-block mesh
and a dictionary using every supported generator and option (ASCII and
binary, and a second run over the written zones), and a `-region` case
with `-dict`, intersections, `remove`, disk and cylinder surfaces and a
`$file!keyword` value; zone files (and that case's log) must be identical.
CI has no OpenFOAM 13, so the references are stored. Must-fail controls
move a box and widen the disk. The createZones calls of the OpenFOAM 13 tutorials (filter,
roomHeating, injectionChannel, TJunction, TJunctionFan, porousBlockage,
turbineSiting, venturiTube, parshallFlume, boilingBed, bubblePipe,
simpleRushtonMRF, coolingSphere, circuitBoardCooling, heatExchanger's two
calls) give the
same zone files as OpenFOAM 13 on OpenFOAM 13's blockMesh mesh;
notchedRoller (`#calc` of another dictionary) and trayedPipe
(`#codeStream`) are refused.

## mergeOrSplitBaffles

```bash
vela mergeOrSplitBaffles [-case <dir>] [-region <name>] [-overwrite] [-detectOnly] [-split]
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

With `-split` the baffles are kept and the points their two sides share
are duplicated instead (see splitBaffles below for the rules; here the
points of every patch are candidates). Faces, cells, patches and zones keep
their numbering; the mesh and fields are written as above, the sets and
processor addressing of the mesh written are removed, and the old and new
label of every duplicated point go to the pointSet `duplicatedPoints`.

Not supported yet: duplicate faces on coupled patches, entries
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
must-fail control merges another case. `-split` runs on the same cases
(with and without `-overwrite`, and on the case whose baffles use existing
patches), with its own must-fail control, and the tutorial calls with
`-split` (annularCombustorTurbine, annularThermalMixer, mixerVesselAMI)
are replayed too.

### OpenFOAM v2412 cases

On v2412 cases the faceSet `duplicateFaces` and pointSet `duplicatedPoints`
are written as v2412's HashSet writes them (a long list after a blank line,
a short one ended at its bracket). Gate `meshTidy2412` compares both modes
with stored v2412 output on a synthetic case.

## splitBaffles

```bash
vela splitBaffles [-case <dir>] [-region <name>] [-mesh <name>] [-noOverwrite]
```

OpenFOAM 13's splitBaffles: the points shared by the two sides of baffles
(boundary faces of cells that are not connected around the point) are
duplicated, so the two sides can move apart.

- Candidates are the points of every patch that is not coupled. Around
  each candidate point the cells are grouped into regions through the
  faces that use the point; cyclic face pairs join the regions of their
  cells. A point keeps its label for the first region met and gets a new
  point for each other one, in OpenFOAM's hash orders (of the faces met
  and of the points duplicated); the faces of those regions take the new
  points.
- Faces, cells, patches and zones keep their numbering. The mesh goes back
  where it was read (default), or with `-noOverwrite` to startTime +
  deltaT; points at writePrecision; zone files only for zones that exist.
  snappyHexMesh's `pointLevel`, when present, is extended to the new
  points (each takes its original's level). Fields are not touched.

Not supported: `-fields`, `-parallel`, baffle points on processor or
non-conformal patches.

### Validation

`tests/utilities/create_zones_validation.sh` (gate `createZones`) runs
splitBaffles on its createBaffles case (a cyclic pair and a wall plate)
and compares the mesh files and the log with stored OpenFOAM 13 output,
also with `-noOverwrite`; a must-fail control compares the split mesh with
the unsplit reference. The six OpenFOAM 13 tutorials that call
splitBaffles (mixerVessel2D for incompressibleFluid and multiphaseEuler,
mixerVesselHorizontal2D, mixerVesselHorizontal2DParticles,
annularThermalMixer with its snappyHexMesh pointLevel, and notchedRoller)
give identical meshes and logs.

## createNonConformalCouples

```bash
vela createNonConformalCouples [-case <dir>] [-region <name>] [-mesh <name>] [-noOverwrite] [-fields] [-dict <file>] [<patch1> <patch2>]
```

With `-mesh <name>` the patches are added to `constant/meshes/<name>` and,
as OpenFOAM 13 does for meshes in a sub-directory, nothing is intersected
or stitched (no polyFaces, no intersection log). Regions without a mesh
under `constant/meshes/<name>` are skipped, as OpenFOAM 13 does: their
sides of the couples and their error patches are not added, and with no
region found at all the run only prints "Nothing to be done". The
multiRegion CHT engine2Valve2D `Allmesh serial` (blockMesh with mappedWall
`method` and `moveUpdate` entries, createBaffles and splitBaffles with
`-region`, createNonConformalCouples on every mesh) matches OpenFOAM 13 file
for file.

OpenFOAM 13's createNonConformalCouples: for each couple a pair of
`nonConformalCyclic` patches (and one `nonConformalError` patch per
original patch) is added to the boundary, all without faces, and the
stitched mesh's non-conformal faces are stored in
`constant/fvMesh/polyFaces`, so that OpenFOAM 13 solvers start from it.

- With two patch names, one couple named `nonConformalCyclic_on_<patch>`;
  without, the couples of `system/[<region>/]createNonConformalCouplesDict`
  (`nonConformalCouples` entries with `patches` or `owner`/`neighbour`
  sub-dictionaries, `names`/`name`, `moveUpdate`, a rotational or
  translational `transform`, `region` or `regions` and per-side
  `region`), in order. A transformed couple intersects
  the owner patch with the neighbour patch moved onto it (OpenFOAM 13's
  quaternion rotation), the neighbour side gets the inverse transform.
- A couple between two regions (or with `type nonConformalMappedWall`)
  adds a pair of `nonConformalMappedWall` patches (`neighbourRegion`,
  `owner true|false`). The regions are read in order of first appearance;
  each one intersects the couples it meets first and is stitched in turn,
  its log lines prefixed with its padded name as OpenFOAM 13 does.
- The original patches are intersected as OpenFOAM 13's intersection
  patchToPatch does (triangulated faces projected along the owner side's
  point normals, the face-edge and error parts), with the same log
  (coverage, openness/error/depth/angle). The stitcher then subtracts the
  couplings from the original faces, spreads the edge errors and checks
  the cells: its openness and projected volume fraction lines are printed
  as OpenFOAM 13 prints them; their round-off sized values agree because
  the arithmetic follows OpenFOAM 13's order.
- The whole mesh is written back (compact `nPoints:` note, points with at
  least 10 digits), where it was read (default) or with `-noOverwrite` to
  startTime + deltaT.
- With `-fields` (or `fields yes` in the dictionary) the volume fields of
  the start time are listed as OpenFOAM 13 reads them and written back in
  OpenFOAM 13's form (Function1 entries as dictionaries, values at the
  mesh's precision): the new patches get `nonConformalCyclic` and
  `nonConformalError`, or a side's `patchFields` entry written as
  OpenFOAM 13 constructs it on the stitched faces (fanPressureJump: the
  jump and its jumpTable or fanCurve on the owner side only); a mapped wall
  needs an entry for every field. With several regions each region's
  fields are listed under its name. Without it fields are not touched.
- The log's numbers follow writePrecision, as OpenFOAM 13's Time sets the
  output precision.
- Original patches that touch a rotational cyclic (the impeller tutorial):
  the boundary's point order, point normals and edge parts are combined
  across the cyclic as OpenFOAM 13's syncTools does in serial (the copy
  with the lowest coupled-patch index combines the others' values brought
  into its frame, and hands the result back).

Not supported: a mapped wall without a `patchFields` entry for a field
(with `-fields`), surface and point fields, transformed mapped walls,
`-parallel`, original patches that touch a translational cyclic, an AMI
or processor patch, or a point with several cyclic images, angles
with units, a projected volume fraction over 0.3 (OpenFOAM 13 warns).

### Validation

`tests/utilities/create_non_conformal_couples13_validation.sh` (gate
`createNonConformalCouples13`) builds seven synthetic cases with blockMesh
(a curved 3-D interface with uncovered parts, a 2-D binary case with
`-noOverwrite`, two couples from a dictionary along a split interface, a
30 degree sector with a plain and a rotational couple, `fields yes` with
a fanPressureJump couple and a uniformTotalPressure table, three region
meshes with a cyclic couple, mapped walls, fields and writePrecision 8,
a sector whose rings meet at an unmatched interface touching its
rotational cyclic sides) and compares the
mesh files, polyFaces and the log (cut at the intersection's cpu time)
with stored OpenFOAM 13 output; a must-fail control shifts one side of
the curved interface. The OpenFOAM 13 tutorials mixerVessel2D
(incompressibleFluid and multiphaseEuler), oscillatingInlet, ballValve
(incompressibleFluid and compressibleVoF), rotatingCube,
mixerVesselHorizontal2D, mixerVesselHorizontal2DParticles,
annularThermalMixer, notchedRoller (three regions), TJunctionFan and
misalignedDuct (`fields yes`, the latter with two regions) and impeller
(couple patches touching a rotational cyclic) give identical meshes,
polyFaces and logs.

## surfaceConvert

```bash
vela surfaceConvert [-group] [-scale <factor>] [-precision <int>] <input> <output>
```

Converts a triangulated surface as OpenFOAM's surfaceConvert does
(triSurface reading and writing):

- Input: OBJ (faces before any group go to `zone0`; polygons split into a
  fan of triangles) and
  ASCII or binary STL, gzipped or not. STL vertices are merged as
  OpenFOAM's mergePoints does and numbered by their distance from the
  origin; each binary facet attribute is a region.
- `-scale` multiplies the points when the factor is above 1e-15 and not 1.
- The log gives the triangles, the regions they use, the points they use
  and those points' bounding box.
- Output: OBJ and VTK with faces grouped by region, ASCII STL in face
  order with a solid per run of one region (`-group`: one solid per
  region), binary STL (`.stlb`) with the region as attribute. Unnamed
  regions are written `patch<i>`. Numbers are written with 6 significant
  digits, or `-precision` digits (which also applies to the log).

Not supported yet: `-clean`, other formats (`.ftr`, `.gts`, `.off`,
`.nas`, ...).

### Validation

The `surfaceConvert` section of `tests/utilities/openfoam_validation.sh`
converts a small OBJ (ungrouped faces, a repeated group, an unused point)
and the motorBike, flange and blob tutorial surfaces into every format,
with `-group`, `-scale` and `-precision`, and a binary STL into OBJ, STL
and STLB. The log and the output bytes (date line dropped) must match;
converting a file onto itself must stop both tools, and a must-fail
control converts another surface.

## surfaceMeshInfo

```bash
vela surfaceMeshInfo [-areas] [-xml] [-scale <factor>] <surface>
```

Prints the points used by the faces, the faces and the total area of an OBJ
or STL surface (gzipped too) as OpenFOAM's surfaceMeshInfo does, with each
face's area for `-areas` and in OpenFOAM's XML layout for `-xml`. OBJ
polygons are kept (their area summed over triangles about the mean point)
and faces are stably sorted by group, as OpenFOAM reads them. Validated in
the `surfaceConvert` section of `tests/utilities/openfoam_validation.sh`
(the whole output for seven surfaces, and a must-fail control).

## surfaceFind

```bash
vela surfaceFind [-x X] [-y Y] [-z Z] <surface>
```

Prints the surface vertex nearest to the point (its index among the points
the faces use, in order of first use, and in the file) and the face whose
centre is nearest, with its vertices and zone, as OpenFOAM's surfaceFind
does (OBJ or STL read as MeshedSurface: polygons kept, faces sorted by
zone). Validated in the `surfaceConvert` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceOrient

```bash
vela surfaceOrient [-inside] [-scale <factor>] <input> "(x y z)" <output>
```

Orients the triangles of a surface so that the point is outside (or inside
with `-inside`), as OpenFOAM's surfaceOrient does: each connected part is
first made consistent from its lowest triangle, then the triangle nearest
the point decides the side of its part (face normal, or the mean normal of
the edge it is nearest, or the nearest edge at a vertex), until every part
is decided. Open edges and edges with more than two triangles stop the
walk. Input and output formats as surfaceConvert. `-usePierceTest` is
refused. Validated in the `surfaceOrient` section of
`tests/utilities/openfoam_validation.sh` (an inconsistent cube, open and
closed, the foamyHexMesh tutorial calls and a scrambled flange).

## surfaceAdd

```bash
vela surfaceAdd [-mergeRegions] [-points <file>] [-scale <factor>] <surface1> <surface2> <output>
```

Adds two surfaces as OpenFOAM's surfaceAdd does: the regions of the second
are offset after the first's (or matched by name with `-mergeRegions`, which
also sorts ASCII STL output by region), points closer than 1e-15 are merged
(each merge reported), triangles that become degenerate or repeat another's
vertices are removed and edges with more than two triangles are reported,
with OpenFOAM's messages. `-points` adds the points of a list file to the
first surface instead. Validated in the `surfaceAdd` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceClean

```bash
vela surfaceClean [-noClean] [-scale <factor>] <input> <length> <quality> <output>
```

Cleans a triangulated surface as OpenFOAM's surfaceClean does: after
`triSurface::cleanup` (unless `-noClean`), triangles with an edge shorter
than `length` lose it (its end merges into its start at their midpoint,
neighbours wait for the next pass), then triangles whose opposite vertex
lies within `length` of an edge, or whose quality is below `quality`, are
removed and the triangles round each group of them are split at the
group's outside vertices. Cases where OpenFOAM aborts, warns about
coincident split points or never stops are refused. The log and the
written surface match OpenFOAM's. Validated in the `surfaceClean` section
of `tests/utilities/openfoam_validation.sh`.

## surfacePatch

```bash
vela surfacePatch [-case <dir>] [-dict <file>]
```

Splits surface regions at feature edges as OpenFOAM's surfacePatch does
with the `autoPatch` modifier. `system/surfacePatchDict` lists
`triSurfaceMesh` geometry under `geometry` and, under `surfaces`, a
modifier for all regions of a surface (`type autoPatch; featureAngle a;`)
and/or per region (`regions { <name or "regex"> { ... } }`). Each region
is flood-filled across edges that are not feature edges; with more than
one zone the zones become new regions `<region><i>`, and the surface is
written beside the original as `<stem>_patched.<ext>`. OpenFOAM's quirks
are kept: a zone of a single triangle stays in its old region, and region
names are matched against the names the surface was read with. The `cut`
modifier, other geometry types and VTK surfaces are refused. The log and
the written surfaces match OpenFOAM's. Validated in the `surfacePatch`
section of `tests/utilities/openfoam_validation.sh`.

## surfaceHookUp

```bash
vela surfaceHookUp <hookTolerance> [-case <dir>]
```

Stitches surfaces along close open edges as OpenFOAM's surfaceHookUp
does. `system/surfaceHookUpDict` lists the surfaces (`<file> { type
triSurfaceMesh; }`, read from `constant/triSurface`). Each iteration looks,
for every point on an open edge, for the nearest open edge of any surface
within the tolerance whose nearest point lies inside the edge, and splits
that edge's triangle at the point (at most one split per triangle per
iteration; points already within a millionth of the tolerance of an edge
end are skipped). Iterations stop when nothing is split, or after 100, and
each surface is written as `constant/triSurface/hookedSurface_<file>`.
OpenFOAM's search order (its octree of open edges) and its quirk of
skipping edges whose numbers equal the point's own edge numbers in every
surface are kept, so the log and the surfaces match OpenFOAM's. Renamed or
scaled surfaces, other geometry types and `-dict` are refused. Validated
in the `surfaceHookUp` section of `tests/utilities/openfoam_validation.sh`.

## surfaceToPatch

```bash
vela surfaceToPatch [-case <dir>] [-faceSet <name>] [-tol <fraction>] <surface>
```

Gives every boundary face (or every face of the faceSet) the patch named
after the region of the nearest triangle of the surface, as OpenFOAM's
surfaceToPatch does: the triangles are split into two bins by the
direction of their normals, each searched (in OpenFOAM's octree order) for
the nearest triangle within `tol` (default 1e-3) of the mesh's
bounding-box span, and the two candidates are chosen between as OpenFOAM
does (including its integer-truncated distances). Patches missing from the
mesh are added as type `patch`; faces out of reach are written to the
faceSet `unmatchedFaces`; when anything changed the mesh goes to start +
deltaT with the boundary faces regrouped by patch and face zones
renumbered. Meshes in time directories, coupled patches, `-region` and
single-precision builds are refused. The log and every written file match
OpenFOAM's. Validated in the `surfaceToPatch` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceSplitByTopology

```bash
vela surfaceSplitByTopology <input> <output>
```

Splits a surface as OpenFOAM's surfaceSplitByTopology does. Zones are bounded
by edges shared by more than two triangles; a zone with an open edge is a
baffle part. Up to ten times, the baffle parts are written to
`<output base>_bafflePart_<i>.<ext>` and removed. The rest is written to
`<output>`, and each of its zones to `<output base>_multiplePart_<z>.<ext>`,
with OpenFOAM's log (including its "mulitple" spelling). Validated in the
`surfaceSplitByTopology` section of `tests/utilities/openfoam_validation.sh`.

## surfaceLambdaMuSmooth

```bash
vela surfaceLambdaMuSmooth [-featureFile <features.eMesh>] <input> <lambda> <mu> <iterations> <output>
```

Smooths a surface as OpenFOAM's surfaceLambdaMuSmooth does (Taubin's
lambda/mu smoothing; `mu` 0 gives laplacian smoothing with relaxation
`lambda`). Each iteration moves every used point towards the mean of its
edge neighbours by `lambda`, then away from it by `mu`. With
`-featureFile`, the points of an ASCII edgeMesh that match surface points
within 0.1 (OpenFOAM's matchPoints) stay fixed. Input OBJ or STL, output
OBJ or ASCII STL. Validated in the `surfaceLambdaMuSmooth` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceMeshConvert

```bash
vela surfaceMeshConvert [-scaleIn <factor>] [-scaleOut <factor>] [-tri] <input> <output>
```

Converts a polygon surface as OpenFOAM's surfaceMeshConvert does (its
MeshedSurface reading, unlike surfaceConvert's triSurface): `-scaleIn` then
`-scaleOut` scale the points, `-tri` splits polygons as OpenFOAM's
face::triangles does. OBJ or STL in, OBJ or ASCII STL out. `-clean` and the
coordinate-system options are refused. Validated in the `surfaceMeshConvert`
section of `tests/utilities/openfoam_validation.sh`.

## surfaceFeatureConvert

```bash
vela surfaceFeatureConvert [-scale <factor>] <input> <output>
```

Converts feature-edge files as OpenFOAM's surfaceFeatureConvert does: reads
ASCII `.eMesh` or OBJ edges (`l` chains and two-vertex `f` records; unused
points dropped), writes `.eMesh`, `.obj` or legacy `.vtk`, scaling the points
by `-scale` when it is positive, with OpenFOAM's statistics before and after.
Validated in the `surfaceFeatureConvert` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceSubset

```bash
vela surfaceSubset <surfaceSubsetDict> <input> <output>
```

Writes the faces of a surface picked by a surfaceSubsetDict, as OpenFOAM's
surfaceSubset does: `localPoints` (in order of first use), `edges`
(OpenFOAM's edge numbering), `zone` (face centres inside a box), `plane`
(planeEquation, embeddedPoints or pointAndNormal, with `distance` and
`cosAngle`), `faces` with `addFaceNeighbours`, then `invertSelection`. The
subset keeps every region. The `surface` entry (inside/outside another
surface) is refused. Validated in the `surfaceSubset` section of
`tests/utilities/openfoam_validation.sh`.

## surfacePointMerge and surfaceSplitByPatch

```bash
vela surfacePointMerge [-scale <factor>] <input> <distance> <output>
vela surfaceSplitByPatch <input>
```

surfacePointMerge merges the points of a surface closer than `<distance>`
as OpenFOAM's does (Foam::mergePoints on the points the faces use, about
the origin; merged points renumbered by distance from it; faces that lose
a vertex dropped), repeating until no more points merge and printing the
statistics after each pass. surfaceSplitByPatch writes each region to
`<input>_<region>.<ext>` (the region's faces, points in order of first
use, every region name kept). Both read and write as surfaceConvert does;
OBJ polygons are split into a fan of triangles as triSurface does. Both
are validated in the `surfaceConvert` section of
`tests/utilities/openfoam_validation.sh` (log and every file written).

## autoPatch

```bash
vela autoPatch [-case <dir>] [-overwrite] <featureAngle>
```

Divides the boundary into patches at feature edges, as OpenFOAM's autoPatch
does: an edge is a feature where the face normals differ by more than
`featureAngle` degrees (or where it has other than two boundary faces), and
each region of boundary faces reachable without crossing one becomes a patch
`auto<i>` of type patch. The old patches stay, empty, before the new ones.
The mesh is written to the next time (start time + deltaT), or over the old
mesh with `-overwrite`. Meshes with coupled patches are refused. Validated
in the `autoPatch` section of `tests/utilities/openfoam_validation.sh`.

## objToVTK

```bash
vela objToVTK <obj-file> <vtk-file>
```

Converts an OBJ line file into a legacy VTK POLYDATA file as OpenFOAM's
objToVTK does: `v`, `vn`, `l` and `f` records (the first other command is
reported once in OpenFOAM's warning), every point also a vertex cell,
coordinates and normals written in single precision, and a `pointID` point
field. A file whose last line is a comment without a newline is refused
(OpenFOAM's objToVTK never finishes on it). Validated in the `objToVTK`
section of `tests/utilities/openfoam_validation.sh`.

## refinementLevel

```bash
vela refinementLevel [-case <dir>]
```

Estimates the refinement level of each cell of a refined cartesian mesh from
its volume, as OpenFOAM's refinementLevel does: cells are binned by volume
(each bin spans a factor 1.1), each bin is written as cellSet `vol<i>`, the
level is written to `<startTime>/refinementLevel` as a field, and cells that
need refining to keep the 2:1 rule go to cellSet `refCells`. `-readLevel` is
refused. Validated in the `refinementLevel` section of
`tests/utilities/openfoam_validation.sh`.

## postProcess

```bash
vela postProcess [-case <dir>] -func '<name>(<args>)' | -funcs '(<name> ...)'
                 [-time <ranges>] [-latestTime] [-noZero]
```

Runs function objects on the fields of existing time directories without a
solver, as OpenFOAM's postProcess does. Each name is looked up as
`system/<name>` first (the dictionary `<name>` in it, else the whole file),
else as a built-in configuration (`mag(U)`, `components(U)`, `vorticity`,
`enstrophy`, `streamFunction`, `CourantNo`, `cellMax`, ...). Positional
arguments set `field`/`fields`, named ones (`name=value`) set entries. Only
the fields the functions name (their arguments, else their `field` or
`fields` entry) are read at each time, and the log lists them as OpenFOAM
does. All times are processed by default; a single `-time` value also
selects the nearest time, as OpenFOAM's time selector does.

Refused: running the controlDict functions without `-func`/`-funcs`, a named
field missing at a selected time (OpenFOAM warns and its function fails
there), fields other than volScalarField, volVectorField and
surfaceScalarField, functions that need a solver's models (turbulence,
transport, linear solvers; run those with the solver's `-postProcess`
option), `ddt`/`ddt2`, and any function that would skip or approximate part
of its work (for example sets with `interpolationScheme cellPointFace`).
On the Debian/Ubuntu v1912 build, `Lambda2` hits that build's tensor product
aliasing defect, so its output differs from VelaCFD's (which is exact).
Validated in the `postProcess` section of
`tests/utilities/openfoam_validation.sh`.

v2412's `cellDecomposer` (`system/<name>` with `type cellDecomposer`) runs
on a case without time directories, where v2412 warns and falls back to
`constant`: every cell is split into tetrahedra around its cell centre and
face centres (`decomposeType faceCentre`), and the result goes to
`constant/<mapRegion>/polyMesh` with dummy `system/<mapRegion>/fvSchemes`
and `fvSolution` files, as in `mesh/polyDualMesh/missingCorner`. Refused:
`fields` to map, `selectionMode` other than `all`, other decomposition
types, meshes with zones or coupled patches, and time directories. Validated
by the `cellDecomposer2412` gate.

## foamPostProcess

```bash
vela foamPostProcess [-case <dir>] -func '<name>(<args>)' | -funcs '(<name> ...)'
                     [-time <ranges>] [-latestTime] [-noZero]
```

OpenFOAM 13's foamPostProcess: postProcess (above) on an OpenFOAM 13 case,
with its log forms ("Time = <t>s", plural class names, the "Reading
fields:" lists in the order of OpenFOAM 13's object hash table), numbers
read as OpenFOAM 13 reads them, and OpenFOAM 13's face centres.
volSymmTensorFields are read too. Boundary conditions that only a solver
module defines (for example `tractionDisplacement`) keep the value in the
file, as foamPostProcess without `-solver` does. A field-expression
function (`mag`, `components`, ...) whose field is missing at a time warns
and fails there, as OpenFOAM 13 does.

Functions are looked up as `system/<name>`, else as OpenFOAM 13's own
configurations `graphUniform`, `graphCell`, `graphFace`, `graphCellFace`
(arguments `start`, `end`, `axis`, `nPoints`, `fields`) and
`patchFlowRate` (`patch`); `name=` names the function, otherwise it is
named after the call (`type(args)`), as OpenFOAM 13 does. Function files go
under the first selected time. `surfaceFieldValue` with `patch <name>`
writes OpenFOAM 13's log and file header (operations sum, sumMag, average,
areaAverage, areaIntegrate, min and max; weight fields are refused).
`probes` writes OpenFOAM 13's left-aligned file form and no construction
log (a probe outside the mesh and `patchProbes` are refused). The
OpenFOAM 13 `zeroInletOutlet` condition (inletOutlet towards zero) is read.

The `sets` function object is OpenFOAM 13's: `lineUniform`, `lineFace`,
`lineCell` and `lineCellFace` sets (the older names `uniform`, `face`,
`midPoint` and `midPointAndFace` are errors in OpenFOAM 13), tracked through
the cells' tetrahedra as OpenFOAM 13's sampledSetParticle does (segments
where a line leaves and re-enters the mesh); `axis` x, y, z, xyz, distance
or default (distance and x y z); `interpolationScheme` cell, cellPoint
(OpenFOAM 13's point weights and point constraints on symmetryPlane
patches) or cellPointFace; `setFormat raw` (one `<set>.xy` file per set and time, columns
in the order of `fields`). A missing field is warned about and left out.

Refused: other set types and formats, tensor fields, uniform
dimensioned fields,
symmTensor fields with cellPoint next to constrained patches, vector
fields with cellPoint next to symmetry, wedge, cyclic or processor
patches, and decomposed cases.

Validated by `tests/utilities/foam_post_process_validation.sh` (gate
`foamPostProcess`): warped 3-D and 2-D synthetic meshes, scalar, vector and
symmTensor fields at two times, every set type, axis and interpolation,
lines starting on and outside the boundary, a missing field and probes, against
stored OpenFOAM 13 output (files and logs identical); a must-fail control
changes a line's point count. OpenFOAM 13 tutorials give identical files
and logs: plateHole (`-func graphUniform`, every time), shockTube
(`-func sample`), buoyantCavity (`-func sample`, cellPointFace),
wallBoilingIATE (`graphCell(...)`),
diffuserIntake (`graphFace(...)`) and roomResidenceTime
(`patchFlowRate(...)`, `probes1`, `probes2`).

## surfaceCheck

```bash
vela surfaceCheck [-blockMesh] [-splitNonManifold] [-outputThreshold <n>] [-verbose] <surface>
```

Checks a triangulated surface as OpenFOAM's surfaceCheck does, with the same
report: statistics, region sizes, illegal (degenerate or duplicate)
triangles, the triangle-quality histogram, shortest and longest edges,
nearby points, open and multiply connected edges, connected parts and areas
of consistent normal orientation. It writes the same files: `illegalFaces`
and `badFaces` (face labels for surfaceSubset), `<base>.vtp` with the part
or orientation zone of each triangle, and `<base>_<i>.obj` /
`<base>_normal_<i>.obj` per part (at most `-outputThreshold`, default 10;
0 writes no files). `-blockMesh` prints a blockMeshDict block around the
surface. Refused: `-checkSelfIntersection` and `-writeSets`. Validated in
the `surfaceCheck` section of `tests/utilities/openfoam_validation.sh`.

## surfaceInertia

```bash
vela surfaceInertia [-shellProperties] [-density <scalar>] [-referencePoint <vector>] <surface>
```

Mass, centre of mass, surface area, inertia tensor and principal moments and
axes of a closed surface (a solid body), or of a thin shell with
`-shellProperties`, as OpenFOAM's surfaceInertia computes them, with the
same printed digits and the same `axes.obj` (centre of mass and scaled
principal axes). The surface is read as OpenFOAM's triSurface reads it (STL,
OBJ, gzipped). When the axes are unique the orientation tensor and the
`sixDoFRigidBodyDisplacement` entries are printed too; `-referencePoint`
adds the inertia tensor about that point. Refused: an inertia tensor whose
characteristic cubic gives complex roots (for example a cube, where
OpenFOAM warns, takes those eigenvalues as 0 and often stops on a
floating-point exception). Validated in the `surfaceInertia` section of
`tests/utilities/openfoam_validation.sh`.

## foamRestoreFields

```bash
vela foamRestoreFields [-case <dir>] -method mean|orig [-dry-run] [-verbose]
                       [-processor] [-time <ranges>] [-latestTime] [-noZero]
                       [-withZero] [-constant] [fieldName ...]
```

Renames field files back to their plain names, as OpenFOAM's
foamRestoreFields does: `-method mean` renames `<f>Mean` to `<f>` (an
existing `<f>` is kept as `<f>.orig`), `-method orig` renames `<f>.orig` to
`<f>`. Without field names every file with the ending is restored. `0/` is
only included with `-withZero` and `constant/` only with `-constant`.
`-processor` lists the files of `processor0` and renames them in every
`processor<N>` directory. The files are visited in OpenFOAM's hash-table
order, so the log lines match OpenFOAM's. Collated `processors<N>`
directories are refused. Without a valid `-method` the tool stops as
OpenFOAM does, but exits 1 (the Ubuntu v1912 binary exits 0). Validated in
the `foamRestoreFields` section of `tests/utilities/openfoam_validation.sh`.

## foamFormatConvert

```bash
vela foamFormatConvert [-case <dir>] [-region <name>] [-noConstant]
                       [-time <ranges>] [-latestTime] [-noZero]
```

Rewrites the mesh (`points`, `faces`, `owner`, `neighbour`, `boundary`,
zones) and every vol, surface and point field of the selected times in the
`writeFormat`, `writePrecision` and `writeCompression` of
`system/controlDict`, as OpenFOAM's foamFormatConvert does. The written files
match OpenFOAM's byte for byte (binary lists, `faceCompactList` faces, short
inline lists, uniform `N{v}` lists, `.gz` output), apart from the banner.
`boundary` is always ASCII and zone files are only rewritten in ASCII, as in
v1912. Binary with compression prints OpenFOAM's warning and writes
uncompressed. `constant/` is included unless `-noConstant` is given. Field
files with `#` directives, a `cells` file, `internalDelaunayVertices`,
lagrangian clouds and `-enableFunctionEntries` are refused, and nothing is
written when a refusal is hit. Validated in the `foamFormatConvert` section
of `tests/utilities/openfoam_validation.sh`.

## createROMfields

```
vela createROMfields [-case <dir>] [-region <name>] [-dict <file>] [-time <ranges>] [-latestTime] [-parallel]
```

OpenFOAM v2412's createROMfields (`ROMmodel DMD`): reads
`system/ROMfieldsDict` (`field`, `object`, `deltaT`, `time`, `startTime`,
`modes`, `amplitudes`, `eigenvalues`, `dimensions`) and the mode fields
`modeRe_<i>_<field>_<object>`/`modeIm_...` of the `DMD` function object at
`time`, and writes `<field>:reconstructed` at every selected time t:
the sum over the modes of (Re a_r - Im a_i) Re(lambda^k) - (Re a_i + Im a_r)
Im(lambda^k) with k = (t - startTime)/deltaT, with zeroGradient patches
(constraint patches keep their type; processor patches take the
neighbouring processor's cells). When a mode field is missing nothing is
written, as v2412. With `-parallel` each processor rebuilds its own fields.
The mode indices must be 0 to n-1.

## temporalInterpolate

```bash
vela temporalInterpolate [-case <dir>] [-region <name>] [-fields <list>]
                         [-divisions <n>] [-interpolationType linear|spline]
                         [-time <ranges>] [-latestTime] [-noZero]
```

Writes vol and surface fields at `-divisions` (default 1) evenly spaced
times between each pair of selected time directories, as OpenFOAM's
temporalInterpolate does: linear weights from the two neighbouring times, or
spline weights from up to four (with OpenFOAM's warning when the intervals
differ). The times are named in the controlDict time format, the fields of
the earlier time are taken (filtered by `-fields`, quoted items are regular
expressions), and every patch is written as `calculated` (constraint patches
keep their type). Patch values are the ones OpenFOAM holds after reading:
the file's value, the owner cell values for zeroGradient, zero for noSlip,
the inlet value for inletOutlet without a value, and so on. The files match
OpenFOAM's after the banner. Patch types outside OpenFOAM's finiteVolume
library (wall functions, which stop OpenFOAM's temporalInterpolate),
coupled patches, a field missing at a time the weights need, moving meshes
and spherical tensor fields are refused before anything is written.
Validated in the `temporalInterpolate` section of
`tests/utilities/openfoam_validation.sh`.

## deformedGeom

```bash
vela deformedGeom [-case <dir>] <factor>
```

Moves the mesh points by `factor` times the velocity interpolated to the
points, for every time directory holding `U` (time 0 included), and writes
`<time>/polyMesh/points`, as OpenFOAM's deformedGeom does. The mesh is read
at the controlDict start time, every time starts from those points, and the
interpolation weights stay those of the start mesh, as in OpenFOAM. `U`'s
patch values are the ones OpenFOAM holds after reading it (finiteVolume patch
types only). The points are written at `writePrecision` and match OpenFOAM's
files after the banner. Symmetry, symmetryPlane and wedge patches (OpenFOAM
constrains their point values), coupled patches, topology in time
directories and `-region` (which OpenFOAM's deformedGeom does not have) are
refused. Validated in the `deformedGeom` section of
`tests/utilities/openfoam_validation.sh`.

## orientFaceZone

```bash
vela orientFaceZone [-case <dir>] [-region <name>] <faceZone> '(x y z)'
```

Sets the flipMap of a faceZone so that its faces are consistently oriented
with the point on their outside, as OpenFOAM's orientFaceZone does: starting
from the first face not yet reached, whose orientation is set by the side of
the point, the orientation spreads across edges shared by two faces of the
zone (edges with more faces are never crossed) in OpenFOAM's order. When
some flips change, `faceZones` is rewritten in the controlDict write format;
the log and the file match OpenFOAM's. Zones with faces on coupled patches
and meshes in time directories are refused. Validated in the
`orientFaceZone` section of `tests/utilities/openfoam_validation.sh`.

## foamToEnsight

```bash
vela foamToEnsight [-case <dir>] [-region <name>] [-ascii] [-fields '(names)']
                   [-patches '(names)'] [-no-internal] [-no-boundary]
                   [-name <dir>] [-width <n>] [-time <ranges>] [-latestTime] [-noZero]
```

Writes a case in EnSight Gold format, as OpenFOAM's foamToEnsight does: the
geometry (internal mesh and one part per selected patch, polyhedra
included) to `<name>/geometry`, the cell and patch values of every volume
field present in all selected times to `<name>/data/<index>/`, and the
`.case` file, in C binary (default) or ascii. Field and patch names in
quotes are regular expressions. Patch values are read as OpenFOAM reads
them, including patch types from other libraries (wall functions, coupled
temperature) by their stored values. The log and every output byte match
OpenFOAM's. Point values (`-nodeValues`), faceZones, cellZones, moving
meshes, clouds, sphericalTensor fields, coupled patches and transformed
values of non-scalar fields on constraint patches are refused. Validated in
the `foamToEnsight` section of `tests/utilities/openfoam_validation.sh`.

On an OpenFOAM v2412 case (`-allRegions`, `-regions '(names)'` and
`-index <n>` also accepted) the output follows v2412: each named region gets
its own case in `<name>/<region>/<region>.case` (a region called `data` in
`<name>/data-region/`), the geometry goes to `data/constant/geometry`, the
unzoned cells and each non-empty cellZone are separate parts, data
directories are numbered by each time's `uniform/time` index (a time without
that file is skipped, as v2412 does) and the `.case` file lists those
numbers when they are not consecutive. The log lists every region per
time. Point fields are refused. Validated by the `foamToEnsight2412` gate
against stored v2412 output.

## foamToEnsightParts

```bash
vela foamToEnsightParts [-case <dir>] [-region <name>] [-ascii] [-fields '(names)']
                        [-no-mesh] [-no-lagrangian] [-index <start>] [-name <dir>]
                        [-width <n>] [-time <ranges>] [-latestTime] [-noZero]
```

Writes an EnSight Gold case to `<case>/Ensight` as OpenFOAM's
foamToEnsightParts does: one part per non-empty cellZone, then the
remaining cells (`__internal__`), or `internalMesh` without zones, then one
part per non-empty patch (empty patches included, without values), with
point numbers local to each part, and a `partsInfo` summary. Data
directories are numbered by the `index` of `<time>/uniform/time` (times
without it are skipped, as in OpenFOAM) or from `-index`; an existing output
directory is reused, not removed. The log and every output byte match
OpenFOAM's; the refusals are those of foamToEnsight. Validated in the
`foamToEnsight` section of `tests/utilities/openfoam_validation.sh`.

## insideCells

```bash
vela insideCells [-case <dir>] <surfaceFile> <cellSet>
```

Writes `constant/polyMesh/sets/<cellSet>` with the cells whose centres lie
inside a closed triangulated surface (STL, OBJ, optionally gzipped; the
path is relative to the working directory), as OpenFOAM's insideCells does:
centres outside the surface octree's slightly enlarged bounding box are
outside, the others take the side of the nearest triangle. The set is
written in OpenFOAM's hash-table order and the log matches OpenFOAM's.
Surfaces that are not closed and meshes in time directories are refused.
Validated in the `insideCells` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceMeshExtract

```bash
vela surfaceMeshExtract [-case <dir>] [-region <name>] [-patches '(names)']
                        [-excludePatches '(names)'] [-faceZones '(names)']
                        [-time <ranges>] [-latestTime] [-noZero] <output.obj|output.stl>
```

Writes boundary patches (all of them by default) and the selected faceZones
of a mesh as one surface with a zone per patch or faceZone, as OpenFOAM's
surfaceMeshExtract does: zones are numbered in OpenFOAM's hash-table order
of their names, faces are sorted by zone, points come in order of first
use, and coordinates are written at the controlDict writePrecision. With
several selected times the file name gets `_<time>` and only the first
time is written (the mesh is static). Output is OBJ or ASCII STL; other
formats and moving meshes are refused. The log and the file match
OpenFOAM's. Validated in the `surfaceMeshExtract` section of
`tests/utilities/openfoam_validation.sh`.

OpenFOAM v2412's `-featureAngle <deg>` is ported: the extracted faces'
feature points become meshPoint point patches in
`polyMesh/pointMesh/boundary` (`<zone>Edges` for edges sharper than the
angle within one surface zone, `boundaryEdges` for points on edges between
zones, `boundaryPoints` for points on more than two zones), and with
`-extractZonePoints` one patch per extracted faceZone with its point
normals. Each point's direction is that of the last edge in OpenFOAM's
PrimitivePatch edge order. The `DebugSwitches pointBoundaryMesh` report is
printed; without a time directory the mesh is read from `constant` with
v2412's warning. Refused: coupled patches (OpenFOAM synchronises across
them), an existing `pointMesh/boundary`. With binary writeFormat the
point patches' lists are written as a binary stream writes them (each
`pointConstraint` its label, four padding bytes written as zeros where
OpenFOAM leaves them uninitialised, and three scalars). The
`surfaceMeshExtract2412` gate
(`tests/utilities/surface_mesh_extract2412_validation.sh`) compares files
and logs with stored v2412 output (all patches with the debug report, one
patch to STL, no features without time directories, a faceZone with
`-extractZonePoints`); all 7 surfaceMeshExtract calls of the v2412
tutorials but one are identical (ellipsekkLOmega writes VTP with
`-constant`, refused).

## foamToSurface

```bash
vela foamToSurface [-case <dir>] [-scale <factor>] [-tri] [-time <ranges>]
                   [-latestTime] [-noZero] <output.obj|output.stl>
```

Writes every boundary face of the mesh as one surface, as OpenFOAM's
foamToSurface does. Each patch that has faces becomes a zone, points come in
order of first use, and coordinates are written at the controlDict
writePrecision. `-scale` multiplies the points (factors > 0 other than 1),
and `-tri` splits polygons into triangles after scaling. The output path is
relative to the working directory, not the case. Each selected time is
listed with its `uniform/time` index, and the static mesh is written once.
Output is OBJ or ASCII STL. Other formats and moving meshes are refused.
The log and the file match OpenFOAM's. Validated in the `foamToSurface`
section of `tests/utilities/openfoam_validation.sh`.

## cumulativeDisplacement

```bash
vela cumulativeDisplacement [-case <dir>] [-region <name>] [-time <ranges>]
                            [-latestTime] [-noZero]
```

For each selected time, writes the point fields `displacement` (the mesh
points minus `constant/polyMesh/points`) and `normalDisplacement`, as
OpenFOAM's cumulativeDisplacement does after an adjoint shape optimisation.
`normalDisplacement` is the displacement along the unit point normals of
the mesh at the first selected time, on boundary points only. A time uses
the points of the latest time up to it that has `polyMesh/points`. Coupled
patches (cyclic, AMI, processor) and topology changes are refused. The log
and the fields match OpenFOAM's. Validated in the `cumulativeDisplacement`
section of `tests/utilities/openfoam_validation.sh`.

## foamToGMV

```bash
vela foamToGMV [-case <dir>]
```

Writes GMV input files `plotGMV.<nnn>` for every time after the
`startTime` of `constant/conversionProperties`, as OpenFOAM's foamToGMV
does (`nnn` is the time's index in the time list, `constant` being 0): the
points, the cells as OpenFOAM's cell shapes (hexahedra, prisms and
tetrahedra; other cells are counted but left out, as in OpenFOAM), the
volScalarFields and the volVectorField named by `vector`, at the controlDict
writePrecision. The `format` word (ascii or ieeei4r8) only goes into the
header. Moving meshes and clouds are refused. The log and the files match
OpenFOAM's byte for byte. Validated in the `foamToGMV` section of
`tests/utilities/openfoam_validation.sh`.

## foamDataToFluent

```bash
vela foamDataToFluent [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]
```

Writes `fluentInterface/<caseName><time>.dat` for every selected time, as
OpenFOAM's foamDataToFluent does: the cell and patch values of the
volScalarFields and volVectorFields that `system/foamDataToFluentDict`
gives a positive Fluent unit number, at the controlDict writePrecision.
v1912's numbering quirks are kept (scalar empty patches repeat their cell
values; the face numbering of other scalar patches restarts after the
cells). Coupled patches, vector fields on symmetry or wedge patches and
moving meshes are refused. The log and files match OpenFOAM's. Validated in
the `foamDataToFluent` section of `tests/utilities/openfoam_validation.sh`.

## singleCellMesh

```bash
vela singleCellMesh [-case <dir>] [-time <ranges>] [-latestTime] [-noZero] [-constant]
```

Writes the mesh with all internal faces removed (one cell owning every
boundary face) to `constant/singleCell/polyMesh`, with OpenFOAM's maps
(`patchFaceAgglomeration`, `patchFaceMap`, `reverseFaceMap`, `pointMap`,
`reversePointMap`), links `system/singleCell/fvSchemes` and `fvSolution`,
and maps the volume fields of every selected time (0 included unless
`-noZero`) to `<time>/singleCell`: the cell value is the average of the
cells, the patch fields stay as OpenFOAM writes them back. As in v1912 a
field keeps the values of the first time it was read at and is written
again at every later time. Cell zones are kept empty; face and point zones
keep their boundary entries. Coupled patches, sphericalTensor fields,
`-region` and moving meshes are refused. The log and files match
OpenFOAM's. Validated in the `singleCellMesh` section of
`tests/utilities/openfoam_validation.sh`.

## surfaceMeshImport / surfaceMeshExport

```bash
vela surfaceMeshImport [-case <dir>] [-name <name>] [-scaleIn <f>] [-scaleOut <f>] <surface>
vela surfaceMeshExport [-case <dir>] [-name <name>] [-scaleIn <f>] [-scaleOut <f>] <output>
```

`surfaceMeshImport` reads an OBJ or STL surface (`.gz` too), scales it
(`-scaleIn`, then `-scaleOut`) and writes
`<time>/surfaces/<name>/surfMesh/{points,faces,surfZones}` (`<name>`
defaults to `default`) into the latest time directory, or `constant` when
there is none, at the controlDict's writePrecision and format.
`surfaceMeshExport` reads `<name>` back (each file searched from time 0
down to `constant`, like OpenFOAM, whose export reads no controlDict),
prints its statistics and writes an OBJ or ASCII STL file at 6 digits. As
in v1912 the zones are not read back: the export is a single zone. `-clean`
and the coordinate-system options are refused. Logs and files match
OpenFOAM's. Validated in the `surfaceMeshImport` / `surfaceMeshExport`
section of `tests/utilities/openfoam_validation.sh`.

## postChannel

```bash
vela postChannel [-case <dir>] [-time <ranges>] [-latestTime] [-noZero] [-constant]
```

Splits the cells into layers as OpenFOAM's postChannel does (faces blocked
by walking from the `patches` of `constant/postChannelDict` to the
opposite face of each hex cell, across cyclic patches too; layers ordered
by the `component` of their mean cell centre) and, for each selected time
with `UMean`, `UPrime2Mean` and `pPrime2Mean`, writes the layer averages
`Uf`, `u`, `v`, `w`, `uv`, `k` and `pPrime2Mean` to `graphs/<time>` in
the controlDict's `graphFormat` (raw, gnuplot, xmgr or jplot) at
writePrecision, folded about the middle when `symmetric`. Non-hex cells,
coupled patches other than cyclic and moving meshes are refused. The log
and graphs match OpenFOAM's. Validated in the `postChannel` section of
`tests/utilities/openfoam_validation.sh`.

## refineWallLayer

```bash
vela refineWallLayer [-case <dir>] [-overwrite] [-useSet <cellSet>] '(<patches>)' <edgeFraction>
```

Splits every cell touching the selected patches (names or regular
expressions, else patch groups such as `wall`) by cutting each edge that
leaves a patch point at `edgeFraction` of its length from the patch, as
OpenFOAM's refineWallLayer does (cellCuts walking the loop of each cell
through the cuts of its faces, then meshCutter). `-useSet` keeps only the
cells of a cellSet in `constant/polyMesh/sets`. Only the mesh is written:
to the next time, or over `constant/polyMesh` with `-overwrite`, which
then removes `polyMesh/sets` and the `*ProcAddressing` files. Patterns
that match nothing, cuts OpenFOAM's cellCuts would warn about, non-empty
zones, coupled patches and meshes in time directories are refused. The log
and mesh files match OpenFOAM's. Validated in the `refineWallLayer`
section of `tests/utilities/openfoam_validation.sh`.

## particleTracks

```bash
vela particleTracks [-case <dir>] [-time <ranges>] [-latestTime] [-noZero]
```

Writes the tracks of a cloud's parcels to `VTK/particleTracks.vtk`, as
OpenFOAM's particleTracks does with `constant/particleTrackProperties`
(`cloud`, `sampleFrequency`, `maxPositions`, `setFormat vtk`). Each
selected time's parcels are read from `<time>/lagrangian/<cloud>`
(`coordinates`, `origId`, `origProcId`) and placed from their barycentric
coordinates in their tet, as OpenFOAM does; parcels are numbered by origin
processor then `origId`, and every `sampleFrequency`-th one gets a track
of up to `maxPositions` positions. The log and the VTK file (points as
single precision at `writePrecision`) match OpenFOAM's. Other set formats,
binary or pre-v1706 clouds, moving meshes, and parcel numbers past the
track list (where OpenFOAM crashes) are refused. Validated in the
`particleTracks` section of `tests/utilities/openfoam_validation.sh`.

## steadyParticleTracks

```bash
vela steadyParticleTracks [-case <dir>] [-dict <file>] [-time <ranges>] [-latestTime] [-noZero]
```

Writes, for each selected time, the parcels of a cloud joined into tracks
to `VTK/<time>/particleTracks.vtk`, as OpenFOAM's steadyParticleTracks does
with `constant/particleTrackDict` (`cloud`, `fields`). Parcels with the
same origin (`origProcId`, `origId`) form one track, numbered by first
appearance and sorted by `age`; this suits clouds of samples such as the
one the `particleTracks` cloud function writes. The listed label, scalar
and vector fields are written per point (unavailable ones are reported as
OpenFOAM does). The log and files match OpenFOAM's. Tensor fields, clouds
without an `age` field, binary clouds and moving meshes are refused.
Validated in the `steadyParticleTracks` section of
`tests/utilities/openfoam_validation.sh`.

## pdfPlot

```bash
vela pdfPlot [-case <dir>]
```

Samples the distribution model of `constant/pdfDict` (`type` with its
`<type>Distribution` coefficients) `nSamples` times with OpenFOAM's random
generator and default seed, counts the samples in `nIntervals` bins over
the model's range and writes the counts as the graph `pdf/<type>.<ext>` in
the controlDict's `graphFormat` (and, with `writeData true`, every sample
to `pdf/<type>.data`) at writePrecision, as OpenFOAM's pdfPlot does.
RosinRammler, normal, uniform, exponential and general are supported;
massRosinRammler, multiNormal, binned, fixedValue (a zero-width range)
and samples landing past the last bin are refused. The log, graph and
samples match OpenFOAM's. Validated in the `pdfPlot` section of
`tests/utilities/openfoam_validation.sh`.

## collapseEdges

```bash
vela collapseEdges [-case <dir>] [-overwrite] [-dict <file>] [-collapseFaces | -collapseFaceSet <faceSet>]
                   [-latestTime] [-time <ranges>] [-noZero]
```

Collapses the edges shorter than `collapseEdgesCoeffs/minimumEdgeLength`
of `system/collapseDict` to a point and merges away points used by
exactly two edges that are in line to within `maximumMergeAngle`, as
OpenFOAM's collapseEdges does: collapses that would collapse a cell or
pinch a face are undone, the points of each string of collapsed edges
merge into its lowest-numbered point at the location of the string's
highest-priority master (priorities from `<time>/pointPriority`), and the
pass repeats while it collapses fewer edges than the time before. With
`-collapseFaces` (all faces) or `-collapseFaceSet` (the faces of a set),
small faces then collapse to a point and sliver faces to an edge along the
minor axis of their inertia tensor (`collapseFacesCoeffs`:
`initialFaceLengthFactor`, `maxCollapseFaceToPointSideLengthCoeff`,
`allowEarlyCollapseToPoint`, `allowEarlyCollapseCoeff`, `guardFraction`).
With `controlMeshQuality on`, each attempt is checked with the
`controlMeshQualityCoeffs` mesh-quality checks (the snappyHexMesh ones),
and the edge lengths and face factors around bad faces are reduced
(`edgeReductionFactor`, `faceReductionFactor`, smoothed
`maximumSmoothingIterations` times, frozen after `maxPointErrorCount`
errors) for another attempt from the original mesh, up to
`maximumIterations`. OpenFOAM's quirks are kept (the edge factors are
mapped to a new mesh through point labels, and the face loop's edge passes
start from the original mesh's edge factors).

The mesh is read at the selected time (`-latestTime`, `-time`; the start
time otherwise, from the time directory or `constant`) and goes to that
time + deltaT (to its own directory with `-overwrite`) with
`pointPriority`; the faceSet `indirectPatchFaces` (or the
`-collapseFaceSet` set) goes with the mesh, the other sets of its
`polyMesh/sets` are renumbered in place, and zones follow. Several
selected times, coupled patches and collapses OpenFOAM would warn about
(pinched faces, collapsed cells) are refused. The log and every written
file match OpenFOAM's, including the foamyHexMesh tutorials' collapse
steps on Vela's own foamy meshes (blob, flange, simpleShapes,
straightDuctImplicit). Validated in the `collapseEdges` section of
`tests/utilities/openfoam_validation.sh`.

### OpenFOAM v2412 cases

On v2412 cases `vela collapseEdges` leaves the set files as they are (v2412
does not map them; only `indirectPatchFaces` is written), writes
`pointPriority` with a blank line before the size, and orders the moved
points as v2412's retired-point hash set does (128 buckets from the first
insert). Gate `meshTidy2412` compares a degenerate-edge case with stored
v2412 output.

## combinePatchFaces

```bash
vela combinePatchFaces <featureAngle> [-case <dir>] [-overwrite] [-concaveAngle <deg>]
```

Merges the faces of a cell that lie on the same (non-constraint) patch and
whose normals differ by less than `featureAngle` degrees into one face, when
the result is a single loop that is not concave by more than `-concaveAngle`
(default 30), then removes the boundary points used by exactly two in-line
edges, as OpenFOAM's combinePatchFaces does. The mesh is written only when
something changed, to start + deltaT (to the mesh's own directory with
`-overwrite`); cell zones are kept and `polyMesh/sets` there is removed.
`-meshQuality`, merges that fail OpenFOAM's face-pyramid check, face or
point zones, coupled patches and meshes in time directories are refused.
The log and every written file match OpenFOAM's. Validated in the
`combinePatchFaces` section of `tests/utilities/openfoam_validation.sh`.

## PDRMesh

```bash
vela PDRMesh [-case <dir>] [-overwrite]
```

Prepares a PDRFoam case from `system/PDRMeshDict` as OpenFOAM's PDRMesh
does: the cells of the `blockedCells` cellSet are removed (the faces they
expose go to `defaultPatch`, every volume field and set is subset, exposed
faces get value 0), the faces of each `blockedFaces` faceSet become wall
baffles of their patch, and those of each `coupledFaces` set become a wall
baffle pair plus a cyclic pair (`wallPatch`, `cyclicMasterPatch` and its
neighbour). Without `-overwrite` the subset fields and sets are written to
start + deltaT and the final mesh, fields and sets to start + 2 deltaT;
with it everything goes to the start time. `constant/polyMesh` is never
changed. A warning follows when the mesh falls apart into several regions.
Zones, surface and sphericalTensor fields, coupled patches with faces
(other than empty cyclic baffle patches), faces in more than one set,
boundary faces in a coupled set and patch types whose mapping onto exposed
faces VelaCFD has not decoded (for example totalPressure) are refused. The
log, mesh, fields and sets match OpenFOAM's. Validated in the `PDRMesh`
section of `tests/utilities/openfoam_validation.sh`.

## zipUpMesh

```bash
vela zipUpMesh [-case <dir>] [-region <name>]
```

Closes cells whose faces disagree on hanging vertices, as OpenFOAM's
zipUpMesh does: edges used by only one face of a cell are chained, and the
inner points of each chain are inserted into the faces that still have the
chain's end points as an edge, cycle after cycle until nothing changes.
When anything changed, the mesh is written to `<startTime>/polyMesh`. Cells
with an edge used more than twice stop with an error, as in OpenFOAM. A mesh
already in a time directory is refused. Validated in the `zipUpMesh`
section of `tests/utilities/openfoam_validation.sh`.

## flattenMesh

```bash
vela flattenMesh [-case <dir>]
```

Flattens the front and back planes of a 2-D mesh as OpenFOAM's flattenMesh
does. The plane normal is the first empty face's normal and must lie along
a coordinate axis. Points below the mean point in that direction go to the
bounding-box minimum, the others to the maximum; then each mesh edge along
the normal is straightened about its midpoint (held at the mesh centre in
the empty direction). The points (the latest `polyMesh/points` at or before
the start time, else `constant`) are written back with at least 10
significant digits.

Not supported yet: wedge meshes, meshes whose point count is not twice the
number of edges along the normal (OpenFOAM only warns), a mesh topology in
a time directory.

### Validation

The `flattenMesh` section of `tests/utilities/openfoam_validation.sh` runs
both tools on pitzDaily with every point moved slightly (also turned so
that y is the empty direction, in binary, and with the points in the start
time). The points and the log must match; a 3-D mesh must stop both, and a
must-fail control flattens another mesh.

## rotateMesh

```bash
vela rotateMesh [-case <dir>] [-latestTime] [-noZero] <from> <to>
```

Rotates the mesh and its vector and tensor fields as OpenFOAM's rotateMesh
does, by the rotation that turns the `<from>` vector onto `<to>` (both
normalised; a reflection when they are opposite):

- The points (the latest `polyMesh/points` at or before the start time,
  else `constant`) are rotated and written back where they were read, with
  at least 10 significant digits. The log gives that directory as an
  absolute path.
- Then every selected time (all time directories, `0` included; only the
  latest with `-latestTime`; without `0` with `-noZero`; `constant`, with
  OpenFOAM's warning, when there are none) has its volume and then surface
  vector, symmTensor and tensor fields rotated and rewritten one by one, in
  OpenFOAM's hash-table order. Internal and patch values turn; scalar and
  point fields stay. The fields are also written with at least 10 digits.

Not supported yet: `-time`, `-constant`, `-region` (OpenFOAM rotates the
default region's points even then), sphericalTensor fields, a mesh
topology in a time directory.

### Validation

The `rotateMesh` section of `tests/utilities/openfoam_validation.sh` runs
both tools on a cavity solved to two write times with added tensor,
symmTensor, surface and ten vector fields (rotations about axes, general,
opposite vectors, `-latestTime`, `-noZero`, points in the start time, no
time directories) and on pitzDaily after four simpleFoam iterations in
binary. The points, every field and the log must match; a must-fail
control rotates onto a slightly different vector.

## setsToZones

```bash
vela setsToZones [-case <dir>] [-region <name>] [-noFlipMap]
```

Turns every pointSet, faceSet and cellSet in `constant/polyMesh/sets` into
the zone of the same name, as OpenFOAM's setsToZones does:

- Sets are visited in OpenFOAM's hash-table order (the log lists them the
  same way), point sets first, then face sets, then cell sets. An existing
  zone of that name is overwritten in place; otherwise the zone is added
  at the end. Zone labels are sorted.
- A face set takes its flip map from the cell set `<set>SlaveCells`: an
  internal face is flipped when its neighbour, not its owner, is in that
  set (one of the two must be, or the run stops), and a boundary face when
  its owner is not. These cell sets do not become cell zones. `-noFlipMap`
  writes no flips and needs no cell sets.
- Only the zone files of the kinds that had sets are written.

On OpenFOAM v2412 cases the sets of each kind are taken in name order
(v2412 walks its object list sorted); the `Found` line keeps the hash
order. Gate `setsToZones2412` compares log and case files with stored
v2412 output on a synthetic case (with and without `-noFlipMap`, plus a
must-fail control).

Not supported yet: time selection (`-time`, `-latestTime`, ...), a mesh in
a time directory.

### Validation

The `setsToZones` section of `tests/utilities/openfoam_validation.sh` runs
both tools on the two mixerVessel2D tutorials that call it and on an 8x6
cavity with 14 sets of every kind (an existing cell zone overwritten, face
sets with slave cell sets, with and without `-noFlipMap`, in binary).
Every file of the case and the log must match. A face set with neither
side in its slave cell set must stop both tools, and a must-fail control
changes one set.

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

### OpenFOAM 13 cases

On an OpenFOAM Foundation case `vela transformPoints` (`-mesh <name>`
for `constant/meshes/<name>`) takes OpenFOAM 13's
single transformation string, for example
`vela transformPoints "translate=(1 0 0), Rx=90, scale=(2 1 1)"`, with
`translate`, `scale`, `Rx`/`Ry`/`Rz` and `Ra` (angles in degrees) applied in
the order given, and `-pointZone`/`-pointSet` to move only some points. The
log and the written points are OpenFOAM 13's. Other OpenFOAM 13 options are
refused. Gate `transformPoints13` compares log and points with stored
OpenFOAM 13 output, with a must-fail control.

### OpenFOAM v2412 cases

On a case whose files carry the v2412 banner, `vela transformPoints` follows
v2412: `-recentre` (bounding-box centre to the origin), `-translate`, then
about `-centre <point>` or `-auto-centre` (the old `-origin`/`-auto-origin`
are accepted) one rotation (`-rotate`, `-rotate-angle`, `-rotate-x`,
`-rotate-y`, `-rotate-z`, `-rollPitchYaw`, `-yawPitchRoll`), then `-scale`
(a vector of equal components counts as one), then
`-cylToCart '((origin) (axis) (direction))'` (radius, angle in radians,
height to Cartesian). `-time constant` reads constant; points read from an
earlier time directory are written into the current time, as v2412 does.
`-rotateFields` rewrites the volume and surface fields of the time in v2412's
forms. `-allRegions` and `-regions` are refused. Gate `transformPoints2412`
compares log, points and fields with stored v2412 output (9 runs, with a
must-fail control); both v2412 tutorial calls (`-rotate-y -90` on
electrostaticDeposition, `-cylToCart` on axialTurbine_rotating_oneBlade)
are identical.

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

## extrude2DMesh

```bash
vela extrude2DMesh [-case <dir>] [-overwrite] <polyMesh2D|MeshedSurface>
```

Extrudes a two-dimensional mesh into layers of cells, as OpenFOAM's
extrude2DMesh does with `system/extrude2DMeshDict` (`extrudeModel`,
`nLayers`, `expansionRatio`, `patchType` and the model's `<model>Coeffs`).
The input is either a polyMesh whose faces are all edges (`polyMesh2D`,
read from `constant/polyMesh`) or the polygon surface `MeshedSurface.obj`
in the working directory (`MeshedSurface`: polygons become cells, open
edges the patch `default`). Patches `front` and `back` of `patchType` are
added. The `linearDirection`, `sector` and `wedge` models are supported.
The mesh goes to start + deltaT, or to `constant` with `-overwrite`; the
points, face order (including OpenFOAM's hash order for the open edges of
a surface) and log match OpenFOAM's. Meshes with edges OpenFOAM's edge
collapser would merge (shorter than 1e-4 of the smallest bounding-box
span, for example a wedge touching its axis), zones, existing front/back
patches and other extrude models are refused. Validated in the
`extrude2DMesh` section of `tests/utilities/openfoam_validation.sh`.

## foamyQuadMesh

```bash
vela foamyQuadMesh [-case <dir>] [-overwrite]
```

A two-dimensional conformal Voronoi mesher driven by
`system/foamyQuadMeshDict`, with Vela's own algorithm (OpenFOAM's version
depends on CGAL, so its exact cells cannot be reproduced; Vela's mesh is
validated by quality instead). The closed triangulated surfaces in
`geometry` are sliced at the z of `surfaceConformation.locationInMesh`;
the domain is the `meshableSide` (inside by default) of each conform
surface. Corners come from the `extendedFeatureEdgeMesh` features. The
cell size follows `defaultCellSize`, `minCellSize`, `shapeControlFunctions`
of type `searchableSurfaceControl` (`uniform`, `uniformDistance`,
`linearDistance`, `surfaceOffsetLinearDistance`, priorities and
`*Coeff` factors as OpenFOAM reads them). Boundary edges come from mirrored
generator pairs on overlapping protection circles, interior generators are
smoothed by Lloyd iterations, and short edges are collapsed while every
cell stays convex. Patches are named `<geometry>_<region>` (or the
geometry or renamed region alone) like OpenFOAM's; the mesh goes to
`constant` with `-overwrite`, else to endTime + deltaT, together with
`MeshedSurface.obj`. Extrude with `vela extrude2DMesh` afterwards.
Refused: `extrude on`, `objOutput yes`, `additionalFeatures`, faceZones,
per-region shape controls, other geometry, cell size and feature types,
and open or box conform surfaces. On the three v1912 tutorials (square,
jaggedBoundary, OpenCFD) the extruded meshes pass OpenFOAM's
`checkMesh -allGeometry -allTopology` with lower non-orthogonality and
skewness than OpenFOAM's own foamyQuadMesh. Validated in the
`foamyQuadMesh` section of `tests/utilities/openfoam_validation.sh`.

## foamyHexMesh

```bash
vela foamyHexMesh [-case <dir>]
```

A three-dimensional conformal Voronoi mesher driven by
`system/foamyHexMeshDict`, with Vela's own algorithm (OpenFOAM's version
depends on CGAL's internal order and random seeding, so its cells cannot
be reproduced; Vela's mesh is validated by quality instead). The domain is
the `meshableSide` (inside by default, in the sense of the triangle
normals as OpenFOAM's `getVolumeType`) of every closed `triSurfaceMesh`
and `box` in `geometryToConformTo`. Feature edges come from
`extractFeatures` (`includedAngle`) and `extendedFeatureEdgeMesh` files,
also under `additionalFeatures`. The cell size follows `defaultCellSize`
and `searchableSurfaceControl` shape controls as in `foamyQuadMesh`.

The boundary is covered by protecting balls (corners, feature edges, then
a maximal Poisson-disk sampling of the faces kept small near sharp edges);
every three overlapping balls give a generator pair mirrored across the
surface, so the cell faces between the pairs triangulate the surface. The
volume is filled with generators graded by the size field and smoothed by
Lloyd iterations (`maxSmoothingIterations`). The mesh is the Voronoi
diagram of the inner generators (exact Delaunay predicates); cells that
fail checkMesh's quality tests lose their generator and the diagram is
rebuilt, so the written mesh passes `checkMesh -allGeometry
-allTopology`. Patches are named like OpenFOAM's (`patchInfo` type and
groups, `wall` by default); the mesh goes to `<endTime>/polyMesh` with an
empty `indirectPatchFaces` face set for the tutorials' `collapseEdges`
steps (not needed: the mesh already passes checkMesh; `vela collapseEdges`
runs them as OpenFOAM does).

A closed surface with `meshableSide both` and a `faceZone` is a zone
surface inside the domain: it gets protecting balls too, both generators
of each pair across it become cells, and the zones follow OpenFOAM's
rules: a cell belongs to the first zone surface that has its generator on
the `cellZoneInside` side (`inside`, `outside` or `insidePoint`), the
`cellZone` (when named) holds those cells, and the `faceZone` holds the
internal faces between cells of different surfaces, flipped when the
owner is not in the zone.

Refused: open surfaces (so baffle plates such as mixerVessel's),
`meshableSide both` without a `faceZone`, other geometry types and feature
methods, `initialPointsMethod pointFile`, `objOutput yes` and other cell
size or shape control functions. On the v1912 blob, flange and
simpleShapes tutorials the meshes pass OpenFOAM's checkMesh (OpenFOAM's
own foamyHexMesh output fails 1, 6 and 3 checks there) with the surfaces'
enclosed volumes within 0.5%; on porousSimpleFoam's straightDuctImplicit
the mesh passes too, its `porosity` cellZone holds the porous block's
volume and its faceZone the duct's two cross-sections, both within 0.01%. Validated in the `foamyHexMesh` section of
`tests/utilities/openfoam_validation.sh`.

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
  `writePrecision` (points too). Log numbers follow the case's
  `writePrecision` until the source case is opened (after the
  "Extruding patches ... on mesh" line), then the source case's, as
  OpenFOAM's stream precision does.

Refused: `constructFrom mesh` and `surface`, `mergeFaces`, other models
(sector, linearRadial, ...), wedges with points on the axis (OpenFOAM
collapses those edges), and face zones on edges shared by several
source faces.

### OpenFOAM 13 cases

On an OpenFOAM Foundation case `vela extrudeMesh` follows OpenFOAM 13:
`extrudeModel` may be a sub-dictionary holding `type`, the coefficients,
`nLayers` and `expansionRatio`; `wedge` turns about `axisPt`/`axis` and
`plane` (one layer, `thickness`) makes front and back `empty` patches;
`-dict` takes a bare name in `system/`. Edges shorter than `mergeTol` of the
bounding box (a wedge's points on its axis) are collapsed as OpenFOAM 13
does: the faces on the axis go and the collapsed points come last. The
`path` model follows a polyline read with OpenFOAM 13's OBJ edge-mesh rules
(`path` names the file, gzipped or not; only vertices on `l` lines count)
and first moves the source patch onto the plane through the path's start,
as OpenFOAM 13 does. The log, the mesh and the `addedCells` set are
OpenFOAM 13's. The `sector` and radial models, other `path` file formats,
`constructFrom surface` and collapses other than lone boundary edges are
refused. Gate `extrudeMesh13` compares log and mesh with stored OpenFOAM 13
output; the climbingRod, aerofoilNACA0012, flowWithOpenBoundary,
forcedUpstreamWave, waterChannel, wave, wallBoiling, Grossetete and
spiralPipe tutorial runs are identical.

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

In the OpenFOAM v2412 dialect the log is v2412's (the extrudeModel
coefficients, the source case's switches, bounding box, merge distance and
edge-collapse counts, the output path `<case>/constant/region0`),
`sourcePatches` items are v2412 wordRes (quoted ones are regular
expressions) matched against patch names and groups (the patches in index
order; an unmatched item is no error), the addedCells set is written in
v2412's hash order (the set's copy has twice its size in buckets), and `constructFrom
surface` reads legacy ASCII VTK surfaces (`<constant>/...` names expanded)
with the debug log of v2412's VTK reader, which is on by default. Edges
that v2412 would collapse, extrusions whose side faces would go to a
cyclic (v2412 aborts), VTK files of version 5 or later
and other surface formats are refused.

`constructFrom mesh` with `sourceFaceZones` (v2412) grows the layers from
the zone faces inside the mesh, along the zone normals (the face normals,
reversed for flipped faces), as v2412's addPatchCellLayer does: the cells
on that side move to the new layer points, the cell behind each face keeps
the old ones, the added cells take its cellZone, the top faces keep the
face's zone (internal ones reversed, their flip toggled) and the zone faces
themselves become internal faces outside any zone. The addedCells set holds
v2412's choice (the owners of the top faces, which for an internal zone
face is the cell it grew into). Only linearNormal and linearDirection are
taken; meshes with coupled patches, faces in several zones, flipped
boundary faces in the zones and zone edges inside the mesh are refused. The `extrudeMesh2412` gate
(`tests/utilities/extrude_mesh2412_validation.sh`) compares files and logs
with stored v2412 output for linearNormal, linearDirection, wedge,
`constructFrom mesh`, a VTK surface with point, cell and field data, and
a source case in a sub-directory with its own `writePrecision`, and
`sourceFaceZones` (a box of cells' outside faces, a flipped plane in two
layers); the faceZoneExtrusion tutorial (both extrusions) is identical; all 7
extrudeMesh calls of the v2412 tutorials that run are identical, as are
the wingMotion and obliqueAirJet precursor calls (run by hand: their
Allrun works in sub-cases), and so is sphere7's (commented out in its Allrun; `sourcePatches (".*")`, 600
added cells).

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

### OpenFOAM 13 cases

On an OpenFOAM Foundation case `vela extrudeToRegionMesh` follows OpenFOAM
13: faces come from `faceZones` and/or `patches`; `extrudeModel` may be a
sub-dictionary (`type`, coefficients, `nLayers`, `expansionRatio`);
`intrude yes` extrudes into the domain; `patchNames`/`patchTypes`,
`regionPatchNames`/`regionPatchTypes` and `regionOppositePatchNames`/
`regionOppositePatchTypes` name and type the coupling patches, which are
`mappedWall`/`mappedExtrudedWall` by default and generic (written back as
given) for types the plain utility does not know, such as `filmWall`.
Faces on edges shared by two zones stay internal (no inter-zone patches),
point normals take OpenFOAM 13's small face-centre term, the meshes are
written without offsets, addressing files or dummy fv files, and an
adapted mesh keeps its face zones with OpenFOAM 13's flips. The mesh is
written in place unless `-noOverwrite` is given. Refused: `faceSets`,
`oppositeFaceZones`/`oppositePatches`, extrude models other than
linearNormal and linearDirection, `-mesh`. Gate `extrudeToRegionMesh13`
compares log and meshes with stored OpenFOAM 13 output (a film extruded
into the domain, an internal plane zone with `adaptMesh`, a wall patch with
default names and `-noOverwrite`, 1-D columns; must-fail control: the film
5% thicker). The 8 OpenFOAM 13 tutorial calls (cylinder, cylinderDripping,
cylinderVoF, VoFToFilm, splashPanel, rivuletBox's two, circuitBoardCooling)
are identical.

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

### OpenFOAM v2412 cases

On v2412 cases `vela extrudeToRegionMesh` prints the extrudeModel
coefficients (`Selected extrudeModel for ... using coeffs`), writes a
coupling mappedWall whose face offsets all agree with their average to
within 10*SMALL of the patch bounding box as a uniform `offset` (logging
`Adding on <mesh> coupling patch <name> with uniform offset ...` or
`non-uniform offset`), puts constructed mappedWall patches in the wall group
only, and writes points and addressing files with a blank line before the
size. Gate `meshTidy2412`; the fireFoam panel and reactingParcelFoam film
tutorials give identical logs and meshes.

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

OpenFOAM v2412 cases follow v2412's viewFactorsGen: without
`constant/[<region>/]finalAgglom` every face is its own coarse face; a pair
is visible when the segment between their centres, shortened by `intTol`
(default 0.01) at both ends, crosses no wall triangle (no second shot);
`maxDynListLength` defaults to 1e9. A pair whose fine faces are all within
`distTol` (default 8) mean radii of each other gets the double contour
integral, with Gauss quadrature of rising order until it changes by less
than `GaussQuadTol` (default 0.01; `alpha` 0.21 for shared edges), the
others the area integral. F and globalFaceFaces are written in v2412's
layout (a blank line around each long list), mapDist as v2412's
mapDistribute, and no visibleFaceFaces. v2412 decides a ray that passes
within rounding of a triangle's corner by its CGAL tree's node boxes:
VelaCFD judges those by the triangle's own box, notes it, and can differ
for a few face pairs (13 of about 40 000 on the coarse heater case of gate
`v2412ViewFactor`, none on the externalSolarLoad and
multiRegionHeaterRadiation tutorials). Gate `v2412ViewFactor`.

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

### OpenFOAM 13 cases

In an OpenFOAM 13 case the mesh is overwritten unless `-noOverwrite`
(`-overwrite` prints OpenFOAM 13's deprecation note), `-mesh <name>`
mirrors `constant/meshes/<name>` and `-region` a region. The plane's
entries may sit beside `planeType` instead of in its `<type>Dict`, and a
plane equation's point is `-d n/|n|`. The log has no "Mirroring mesh at
origin" line, patches left without faces are dropped and no empty zone
files are written. Refused: zones, the old `basePoint`/`normalVector`
keywords.

### Validation

The `mirrorMesh` section of `tests/utilities/openfoam_validation.sh`
compares the mesh with OpenFOAM v1912 for ellipsekkLOmega (its X then Y
mirrors, as its Allrun.pre, and a new time) and the cavity with a cell
zone mirrored about a plane equation, embedded points, a plane inside the
mesh and in binary format. A must-fail control changes the plane tolerance.

In the OpenFOAM v2412 dialect the log names the dictionary's file (so
`Reading mirrorMeshDict.X` with `-dict system/mirrorMeshDict.X`). The
`mirrorMesh2412` gate (`tests/utilities/mirror_mesh2412_validation.sh`)
compares files and logs with stored v2412 output for a named `-dict` with
`-overwrite` and a binary mesh; all 3 mirrorMesh calls of the v2412
tutorials are identical.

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
Cell zones are kept (a new cell joins its parent's zone). Refused:
`-minSet`, meshes that are already refined, face and point zones, and
fields in the start time of v1912 cases.

### OpenFOAM v2412 cases

On a v2412 case (the controlDict banner) the log starts with `Create time`,
the controlDict switch overrides and `Create mesh for time = T`, and a
`pointBoundaryMesh` debug switch prints the patch list OpenFOAM logs when
hexRef8 builds its point mesh. `cellLevel` and `pointLevel` are written as
v2412 labelIOLists (a blank line before the size), `level0Edge` with v2412's
spacing, and in binary cases the `refinementHistory` and `level0Edge` are
binary as v2412 writes them.

Volume fields in the start time of a v2412 case are read (logged per class,
`Reading volScalarField: a b`), mapped as v2412's direct mappers do (the
children of a refined cell and the split faces of a patch copy their
parent's values; an empty patch writes empty lists) and written with the
mesh. pipeLattice is identical with v2412. Refused: surface, point and
sphericalTensor fields, `coded*` patch types (OpenFOAM compiles them, as in
pipeCyclic) and processor patches.

### Validation

The `refineHexMesh` section of `tests/utilities/openfoam_validation.sh`
compares the mesh files with OpenFOAM v1912 for pipeCyclic (as its Allrun,
with cyclic patches and prism cells), the 2-D cavity (in place and to a new
time) and a skewed, graded 3-D box. A must-fail control drops a cell from
VelaCFD's cellSet.

`tests/utilities/refine_hex_mesh2412_validation.sh` (gate `refineHexMesh2412`)
compares every file and the log with stored v2412 output for a synthetic
graded case with two cellZones: a box of cells in place with the
`pointBoundaryMesh` debug switch, one cell into the next time, the box in
binary, and the one cell and the box (binary) with T and U fields made
nonuniform by `vela setFields` (inletOutlet, noSlip, slip and fixedValue
walls, an empty patch). A must-fail control moves one vertex by 0.01.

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

### OpenFOAM 13 cases

```bash
vela mergeMeshes [-mesh <name>] [-region <name>] [-noOverwrite] -addMeshes '(m1 m2)'
                 [-addRegions ...] [-addMeshRegions '((m r) ...)'] [-addCases ...]
                 [-addCaseMeshes ...] [-addCaseRegions ...] [-addCaseMeshRegions ...]
```

OpenFOAM 13's form merges meshes into the case's mesh (or
`constant/meshes/<name>` with `-mesh`), overwriting it unless
`-noOverwrite`; it is used whenever one of these options is given or the
case is an OpenFOAM 13 case. Meshes are added in OpenFOAM 13's order
(`-addMeshRegions`, `-addMeshes`, `-addRegions`, then the case lists). A
patch is shared with the first one of the same name and type, else added
(`<name>_<case name>` on a name clash). Internal faces come in
polyTopoChange's upper-triangular order (per cell the faces it masters, by
neighbour), boundary faces patch by patch; the owner file carries the
topology-change note. Refused: zones, cyclic and processor patches, time
options.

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

### OpenFOAM v2412 cases

On a v2412 case (the controlDict banner) `vela reconstructParMesh` follows
v2412's default merge (no `-fullMatch`/`-procMatch`), which assumes the
processor patches match face for face:

- a pair of processor patches is matched face by face, vertex 0 against
  vertex 0 with the neighbour's face walked backwards; each shared point
  keeps the lowest of its global numbers (processor offset plus local
  label); the points that keep their own number are the merged mesh's,
  processor by processor in local order;
- all meshes are added at once: cells processor by processor, and per
  processor its internal faces, its processor faces towards higher
  processors, then its other boundary faces; then the internal faces in
  upper-triangular order and the boundary faces patch by patch;
- patches and zones are processor0's (zone members sorted, all three zone
  files written); `boundaryProcAddressing` is -1 for processor patches.

The log is v2412's (warning text, each processor database with the
controlDict switch overrides, `Reconstructing addressing ...`, one block
per processor). `-region` and `-allRegions` (the regionProperties
regions, one `region=` block each) merge each region as v2412 does.
Refused on v2412 cases: `-fullMatch`, `-procMatch`,
`-cellDist`, processorCyclic patches (v2412 crashes on them) and
elements in more than one zone. Bit-identical with v2412 on the
gap_detection, turbineSiting, blob, flange and mixerVessel tutorials.

### Validation

`tests/utilities/reconstruct_par_mesh2412_validation.sh` (gate
`reconstructParMesh2412`) compares the log, the merged mesh and every
processor's addressing with stored v2412 output for two synthetic cases
split by `vela decomposePar` (ASCII on 4 processors with cyclics kept
together; binary with zones, hexRef8 files and cellSets; that case split
into its two cellZones and merged with `-allRegions`). A must-fail
control moves one vertex by 0.01.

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
                  [-noOverwrite] [-noFields]   (OpenFOAM 13 cases)
                  [-no-fields] [-renumber-method CuthillMcKee|random]   (v2412 cases)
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
- The start time's volume, surface and point fields are mapped (oriented
  surface fields, such as OpenFOAM's `phi`, change sign on turned faces;
  others keep their values) and written back as OpenFOAM writes them. The
  mesh and fields go to the start time with `-overwrite`, else to the
  start time plus deltaT.
- `method random` (randomRenumber: `Random(0)`, ten sweeps of swaps) and
  `method manual` (`manualCoeffs { dataFile <file>; }`, a new-to-old
  labelList in the mesh's instance) besides CuthillMcKee. `writeMaps true`
  writes `cellMap`, `faceMap` and `pointMap` to the polyMesh and the
  volScalarFields `cellID` and `origCellID`.
- `-parallel` (mpirun): each processor renumbers its own mesh (processor
  faces are not part of the graph, the log reports the sums and maxima
  over processors); the processor addressing (`cell`/`face`/
  `pointProcAddressing`) follows the new numbering, flipped faces negated.

Refused: other methods and dictionary options (`reverse`,
`sortCoupledFaceCells`, `blockSize`, ...), time options and processor
patches in a serial run.

OpenFOAM 13 cases: the mesh is overwritten by default (`-noOverwrite`
writes it to the first selected time plus deltaT; `-overwrite` prints
OpenFOAM 13's deprecation note), `-noFields` leaves the fields alone, the
times are OpenFOAM 13's (every time directory, `0/` included unless
`-noZero`, `constant/` with `-constant`, `-latestTime`; none: `constant/`
with the select0 warning) and the mesh is read at the first. The log reads
the fields as OpenFOAM 13 does ("Reading geometric fields", one line per
field in OpenFOAM 13's object order, the patch-group clash warning at the
first), the mesh carries the topology change note, points are written at
`writePrecision` and empty zone files are not written. snappyHexMesh's
refinement data is carried when the mesh is overwritten: `cellLevel`
follows its cells and `pointLevel` and `level0Edge` are written back in
OpenFOAM 13's form (the `renumberMesh -noFields` after snappyHexMesh in the
DTCHull and planingHull tutorials). Refused there: `-time`, sets,
`refinementHistory`, refinement data with `-noOverwrite` and processor
addressing in the mesh. Gate `renumberMesh13`
(`tests/utilities/renumber_mesh13_validation.sh`): a two-region case
renumbered with fields (the fluid mesh carrying varied synthetic levels),
with `-noOverwrite` and with `-overwrite -noFields`, every file and log
identical to OpenFOAM 13's, with a must-fail control.

OpenFOAM v2412 cases: v2412's Cuthill-McKee queues each cell's unvisited
neighbours by ascending number of neighbours (stable), so cells are
numbered differently from v1912. The log is v2412's ("Mesh region0 size",
"Before renumbering" and "After renumbering" without the colon, "Using
renumber-method: CuthillMcKee [default]", "Reading fields" with the field
names per class, "Reading hexRef8 data" per file, then the timings, which
are Vela's own measurements). `-no-fields` leaves the fields alone; a
renumberMeshDict needs its `method`. The patch types v2412 constructs
itself (`prghPermeableAlphaTotalPressure`,
`permeableAlphaPressureInletOutletVelocity`, ...) are written in their v2412
form and `cellLevel`, `pointLevel` and `level0Edge` are written back in
v2412's form. `-renumber-method random` (or `method random` in the
dictionary) is v2412's: one Fisher-Yates pass from the last cell with
`Random(0)` (v1912 makes ten sweeps of swaps). Refused: other methods and
internal (`::Internal`) fields. Gate `renumberMesh2412`
(`tests/utilities/renumber_mesh2412_validation.sh`): cases with cyclics, a
cellZone, v2412 patch types and synthetic levels, renumbered with
`-overwrite`, to the next time, with `-region` and with `-no-fields` on a
binary mesh, every file and log identical to v2412's, with a must-fail
control. The tutorial calls the sweep reaches (bridge, building,
propeller, rotatingFanInRoom, interPhaseChangeDyMFoam propeller,
rigidBodyHull) are identical.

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
  `constant` with `-overwrite`, else to the start time plus deltaT. The
  mesh is read from the latest time up to the start time that holds one
  (an earlier refinement's output), the cellSet from the latest
  `polyMesh/sets` directory between the start time and the mesh.
- `coordinateSystem user` (OpenFOAM v2606): the `userCoeffs` coordinate
  system (cartesian or cylindrical) gives each cell its own directions,
  the system's local x (tan1), y (tan2) and z (normal) axes at the cell
  centre; for a cylindrical system tan1 is radial.
- Without a dictionary (or with `-all`) every cell of a 2-D mesh is split
  in its two directions.
- Three directions with `useHexTopology true` (whatever `geometricCut` and
  the direction words say), and no dictionary or `-all` on a 3-D mesh, split
  every hexahedron of the set into 8 as OpenFOAM's hexRef8 does. Like
  OpenFOAM, it takes every cell and point as level 0, so meshes refined
  before (with hanging points) are refined again the same way.

Topological cuts take cells that are not hexahedra (next to cells split
before) through the geometric cut, as OpenFOAM's hexCellLooper does. A
shared edge takes the cut of the last cell in OpenFOAM's visiting order.

Cuts OpenFOAM resolves in further iterations go through the cell cutter
that snappyHexMesh's directional refinement uses (geomCellLooper: a plane
passing within 0.1 of a vertex cuts through the vertex): a loop that does
not fit the loops before it (an edge cut more than 0.1 times the edge
length, as a weight, from an earlier cut) is dropped with OpenFOAM's
warning ("Found loop on cell N that resulted in an unexpected bad cut.")
and the cell is cut again on the refined mesh, iterated as OpenFOAM's
refinementIterator does (including its list compaction, which drops the
cells left before the first cut cell; they stop the refinement, and Vela
refuses the case). The `refinedCells` set follows OpenFOAM's hash tables
through every iteration and pass.

Refused: cells that are not hexahedra in a hexRef8 refinement (OpenFOAM
cuts them with the cell loopers), `patchLocal` and
`fieldBased` coordinate systems, `writeMesh true`, loops dropped as bad
cuts outside the v2412 dialect, cuts through vertices on an OpenFOAM 13
case, cells the iterations leave uncut, coupled and wedge patches
(cyclicAMI is not a coupled patch here, as in OpenFOAM: its faces are
refined like boundary faces).

`-parallel` refines the merged case (the processors' meshes put
together) and decomposes the result again with each new cell on the
processor of the cell it came from (`<time>/polyMesh/cellMap`), with an
"approximated" notice: OpenFOAM refines each processor's mesh, which can
order the new cells differently. Decomposed fields are kept as they are,
as refineMesh does not map fields.

### Validation

The `refineMesh` section of `tests/utilities/openfoam_validation.sh`
refines 2-D and 3-D cavities (some with shuffled cells, some graded) with
random cellSets, zones and every looper and direction combination, a
rotated coordinate system, a new time, 17-digit points, `-all` and no
dictionary; hexRef8 refinements of 3-D cavities (shuffled, graded, with
zones, `tan3` and `geometricCut true`), the same again on the refined mesh,
no dictionary and `-all` on 3-D, and a refused set with non-hexahedra; then replays every tutorial Allrun that calls refineMesh
(42 calls identical, including DTCHull, boatAndPropeller, the throttles
discInReversedVortexFlow and the three hexRef8 calls of throttle3D; the
wedge calls of nozzleFlow2D and one near-vertex call of boatAndPropeller
are refused). Every file of the case must hold the same
tokens. A must-fail control refines another cellSet.

### OpenFOAM 13 cases

```bash
vela refineMesh [-case <dir>] [-dict <file>] [-all] [-noOverwrite]
```

On a Foundation case refineMesh follows OpenFOAM 13: the mesh is
overwritten unless `-noOverwrite` (`-overwrite` prints the deprecation
note), and `system/refineMeshDict` selects the cells with `set`, `zone` (a
zone generator dictionary or a cellZone name) or `zones` (zone generators
refined one after the other, each on the mesh the previous one left). The
coordinates come from the zone's own `coordinates` dictionary, else the
top-level one (`type global` with `e1`, `e2` and `directions` among `e1
e2 e3`, e3 = e1 x e2 normalised, applied in the order e3, e1, e2; or `type
fieldBased` with vectorIOFields of the start time). `useHexTopology` and
`geometricCut` default to false. The log is OpenFOAM 13's (Read mesh
counts, edge statistics with only the directions that have edges, the
cells refined per zone, the global coordinate system, the cell count
before and after); no refinedCells set or cellMap is written, and a cell
zone keeps only the cells that kept their label (OpenFOAM 13 maps zones
through the cell map, where added cells have no master). Cell centres for
geometric cuts use OpenFOAM 13's face centres (triangles weighted by their
projected area); split faces are queued per loop as OpenFOAM 13's loop
map orders them.

Refused besides the above: `hexRef8 yes` (refinement level files),
existing refinement level files, non-empty face and point zones,
`-region` and `-mesh`.

The `refineMesh13` gate (`tests/utilities/refine_mesh13_validation.sh`)
compares the log and mesh files with stored OpenFOAM 13 output for zone
generators in sequence (the second cutting cells next to split ones),
a geometricCut zone with `-noOverwrite`, a cellSet with a tilted e1 and
`-overwrite`, a blockMesh cellZone, hexRef8 and `-all` on 3-D and 2-D
meshes; a must-fail control lengthens the first box. Every OpenFOAM 13
tutorial call matches (throttle, wave, wave3D, floatingObjectWaves,
DTCHull, the first sector step); the later sector steps need cuts through
existing vertices and are refused.

In the OpenFOAM v2412 dialect `cellMap` and the `refinedCells` set are
written as v2412's labelIOLists (a blank line before the size; a short
list ends at its bracket). The `refineMesh2412` gate
(`tests/utilities/refine_mesh2412_validation.sh`) compares files and logs
with stored v2412 output for a cellSet in all directions, one cell split
in one direction, a binary whole-mesh refinement into the next time, and
two sheared blocks cut geometrically (cuts through vertices, loops dropped
as bad cuts and cut again, 47 and 42 warnings); all 3 refineMesh calls of
the v2412 tutorials that run are identical, and so are all nine steps of
mesh/refineMesh/refineFieldDirs (six tiers and three ranges, logs
included).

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

In the OpenFOAM v2412 dialect it is v2412's setAlphaField: the implicit
functions `plane` (`origin`, `normal`), `sphere`, `cylinder` (direction
normalised, optional `scale`), `sin` (optional `phase`),
`ellipsoidImplicitFunction` (v2412's name for the ellipsoid, `semiAxis`),
`paraboloid` (`coeffs`) and `composedFunction` (`mode` add, subtract,
intersect or minDist over the functions of its `composedFunction`
dictionary), with v2412's cutCellIso/cutFaceIso arithmetic so the values
match to the last bit. Uncut cells get 0 or 1, every boundary face gets
its inside area fraction, `invert true` flips the field (fixedValue
patches keep their values, as in v2412), and the log is v2412's.
`writeOBJ` is refused. The `setAlphaField2412` gate
(`tests/utilities/set_alpha_field2412_validation.sh`) compares files and
logs with stored v2412 output for every function and mode on a graded mesh
with cyclics; all 8 setAlphaField calls of the v2412 tutorials are
identical.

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
`geometricTestOnly` (region changes alone make no feature edge),
`subsetFeatures` (`nonManifoldEdges`, `openEdges`, `plane`, `insideBox` or
`outsideBox`: kept or dropped by the edge midpoint, bounds included; the
box is also written to `subsetBox.obj`/`deleteBox.obj` in the working
directory), `trimFeatures` (`minElem`, `minLen`), `baffles`, `writeObj`.
OBJ records other than `v`, `g` and `f` (`vn`, `vt`, `l`, ...) are
skipped, as OpenFOAM skips them.

- STL points are merged as OpenFOAM merges them (single-precision
  coordinates, 1e-13 tolerance); OBJ `g` groups and STL solids are regions.
- Features: open edges, edges of more than two faces and edges between
  regions, then edges whose faces meet at an angle sharper than
  `includedAngle`, split into external and internal; points with three or
  more feature edges, or two at a sharp angle, are feature points (convex,
  concave or mixed).
- The files are written in OpenFOAM's order and layout, in the case's
  `writeFormat` and `writePrecision`.

Refused: other extraction methods, intersections, `closeness`/
`featureProximity`, `curvature` outside v2412 cases, `nonManifoldEdges no` on edges of more
than two faces in Foundation cases (ESI cases keep OpenFOAM's flat-region
test, matched on motorBike), polygon faces, binary STL facet attributes,
`trimFeatures` together with a subset that removes edges, and trimming
decisions on feature lines made only of sharp corners where OpenFOAM's
rule is not known; options other than `-case`.

### Validation

The `surfaceFeatureExtract` section of
`tests/utilities/openfoam_validation.sh` runs synthetic cases
(`make_feature_surfaces.py`: STL solids and OBJ groups, mixed feature
points, a non-manifold fin, open edges, a degenerate face, merged STL
points, plane, open-edge and box subsets, geometricTestOnly, baffles, binary output and binary STL,
trimFeatures on flat grids), then replays every tutorial Allrun that calls
surfaceFeatureExtract. The outputs must agree byte for byte after their
headers (OBJ files after their date line). A must-fail control uses
another included angle.

### OpenFOAM v2412 cases

The v2412 tutorials give identical logs and files: switch overrides from
the controlDict are printed after `Create time`, the bounding box is
written at the controlDict's writePrecision, and the `plane` subset and
`baffles` regions are logged (`Only include feature edges that intersect
the plane ...`, `Adding N baffle regions: ( ... )`), as v1912 also does.

`curvature yes` (v2412 cases) writes `constant/triSurface/<name>.curvature`,
the larger principal curvature magnitude at each surface point as
v2412's triSurfaceTools computes it (weighted vertex normals, a
least-squares second fundamental form per face, projected onto each
point's frame), and with `writeVTK yes` also `<name>.vtp` (points, faces
and the curvature). airfoilWithLayers and block_with_curvature are
identical with v2412, and gate `surfaceFeatureExtract2412` compares the
files and logs of synthetic surfaces (noisy spheres as OBJ and binary STL,
a cube; ascii and binary) with stored v2412 output. Refused: curvature of
a surface with unused points.

## zeroDimensionalMesh

```bash
vela zeroDimensionalMesh [-case <dir>]
```

OpenFOAM 13's zeroDimensionalMesh: the mesh of a zero-dimensional case
(nc7h16): one unit cube cell centred at the origin whose six faces form the
empty patch `boundary`, written to `constant/polyMesh` in the controlDict's
writeFormat. Gate `createZones` compares the files and the log with stored
OpenFOAM 13 output.

## foamSetupCHT

```bash
vela foamSetupCHT [-case <dir>] [-nonConformalCouples]
```

OpenFOAM 13's foamSetupCHT: `constant/materialProperties` gives each region
mesh (which must exist as `constant/<region>/polyMesh`) a solver module and
a material. For each region, in the file's order, the files of
`templates/0/<solver>`, `templates/constant/<solver>`,
`templates/materials/<material>` and `templates/system/<solver>` are copied
into `0/<region>`, `constant/<region>` and `system/<region>` (a missing
template directory gives an empty region directory), then
`system/regionSolvers` is written. `-nonConformalCouples` also writes a
template `system/createNonConformalCouplesDict` that couples each solid
region with the regions before it, stopping at the first pair of two
non-solid regions, as OpenFOAM 13 does. The coolingSphere tutorial matches
OpenFOAM 13; gate `foamSetupCHT13` compares the log, the written files and
the copied tree with stored OpenFOAM 13 output.

## star3ToFoam

```bash
vela star3ToFoam [-case <dir>] [-scale <factor>] <pro-STAR prefix>
```

OpenFOAM 13's star3ToFoam: a pro-STAR v3 mesh (`<prefix>.vrt`, `.cel`,
`.bnd`, each possibly gzipped) to `constant/polyMesh`. Vertices are read in
fixed columns; 8-vertex cells become tetrahedra, pyramids, prisms or hexes
by their repeated vertices; each STAR boundary region becomes a patch named
`<type><region>` (SYMP symmetry, WALL wall, others patch), every boundary
face is replaced by the matching cell face, points closer than 1/100 of a
cell's shortest edge are merged and unused points dropped, and faces in no
region go to the empty `defaultFaces` patch, all as OpenFOAM 13 does. The
nacaAirfoil tutorial matches OpenFOAM 13 (log and mesh); gate
`star3ToFoam13` checks a synthetic mesh with prisms, label gaps, an unused
vertex and a gzipped cell file. Refused: SAMM cells, wedge and tet-wedge
cells, cells whose faces collapse, couples (`.cpl`), CYCL patches and an
existing `boundary` file.

## setAtmBoundaryLayer

```bash
vela setAtmBoundaryLayer [-case <dir>] [-dict <file>] [-region <name>]
```

OpenFOAM 13's setAtmBoundaryLayer: the atmospheric boundary layer of
`system/setAtmBoundaryLayerDict` (`flowDir`, `zDir`, `Uref`, `Zref`, `z0`,
`zGround`, `kappa` 0.41, `Cmu` 0.09, optional `Ulower`, `kLower`,
`epsilonLower`) is set in the cells of U and, when their files exist, k
and epsilon (`<field>.orig` is read when `<field>` is missing), and on
every patch: OpenFOAM 13's test that skips walls never holds, so wall
patches take the profile too. The fields are written in OpenFOAM 13's
form for the patch types the tutorials use (atmBoundaryLayerInlet*,
noSlip, freestreamVelocity, flowRateInletVelocity with a constant
`meanVelocity` or `volumetricFlowRate`, inletOutlet, kqRWallFunction,
epsilonWallFunction, turbulentIntensityKineticEnergyInlet,
turbulentMixingLengthDissipationRateInlet, and the basic and constraint
types); others are refused. The stackPlume tutorial matches OpenFOAM 13;
gate `setAtmBoundaryLayer13`.

Include paths read `${...}` as OpenFOAM's stringOps does: nested `${`
expand first, and an unclosed `${` keeps its expanded text (stackPlume's
`"${${FOAM_CASE}/system/setAtmBoundaryLayerDict"`).

## setWaves

```bash
vela setWaves [-case <dir>]
```

OpenFOAM 13's setWaves: the volume fraction and velocity fields of the
start time from the waves of `constant/waveProperties` (`origin`,
`direction`, `waves`, `UMean`, `scale`, `crossScale`, `heightAboveWave`)
and gravity `constant/g`. `system/setWavesDict` names the fields (`alpha`,
default `alpha`; `U`, default `U`) and whether `alpha` is the liquid
(`liquid`, default true); a field missing at the start time is read from
`<field>.orig`. The height above the wave surface is evaluated at cell
centres, points and boundary face centres; each cell's tets (face
triangles with the cell centre on OpenFOAM 13's tet base points) and each
boundary face's triangles about its centre are cut by that level set,
giving the liquid fraction and the volume (area) average of the liquid and
gas velocities. Non-wall patches and wave patches take those values; fixed
conditions on walls keep theirs. Fields are written in OpenFOAM 13's form
(Function1 entries as sub-dictionaries, `libs` lists, short lists on one
line).

Wave models: `Airy`, `Stokes2`, `Stokes5` (length or period, finite or
deep water; amplitude constant or a table of time) and `solitary`.
Function1 entries: constants and inline tables (clamped). Boundary
conditions: waveAlpha, waveVelocity, inletOutlet, outletPhaseMeanVelocity,
pressureInletOutletVelocity, noSlip, movingWallVelocity, fixedValue,
calculated, zeroGradient and the constraint types. Refused: `irregular`
waves, other Function1 types and conditions, coupled patches, decomposed
cases, time options.

Validated by `tests/utilities/set_waves_validation.sh` (gate `setWaves`):
warped 2-D and 3-D meshes cut by Airy, Stokes2 (length from the period),
Stokes5 and solitary waves, superposed and oblique, with a drift at
t = 0.37, scale and crossScale tables, heightAboveWave, the gas fraction,
ASCII and binary output, against stored OpenFOAM 13 output (fields and log
identical); a must-fail control changes the amplitude. The OpenFOAM 13
tutorials wave, wave3D, floatingObjectWaves and waveSubSurface give
identical fields and logs.

## snappyHexMeshConfig

```bash
vela snappyHexMeshConfig [options]
```

OpenFOAM 13's snappyHexMeshConfig, with the same options: writes
`system/blockMeshDict`, `system/snappyHexMeshDict`, `system/meshQualityDict`
and, with `-explicitFeatures`, `system/surfaceFeaturesDict` (under
`system/<region>` with `-region`) for the OBJ and STL surfaces in
`constant/geometry` (or the `-surface` file). As in OpenFOAM 13, a closed
one-part surface with several regions (or with `-closedDomain`) whose box
contains all others is the external boundary (an external flow when
`-bounds` is more than 1.5 times larger); regions named `inlet*`/`outlet*`
become patches; a closed surface whose box contains another becomes a cell
zone; `-cellZones`, `-rotatingZones` and `-baffles` set the others. The
Cartesian background box is rounded and sized as OpenFOAM 13 does
(`-nCells`, `-minDimCells`, `-refineBackground`, patch options), or
`-cylindricalBackground` writes the projected cylindrical block mesh.
Refinement levels, regions, boxes, distances, layers, insidePoint(s) and
`-rm` follow OpenFOAM 13; files and log have the same text (numbers at
writePrecision). Refused: VTK surfaces, surfaces with near-coincident
points, degenerate or duplicate triangles.

Validated by `tests/utilities/snappy_hex_mesh_config_validation.sh` (gate
`snappyHexMeshConfig`): seven synthetic cases (external and internal flows,
automatic and explicit zones, OBJ, gzipped OBJ, ASCII and binary STL,
Cartesian and cylindrical backgrounds, most options, then `-rm`) against
stored OpenFOAM 13 output, dictionaries and logs identical; a must-fail
control widens a surface. The OpenFOAM 13 tutorials stackPlume and
aeratedStirredTankMRF give identical dictionaries and logs.

## surfaceFeatures

```bash
vela surfaceFeatures [-case <dir>]
```

OpenFOAM 13's surfaceFeatures: the feature edges of the surfaces listed in
`system/surfaceFeaturesDict` (`surfaces (...)` with its settings at the top
level, or in each sub-dictionary; `#includeEtc` files are found through
`FOAM_ETC` or `WM_PROJECT_DIR`). The extraction is surfaceFeatureExtract's
(above), with OpenFOAM 13's differences:

- surfaces are read from `constant/geometry`; OBJ coordinates are read
  straight to double and the faces keep their file order (not grouped by
  group);
- an edge is flat when the dot product of its two normals is above
  cos(0.1) (0.1 radians, about 5.7 degrees; v1912: 0.1 degrees), for
  geometric features as well as region edges;
- `writeObj` writes only `<name>_edgeMesh.obj`;
- the `.eMesh` goes to `constant/geometry`; the log prints the included
  angle in radians and the final set as OpenFOAM 13 does, with numbers at
  writePrecision; the trimFeatures lines only when minElem or minLen is
  above zero.

Not supported yet: `geometricTestOnly`, `closeness`, `curvature`,
`featureProximity`, `writeVTK`, `verboseObj`, subsets that remove edges
(`openEdges no`, `nonManifoldEdges no`, boxes, plane), `baffles`, and
surface formats other than STL and OBJ.

### Validation

`tests/utilities/surface_features_validation.sh` (gate `surfaceFeatures`)
runs the synthetic cases of make_feature_surfaces.py in OpenFOAM 13 form
(`--of13`, plus strips folded around the flat tolerance) and compares every
output file and the log with stored OpenFOAM 13 output; a must-fail control
changes a trim length. All eleven OpenFOAM 13 tutorials whose surfaces ship
with OpenFOAM and whose options are supported give identical files and
logs (motorBikeSteady and pipe are refused, planingHullW3's surface is not
distributed).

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
as OpenFOAM's createZeroDirectory does. The templates are an OpenFOAM
installation's files (`$WM_PROJECT_DIR/etc/caseDicts/createZeroDirectoryTemplates`)
or `-templateDir`; without an installation that has them, VelaCFD uses its
own templates, which hold the same settings (the solvers icoFoam,
simpleFoam, pimpleFoam, pisoFoam, rhoPimpleFoam and chtMultiRegionFoam;
laminar, kEpsilon, kOmega and kOmegaSST; v2412's
turbulentTemperatureRadCoupledMixed thermal coupling in the v2412 dialect,
v1912's turbulentTemperatureCoupledBaffleMixed otherwise) and give the same
files.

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
- On v2412 cases the field and boundary headers carry the `arch` line, as
  v2412 always writes it (the cavity tutorial and snappyMultiRegionHeater's
  parallel call are identical with v2412).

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

In an OpenFOAM v2412 case it writes v2412's forms: `U` instead of `Ubet`,
the kinematic `nut` instead of `mut`, the ground patch `ground` instead of
`seaGround` (both names can be set in `patchNames { ground ..; outer ..; }`),
the panels' `minThresholdValue`, PDRMeshDict's `wallPatch` and
`cyclicMasterPatch`, v2412's zero-thickness rule for blow-off panels (below
0.01) and its log (the outer region report, the block sizes). There an
`outer` region of `system/PDRblockMeshDict` is accepted: the cells that
`vela PDRblockMesh` adds around the block get the default values, as in
v2412.

The legacy obstacle and mesh tables (`-legacy`, `legacyObsSpec`,
`legacyMeshSpec`), an `outer` region in a v1912 case, a missing time
directory (where OpenFOAM silently writes no fields) and a mesh in a time
directory are refused.

### Validation

The `PDRsetFields` section of `tests/utilities/mesh_conversion_validation.sh`
compares every written file, the log and the VTK obstacles byte for byte
for the simplePipeCage tutorial and synthetic obstacle sets
(`tests/utilities/make_pdr_case.py`). The sets cover overlapping, porous and
partly outside boxes, gratings, x/y/z cylinders, diagonal beams, patches,
louvres, groups and every option, plus `-time`, `-dry-run` and no
obstacles: all identical. It also runs a must-fail control and three cases
both tools reject.

`tests/utilities/pdr_set_fields2412_validation.sh` runs the simplePipeCage
tutorial as a v2412 case, with and without an outer sphere region, and a
synthetic case with blow-off panels, each from PDRblockMesh on, and checks
the log and every written file against stored v2412 output: identical.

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
  is written back whole, with VelaCFD's banner instead of OpenFOAM's (for
  a v2412-or-later case the banner keeps a `Version:` line with the
  release, so the tools run on the case afterwards still follow it).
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

### OpenFOAM v2412 cases

Run in a case directory whose files carry the v2412 banner,
`vela surfaceTransformPoints` follows v2412: `-read-scale` first, then
`-recentre`, `-translate`, about `-centre`/`-auto-centre` one rotation
(`-rotate`, `-rotate-angle`, `-rotate-x/-y/-z`, `-rollPitchYaw`,
`-yawPitchRoll`), `-write-scale` (alias `-scale`) and `-cylToCart`, with
v2412's log. STL vertices merge as v2412's mergePoints does (unique points
in order of first occurrence) and OBJ coordinates are read as v2412 reads
them (long double, then rounded); this applies to every utility reading
surfaces through the same reader on v2412 cases. `-read-format` and
`-write-format` take `obj`/`stl` in and `obj` out. Gate
`surfaceTransformPoints2412` compares log and OBJ output with stored v2412
output (8 runs, with a must-fail control); all four v2412 tutorial calls
(geometric, squareBend, distributedTriSurfaceMesh x2) are identical.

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

## snappyHexMesh

```bash
vela snappyHexMesh [-case <dir>] [-dict <file>] [-overwrite] [-noOverwrite] [-decomposeParDict <file>]
```

(`-decomposeParDict` is accepted and, as in a serial OpenFOAM run,
not read; `-fileHandler` only as `uncollated`.)

With `-parallel` (`mpirun -np <n> vela snappyHexMesh -parallel
-overwrite`, as the tutorials' `runParallel` starts it) the first rank
merges the processor meshes as reconstructParMesh does, meshes the result
with the serial mesher and decomposes it again with the case's
decomposeParDict (or `-decomposeParDict`) into
`processor*/constant/polyMesh` (level fields in the processors' start
time); the other ranks return at once, and it also runs without a
launcher. The mesh is the serial one, reported as an approximation:
OpenFOAM's decomposed snappyHexMesh balances the load and meshes each
processor, which gives a slightly different mesh (v2412 gap_detection:
11653 points in parallel, 11650 serially). It is identical to OpenFOAM's
serial route (reconstructParMesh -constant, snappyHexMesh -overwrite,
decomposePar -force): v2412 gap_detection, insidePoints,
motorBike_leakDetection, motorBike and sphere_gapClosure give the same
processor meshes. Without `-overwrite` each mesh written in a time
directory is decomposed into the processors' time directories. With
`-fileHandler collated` (processors<n>/) the processors are read as v2412
reads them and written back in v2412's collated form. As in OpenFOAM's
decomposed run, each processor also writes the serial mesh's zone files and
its part of `surfaceIndex`, and the processor addressing
(`*ProcAddressing`) stays as the decomposition wrote it (v2412's
`redistributePar -reconstruct` depends on that).
`vela reconstructParMesh` reads v2412 collated processor data. A `-decomposeParDict` with method
`ptscotch` (OpenFOAM's parallel Scotch, there for snappyHexMesh's own load
balancing) is replaced by the case's `system/decomposeParDict` for that
split, with a notice. `-profiling` is accepted; its timing report
(`<time>/uniform/profiling`) is not written (an ignored notice).

topoSet, checkMesh and patchSummary accept `-parallel` by running the
serial utility on each rank's processor mesh (the files they write are
OpenFOAM's; the report printed is processor 0's, an approximation of
OpenFOAM's totals). topoSet refuses sources that look across processors
(regionToCell, nearestToCell, surfaceToCell, ...); checkMesh writes no
`-writeFields` fields in parallel (ignored notice). The
`snappyHexMeshParallel` gate
(`tests/utilities/snappy_hex_mesh_parallel_validation.sh`) checks the
processor meshes against the serial route and the per-processor sets
against a serial topoSet, with a must-fail control.

checkMesh `-parallel` takes the cell across each processor face from the
neighbouring processor's mesh (its centre and volume), as OpenFOAM's
coupled checks do: non-orthogonality, skewness, face tets, cell
determinant, face weights and volume ratios treat processor faces as
coupled, and `-allGeometry` runs on decomposed meshes. The patch topology
check leaves processor patches out and sums each edge's faces over the
copies of the edge coupled through processor faces, on to further
processors (OpenFOAM's parallel check, without the point check; doubled
points at the same position are not coupled). The number of regions is
that of the whole mesh (cells joined across processor faces); a
decomposed mesh of more than one region is refused. Rank 0
checks every processor in turn, so that a set found on some processors is
written, empty, on the others. Collated processor data (processors<n>/,
v2412 and later cases) is checked the same way: each processor's view is
written out to a staging case, and the sets come back into processors<n>/
in the form of a decomposed run's collated writes (no location; data.format
and data.class as dictionary entries). v2606 names two sets differently:
cellDeterminant (v2412 underdeterminedCells) and faceVolumeRatio
(lowVolRatioFaces). The non-manifold points of a decomposed surface go into
nonManifoldPoints in OpenFOAM's parallel order (the patch's edges, internal
then one-face edges, each as the mesh edge has its points). The upper
triangular check (all versions) also puts two faces between the same two
cells into upperTriangularFace, with OpenFOAM's "multiple inbetween faces"
line and no error. Gate checkMeshParallel2606: a two-block graded mesh cut
at its interface on four processors, collated and uncollated; a rotated
cube kept as an internal faceZone by snappyHexMesh, on four processors; two
cells sharing two faces; every set identical to v2606's, with a must-fail
control. The other per-processor
tools (topoSet, patchSummary, ...) run on collated data through the same
staging case.

Castellated, snapped and layered meshes (all three stages of
snappyHexMesh). Reads `system/snappyHexMeshDict` and refines the hexahedra of the background mesh as
OpenFOAM v1912 does:

- `refinementSurfaces` (analytic spheres, `searchableSphere`, and
  triangulated surfaces, `triSurfaceMesh` from STL or OBJ files in
  `constant/triSurface`, with per-region `regions { r { level (min max); } }`,
  `level (min max)` and optional `patchInfo { type ...; }`): the faces whose
  cell-to-cell segment crosses a surface, surface refinement, the
  curvature refinement up to `max` where the surface normals seen from a
  cell or two neighbouring cells differ by more than `resolveFeatureAngle`,
  the surface's patch (named after the surface, or `<surface>_<region>` for
  multi-region surfaces, type `wall` by default);
- `features`: edgeMesh files (`constant/triSurface/*.eMesh`, as
  surfaceFeatureExtract writes them) with `level n` (the cells the feature
  edges pass through, found by tracking particles along the edges from
  `locationInMesh`) or `levels ((distance level) ...)` (cells by their
  distance to the nearest feature edge);
- `refinementRegions` shells inside or outside `box`, `sphere` and
  `cylinder` geometry (also as `searchableBox`/`searchableSphere`/
  `searchableCylinder`) and closed triangulated surfaces
  (`closedTriSurfaceMesh`, or a `triSurfaceMesh` whose edges all have two
  triangles; inside/outside by the side of the nearest triangle), with `nCellsBetweenLevels` buffer layers
  (meshRefinement's consistent slow refinement, buffered from the
  surface-intersected faces and points; above 2 the distance-based
  variant hexRef8 uses then);
- OpenFOAM v2412 geometry forms: a `sphere` with per-axis radii
  (`radius (a b c)`, a spheroid: v2412's nearest point, scaled-sphere line
  intersections, inside test and normals), `type collection` (v2412's
  name for searchableSurfaceCollection) and a collection member
  `transform { origin ...; rotation none; }`;
- removal of the mesh beyond the surfaces seen from `locationInMesh` with
  one buffer layer, dangling-cell and refinement-interface passes;
- baffles on the intersected faces, problem cells (cells snapping would
  squash) blocked off with `handleSnapProblems` (default on), removal of
  the unreachable parts, and merging of free-standing planar baffles;
- refinement transition refinement (cells between surface faces of
  different levels);
- with `handleSnapProblems`, merging of the coplanar split faces of a
  cell on a meshed patch and removal of the straight-edge points left by
  it, each undone where the result fails the quality checks, and
  duplication of non-manifold boundary points;
- surface zones: a refinement surface with `faceZone` (and optionally
  `cellZone` with `cellZoneInside inside`/`outside`/`insidePoint`, or the
  older `zoneInside`) is meshed through rather than baffled; its faces get
  a master patch and a `<patch>_slave` patch per region, the intersected
  faces go to the faceZone and the cells inside closed surfaces (then
  those reached without crossing a zone face, or eroded with
  `nCellZoneErodeIter`) to the cellZone, as v1912's zonify does;
- the faceZone patches of existing faceZones, removal of empty patches,
  and the final `meshQualityControls` check (the faces in error go to the
  faceSet `wrongFaces`).

With `snap true` the surface patches are then snapped as v1912 does
without feature snapping: `nSmoothPatch` patch pre-smoothing, the nearest
surface point within `tolerance` times the local edge length, the
displacement smoothed into the mesh (`nSolveIter`) and scaled back where
the faces fail `meshQualityControls` (`nRelaxIter`, `errorReduction`),
repatching to the nearest surface, and the face and edge merging with
undo again. With `nFeatureSnapIter` the morph is repeated that many times
with the displacement smoothed along the patch and relaxed by the
iteration fraction. `implicitFeatureSnap true` adds v1912's implicit
feature attraction: per patch point the surface normals seen from the
nearest surface points of its faces (and of the other boundary faces at
open patch edges) are binned by `resolveFeatureAngle`, and the point is
attracted to the reconstructed plane, edge or corner (with face-squeeze
prevention). Explicit feature attraction (`explicitFeatureSnap`, the
default with `nFeatureSnapIter`) follows v1912's feature-edge scheme: the
reconstructed estimate is moved onto the nearest eMesh feature edge or
feature point (points with more than two edges), baffle edges folding by
more than 110 degrees are matched to features, every used feature point
and the attractions along each feature edge pull their nearest patch
point, and feature strings are filled in. Nearest-point searches on
triangulated surfaces and on the features visit their candidates in the
order of OpenFOAM's octrees, so equally near triangles resolve the same
way; segment intersections (`findLine`, `findLineAny`, `findLineAll`)
walk the octree leaves along the segment as OpenFOAM does, which decides
between coincident triangles (such as motorBike's "-shadow" parts) and
segments that graze a surface edge. `multiRegionFeatureSnap` attracts points whose faces lie on several
patches to the region edges (all edges of an edgeMesh, the `regionEdges`
of an extendedFeatureEdgeMesh). Features are read from
`constant/extendedFeatureEdgeMesh/<file>` when it exists (ASCII), else as
an edgeMesh from `constant/triSurface`. A geometry region renamed with
`regions { <region> { name <name>; } }` gives its patch that name as it
is. `writeFlags (scalarLevels)` also writes the `cellLevel` and
`pointLevel` fields into the time directory. `patchInfo` entries other
than `type` (such as `inGroups`) are passed to the patch. `OptimisationSwitches`
in `system/controlDict` are reported as v1912 does, and binary
`writeFormat` gives binary level files. On `symmetryPlane` patches the
points slide along the plane normal (the average face normal of the mesh
as read), and a geometry file named with its `.gz` (`propellerTip.obj.gz`)
is read unzipped. An unnamed ASCII STL `solid` is the region `solid`,
OBJ faces before any group the region `zone0`. Triangulated shells are
reoriented first (made consistent, then flipped so a point beyond all
shells lies outside), as shellSurfaces does, which also flips a refinement
surface on the same geometry.
FaceZones of zoned surfaces are snapped as v1912 does: the zone faces
become baffle pairs on the master and slave patches for the morph (mesh
quality checked across them, only one side counted in the patch
smoothing), zone points are attracted to their own surface only (each
region's octree in turn), zone faces to their own surface in the feature
analysis, and the pairs of `faceType internal` zones are merged back into
internal faces before repatching. Points only on `faceType boundary`
zones are duplicated per side and their pairs stay on the two patches
(as for an AMI); `faceType baffle` zones stay baffle pairs and are
neither repatched nor merged with other faces. `locationsInMesh` gives
one cellZone per point (`none` for no zone); faces between two cellZones
that no named surface covers go into a faceZone `<a>_to_<b>` with
patches `<a>_to_<b>` and `<b>_to_<a>`. Zone faces with the same zone on
both sides (`allowFreeStandingZoneFaces true`) are oriented per
connected region, consistently, and flipped where most of them oppose
the surface. Refinement surfaces can also be `searchableBox` and `searchableCylinder`
(their own line, nearest and normal rules). Meshes one cell thick between
`empty` patches are snapped with OpenFOAM's 2-D point correction (points
moved back along the plane normal, then aligned across each normal edge).
`mergePatchFaces false` merges only groups of four refined
faces after castellation and nothing after snapping. The snapped mesh is
written as a further time unless `-overwrite`.

Gap refinement follows v1912: `gapLevel (nRays minLevel maxLevel)` and
`gapMode` (`inside`, `outside`, `mixed`) on refinement surfaces, regions
and shells refine cells in narrow gaps (surface-only refinement at gaps,
small-feature refinement from triangle-centre rays, big-gap refinement by
a wave from the surface), and `blockLevel` removes cells between opposite
walls that are too close for that level (gap blocking). The gap_detection
(run serially) and opposite_walls tutorials and gapMode and surface-gap
variants are identical.

Directional refinement follows v1912 too: shells with `levelIncrement
(minLevel maxLevel (nx ny nz))` split their cells of those levels in two,
in x, then y, then z, until each direction has its increment, with
OpenFOAM's cell cutter (hexahedra through the middle of their parallel
edges, other cells by the plane through their centre with vertex
snapping). The mesh is then no longer a hexRef8 mesh; cell levels become
the highest directional level. The aerofoilNACA0012_directionalRefinement
and iglooWithFridgesDirectionalRefinement (layers off) tutorials and x/y/z
and layered variants are identical. `searchableSurfaceCollection`
transforms may use the old `coordinateSystem { coordinateRotation {...} }`
form.

The `displacementMotionSolver` layer shrinker solves its
`cellDisplacement` equation with OpenFOAM's own sequential DIC/diagonal PCG
(not the GPU solvers): with an inverseDistance diffusivity the solve stops
after one iteration against a huge normalisation factor, so only
OpenFOAM's exact iterates give its mesh (iglooWithFridges with layers
matches; residuals below 1e-12 in the log are round-off).

Background meshes may hold cells that are not hexahedra (refineMesh's
split cells, as in the DTCHull tutorials) as long as refinement stays away
from them. `distributedTriSurfaceMesh` geometry is read as
`triSurfaceMesh` (all its queries are the same in a serial run), its
decomposition entries (`numberOfSubdomains`, `method` and coefficients,
`decomposeUsingBbs`, `distributionType`) read but unused, as OpenFOAM
uses them only to distribute the surface in parallel; the
distributedTriSurfaceMesh and DTCHull tutorials are identical (v2606's
distributedTriSurfaceMesh tutorial, on a less refined surface, gives
v2606's serial mesh file for file). Gate `snappyHexMesh2412`, case dist.
Refinement regions of `mode distance` take `levels ((distance level)
...)` in increasing distance and non-increasing level; a cell (or surface
triangle, or intersection point) gets the level of the nearest band it
lies in. `limitRegions` (inside, outside or distance shells) stop
refinement of the cells already at their level, and remove the cells of
level -1 shells (before and after shell refinement), as v1912 does.
A surface region whose name is an existing patch reuses that
patch (type, groups and faces kept), as in annularCombustorTurbine.

Points, faces, cells, zones, `cellLevel`, `pointLevel`, `level0Edge`,
`surfaceIndex` (compressed with `writeCompression on`) and the log are OpenFOAM's; the mesh goes to constant
(`-overwrite`) or the next time.

On v2412 and later cases a zoned surface may name its faceZones per region
(`faceZoneNaming region`): each region gets a faceZone named after its
patch, with the region's master and `_slave` patches as the zone's baffle
patches (gate `snappyHexMesh2412` case fzn).

On v2412 and later cases `useTopologicalSnapDetection false` selects the
geometric problem-cell test: a trial snap (the initial mesh check, the
patch smoothing and the whole nearest-surface displacement, with their
log) and then the internal faces of the cells that fail the `minArea` and
`minDeterminant` checks become baffles on their nearest meshed patch; the
points go back afterwards (gate `snappyHexMesh2412` case geo; the
faceZoneRegions tutorial gives v2606's mesh and log). It is refused on
v1912 and OpenFOAM 13 cases and on meshes with cyclic patches.

Refused (not approximated): open triangulated shells (in inside/outside mode), `mergeAcrossPatches`, binary or compressed extendedFeatureEdgeMesh files, `gapLevelIncrement`, directional smoothing (`smoothDirection`),
`perpendicularAngle`, `minVolCollapseRatio`, `releasePoints`, `avoidDiagonal`,
`baffleFeaturePoints`, `detectBaffles false`,
face splitting (`nFaceSplitInterval`), `nSmoothInternal`, `strictRegionSnap`, snapping
with faceZones that have no master/slave patches (zones already in the mesh), or with constraint patches other than symmetry and
symmetryPlane, layers on coupled patches or with a shrinker other than
the medial-axis one and `displacementMotionSolver` with `displacementLaplacian`
(uniform, inverseDistance or quadratic diffusivity, PCG solver; in v2606
cases inverseDistance takes the cells' distances on every patch, gate
snappyHexMesh2606), fvSchemes `geometry` other than `basic`, meshes
already refined, coupled patches other than rotational `cyclic`/`cyclicSlip` pairs, layers on patches that
touch cyclic patches, explicit feature snapping across cyclics, layers on faceZones of type baffle, refinement that reaches a cell that is not a hexahedron (OpenFOAM aborts there), leak paths in a
`setFormat` other than `vtk` (the default) or `ensight`, and the debug flags.

Rotational cyclic and cyclicSlip patch pairs are castellated as OpenFOAM
does: neighbour data and intersections across the pair, coupled edge
splits in hexRef8, coupled region walks, baffles and faceZones, and the
log's coupled face and point counts. Snapping (implicit feature
snapping or none) works across them too: the pair's points are
synchronised as OpenFOAM's coupled point data (patch smoothing, nearest
surface, feature attraction, displacement smoothing and the mesh
quality checks with the partner cell across the pair), and cyclicSlip
points slip along their patch. Layers work on such meshes when the
layered patches stay away from the cyclic pair: the medial-axis walk,
normal smoothing and mesh shrinking cross the pair as OpenFOAM's do. A `locationsOutsideMesh` point in a
kept region stops the run as OpenFOAM does, after writing the
shortestPathSet leak path (tracks; cells found with the
cell-tetrahedra search) to
`postProcessing/<instance>/leakPath_leakPath.vtk` (or `.case` for
`setFormat ensight`). `maxLocalCells` only switches the order of
refinement and balancing, which is the same in serial. `writeFlags`
(`noRefinement`, `layerSets`, ...) and surfaces given as `.gz` are read.

### OpenFOAM 13 cases

On an OpenFOAM 13 case (its banner or a top-level `solver` in
`controlDict`) castellation follows OpenFOAM 13: the mesh is overwritten
unless `-noOverwrite` is given (`-overwrite` prints the deprecation note);
geometry types `triSurface`, `closedTriSurface` and `collection` (its
`coordinateSystem cartesian` printed as a dictionary) read from
`constant/geometry` when it exists; `insidePoint`, `insidePoints` or
`locationInMesh`; `refinementRegions` (optional) with `mode inside|outside`
and `level`; surfaces with more than one region take per-triangle levels
raised by the regions around them (`extendedRefinementSpan`, default on),
other surfaces their region 0 level, with no shell test at the hit;
OpenFOAM 13's cell removal (regions split at faces hit from both ends),
baffle and free-standing baffle steps, its quality checks (no area or
triangle-twist checks), `meshSearch` cell lookup, zero-sized patch
report, `[]` dimensions and calculated `cellLevel` patches, and no empty
zone files. Without an OpenFOAM installation, `#includeEtc` of
`caseDicts/mesh/generation/{meshQualityDict,meshQualityDict.cfg,snappyHexMeshDict.cfg}`
uses built-in copies of OpenFOAM 13's defaults.

Snapping follows OpenFOAM 13's snap driver: patch smoothing with relative
point averages, OpenFOAM 13 face centres and areas, its implicit and
explicit feature attraction (baffle edges past 91 degrees, release of
constraints next to multi-patch points with `multiRegionFeatureSnap`,
string feature edges and avoid diagonal attraction always on, no face
splitting), the mesh-quality checks against every face in each scaling
iteration, and OpenFOAM 13's scalar limits (`small` = machine epsilon,
`great` = 1/`small`, and so on).

Layer addition follows OpenFOAM 13's layer driver: no point duplication,
pinched patch points (`checkPointManifold`) not extruded, no
non-string-connected or baffle-face tests, feature edges at the full
`featureAngle`, the old `minMedianAxisAngle` name accepted, and its
medial-axis mover (layer termination at half the feature angle, the
displacement kept pointing out of the wall). `insideSpan` and
`outsideSpan` regions read the surface's
`<name>.closeness.{internal,external}PointCloseness` field from
constant/geometry and, as OpenFOAM 13 does, test no inside or outside: a
cell within the region's distance of the surface takes the level that gives
`cellsAcrossSpan` cells across the closeness at the nearest surface point,
with OpenFOAM's integer `log2` of the truncated ratio (the level can go
down) and the starting mesh's cell size. Feature-edge refinement follows the
edges with OpenFOAM 13's particle tracking (its hit thresholds, locating
from the cell centre through each tet, the remaining edge fraction scaling
each track), which decides the cells passed where an edge runs along mesh
faces. Surface intersection tests first reject segments beyond one side of
a triangle's bounding box, as OpenFOAM 13's cached triangle boxes do.
Named surfaces (`faceZone`, `cellZone`, `mode inside|outside|insidePoint`,
the older `cellZoneInside` keyword) follow OpenFOAM 13's older zoning: an
inside test for closed surfaces, a walk from each surface's `insidePoint`,
then a walk from the locations in the mesh where crossing a zone face
changes the cellZone, no faceZones between regions that no named surface
covers, and zone faces kept only between different cellZones. Their faces
are baffled for the snap (each pair ordered by owner cell) and merged back
after it; layers count the patch faces only, so layers asked on the zone
patches alone add none. An inside or outside test asked of an open surface
gets OpenFOAM 13's warning and is left to the walk; faceZones of type
`baffle` or `boundary` keep their baffles after the snap (with OpenFOAM
13's per-surface counts). In the snap's face attraction the k-th face
searched for a surface uses the k-th patch face's distance, as OpenFOAM 13
passes the whole list with a subset of faces. OBJ surface coordinates are
read straight to double (v1912 reads them as long double first). Free-standing
baffles count two surface hits as distinct when they are on different
triangles (v1912: when the hit points are apart). `distance` refinement
regions take the level of the distance band of the nearest surface point. Layer
sets are written in OpenFOAM 13's hash-table form (each label followed by
a space), nSurfaceLayers keeps a zero internal field, and the layer table is
printed after the layer sets and fields. A layers-only run (castellation
and snapping off) also takes an already refined mesh (its cellLevel and
pointLevel kept), faces in several faceZones and faceZones of the mesh's
own; as in OpenFOAM 13 every added face joins the zones of the face it is
made from, faces are merged per patch as `mergeFaces` asks (OpenFOAM 13's
per-patch layer setting), and baffles are converted back only when there
are some. Duplicate boundary faces follow OpenFOAM 13's test, which does
not compare face sizes (a face whose points run backwards along a later
face sharing its first point pairs with it, so their merge sets are kept
apart), and the layer mover checks every face at each scaling iteration.
`outsidePoints`, layers on zone faces next to other layers,
layer side faces next to faceZone faces and faceZones in a background mesh
that is castellated or snapped are refused on OpenFOAM 13 cases for now.
Background cells that are not hexahedra (split by refineMesh) are kept
unrefined; refining one is refused, as OpenFOAM 13's hexRef8 stops there.
A mesh written while OpenFOAM 13 still holds the tet base points that
splitMeshRegions computed (no topology change since) also gets
`tetBasePtIs`. The flange, pipe, cyclone, heatedDuct, annularThermalMixer,
iglooWithFridges, propeller (both), motorBike (3.8M points),
motorBikeSteady, rotorDisk,
turbineSiting, windAroundBuildings, wingMotion, cavitatingBullet,
mixerVessel, sloshingCylinder, membrane, stackPlume and
aeratedStirredTankMRF tutorials (castellation, snapping and layers) and
the shellAndTubeHeatExchanger tutorial (both passes, run serially) and
drivaerFastback (small and default meshes), DTCHull, DTCHullMoving,
DTCHullWave and planingHullW3 (both meshes) are
identical (log and files); the `snappyHexMesh13` gate
(`tests/utilities/snappy_hex_mesh13_validation.sh`) compares sixteen
synthetic cases (five castellated, one with distance regions, one with span
regions after feature refinement along mesh faces and one with cell-centre
lines grazing a cylinder, seven snapped, one of them with symmetry patches,
one with two zoned surfaces and two with an open zoned surface, a baffle or
boundary plate and shell steps grown by buffer layers, two with layers,
a layers-only run on a patch whose faces are in two faceZones, and a
background refined by refineMesh in a box) with
stored OpenFOAM 13 output.

### Validation

The `snappyHexMesh` section of `tests/utilities/openfoam_validation.sh`
runs the compartmentFire tutorial as its Allrun does (blockMesh, topoSet,
`snappyHexMesh -overwrite`; 225k points), the sloshingCylinder tutorial
as its Allrun runs it (a closed OBJ surface that is also its inside shell,
snapping with 10 feature iterations), the cavitatingBullet tutorial
with snapping (layers off; 429k points), closed STL shells inside and
outside, snapping with feature iterations, implicit feature snapping
on a box STL (plain and graded block) and a sphere STL, explicit
feature snapping on the box STL with its eMesh (alone and with implicit
snapping on a graded block), 7 snapping variants (sphere and
icosphere STL surfaces, two spheres, a box STL, two regions, graded blocks
that exercise the scale-back), the simpleCarSolarPanel tutorial (multi-region feature snapping,
renamed regions), the flange tutorial (extendedFeatureEdgeMesh,
multi-region snapping, the scalarLevels fields compared too), the
windAroundBuildings tutorial
with snapping and explicit feature attraction (layers off; a 400k-triangle `buildings.obj.gz`, binary
eMesh, `nCellsBetweenLevels 3`; 220k points), the injectorPipe tutorial
(layers off; `patchInfo` groups, `OptimisationSwitches`, binary output),
the simpleFoam motorBike tutorial in serial (layers off; 70 regions with
coincident shadow surfaces; 381k points), the MPPICFoam cyclone tutorial,
the overSimpleFoam aeroFoil background and aeroFoil meshes and the
wingMotion mesh (symmetryPlane patches; wingMotion's surface renamed to an
explicit `.obj.gz`), the snappyMultiRegionHeater tutorial as its Allrun
meshes it and its castellation alone (five multi-region named surfaces
with faceZones and cellZones), the reactingFoam membrane mesh
(`cellZoneInside insidePoint`; the 922k-point interFoam mixerVesselAMI
mesh was checked identical outside the gate), the simpleFoam rotorDisk
mesh (a zoned OBJ surface that is also an inside shell), the
chtMultiRegionFoam snappyMultiRegionHeater mesh (five `locationsInMesh`
cellZones; the `<a>_to_<b>` faceZones between them get their patches and
are snapped through zone baffles), the pimpleFoam rotatingFanInRoom mesh
(`faceType boundary`), the rhoPimpleFoam annularThermalMixer mesh
(`faceType baffle` zones without cellZones, free-standing zone faces), the
relativeMotion box_snappyHexMesh mesh on a coarser block (cylinder and box
surfaces, 2-D snapping; the tutorial's own block was checked identical
outside the gate), the
interFoam motorBike mesh in serial (`mergePatchFaces off`; the 595k-point
pimpleFoam propeller mesh with a `faceType boundary` zone was checked
identical outside the gate), 9 shell variants on a plain and
a sheared, graded block (box, sphere, cylinder, `outside` mode, levels up
to 3, `nCellsBetweenLevels` 2 and 3, two shells, output to a new time) and 10
sphere-surface variants (the mesh kept outside or inside the sphere,
levels 1 and 2, a sphere cut by the domain boundary, two spheres, a
`patchInfo` type with a shell, `nCellsBetweenLevels` 2 and 4,
`handleSnapProblems false`, and the graded block, where v1912 merges
free-standing baffles, curvature refinement), a sphere with a level-3 shell on the graded block (straight-edge points
restored), 5 feature-edge variants on a generated box STL (rotated or grid-aligned,
`level` and distance `levels`, features without surfaces, a graded case
merging an unsplittable baffle), and 7 variants with a generated icosphere STL (outside, graded,
two regions, a finer region with non-manifold points, curvature refinement
to level 3, with a box shell for face merging, merge
undo and transition refinement): mesh, zones, level files, `surfaceIndex`,
`wrongFaces` and log all identical. A must-fail control changes a
sphere's radius; iglooWithFridges (displacementMotionSolver shrinker) must be refused.
turbineSiting runs as its Allrun calls it (serially, with
`-decomposeParDict`). annularCombustorTurbine after its cyclic createPatch step castellates
across the rotational cyclicSlip pair (snap off), runs the tutorial's
own snapping identically (mesh and log), also with its blade layers
switched on (layers on walls, which touch the cyclics, must be
refused), and motorBike_leakDetection (serial; ensight with and without
`-overwrite`, and the default vtk) must stop with the same message and
byte-identical leak path files.

## createBoxTurb

```bash
vela createBoxTurb [-case <dir>] [-createBlockMesh] [-parallel]
```

Creates a box of isotropic turbulence from `constant/createBoxTurbDict`
(`L`, `N`, `nModes` and the energy spectrum `Ek`, any Function1), as
OpenFOAM v1912's createBoxTurb does: `nModes` equidistant wave numbers
between 2&pi;/min(L) and &pi;/min(L/N), each with a random direction,
velocity direction and phase from OpenFOAM's `Random(1234)` stream, summed
in the same order so U, `k` and `div(U)` (Gauss linear) are OpenFOAM's to
the last bit. `-createBlockMesh` writes the L-sized box with N cells and
three cyclic pairs (patch0..patch5) instead. `-parallel` runs every
`processor*` directory in one process and keeps v1912's parallel
behaviour: the other processes draw only the phases from their own random
stream, and `div(U)` sees zero U on processor faces.

### Validation

The `createBoxTurb` section of `tests/utilities/openfoam_validation.sh`
runs the decayIsoTurb tutorial's steps (smaller box, fewer modes) serial
in binary and ASCII and decomposed on 2, 3 and 4 processors: mesh, logs
and every U, k and div(U) file identical. A must-fail control changes
`nModes`.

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
are those of the field as read, not re-evaluated, and other top-level
entries of the file (macros such as `inletVelocity`) are dropped. The
meshWave distance waves through cyclic patches; on v2412 and later cases
`wallDist { method exactDistance; }` takes the distance to the nearest
point of the triangulated walls (not in single-precision builds).

Refused: `-writeTurbulenceFields` (it needs the case's turbulence model to
blend nut, k, epsilon, omega and nuTilda), `-region`, other wall-distance
methods, coupled patches other than cyclic and controlDict `libs`.

### Validation

The `applyBoundaryLayer` section of
`tests/utilities/mesh_conversion_validation.sh` runs OpenFOAM's
applyBoundaryLayer and `vela applyBoundaryLayer` on the pitzDaily tutorial
with a uniform `0/U` (`-ybl 0.005`, `-Cbl 0.8`) and on a copy with
uniformFixedValue, inletOutlet and slip patches and `writePrecision 12`;
the whole `0/` tree must agree. A must-fail control gives VelaCFD
`-ybl 0.00501`; two VelaCFD runs must write identical bytes, and
`-writeTurbulenceFields` and the Poisson wall distance must be refused.
`tests/utilities/apply_boundary_layer2412_validation.sh` checks a v2412
channel with cyclic sides and macros in `0/U`, with meshWave and with
exactDistance, against stored v2412 output (must-fail control: another
`-ybl`).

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

## Adjoint optimisation utilities

The pre- and post-processing tools of v1912's adjoint optimisation library
(see [adjointOptimisationFoam](solvers.md#adjointoptimisationfoam)):

- `vela writeMorpherCPs [-case <dir>]` builds each morphing box of
  `constant/dynamicMeshDict` (`volumetricBSplinesMotionSolverCoeffs`, boxes
  in keyword order) without mapping the mesh, which writes its control
  points at the start time: `constant/controlPoints/<box>cpsBsplines<time>`
  (compressed with `writeCompression`) and
  `optimisation/controlPoints/<box>cpsBsplines<time>.csv`.
- `vela writeActiveDesignVariables [-case <dir>]` keeps
  `system/optimisationDict` as `optimisationDict.org` (comments are lost in
  the rewrite), builds the `meshMovement` boxes as above plus their
  parametric coordinates (`<time>/parametricCoordinates<box>`, read back
  from that file when present and `readStoredData` is on) and writes the
  active design variables (three per control point, boxes in order; the
  confined ones left out) as `activeDesignVariables` in
  `optimisation/updateMethod/<method>`. The coefficient dictionary is added
  at the end when missing and the entry replaced in place when present.
  The dictionary is rewritten in OpenFOAM's layout, uncompressed ASCII,
  and `optimisation/correction/` is created. Only the `volumetricBSplines`
  mesh movement is supported (`Bezier` is refused).
- `vela computeSensitivities [-case <dir>] [-strict]` runs the end of an
  `adjointOptimisationFoam` single run on the fields of the start time: for
  each adjoint solver it evaluates and writes the objectives (log line,
  `optimisation/objective/<time>/<name><solver>`,
  `<time>/uniform/objectiveDict<name>` with `JMean 0`), then the
  sensitivities (adjoint mesh movement `ma` and the surface-point or
  volumetric B-spline sensitivities), with the same support and refusals as
  the solver.

### Validation

`tests/adjoint/adjoint_utilities_validation.sh` compares with OpenFOAM
v1912: writeMorpherCPs on the turbulent sbend tutorial that runs it and
with a second box (files identical); writeActiveDesignVariables on the
laminar BFGS sbend tutorial, with steepestDescent and SQP, and again on its
own output (dictionary, back-up and control points identical, parametric
coordinates exact); computeSensitivities on the state 40 primal and 40
adjoint iterations of the laminar sbend sensitivity-map tutorial leave
(tight linear solvers), with surfacePoints and volumetricBSplines
sensitivities (objective files identical, `ma` and the sensitivities to
6e-13). Must-fail controls (a moved box corner, a freed direction, nu
changed by 1e-6), a determinism check and the refusals are part of the
gate.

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
vela noise [-case <dir>] [-dict <file>] [-parallel]
```

v1912's noise utility with the `pointNoise` model: for each pressure
history (probe files or CSV), windowed spectra written as raw graphs under
`postProcessing/noise/`: Prms(f), PSD(f), PSD in dB/Hz, SPL(f) and
1/3-octave SPL, with Hanning or uniform windows. VelaCFD uses its own
Fourier transform, so values agree with OpenFOAM's FFTW results to
round-off. Refused: `surfaceNoise` and graph formats other than raw.

In a v2412 case (the controlDict's banner) the log takes v2412's form: the
dictionary file named as given, the frequency bounds (`minFreq`/`maxFreq`,
`sampleFreq`) and SPL weighting, data files shown relative to the case,
and v2412's checks in its order (bounds, then at least two samples, then
the window size). `surfaceNoise` reads the EnSight case of each file
(variable names, time values) and checks the window against the times
from `startTime` on, so a case with too few samples stops as v2412 does,
for example the vortexShed tutorial (11 samples, N 4096). `-parallel`
(v2412 only) runs on every processor with the master alone logging;
errors carry v2412's `[0] ` tags. Past those checks v2412 writes `.dat`
graphs (pointNoise) or reads and transforms the surfaces (surfaceNoise),
which VelaCFD refuses; so are other readers and writers than ensight,
EnSight file sets and pressure data outside the bounds or with an uneven
time step.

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

`tests/utilities/noise2412_validation.sh` (gate `noise2412`) runs the
v2412 forms serially and with `-parallel` on 4 processors against stored
v2412 logs: pointNoise and surfaceNoise stopping at the window check, one
sample, a missing pressure field, a missing EnSight case, and a window
that fits (logged, then refused). The control runs the v1912 dialect,
whose log must differ and which must refuse `-parallel`.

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
