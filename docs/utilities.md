# Pre-processing utilities

`vela <utility>` runs an OpenFOAM pre-processing utility on a case, so a
case can be set up without OpenFOAM installed. Each utility reads the same
dictionaries as its OpenFOAM namesake and writes the same files, checked
against OpenFOAM v1912 by `tests/utilities/openfoam_validation.sh`.

| Utility | OpenFOAM | Status |
|---|---|---|
| `vela setFields` | setFields | done |
| decomposePar / reconstructPar, checkMesh, foamToVTK, topoSet / createPatch, blockMesh | | planned |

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
