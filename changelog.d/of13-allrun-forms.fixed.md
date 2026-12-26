- OpenFOAM 13 tutorial Allrun scripts now get through the utility steps
  around the solver. `foamDictionary -quiet` prints nothing and returns the
  lookup's status. `splitMeshRegions` overwrites by default in OpenFOAM 13
  cases (`-noOverwrite` writes to the next time, `-overwrite` prints the
  deprecation line) and writes OpenFOAM 13's `mappedWall` entries, with
  `extrapolatedCalculated` interface fields. `blockMesh` reads `type
  triSurface` geometry, including a gzipped copy, and projects block faces
  with OpenFOAM 13's stopping rule. `createBaffles` takes the `surface`
  selection. `foamPostProcess -func` accepts a function written over several
  lines. A raw `patchSurface` writes OpenFOAM 13's single `.xy` file. The
  `removeObjects` configuration and the `wallBoilingProperties` configuration
  are built in. `codedFixedValue` writes its value where OpenFOAM 13 does,
  and coded code can use `transform`, `Rx`/`Ry`/`Rz` and `Field::append`.
  `decomposePar` writes CSV tables in OpenFOAM 13's layout, keeps field
  `sources`, and decomposed runs read relative table files from the case.
  Gate `of13AllrunForms`; `createZones` covers the `surface` selection.
