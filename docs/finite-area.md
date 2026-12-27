# Finite-area meshes and solvers

OpenFOAM v1912's `finiteArea` library solves equations on a surface made of
boundary faces of the volume mesh (an *area mesh*). VelaCFD reads and writes
the same files and follows the same arithmetic, so the two codes agree to
round-off. Everything here runs on the host (the area meshes of these
applications are small).

| Command | OpenFOAM | What it does |
|---|---|---|
| `vela makeFaMesh` | makeFaMesh | builds `constant/faMesh/{faceLabels,faBoundary}` from `faMeshDefinition` |
| `vela checkFaMesh` | checkFaMesh | prints the area mesh's sizes, face areas, edge lengths and normals |
| `vela` (application `surfactantFoam`) | surfactantFoam | surfactant concentration `Cs` carried by a fixed surface velocity `Us` with diffusivity `Ds` |
| `vela` (application `sphereSurfactantFoam`) | sphereSurfactantFoam | surfactantFoam on a sphere, `Cs` and `Us` set from the face centres |
| `vela` (application `liquidFilmFoam`) | liquidFilmFoam | thin liquid film: thickness `h` and velocity `Us` driven by gravity, surface tension and Manning friction |
| `vela slopeMesh` | slopeMesh (avalanche module) | one layer of hex cells over an analytic slope (`SimpleSlope`) |
| `vela releaseAreaMapping` | releaseAreaMapping (avalanche module) | sets area fields (release and entrainable heights) from polygon, polygonlinear and sphere regions |
| `vela` (application `faSavageHutterFoam`) | faSavageHutterFoam (avalanche module) | shallow granular flow (Savage-Hutter): height `h`, velocity `Us`, entrainment and deposition |

## Area mesh

`constant/faMesh/faMeshDefinition` names the volume mesh patches that make
the surface (`polyMeshPatches`) and the area mesh's boundary
(`boundary { name { type; ownerPolyPatch; neighbourPolyPatch; } }`).
`vela makeFaMesh [-case <dir>] [-addEmptyPatch <name>]` writes `faceLabels`
(the faces of the listed patches, in patch order) and `faBoundary`, byte for
byte as v1912 does: a boundary edge goes to the first entry whose two
volume patches are the patches of the faces that meet at the edge, edges
that match no entry go to a patch `undefined`, and entries that get no edge
are dropped. Area patch types `patch`, `symmetry` and `empty` are
supported, and processor patches in decomposed runs (below); cyclic and
wedge area patches are refused, as are edges shared by more than two area
faces.

On a case whose controlDict banner says v2412, `vela makeFaMesh [-case
<dir>] [-dict <file>] [-empty-patch <name>]` follows v2412: the definition
is read from `system/finite-area/faMeshDefinition` (or
`system/faMeshDefinition` when `system/faMesh/faMeshDefinition` exists, or
`-dict`), `polyMeshPatches` may hold regular expressions, a boundary entry
needs only `neighbourPolyPatch` (a boundary edge goes to the first entry
whose owner and neighbour patches both match, else to the first whose
neighbour matches), every entry is written even without edges, then the
`emptyPatch` (or `-empty-patch`) placeholder, then `defaultPatch` for
the edges no entry takes (it must be named; v2412 reports unnamed ones as
non-manifold). The mesh goes to `constant/finite-area/faMesh` in the
case's write format, with v2412's patch entries (`inGroups` of constraint
types, `ngbPolyPatchIndex` before `edgeLabels`) and v2412's log (mesh
information, used poly patches, face area and edge length ranges at the
case's writePrecision). All 14 v2412 tutorials that run makeFaMesh give
the same log and files (gate `makeFaMesh2412`, two synthetic cases in ASCII
and binary, must-fail control with a moved vertex). Solvers and
checkFaMesh read the area mesh from `constant/finite-area/faMesh` in such
cases; area fields in `<time>/finite-area` are not read yet.

`vela checkFaMesh [-case <dir>]` prints v1912's report (from `Time = ` on,
the same lines and numbers).

The geometry follows v1912's `faMesh` and `edgeInterpolation`: face
centres, areas and unit normals; point normals from the faces around each
point; edge normals, edge length vectors `Le` and centres; interpolation
weights and delta coefficients with the skew correction (kept when the
largest skewness reaches 0.1); non-orthogonal correction vectors (kept when
the largest non-orthogonality reaches 0.1 degree); and the edge, owner and
neighbour frames through which vectors are rotated when interpolated to an
edge.

## Fields, boundary conditions and operators

Area fields (`areaScalarField`, `areaVectorField`) and edge fields
(`edgeScalarField`) are read from and written to the time directories as
v1912 does; the volume fields an application writes (`Cvf`, `U`, `H`) carry
the area values on the area faces (`volSurfaceMapping`).

Boundary conditions: `fixedValue`, `zeroGradient`, `calculated`, `mixed`,
`inletOutlet`, `symmetry`, `slip` and `empty`. As in v1912, the scalar
`symmetry` condition acts as a fixed value in convection
(`valueInternalCoeffs` 0) and `slip`/`symmetry` vectors are reflected about
the edge normal.

Schemes (`system/faSchemes`): `ddt` Euler; convection `Gauss linear`,
`Gauss upwind`, `Gauss Gamma <k>` and `Gauss linearUpwind` (the NVD schemes
limit vectors on their squared magnitude, as v1912); laplacian
`Gauss linear corrected` or `uncorrected`; gradients `Gauss linear`;
interpolation `linear`; `lnGradSchemes` `corrected` or `uncorrected`
(`corrected` when the section is missing). Anything else is refused.

Solvers and relaxation (`system/faSolution`): the `solvers` entries as for
`fvSolution`, `relaxationFactors`
in the flat form (`h 0.5;`) or with an `equations` sub-dictionary.

## surfactantFoam and sphereSurfactantFoam

Each time step solves

    ddt(Cs) + div(phis, Cs) - laplacian(Ds, Cs) = 0,   phis = interpolate(Us) & Le

with `Ds` from `constant/transportProperties` (sphereSurfactantFoam: `Ds = 1`,
`Cs = 1 + x/|x|` and the potential flow round the sphere for `Us`, on a
closed area mesh). It logs the total mass `sum(Cs*S)` and writes `Cs`, `Cvf`
and `U`.

## liquidFilmFoam

The v1912 solver as written: `constant/g`, `transportProperties` (`rhol`,
`sigma`, `h0`; `mug`, `mul`, `rhog` read but unused), fields `h`, `Us`,
`manningField` (and `phis`, `phi2s` when present). Each time step runs the
`solution { iterations N; }` loop of `faSolution`; each pass solves the
momentum equation

    ddt(h, Us) + div(phi2s, Us) + Sp(0.0125 f |Us|, Us) = Gs h - grad(ps h)/rhol + ps grad(h)/rhol

(f the Manning friction factor, `Gs` gravity along the surface), corrects
`Us` and `phis`, solves the thickness equation `ddt(h) + div(phis, h) = 0`,
takes `phi2s` from its flux, bounds `h` by `h0` and updates the film
pressure `ps = rhol Gn h - sigma laplacian(h)`. It logs the Courant number
and the capillary Courant number and supports `adjustTimeStep`, `maxCo`
and `maxDeltaT`. Written fields: `h`, `Us`, `manningField`, `ps`, `phis`,
`phi2s`, and the volume fields `H` and `U`. Mass sources (`Sm`, `Sd`) are
zero, as in v1912.

v1912 details kept: `h` is bounded on its internal values only (its
boundary keeps the values of the last solve); `ps` is not corrected at
start-up, so its symmetry patch keeps the initial expression's value until
the first pass; the boundary values of `faceAreaNormals` are the edge
normals; the loop's `convergence` dictionary never ends the loop (it looks
at the volume mesh's solver performance, which finite-area solves never
fill).

## Avalanche module

OpenFOAM v1912's optional `modules/avalanche` (Rauter's faSavageHutterFoam,
not built by default) is part of VelaCFD, so its tutorials `simpleslope`
and `entrainment` run without building the module. (`wolfsgrube` needs an
external terrain mesh and does not run in v1912 either.)

- `vela slopeMesh`: `constant/slopeMeshDict` (`minX/maxX/minY/maxY`, `h`,
  `cellCountX/Y`, `elevationModel SimpleSlope` with `alpha`, `alpha2`, `a`,
  `b`). Points, faces, owner, neighbour and boundary as v1912 writes them:
  internal faces in the module's order (not sorted by owner, so VelaCFD
  reads this mesh without the upper-triangular check), points at the case's
  `writePrecision`, patches `slope`, `minX`, `maxX`, `minY`, `maxY`, `maxZ`.
- `vela releaseAreaMapping`: `constant/releaseArea`, a `fields` list of
  `{ default; regions ( name { type polygon|polygonlinear|sphere; ... } ) }`.
  Polygon tests are Hormann-Agathos with the module's 0.001 tolerance,
  `polygonlinear` adds `valueAtZero + dfdx (x - x0) + ...`,
  `projectToNormal` divides by the normal's z component, `sphere` gives
  `scale` times the sphere's height above the surface. Writes the area field
  and its volume field (`h` and `H`).
- faSavageHutterFoam: `transportProperties` with `rho`, `u0`, `h0`, `hmin`,
  `xi`, `pressureFeedback`, `explicitDryAreas`, `bindHeight`, and the
  friction models MuI, Voellmy, kt, ManningStrickler, DarcyWeisbach and
  PoliquenForterre, the entrainment models Erosionenergy, Front, Medina,
  Ramms and entrainmentOff, the deposition models Stoppingprofile and
  depositionOff, each with its `<model>Coeffs`. The outer loop
  (`nOuterCorrectors`, `minCorrectors`, `hResidualMax`, `UsResidualMax`,
  relaxation of `h` and `Us`), the Courant-limited time step, Euler and
  backward ddt, and the written fields (`Us`, `h`, `hentrain`, `pb`, `tau`,
  `phis`, `phi2s`, the `_0` old times, and the volume fields `U`, `H`,
  `Hentrain`, `Pb`, `Tau`) follow v1912.

v1912 details kept: backward ddt starts each run (restarts included) with
an old time step of 1e15, so its first step is Euler-like; `pos()` is
strictly positive; the explicit dry-area treatment fixes rows whose
diagonal is below 1e-8 (diagonal 1, source 0, the row's column zeroed);
the purely diagonal `hentrain` equation uses v1912's diagonal solver
(VelaCFD logs it as a 0-iteration PBiCGStab solve); `fam::div` of a vector
takes the normal part of the explicit divergence off the source (this
applies to liquidFilmFoam too).
Refused: decomposed cases, function objects, and ddt, grad or
interpolation schemes other than Euler/backward and Gauss linear/linear.

## Decomposed runs

`decomposePar` (v1912) decomposes the area mesh with the volume mesh:
`processorN/constant/faMesh` holds each processor's faces and
`processor` area patches (`myProcNo`, `neighbProcNo`; edge i of a patch
meets edge i of its neighbour's). `mpirun -np N vela -parallel` runs
surfactantFoam, sphereSurfactantFoam and liquidFilmFoam on them as v1912
does:

- geometry: the interpolation weight and delta coefficient of a processor
  edge follow v1912's `processorFaPatch` (from the neighbour face centre
  projected on the edge normal); processor edges have no non-orthogonal
  correction vectors; the neighbour's face frame transforms vectors across
  the edge. Point normals add the neighbour's partial sums on processor
  points, and a point shared by more than two processors sums over all of
  them;
- area fields read their processor values as written (`decomposePar`
  writes `uniform 0`, and v1912 does not evaluate them on reading), so the
  first step sees the same stale neighbour values as v1912 (in
  sphereSurfactantFoam the initial `Us` keeps zero processor values while
  `Cs` gets its neighbour values);
- matrices: scalar equations couple like a finite-volume processor patch;
  vector equations (liquidFilmFoam's `Us`) follow v1912's generic
  processor patch field, which adds the coupling coefficients and puts the
  neighbour's stored and fresh values into the source (a lagged coupling).
  Normalised residuals match v1912's decomposed run to about 1e-13;
- printed sums over internal edges (mean Courant number) leave out the
  processor edges, as v1912 does.

`areaWrite` is refused in decomposed runs.

In v2412 and later cases:

- `mpirun -np N vela makeFaMesh -parallel` (`-decomposeParDict` and
  `-fileHandler collated` accepted) builds the area mesh of a case already
  decomposed with `decomposePar -no-finite-area` or `redistributePar
  -decompose -no-finite-area`, collated (`processors<N>/`) or not. It
  writes what OpenFOAM's parallel run writes: the serial area mesh in
  `constant/finite-area/faMesh` in ASCII (faMeshReconstructor), each
  processor's area mesh and addressing (patch edges in the processor's
  edge order, processor patches by neighbour with their edges in the
  lower processor's edge order), the start time's area fields decomposed,
  and its log (mesh sizes summed over the processors, `Number of processor
  edges`, `Wrote proc-addressing and serial mesh`, `Decomposing N area
  fields`). v2606 writes `faceProcAddressing` there with the edge
  addressing, and VelaCFD does the same. v2606 tutorials filmPanel0,
  cylinder, planeTransport and sphereTransport give the same files;
- v2606 `edgeProcAddressing` (decomposePar and makeFaMesh -parallel)
  encodes the edge direction as face addressing does: edge + 1, negated
  on the side of the edge's neighbour face. reconstructPar decodes it,
  with v2606's test for older unencoded files (a 0 entry);
- processor edges use v2412's `processorFaPatch` geometry: interpolation
  weight `lEN/lPN` and `lPN` with the skew correction vectors, delta
  coefficients and non-orthogonal correction vectors from the unit delta
  (own centre to edge minus the neighbour's) in the area's tangent plane
  (v2412 normalises the whole delta field at every edge of a patch, which
  VelaCFD repeats);
- sphereSurfactantFoam evaluates the processor values of `Us` before the
  normal component is removed (v2412 `evaluateCoupled`);
- `inletOutlet` area patch fields default to the flux `phis` in v2606.

In all versions, PBiCG's transposed products take the transposed
coupling across processor edges (the area matrix's internal coefficients,
`lduMatrix::Tmul`'s `interfaceIntCoeffs`); they used the row's coupling
before, which broke convergence of asymmetric equations once the
solution reached a processor edge. Gate `finiteAreaParallel2606`
(planeTransport and sphereTransport against stored v2606 output, must-fail
control with Ds 1% larger).

Refused in decomposed v2412+ cases: setFields on area fields and the
surfaceCourantNumber function object (liquidFilmFoam's cylinder
Allrun-parallel). Redistributing a decomposed area mesh to another
processor count (filmPanel0's `redistributePar -overwrite`) is described
under redistributePar in utilities.md.

## Function objects: areaWrite

The finite-area solvers run v1912's `areaWrite` function object (any other
function object type is refused). It writes the registered area fields of
the area mesh as a surface:

    functions
    {
        areaWrite
        {
            type            areaWrite;
            libs            (utilityFunctionObjects);
            writeControl    writeTime;     // timeStep, writeTime, runTime, onEnd, none
            fields          (".*");        // names or regular expressions
            surfaceFormat   ensight;       // ensight or vtk
            formatOptions { ensight { format ascii; } vtk { format ascii; } }
        }
    }

- `ensight`: collated times, as v1912 writes them:
  `postProcessing/<name>/faMesh/faMesh.case`, `fieldsDict` and
  `data/<index>/{geometry,<field>,time}` (`format ascii` or `binary`;
  `collateTimes false` is refused). A restarted run reads `fieldsDict` back
  and continues the time list, and, like v1912, lists the geometry again at
  the restart (time set 2 in the case file).
- `vtk`: `postProcessing/<name>/<time>/faMesh.vtp` (XML PolyData, `format
  ascii` or `binary`, `precision`; `legacy true` is refused).
- Field names are v1912's registered ones, including old times and the
  unnamed fields named by their expressions. surfactantFoam: `Cs`, `Cs_0`,
  `Us`, `centres`, `faceAreaNormals`. liquidFilmFoam: `h`, `h_0`, `Us`,
  `Us_0`, `ps`, `manningField`, `frictionFactor`, `Sm`, `Sd`, `Sg`,
  `(faceAreaNormals&(g|mag(g)))`,
  `(g-(faceAreaNormals*(faceAreaNormals&g)))`,
  `mag((g-(g-(faceAreaNormals*(faceAreaNormals&g)))))`, `centres`,
  `faceAreaNormals`. EnSight variable names drop the characters EnSight
  does not allow (`magggfaceAreaNormalsfaceAreaNormals&g`).
- The files written are recorded in
  `<time>/uniform/functionObjects/functionObjectProperties`.

As in v1912 the function objects run after each time step's output, so a
field such as `Cs_0` holds the previous step's values.

## OpenFOAM v2412 cases

A case with a v2412 banner may use v2412's layout:

- area fields in `<time>/finite-area/` (read from there when the file is
  not in `<time>/`; written there when the start time has a `finite-area/`
  directory, volume fields such as `Cvf`, `H` and `U` stay in `<time>/`);
- `faSchemes` and `faSolution` in `system/finite-area/`, the area mesh in
  `constant/finite-area/faMesh`;
- `setFields` sets area fields (`areaScalarFieldValue`,
  `areaVectorFieldValue`, ...) in `defaultFieldValues` and, for a face
  source (such as `clipPlaneToFace`), on the area faces of the selected
  mesh faces, with v2412's log ("Detected finite-area mesh", "Selected
  n/N area faces", "Skip ... for finite-volume");
- the `surfaceCourantNumber` function object (v2412's regionFaModels):
  0.5 deltaT sum(|phis|)/S per area face, logged each step ("Surface
  Courant number: mean: ... max: ..."), written to
  `postProcessing/<name>/<startTime>/surfaceCourantNumber.dat` and, at
  write times, as the zeroGradient area field `result` (default
  `surfaceCo`). executeControl other than every time step and writeControl
  other than writeTime are refused, as are decomposed runs;
- areaWrite writes under the area mesh's v2412 name `region0`
  (`postProcessing/<name>/region0/region0.case`). v2412's own ensight
  defaults (binary, its fieldsDict layout, no `centres` and
  `faceAreaNormals`) are not matched yet.

`tests/finiteArea/finite_area2412_validation.sh` (CI gate `finiteArea2412`)
compares these with stored v2412 output: planeTransport's `Cs` (7e-16),
the cylinder's setFields log and fields (identical), and 3 cylinder steps
with surfaceCourantNumber (log, .dat and field within 1e-6, where
liquidFilmFoam itself agrees to about 2e-8).

## Validation

`tests/finiteArea/finite_area_validation.sh` (CI gate `finiteArea`) runs
OpenFOAM v1912 and VelaCFD on the three finiteArea tutorials:

- makeFaMesh/checkFaMesh on planeTransport, sphereTransport and cylinder
  and on the 2-D area meshes (with empty area patches) of the
  free-surface tutorials sloshing2D, contaminatedDroplet2D and
  contactAngleCavity: identical `faceLabels`, `faBoundary` and reports;
- planeTransport and sphereTransport with `Cs` solved to 1e-15: `Cs` agrees
  to about 2e-14 at t = 3 and 6;
- cylinder (liquidFilmFoam) with tight solvers, 50 steps: `h`, `Us`, `ps`,
  `phis` and `phi2s` agree to about 1e-6. Every matrix of the first step
  is bit-identical to an instrumented v1912 build; the remaining difference
  is last-bit noise from the linear solver, amplified by the surface-tension
  term on the nearly flat film (v1912 with PBiCG instead of PBiCGStab
  differs from itself by the same amount);
- the cylinder tutorial's own settings for 200 steps, compared at 1e-4. Later
  in the tutorial the film is so sensitive that v1912's two Krylov solvers
  disagree by 10% in `ps` at t = 0.1 s, and VelaCFD differs by as much.

- areaWrite: the planeTransport tutorial's own (ensight ascii, all
  fields), vtk ascii on sphereTransport and ensight binary on cylinder
  (all 15 liquidFilmFoam fields), every file compared with v1912's (the
  float values to 2e-5, as printed), plus the functionObjectProperties;
  and a cylinder run restarted half way, compared with v1912's restart.

- decomposed runs against v1912's decomposed runs, every processor's
  internal and patch values (processor patches included): planeTransport
  on 2 processors and sphereTransport on 8 (2x2x2, points shared by more
  than two processors) at 1e-10 (they agree to about 1e-13), and 10
  cylinder steps on 2 at 1e-5 (they agree to 4e-7, the same as the serial
  runs after 10 steps).

`tests/finiteArea/avalanche_validation.sh` (CI gate `avalanche`) runs an
authored slope (40 x 16 cells, all three release-region types) in six
variants that cover every friction, entrainment and deposition model,
`pressureFeedback`, `hmin` and both ddt schemes, against stored results of
the v1912 module: slopeMesh's mesh identical, releaseAreaMapping's fields
identical, and `h`, `Us`, `pb`, `hentrain` after 0.6 s to 1e-6 (they agree
to 1e-8 or better; cells at the front with `h` near 1e-6 amplify last-bit
differences, and v1912 differs from itself by as much with another solver
tolerance). On the module's own tutorials with tight solvers the two codes
agree to about 1e-11 in `h` and `pb`.

Each comparison has a must-fail control (a property changed by 0.1%, or the
mesh scaled by 1.001), a determinism check (binary output, identical bytes
on a repeated run, different bytes after one ULP in `rhol`) and refusal
checks (a fieldMinMax function object, areaWrite `surfaceFormat raw`, an
unsupported convection scheme).
