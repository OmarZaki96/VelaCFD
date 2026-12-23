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
`fvSolution` (PBiCG runs as PBiCGStab, with a notice), `relaxationFactors`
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

Each comparison has a must-fail control (a property changed by 0.1%, or the
mesh scaled by 1.001), a determinism check (binary output, identical bytes
on a repeated run, different bytes after one ULP in `rhol`) and refusal
checks (a fieldMinMax function object, areaWrite `surfaceFormat raw`, an
unsupported convection scheme).
