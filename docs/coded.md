# Coded conditions, sources and function objects

VelaCFD runs the coded boundary conditions `codedFixedValue` and
`codedMixed`, the coded fvOptions `scalarCodedSource` and
`vectorCodedSource`, the `coded` function object, and coded `Function1` and
`PatchFunction1` entries of OpenFOAM cases: the
C++ in the case is compiled when the run starts and run whenever the
condition, the source or the function object is used. `#codeStream` in
dictionaries (e.g. blockMeshDict vertices or spline edges) uses the same
compiler and interface; its code writes to `os` (see io.md).

**Running a case that contains coded entries runs that case's code** on
your machine, with your permissions, as OpenFOAM does. Only run cases from
sources you trust, or set `VELA_ALLOW_SYSTEM_OPERATIONS=0`: VelaCFD then
refuses every coded entry (`unsupported [coded]`) before compiling anything.

```
inlet
{
    type    codedFixedValue;
    value   uniform (1 0 0);
    name    swirl;
    code
    #{
        const vector axis(1, 0, 0);
        vectorField v(2.0*this->patch().Cf() ^ axis);
        v.replace(vector::X, 1.0);
        operator==(v);
    #};
}
```

A `coded` Function1 (for example `uniformValue coded;` in a
`uniformFixedValue` condition, with `name` and `code` beside it) is the body
of `value(x)`, returning a scalar or a vector of `x` (usually the time).

`codedMixed` sets the parameters of a mixed condition instead:

```
outlet
{
    type            codedMixed;
    refValue        uniform 0;
    refGradient     uniform 0;
    valueFraction   uniform 1;
    value           uniform 0;
    name            outletMixed;
    code
    #{
        this->refValue() = 0.01*sqr(this->patch().Cf().component(vector::Y));
        this->refGrad() = 0.0;
        this->valueFraction() = 0.5;
    #};
}
```

A coded source (in `constant/fvOptions`) adds to the equation of each of its
`fields` (`codeAddSup`), changes the relaxed equation (`codeSetValue`, or
`codeConstrain`) and corrects the solved field (`codeCorrect`):

```
boxForce
{
    type            vectorCodedSource;
    selectionMode   cellZone;
    cellZone        box;
    fields          (U);
    name            boxForce;
    codeAddSup
    #{
        const scalarField& V = mesh_.V();
        vectorField& Su = eqn.source();
        forAll(cells_, k)
        {
            const label i = cells_[k];
            Su[i] += V[i]*vector(0.5, 0, 0);
        }
    #};
    codeSetValue #{ #};
    codeCorrect #{ #};
}
```

A `coded` function object (in `system/controlDict`) has members
(`codeData`), code run when it is constructed with its dictionary as `dict`
(`codeRead`), at every execute (`codeExecute`), at its write times
(`codeWrite`, every time step unless `writeControl` says otherwise, as in
OpenFOAM) and at the end of the run (`codeEnd`):

```
fields
{
    type            coded;
    libs            (utilityFunctionObjects);
    name            scaledPressure;
    writeControl    writeTime;
    factor          2;
    codeData        #{ scalar factor_ = 1; #};
    codeRead        #{ factor_ = dict.get<scalar>("factor"); #};
    codeWrite
    #{
        const volScalarField& p = mesh().lookupObject<volScalarField>("p");
        volScalarField sp(IOobject("scaledP", mesh().time().timeName(), mesh()), p);
        sp.primitiveFieldRef() = factor_*p.primitiveField();
        forAll(sp.boundaryField(), patchi)
        {
            sp.boundaryFieldRef()[patchi] = factor_*p.boundaryField()[patchi];
        }
        sp.write();
        Info<< "average p = " << p.weightedAverage(mesh().V()) << endl;
    #};
}
```

It can also set the next time step, as in the kivaTest tutorial:
`const_cast<Time&>(mesh().time()).setDeltaT(dt)`. As in OpenFOAM v1912, a
`code` entry is not run (reported as ignored when it is not empty).

## Coded Function1 and PatchFunction1

A `Function1` entry of type `coded` (OpenFOAM 13 and v2412) is the body of
`value(x)`: it gets the argument `x` (the time, where a condition or a
source evaluates the function) and returns a `scalar` or a `vector`. The
code may be next to the entry, as in OpenFOAM 13's pitzDailyPulse tutorial,
or inside a dictionary:

```
inlet
{
    type            uniformFixedValue;
    uniformValue    coded;
    name            pulse;
    codeInclude
    #{
        #include "mathematicalConstants.H"
    #};
    code
    #{
        return vector(0.5*(1 - cos(constant::mathematical::twoPi*min(x/0.3, 1))), 0, 0);
    #};
}
```

In OpenFOAM v1912 and v2412 cases the `uniformValue` of `uniformFixedValue`
is a `PatchFunction1`: a coded one returns the patch's values
(`tmp<scalarField>` or `tmp<vectorField>`) and sees, besides `x`,
`this->patch()` (`size()`, `faceCentres()`, `faceAreas()`,
`magFaceAreas()`, `index()`, `name()`), `this->time()`, its own dictionary
(`this->dictionaryContent::dict()`: `get`, `getOrDefault`, `found` ...) and
the `Function1` entries of that dictionary
(`Function1<scalar>::New("timeFunction", dict, this->whichDb())`, as the
v2412 twoPhasePachuka tutorial; VelaCFD evaluates them). `static` variables
keep their values between calls, as in OpenFOAM. `autoPtr`, `InfoErr` and
`tmp<T>::New(...)` are available too. The `h` of
`externalWallHeatFluxTemperature` (`mode coefficient`) may be a coded
`PatchFunction1` too, evaluated at every update; its code can look up the
condition's own field on its own patch
(`patch_.boundaryMesh().mesh().lookupObject<volScalarField>("T")
.boundaryField()[patch_.index()]`, as the v2412 poolEvaporation tutorial),
and any other lookup stops with a message. Coded `PatchFunction1`s
elsewhere (other conditions, cyclicACMI `scale`) are refused.

## How it works

- VelaCFD wraps `code` (with `codeInclude` and `localCode`) in a class and
  writes it to `<case>/dynamicCode/_vela/<name>/code.C` (outside OpenFOAM's
  `dynamicCode/<name>`, so that OpenFOAM compiling the same case never picks up
  its headers), next to
  `vela_coded_api.H`, the interface the code compiles against.
- The system C++ compiler compiles it (`VELA_CODED_CXX`, else `CXX`, else
  `c++`, with `-std=c++17 -O2`) into `lib<name>_<hash>.so`. The hash covers
  the source, the interface and the compiler, so an unchanged condition is
  compiled once and reused by later runs. Every process of a decomposed run
  loads the same library.
- At every update of a condition the code runs on the host. It sees the
  patch geometry, the time and the adjacent cell values. The values it
  assigns are copied to the device. Only the patch's values cross between
  host and device, so the cost is small next to a solver iteration.
- A coded source also runs on the host: the equation's source and diagonal
  (and the field) are copied to the host and back around the code, once per
  call. That is a copy of the whole field each time, so on a large mesh a
  coded source costs noticeably more than the built-in sources; prefer
  `semiImplicitSource` where it fits.
- A coded function object runs on the host too. Each call copies the
  fields it looks up (cells and boundary) to the host; the mesh geometry
  is computed once (again when the points move). Fields it writes go to the
  current time directory with calculated patches (constraint patches keep
  their type).
- Like OpenFOAM's `allowSystemOperations`, coded entries are allowed by
  default. Set `VELA_ALLOW_SYSTEM_OPERATIONS=0` to refuse cases that contain
  them (`unsupported [coded]`); nothing is compiled then.
- A coded `Function1` or `PatchFunction1` runs on the host at every
  evaluation; a `PatchFunction1`'s values are copied to the device.

## The interface

`vela_coded_api.H` is VelaCFD's own implementation of the parts of the
OpenFOAM interface that boundary-condition code commonly uses. It is not
OpenFOAM: anything not listed here does not compile, and VelaCFD stops with
the compiler's message and the path of the generated source.

| Area | Available |
|---|---|
| Types | `scalar`, `label`, `vector`, `point`, `diagTensor`, `Zero`, `pointField` (`x()`, `y()`, `z()`, `component`, `replace`, `vector::X/Y/Z`, `vector::zero/one`), `scalarField`, `vectorField`, `Field<T>`, `tmp<T>`, `word` |
| Field operations | `+ - * /`, `&` (dot), `^` (cross) between fields, values and scalars; `component`, `replace`, `size`, `forAll` |
| Functions | `mag`, `magSqr`, `sqr`, `sqrt`, `pow`, `exp`, `log`, `sin`, `cos`, `tan`, `asin`, `acos`, `atan`, `atan2`, `sinh`, `cosh`, `tanh`, `sign`, `pos`, `neg`, `min`, `max`, `normalised`, `cmptMultiply`, `degToRad`, `radToDeg` |
| Reductions | `sum`, `min`, `max`, `average` (this process); `gSum`, `gMin`, `gMax`, `gAverage` (all processes of a decomposed run) |
| Constants | `constant::mathematical::pi` (and `pi`, `twoPi`), `SMALL`, `VSMALL`, `GREAT`, `VGREAT` |
| Patch | `this->patch()`: `Cf()`, `Sf()`, `nf()`, `magSf()`, `size()`, `name()` |
| Time | `this->db().time()`: `value()`, `timeOutputValue()`, `deltaTValue()`, `deltaT0Value()`, `timeIndex()`, `timeName()` |
| Values | `operator==(field or value)` sets the patch values; `*this` holds the current values; `patchInternalField()` gives the adjacent cell values |
| Mixed | `this->refValue()`, `this->refGrad()`, `this->valueFraction()`, `this->patch().deltaCoeffs()`, `snGrad()` |
| Sources | `mesh_` / `mesh()`: `C()`, `V()`, `nCells()`, `time()`; `cells_` (the selected cells), `V_` (their volume); `eqn.source()` (right-hand side, as OpenFOAM), `eqn.diag()`, `eqn.psi()`; in `codeCorrect`, `field` (the cell values) |
| Output | `Info`, `Pout`, `endl`, `nl` |
| Function objects | `mesh()`: `C()` (a `volVectorField`, boundary values = face centres), `V()`, `Vsc()`, `nCells()`, `boundaryMesh()` (`findPatchID`, `size`, `[i].name()/type()/size()`), `boundary()[i]` (`Cf()`, `Sf()`, `magSf()`, `nf()`), `lookupObject<volScalarField / volVectorField>(name)`, `foundObject`, `findObject`, `getObjectPtr`, `cellZones()` (a `cellZoneMesh`: `size()`, `empty()`, `findZoneID`, `names()`, range-for over `cellZone`s, each a `labelList` of cells with `name()` and `index()`), `time()` (also `timeToUserTime`, `userTimeToTime`, `endTimeValue()`, and `setDeltaT` through `const_cast`); `time_`, `name()`; codeRead's `dict` (`get`, `getOrDefault`, `lookupOrDefault`, `readIfPresent`, `found` for scalar, label, word, Switch and vector entries) |
| Volume fields | `volScalarField`, `volVectorField`: `primitiveField()`, `primitiveFieldRef()`, `boundaryField()[patchi]`, `boundaryFieldRef()[patchi]`, `name()`, `dimensions()`, `weightedAverage(weights)` (prints as `weightedAverage(<name>) [dimensions] value`), `write()`; constructed as a renamed copy (`IOobject("name", ...), field`), uniform (`IOobject(...), mesh(), dimensionedScalar("name", dimVelocity, 0)`) or from dimensions and a patch type (`IOobject(...), mesh, dimless, zeroGradientFvPatchField<scalar>::typeName`; `calculated` too); `store()` hands a new field to the run: later calls find it with `getObjectPtr`/`lookupObject`, the function objects after this one (surfaces, probes, ...) sample it, and `correctBoundaryConditions()` evaluates its patches; `UIndirectList<T>(field, cells) = value`; `dimensioned<T>`, `dimless`, `dimLength`, `dimVelocity`, `dimPressure` and other common dimension sets; whole-field algebra (`+ - * / & ^`, unary minus, `mag`, `magSqr`, `sqr`, `sqrt`, `pow`, `exp`, `log`, trigonometric functions, `sign`, `pos`, `neg`, `normalised`) between volume fields, values and `dimensioned` values, with boundary values and dimensions carried along (`UA = uInf*(dimensionedVector(vector(1,0,0)) - pow(radius/magCentres, 2)*cs2theta)`); assignment `=` keeps the field's name; a looked-up field of the run is writable: change its cells through `primitiveFieldRef()`, then `correctBoundaryConditions()` evaluates its own boundary conditions and `write()` writes it with them, and the solver continues with the new values |
| Dictionaries | `dict.get<T>`, `getOrDefault`, `lookupOrDefault`, `readIfPresent`, `readEntry`, `found`, `isDict`, `optionalSubDict`, `subDict`, `subOrEmptyDict` (scalars, vectors, switches, words, `wordRe`, `wordRes`); `this->codeContext()` (the `codeContext` sub-dictionary). Entries of sub-dictionaries are data for the code: they are not reported as unread |
| Names | `wordRe` (quoted entries are regular expressions), `wordRes` (`match`), `mesh().cellZones().selection(wordRes or word)` (the cells of the matching zones, in order) |
| New fields | `volScalarField::New(name, mesh(), dimensioned value or dimensions, patchType)` / `volVectorField::New(...)` (a `tmp`), `fvPatchField<T>::zeroGradientType()` / `calculatedType()`; `dimensioned<T>(dims, value)` and `dimensioned<T>(dims, Zero)`; `write()` of a zeroGradient field writes zeroGradient patches evaluated from the cells |
| Function-object log | `Log << ...` (as `Info` while the object's `log` is on) |
| IOFields | function objects: `scalarIOField`, `vectorIOField`, `tensorIOField` made from an `IOobject` and a field, `write()` writes `<instance>/<name>` (writeFormat and writePrecision of controlDict; an ASCII list of equal values as OpenFOAM's `N{value}`), as OpenFOAM 13's mesh/refineMesh/sector makes its `fieldBased` directions |
| Tensors | `tensor` (`xx()`...`zz()`, `T()`, `tensor::I`), `symmTensor` (`symm`, `twoSymm`), `sphericalTensor` and `I`; outer product `vector*vector`, `sqr(vector)`, `tensor & vector`, `vector & tensor`, `tr`, `mag`/`magSqr` (OpenFOAM's order of terms), as values, fields and volume fields |
| Gradients | function objects: `fvc::grad(field)` of a `volScalarField` or `volVectorField` of the run (include `fvcGrad.H`): the run computes it from the field's values in the run with fvSchemes' `grad(<name>)` scheme, boundary values corrected by the patch normal gradient, as OpenFOAM; changes the code made to its copy are not seen. `volScalarField::New(name, field)->write()` writes a result (OpenFOAM 13's mixerSRF `strainRate`) |
| Files and lists | `OFstream` (a file written as the code streams into it; scalars at controlDict's writePrecision, as OpenFOAM), `autoPtr`, `PtrList`, `wordList`, `scalarList`, `fileName` with `/`, `mkDir`, `isDir`, `isFile`; `mesh().time().globalPath()` (the case directory), `time().name()`; `Pstream::master()`, `reduce(x, sumOp<scalar>())` |
| Faces | function objects: `mesh().faceZones()` (by name or index: the zone's face labels and `flipMap()`), `mesh().magSf()`, `fvc::interpolate(field)` of a `volScalarField` of the run (linear), `lookupObject<surfaceScalarField>` of a face flux of the run (`phi`, OpenFOAM 13's `alphaPhi.<phase>` in incompressibleVoF), `slicedSurfaceScalarField(..., field, false).splice()` (all faces in OpenFOAM's numbering), `boundaryField()[patchi]` of such a face field (the patch's faces, as `-gSum(phi.boundaryField()[patchi])` for the inflow), `lookupObject<uniformDimensionedVectorField>("g")`, `fvc::domainIntegrate`; a `uniformDimensionedScalarField(IOobject(name, mesh().time().constant(), mesh().thisDb()), dims, value)` made with `new` and `store()`d, found again with `io.db().lookupObjectRef`, `getObjectPtr` or `foundObject` (on `thisDb()` or `mesh()`) and printed with `Info` as v2412 (v2412's mesh/blockMesh/pipe `relaxationFactor` runs as written); OpenFOAM 13's parshallFlume `flumeMonitor` runs as written |
| OpenFOAM 13 | `$name` of the function object's dictionary in the code (as OpenFOAM 13: the exact value in `codeRead`, read back from 6-digit text elsewhere); `#include "constants.H"` (and `physicoChemicalConstants.H`, `thermodynamicConstants.H`, `standardConstants.H`) with the values the run uses; `codeFields`; `codeOptions` made of `-I` flags only is accepted silently |
| Errors | `FatalErrorInFunction << ... << exit(FatalError)` stops the run with the message; `WarningInFunction` |
| Headers | `codeInclude` may name common OpenFOAM headers (`fvCFD.H`, `volFields.H`, `surfaceFields.H`, `pointField.H`, `fvMesh.H`, ...): they map to the interface above |

Not available: other fields in conditions and sources (`lookupObject`,
`lookupPatchField`), the mesh beyond the patch (conditions) or beyond cell
centres and volumes (sources), surface fields, fvc/fvm operators, the
matrix off-diagonal and boundary coefficients, `codeOptions` and
`codeLibs` (reported as ignored notices: VelaCFD does not link OpenFOAM
libraries), and code kept in `system/codeDict` instead of the condition
(refused).

`codedFixedValue` also works as a point condition of the Laplacian mesh-motion
solvers (`pointDisplacement`, `pointDisplacementy`, ...): the code sees the
time, `this->patch().Cf()` as the patch points and sets the values with
`operator==` (XiDyMFoam oscillatingCylinder, validated in
`tests/combustion/xi_validation.sh`).

A coded motion solver (OpenFOAM v2412's `motionSolver coded`, in
`constant/dynamicMeshDict` with `name`, `code`, `codeInclude` and
`localCode`) gives the new mesh points: `code` is the body of
`curPoints()` and returns a `tmp<pointField>`, with `points0()` (the
initial points), `mesh().time()` and `mesh().points()` (the current ones).
`boundBox(points, doReduce)` (`min()`, `max()`, `span()`, `centre()`,
`mag()`) and `tmp<T>::New(...)` are available for it. It runs in
`moveDynamicMesh` and the solvers that move a mesh with a motion solver
(the v2412 twistingColumn tutorial matches v2412 to the last bit; gate
v2412CodedMotion, `tests/solvers/v2412_coded_motion_validation.sh`). As
in v2412, such a case needs no time directory: the run starts from
controlDict's `startTime`.

`vela -postProcess -dict <file>` runs the `functions` of another file
instead of controlDict's, as OpenFOAM's `-postProcess -dict` (tutorials
such as rutlandVortex2D initialise their fields this way).

## Validation

`tests/coded/openfoam_validation.sh` compares eleven cases with OpenFOAM
v1912. The Ubuntu OpenFOAM package cannot compile coded conditions, so the
OpenFOAM runs get the same values another way:

- `profile` (simpleFoam): a vector inlet profile built from `Cf`, with
  `gMin`/`gMax`, `localCode` and `codeInclude`, plus a scalar outlet
  pressure profile. OpenFOAM gets the same values as nonuniform `fixedValue`
  lists computed from its own face centres.
- `timeVary` (pimpleFoam): an inlet velocity that is a sine of the time.
  OpenFOAM uses `uniformFixedValue` with a `sine` Function1.
- `mixed` (simpleFoam): a `codedMixed` outlet velocity whose parameters
  depend on `Cf`. OpenFOAM uses `mixed` with the same parameters as lists.
- `source` (simpleFoam): a `vectorCodedSource` with an explicit force and
  sink in one box of cells and an implicit (diagonal) term in another.
  OpenFOAM uses `vectorSemiImplicitSource` on cellZones of the same cells
  (it treats a negative `Sp` explicitly, which the code reproduces).

- `foFields` (pimpleFoam): a coded function object with `codeData`,
  `codeRead`, `codeExecute`, `codeWrite` and `codeEnd` writing 2 p and |U|
  (cells and boundary) from looked-up fields. OpenFOAM uses its `add`
  (p + p) and `mag` function objects. The log must show one execute per
  time step and the end call.
- `foDeltaT` (pimpleFoam): a coded `codeExecute` that halves the time step
  from t = 0.01 with `setDeltaT`. OpenFOAM runs to 0.01 and is restarted
  there with the smaller step.
- `cylinder` and `rutland`: the coded function objects of the v1912
  tutorials potentialFoam cylinder (`codeEnd`: the analytic solution `UA`
  and the error field) and rhoPimpleAdiabaticFoam rutlandVortex2D
  (`system/preProcess` run with `-postProcess -dict`: overwrites U, p and T),
  unchanged. `check_tutorial_code.py` evaluates the same formulas from
  OpenFOAM's cell centres.
- `angledDuct`: the `cellZoneID` function object of the rhoPorousSimpleFoam
  angledDuct/implicit tutorial, unchanged (a stored zeroGradient field of
  the cell-zone indices), sampled by the tutorial's cuttingPlane. OpenFOAM
  reads the same field made by `setFields` (`zoneToCell`); the planes agree.
- `codeStream`: the tutorials' blockMeshDicts of potentialFoam cylinder
  (vertices) and simpleFoam bump2D (two 100-point splines), unchanged, meshed
  by `vela blockMesh`; OpenFOAM's blockMesh meshes them with the code's output
  written in (`expand_code_stream.py`, at writePrecision): identical points.
  A dictionary checks `$variables` in the code and keyword-level output.

`tests/coded/function1_validation.sh` checks coded `Function1` and
`PatchFunction1` entries against OpenFOAM 13 and v2412 (both compile them),
with stored references: an OpenFOAM 13 channel with the pitzDailyPulse
inlet and a coded scalar outlet pressure, and a v2412 pimpleFoam channel
with a coded `volumetricFlowRate` and a coded moving wall built from the
face centres and a table `Function1` of its dictionary, and a v2412
rhoSimpleFoam heated box whose roof `h` is coded on its own wall
temperature. Must-fail controls
change one constant by 0.1%; with `VELA_ALLOW_SYSTEM_OPERATIONS=0` all
cases are refused before anything is compiled.

All agree to about 1e-12 relative. Each case has a must-fail control that
changes one constant in the code by 0.1%, and a last check gives code that
uses `volScalarField` and expects a clear compilation error.
