# Coded conditions and sources

VelaCFD runs the coded boundary conditions `codedFixedValue` and
`codedMixed`, and the coded fvOptions `scalarCodedSource` and
`vectorCodedSource`, of OpenFOAM cases: the C++ in the case is compiled when
the run starts and run whenever the condition or the source is used.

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

## How it works

- VelaCFD wraps `code` (with `codeInclude` and `localCode`) in a class and
  writes it to `<case>/dynamicCode/<name>/code.C`, next to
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
- Like OpenFOAM's `allowSystemOperations`, coded conditions are allowed by
  default. Set `VELA_ALLOW_SYSTEM_OPERATIONS=0` to refuse cases that contain
  them (`unsupported [coded]`).

## The interface

`vela_coded_api.H` is VelaCFD's own implementation of the parts of the
OpenFOAM interface that boundary-condition code commonly uses. It is not
OpenFOAM: anything not listed here does not compile, and VelaCFD stops with
the compiler's message and the path of the generated source.

| Area | Available |
|---|---|
| Types | `scalar`, `label`, `vector` (`x()`, `y()`, `z()`, `component`, `replace`, `vector::X/Y/Z`, `vector::zero/one`), `scalarField`, `vectorField`, `Field<T>`, `tmp<T>`, `word` |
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

Not available: other fields (`lookupObject`, `lookupPatchField`), the mesh
beyond the patch (conditions) or beyond cell centres and volumes (sources),
the matrix off-diagonal and boundary coefficients, `codeOptions` and
`codeLibs` (reported as ignored notices: VelaCFD does not link OpenFOAM
libraries), and code kept in `system/codeDict` instead of the condition
(refused).

## Validation

`tests/coded/openfoam_validation.sh` compares four cases with OpenFOAM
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

All agree to about 1e-12 relative. Each case has a must-fail control that
changes one constant in the code by 0.1%, and a last check gives code that
uses `volScalarField` and expects a clear compilation error.
