# codedFixedValue

VelaCFD runs the `codedFixedValue` boundary condition of OpenFOAM cases: the
C++ in `code` is compiled when the case starts and run at every update of the
condition.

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

## How it works

- VelaCFD wraps `code` (with `codeInclude` and `localCode`) in a class and
  writes it to `<case>/dynamicCode/<name>/code.C`, next to
  `vela_coded_api.H`, the interface the code compiles against.
- The system C++ compiler compiles it (`VELA_CODED_CXX`, else `CXX`, else
  `c++`, with `-std=c++17 -O2`) into `lib<name>_<hash>.so`. The hash covers
  the source, the interface and the compiler, so an unchanged condition is
  compiled once and reused by later runs. Every process of a decomposed run
  loads the same library.
- At every update of the condition the code runs on the host. It sees the
  patch geometry, the time and the adjacent cell values. The values it
  assigns are copied to the device. Only the patch's values cross between
  host and device, so the cost is small next to a solver iteration.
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
| Output | `Info`, `Pout`, `endl`, `nl` |

Not available: other fields (`lookupObject`, `lookupPatchField`), the mesh
beyond the patch, `codeOptions` and `codeLibs` (reported as ignored notices:
VelaCFD does not link OpenFOAM libraries), `codedMixed`, and code kept in
`system/codeDict` instead of the condition (refused).

## Validation

`tests/coded/openfoam_validation.sh` compares two cases with OpenFOAM v1912.
The Ubuntu OpenFOAM package cannot compile coded conditions, so the
OpenFOAM runs get the same boundary values another way:

- `profile` (simpleFoam): a vector inlet profile built from `Cf`, with
  `gMin`/`gMax`, `localCode` and `codeInclude`, plus a scalar outlet
  pressure profile. OpenFOAM gets the same values as nonuniform `fixedValue`
  lists computed from its own face centres.
- `timeVary` (pimpleFoam): an inlet velocity that is a sine of the time.
  OpenFOAM uses `uniformFixedValue` with a `sine` Function1.

Both agree to about 1e-12 relative. Each case has a must-fail control that
changes one constant in the code by 0.1%, and a last check gives code that
uses `volScalarField` and expects a clear compilation error.
