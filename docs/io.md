# OpenFOAM case I/O (`include/vela/io`)

VelaCFD reads and writes OpenFOAM case directories directly, so an existing
case runs without conversion and results open in ParaView or OpenFOAM's own
utilities. Everything here is host-only C++17 in namespace `vela::io`.

| Header | Contents |
|---|---|
| `lexer.hpp`, `token.hpp` | Tokenizer for ASCII and binary files; bulk `List<T>` reading |
| `dictionary.hpp`, `values.hpp` | `Dictionary` / `Entry`, typed `get<T>()`, dimensions |
| `parser.hpp` | Dictionary files: headers, directives, `$variables`, `.gz` |
| `mesh_io.hpp` | `constant/polyMesh` ⇄ `vela::PolyMesh`, zones |
| `field_io.hpp` | Field files (`0/U`, `0.5/p`, `phi`) ⇄ `FieldData` |
| `case.hpp` | `controlDict`, `fvSchemes`, `fvSolution`, `constant/`, time directories, `Case` |
| `writer.hpp` | Headers, ASCII/binary lists, compressed output |

## Typical use

```cpp
#include "vela/io/case.hpp"

vela::io::Case c("pitzDaily");
const vela::PolyMesh& mesh = c.readMesh();               // validated topology
auto start = vela::io::startTimeDir(c.dir(), c.control()); // honours startFrom
vela::io::FieldData U = c.readField("U", start.name);
std::vector<double> Ui = U.internalValues(mesh.nCells);  // xyz interleaved
for (std::size_t i = 0; i < U.patches.size(); ++i) {
    const auto& bc = U.patches[i];                       // resolved per mesh patch
    // bc.type, bc.dict (all parameters), U.patchValues(i, size)
}
double nu = vela::io::readTransportProperties(c.dir()).nu;
const auto& divU = vela::io::schemeFor(c.fvSchemes(), "divSchemes", "div(phi,U)");
const auto& pSolver = vela::io::solverDict(c.fvSolution(), "p");

c.writeTime(t, {&U, &p}, timeIndex, deltaT);  // uses controlDict writeFormat etc.
c.purgeOldTimes();                            // purgeWrite
c.writeParaViewStub();                        // <case>.foam for ParaView
```

## What the parser supports

- `FoamFile` headers, `format ascii|binary`, `arch "LSB;label=32|64;scalar=32|64"`.
- `//` and `/* */` comments; words with balanced parentheses (`div(phi,U)`).
- Sub-dictionaries; regex keywords (`".*"`, `"(U|k|epsilon)Final"`), matched
  as whole strings after exact keywords, most recent first, as in OpenFOAM.
- `$var` / `${var}` expansion with both scoping spellings: `$a.b`, `$:a`,
  `$..a` (OpenFOAM.com) and `$a/b`, `$!a`, `$../a` (OpenFOAM.org);
  `$dict;` merges a dictionary, `key $dict;` copies one; `$FOAM_CASE` and
  environment variables; `$<file>!<keyword>` (OpenFOAM 13) reads a value
  from another dictionary file, relative to the one being read.
- `#include`, `#includeIfPresent`, `#sinclude` (with `$FOAM_CASE`, `<case>`,
  `<system>`, `<constant>`), `#includeEtc` (searches `$FOAM_ETC` and
  `$WM_PROJECT_DIR/etc`, then Vela's built-in copies of the etc files
  tutorials include, so a case reads the same without an OpenFOAM
  installation: `caseDicts/setConstraintTypes`, and for OpenFOAM.com cases
  `caseDicts/meshQualityDict`, `caseDicts/foamyHexMeshDict`,
  `mesh/generation/snappyHexMeshDict.cfg` and
  `meshQualityDict.cfg`, `profiling/parallel.cfg` and the
  `postProcessing` files `solverInfo.cfg`, `residuals.cfg`, `probes.cfg`,
  `sampleDict.cfg`, `graph.cfg`, `streamlines.cfg`, `scalarTransport.cfg`
  and `runTimePostPro.cfg`),
  `#remove`, `#inputMode merge|overwrite|protect|error`, `#neg` (OpenFOAM
  Foundation: the negated number or `$variable` that follows).
- `#includeFunc` (OpenFOAM.com) reads the template from `system/`, then
  `$FOAM_ETC` or `$WM_PROJECT_DIR/etc/caseDicts/postProcessing`, then
  Vela's built-in templates (Q, MachNo, mag, components, writeCellCentres,
  wallShearStress, solverInfo, residuals, probes, singleGraph, streamlines,
  scalarTransport). A template found nowhere stops the read, as in OpenFOAM
  ("Cannot find functionObject file", then a fatal error);
  `#includeFuncIfPresent` skips it. `#calc` is rejected with a message
  asking for a literal value.
- `#codeStream { codeInclude ...; localCode ...; code ...; }` compiles its
  code (with `$var` / `${var}` expanded, scalars at the stream precision)
  against VelaCFD's OpenFOAM-style interface (docs/coded.md), runs it, and
  reads what it writes to `os`: inside an entry as the entry's value (up to
  the first `;`), at keyword level as entries. Scalars are written at the
  stream precision (controlDict's `writePrecision` where the case's Time
  sets it, as blockMesh), lists as OpenFOAM writes them. The library goes to
  `<case>/dynamicCode/codeStream_<hash>`.
- `#eval{ ... }`, `#eval "..."` and `#eval #{ ... #}` evaluate a scalar
  expression: `+ - * / % ^`, parentheses, `$var` / `${var}` substitution and
  the functions `sin cos tan asin acos atan atan2 sinh cosh tanh sqrt cbrt exp
  log log10 pow hypot mag abs sign floor ceil round min max degToRad radToDeg
  pi()`. As in OpenFOAM, a `$var` holding a scalar enters the expression
  written at the stream precision (controlDict's `writePrecision` for
  `vela blockMesh`, 6 elsewhere), so `#eval{ -1*$y }` can differ from `-$y`
  in the seventh digit; in a case with a v2412 banner, at 16 digits as v2412
  does. Vector and field expressions are not supported.
- OpenFOAM v2412 forms: `${{ expr }}` (an inline `#eval`), `${name:-word}`
  and `${name:+word}` (a default or alternative value), `-$var` (the
  negated number), and `#if`, `#ifeq a b`, `#elif`, `#else`, `#endif` (a
  number is true above 0.5 in magnitude, a label when not 0, a word by
  OpenFOAM's switch names).
- Gzip-compressed files: `points.gz` is read when `points` is absent
  (needs zlib at build time, which CMake picks up automatically).
- Dimensions as exponents (`[0 2 -1 0 0 0 0]`) or units (`[m^2/s]`).

Errors are `vela::io::ParseError` with `file:line` and the entry path, for
example `0/U: boundaryField/outlet/value has 6 values but the patch has 3 faces`.

## Mesh

`readPolyMesh` reads `points`, `faces` (`faceList` or `faceCompactList`),
`owner`, `neighbour` (also the old layout padded with `-1`) and `boundary`,
ASCII or binary, plain or gzip, and `cellZones` / `faceZones` / `pointZones`
when present. The result is a `vela::PolyMesh`: CSR face-vertex arrays and
flat `owner`/`neighbour` arrays, in the internal-faces-first order that
`FvMesh` uploads to the GPU. Internal faces must be sorted by owner; within
one owner the neighbours may come in any order, as OpenFOAM accepts
(checkMesh only reports such faces; the driftFluxFoam tank3D tutorial mesh
has them). Labels are checked
to fit in 32 bits. `MeshExtras` keeps patch groups (`inGroups`), extra patch
entries (`neighbourPatch`, `transform`, ...) and zones, and is written back
unchanged by `writePolyMesh`.

## Fields and boundary conditions

`FieldData` is a solver-agnostic host representation: doubles,
component-interleaved, uniform values kept as one tuple. Each mesh patch gets
a `PatchFieldData` resolved the way OpenFOAM does it: exact patch name, then
patch groups (`inGroups`, and the patch type for constraint patches such as
`empty`, `cyclic`, `symmetryPlane`, `wedge`), then regex keys. The full entry
is kept in `dict`, so any boundary condition can read its own parameters,
for example `readPatchEntry(bc.dict, "inletValue", 3, patchSize)`.

## Writing

`WriteOptions{binary, precision, compress}` mirrors `writeFormat`,
`writePrecision` and `writeCompression`; `ControlDict::writeOptions()` builds
it from the case. Precision 0 writes the shortest decimal that reads back
bit-exactly. Binary files are written as `label=32;scalar=64`. The
FoamFile header follows the case's OpenFOAM: v1912 writes `arch` only in
binary files, after `class`; v2412 (a case whose controlDict banner says
v2412) always, with the `note` before `class`; OpenFOAM 13 neither
`version` nor `arch`. Mesh lists are laid out as `UList::writeList` lays
them out (two or more equal values as `N{v}`, up to 10 on one line, longer
and binary lists after a blank line). ASCII meshes
use `faceList` and binary meshes `faceCompactList`, like OpenFOAM (ParaView's
reader only accepts `faceCompactList` in binary). Each time directory also
gets `uniform/time` so OpenFOAM and VelaCFD can restart from it.

Restarts with a `backward` time scheme follow OpenFOAM v1912. A field that
has a `<name>_0` file in the start time (and `phi_0` for the flux) starts
with that old level, and the first step uses backward weights with the
`deltaT0` from `uniform/time`. Without the `_0` files the old-old level is a
copy of the old one, which is still a backward step and not plain Euler, as
in v1912 (its backward scheme only falls back to Euler on a run's first time
step). The solvers write the same `_0` files v1912 writes (U, phi, the
turbulence fields with backward ddt, and p, rho and p_rgh in the compressible
and buoyant solvers), so either code can restart from the other's output.
`tests/solvers/restart_validation.sh` checks this on pimpleFoam (laminar and
kEpsilon), rhoPimpleFoam, buoyantPimpleFoam and buoyantBoussinesqPimpleFoam.
twoPhaseEulerFoam, reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam
(single-component phases) and multiphaseEulerFoam accept Euler and
Crank-Nicolson ddt; their Crank-Nicolson files are listed below.

Restarts with a `CrankNicolson` time scheme follow v1912 too. Besides the
`_0` files, the scheme keeps its off-centred time derivative of each term in
a `ddt0(...)` field, written from the step that creates it: `ddt0(U)`,
`ddt0(k)` and the flux correction's `ddtCorrDdt0(U)` and `ddtCorrDdt0(phi)` in
pimpleFoam and buoyantBoussinesqPimpleFoam; `ddt0(rho,U)`, `ddt0(rho,h)`,
`ddt0(rho,K)`, `ddt0(rho)`, `ddt0(p)` and `ddtCorrDdt0(rho,U)` in
rhoPimpleFoam; `ddt0(rho,U)` in interFoam (whose alpha equation restarts from
`alphaPhi0.<phase>`). A `ddt0` field read on a restart is off-centred from
the first step and advanced at its first use in it, as v1912's read
`DDt0Field` (without the file the scheme starts afresh: coefficient 1 and a
zero derivative). rhoPimpleFoam's `dpdt` at the start is `fvc::ddt(p)` with
the read `ddt0(p)`, not advanced in the start step. Boundary values of the
`ddt0` fields that no term uses are written as zero. v1912's Crank-Nicolson
restart is not always identical to its uninterrupted run (pimpleFoam
restarted at its second step: `phi_0` is first written at the third), so the
gate compares both codes' restarts with each other. buoyantPimpleFoam adds
`ddt0(p_rgh)` (its pressure equation). On a moving mesh v1912 also writes the mesh's
`V0` (read back as both `V0` and `V00`), `Uf_0`, `meshPhiCN_0` and
`ddtCorrDdt0(Uf)` (in place of `phi_0` and `ddtCorrDdt0(phi)`), and so does
VelaCFD. twoPhaseEulerFoam writes a `ddt0(...)` field per term
(`ddt0(alpha.<phase>,thermo:rho.<phase>,U.<phase>)`, `ddt0(U.<phase>)`,
`ddt0(p_rgh)`, `ddt0(p)`, ...) and `alpha.<phase>_0`, `U.<phase>_0`,
`p_rgh_0` and `p_0`, from the steps v1912 writes them. Its phase fluxes
`phi.<phase>` are written `oriented` with the phase model's patch types
(fixedValue where U is fixed), which v1912 reads back on any restart.
reactingTwoPhaseEulerFoam writes the same set plus `ddt0(alpha.<phase>)` of
each phase's pressure work, with `p_0` from the second step (its `dpdt` is
first evaluated at the set-up, so `ddt0(p)` read on a restart gives the
set-up `dpdt` too); reactingMultiphaseEulerFoam writes the same files as
reactingTwoPhaseEulerFoam. Multi-component phases add `<specie>.<phase>_0`
and, per solved specie, `ddt0(alpha.<phase>,thermo:rho.<phase>,<specie>.<phase>)`
and `ddt0((residualAlpha*thermo:rho.<phase>),<specie>.<phase>)`. multiphaseEulerFoam writes `ddt0(alpha.<phase>,U.<phase>)`,
`ddt0(U.<phase>)`, `ddtCorrDdt0(U.<phase>)` and `ddtCorrDdt0(phi.<phase>)`,
with `U.<phase>_0` (from the first step), `alpha.<phase>_0` (from the
second) and `phi.<phase>_0` (from the third); its phase fluxes are written
the same way. The same script covers the Crank-Nicolson cases (channel
laminar and kEpsilon, sineWaveDamping, hotRoom buoyant and Boussinesq,
damBreak, damBreak on a stretching mesh, the floatingObject tutorial and the
twoPhaseEulerFoam, reactingTwoPhaseEulerFoam, reactingMultiphaseEulerFoam
and multiphaseEulerFoam bubble columns); it also compares
the uninterrupted runs of both codes.

A restarted interFoam on a moving mesh evaluates the patches that fix U at
the start (its initial `CorrectPhi`), when the old points are the current
ones: `movingWallVelocity` then holds only the mesh flux's normal velocity,
and the first step's body forces (`sixDoFRigidBodyMotion`) see those values.
VelaCFD does the same.

## Compatibility testing

Unit tests (`tests/io/`) cover the parser, mesh and field round trips, and a
synthetic case. `tests/io/openfoam_compat.sh` runs against a real OpenFOAM
installation (CI's OpenFOAM gate jobs use Ubuntu's
`openfoam` package; see `ci/openfoam-gates/gates.toml`): it generates the cavity and pitzDaily tutorials with
OpenFOAM's own tools in ASCII and binary, checks that VelaCFD reads them
(and that ASCII and binary versions agree), rewrites every case in ASCII,
binary and compressed binary, and then checks the rewritten cases with
OpenFOAM's `checkMesh`, with solver restarts (icoFoam, simpleFoam) whose
residual history must match restarts from OpenFOAM's own files, and with
`vtkOpenFOAMReader`, the reader ParaView uses. The tutorial files are not
stored in this repository because they are GPL-licensed.

Performance on a 1M-cell hex mesh (one CPU core, Release build): binary
mesh read 0.3 s, binary `volVectorField` read 0.04 s; ASCII mesh read 1.0 s.
