# Contributing to VelaCFD

Thanks for your interest in VelaCFD, a GPU-native (CUDA) finite-volume CFD solver
that reads and writes OpenFOAM case directories. This guide explains how to
report problems, propose changes, and get a pull request merged.

## Before you start

- **License.** VelaCFD is source-available under the
  [PolyForm Noncommercial License 1.0.0](LICENSE.md). Commercial use requires
  written approval from the project owner (see [COMMERCIAL.md](COMMERCIAL.md)).
  Please read the [Contribution licensing](#contribution-licensing) section below
  before opening a pull request.
- **Code of Conduct.** Everyone taking part is expected to follow our
  [Code of Conduct](CODE_OF_CONDUCT.md).
- **Security issues** must not be filed as public issues. See [SECURITY.md](SECURITY.md).

## Ways to contribute

- **Report a bug** with the *Bug report* issue form. Include the case (or a
  minimal one), the exact command, GPU model, driver and CUDA version.
- **Report an OpenFOAM compatibility gap** with the *OpenFOAM compatibility*
  form: a dictionary keyword, boundary condition, scheme or utility that
  OpenFOAM accepts but VelaCFD does not.
- **Propose a feature** with the *Feature request* form. For anything large
  (a new solver, turbulence model, linear-solver backend), please open an issue
  to agree on the design before writing code.
- **Improve the docs**: typo fixes and clarifications are always welcome.

## Development setup

Requirements, build options and test commands live in the [README](README.md)
and [docs/architecture.md](docs/architecture.md). In short:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

A CPU-only build is supported for development and CI; GPU kernels are
exercised on dedicated GPU runners.

## Workflow

1. Fork the repository (external contributors) or create a branch from `main`.
   Branch names: `feat/<topic>`, `fix/<topic>`, `docs/<topic>`, `perf/<topic>`.
2. Keep each pull request focused on one change. Smaller PRs are reviewed faster.
3. Add or update tests. Numerical changes should include a regression or
   validation case (for example against an OpenFOAM tutorial result). An
   OpenFOAM comparison is added as a `[[gate]]` entry in
   `ci/openfoam-gates/gates.toml`, not as a new step in the CI workflow; its
   stored reference files go under `tests/<area>/data/<gate>/`.
4. Run the formatter and the test suite locally.
5. Open a pull request using the template, link the issue it closes, and fill
   in the checklist.
6. A maintainer reviews it. `main` is protected: PRs need passing CI and an
   approving review, and are merged with **squash merge**.

## Commit and PR title convention

We use [Conventional Commits](https://www.conventionalcommits.org/). Because
PRs are squash-merged, the **PR title** becomes the commit on `main` and feeds
the changelog, so it must follow the format (checked by CI):

```
<type>(<optional scope>): <short summary in imperative mood>
```

| Type       | Use for                                             |
|------------|-----------------------------------------------------|
| `feat`     | A new feature or capability                         |
| `fix`      | A bug fix                                           |
| `perf`     | A performance improvement                           |
| `refactor` | A code change that neither fixes a bug nor adds a feature |
| `docs`     | Documentation only                                  |
| `test`     | Adding or fixing tests or validation cases          |
| `build`    | CMake, dependencies, packaging                      |
| `ci`       | CI configuration                                    |
| `chore`    | Other maintenance                                   |

Common scopes: `io`, `mesh`, `numerics`, `linalg`, `solvers`, `turbulence`,
`bc`, `cuda`, `build`, `ci`, `docs`.

Breaking changes (including anything that changes how an OpenFOAM case is
interpreted) add `!` after the type, e.g. `feat(io)!: ...`, and describe the
impact in the PR body under **Breaking changes**.

Examples:

```
feat(io): read polyMesh boundary file with inGroups entries
fix(linalg): correct PCG residual normalisation to match OpenFOAM
perf(numerics): fuse face-flux and divergence kernels
```

## Coding guidelines

- **Language:** C++17 and CUDA. Follow the existing style; formatting is
  enforced with `clang-format` using the repository's `.clang-format`.
- **GPU first:** data lives on the device. Avoid host-device round trips
  inside time-step or iteration loops; document any that are unavoidable.
- **Precision:** double precision is the default for solver fields. Mixed
  precision must be opt-in and validated.
- **OpenFOAM compatibility:** keep dictionary keywords, file formats and
  default values identical to OpenFOAM unless there is a documented reason.
  Note any deliberate difference in `docs/`.
- **Naming:** do not use "Foam" in product, binary or module names
  (OpenFOAM is a registered trademark of OpenCFD Ltd). Referring to OpenFOAM
  and its file formats for compatibility is fine.
- **Tests:** unit tests for kernels and utilities; validation cases for
  solvers and models, with tolerances stated in the test.

## Changelog

User-visible changes go in [CHANGELOG.md](CHANGELOG.md), following
[Keep a Changelog](https://keepachangelog.com/), but PRs don't edit that file
directly: add a fragment `changelog.d/<topic>.<section>.md` (section `added`,
`changed`, `deprecated`, `removed`, `fixed`, `security` or `performance`)
holding your Markdown bullets. Parallel PRs then never conflict on the
changelog; the release PR folds the fragments in. See
[changelog.d/README.md](changelog.d/README.md).

## Releases

VelaCFD follows [Semantic Versioning](https://semver.org/). While the version
is `0.x`, minor versions may contain breaking changes. Releases are tagged
`vX.Y.Z` on `main` and published as GitHub Releases with notes drawn from the
changelog.

## Contribution licensing

VelaCFD is offered under a noncommercial license, and the owner also grants
separate commercial licenses. To keep that possible, by submitting a
contribution (code, documentation, or other material) you agree that:

1. You have the right to submit it, and it is your original work or properly
   attributed third-party work under a compatible license.
2. Your contribution is licensed to everyone under the project's license
   ([PolyForm Noncommercial 1.0.0](LICENSE.md)).
3. You also grant the project owner, Omar Zaki, a perpetual, worldwide,
   non-exclusive, royalty-free, irrevocable license to use, modify, sublicense
   and distribute your contribution under other license terms, including
   commercial licenses.

Please sign off your commits (`git commit -s`) to confirm this; the sign-off
adds a `Signed-off-by:` line with your name and email.

## Questions

See [SUPPORT.md](SUPPORT.md).
