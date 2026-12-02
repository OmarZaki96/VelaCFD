# Security Policy

## Supported versions

VelaCFD is pre-1.0. Security fixes are made on `main` and included in the next
release. Only the latest release receives fixes.

| Version | Supported |
|---------|-----------|
| latest `0.x` release | Yes |
| older releases       | No  |

## Reporting a vulnerability

Please **do not** report security vulnerabilities through public issues, pull
requests or discussions.

Report them privately through GitHub:
**Security → Report a vulnerability** on this repository
(GitHub private vulnerability reporting).

Please include:

- a description of the issue and its impact,
- the affected version or commit,
- steps or a case directory that reproduces it,
- any suggested fix.

You can expect an acknowledgement within 7 days. We will keep you informed while
we investigate, and credit you in the release notes unless you prefer otherwise.

## Scope

VelaCFD parses OpenFOAM case files, which may come from untrusted sources.
Examples of in-scope issues: memory-safety bugs (buffer overflows, out-of-bounds
device memory access) triggered by crafted mesh or dictionary files, path
traversal through `#include` directives, and arbitrary code execution through
case files. Note that, like OpenFOAM, VelaCFD may support features such as
`#calc` or coded boundary conditions that compile and run code from a case by
design; running untrusted cases with those features enabled is not a
vulnerability in itself.
