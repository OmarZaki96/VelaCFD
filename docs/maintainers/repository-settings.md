# Repository settings

A record of how the GitHub repository is configured, so it can be
reproduced or audited.

## General

- Merge methods: **squash only**; default squash message = PR title and
  description. Merge commits and rebase merges are disabled.
- Auto-merge allowed; head branches deleted automatically after merge.
- Sign-off required for web-based commits.
- Wiki disabled (documentation lives in `docs/`).

## Branch protection: `main`

- Pull request required before merging (0 approvals while there is a single
  maintainer; raise to 1 when more maintainers join).
- Required status checks (job names from `.github/workflows/ci.yml`):
  - `CPU backend (gcc, double)`, `CPU backend (gcc, single)`
  - `CPU backend (clang, double)`, `CPU backend (clang, single)`
  - `CUDA backend (compile only, CUDA 12.6.3)`, `CUDA backend (compile only, CUDA 12.9.1)`
  - `Conventional Commits` (PR title lint)
- Linear history and conversation resolution required.
- Force pushes and branch deletion blocked. Admins may bypass in emergencies.

Renaming a CI job changes its check name: update the required checks in the
same PR's follow-up, or PRs will wait forever on a check that never reports.

## Security

- Dependabot alerts and security updates enabled; Dependabot version updates
  for GitHub Actions via `.github/dependabot.yml`.
- Private vulnerability reporting: enable when the repository becomes public
  (not available for private repositories).

## Before making the repository public

- [ ] Enable private vulnerability reporting.
- [ ] Enable GitHub Discussions (Q&A, Ideas, Show and tell) and update `SUPPORT.md`.
- [ ] Add a social preview image.
- [ ] Confirm `LICENSE.md` and `COMMERCIAL.md` are final.
- [ ] Make sure no secrets or private data exist in history.
