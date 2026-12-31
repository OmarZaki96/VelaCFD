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
  - `OpenFOAM case compatibility`: a summary job that passes only when the
    gates build, every `OpenFOAM gates (<shard>)` job and the standalone
    gate jobs (adjoint, particle collisions, DPM/MPPIC) passed, so shards
    can be added or renamed (in `ci/openfoam-gates/gates.toml` and the
    `openfoam-gates` matrix) without touching branch protection
- Linear history and conversation resolution required.
- Force pushes and branch deletion blocked. Admins may bypass in emergencies.

Renaming a CI job changes its check name: update the required checks in the
same PR's follow-up, or PRs will wait forever on a check that never reports.

## Keeping notifications quiet

Automation pushes and opens PRs under the owner's account, so every CI run
can produce an email. To keep volume low:

- Batch related changes into one commit and one push. Avoid chains of small
  pushes to a PR branch, since each push reruns about 24 CI jobs.
- Don't re-request reviews, re-assign, or post status comments on PRs. Status
  belongs in the project thread, not on GitHub.
- Re-run a failed job at most once.
- Dependabot opens one grouped PR per month.
- GPU runs (label-gated) only when needed.

Recommended personal settings (github.com/settings/notifications):
GitHub Actions → "Only notify for failed workflows", delivered on the web only;
Dependabot alerts → weekly email digest.

## Security

- Dependabot alerts and security updates enabled; Dependabot version updates
  for GitHub Actions via `.github/dependabot.yml`.
- Private vulnerability reporting enabled (repository public since 2026-12-03).
- Secret scanning and push protection enabled.

## Workflows that use secrets

Only `gpu-tests.yml` and `gpu-reaper.yml` use a secret (`PACKET_API_KEY`), and
both spend money on packet.ai. Neither can be started by outside users:

- `gpu-tests.yml` triggers on `pull_request` (fork PRs receive no secrets) and
  its jobs additionally require the PR head to be in this repository and a
  `gpu-*` label, which only users with write access can add.
- `workflow_dispatch` and `schedule` require write access.
- Fork PR workflows require maintainer approval for all outside contributors
  (Settings → Actions → General).
- No workflow uses `pull_request_target` (GitHub blocks it on public
  repositories by default). `labeler.yml` and `pr-title.yml` use
  `pull_request`; the labeler skips fork PRs, which get a read-only token.

Workflow logs are public: never print account details, wallet balances, pod
addresses or keys.

## Before making the repository public

- [x] Enable private vulnerability reporting.
- [ ] Enable GitHub Discussions (Q&A, Ideas, Show and tell) and update `SUPPORT.md`.
- [ ] Add a social preview image.
- [ ] Confirm `LICENSE.md` and `COMMERCIAL.md` are final.
- [x] Make sure no secrets or private data exist in history (pattern scan of all 41 commits, 2026-12-03).
