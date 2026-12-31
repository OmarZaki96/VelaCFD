# Releasing VelaCFD

VelaCFD uses [Semantic Versioning](https://semver.org/). Until 1.0, a minor
bump (`0.x.0`) may include breaking changes; patch releases (`0.x.y`) contain
fixes only.

## Checklist

1. Make sure `main` is green and every PR for the milestone is merged or moved
   to the next milestone.
2. Open a release PR titled `chore(release): vX.Y.Z` that:
   - sets `project(VelaCFD VERSION X.Y.Z ...)` in `CMakeLists.txt`;
   - runs `ci/changelog/collect.py`, which folds every `changelog.d/`
     fragment into `## [Unreleased]` and deletes the fragment files (the
     `Release` workflow refuses a tag while fragments are left);
   - renames `## [Unreleased]` in `CHANGELOG.md` to `## [X.Y.Z] - YYYY-MM-DD`,
     adds a `### Highlights` summary at the top of the new section (a few
     bullets grouped by area: solvers, turbulence, multiphase, ...; the
     GitHub Release opens with it), adds a fresh empty `## [Unreleased]`
     above it, and updates the compare
     links at the bottom;
   - regenerates the supported-features matrix with
     `python3 ci/docs/features.py build/vela` (from a build of the release
     commit) so `docs/features.md` matches the release. CI warns on every
     run where the committed page is out of date;
   - brings the front page and roadmap up to the release: the status line
     in `README.md` (version and the v1912 solver and utility counts from
     `docs/features.md`) and its "What it runs" table, and in
     `docs/roadmap.md` a section for the release and its "Where things
     stand" section. Nothing checks these, so they fall behind
     unless the release PR updates them.
3. Merge the release PR (squash).
4. Tag the merge commit and push the tag:

   ```bash
   git switch main && git pull
   git tag -a vX.Y.Z -m "VelaCFD vX.Y.Z"
   git push origin vX.Y.Z
   ```

   Release candidates use `vX.Y.Z-rc.N` and are published as pre-releases.

   Where tags cannot be pushed (for example from a cloud session), run the
   `Release` workflow from `main` instead (Actions > Release > Run workflow,
   with the tag as input). It tags the head of `main` and continues below.
   Between the release PR's merge and this step, hold every other merge
   (turn auto-merge off on the open PRs): a PR merged in between leaves
   `changelog.d/` fragments on `main`, and the workflow refuses to tag.
5. The `Release` workflow checks that the tag matches the CMake version,
   extracts the changelog section, attaches a source tarball with
   `SHA256SUMS`, and publishes the GitHub Release with an auto-generated list
   of merged PRs (grouped by label, see `.github/release.yml`). Its
   `packages` jobs then attach the CPU and CUDA `.deb`/`.tar.gz` packages
   and push the container images, and its `windows` job attaches the
   Windows zip, which `windows-native` runs on a real Windows runner. A
   failed Windows job can be re-run alone with the `windows_only` input.
6. Check that every asset is attached (install the CPU `.deb` and run a
   tutorial with it), close the milestone, open the next one, and turn
   auto-merge back on in small groups.

## Hotfixes

Fix on `main` through a normal PR, then cut a patch release `vX.Y.(Z+1)`.
There are no long-lived release branches before 1.0.

## Labels and milestones

Every PR gets one `type:*` label (drives release-note grouping), one or more
`area:*` labels (applied automatically by path where possible) and a milestone.
Add `breaking-change` for anything that changes public behaviour or how an
OpenFOAM case is interpreted.
