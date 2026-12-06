- Changelog entries are now fragments in `changelog.d/` (one file per PR),
  folded into `CHANGELOG.md` at release time by `ci/changelog/collect.py`, so
  parallel PRs no longer conflict on the changelog.
