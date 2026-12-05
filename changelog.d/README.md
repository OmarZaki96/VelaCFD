# Changelog fragments

Don't edit `CHANGELOG.md` in a PR. Add one small file here instead, so parallel
PRs never conflict on the changelog:

    changelog.d/<topic>.<section>.md

- `<topic>` is any unique name, usually your branch or feature
  (`cyclic-ami`, `fix-contact-angle`).
- `<section>` is one of `added`, `changed`, `deprecated`, `removed`, `fixed`,
  `security` or `performance`.
- The content is one or more Markdown bullets in the usual
  [Keep a Changelog](https://keepachangelog.com/) style, with no headings:

  ```markdown
  - `cyclicAMI` patches, validated against OpenFOAM v1912 on mixerVessel2D.
  ```

A PR with entries in two sections adds two files (`my-topic.added.md`,
`my-topic.fixed.md`).

Run `ci/changelog/collect.py --check` to validate fragments and
`--preview` to see the pending entries. At release time, the release PR runs
`ci/changelog/collect.py`, which folds every fragment into `## [Unreleased]`
in `CHANGELOG.md` and deletes the files (see `docs/maintainers/releasing.md`).
