- Dictionaries: OpenFOAM 13's `#ifeq a b` / `#else` / `#endif` (variables
  expanded, numbers compared as numbers), and `$<file>!<keyword>` with a
  relative file is looked up next to the top-level file (OpenFOAM 13's
  cylinder tutorial: `$fvSchemes!ddtSchemes/default`).
