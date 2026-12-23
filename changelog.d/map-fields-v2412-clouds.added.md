- `vela mapFields` without `-consistent` on OpenFOAM v2412 cases: maps the
  volume fields both cases have as v2412 does with an empty
  system/mapFieldsDict, renames the target's surface and point fields
  `.unmapped`, and maps a Lagrangian cloud parcel by parcel, with v2412's
  log. v2412's mixed patches now write their `source` entry. Gate
  `mapFields2412`; the hopper tutorial's call is identical.
