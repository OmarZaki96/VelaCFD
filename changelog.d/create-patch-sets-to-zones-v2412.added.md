- `vela createPatch` on OpenFOAM v2412 cases follows v2412: its log
  (patchSet warnings, Adding/Repatching/Writing lines), names matched
  through patch groups, every empty patch removed, a repatched face kept
  in only its first faceZone and zones sorted. The mesh is written with at
  least 10 digits in every dialect. Gate `createPatch2412`.
- `vela setsToZones` on v2412 cases takes the sets in name order, as
  v2412 does. Gate `setsToZones2412`.
