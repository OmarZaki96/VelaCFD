- OpenFOAM 13/14 clouds with `localInteraction`: Vela kept the escape and
  stick counters as totals over the configured patch groups and wrote them as
  single numbers, so OpenFOAM 13/14 could not continue a run from Vela's files
  ("attempt to read beyond EOF ... nEscape" in cloudOutputProperties). Vela now
  counts per mesh patch, writes the per-patch lists that OpenFOAM writes,
  reads them back on a restart, and logs the parcel fate per patch as
  OpenFOAM 13 does.
