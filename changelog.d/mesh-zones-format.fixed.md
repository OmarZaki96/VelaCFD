- Zone files are written in OpenFOAM's exact layout (padded keywords,
  `N{v}` for uniform lists, `0()` / `0` for empty ones), binary zone files
  with empty zones are read, and face sets whose header says binary but
  whose labels are text (as OpenFOAM's topoSet writes them) are read.
