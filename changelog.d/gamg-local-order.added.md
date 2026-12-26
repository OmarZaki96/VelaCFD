- Opt-in `VELA_GAMG_LOCAL_ORDER=1`: GAMG agglomerates and cuts its DIC
  smoother blocks along a Cuthill-McKee order on levels whose cell
  numbering scatters neighbours (refineMesh/extrudeMesh meshes). The OpenFOAM
  13 wave tutorial's pcorr solve takes 42 V-cycles instead of stopping at
  1000; well-numbered meshes are unchanged.
