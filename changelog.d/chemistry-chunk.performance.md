- Chemistry on GPUs integrates up to an eighth of the GPU's memory worth of
  cells per launch (at most 4 GB) instead of 256 MB. With GRI-Mech 3.0 that
  meant fewer than 5000 cells at a time, which left most of a large GPU idle
  on bigger meshes.
