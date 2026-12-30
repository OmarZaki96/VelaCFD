- `vela createZeroDirectory` runs without an OpenFOAM installation: when
  `$WM_PROJECT_DIR` has no case set-up templates (and no `-templateDir` is
  given), it uses VelaCFD's own templates with the same settings, so the
  v1912 and v2412 createZeroDirectory tutorials write the same 0/ files.
