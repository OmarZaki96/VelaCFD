- The weekly sanitizer workflow also runs the v2412 extrudeMesh, OpenFOAM 13
  snappyHexMesh and OpenFOAM 13 non-conformal gates under AddressSanitizer,
  and the `vela ensemble` gate under ThreadSanitizer (weekly and on manual
  dispatch only, never on pull requests).
