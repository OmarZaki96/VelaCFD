- OpenFOAM v2606 multi-material solids: solidFoam runs `pureZoneMixture`
  (one set of solid properties per cellZone, `none` for unzoned cells) with
  v2606's corrected energy equation (harmonic face conductivities, the
  explicit kappa grad T term), isotropic or anisotropic (`constAnIso`)
  transport, and `externalWallHeatFluxTemperature` walls with
  `kappaMethod directionalSolidThermo`. The multiSolidWithAnisoConduction
  tutorial matches v2606; gate `v2606MultiSolidAniso`.
