- sprayFoam (`vela` with `application sprayFoam`): a compressible reacting
  carrier (psiThermo, reactingFoam's pressure equation) with a two-way
  coupled spray cloud: `coneNozzleInjection` with a `table` flow rate and
  `RosinRammler` sizes, spray parcels whose liquid properties follow their
  temperature and pressure, `ReitzDiwakar` breakup, every spray field
  written and read on restart, and the D10/D32/Dmax and penetration
  summary. Validated against OpenFOAM v1912 on the aachenBomb tutorial:
  without chemistry parcels to 1e-12 and carrier to 1e-13 over 1 ms; with
  the tutorial's chemistry (PaSR) 1e-9 before ignition and the global
  temperature and CO2 mass to ~1e-4 through ignition.
- Reacting clouds: `RanzMarshall` heat transfer with `BirdCorrection true`,
  and `cellValueSourceCorrection on` for coupled reacting clouds.
