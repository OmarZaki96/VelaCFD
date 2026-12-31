- fvDOM radiation: the ray fields' `greyDiffusiveRadiation` and
  `wideBandDiffusiveRadiation` walls now write `refValue`, `refGradient` and
  `valueFraction`, as OpenFOAM does. Without them OpenFOAM v2412 and later
  restart the wall intensities at zero when they continue from Vela's files
  (v2606 hotRoomWithThermalShell 1.4e-3 off after the restart).
