- OpenFOAM v2606 immersed moving bodies on liquid films:
  `kinematicThinFilmIBM` films (velocityFilmShell walls) read
  `constant/regionFaIBMProperties` and force the film velocity on and next
  to closed moving surfaces (wipers), with v2606's direct or inverse-distance
  stencils. v2606's integrable `sine`/`cosine` Function1s drive
  `rotatingMotion`. The windshield tutorial matches v2606; gate
  `filmIbmV2606`.
