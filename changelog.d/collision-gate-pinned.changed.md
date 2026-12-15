- CI: the particle collision gate compares ensembles (three VelaCFD runs
  against seven OpenFOAM runs, each with the particle density perturbed by
  up to 3e-9) within 4 standard errors, instead of one VelaCFD run against
  bands from two perturbed OpenFOAM runs; one run of this chaotic case can
  land in the tail of the spread. OpenFOAM's results are pinned (recorded
  on main, kept until the gate script or OpenFOAM changes).
