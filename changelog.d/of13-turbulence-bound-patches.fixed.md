- OpenFOAM 13 kEpsilon and kOmegaSST now also apply their lower bound on
  epsilon and omega (`max(epsilon, Cmu k^2/(nutMaxCoeff nu))`,
  `max(omega, k/(nutMaxCoeff nu))`) to the patch values, as OpenFOAM 13's
  field assignment does: zeroGradient, slip, calculated and inletOutlet
  patches take the bounded value, so nut on those patches matches.
  wingMotion2D_transient (slip top and bottom) went from a 2e-6 pressure
  difference after the first step to round-off.
