- `MPPICInterFoam`: two immiscible incompressible fluids (VOF) carrying a two-way coupled MPPIC particle cloud, with
  the carrier volume fraction in the alpha, momentum and pressure equations, a kEpsilon/kOmegaSST phase model of the
  mixture and the cloud's `interface` particle force. Validated against OpenFOAM v1912 on the twoPhasePachuka
  tutorial's physics (`tests/lagrangian/mppic_inter_validation.sh`).
- MULES (explicit and corrector forms) accepts a per-cell density of the transported quantity.
