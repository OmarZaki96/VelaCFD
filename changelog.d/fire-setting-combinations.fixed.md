- Decomposed `kOmegaSST` runs with a `Gauss harmonic` diffusion scheme use it on the faces between processors too. Before, those faces took the linear value, and `k` and `nut` were up to 0.5% off next to them. The same holds for `P1` radiation with an absorbing particle cloud.
- A time scheme given for the compressibility term alone (`ddt(thermo:psi,p)`, `ddt(thermo:psi,p_rgh)`, `ddt(thermo:psi,rho)`) in an OpenFOAM v1912 to v2606 case is used. Before, only the name `ddt(psi,...)` was looked up, so such an entry was ignored and the default scheme taken.
- OpenFOAM 13 and 14 fires with a semi-implicit single-step reaction and `EhrrCoeff` radiation emit the heat release of the current fuel mass fraction. Before, the incident radiation was up to 12% off.
- OpenFOAM 13 and 14 cases with a `clouds` model in `constant/fvModels` and a solver that has no particle cloud yet stop with an error. Before, they ran without the particles and said nothing.
- A run split across processors with `meanVelocityForce` and a `backward` or
  `CrankNicolson` `ddt(rho,U)` was up to 5% off OpenFOAM in reacting and other
  compressible cases: the flux correction took the neighbour's velocity from
  after the constraint. OpenFOAM uses the one from before it. The restart
  files (`U_0`, `ddtCorrDdt0(rho,U)`) now hold these values too.
- A split run of an incompressible OpenFOAM 13 or 14 case with `CrankNicolson`
  and `meanVelocityForce` went on from a restart with up to 13% another
  pressure: the values of `ddtCorrDdt0(U)` on the processor boundaries,
  periodic patches included, were not read or written.
