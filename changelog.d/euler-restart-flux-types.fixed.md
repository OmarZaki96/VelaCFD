- OpenFOAM could not restart an Euler-Euler case from VelaCFD's output: the
  phase fluxes `phi.<phase>` were written without `oriented` (v1912 then
  stops) and with `calculated` patches where the phase model has
  `fixedValue` ones (v1912 reads the types back and its velocity-consistent
  boundary fluxes then drift). Both now match OpenFOAM's files.
- The notice that a Crank-Nicolson restart starts with an Euler step is
  gone: the solvers with Crank-Nicolson read the `ddt0(...)` fields.
