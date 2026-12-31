- Mechanism reduction with `method DRGEP`, `PFA` and `EFA`, for v1912 to v2606
  (`method TDAC`) and OpenFOAM 13/14 cases, on CPUs and GPUs, written from the
  published methods. v1912 to v2606 integrate DRGEP wrongly (each specie gets
  the previous one's reaction rate); VelaCFD does not, and a notice says so.
