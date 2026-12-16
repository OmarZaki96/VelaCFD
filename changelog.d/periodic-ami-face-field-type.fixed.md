- Face fields (phi, Uf, meshPhi) on cyclicPeriodicAMI patches are written
  with patch type cyclicAMI, as OpenFOAM v1912 writes them, so OpenFOAM can
  read and reconstruct them.
