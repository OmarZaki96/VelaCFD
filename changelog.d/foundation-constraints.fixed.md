- OpenFOAM 13 and 14 cases with `meanVelocityForce`: the turbulence model
  took updated outflow values on `pressureInletOutletVelocity` patches (and
  updated neighbour cells across processor boundaries), where OpenFOAM keeps
  the values of the last solve.
- `nonUnityLewisEddyDiffusivity`: `Sct` in the model's own coefficient
  dictionary was ignored in OpenFOAM 13 cases.
