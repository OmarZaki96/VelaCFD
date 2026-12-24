- icoReactingMultiphaseInterFoam no longer evaluates T's boundary a second
  time after the energy solve, which OpenFOAM does not do: a wall condition
  that reads the wall temperatures (a coded `h`) saw the solved values a
  step early.
