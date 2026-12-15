- fvOptions `selectionMode geometric` (OpenFOAM v2012+): topoSet sources with
  `use`/`add`/`subtract`/`subset`/`invert` actions, including sources moved by
  a `solidBodyMotionFunction` (re-selected every time step); matches v2412's
  `movingSource` tutorial.
- OpenFOAM Foundation fvModels `buoyancyForce`, `porosityForce`,
  `actuationDisk`, `rotorDisk` and `phaseLimitStabilisation`, and the
  fvConstraints `fixedTemperature` and `fixedValue`, run as their OpenFOAM
  v1912 fvOptions; Foundation `cellZone { type box|sphere|cylinder|
  containsPoints|lookup; }` zone selections.
- Porosity models accept a coordinate system named from
  `constant/coordinateSystems`; `rotorDisk` accepts `omega` (rad/s) as well as
  `rpm`.
