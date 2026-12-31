- Function objects' `timeStart`/`timeEnd` take OpenFOAM's half time step
  either side, so an object whose `timeEnd` is the end time runs at the end
  time (it was skipped when the summed time came out a bit past it).
