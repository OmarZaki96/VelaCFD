- Local time stepping (`localEuler`) across cyclicAMI patches in interFoam and
  rhoPimpleFoam (rhoCentralFoam shares the smoothing): the rDeltaT smoothing, spreading and
  sweeping cross the AMI as v1912's FaceCellWave does.
