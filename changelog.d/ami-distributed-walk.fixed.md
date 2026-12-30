- Decomposed runs of OpenFOAM v2412+ cases with a cyclicAMI pair split
  between processors compute the AMI as v2412's distributed AMI (each
  processor's own walk against the target faces near its source faces),
  not as one walk over the gathered pair: the weights now match OpenFOAM's
  decomposed run where the walk depends on the face order (the propeller
  tutorial's AMIWeights, ~200 faces before). v2606 AMIWeights.dat rows end
  without the trailing tab.
