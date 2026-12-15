- interFoam and the other p_rgh/MULES solvers on cyclicAMI patches now match
  v1912: MULES limits each AMI half with its own cell's factor, and the
  ddtCorr flux correction is left out on AMI faces (the result was off by a
  few percent next to an AMI).
