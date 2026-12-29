- GPU builds: the `advectionDiffusion` and `Poisson` wall distances, v2412
  `overRhoSimpleFoam` with density relaxation and `adjointOptimisationFoam` read
  GPU memory from the CPU. They now work on GPU memory or on copies; the
  adjoint solver uses memory shared by CPU and GPU, which is slower.
