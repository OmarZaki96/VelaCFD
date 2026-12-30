- TDAC cases with mechanism reduction (DAC) and no table solve all cells in one
  batch, on the GPU or on all CPU threads. They used one host thread, which made
  reduction 8 times slower than no reduction on a GPU. Results are
  bit-identical on the CPU; on four CPU cores the solver step is about 3 times
  faster.
