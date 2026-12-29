- The ISAT chemistry table looks all cells up at once, on the GPU or on all CPU
  threads. It used one host thread, with copies to and from the GPU. Decisions
  and results are bit-identical on the CPU.
