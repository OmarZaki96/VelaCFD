- Decomposed runs warn when the processes on a machine and their OpenMP
  threads add up to more than its cores (more processes than cores, or
  `OMP_NUM_THREADS` set too high), and say what to change; results are not
  affected. The Windows package's `-parallel` error points to WSL 2.
