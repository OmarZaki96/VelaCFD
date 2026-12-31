- ISAT chemistry tabulation (`tabulation { method ISAT; }`) of OpenFOAM 13
  cases now takes the same decision as OpenFOAM 13 in every cell (add, grow
  or retrieve), so DLR_A_LTS, SandiaD_LTS and the GRI counter-flow flames
  match it. It is VelaCFD's own implementation of Pope's 1997 paper.
  OpenFOAM 14 cases with ISAT, refused until now, run too.
