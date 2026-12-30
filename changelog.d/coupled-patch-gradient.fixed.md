- Gradients' values on cyclic, cyclicAMI and processor patches are
  OpenFOAM's coupled patch values, the weighted average of the cell
  gradients on both sides (they used the wall formula). Written gradient
  fields and the function objects built on them (Q, vorticity, ...) now
  match OpenFOAM there. For v2412+ cases Q and vorticity re-evaluate their
  cyclic/cyclicAMI values from their cell values, as v2306+ do: Q on the
  propeller tutorial's AMI patches is identical to v2606's.
- `-postProcess -funcs '(Q "grad(U)")'`: quoted entries are one function,
  as OpenFOAM reads them.
