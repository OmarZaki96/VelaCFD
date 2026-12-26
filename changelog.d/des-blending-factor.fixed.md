- The `blendingFactor` function object now reports the `DEShybrid` blending
  factor (it wrote 0 before): the minimum face factor of each cell, as
  1 - minimum over the internal faces in v1912 cases and as the minimum
  over all faces (boundary faces from the patch values) in v2412 cases,
  with the scheme 1 / scheme 2 / blended cell counts. Gate
  `desBlendingFactor`.
