- Wildcard (`".*"`) boundary entries give empty patches the empty
  condition, as OpenFOAM does; trailing tokens after a mesh-motion
  `diffusivity` are reported as ignored instead of refused. Overset meshes
  move by displacement, as dynamicOversetFvMesh does.
