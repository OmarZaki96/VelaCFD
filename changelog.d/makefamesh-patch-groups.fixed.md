- `makeFaMesh` (v2412 and later layout) matches `polyMeshPatches` against
  patch groups as well as patch names, as OpenFOAM does; a definition that
  listed a group (such as `wall`) gave an empty area mesh before.
