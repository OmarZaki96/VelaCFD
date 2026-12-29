#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Pre-processing utilities against OpenFOAM v1912: `vela setFields` and
# OpenFOAM's setFields run on copies of the same case (mesh made by
# OpenFOAM's blockMesh) and every field setFields wrote must agree (internal
# values, which patches have a value entry, patch values; 1e-12 relative,
# tests/utilities/compare_set_fields.py).
#
#   tutorials     setFields tutorials that need nothing but blockMesh
#                 (boxToCell, sphereToCell, boxToFace; multi-phase
#                 defaults, fields in constant/, gzipped fields)
#   patchTypes    damBreak with many boundary types on alpha.water and U
#                 (calculated, mixed, inletOutlet without value,
#                 fixedFluxPressure without value, fixedValue,
#                 zeroGradient with a value, contact angle, wall function,
#                 pressureInletOutletVelocity, ...) and several entries per
#                 region, so each entry sees what the earlier ones wrote
#   sources       every supported topoSet source on a 4x4x4 cube with
#                 cell centres exactly on the source boundaries, one run
#                 per source (cellZone from blockMesh; sets and a faceZone
#                 from OpenFOAM's topoSet)
#   decompose     `vela decomposePar` against decomposePar: every file of
#                 processor*/ (meshes, addressing, sets, fields of each
#                 selected time) and -cellDist output must match
#                 (tests/utilities/compare_trees.py); simple and
#                 hierarchical on cavity (solved times with phi), pitzDaily,
#                 channel395 (cyclics, zones) and a sheared 3D box; then
#                 `vela reconstructPar` against reconstructPar on the
#                 OpenFOAM-decomposed cavity; multiRegionHeater with
#                 -allRegions and -region both ways
#   map           `vela mapFields` (-consistent, and with mapFieldsDict) against mapFields (every
#                 written field, compare_trees.py) for the three map
#                 methods: a cavity solved on a strongly graded mesh onto
#                 a uniform one, onto a larger one (cells outside the
#                 source), with a field the target lacks, the source start
#                 time, sub-millimetre cells; pitzDaily after 20 simpleFoam
#                 iterations onto a coarser pitzDaily; a sheared 3D box
#   checkMesh     `vela checkMesh` against checkMesh: the whole report
#                 (numbers to 1e-5, round-off-sized ones below 1e-10) and
#                 every set written, on 15 tutorial meshes: blockMesh,
#                 snappyHexMesh (polyhedra), Fluent and shipped meshes,
#                 cell/face zones, rotational cyclics, wedges, several regions, high aspect
#                 ratio and severely non-orthogonal faces, a nanometre mesh
#   foamToVTK     `vela foamToVTK` against foamToVTK: every file written
#                 must be identical (binary and ascii): solved cavity with
#                 symmetric tensor and tensor fields, pitzDaily with the
#                 time, field and patch selection options, polyhedra
#                 (snappyHexMesh igloo), translational and rotational
#                 cyclics
#   topoSet       `vela topoSet` against topoSet: every set and zone
#                 (labels, face flips) after every action and source kind
#                 on pitzDaily (two dictionaries) and the topoSetDicts of
#                 12 tutorials
#   createPatch   `vela createPatch` against createPatch: the whole written
#                 polyMesh (points, faces, owner, neighbour, boundary,
#                 zones) for patches and face sets on pitzDaily (with and
#                 without -overwrite), every patch type's boundary entry, a
#                 reordered cyclic pair and the createPatchDicts of 11
#                 tutorials
#   blockMesh     `vela blockMesh` against blockMesh: the whole polyMesh
#                 (points to 1e-9, faces, owner, neighbour, boundary,
#                 zones) for 13 synthetic block layouts (mergePatchPairs
#                 and projected faces included) and every tutorial
#                 blockMeshDict OpenFOAM can run here
#   reconstructParMesh  `vela reconstructParMesh` against reconstructParMesh:
#                 the whole case (merged mesh, zones, every processor's
#                 addressing, -cellDist) for a zoned box on 5-8 processors,
#                 meshes refined by refineMesh -parallel, a second region
#                 and channel395 with preserved cyclics
#   surfaceRefineRedGreen  `vela surfaceRefineRedGreen` against
#                 surfaceRefineRedGreen: output bytes (date line dropped) for
#                 a two-region OBJ in every format, the
#                 distributedTriSurfaceMesh chain and every tutorial surface
#   foamList      `vela foamListTimes` / `vela foamListRegions` against
#                 OpenFOAM's: listed times for every selection option (and
#                 what -rm leaves) on a case with odd time names and
#                 processor directories; regions of every tutorial
#   PDRblockMesh  `vela PDRblockMesh` against PDRblockMesh: the polyMesh and
#                 the log for the three tutorials and variants (no ratios,
#                 uniform lists, scale, default patch, duplicate/invalid
#                 faces, -dict, -time, -noClean)
#   chemkinToFoam  `vela chemkinToFoam` against chemkinToFoam: the reactions
#                 and thermo files for every tutorial CHEMKIN set, a crafted
#                 mechanism using every rate type and keyword (in four unit
#                 systems, with and without -newFormat) and failures
#   createZeroDirectory  `vela createZeroDirectory` against
#                 createZeroDirectory: log, 0/ fields and rewritten boundary
#                 files for the three tutorials (meshes stood in by boundary
#                 files), laminar/RAS models, selectors, -parallel, failures;
#                 VelaCFD's own templates (no OpenFOAM installation) must
#                 give the same files
#   patchSummary  `vela patchSummary` against patchSummary: the log on every
#                 fourth blockMesh tutorial and on cavity variants (patch
#                 groups, -expand, time options, region, -parallel, .gz and
#                 header-less files, unknown types and libraries)
#   foamDictionary  `vela foamDictionary` against foamDictionary: output,
#                 exit status and the rewritten file for -entry/-value/
#                 -keywords/-set/-add/-remove/-diff/-precision on tutorial
#                 cases, and every third tutorial dictionary printed whole
#   surfaceTransformPoints  `vela surfaceTransformPoints` against
#                 surfaceTransformPoints: output bytes (date line dropped)
#                 for both tutorial commands, OBJ/STL details and every
#                 tutorial surface with all operations combined
#   extrudeToRegionMesh  `vela extrudeToRegionMesh` against
#                 extrudeToRegionMesh: the whole case (region mesh with its
#                 addressing and mapped offsets, adapted mesh, dummy fv*
#                 files) for the 7 tutorials that run it (Allrun steps
#                 before it replayed with OpenFOAM) and 10 synthetic zones
#                 (internal, flipped, adjacent zones, oneD, -region, ...)
#   surfaceConvert  `vela surfaceConvert`, surfaceMeshInfo, surfacePointMerge,
#                 surfaceSplitByPatch and surfaceFind against
#                 OpenFOAM's: surfaceConvert log and
#                 output bytes (date line dropped) for a small OBJ and the
#                 tutorial motorBike/flange/blob surfaces in every format,
#                 -group, -scale, -precision, binary STL input
#   surfaceOrient `vela surfaceOrient` against surfaceOrient: log and
#                 output bytes for an inconsistent cube (closed and open;
#                 nearest vertex/edge/face, inside), the foamyHexMesh
#                 tutorial calls and a scrambled flange; -usePierceTest refused
#   surfaceSubset `vela surfaceSubset` against surfaceSubset: log and output
#                 for 7 dictionaries (points, edges, zone, three plane
#                 forms, faces + neighbours, invert, bad label) on a cube,
#                 flange and motorBike; surface entry refused; control
#   surfaceAdd    `vela surfaceAdd` against surfaceAdd: log (point merges,
#                 illegal-triangle and edge warnings) and output for the
#                 mixerVessel surfaces, -mergeRegions, -scale, -points and
#                 small OBJs with duplicate/degenerate triangles; control
#   surfaceClean  `vela surfaceClean` against surfaceClean: log and output for
#                 jittered grids with short edges and slivers (OBJ, STL,
#                 VTK, -scale, -noClean) and the flange STL; cases where
#                 OpenFOAM aborts or never stops are refused; control
#   surfaceToPatch `vela surfaceToPatch` against surfaceToPatch: log and trees
#                 for a walled box with box surfaces (new and reused patches,
#                 shifted/shrunk surfaces, -tol, OBJ groups both ways round,
#                 binary with -faceSet and a faceZone) and the flange
#                 snappyHexMesh mesh with its surface; -region refused; control
#   surfacePatch  `vela surfacePatch` against surfacePatch: log and written
#                 surfaces for the flange STL, a jittered OBJ grid, a box OBJ
#                 and a six-solid STL with global, per-region and regex
#                 autoPatch modifiers; cut refused; control
#   foamyQuadMesh `vela foamyQuadMesh` (Vela's own 2-D conformal Voronoi
#                 mesher) on the square, jaggedBoundary and OpenCFD tutorials:
#                 OpenFOAM's checkMesh passes after the tutorial steps, the
#                 tutorial's patches, a second run identical; extrude on
#                 refused; control
#   foamyHexMesh  `vela foamyHexMesh` (Vela's own 3-D conformal Voronoi
#                 mesher) on the blob, flange (30 smoothing iterations) and
#                 simpleShapes tutorials: OpenFOAM's checkMesh passes, the
#                 tutorial's patches and volume, a second blob run identical;
#                 objOutput refused; control
#   extrude2DMesh `vela extrude2DMesh` against extrude2DMesh: log and mesh for
#                 jittered quad/triangle surfaces (MeshedSurface.obj, one
#                 with a hole and OBJ groups) and 2-D polyMeshes built from
#                 them, linearDirection/sector/wedge, layers with expansion,
#                 binary, -overwrite; wedge on its axis and linearNormal
#                 refused; control
#   particleTracks `vela particleTracks` against particleTracks: log and VTK
#                 tracks of the hopper tutorial cloud (no collisions; rebound
#                 and escaping parcels), every parcel at 15 digits with a
#                 position cap, time selection, parcels from three
#                 processors; ids past the track list (OpenFOAM crashes) and
#                 setFormat raw refused; control
#   steadyParticleTracks  `vela steadyParticleTracks` against
#                 steadyParticleTracks: log and per-time VTK tracks of the
#                 hopper cloud's particleTracks samples (label, scalar and
#                 vector fields, unavailable fields, 15 digits, -dict, time
#                 selection) and of the plain cloud; no age field refused;
#                 control
#   surfaceRedistributePar  `vela surfaceRedistributePar` vs v1912 under
#            mpirun: a sphere STL over cavity in 4 and the motorBike OBJ
#            over motorBike in 6 (follow, -keepNonMapped, frozen): logs and
#            every processor's surface and dictionary identical; serial
#            runs and bad types stop both; independent and already
#            decomposed surfaces refused; control
#   setSet   `vela setSet -batch` vs v1912 on cavity (every source with
#            its positional arguments, zone sources, every action, comments,
#            unknown commands, -noVTK, face-zone orientation, the time
#            command, -loop, time selection) and the hotBoxes, splashPanel
#            and simplePMMApanel tutorial batch files: logs, sets, zones and
#            VTK files identical; damBreakWithObstacle's batch and bad
#            commands stop both; `<set> list` and regionToCell refused;
#            control
#   surfaceCoarsen  `vela surfaceCoarsen <in> <factor> <out>` vs v1912
#            (bunnylod) on icospheres, a sphere pair STL, a cube, an open
#            two-region sheet and the flange tutorial STL; factor 1, -scale,
#            VTK output; empty results refused; bad factors stop both;
#            control.
#   surfaceSplitNonManifolds  `vela surfaceSplitNonManifolds <in> <out>` vs
#            v1912 on cubes touching along edges (single edges split first,
#            longer lines, partial overlap, three cubes, a 6x6 checkerboard
#            past the 20-iteration write, STL), crossing sheets, a closed
#            cube; stacked cubes and a missing file stop both; refusals;
#            control.
#   surfaceInflate  `vela surfaceInflate <surface> <distance> <factor>` vs
#            v1912 surfaceInflate: icospheres, a pair of spheres (OBJ, STL
#            with two solids), cube pairs with feature edges, an open channel
#            and a two-region sheet; -featureAngle, -nSmooth,
#            -checkSelfIntersection, -debug, an endTime cut-off; refusals;
#            a negative distance and a bad factor stop both; control.
#   selectCells  `vela selectCells` vs v1912 selectCells: a sphere and a
#            tetrahedron in fine and coarse boxes, every combination of cut,
#            inside and outside, nearDistance, several outside points; cellSets
#            inside/outside/cutCells/selected; motionProperties refused; an
#            outside point outside the mesh stops both; control.
#   modifyMesh  `vela modifyMesh` vs v1912 modifyMesh: cells split into
#            pyramids on a graded box (neighbouring cells, -overwrite, binary,
#            a second pass on the polyhedral result), failed lookups of all
#            kinds, an empty dictionary, edge collapses (chains, lid, overwrite),
#            boundary cutting (moved points, split edges, triangulated and
#            split faces); face locations refused; two modules stop both;
#            control.
#   surfaceHookUp  `vela surfaceHookUp <distance>` vs v1912 surfaceHookUp on
#            flat and jittered OBJ/STL strips, three surfaces and a surface
#            with a slit (up to the 100-iteration cap); refusals; missing
#            surface stops both; control.
#   stitchMesh  `vela stitchMesh` (perfect, integral and partial matches) vs
#            v1912 on createBaffles pairs and on slidingInterface block pairs
#            (graded, offset, rotated, curved, tolerances, simple-cube1
#            tutorial dict; fields, binary, refusals, control).
#   removeFaces  `vela removeFaces <faceSet>` vs v1912 removeFaces (cavity and
#            graded box sets, mapped fields, binary, both-stop cases, control).
#   attachMesh  `vela attachMesh` vs v1912 attachMesh on splitMesh outputs
#            (full/3-D/constant/manual trigger, OpenFOAM aborts, control).
#   splitMesh  `vela splitMesh <faceSet> <master> <slave>` vs v1912 splitMesh
#            (cavity and 3-D box faceSets, corners, binary, -overwrite).
#   surfaceSplitByTopology  `vela surfaceSplitByTopology` against OpenFOAM:
#                 log and every part file for the mixerVessel stirrer
#                 (tutorial call), baffles, vessel and a cube with a fin
#   surfaceLambdaMuSmooth  `vela surfaceLambdaMuSmooth` against OpenFOAM:
#                 log and surface (OBJ, STL) for laplacian and lambda/mu
#                 smoothing, -featureFile (moved and unmatched points),
#                 zero iterations, polygon OBJ input; control
#   autoPatch     `vela autoPatch` against autoPatch: log and mesh for
#                 cavity, pitzDaily (ascii, binary, existing auto<i> names,
#                 a faceZone), sphere and pipe at several angles, -overwrite;
#                 control
#   refinementLevel  `vela refinementLevel` against refinementLevel: log,
#                 vol<i>/refCells sets and the refinementLevel field for
#                 refineMesh-refined cavities (with 2:1 violations) and
#                 pitzDaily (ascii, binary); control
#   objToVTK      `vela objToVTK` against objToVTK: VTK file and log for
#                 line/face/normal OBJs (with the unknown-command warning),
#                 random lines and two tutorial OBJs; control
#   surfaceMeshConvert  `vela surfaceMeshConvert` against OpenFOAM: output
#                 and log for polygon OBJs (-tri, concave), STL/OBJ in and
#                 out, -scaleIn/-scaleOut, the motorBike surface; control
#   surfaceFeatureConvert  `vela surfaceFeatureConvert` against OpenFOAM:
#                 log and edge files (.eMesh, .obj, .vtk) from OBJ edges and
#                 the iglooWithFridges eMesh, -scale; control
#   zipUpMesh     `vela zipUpMesh` against zipUpMesh: log and mesh for
#                 hanging vertices (make_hanging_points.py) on cavity blocks
#                 and pitzDaily (sparse, dense, binary), zones, -region, a
#                 problem cell (both stop) and a must-fail control
#   flattenMesh   `vela flattenMesh` against flattenMesh: points and log
#                 for a perturbed pitzDaily (z and y normals, binary, points
#                 in a time directory) and a 3-D mesh both must refuse
#   rotateMesh    `vela rotateMesh` against rotateMesh: points, every
#                 rewritten field and the log on a solved cavity with vector,
#                 tensor, symmTensor and surface fields (several rotations,
#                 -latestTime, -noZero, points in a time directory, no
#                 times) and pitzDaily in binary
#   setsToZones   `vela setsToZones` against setsToZones: the case and the
#                 log for the mixerVessel2D tutorials and a cavity with 14
#                 sets of every kind (flip maps from slave cell sets,
#                 -noFlipMap, binary, a bad slave cell set)
#   createExternalCoupledPatchGeometry  `vela createExternalCoupledPatchGeometry`
#                 against the utility: patchPoints/patchFaces bytes for the
#                 two tutorials that call it, -region, -commsDir and a
#                 regular-expression group
#   postProcess   `vela postProcess` against postProcess: log and written
#                 fields/tables for the solved cavity (field expressions,
#                 streamFunction, CourantNo, cell centres/volumes, min/max,
#                 system/<name> dictionaries with arguments, -time,
#                 -latestTime, -noZero), boxTurb16 enstrophy, the shockTube
#                 and hartmann sample tutorials, nearest-time selection;
#                 control
#   foamRestoreFields  `vela foamRestoreFields` against foamRestoreFields:
#                 log and renamed files of a synthetic case (mean/orig,
#                 -dry-run, -verbose, named fields, -withZero, -constant,
#                 -time ranges, -processor, .gz/hidden/backup names, a bad
#                 method); control
#   surfaceInertia  `vela surfaceInertia` against surfaceInertia: log and
#                 axes.obj for the flange, blob and bullet geometries (solid,
#                 -shellProperties, -density, -referencePoint) and generated
#                 boxes (rotated, permuted axes, inside-out, OBJ, a degenerate
#                 triangle); control
#   surfaceCheck  `vela surfaceCheck` against surfaceCheck: log, illegalFaces,
#                 badFaces, <base>.vtp and the part/normal-zone OBJ files for
#                 the flange (also gzipped) and blob geometries and generated
#                 surfaces (disjoint parts with -outputThreshold 1 and 0,
#                 flipped triangles, degenerate and duplicate triangles, close
#                 points, non-manifold edges with -splitNonManifold,
#                 -blockMesh, a surface in a subdirectory); control
#   foamFormatConvert  `vela foamFormatConvert` against foamFormatConvert:
#                 log and every file byte for byte after the banner, for the
#                 solved cavity to ascii, binary, compressed, 10 digits,
#                 binary with compression (refused by OpenFOAM's Time),
#                 binary back to ascii, with zones, -region, -latestTime
#                 -noZero, -noConstant -time; a one-cell mesh (short lists,
#                 $variables kept, pattern keys); pitzDaily; control
#   temporalInterpolate  `vela temporalInterpolate` against temporalInterpolate:
#                 log and every written field after the banner, for the
#                 solved cavity (linear, 0 and 2 divisions, spline with
#                 regex -fields, spline on unequal intervals with its
#                 warning, -latestTime, -noZero), patch values on read
#                 (inletOutlet and mixed without value, fixedFluxPressure
#                 with and without gradient, uniformFixedValue, zeroGradient
#                 vectors, symmetry), binary with compression and a fixed
#                 time format, -region; control
#   deformedGeom  `vela deformedGeom` against deformedGeom: log and every
#                 written points file after the banner, for the solved
#                 cavity (lid velocity moves the boundary at time 0) and
#                 pitzDaily (two factors), binary 12 digits with a time
#                 without U, compressed, points read from a time directory
#                 (startFrom latestTime); control
#   orientFaceZone  `vela orientFaceZone` against orientFaceZone: log and
#                 faceZones after the banner, for faceZones from topoSet on
#                 the cavity (an L, a T with a non-manifold edge, a box with
#                 every edge non-manifold) and on a 3-D cube (the closed
#                 surface of a cell set from both sides, preset flips,
#                 binary, compressed, three crossing planes, -region); control
#   foamToEnsight  `vela foamToEnsight` against foamToEnsight: log (memory,
#                 timing and case path lines normalised) and every byte of
#                 the EnSight output, for the solved cavity (ascii, binary,
#                 time range with -fields, binary+compressed input),
#                 pitzDaily (wall-function types, -fields/-patches regexes,
#                 -no-internal, -no-boundary, -latestTime, -noZero, -width,
#                 -name), a refined cavity with polyhedra and symmTensor and
#                 tensor fields, and multiRegionHeater regions; control
#                 foamToEnsightParts on the same cases (cellZones as parts,
#                 -index, -no-mesh, a time without uniform/time in a reused
#                 output directory); control
#   insideCells   `vela insideCells` against insideCells: log and the
#                 cellSet after the banner, for boxes on the cavity (ascii,
#                 binary, compressed, a short inline set, an empty set) and
#                 the blob (STL.gz, reoriented OBJ) and flange surfaces on 3-D
#                 meshes; control
#   surfaceMeshExtract  `vela surfaceMeshExtract` against surfaceMeshExtract:
#                 log and the surface (OBJ, ASCII STL; date lines dropped),
#                 for pitzDaily (every time, -patches/-excludePatches with
#                 regexes, -latestTime, -noZero, faceZones from topoSet,
#                 -time) and a multiRegionHeater region (writePrecision 8);
#                 control
#   foamToSurface `vela foamToSurface` against foamToSurface: log and the
#                 surface (OBJ, ASCII STL) for an icoFoam cavity run (every
#                 time with and without uniform/time, -latestTime, -noZero,
#                 -time, -scale, -tri, writePrecision 10, binary+compressed
#                 warning) and a refineHexMesh mesh with hanging points;
#                 control
#   cumulativeDisplacement  `vela cumulativeDisplacement` against
#                 cumulativeDisplacement: log and every displacement and
#                 normalDisplacement file (writePrecision 17), for pitzDaily
#                 with moved points at some times (every time, -noZero,
#                 -latestTime, -time), movingCone (wedge, binary) and a
#                 multiRegionHeater region; control
#   snappyRefineMesh  `vela snappyRefineMesh` against snappyRefineMesh: log,
#                 mesh, cellSets and refinementLevel for spheres and an
#                 ellipsoid in a box of walls (hexRef8 and cell-looper
#                 rounds, no hex topology, graded and anisotropic cells, one
#                 or two directions, splitLevel 3, cell limit, no round,
#                 binary, a second run on the refined mesh); refusals; an
#                 outside point outside the mesh stops both; control
#   foamToGMV     `vela foamToGMV` against foamToGMV: log and every plotGMV
#                 file byte for byte, for the solved cavity (startTime 0.2,
#                 ascii and ieeei4r8), pitzDaily (wall-function types,
#                 writePrecision 8), a refined cavity (polyhedra left out)
#                 and blockMesh prisms, a tetrahedron and a pyramid; control
#   foamDataToFluent  `vela foamDataToFluent` against foamDataToFluent: log
#                 and every .dat file, for pitzDaily (four fields with
#                 wall-function types, an empty patch, a zero unit) and the
#                 solved cavity with symmetry walls (writePrecision 8,
#                 -latestTime, -time); control
#   singleCellMesh  `vela singleCellMesh` against singleCellMesh: log and
#                 the trees (compare_trees.py: constant/singleCell/polyMesh
#                 with its maps, <time>/singleCell fields) for the solved
#                 cavity (all times, -latestTime, binary, compressed), a
#                 cavity with a field added late, one missing at a time and
#                 tensor fields (-time, -noZero -constant), pitzDaily
#                 (wall-function types) and the cavity with cell, face and
#                 point zones; control
#   surfaceMeshImport / surfaceMeshExport  `vela surfaceMeshImport` and
#                 `vela surfaceMeshExport` against OpenFOAM's: log and trees
#                 (surfMesh files, OBJ/STL output) for building_wtc2.obj and
#                 flange.stl.gz (scaled, no time directory, binary,
#                 compressed, binary+compressed at writePrecision 12) and
#                 their export to OBJ/STL (scaled, binary input, files found
#                 in -1 and constant); controls
#   splitCells    `vela splitCells` against splitCells: log (stdout) and trees
#                 (every pass's mesh and cutSet) for the cavity and a 3-D box
#                 next to cells refined by refineMesh (flat faces; plain,
#                 -geometry, -tol, -overwrite, -set) and a sheared box (hex
#                 cells split into prisms), cell/face/point zones; refusals
#                 (cyclic patch, cells in two zones)
#                 and a control
#   refineWallLayer  `vela refineWallLayer` against refineWallLayer: log and
#                 trees for the cavity (patch, regex, two patches, empty
#                 patch, -overwrite, -useSet), pitzDaily (group wall, two
#                 patches) and a 3-D graded box (one patch, a group meeting
#                 at corners, opposite patches); refusals (cyclic patch,
#                 unknown patch) and a control
#   pdfPlot       `vela pdfPlot` against pdfPlot: log, graph and data samples
#                 for RosinRammler, uniform, normal, exponential and general
#                 distributions (raw/gnuplot/xmgr/jplot, writePrecision 6-12);
#                 massRosinRammler refused; control
#   PDRMesh       `vela PDRMesh` against PDRMesh: log and trees for
#                 flamePropagationWithObstacles (-overwrite, and without:
#                 subset fields/sets at start+dt, mesh at start+2dt), no
#                 coupled baffles, binary, compressed at writePrecision 12;
#                 totalPressure on the exposed-face patch refused; control
#   collapseEdges `vela collapseEdges` against collapseEdges: log and trees for
#                 the biconic25-55Run35 tutorial (-overwrite and not, binary),
#                 a 1e-8 thick block, a block with a degenerate edge (plain,
#                 with cell/face/point sets and indirectPatchFaces, with
#                 point priorities), points inserted into edges (in-line
#                 merges, a kinked one kept) and pitzDaily (all collapses
#                 undone); -collapseFaces refused; control
#   combinePatchFaces `vela combinePatchFaces` against combinePatchFaces: log
#                 and trees for cavity (nothing merged; wall corners at 100
#                 degrees, -overwrite and not), cavity and a walled 4x4x4 box
#                 with merged cells (coplanar faces, in-line points removed,
#                 -concaveAngle, binary with a cell set and zone) and the
#                 flange snappyHexMesh tutorial at 30 and 120 degrees;
#                 -meshQuality refused; control
#   postChannel   `vela postChannel` against postChannel: log and every graph
#                 for channel395's mesh with synthetic UMean/UPrime2Mean/
#                 pPrime2Mean at two times (times without them, -latestTime),
#                 symmetric and not, gnuplot/xmgr/jplot at other precisions,
#                 layers seeded on cyclic patches (x, z); control
#   polyDualMesh  `vela polyDualMesh` against polyDualMesh: the whole case
#                 (mesh, zones, mapped fields, .obj dumps) and the log on
#                 perturbed tet/hex/L-shaped meshes with zones and fields,
#                 every option, binary output and pitzDaily
#
# Must-fail controls: the damBreak tutorial with the region value changed
# from 1 to 0.999 in the VelaCFD copy must FAIL, and so must the cavity
# decomposed (4 1 1) by VelaCFD against (2 2 1) by OpenFOAM, and the cavity
# mapped by VelaCFD with mapNearest against interpolate by OpenFOAM, and
# checkMesh of pitzDaily scaled by 1.001 for VelaCFD, and foamToVTK of the
# cavity without point data for VelaCFD, and topoSet of pitzDaily with
# 0.1 changed to 0.099 in VelaCFD's dictionary, and createPatch of pitzDaily
# with VelaCFD's first new patch renamed, and blockMesh of the cavity with
# its first grading ratio changed from 1 to 1.01.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/openfoam_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases; VELA_SKIP_CASES=<regex>
# skips the matching ones (CI splits the groups across runners with these).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v setFields >/dev/null || { echo "OpenFOAM is not sourced (setFields not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_set_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v setFields), tutorials: $TUT, work dir: $WORK"

fail=0
selected() {
    { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ $VELA_CASES ]]; } &&
        { [ -z "${VELA_SKIP_CASES:-}" ] || ! [[ "$1" =~ $VELA_SKIP_CASES ]]; }
}

# Restores the .orig fields of a copied tutorial, writes ASCII, runs blockMesh.
prepare() {  # dir
    (
        cd "$1"
        if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
        for f in 0/*.orig; do [ -f "$f" ] && cp "$f" "${f%.orig}"; done
        foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null
        blockMesh >log.blockMesh 2>&1
    )
}

# pitzDaily with tableFile inlets (a $FOAM_CASE path and a relative one,
# outOfBounds repeat) in a 3.5 time directory picked by startFrom
# latestTime.
tablefile_case() {  # src-dir dst-dir
    rm -rf "${2:?}" && cp -r "$1" "$2" && rm -rf "$2"/processor*
    (
        cd "$2"
        printf '(\n (0 (1 0 0))\n (10 (3 0.5 0))\n)\n' >constant/inletTable
        printf '(\n (0 1e-3)\n (10 5e-3)\n)\n' >constant/kTable
        python3 - <<'TFEOF'
import re
for f, rep in (('0/U', 'inlet { type uniformFixedValue; uniformValue tableFile; '
                'uniformValueCoeffs { file "$FOAM_CASE/constant/inletTable"; outOfBounds clamp; } }'),
               ('0/k', 'inlet { type uniformFixedValue; uniformValue tableFile; '
                'uniformValueCoeffs { file "constant/kTable"; outOfBounds repeat; } }')):
    s = open(f).read()
    open(f, 'w').write(re.sub(r'inlet\s*\{[^}]*\}', rep, s, count=1))
TFEOF
        cp -r 0 3.5
        foamDictionary -entry startFrom -set latestTime system/controlDict >/dev/null
    )
}

# cavity's movingWall as uniformFixedValue: U a constant (a PatchFunction1
# ConstantField, read as Zero on a patch without faces), p a table.
ufv_cavity() {  # dir
    python3 - "$1" <<'EOF'
import sys
d = sys.argv[1]
u = open(d + '/0/U').read().replace(
    'type            fixedValue;\n        value           uniform (1 0 0);',
    'type            uniformFixedValue;\n        uniformValue    constant (1 0 0);')
open(d + '/0/U', 'w').write(u)
p = open(d + '/0/p').read().replace(
    'movingWall\n    {\n        type            zeroGradient;',
    'movingWall\n    {\n        type            uniformFixedValue;\n        uniformValue    table ((0 5) (1 7));')
open(d + '/0/p', 'w').write(p)
EOF
    grep -q uniformFixedValue "$1/0/U" && grep -q uniformFixedValue "$1/0/p"
}

# Runs both setFields on copies <name>.of / <name>.vela of <dir> and compares
# the fields OpenFOAM's log says it set. expect = pass | fail.
run_pair() {  # name dir expect [sed-expression for the VelaCFD setFieldsDict]
    local name=$1 dir=$2 expect=$3 edit=${4:-}
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    [ -z "$edit" ] || sed -i "$edit" "$WORK/$name.vela/system/setFieldsDict"
    (cd "$WORK/$name.of" && setFields >log.setFields 2>&1) || { echo "FAIL $name: OpenFOAM setFields failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" setFields >log.setFields 2>&1) || {
        echo "FAIL $name: vela setFields failed:"; tail -3 "$WORK/$name.vela/log.setFields"; fail=1; return; }
    local fields ok=1 out
    fields=$(grep -oE "values of vol[A-Za-z]+Field [^ ]+" "$WORK/$name.of/log.setFields" | awk '{print $NF}' | sort -u || true)
    [ -n "$fields" ] || { echo "FAIL $name: OpenFOAM set no field"; fail=1; return; }
    for f in $fields; do
        local where=0
        [ -e "$WORK/$name.of/0/$f" ] || [ -e "$WORK/$name.of/0/$f.gz" ] || where=constant
        out=$(python3 "$COMPARE" "$WORK/$name.vela/$where" "$WORK/$name.of/$where" "$f") || ok=0
        [ "$expect" = fail ] || echo "$out" | grep -v ': ok$' || true
    done
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name ($(echo $fields | wc -w) fields)"; else echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

# ---------------------------------------------------------------- tutorials
if selected tutorials; then
    echo "== tutorials"
    for rel in multiphase/interFoam/laminar/damBreak/damBreak \
        multiphase/interFoam/laminar/capillaryRise \
        multiphase/interFoam/laminar/testTubeMixer \
        multiphase/interFoam/RAS/waterChannel \
        multiphase/interFoam/RAS/weirOverflow \
        multiphase/interFoam/RAS/damBreakPorousBaffle \
        multiphase/interMixingFoam/laminar/damBreak \
        multiphase/multiphaseInterFoam/laminar/damBreak4phase \
        multiphase/compressibleMultiphaseInterFoam/laminar/damBreak4phase \
        multiphase/compressibleInterFoam/laminar/depthCharge2D \
        multiphase/interIsoFoam/notchedDiscInSolidBodyRotation \
        multiphase/twoLiquidMixingFoam/lockExchange \
        multiphase/twoPhaseEulerFoam/laminar/injection \
        multiphase/reactingTwoPhaseEulerFoam/laminar/bubbleColumn \
        multiphase/multiphaseEulerFoam/bubbleColumn \
        multiphase/icoReactingMultiPhaseInterFoam/evaporationMultiComponent \
        heatTransfer/buoyantPimpleFoam/hotRoom \
        heatTransfer/buoyantBoussinesqPimpleFoam/hotRoom \
        incompressible/shallowWaterFoam/squareBump \
        combustion/reactingFoam/RAS/SandiaD_LTS; do
        name=tut_$(echo "$rel" | tr '/' '_')
        rm -rf "$WORK/$name"
        cp -r "$TUT/$rel" "$WORK/$name"
        prepare "$WORK/$name" || { echo "FAIL $name: blockMesh failed"; fail=1; continue; }
        run_pair "$name" "$WORK/$name" pass
    done
    run_pair damBreakControl "$WORK/tut_multiphase_interFoam_laminar_damBreak_damBreak" fail \
        's/volScalarFieldValue alpha.water 1/volScalarFieldValue alpha.water 0.999/'
fi

# ---------------------------------------------------------------- patchTypes
if selected patchTypes; then
    echo "== patchTypes"
    base=$WORK/patchTypes
    rm -rf "$base"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$base"
    prepare "$base"
    cat >"$base/0/alpha.water" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object alpha.water; }
dimensions [0 0 0 0 0 0 0];
internalField uniform 0.3;
boundaryField
{
    leftWall    { type mixed; refValue uniform 0.2; refGradient uniform 0; valueFraction uniform 0.5; value uniform 0.7; }
    rightWall   { type calculated; value uniform 0.5; }
    lowerWall   { type zeroGradient; value uniform 0.6; }
    atmosphere  { type inletOutlet; inletValue uniform 0.1; }
    defaultFaces { type empty; }
}
EOF
    cp "$base/0/alpha.water" "$base/0/alpha.b"
    sed -i 's/object alpha.water/object alpha.b/;
            s/leftWall .*/leftWall { type fixedFluxPressure; gradient uniform 3; }/;
            s/rightWall .*/rightWall { type constantAlphaContactAngle; theta0 90; limit gradient; value uniform 0.4; }/;
            s/lowerWall .*/lowerWall { type nutkWallFunction; value uniform 0.6; }/;
            s/atmosphere .*/atmosphere { type totalPressure; p0 uniform 0.9; value uniform 0.9; }/' "$base/0/alpha.b"
    cp "$base/0/alpha.water" "$base/0/alpha.c"
    sed -i 's/object alpha.water/object alpha.c/;
            s/leftWall .*/leftWall { type fixedValue; value uniform 0.25; }/;
            s/rightWall .*/rightWall { type extrapolatedCalculated; value uniform 0.4; }/;
            s/lowerWall .*/lowerWall { type fixedGradient; gradient uniform 0; value uniform 0.6; }/;
            s/atmosphere .*/atmosphere { type outletInlet; outletValue uniform 0.8; value uniform 0.1; }/' "$base/0/alpha.c"
    cat >"$base/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    leftWall    { type calculated; value uniform (0 0 0); }
    rightWall   { type movingWallVelocity; value uniform (0 0 0); }
    lowerWall   { type slip; }
    atmosphere  { type pressureInletOutletVelocity; value uniform (0 0 0); }
    defaultFaces { type empty; }
}
EOF
    cat >"$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues
(
    volScalarFieldValue alpha.water 0.1
    volScalarFieldValue alpha.b 0.15
    volScalarFieldValue alpha.c 0.2
    volVectorFieldValue U (1 2 3)
);
regions
(
    boxToCell
    {
        box (0 0 -1) (0.3 0.4 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 1
            volScalarFieldValue alpha.b 1
            volScalarFieldValue alpha.c 1
            volVectorFieldValue U (4 5 6)
            volScalarFieldValue alpha.water 0.8
        );
    }
    sphereToCell
    {
        centre (0.4 0.55 0);
        radius 0.12;
        fieldValues ( volScalarFieldValue alpha.water 0.6 volScalarFieldValue alpha.b 0.6 );
    }
    boxToFace
    {
        box (0.5 0.3 -1) (1 1 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 0.9
            volScalarFieldValue alpha.b 0.9
            volScalarFieldValue alpha.c 0.9
            volVectorFieldValue U (7 8 9)
        );
    }
    boxToCell
    {
        box (0 0 -1) (0.584 0.1 1);
        fieldValues ( volScalarFieldValue alpha.water 0.4 volScalarFieldValue alpha.c 0.4 );
    }
);
EOF
    run_pair patchTypes "$base" pass
fi

# ---------------------------------------------------------------- sources
if selected sources; then
    echo "== sources"
    base=$WORK/sourcesCube
    rm -rf "$base"
    mkdir -p "$base/system" "$base/0" "$base/constant"
    cp "$TUT/multiphase/interFoam/laminar/damBreak/damBreak/system/"{controlDict,fvSchemes,fvSolution} "$base/system/"
    cat >"$base/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) (2 0 0) (2 1 0) (2 0 1) (2 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1) hex (1 8 9 2 5 10 11 6) zoneB (2 4 4) simpleGrading (1 1 1) );
boundary
(
    left   { type patch; faces ((0 4 7 3)); }
    right  { type patch; faces ((8 9 11 10)); }
    walls  { type wall; faces ((1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7) (8 10 5 1) (2 6 11 9) (1 2 9 8) (5 10 11 6)); }
);
EOF
    cat >"$base/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0];
internalField uniform 0;
boundaryField { left { type calculated; value uniform 0; } right { type fixedValue; value uniform 0; } walls { type calculated; value uniform 0; } }
EOF
    cat >"$base/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { ".*" { type calculated; value uniform (0 0 0); } }
EOF
    cat >"$base/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c0; type cellSet; action new; source labelToCell; value (1 2 40 70); }
    { name f0; type faceSet; action new; source labelToFace; value (0 150 200 230 300); }
    { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet f0; }
);
EOF
    (cd "$base" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1) || { echo "FAIL sources: mesh"; fail=1; }
    # T = 1, 2 and 3 in three boxes (for fieldToCell), set by OpenFOAM.
    cat >"$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
regions
(
    boxToCell { box (0 0 0) (0.5 1 1); fieldValues ( volScalarFieldValue T 1 ); }
    boxToCell { box (0.5 0 0) (1 1 1); fieldValues ( volScalarFieldValue T 2 ); }
    boxToCell { box (1.2 0 0) (2 1 1); fieldValues ( volScalarFieldValue T 3 ); }
);
EOF
    (cd "$base" && setFields >log.setFieldsT 2>&1) || { echo "FAIL sources: T"; fail=1; }
    while IFS='|' read -r label src body; do
        [ -n "$label" ] || continue
        sed "s#@SOURCE@#$src#; s#@BODY@#$body#" >"$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
regions ( @SOURCE@ { @BODY@ fieldValues ( volScalarFieldValue T 5 volVectorFieldValue U (1 2 3) ); } );
EOF
        run_pair "source_$label" "$base" pass
    done <<'EOF'
box|boxToCell|box (0 0 0) (0.375 1 1);
boxes|boxToCell|boxes ((0 0 0) (0.375 1 1) (1.5 0.6 0.6) (2 1 1));
minMax|boxToCell|min (0.125 0.125 0.125); max (0.625 0.625 0.625);
sphere|sphereToCell|centre (0.125 0.125 0.125); radius 0.25;
sphereInner|sphereToCell|origin (0.125 0.125 0.125); radius 0.5; innerRadius 0.25;
cylinder|cylinderToCell|p1 (0.125 0.125 0.125); p2 (0.125 0.125 0.625); radius 0.25;
cylinderInner|cylinderToCell|p1 (0.125 0.125 0); p2 (0.125 0.125 1); radius 0.5; innerRadius 0.25;
rotatedBox|rotatedBoxToCell|origin (0 0 0); i (0.375 0 0); j (0 1 0); k (0 0 1);
rotatedBox45|rotatedBoxToCell|origin (0.5 0 0); i (0.5 0.5 0); j (-0.5 0.5 0); k (0 0 1);
labels|labelToCell|value (0 5 63 90);
cellSet|cellToCell|set c0;
cellZone|zoneToCell|zone zoneB;
nearest|nearestToCell|points ((0.1 0.1 0.1) (1.9 0.9 0.9));
neighbours|nbrToCell|neighbours 4;
field|fieldToCell|field T; min 1; max 2;
faceToCellOwner|faceToCell|set f0; option owner;
faceToCellAny|faceToCell|set f0; option any;
boxFace|boxToFace|box (0 0 0) (0.25 0.25 0.25);
patch|patchToFace|patch left;
patchGroup|patchToFace|patch wall;
patchRegex|patchToFace|patch "(left|ri.*)";
faceLabels|labelToFace|value (0 150 200 230 340);
faceSet|faceToFace|set f0;
faceZone|zoneToFace|zone fz;
normal|normalToFace|normal (1 0 0); cos 0.01;
cellToFaceAll|cellToFace|set c0; option all;
EOF
fi

# ---------------------------------------------------------------- decompose
TREES="$HERE/compare_trees.py"
decompose_pair() {  # name dir expect [decomposePar args...]
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    [ "$expect" = pass ] || sed -i 's/(2 2 1)/(4 1 1)/' "$WORK/$name.vela/system/decomposeParDict"
    (cd "$WORK/$name.of" && decomposePar "$@" >log.decomposePar 2>&1) || {
        echo "FAIL $name: OpenFOAM decomposePar failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" decomposePar "$@" >log.decomposePar 2>&1) || {
        echo "FAIL $name: vela decomposePar failed:"; tail -3 "$WORK/$name.vela/log.decomposePar"; fail=1; return; }
    local out ok=1
    # shellcheck disable=SC2046
    out=$(python3 "$TREES" "$WORK/$name.of" "$WORK/$name.vela" log.decomposePar $(cd "$dir" && ls)) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then
            echo "ok   $name ($(find "$WORK/$name.of" -maxdepth 1 -name 'processor*' | wc -l) processors)"
        else
            echo "$out" | head -5; echo "FAIL $name"; fail=1
        fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}
reconstruct_pair() {  # name decomposed-dir [reconstructPar args...]
    local name=$1 dir=$2
    shift 2
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    mkdir "$WORK/$name.of" "$WORK/$name.vela"
    (cd "$dir" && for d in system constant processor*; do cp -r "$d" "$WORK/$name.of/"; cp -r "$d" "$WORK/$name.vela/"; done)
    (cd "$WORK/$name.of" && reconstructPar "$@" >log.reconstructPar 2>&1) || {
        echo "FAIL $name: OpenFOAM reconstructPar failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" reconstructPar "$@" >log.reconstructPar 2>&1) || {
        echo "FAIL $name: vela reconstructPar failed:"; tail -3 "$WORK/$name.vela/log.reconstructPar"; fail=1; return; }
    local out
    # shellcheck disable=SC2046
    if out=$(python3 "$TREES" "$WORK/$name.of" "$WORK/$name.vela" log.reconstructPar system constant \
        $(cd "$dir" && ls -d processor*)); then
        echo "ok   $name ($(find "$WORK/$name.of" -maxdepth 1 -name '[0-9]*' | wc -l) times)"
    else
        echo "$out" | head -5; echo "FAIL $name"; fail=1
    fi
}
write_dpd() {  # file method "nx ny nz"
    local np
    np=$(echo "$3" | awk '{print $1*$2*$3}')
    cat >"$1" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $np;
method $2;
coeffs { n ($3); }
EOF
}

if selected decompose; then
    D=$WORK/decompose-cases
    rm -rf "$D" && mkdir -p "$D"
    # cavity solved to t = 0.01 (phi, uniform/), sets from topoSet.
    if [ -d "$TUT/incompressible/icoFoam/cavity/cavity" ]; then
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$D/cavity"
    else
        cp -r "$TUT/incompressible/icoFoam/cavity" "$D/cavity"
    fi
    prepare "$D/cavity"
    (
        cd "$D/cavity"
        foamDictionary -entry endTime -set 0.01 system/controlDict >/dev/null
        foamDictionary -entry writeControl -set timeStep system/controlDict >/dev/null
        foamDictionary -entry writeInterval -set 1 system/controlDict >/dev/null
        icoFoam >log.icoFoam 2>&1
        cat >system/topoSetDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0.02 0.03 -1) (0.07 0.08 1); }
    { name f1; type faceSet; action new; source cellToFace; set c1; option all; }
    { name p1; type pointSet; action new; source cellToPoint; set c1; option all; }
);
EOF
        topoSet >log.topoSet 2>&1
    )
    write_dpd "$D/cavity/system/decomposeParDict" simple "2 2 1"
    decompose_pair decompose_cavity "$D/cavity" pass -time 0:1 -cellDist
    decompose_pair decompose_cavityControl "$D/cavity" fail -time 0:1
    reconstruct_pair reconstruct_cavity "$WORK/decompose_cavity.of"
    reconstruct_pair reconstruct_cavityWithZero "$WORK/decompose_cavity.of" -withZero
    reconstruct_pair reconstruct_cavityLatest "$WORK/decompose_cavity.of" -latestTime -fields '(U)'

    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$D/pitzDaily"
    prepare "$D/pitzDaily"
    write_dpd "$D/pitzDaily/system/decomposeParDict" hierarchical "2 2 1"
    decompose_pair decompose_pitzDaily "$D/pitzDaily" pass

    # A value entry that differs from the Function1 at the start time:
    # uniformFixedValue keeps it (its mapping constructor maps the value),
    # uniformTotalPressure takes p0 at the start time (it does not map).
    rm -rf "$D/pitzValue" && cp -r "$D/pitzDaily" "$D/pitzValue" && rm -rf "$D/pitzValue"/processor*
    python3 - "$D/pitzValue" <<'PVEOF'
import re, sys
d = sys.argv[1]
for f, patch, rep in (('0/U', 'inlet', 'type uniformFixedValue; uniformValue table ((0 (5 0 0)) (10 (15 0 0))); '
                       'value uniform (10 0 0);'),
                      ('0/p', 'outlet', 'type uniformTotalPressure; p0 table ((0 40) (10 60)); value uniform 50;')):
    s = open(d + '/' + f).read()
    s, n = re.subn(r'(\n\s*' + patch + r'\s*\{)[^}]*\}', r'\1 ' + rep + ' }', s, count=1)
    assert n == 1, f
    open(d + '/' + f, 'w').write(s)
PVEOF
    decompose_pair decompose_valueEntries "$D/pitzValue" pass

    # Time-varying Function1 entries, written in their v1912 form with the
    # value evaluated at the field's time: uniformTotalPressure p0 table
    # (gamma 1 without psi), uniformFixedValue sine, csvFile (dictionary and
    # inline forms, <constant>/ file) in uniformFixedValue and
    # flowRateInletVelocity.
    for f1c in compressible/rhoPimpleFoam/RAS/TJunction compressible/rhoPimpleFoam/laminar/sineWaveDamping \
        combustion/reactingFoam/RAS/chokedNozzle; do
        f1n=$(basename "$f1c")
        cp -r "$TUT/$f1c" "$D/$f1n" && prepare "$D/$f1n"
        write_dpd "$D/$f1n/system/decomposeParDict" simple "2 1 1"
        decompose_pair "decompose_$f1n" "$D/$f1n" pass
    done

    # uniformFixedValue on processors without its faces; reconstructed with
    # processor0 holding none (its constant uniformValue is then Zero).
    rm -rf "$D/cavUfv" && mkdir -p "$D/cavUfv" && (cd "$D/cavity" && cp -r 0 constant system "$D/cavUfv/")
    rm -rf "$D/cavUfv/constant/polyMesh/sets"
    ufv_cavity "$D/cavUfv"
    write_dpd "$D/cavUfv/system/decomposeParDict" simple "1 2 1"
    decompose_pair decompose_uniformValue "$D/cavUfv" pass
    reconstruct_pair reconstruct_uniformValue "$WORK/decompose_uniformValue.of" -withZero

    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$D/channel395"
    prepare "$D/channel395"
    decompose_pair decompose_channel395 "$D/channel395" pass
    write_dpd "$D/channel395/system/decomposeParDict" hierarchical "2 2 2"
    decompose_pair decompose_channel395Hierarchical "$D/channel395" pass

    # Rotational cyclics (SRF mixer after 2 iterations, so vectors vary):
    # processorCyclic patches take the cyclic's transform type and this
    # side's cell values.
    cp -r "$TUT/incompressible/SRFSimpleFoam/mixer" "$D/mixer" && prepare "$D/mixer"
    (
        cd "$D/mixer"
        foamDictionary -entry functions -remove system/controlDict >/dev/null 2>&1 || true
        foamDictionary -entry endTime -set 2 system/controlDict >/dev/null
        foamDictionary -entry writeInterval -set 2 system/controlDict >/dev/null
        SRFSimpleFoam >log.solver 2>&1
    )
    write_dpd "$D/mixer/system/decomposeParDict" simple "2 1 1"
    decompose_pair decompose_mixerRotational "$D/mixer" pass -latestTime

    # Field files as decomposePar reads them: extra top-level entries are
    # dropped (planarContraction's Uinlet); library patch types (radiation
    # here, no controlDict libs) keep their uniform entries on processors
    # without faces (DLR_A_LTS MarshakRadiation); point fields: generic
    # waveMaker keeps its entries (value in place), fixedValue without
    # points is an empty list.
    # flowRateInletVelocity without a value (squareBend: massFlowRate with
    # rhoInlet) is evaluated from the face areas; exprFixedValue
    # (TJunctionAverage) keeps its expression and variables.
    for fcase in incompressible/pimpleFoam/laminar/planarContraction combustion/reactingFoam/RAS/DLR_A_LTS \
        multiphase/interFoam/laminar/waves/waveMakerPiston compressible/rhoSimpleFoam/squareBend \
        compressible/rhoPimpleFoam/RAS/TJunctionAverage; do
        fname=$(basename "$fcase")
        cp -r "$TUT/$fcase" "$D/$fname" && prepare "$D/$fname"
        write_dpd "$D/$fname/system/decomposeParDict" simple "2 1 1"
        decompose_pair "decompose_$fname" "$D/$fname" pass
    done

    # fixedNormalInletOutletVelocity: its normalVelocity patch field
    # (uniformFixedValue scale/sine) nested in its own written form.
    cp -r "$TUT/multiphase/potentialFreeSurfaceFoam/oscillatingBox" "$D/oscillatingBox"
    prepare "$D/oscillatingBox"
    (cd "$D/oscillatingBox" && topoSet >log.topoSet 2>&1 &&
        subsetMesh -overwrite c0 -patch floatingObject >log.subsetMesh 2>&1)
    write_dpd "$D/oscillatingBox/system/decomposeParDict" simple "2 1 1"
    decompose_pair decompose_oscillatingBox "$D/oscillatingBox" pass

    # cyclicPeriodicAMI patches without a value: evaluated from both sides,
    # exact on an all-zero field (k/epsilon removed; VelaCFD refuses
    # nonzero ones, whose AMI weights round differently).
    cp -r "$TUT/incompressible/pimpleFoam/RAS/oscillatingInletPeriodicAMI2D" "$D/periodicAMI"
    prepare "$D/periodicAMI"
    rm -f "$D/periodicAMI/0/k" "$D/periodicAMI/0/epsilon"
    write_dpd "$D/periodicAMI/system/decomposeParDict" simple "2 1 1"
    decompose_pair decompose_periodicAMIZero "$D/periodicAMI" pass

    # sixDoFRigidBodyDisplacement point patches (controlDict libs): the
    # motion state, body, restraints, constraints (parallel-axes inertia
    # about a plane constraint's centre), solver, initialPoints mapped per
    # processor point (from the patch, or from a list after reconstructPar).
    cp -r "$TUT/multiphase/compressibleInterDyMFoam/laminar/sphereDrop" "$D/sphereDrop"
    prepare "$D/sphereDrop"
    write_dpd "$D/sphereDrop/system/decomposeParDict" simple "2 1 1"
    decompose_pair decompose_sphereDrop "$D/sphereDrop" pass
    rm -rf "$D/sixDoFBody" && cp -r "$D/sphereDrop" "$D/sixDoFBody" && rm -rf "$D/sixDoFBody"/processor*
    python3 - "$D/sixDoFBody" <<'SDEOF'
import sys
p = sys.argv[1] + '/0/pointDisplacement'
s = open(p).read()
i = s.index('    sphere\n')
j = s.index('\n    }\n', s.index('value', i)) + 7
new = '''    sphere
    {
        type            sixDoFRigidBodyDisplacement;
        centreOfMass    (0.01 0.147 0.002);
        momentOfInertia (2e-3 2e-3 3e-3);
        velocity        (0 -3.77 0.1);
        angularMomentum (0 0 1e-4);
        mass            2.08e-3;
        rho             rhoInf;
        rhoInf          1000;
        g               (0 -9.81 0);
        report          on;
        restraints
        {
            spring1 { sixDoFRigidBodyMotionRestraint linearSpring; anchor (0 0.2 0); refAttachmentPt (0 0.15 0); stiffness 10; damping 0.1; restLength 0.05; }
            damp1 { sixDoFRigidBodyMotionRestraint sphericalAngularDamper; coeff 0.3; }
            ang1 { sixDoFRigidBodyMotionRestraint linearAxialAngularSpring; axis (0 0 2); stiffness 1; damping 0.2; }
            chain { sixDoFRigidBodyMotionRestraint linearSpringDamper; refAttachmentPt (0 0.15 0); wn 2; restLength 0.1; numberOfChains 3; frelax 0.7; }
            sph { sixDoFRigidBodyMotionRestraint sphericalAngularSpring; referenceOrientation (1 0 0 0 1 0 0 0 1); stiffness 2; damping 0.1; }
            lind { sixDoFRigidBodyMotionRestraint linearDamper; coeff 0.5; }
        }
        constraints
        {
            maxIterations 500;
            plane1 { sixDoFRigidBodyMotionConstraint plane; centreOfRotation (0 0.15 0); normal (0 0 3); }
            axis1 { sixDoFRigidBodyMotionConstraint axis; axis (0 0 4); }
        }
        solver { type CrankNicolson; voc 0.4; }
        value           uniform (0 0 0);
    }
'''
open(p, 'w').write(s[:i] + new + s[j:])
SDEOF
    decompose_pair decompose_sixDoFBody "$D/sixDoFBody" pass
    (
        cd "$D/sixDoFBody"
        decomposePar >log.decomposeInit 2>&1 && reconstructPar -withZero >log.reconstructInit 2>&1
        rm -rf processor*
        python3 - 0/pointDisplacement <<'SVEOF'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('    sphere')
j = s.index('value', s.index('initialPoints', i))
k = s.index(';', s.index(')', j))
open(p, 'w').write(s[:j] + 'value uniform (0 0 0)' + s[k:])
SVEOF
    )
    write_dpd "$D/sixDoFBody/system/decomposeParDict" simple "1 2 1"
    decompose_pair decompose_sixDoFInitialPoints "$D/sixDoFBody" pass

    # tableFile Function1 (uniformFixedValue): written form and value f(t).
    tablefile_case "$D/pitzDaily" "$D/tableFile"
    write_dpd "$D/tableFile/system/decomposeParDict" simple "2 1 1"
    decompose_pair decompose_tableFile "$D/tableFile" pass

    # controlDict libs: their patch types in their real form (freeSurface*
    # of interfaceTrackingFvMesh; kqRWallFunction and point
    # uniformFixedValue with fvMotionSolvers; a regex entry on an empty
    # patch becomes the constraint type) and startFrom latestTime.
    cp -r "$TUT/incompressible/pimpleFoam/laminar/contactAngleCavity" "$D/contactAngleCavity"
    prepare "$D/contactAngleCavity"
    write_dpd "$D/contactAngleCavity/system/decomposeParDict" simple "1 2 1"
    decompose_pair decompose_contactAngleCavity "$D/contactAngleCavity" pass
    rm -rf "$D/pitzLibs" && cp -r "$D/pitzDaily" "$D/pitzLibs"
    (
        cd "$D/pitzLibs"
        rm -rf processor*
        foamDictionary -entry libs -set '(fvMotionSolvers)' system/controlDict >/dev/null
        foamDictionary -entry startFrom -set latestTime system/controlDict >/dev/null
        cp -r 0 0.25
        cat >0.25/pointDisplacement <<'PDEOF'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0.2 0 0))); }
    outlet { type fixedValue; value uniform (0 0 0); }
    upperWall { type calculated; value uniform (1 0 0); }
    ".*" { type uniformFixedValue; uniformValue (0 0 0); }
}
PDEOF
        cat >0.25/k <<'KEOF'
FoamFile { version 2.0; format ascii; class volScalarField; object k; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0.375;
boundaryField
{
    inlet { type fixedValue; value uniform 0.375; }
    outlet { type inletOutlet; inletValue uniform 0.375; value uniform 0.375; }
    upperWall { type kqRWallFunction; value uniform 7; }
    lowerWall { type kqRWallFunction; value uniform 7; }
    frontAndBack { type empty; }
}
KEOF
    )
    write_dpd "$D/pitzLibs/system/decomposeParDict" simple "2 1 1"
    decompose_pair decompose_controlDictLibs "$D/pitzLibs" pass

    # Sheared, graded 3D box: no ties between cell centres, so every cell
    # of v1912's split is reproduced.
    cp -r "$D/cavity" "$D/box"
    (
        cd "$D/box"
        rm -rf 0.0* constant/polyMesh/sets
        cat >system/blockMeshDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ((0 0 0) (1 0 0.05) (1.07 1 0.05) (0.07 1 0) (0 0 1) (1 0 1.05) (1.07 1 1.05) (0.07 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (12 10 9) simpleGrading (1 1.5 1));
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
        blockMesh >log.blockMesh 2>&1
        sed -i 's/type *empty;/type zeroGradient;/' 0/p
        sed -i 's/type *empty;/type fixedValue; value uniform (0 0 0);/' 0/U
    )
    for spec in "simple|2 3 4" "simple|4 2 3" "simple|5 1 3" "hierarchical|3 4 2" "hierarchical|5 1 3" "hierarchical|2 3 4"; do
        n=${spec#*|}
        write_dpd "$D/box/system/decomposeParDict" "${spec%%|*}" "$n"
        decompose_pair "decompose_box_${spec%%|*}_${n// /}" "$D/box" pass
    done

    # scotch: not OpenFOAM's split, so check that it is valid, balanced and
    # reproducible: OpenFOAM's reconstructPar must give back the original
    # fields of the cavity and pitzDaily, OpenFOAM must run the decomposed
    # cavity, no processor may hold more than 5% over the average, and a
    # second decomposition must be identical.
    for c in cavity pitzDaily; do
        name=decompose_scotch_$c
        rm -rf "$WORK/$name" "$WORK/$name.again"
        cp -r "$D/$c" "$WORK/$name"
        rm -rf "$WORK/$name"/0.0* "$WORK/$name"/processor*
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 6;\nmethod scotch;\n' \
            >"$WORK/$name/system/decomposeParDict"
        cp -r "$WORK/$name" "$WORK/$name.again"
        (cd "$WORK/$name" && "$BUILD/vela" decomposePar >log.decomposePar 2>&1) || {
            echo "FAIL $name: vela decomposePar failed:"; tail -3 "$WORK/$name/log.decomposePar"; fail=1; continue; }
        (cd "$WORK/$name.again" && "$BUILD/vela" decomposePar >log.decomposePar 2>&1) || true
        ok=1
        grep -q "approximated \[method scotch\]" "$WORK/$name/log.decomposePar" || { echo "     no scotch notice"; ok=0; }
        diff -rq "$WORK/$name/processor3" "$WORK/$name.again/processor3" >/dev/null || { echo "     not reproducible"; ok=0; }
        max=$(grep "Max number of cells" "$WORK/$name/log.decomposePar" | awk '{print $NF}')
        total=$(grep -h "Number of cells =" "$WORK/$name/log.decomposePar" | awk '{s+=$NF} END {print s}')
        awk -v m="$max" -v t="$total" 'BEGIN { exit !(m <= 1.05 * t / 6) }' || { echo "     unbalanced: max $max of $total"; ok=0; }
        mv "$WORK/$name/0" "$WORK/$name/0.ref"
        (cd "$WORK/$name" && reconstructPar -withZero >log.reconstructPar 2>&1) || { echo "     reconstructPar failed"; ok=0; }
        python3 "$TREES" "$WORK/$name/0.ref" "$WORK/$name/0" >/dev/null || {
            [ "$c" = pitzDaily ] || { echo "     reconstructed fields differ"; ok=0; }; }
        if [ "$c" = cavity ]; then
            (cd "$WORK/$name" && mpirun --allow-run-as-root --oversubscribe -np 6 icoFoam -parallel >log.icoFoam 2>&1) ||
                { echo "     OpenFOAM icoFoam -parallel failed"; ok=0; }
        fi
        if [ $ok = 1 ]; then echo "ok   $name (max $max cells of $total on 6)"; else echo "FAIL $name"; fail=1; fi
    done

    # multiRegionHeater as its Allrun splits it (regions of regionProperties,
    # each with its own system/<region>/decomposeParDict, heater's from its
    # regions entry): -allRegions and -region, both ways, and a must-fail
    # control with a different split of one region.
    MRH="$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater"
    if [ -d "$MRH" ]; then
        cp -r "$MRH" "$D/mrh"
        (cd "$D/mrh" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1 && cp -r 0.orig 0 &&
            splitMeshRegions -cellZones -overwrite >log.split 2>&1) || { echo "FAIL decompose_allRegions: prep"; fail=1; }
        for r in heater leftSolid rightSolid; do
            (cd "$D/mrh/0/$r" && rm -f nut alphat epsilon k U p_rgh)
        done
        for r in bottomWater topAir heater leftSolid rightSolid; do
            (cd "$D/mrh" && changeDictionary -region $r >log.changeDictionary.$r 2>&1) ||
                { echo "FAIL decompose_allRegions: changeDictionary $r"; fail=1; }
            # (scotch is a stub in the v1912 package)
            sed -i 's/^method .*/method simple;/' "$D/mrh/system/$r/decomposeParDict"
        done
        sed -i 's/^method .*/method simple;/' "$D/mrh/system/decomposeParDict"
        decompose_pair decompose_allRegions "$D/mrh" pass -allRegions
        decompose_pair decompose_regionHeater "$D/mrh" pass -region heater
        decompose_pair decompose_regionTopAir "$D/mrh" pass -region topAir
        cp -r "$D/mrh" "$D/mrhBad"
        sed -i 's/(2 2 1)/(4 1 1)/' "$D/mrhBad/system/topAir/decomposeParDict"
        rm -rf "$WORK/decompose_allRegionsBad.of" "$WORK/decompose_allRegionsBad.vela"
        cp -r "$D/mrh" "$WORK/decompose_allRegionsBad.of"
        cp -r "$D/mrhBad" "$WORK/decompose_allRegionsBad.vela"
        (cd "$WORK/decompose_allRegionsBad.of" && decomposePar -allRegions >log.decomposePar 2>&1)
        (cd "$WORK/decompose_allRegionsBad.vela" && "$BUILD/vela" decomposePar -allRegions >log.decomposePar 2>&1)
        if python3 "$TREES" "$WORK/decompose_allRegionsBad.of" "$WORK/decompose_allRegionsBad.vela" log.decomposePar \
            0 0.orig constant system Allrun Allrun.pre Allclean README.txt >/dev/null 2>&1; then
            echo "FAIL decompose_allRegionsBad: must-fail control passed"; fail=1
        else
            echo "ok   decompose_allRegionsBad (must-fail control failed as it should)"
        fi
        reconstruct_pair reconstruct_allRegions "$WORK/decompose_allRegions.of" -allRegions -withZero
        reconstruct_pair reconstruct_regionHeater "$WORK/decompose_allRegions.of" -region heater -withZero
    fi

    # Methods VelaCFD does not have must stop with the unsupported exit code.
    write_dpd "$D/box/system/decomposeParDict" metis "2 1 1"
    rc=0
    (cd "$D/box" && "$BUILD/vela" decomposePar -force >log.metis 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "ok   decompose_metisRefused"; else echo "FAIL decompose_metisRefused (exit $rc)"; fail=1; fi
fi

# ---------------------------------------------------------------- map
map_pair() {  # name target-dir expect mapFields args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    local vargs=("$@")
    if [ "$expect" = fail ]; then vargs+=(-mapMethod mapNearest); fi
    (cd "$WORK/$name.of" && mapFields "$@" >log.mapFields 2>&1) || {
        echo "FAIL $name: OpenFOAM mapFields failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" mapFields "${vargs[@]}" >log.mapFields 2>&1) || {
        echo "FAIL $name: vela mapFields failed:"; tail -3 "$WORK/$name.vela/log.mapFields"; fail=1; return; }
    local out ok=1
    out=$(python3 "$TREES" "$WORK/$name.of" "$WORK/$name.vela" log.mapFields constant system) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; else echo "$out" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}
# blockMesh case from the cavity tutorial with other cell counts, grading, size.
cavity_variant() {  # dir counts grading scale
    if [ -d "$TUT/incompressible/icoFoam/cavity/cavity" ]; then
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$1"
    else
        cp -r "$TUT/incompressible/icoFoam/cavity" "$1"
    fi
    prepare "$1" >/dev/null
    (
        cd "$1"
        sed -i "s/(20 20 1)/($2)/; s/simpleGrading (1 1 1)/simpleGrading ($3)/" system/blockMeshDict
        foamDictionary -entry scale -set "$4" system/blockMeshDict >/dev/null 2>&1 ||
            foamDictionary -entry convertToMeters -set "$4" system/blockMeshDict >/dev/null
        foamDictionary -entry writePrecision -set 15 system/controlDict >/dev/null
        blockMesh >log.blockMesh 2>&1
    )
}

if selected map; then
    M=$WORK/map-cases
    rm -rf "$M" && mkdir -p "$M"
    # Source: strongly graded cavity solved to t = 0.01.
    cavity_variant "$M/src" "20 20 1" "30 0.03 1" 0.1
    (
        cd "$M/src"
        foamDictionary -entry endTime -set 0.01 system/controlDict >/dev/null
        foamDictionary -entry writeControl -set timeStep system/controlDict >/dev/null
        foamDictionary -entry writeInterval -set 2 system/controlDict >/dev/null
        icoFoam >log.icoFoam 2>&1
    )
    cavity_variant "$M/tgt" "27 23 1" "1 1 1" 0.1
    cavity_variant "$M/big" "27 23 1" "1 1 1" 0.12   # cells outside the source keep their values
    cp -r "$M/tgt" "$M/tgtNoU" && rm "$M/tgtNoU/0/U"  # a field the target lacks is created
    for m in interpolate mapNearest cellPointInterpolate; do
        map_pair "map_cavity_$m" "$M/tgt" pass ../map-cases/src -consistent -sourceTime latestTime -mapMethod $m
        map_pair "map_larger_$m" "$M/big" pass ../map-cases/src -consistent -sourceTime 0.01 -mapMethod $m
    done
    map_pair map_newField "$M/tgtNoU" pass ../map-cases/src -consistent -sourceTime latestTime
    map_pair map_startTime "$M/tgt" pass ../map-cases/src -consistent
    map_pair map_control "$M/tgt" fail ../map-cases/src -consistent -sourceTime latestTime
    # Sub-millimetre cells: centres closer than 1e-5 are direct hits.
    cavity_variant "$M/tiny" "27 23 1" "1 1 1" 0.0002
    cavity_variant "$M/tinySrc" "20 20 1" "30 0.03 1" 0.0002
    cp -r "$M/src/0.01/." "$M/tinySrc/0/"
    map_pair map_tiny_interpolate "$M/tiny" pass ../map-cases/tinySrc -consistent

    # pitzDaily (k-epsilon, wall functions, inlet/outlet types) after 20
    # iterations onto a coarser pitzDaily mesh.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$M/pitzDaily"
    prepare "$M/pitzDaily"
    (
        cd "$M/pitzDaily"
        foamDictionary -entry functions -remove system/controlDict >/dev/null 2>&1 || true
        foamDictionary -entry endTime -set 20 system/controlDict >/dev/null
        foamDictionary -entry writeInterval -set 20 system/controlDict >/dev/null
        simpleFoam >log.simpleFoam 2>&1
    )
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$M/pitzDailyCoarse"
    (
        cd "$M/pitzDailyCoarse"
        sed -i 's/(18 30 1)/(13 21 1)/; s/(180 27 1)/(130 19 1)/; s/(180 30 1)/(130 21 1)/; s/(25 27 1)/(17 19 1)/; s/(25 30 1)/(17 21 1)/' system/blockMeshDict
    )
    prepare "$M/pitzDailyCoarse"
    foamDictionary -entry writePrecision -set 15 "$M/pitzDailyCoarse/system/controlDict" >/dev/null
    for m in interpolate cellPointInterpolate; do
        map_pair "map_pitzDaily_$m" "$M/pitzDailyCoarse" pass ../map-cases/pitzDaily -consistent -sourceTime latestTime -mapMethod $m
    done

    # 3D: sheared, graded box with a solved cavity flow onto another box.
    cp -r "$WORK/decompose-cases/box" "$M/box3s" 2>/dev/null || true
    if [ -d "$M/box3s" ]; then
        cp -r "$M/box3s" "$M/box3t"
        (
            cd "$M/box3s"
            rm -rf processor* 0.0* log.*
            sed -i 's/simpleGrading (1 1.5 1)/simpleGrading (2 1.5 0.5)/' system/blockMeshDict
            blockMesh >log.blockMesh 2>&1
            foamDictionary -entry endTime -set 0.02 system/controlDict >/dev/null
            foamDictionary -entry deltaT -set 0.01 system/controlDict >/dev/null
            foamDictionary -entry writeControl -set timeStep system/controlDict >/dev/null
            foamDictionary -entry writeInterval -set 2 system/controlDict >/dev/null
            icoFoam >log.icoFoam 2>&1
        )
        (
            cd "$M/box3t"
            rm -rf processor* 0.0* log.*
            sed -i 's/(12 10 9)/(9 13 11)/' system/blockMeshDict
            foamDictionary -entry writePrecision -set 15 system/controlDict >/dev/null
            blockMesh >log.blockMesh 2>&1
        )
        for m in interpolate mapNearest cellPointInterpolate; do
            map_pair "map_box3D_$m" "$M/box3t" pass ../map-cases/box3s -consistent -sourceTime latestTime -mapMethod $m
        done
    else
        echo "     (map_box3D skipped: run with the decompose section)"
    fi

    # Without -consistent (system/mapFieldsDict): a smaller cavity inside
    # the source whose lid patch is called "lid" (patchMap (lid movingWall))
    # and whose fixedWalls hold values (cuttingPatches (fixedWalls): faces
    # inside the source, on its internal faces, so the cell walk decides).
    cavity_variant "$M/sub" "17 23 1" "1 1 1" 0.08
    (
        cd "$M/sub"
        sed -i 's/movingWall/lid/' system/blockMeshDict 0/U 0/p
        blockMesh >log.blockMesh 2>&1
        foamDictionary -entry boundaryField.fixedWalls -set "{ type fixedValue; value uniform (0 0 0); }" 0/U >/dev/null
        foamDictionary -entry boundaryField.fixedWalls -set "{ type fixedValue; value uniform 0; }" 0/p >/dev/null
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object mapFieldsDict; }' \
            'patchMap (lid movingWall);' 'cuttingPatches (fixedWalls);' > system/mapFieldsDict
    )
    for m in interpolate mapNearest cellPointInterpolate; do
        map_pair "map_subMesh_$m" "$M/sub" pass ../map-cases/src -sourceTime latestTime -mapMethod $m
    done
    map_pair map_subMesh_control "$M/sub" fail ../map-cases/src -sourceTime latestTime
fi

# ---------------------------------------------------------------- checkMesh
# Runs both checkMesh on one copy of <dir> and compares the reports and the
# sets they write (tests/utilities/compare_check_mesh.py).
check_pair() {  # name dir expect [checkMesh args...]
    local name=$1 dir=$2 expect=$3
    shift 3
    local sets="$dir/constant/polyMesh/sets"
    local pp="$dir/postProcessing/checkMesh"
    rm -rf "$sets" "$WORK/$name.sets.of" "$WORK/$name.sets.vela" "$pp" "$WORK/$name.pp.of"
    (cd "$dir" && checkMesh "$@" >log.checkMesh.of 2>&1) || {
        echo "FAIL $name: OpenFOAM checkMesh failed"; fail=1; return; }
    [ -d "$sets" ] && mv "$sets" "$WORK/$name.sets.of"
    # -allGeometry: AMI weight sums (vtk surfaces), compared byte for byte.
    [ -d "$pp" ] && mv "$pp" "$WORK/$name.pp.of"
    if [ "$expect" = fail ]; then
        # Must-fail control: VelaCFD checks the mesh scaled by 1.001.
        (cd "$dir" && transformPoints -scale '(1.001 1.001 1.001)' >log.transformPoints 2>&1)
    fi
    (cd "$dir" && "$BUILD/vela" checkMesh "$@" >log.checkMesh.vela 2>&1) || {
        echo "FAIL $name: vela checkMesh failed:"; tail -3 "$dir/log.checkMesh.vela"; fail=1; return; }
    [ -d "$sets" ] && mv "$sets" "$WORK/$name.sets.vela"
    local out ok=1
    out=$(python3 "$HERE/compare_check_mesh.py" "$dir/log.checkMesh.of" "$dir/log.checkMesh.vela" \
        "$WORK/$name.sets.of" "$WORK/$name.sets.vela") || ok=0
    if [ -d "$WORK/$name.pp.of" ] || [ -d "$pp" ]; then
        diff -r "$WORK/$name.pp.of" "$pp" >/dev/null 2>&1 || { ok=0; out="$out
postProcessing/checkMesh files differ"; }
    fi
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; else echo "$out" | head -6; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected checkMesh; then
    C=$WORK/check-cases
    rm -rf "$C" && mkdir -p "$C"
    # name|tutorial|what it covers
    while IFS='|' read -r name tut; do
        cp -r "$TUT/$tut" "$C/$name"
        (
            cd "$C/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            if [ -f system/blockMeshDict ]; then blockMesh >log.blockMesh 2>&1; fi
            if [ -f elbow.msh ]; then fluentMeshToFoam elbow.msh >log.fluentMeshToFoam 2>&1; fi
            if [ -f system/snappyHexMeshDict ]; then snappyHexMesh -overwrite >log.snappyHexMesh 2>&1; fi
        )
        check_pair "checkMesh_$name" "$C/$name" pass -constant
        # Every topology and geometry check.
        check_pair "checkMeshAll_$name" "$C/$name" pass -constant -allGeometry -allTopology
    done <<'CASES'
pitzDaily|incompressible/simpleFoam/pitzDaily
elbow|incompressible/icoFoam/elbow
airFoil2D|incompressible/simpleFoam/airFoil2D
tank3D|multiphase/driftFluxFoam/RAS/tank3D
sphereTransport|finiteArea/sphereSurfactantFoam/sphereTransport
channel395|incompressible/pimpleFoam/LES/channel395
mixer|incompressible/SRFSimpleFoam/mixer
backwardFacingStep2D|incompressible/simpleFoam/backwardFacingStep2D
twoSimpleRotors|compressible/overRhoPimpleDyMFoam/twoSimpleRotors
DLR_A_LTS|combustion/reactingFoam/RAS/DLR_A_LTS
squareBend|incompressible/simpleFoam/squareBend
TJunctionArrhenius|incompressible/pimpleFoam/RAS/TJunctionArrheniusBirdCarreauTransport
nanoNozzle|discreteMethods/molecularDynamics/mdFoam/nanoNozzle
windshieldDefrost|heatTransfer/chtMultiRegionFoam/windshieldDefrost
iglooWithFridges|heatTransfer/buoyantBoussinesqSimpleFoam/iglooWithFridges
pipeCyclic|incompressible/simpleFoam/pipeCyclic
CASES
    # Start time instead of -constant.
    (cd "$C/pitzDaily" && cp -r 0.orig 0 2>/dev/null || true)
    check_pair checkMesh_pitzDailyStartTime "$C/pitzDaily" pass
    # -writeFields '(nonOrthoAngle)': the log, then the field written to 0/
    # (without its banner).
    nf=$C/pitzDaily/0/nonOrthoAngle
    rm -f "$nf"
    check_pair checkMesh_writeFields "$C/pitzDaily" pass -writeFields '(nonOrthoAngle)'
    if [ -f "$nf" ]; then
        # check_pair ran OpenFOAM first: rerun it alone for its field.
        mv "$nf" "$WORK/nonOrthoAngle.vela"
        (cd "$C/pitzDaily" && checkMesh -writeFields '(nonOrthoAngle)' >log.checkMesh.of 2>&1)
        rm -rf "$C/pitzDaily/constant/polyMesh/sets"
        if cmp -s <(sed '1,/^\\\*-/d' "$nf") <(sed '1,/^\\\*-/d' "$WORK/nonOrthoAngle.vela"); then
            echo "ok   checkMesh_writeFieldsFile"
        else
            echo "FAIL checkMesh_writeFieldsFile: 0/nonOrthoAngle differs"; fail=1
        fi
        rm -f "$nf"
    else
        echo "FAIL checkMesh_writeFieldsFile: no 0/nonOrthoAngle"; fail=1
    fi
    check_pair checkMesh_control "$C/pitzDaily" fail -constant
    # Two blocks with a pulled-in corner: negative volumes, non-orthogonality
    # errors, wrong pyramids, skew/warped/concave faces and every set; the
    # second, milder twist keeps all volumes positive.
    k=0
    for twist in '(1 1 0.8)|(1.5 1.15 0.35)' '(1 1 0.6)|(1.4 1.15 0.5)'; do
        k=$((k + 1))
        w=$C/warp$k
        rm -rf "$w" && mkdir -p "$w/constant" && cp -r "$C/pitzDaily/system" "$w/system"
        cat >"$w/system/blockMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices
(
    (0 0 0) (1 0 0) ${twist%|*} (0 1 0)
    (0 0 1) (1 0 1) ${twist#*|} (0 1 1)
    (2 0 0) (2 1 0) (2 0 1) (2.2 1 1.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 4 3) simpleGrading (20 1 1)
    hex (1 8 9 2 5 10 11 6) (3 4 3) simpleGrading (0.005 1 1)
);
boundary
(
    walls { type wall; faces ((0 4 7 3) (8 9 11 10) (0 1 5 4) (1 8 10 5) (3 7 6 2)
        (2 6 11 9) (0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
EOF
        (cd "$w" && blockMesh >log.blockMesh 2>&1)
        check_pair "checkMeshAll_warp$k" "$w" pass -constant -allGeometry -allTopology
    done
    check_pair checkMeshAll_control "$w" fail -constant -allGeometry -allTopology
fi

# ---------------------------------------------------------------- foamToVTK
# Runs both foamToVTK on copies of <dir>; every file they write must be
# identical. With expect = fail, VelaCFD gets -no-point-data in addition.
vtk_pair() {  # name dir expect [foamToVTK args...]
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    mkdir -p "$WORK/$name.of" "$WORK/$name.vela"
    # Same case directory name on both sides (it names the files).
    cp -r "$dir" "$WORK/$name.of/"
    cp -r "$dir" "$WORK/$name.vela/"
    local c
    c=$(basename "$dir")
    rm -rf "$WORK/$name.of/$c/VTK" "$WORK/$name.vela/$c/VTK"
    local vargs=("$@") vtk=VTK prev=""
    for a in "$@"; do [ "$prev" = -name ] && vtk=$a; prev=$a; done
    if [ "$expect" = fail ]; then vargs+=(-no-point-data); fi
    (cd "$WORK/$name.of/$c" && foamToVTK "$@" >log.foamToVTK 2>&1) || {
        echo "FAIL $name: OpenFOAM foamToVTK failed"; fail=1; return; }
    (cd "$WORK/$name.vela/$c" && "$BUILD/vela" foamToVTK "${vargs[@]}" >log.foamToVTK 2>&1) || {
        echo "FAIL $name: vela foamToVTK failed:"; tail -3 "$WORK/$name.vela/$c/log.foamToVTK"; fail=1; return; }
    local out ok=1
    out=$(diff -r "$WORK/$name.of/$c/$vtk" "$WORK/$name.vela/$c/$vtk" 2>&1) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then
            echo "ok   $name ($(find "$WORK/$name.of/$c/$vtk" -type f | wc -l) files)"
        else
            echo "$out" | head -5; echo "FAIL $name"; fail=1
        fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected foamToVTK; then
    V=$WORK/vtk-cases
    rm -rf "$V" && mkdir -p "$V"
    run_steps() {  # dir solver endTime writeInterval
        (
            cd "$1"
            foamDictionary -entry functions -remove system/controlDict >/dev/null 2>&1 || true
            foamDictionary -entry endTime -set "$3" system/controlDict >/dev/null
            foamDictionary -entry writeInterval -set "$4" system/controlDict >/dev/null
            "$2" >log.solver 2>&1
        )
    }
    # cavity solved to t = 0.1 (time index from uniform/time), plus
    # symmetric tensor, tensor and nonuniform scalar fields in 0/.
    if [ -d "$TUT/incompressible/icoFoam/cavity/cavity" ]; then
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$V/cavity"
    else
        cp -r "$TUT/incompressible/icoFoam/cavity" "$V/cavity"
    fi
    prepare "$V/cavity"
    run_steps "$V/cavity" icoFoam 0.1 20
    python3 - "$V/cavity/0" <<'PY'
import random, sys
random.seed(1)
for cls, n, name in [("volSymmTensorField", 6, "S"), ("volTensorField", 9, "T"), ("volScalarField", 1, "s")]:
    kind = {1: "scalar", 6: "symmTensor", 9: "tensor"}[n]
    tup = lambda: ("(%s)" % " ".join("%.6g" % random.uniform(-1, 1) for _ in range(n))) if n > 1 else "%.6g" % random.uniform(-1, 1)
    one = "(%s)" % " ".join(str(k + 1) for k in range(n)) if n > 1 else "3"
    with open("%s/%s" % (sys.argv[1], name), "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class %s; object %s; }\n" % (cls, name))
        f.write("dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<%s> 400 (\n" % kind)
        f.write("\n".join(tup() for _ in range(400)))
        f.write("\n);\nboundaryField { movingWall { type fixedValue; value uniform %s; } "
                "fixedWalls { type zeroGradient; } frontAndBack { type empty; } }\n" % one)
PY
    vtk_pair vtk_cavity "$V/cavity" pass
    vtk_pair vtk_cavityAscii "$V/cavity" pass -ascii
    vtk_pair vtk_control "$V/cavity" fail -ascii

    # pitzDaily after 20 simpleFoam iterations (wall functions), with the
    # selection options.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$V/pitzDaily"
    prepare "$V/pitzDaily"
    run_steps "$V/pitzDaily" simpleFoam 20 10
    vtk_pair vtk_pitzDaily "$V/pitzDaily" pass -ascii
    vtk_pair vtk_pitzDailyFields "$V/pitzDaily" pass -ascii -noZero -fields '(U k)' -no-point-data
    vtk_pair vtk_pitzDailyPatches "$V/pitzDaily" pass -latestTime -patches '(inlet outlet)' -no-internal
    vtk_pair vtk_pitzDailyExclude "$V/pitzDaily" pass -ascii -time '5:15' -excludePatches '(".*Wall")' -fields '("n.*")'
    vtk_pair vtk_pitzDailyName "$V/pitzDaily" pass -ascii -time ':10' -no-boundary -name out

    # Polyhedra: iglooWithFridges from snappyHexMesh.
    cp -rL "$TUT/heatTransfer/buoyantBoussinesqSimpleFoam/iglooWithFridges" "$V/igloo"
    (cd "$V/igloo" && blockMesh >log.blockMesh 2>&1 && snappyHexMesh -overwrite >log.snappyHexMesh 2>&1)
    vtk_pair vtk_igloo "$V/igloo" pass

    # Translational cyclics (channel395) and rotational ones (SRF mixer
    # after 5 iterations): point values join both sides.
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$V/channel395"
    prepare "$V/channel395"
    vtk_pair vtk_channel395 "$V/channel395" pass -ascii
    cp -r "$TUT/incompressible/SRFSimpleFoam/mixer" "$V/mixer"
    prepare "$V/mixer"
    run_steps "$V/mixer" SRFSimpleFoam 5 5
    vtk_pair vtk_mixer "$V/mixer" pass -ascii -latestTime
fi

# ---------------------------------------------------------------- topoSet
# Runs both topoSet on copies of <dir> (mesh already made) with the given
# dictionary; every set and zone must hold the same labels and flips
# (tests/utilities/compare_topo_set.py). With expect = fail, the VelaCFD
# copy of the dictionary has 0.1 changed to 0.099.
topo_pair() {  # name dir expect dict [region]
    local name=$1 dir=$2 expect=$3 dict=$4 region=${5:-}
    local ropt=() pm=constant/polyMesh
    [ -n "$region" ] && ropt=(-region "$region") && pm=constant/$region/polyMesh
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    [ "$expect" = pass ] || sed -i 's/0\.1 /0.099 /g' "$WORK/$name.vela/$dict"
    (cd "$WORK/$name.of" && topoSet "${ropt[@]}" -dict "$dict" >log.topoSet 2>&1) || {
        echo "FAIL $name: OpenFOAM topoSet failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" topoSet "${ropt[@]}" -dict "$dict" >log.topoSet 2>&1) || {
        echo "FAIL $name: vela topoSet failed:"; tail -3 "$WORK/$name.vela/log.topoSet"; fail=1; return; }
    local out ok=1
    out=$(python3 "$HERE/compare_topo_set.py" "$WORK/$name.of/$pm" "$WORK/$name.vela/$pm") || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then
            echo "ok   $name ($(find "$WORK/$name.of/$pm/sets" -type f 2>/dev/null | wc -l) sets)"
        else
            echo "$out" | head -5; echo "FAIL $name"; fail=1
        fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected topoSet; then
    S=$WORK/topo-cases
    rm -rf "$S" && mkdir -p "$S"
    # Every action and the cell, face, point and zone sources on pitzDaily;
    # the second dictionary works on the sets and zones of the first.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    prepare "$S/pitzDaily"
    cat >"$S/pitzDaily/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0 -0.01 -1) (0.1 0.01 1); }
    { name c1; type cellSet; action add; source sphereToCell; centre (0.2 0 0); radius 0.01; }
    { name c1; type cellSet; action subtract; source boxToCell; box (0.05 -1 -1) (0.06 1 1); }
    { name c2; type cellSet; action new; set c1; source cellToCell; }
    { name c2; type cellSet; action invert; }
    { name f1; type faceSet; action new; source patchToFace; patch inlet; }
    { name f2; type faceSet; action new; source cellToFace; set c1; option all; }
    { name f3; type faceSet; action new; source cellToFace; set c1; option both; }
    { name p1; type pointSet; action new; source cellToPoint; set c1; option all; }
    { name p2; type pointSet; action new; source faceToPoint; set f1; option all; }
    { name p3; type pointSet; action new; source boxToPoint; box (0 -0.01 -1) (0.1 0.01 1); }
    { name c3; type cellSet; action new; source pointToCell; set p3; option any; }
    { name c4; type cellSet; action new; source faceToCell; set f1; option owner; }
    { name z1; type cellZoneSet; action new; source setToCellZone; set c1; }
    { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet f3; }
    { name c5; type cellSet; action new; source boxToCell; box (0 -1 -1) (1 1 1); }
    { name c5; type cellSet; action subset; source boxToCell; box (0.1 -1 -1) (0.2 1 1); }
    { name c6; type cellSet; action new; source zoneToCell; zone z1; }
    { name c7; type cellSet; action new; source regionToCell; set c2; insidePoints ((0.25 0 0)); }
    { name c2; type cellSet; action remove; }
);
DICT
    topo_pair topoSet_pitzDaily "$S/pitzDaily" pass system/topoSetDict
    topo_pair topoSet_control "$S/pitzDaily" fail system/topoSetDict
    cp -r "$WORK/topoSet_pitzDaily.of" "$S/pitzDaily2"
    cat >"$S/pitzDaily2/system/topoSetDict2" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name fz2; type faceZoneSet; action new; source setsToFaceZone; faceSet f3; cellSet c1; }
    { name fz3; type faceZoneSet; action new; source setsToFaceZone; sourceInfo { faceSet f2; cellSet c1; flip true; } }
    { name pz; type pointZoneSet; action new; source setToPointZone; set p2; }
    { name z1; type cellZoneSet; action add; source setToCellZone; set c4; }
    { name z1; type cellZoneSet; action subtract; source setToCellZone; set c3; }
    { name fz; type faceZoneSet; action invert; }
    { name fz4; type faceZoneSet; action new; source faceZoneToFaceZone; zone fz2; }
    { name p4; type pointSet; action new; source zoneToPoint; zone pz; }
    { name p4; type pointSet; action add; source nearestToPoint; points ((0.1 0 0) (0.2 0.01 0)); }
    { name p4; type pointSet; action add; source labelToPoint; value (1 2 3); }
    { name f5; type faceSet; action new; source pointToFace; set p1; option all; }
    { name f6; type faceSet; action new; source pointToFace; set p1; option edge; }
    { name c7; type cellSet; action new; source pointToCell; set p2; option edge; }
    { name p5; type pointSet; action new; source pointToPoint; set p2; }
    { name p5; type pointSet; action clear; }
    { name z2; type cellZoneSet; action new; source setToCellZone; set c3; }
    { name z2; type cellZoneSet; action remove; }
);
DICT
    topo_pair topoSet_pitzDailyZones "$S/pitzDaily2" pass system/topoSetDict2

    # -region: the mesh in constant/fluid, the dictionary in system/fluid.
    cp -r "$S/pitzDaily" "$S/pitzDailyRegion"
    mkdir -p "$S/pitzDailyRegion/constant/fluid" "$S/pitzDailyRegion/system/fluid"
    mv "$S/pitzDailyRegion/constant/polyMesh" "$S/pitzDailyRegion/constant/fluid/"
    rm -rf "$S/pitzDailyRegion/constant/fluid/polyMesh/sets"
    cp "$S/pitzDaily/system/fvSchemes" "$S/pitzDaily/system/fvSolution" "$S/pitzDailyRegion/system/fluid/"
    cat >"$S/pitzDailyRegion/system/fluid/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0 -0.01 -1) (0.1 0.01 1); }
    { name b1; type faceSet; action new; source boundaryToFace; }
    { name z1; type cellZoneSet; action new; source setToCellZone; set c1; }
    { name s1; type cellSet; action new; source labelToCell; value (3 1 2); }
);
DICT
    # (-dict system/topoSetDict of region fluid is system/fluid/topoSetDict.)
    topo_pair topoSet_region "$S/pitzDailyRegion" pass system/topoSetDict fluid

    # Tutorial dictionaries (meshes from blockMesh): zones in binary cases,
    # empty zones, regionToCell on overset meshes, faceZones for baffles.
    while IFS='|' read -r name tut dict; do
        cp -rL "$TUT/$tut" "$S/$name"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
            blockMesh >log.blockMesh 2>&1
        )
        topo_pair "topoSet_$name" "$S/$name" pass "system/$dict"
    done <<'CASES'
smallPoolFire3D|combustion/fireFoam/LES/smallPoolFire3D|topoSetDict
multiRegionHeater|heatTransfer/chtMultiRegionFoam/multiRegionHeater|topoSetDict
simpleCar|incompressible/simpleFoam/simpleCar|topoSetDict
throttle|multiphase/cavitatingFoam/LES/throttle|topoSetDict.1
filter|lagrangian/reactingParcelFoam/filter|topoSetDict
turbineSiting|incompressible/simpleFoam/turbineSiting|topoSetDict
twoSimpleRotors|incompressible/overPimpleDyMFoam/twoSimpleRotors|topoSetDict
overHeatTransfer|basic/overLaplacianDyMFoam/heatTransfer|topoSetDict
addLayersToFaceZone|mesh/snappyHexMesh/addLayersToFaceZone|topoSetDict
porousBlockage|incompressible/pisoFoam/laminar/porousBlockage|topoSetDict
TJunctionFan|incompressible/pimpleFoam/RAS/TJunctionFan|topoSetDict
oscillatingInletACMI2D|incompressible/pimpleFoam/RAS/oscillatingInletACMI2D|topoSetDict
CASES
fi

# Runs both createPatch on copies <name>.of / <name>.vela of <dir> and
# compares the polyMesh they write (in <out>, relative to the case).
# expect = fail renames the first patch the VelaCFD dictionary creates.
patch_pair() {  # name dir expect out [createPatch arguments...]
    local name=$1 dir=$2 expect=$3 out=$4
    shift 4
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    [ "$expect" = pass ] || sed -i '0,/name \+[A-Za-z]\+;/s/name \+\([A-Za-z]\+\);/name \1X;/' \
        "$WORK/$name.vela/system/createPatchDict"
    (cd "$WORK/$name.of" && createPatch "$@" >log.createPatch 2>&1) || {
        echo "FAIL $name: OpenFOAM createPatch failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" createPatch "$@" >log.createPatch 2>&1) || {
        echo "FAIL $name: vela createPatch failed:"; tail -3 "$WORK/$name.vela/log.createPatch"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_create_patch.py" "$WORK/$name.of/$out" "$WORK/$name.vela/$out") || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then
            echo "ok   $name ($(sed -n '/^[0-9]/{p;q}' "$WORK/$name.of/$out/boundary") patches)"
        else
            echo "$res" | head -5; echo "FAIL $name"; fail=1
        fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected createPatch; then
    S=$WORK/patch-cases
    rm -rf "$S" && mkdir -p "$S"
    # pitzDaily: patches merged into a new wall patch, a face set (from
    # topoSet) into a new patch, emptied patches removed.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    prepare "$S/pitzDaily"
    cat >"$S/pitzDaily/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name fs; type faceSet; action new; source boxToFace; box (0.1 -1 -1) (0.2 1 1); }
    { name fs; type faceSet; action subset; source patchToFace; patch frontAndBack; }
);
DICT
    cat >"$S/pitzDaily/system/createPatchDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name walls; patchInfo { type wall; } constructFrom patches; patches (upperWall "lower.*"); }
    { name mid; patchInfo { type patch; } constructFrom set; set fs; }
);
DICT
    (cd "$S/pitzDaily" && topoSet >log.topoSet 2>&1)
    patch_pair createPatch_pitzDaily "$S/pitzDaily" pass constant/polyMesh -overwrite
    patch_pair createPatch_control "$S/pitzDaily" fail constant/polyMesh -overwrite
    patch_pair createPatch_pitzDailyTime "$S/pitzDaily" pass 1/polyMesh

    # Patch types: the boundary entries each type writes back.
    mkdir -p "$S/types/system" "$S/types/constant"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/types/system/"
    cat >"$S/types/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (3 3 3) simpleGrading (1 1 1));
boundary
(
    x0 { type patch; faces ((0 4 7 3)); }
    x1 { type patch; faces ((1 2 6 5)); }
    y0 { type patch; faces ((0 1 5 4)); }
    y1 { type patch; faces ((3 7 6 2)); }
    z0 { type patch; faces ((0 3 2 1)); }
    z1 { type patch; faces ((4 5 6 7)); }
);
DICT
    (cd "$S/types" && blockMesh >log.blockMesh 2>&1)
    cp -r "$S/types" "$S/types2"
    cat >"$S/types/system/createPatchDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name A; patchInfo { type patch; junk 1; physicalType foo; transform rotational; inGroups (g1 g2); } constructFrom patches; patches (x0); }
    { name B; patchInfo { type wall; junk 1; inGroups (g1); } constructFrom patches; patches (y0); }
    { name C; patchInfo { type cyclicAMI; neighbourPatch D; transform noOrdering; junk 2; } constructFrom patches; patches (x1); }
    { name D; patchInfo { type cyclicAMI; neighbourPatch C; transform noOrdering; matchTolerance 0.001; } constructFrom patches; patches (y1); }
    { name E; patchInfo { type overset; junk 1; } constructFrom patches; patches (z0); }
    { name z1; patchInfo { type wall; } constructFrom patches; patches (); }
);
DICT
    cat >"$S/types2/system/createPatchDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name A; patchInfo { type cyclicAMI; neighbourPatch B; transform rotational; rotationAxis (0 0 1); rotationCentre (0.5 0.5 0); inGroups (g1); lowWeightCorrection 0.2; requireMatch false; method mapNearestAMI; junk 3; } constructFrom patches; patches (x0); }
    { name B; patchInfo { type cyclicAMI; neighbourPatch A; transform rotational; rotationAxis (0 0 1); rotationCentre (0.5 0.5 0); } constructFrom patches; patches (y0); }
    { name C; patchInfo { type symmetry; junk 1; } constructFrom patches; patches (x1); }
    { name D; patchInfo { type mappedPatch; sampleMode nearestCell; samplePatch C; offsetMode uniform; offset (0 0 0); junk 2; } constructFrom patches; patches (y1); }
    { name E; patchInfo { type symmetryPlane; inGroups (g3); } constructFrom patches; patches (z0); }
    { name F; patchInfo { type mappedWall; sampleMode nearestPatchFace; sampleRegion r; samplePatch C; } constructFrom patches; patches (z1); }
);
DICT
    patch_pair createPatch_types "$S/types" pass constant/polyMesh -overwrite
    patch_pair createPatch_types2 "$S/types2" pass constant/polyMesh -overwrite

    # Cyclic pair from two patches of a two-block box whose neighbour half
    # is in another order and starts its faces at other vertices: the
    # neighbour faces are reordered and rotated to match the owner half.
    mkdir -p "$S/cyclic/system" "$S/cyclic/constant"
    cp "$S/types/system/"{controlDict,fvSchemes,fvSolution} "$S/cyclic/system/"
    cat >"$S/cyclic/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1)
          (0 2 0) (1 2 0) (0 2 1) (1 2 1));
blocks (hex (0 1 2 3 4 5 6 7) (4 3 2) simpleGrading (2 1.5 1)
        hex (2 9 8 3 6 11 10 7) (2 4 2) simpleGrading (1 0.5 1));
boundary
(
    left { type patch; faces ((0 4 7 3) (3 7 10 8)); }
    right { type patch; faces ((9 11 6 2) (2 6 5 1)); }
    walls { type wall; faces ((8 10 11 9) (1 5 4 0) (0 3 2 1) (4 5 6 7) (3 8 9 2) (7 6 11 10)); }
);
DICT
    cat >"$S/cyclic/system/createPatchDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name cycL; patchInfo { type cyclic; neighbourPatch cycR; } constructFrom patches; patches (left); }
    { name cycR; patchInfo { type cyclic; neighbourPatch cycL; } constructFrom patches; patches (right); }
);
DICT
    (cd "$S/cyclic" && blockMesh >log.blockMesh 2>&1)
    python3 - "$S/cyclic/constant/polyMesh/faces" <<'PY'
import re, sys
lines = open(sys.argv[1]).read().split("\n")
idx = [k for k, l in enumerate(lines) if re.match(r"^\d+\(", l)]
for j, k in enumerate(idx[92:102]):  # patch right: faces 92-101
    v = re.findall(r"\d+", lines[k][2:])
    r = j % 3 + 1
    lines[k] = "4(" + " ".join(v[r:] + v[:r]) + ")"
open(sys.argv[1], "w").write("\n".join(lines))
PY
    patch_pair createPatch_cyclic "$S/cyclic" pass constant/polyMesh -overwrite

    # Tutorial dictionaries, on the mesh the tutorial builds before
    # createPatch: binary cases, face sets, zones, rotational cyclicSlip,
    # meshes that are not yet upper-triangular (extrudeMesh).
    while IFS='|' read -r name tut prep args; do
        cp -rL "$TUT/$tut" "$S/$name"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
            eval "$prep" >log.prep 2>&1
        ) || { echo "FAIL createPatch_$name: preparing the mesh failed"; fail=1; continue; }
        # shellcheck disable=SC2086
        patch_pair "createPatch_$name" "$S/$name" pass constant/polyMesh $args
    done <<'CASES'
iobasin|multiphase/interIsoFoam/iobasin|blockMesh|-overwrite
smallPoolFire2D|combustion/fireFoam/LES/smallPoolFire2D|blockMesh && topoSet|-overwrite
smallPoolFire3D|combustion/fireFoam/LES/smallPoolFire3D|blockMesh && topoSet|-overwrite
simpleCar|incompressible/simpleFoam/simpleCar|blockMesh && topoSet|-overwrite
flameSpreadPanel|combustion/fireFoam/LES/flameSpreadWaterSuppressionPanel|blockMesh && topoSet|-overwrite
sphereDrop|multiphase/compressibleInterDyMFoam/laminar/sphereDrop|blockMesh && topoSet|-overwrite
twoPhasePachuka|multiphase/MPPICInterFoam/twoPhasePachuka|m4 system/pachuka.m4 > system/blockMeshDict && blockMesh && topoSet|-overwrite
ellipsekkLOmega|incompressible/pimpleFoam/RAS/ellipsekkLOmega|blockMesh && transformPoints -scale '(1.6666 1 1)' && mirrorMesh -dict system/mirrorMeshDict.X -overwrite && mirrorMesh -dict system/mirrorMeshDict.Y -overwrite && topoSet|-overwrite
oscillatingBox|multiphase/potentialFreeSurfaceDyMFoam/oscillatingBox|blockMesh && topoSet && subsetMesh -overwrite c0 -patch floatingObject && topoSet -dict system/topoSetDict-selectBottom|-overwrite
cylinderMesh|incompressible/overPimpleDyMFoam/cylinder/cylinderMesh|extrudeMesh|-overwrite
annularCombustor|combustion/XiDyMFoam/annularCombustorTurbine|blockMesh|-dict system/createPatchDict.cyclic -overwrite
CASES
fi

# Runs both blockMesh on copies <name>.of / <name>.vela of <dir> and
# compares the polyMesh they write. expect = fail changes the first
# simpleGrading ratio of VelaCFD's dictionary by 1%.
block_pair() {  # name dir expect
    local name=$1 dir=$2 expect=$3
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -rL "$dir" "$WORK/$name.of"
    (
        cd "$WORK/$name.of"
        find . -name '*.gz' -exec gunzip -f {} +
        rm -rf constant/polyMesh
        sed -i '/^functions/,$d' system/controlDict
    )
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    [ "$expect" = pass ] || sed -i '0,/simpleGrading (1 /s/simpleGrading (1 /simpleGrading (1.01 /' \
        "$WORK/$name.vela/system/blockMeshDict"
    (cd "$WORK/$name.of" && blockMesh >log.blockMesh 2>&1) || {
        echo "FAIL $name: OpenFOAM blockMesh failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1) || {
        echo "FAIL $name: vela blockMesh failed:"; tail -3 "$WORK/$name.vela/log.blockMesh"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_block_mesh.py" "$WORK/$name.of/constant/polyMesh" \
        "$WORK/$name.vela/constant/polyMesh") || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name (${res##*(}"; else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected blockMesh; then
    S=$WORK/block-cases
    rm -rf "$S" && mkdir -p "$S"
    # Synthetic blocks: point numbering across blocks, boundary face order
    # on every block face, a distorted block with 12 edge gradings, curved
    # edges (arcs, polyLine, spline), multi-grading cell counts, default
    # faces and arcs whose middle point is off the short arc.
    newcase() {  # name; blockMeshDict body on stdin
        mkdir -p "$S/$1/system" "$S/$1/constant"
        cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/$1/system/"
        { echo 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }'; cat; } \
            >"$S/$1/system/blockMeshDict"
    }
    newcase twoBlocks <<'DICT'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) (2 0 0) (2 1 0) (2 0 1) (2 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (2 2 1) simpleGrading (1 1 1) hex (1 8 9 2 5 10 11 6) zone1 (2 2 1) simpleGrading (1 1 1));
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((8 9 11 10)); }
    rest { type wall; faces ((0 1 5 4) (1 8 10 5) (3 7 6 2) (2 6 11 9) (0 3 2 1) (1 2 9 8) (4 5 6 7) (5 10 11 6)); }
);
DICT
    newcase faces <<'DICT'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (2 3 4) simpleGrading (1 1 1));
boundary
(
    xm { type patch; faces ((7 3 0 4)); }
    xp { type patch; faces ((1 2 6 5)); }
    yp { type patch; faces ((3 7 6 2)); }
    zm { type patch; faces ((0 3 2 1)); }
);
DICT
    newcase edgeGrading <<'DICT'
vertices ((0 0 0) (1.2 0.1 0) (1.3 1.1 0.2) (0.1 0.9 0) (0 0.1 1) (1.1 0 1.3) (1.4 1.2 1.1) (0.2 1 0.9));
blocks (hex (0 1 2 3 4 5 6 7) (4 5 6) edgeGrading (2 3 0.5 4  1.5 0.3 5 2.5  3 0.7 1.8 6));
boundary ();
DICT
    newcase curvedEdges <<'DICT'
vertices ((0 0 0) (1.2 0.1 0) (1.3 1.1 0.2) (0.1 0.9 0) (0 0.1 1) (1.1 0 1.3) (1.4 1.2 1.1) (0.2 1 0.9));
blocks (hex (0 1 2 3 4 5 6 7) (4 5 6) edgeGrading (2 3 0.5 4  1.5 0.3 5 2.5  3 0.7 1.8 6));
edges
(
    arc 0 1 (0.6 -0.2 0.05)
    arc 2 3 (0.7 1.3 0.1)
    polyLine 1 5 ((1.3 0.05 0.4) (1.25 0.1 0.8))
    spline 4 7 ((0.1 0.4 1.1) (0.15 0.7 0.95))
);
boundary ();
DICT
    newcase multiGrading <<'DICT'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks
(
    hex (0 1 2 3 4 5 6 7) (17 13 10) simpleGrading
    (((0.2 0.3 4) (0.6 0.4 1) (0.2 0.3 0.25)) ((1 0.27 3) (2 0.5 1) (1 0.23 0.5)) ((0.3 0.44 1) (0.3 0.12 1) (0.4 0.44 1)))
);
boundary ();
DICT
    newcase arcSides <<'DICT'
vertices ((1 0 0) (2 0 0) (0 2 0) (0 1 0) (1 0 1) (2 0 1) (0 2 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (1 8 1) simpleGrading (1 1 1));
edges ( arc 0 3 (-1 0 0) arc 4 7 (0 -1 1) );
boundary ( walls { type wall; faces ((0 4 7 3)); } );
DICT
    newcase defaultFaces <<'DICT'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (2 3 4) simpleGrading (1 1 1));
defaultPatch { name sides; type wall; }
boundary ( top { type patch; faces ((4 5 6 7)); } );
DICT
    # Projected vertices and edges: a graded block on a tilted cylinder, a
    # quarter shell on a sphere (both edge directions).
    newcase projectCylinder <<'DICT'
geometry { cyl { type cylinder; point1 (0.1 -0.2 -2); point2 (-0.1 0.3 2); radius 1.3; } }
vertices
(
    project (1.4 0.1 0) (cyl) project (0.2 1.5 0.1) (cyl) (0.1 0.5 0.1) (0.6 0.1 0)
    project (1.3 0.2 0.6) (cyl) project (0.1 1.4 0.7) (cyl) (0.1 0.5 0.7) (0.6 0.1 0.6)
);
blocks (hex (0 1 2 3 4 5 6 7) (9 3 2) simpleGrading (3 1 0.5));
edges ( project 0 1 (cyl) project 5 4 (cyl) );
boundary ();
DICT
    newcase projectSphere <<'DICT'
geometry { ball { type sphere; centre (0.1 0 -0.1); radius 2; } }
vertices
(
    (1 0 0) (0 1 0) (0 1 1) (1 0 1)
    project (2 0 0) (ball) project (0 2 0) (ball) project (0 2 1.5) (ball) project (2 0 1.5) (ball)
);
blocks (hex (0 1 2 3 4 5 6 7) (7 5 3) simpleGrading (1 2 1));
edges ( project 4 5 (ball) project 6 5 (ball) project 7 6 (ball) project 4 7 (ball) );
boundary ();
DICT
    # mergePatchPairs: blocks with non-matching faces, the slave patch
    # larger than the master (uncovered slave faces stay, the master patch
    # and the empty patch go).
    newcase mergePairs <<'DICT'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.3) (1 0 0.3) (1 1 0.3) (0 1 0.3)
          (1 -0.1 0) (2 -0.1 0) (2 1.05 0) (1 1.05 0) (1 -0.1 0.3) (2 -0.1 0.3) (2 1.05 0.3) (1 1.05 0.3));
blocks (hex (0 1 2 3 4 5 6 7) (3 4 2) simpleGrading (1 2 1) hex (8 9 10 11 12 13 14 15) (2 7 3) simpleGrading (1 1 1));
boundary
(
    mA { type patch; faces ((1 2 6 5)); }
    sB { type patch; faces ((8 12 15 11)); }
    unused { type wall; faces (); }
);
mergePatchPairs ((mA sB));
DICT
    # Projected faces: alone, with projected (reversed, graded) edges, and on
    # a cylinder side with a graded block.
    newcase projectFace <<'DICT'
geometry { ball { type sphere; origin (0.1 0 -0.1); radius 2; } }
vertices ( (1 0 0) (0 1 0) (0 1 1) (1 0 1) project (2 0 0) (ball) project (0 2 0) (ball) project (0 2 1.5) (ball) project (2 0 1.5) (ball) );
blocks (hex (0 1 2 3 4 5 6 7) (7 5 3) simpleGrading (1 2 1));
faces ( project (4 5 6 7) ball );
boundary ();
DICT
    newcase projectFaceEdges <<'DICT'
geometry { ball { type sphere; origin (0.1 0 -0.1); radius 2; } }
vertices ( (1 0 0) (0 1 0) (0 1 1) (1 0 1) project (2 0 0) (ball) project (0 2 0) (ball) project (0 2 1.5) (ball) project (2 0 1.5) (ball) );
blocks (hex (0 1 2 3 4 5 6 7) (7 5 3) simpleGrading (1 2 1));
edges ( project 4 5 (ball) project 6 5 (ball) project 7 6 (ball) project 4 7 (ball) );
faces ( project (7 6 5 4) ball );
boundary ();
DICT
    newcase projectCylinderFace <<'DICT'
geometry { cyl { type cylinder; point1 (0.1 -0.2 -2); point2 (-0.1 0.3 2); radius 1.3; } }
vertices
(
    project (1.4 0.1 0) (cyl) project (0.2 1.5 0.1) (cyl) (0.1 0.5 0.1) (0.6 0.1 0)
    project (1.3 0.2 0.6) (cyl) project (0.1 1.4 0.7) (cyl) (0.1 0.5 0.7) (0.6 0.1 0.6)
);
blocks (hex (0 1 2 3 4 5 6 7) (9 3 4) simpleGrading (3 1 0.5));
edges ( project 0 1 (cyl) project 5 4 (cyl) );
faces ( project (0 1 5 4) cyl );
boundary ();
DICT
    # Named vertices and blocks in blocks, edges, projected faces and patch
    # faces, and (block face) patch faces.
    newcase named <<'DICT'
geometry { ball { type sphere; origin (0.1 0 -0.1); radius 2; } }
vertices ( name a (1 0 0) name b (0 1 0) (0 1 1) name d (1 0 1) name e project (2 0 0) (ball) name f project (0 2 0) (ball)
           project (0 2 1.5) (ball) name h project (2 0 1.5) (ball) );
blocks ( name inner hex (a b 2 d e f 6 h) (7 5 3) simpleGrading (1 2 1) );
edges ( project e f (ball) arc a b (0.75 0.75 0) );
faces ( project (e f 6 h) ball );
boundary ( outer { type wall; faces ((inner 5)); } bottom { type patch; faces ((inner 4)); }
           side { type patch; faces ((inner 0) (b 2 6 f)); } );
DICT
    # Vertices and an edge projected onto the intersection of two surfaces.
    newcase twoSurfaces <<'DICT'
geometry { ball { type sphere; origin (0 0 0); radius 1.2; } cyl { type cylinder; point1 (0 0 -3); point2 (0 0 3); radius 1; } }
vertices ( (0.3 0 0) (0 0.3 0) (0 0.3 0.5) (0.3 0 0.5)
           project (1 0.05 0.1) (cyl) project (0 1 0) (cyl) project (0.1 1 0.8) (cyl ball) project (1.1 0.2 0.7) (cyl ball) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (1 1 1) );
edges ( project 4 5 (cyl) project 6 7 (cyl ball) project 7 4 (cyl) project 5 6 (cyl) );
faces ( project (4 5 6 7) cyl );
boundary ( );
DICT
    for c in twoBlocks faces edgeGrading curvedEdges multiGrading arcSides defaultFaces projectCylinder projectSphere \
        mergePairs projectFace projectFaceEdges projectCylinderFace named twoSurfaces; do
        block_pair "blockMesh_$c" "$S/$c" pass
    done
    block_pair blockMesh_control "$TUT/incompressible/icoFoam/cavity/cavity" fail

    # Every tutorial blockMeshDict: multi-block meshes, curved edges,
    # collapsed (wedge and prism) blocks, cyclic halves ordered, default
    # patches, mapped, overset (generic and loaded) and AMI patches, binary
    # meshes. Skipped: cases OpenFOAM's blockMesh cannot run here (#codeStream
    # needs a compiler); a refusal fails the gate. mergePatchPairs: LBend,
    # iobasin; projected faces: sphere, sphere7, sphere7ProjectedEdges;
    # triSurfaceMesh projection: both aerofoilNACA0012; pipe: named vertices
    # and blocks, plate and extrudedCircle geometry, projection onto two
    # surfaces, projectCurve edges.
    n_ok=0 n_skip=0 n_refused=0
    while read -r dict; do
        tut=${dict%/system/blockMeshDict}
        name=blockMesh_$(echo "${tut#"$TUT"/}" | tr '/' '_')
        [ -f "$tut/system/controlDict" ] || { n_skip=$((n_skip + 1)); continue; }
        case "$tut" in */lumpedPointMotion/*) n_skip=$((n_skip + 1)); continue ;; esac  # controlDict uses ${FOAM_EXECUTABLE}
        rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        cp -rL "$tut" "$WORK/$name.of"
        (
            cd "$WORK/$name.of"
            find . -name '*.gz' -exec gunzip -f {} +
            rm -rf constant/polyMesh
            sed -i '/^functions/,$d' system/controlDict
        )
        cp -r "$WORK/$name.of" "$WORK/$name.vela"
        if ! (cd "$WORK/$name.of" && blockMesh >log.blockMesh 2>&1); then
            n_skip=$((n_skip + 1)); continue
        fi
        rc=0
        (cd "$WORK/$name.vela" && "$BUILD/vela" blockMesh >log.blockMesh 2>&1) || rc=$?
        if [ $rc != 0 ]; then
            if grep -q "not supported" "$WORK/$name.vela/log.blockMesh"; then
                n_refused=$((n_refused + 1)); continue
            fi
            echo "FAIL $name: vela blockMesh failed:"; tail -3 "$WORK/$name.vela/log.blockMesh"; fail=1; continue
        fi
        if res=$(python3 "$HERE/compare_block_mesh.py" "$WORK/$name.of/constant/polyMesh" \
            "$WORK/$name.vela/constant/polyMesh"); then
            n_ok=$((n_ok + 1))
            rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        else
            echo "$res" | head -5; echo "FAIL $name"; fail=1
        fi
    done < <(find "$TUT" -path '*/system/blockMeshDict' | sort)
    if [ "$n_refused" = 0 ]; then
        echo "ok   blockMesh tutorials: $n_ok identical, $n_skip skipped"
    else
        echo "FAIL blockMesh tutorials: $n_refused refused (unsupported features)"; fail=1
    fi
fi

# Runs both subsetMesh with the given arguments on copies of <dir> and
# compares the whole case (compare_subset_mesh.py). expect = pass | fail;
# a fail control gives VelaCFD <vela-args> instead.
subset_pair() {  # name dir expect args [vela-args]
    local name=$1 dir=$2 expect=$3 args=$4 vargs=${5:-$4}
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    # shellcheck disable=SC2086
    (cd "$WORK/$name.of" && subsetMesh $args >log.subsetMesh 2>&1) || {
        echo "FAIL $name: OpenFOAM subsetMesh failed"; fail=1; return; }
    # shellcheck disable=SC2086
    local rc=0
    (cd "$WORK/$name.vela" && "$BUILD/vela" subsetMesh $vargs >log.subsetMesh 2>&1) || rc=$?
    if [ $rc = 2 ] && [ "${SUBSET_REFUSE_OK:-0}" = 1 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/log.subsetMesh")"
        rm -rf "$WORK/$name.of" "$WORK/$name.vela"; return
    fi
    [ $rc = 0 ] || {
        echo "FAIL $name: vela subsetMesh failed:"; tail -3 "$WORK/$name.vela/log.subsetMesh"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_subset_mesh.py" "$WORK/$name.of" "$WORK/$name.vela" log.subsetMesh pre.log log.topoSet log.blockMesh) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected subsetMesh; then
    S=$WORK/subset-cases
    rm -rf "$S" && mkdir -p "$S"
    # Cavity 5x5: a box of cells off the walls (exposed faces only), and one
    # touching the bottom wall (exposed faces appended to kept wall faces),
    # with a nonuniform field on 14 patch types.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/inner"
    sed -i 's/(20 20 1)/(5 5 1)/' "$S/inner/system/blockMeshDict"
    prepare "$S/inner"
    cp -r "$S/inner" "$S/wall"
    for c in inner:"(0.02 0.02 -1)" wall:"(0.02 -1 -1)"; do
        cat >"$S/${c%%:*}/system/topoSetDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c0; type cellSet; action new; source boxToCell; box ${c#*:} (0.08 0.07 1); }
    { name keep; type cellSet; action new; source boxToCell; box (0 0 -1) (0.05 0.05 1); }
    { name f0; type faceSet; action new; source cellToFace; set keep; option all; }
    { name p0; type pointSet; action new; source cellToPoint; set keep; option all; }
);
DICT
        (cd "$S/${c%%:*}" && topoSet >log.topoSet 2>&1)
    done
    python3 - "$S/wall/0" <<'PY'
import sys
d = sys.argv[1]
vals = " ".join(str(i + 1) for i in range(25))
types = {
    "fixedValue": "type fixedValue; value uniform 7;",
    "calculated": "type calculated; value uniform 7;",
    "inletOutlet": "type inletOutlet; inletValue uniform 7; value uniform 7;",
    "outletInlet": "type outletInlet; outletValue uniform 7;",
    "fixedGradient": "type fixedGradient; gradient uniform 2; value uniform 7;",
    "zeroGradient": "type zeroGradient;",
    "slip": "type slip;",
    "totalPressure": "type totalPressure; p0 uniform 7;",
    "uniformFixedValue": "type uniformFixedValue; uniformValue constant 7;",
    "fixedMean": "type fixedMean; meanValue 7; value uniform 7;",
    "nutkWallFunction": "type nutkWallFunction; value uniform 7;",
    "kqRWallFunction": "type kqRWallFunction; value uniform 7;",
}
for n, t in types.items():
    with open(f"{d}/f_{n}", "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class volScalarField; object f_%s; }\n"
                "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> 25 (%s);\n"
                "boundaryField { movingWall { type zeroGradient; } fixedWalls { %s } frontAndBack { type empty; } }\n"
                % (n, vals, t))
PY
    subset_pair subsetMesh_inner "$S/inner" pass "c0 -patch movingWall -overwrite"
    subset_pair subsetMesh_wallTypes "$S/wall" pass "c0 -patch fixedWalls"
    subset_pair subsetMesh_oldInternalFaces "$S/wall" pass "c0 -overwrite"
    subset_pair subsetMesh_resultTime "$S/wall" pass "c0 -patch fixedWalls -resultTime 3"
    subset_pair subsetMesh_control "$S/wall" fail "c0 -patch fixedWalls" "c0 -patch movingWall"
    # channel395 (two cyclic pairs, binary, #include'd field entries) at
    # 6x5x4 per block, keeping 2 of every 3 cells: cyclic faces whose
    # partner lost its cell become ordinary faces of the exposed patch
    # ("Uncoupled N faces"); also a cellSet, faceSet and pointSet subset in
    # hash order, and the per-class log.
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$S/cyc"
    sed -i 's/(40 25 30)/(6 5 4)/' "$S/cyc/system/blockMeshDict"
    (
        cd "$S/cyc" && rm -rf 0 && cp -r 0.orig 0 && blockMesh >log.blockMesh 2>&1 &&
            python3 - <<'PY' && topoSet >log.topoSet 2>&1
cells = " ".join(str(i) for i in range(240) if i % 3)
with open("system/topoSetDict", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\n"
            "actions (\n"
            "{ name c0; type cellSet; action new; source labelToCell; value (%s); }\n"
            "{ name big; type cellSet; action new; source labelToCell; value (%s); }\n"
            "{ name fs; type faceSet; action new; source cellToFace; set big; option all; }\n"
            "{ name ps; type pointSet; action new; source cellToPoint; set big; option all; }\n"
            ");\n" % (cells, " ".join(str(i) for i in range(30, 240, 7))))
PY
    )
    subset_pair subsetMesh_cyclic "$S/cyc" pass "c0 -overwrite"
    subset_pair subsetMesh_cyclicPatch "$S/cyc" pass "c0 -patch bottomWall"
    # Point fields (movingCone's pointMotionUx: fixedValue/uniformFixedValue
    # point patches, slip, empty), keeping 2 of every 3 cells.
    cp -r "$TUT/incompressible/pimpleFoam/laminar/movingCone" "$S/cone"
    (
        cd "$S/cone" && blockMesh >log.blockMesh 2>&1 &&
            python3 - <<'PY' && topoSet >log.topoSet 2>&1
import re
n = int(re.search(r"nCells:\s*(\d+)", open("constant/polyMesh/owner", errors="replace").read(3000)).group(1))
with open("system/topoSetDict", "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\n"
            "actions ( { name c0; type cellSet; action new; source labelToCell; value (%s); } );\n"
            % " ".join(str(i) for i in range(n) if i % 3))
PY
    )
    subset_pair subsetMesh_pointFields "$S/cone" pass "c0 -overwrite"

    # Every tutorial that runs subsetMesh: its Allrun up to subsetMesh with
    # OpenFOAM, then both subsetMesh with the tutorial's arguments.
    n_ok=0 n_refused=0
    while read -r allrun; do
        tut=$(dirname "$allrun")
        name=subsetMesh_$(echo "${tut#"$TUT"/}" | tr '/' '_')_$(basename "$allrun")
        rm -rf "$S/$name"
        cp -rL "$tut" "$S/$name"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            awk '/subsetMesh/{exit} {print}' "$(basename "$allrun")" | grep -v 'RunFunctions\|cd "${0' >pre.sh
            cat >rf.sh <<'SH'
runApplication() {
    while [[ "$1" == -* ]]; do case "$1" in -s|-suffix) shift 2 ;; *) shift ;; esac; done
    "$@" >"log.$1.$RANDOM" 2>&1
}
runParallel() { runApplication "$@"; }
restore0Dir() { rm -rf 0; [ -d 0.orig ] && cp -r 0.orig 0; return 0; }
SH
            bash -c '. ./rf.sh; . ./pre.sh' >pre.log 2>&1 || true
            rm -f rf.sh pre.sh
        )
        args=$(grep -m1 subsetMesh "$allrun" | sed 's/.*subsetMesh//')
        before=$fail
        # A refusal (OpenFOAM's result undefined, e.g. generic patch
        # entries left uninitialised on exposed faces) is reported, not
        # failed.
        SUBSET_REFUSE_OK=1 subset_pair "$name" "$S/$name" pass "$args" >"$S/result.txt"
        grep -v '^ok' "$S/result.txt" || true
        if grep -q '^refused' "$S/result.txt"; then n_refused=$((n_refused + 1))
        elif [ $fail = "$before" ]; then n_ok=$((n_ok + 1)); fi
        rm -rf "$S/$name"
    done < <(grep -rl --include='All*' 'runApplication.*subsetMesh' "$TUT" | sort)
    echo "ok   subsetMesh tutorials: $n_ok identical, $n_refused refused"
fi

# Runs both changeDictionary with the given dictionary and arguments on
# copies of <dir> and compares the whole case (compare_trees.py). An empty
# dict keeps the case's own.
change_pair() {  # name dir dict expect args [vela-args]
    local name=$1 dir=$2 dict=$3 expect=$4 args=$5 vargs=${6:-$5}
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    [ -z "$dict" ] || cp "$dict" "$WORK/$name.of/system/changeDictionaryDict"
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    # shellcheck disable=SC2086
    (cd "$WORK/$name.of" && changeDictionary $args >log.changeDictionary 2>&1) || {
        echo "FAIL $name: OpenFOAM changeDictionary failed"; fail=1; return; }
    # shellcheck disable=SC2086
    (cd "$WORK/$name.vela" && "$BUILD/vela" changeDictionary $vargs >log.changeDictionary 2>&1) || {
        echo "FAIL $name: vela changeDictionary failed:"; tail -3 "$WORK/$name.vela/log.changeDictionary"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.changeDictionary) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected changeDictionary; then
    S=$WORK/change-cases
    rm -rf "$S" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    sed -i 's/(20 20 1)/(5 5 1)/' "$S/cavity/system/blockMeshDict"
    prepare "$S/cavity"
    H='FoamFile { version 2.0; format ascii; class dictionary; object changeDictionaryDict; }'
    # Literal keys, patterns, groups (inGroups and constraint types), new keys.
    cat >"$S/d1" <<DICT
$H
boundary
{
    movingWall { type patch; inGroups (lid); }
    "fixed.*" { type wall; newKey 3; }
}
U
{
    internalField uniform (1 2 3);
    boundaryField
    {
        movingWall { type fixedValue; value uniform (4 5 6); }
        "(fixedWalls|frontAndBack)" { extra 1; }
        newPatch { type zeroGradient; }
        empty { foo 2; }
    }
}
p
{
    boundaryField { ".*" { type fixedValue; value uniform 1; } wall { type zeroGradient; } }
}
DICT
    # Expressions, \$variables kept as written, a file in constant/
    # (-constant adds constant/ to the times).
    cat >"$S/d2" <<DICT
$H
dictionaryReplacement
{
    p
    {
        internalField uniform 5;
        newTop 3;
        boundaryField
        {
            ".*" { type totalPressure; p0 \$internalField; rho none; }
            "moving.*" { type fixedValue; value \$internalField; }
            "fixed.*" { gamma 1; }
            fixedWalls { type zeroGradient; }
            "nomatch.*" { type zeroGradient; }
        }
    }
    transportProperties { nu 0.02; newKey (1 2 3); }
}
DICT
    # A literal key anywhere wins; groups and expressions apply in order.
    cat >"$S/d3" <<DICT
$H
p
{
    boundaryField
    {
        movingWall { lit 1; }
        wall { g 1; type fromGroup; }
        ".*" { a 2; type fromPattern; }
        "front.*" { b 1; }
        empty { c 1; }
        frontAndBack { d 1; }
    }
}
U { boundaryField { wall { g 1; } "fixed.*" { type slip; } } }
DICT
    cp -r "$S/cavity" "$S/times"
    cp -r "$S/times/0" "$S/times/1"
    change_pair changeDictionary_cavity "$S/cavity" "$S/d1" pass ""
    change_pair changeDictionary_order "$S/cavity" "$S/d3" pass ""
    change_pair changeDictionary_latestTime "$S/times" "$S/d3" pass "-latestTime"
    change_pair changeDictionary_noZero "$S/times" "$S/d1" pass "-noZero"
    change_pair changeDictionary_timeRange "$S/times" "$S/d3" pass "-time 0:1"
    change_pair changeDictionary_subDict "$S/cavity" "$S/d2" pass "-subDict dictionaryReplacement"
    change_pair changeDictionary_constant "$S/cavity" "$S/d2" pass "-subDict dictionaryReplacement -constant"
    change_pair changeDictionary_noGroups "$S/cavity" "$S/d1" pass "-disablePatchGroups"
    change_pair changeDictionary_control "$S/cavity" "$S/d1" fail "" "-disablePatchGroups"

    # Every tutorial that runs changeDictionary: its Allrun with OpenFOAM,
    # and at each changeDictionary call both run on copies of the case.
    n_ok=0
    while read -r allrun; do
        tut=$(dirname "$allrun")
        name=changeDictionary_$(echo "${tut#"$TUT"/}" | tr '/' '_')_$(basename "$allrun")
        rm -rf "$S/$name" "$S/$name.calls"
        cp -rL "$tut" "$S/$name"
        mkdir -p "$S/$name.calls"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            grep -v 'RunFunctions\|cd "${0\|^cd \|exit' "$(basename "$allrun")" >pre.sh
            cat >rf.sh <<'SH'
runApplication() {
    while [[ "$1" == -* ]]; do case "$1" in -s|-suffix) shift 2 ;; *) shift ;; esac; done
    case "$1" in
        changeDictionary)
            local n
            n=$(find "$CALLS" -maxdepth 1 -name 'call_*' | wc -l)
            mkdir -p "$CALLS/call_$n"
            cp -r . "$CALLS/call_$n/case"
            shift
            echo "$*" >"$CALLS/call_$n/args"
            changeDictionary "$@" >"log.changeDictionary.$n" 2>&1 ;;
        # mesh and case setup only; solvers are not needed
        blockMesh|topoSet|splitMeshRegions|subsetMesh|setFields|extrudeMesh|createPatch|extrudeToRegionMesh|\
        surfaceFeatureExtract|surfaceFeatures|snappyHexMesh|transformPoints|mirrorMesh|refineMesh|createBaffles|\
        mergeOrSplitBaffles|setSet|stitchMesh|mergeMeshes|renumberMesh)
            "$@" >"log.$1.$RANDOM" 2>&1 ;;
        *) : ;;
    esac
}
runParallel() { :; }
restore0Dir() { rm -rf 0; [ -d 0.orig ] && cp -r 0.orig 0; return 0; }
getApplication() { echo none; }
SH
            CALLS="$S/$name.calls" bash -c '. ./rf.sh; . ./pre.sh' >pre.log 2>&1 || true
        )
        rm -rf "$S/$name"
        for c in "$S/$name.calls"/call_*; do
            [ -d "$c" ] || continue
            before=$fail
            change_pair "$name.$(basename "$c")" "$c/case" "" pass "$(cat "$c/args")" >"$S/result.txt"
            grep -v '^ok' "$S/result.txt" || true
            [ $fail != "$before" ] || n_ok=$((n_ok + 1))
        done
        rm -rf "$S/$name.calls"
    done < <(grep -rl --include='All*' 'runApplication.*changeDictionary' "$TUT" | sort)
    echo "ok   changeDictionary tutorial calls: $n_ok identical"
fi

# Runs both splitMeshRegions with the given arguments on copies of <dir> and
# compares the whole case (compare_trees.py). A must-fail control may give
# VelaCFD another case.
split_pair() {  # name dir expect args [vela-args [vela-dir]]
    local name=$1 dir=$2 expect=$3 args=$4 vargs=${5:-$4} vdir=${6:-$2}
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$vdir" "$WORK/$name.vela"
    # shellcheck disable=SC2086
    (cd "$WORK/$name.of" && splitMeshRegions $args >log.splitMeshRegions 2>&1) || {
        echo "FAIL $name: OpenFOAM splitMeshRegions failed"; fail=1; return; }
    # shellcheck disable=SC2086
    (cd "$WORK/$name.vela" && "$BUILD/vela" splitMeshRegions $vargs >log.splitMeshRegions 2>&1) || {
        echo "FAIL $name: vela splitMeshRegions failed:"; tail -3 "$WORK/$name.vela/log.splitMeshRegions"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.splitMeshRegions) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected splitMeshRegions; then
    S=$WORK/split-cases
    rm -rf "$S" && mkdir -p "$S"
    # Cavity 6x6 with three cell zones (one split by another) and cells in
    # no zone, and a nonuniform field on 12 patch types.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/zones"
    sed -i 's/(20 20 1)/(6 6 1)/' "$S/zones/system/blockMeshDict"
    prepare "$S/zones"
    cat >"$S/zones/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name lower; type cellSet; action new; source boxToCell; box (0 0 -1) (1 0.04 1); }
    { name core; type cellSet; action new; source boxToCell; box (0.03 0.03 -1) (0.07 0.07 1); }
    { name upper; type cellSet; action new; source boxToCell; box (0 0.08 -1) (1 1 1); }
    { name lowerZone; type cellZoneSet; action new; source setToCellZone; set lower; }
    { name coreZone; type cellZoneSet; action new; source setToCellZone; set core; }
    { name upperZone; type cellZoneSet; action new; source setToCellZone; set upper; }
    { name lid; type faceSet; action new; source patchToFace; patch movingWall; }
    { name lidZone; type faceZoneSet; action new; source setToFaceZone; faceSet lid; }
);
DICT
    (cd "$S/zones" && topoSet >log.topoSet 2>&1)
    python3 - "$S/zones/0" <<'PY'
import sys
d = sys.argv[1]
vals = " ".join(str(i + 1) for i in range(36))
types = {
    "fixedValue": "type fixedValue; value uniform 7;",
    "calculated": "type calculated; value nonuniform List<scalar> 18(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18);",
    "inletOutlet": "type inletOutlet; inletValue uniform 7; value uniform 7;",
    "outletInlet": "type outletInlet; outletValue uniform 7;",
    "fixedGradient": "type fixedGradient; gradient uniform 2; value uniform 7;",
    "zeroGradient": "type zeroGradient;",
    "slip": "type slip;",
    "totalPressure": "type totalPressure; p0 uniform 7;",
    "uniformFixedValue": "type uniformFixedValue; uniformValue constant 7;",
    "fixedMean": "type fixedMean; meanValue 7; value uniform 7;",
    "nutkWallFunction": "type nutkWallFunction; value uniform 7;",
    "mixed": "type mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform 1; value uniform 1;",
}
for n, t in types.items():
    with open(f"{d}/f_{n}", "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class volScalarField; object f_%s; }\n"
                "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> 36 (%s);\n"
                "boundaryField { movingWall { type zeroGradient; } fixedWalls { %s } frontAndBack { type empty; } }\n"
                % (n, vals, t))
PY
    # Every cell in a zone, for -cellZonesOnly.
    cp -r "$S/zones" "$S/only"
    sed -i 's/box (0.03 0.03 -1) (0.07 0.07 1)/box (0 0.04 -1) (1 0.08 1)/' "$S/only/system/topoSetDict"
    (cd "$S/only" && topoSet >log.topoSet 2>&1)
    split_pair splitMeshRegions_zones "$S/zones" pass "-cellZones -overwrite"
    split_pair splitMeshRegions_cellZonesOnly "$S/only" pass "-cellZonesOnly -overwrite"
    # Control: VelaCFD splits the case whose middle band is one zone.
    split_pair splitMeshRegions_control "$S/zones" fail "-cellZones -overwrite" "-cellZones -overwrite" "$S/only"

    # Every tutorial that runs splitMeshRegions: its Allrun with OpenFOAM up
    # to splitMeshRegions, then both with the tutorial's arguments.
    n_ok=0
    while read -r allrun; do
        tut=$(dirname "$allrun")
        name=splitMeshRegions_$(echo "${tut#"$TUT"/}" | tr '/' '_')_$(basename "$allrun")
        rm -rf "$S/$name"
        cp -rL "$tut" "$S/$name"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            awk '/splitMeshRegions/{exit} {print}' "$(basename "$allrun")" | grep -v 'RunFunctions\|cd "${0\|^cd \|exit' >pre.sh
            cat >rf.sh <<'SH'
runApplication() {
    while [[ "$1" == -* ]]; do case "$1" in -s|-suffix) shift 2 ;; *) shift ;; esac; done
    case "$1" in
        blockMesh|topoSet|subsetMesh|setFields|extrudeMesh|createPatch|extrudeToRegionMesh|surfaceFeatureExtract|\
        surfaceFeatures|snappyHexMesh|transformPoints|mirrorMesh|refineMesh|createBaffles|mergeOrSplitBaffles|setSet|\
        stitchMesh|mergeMeshes|renumberMesh|changeDictionary)
            "$@" >"log.$1.$RANDOM" 2>&1 ;;
        *) : ;;
    esac
}
runParallel() { :; }
restore0Dir() { rm -rf 0; [ -d 0.orig ] && cp -r 0.orig 0; return 0; }
SH
            bash -c '. ./rf.sh; . ./pre.sh' >pre.log 2>&1 || true
            rm -f rf.sh pre.sh
        )
        args=$(grep -m1 'splitMeshRegions' "$allrun" | sed 's/.*splitMeshRegions//')
        before=$fail
        split_pair "$name" "$S/$name" pass "$args" >"$S/result.txt"
        grep -v '^ok' "$S/result.txt" || true
        [ $fail != "$before" ] || n_ok=$((n_ok + 1))
        rm -rf "$S/$name"
    done < <(grep -rl --include='All*' 'runApplication.*splitMeshRegions' "$TUT" | sort)
    echo "ok   splitMeshRegions tutorials: $n_ok identical"
fi

# Runs both createBaffles with the given arguments on copies of <dir> and
# compares the whole case (compare_trees.py). expect = pass | fail |
# tutorial (skipped when OpenFOAM itself fails); a must-fail control may give
# VelaCFD another case.
baffle_pair() {  # name dir expect args [vela-dir]
    local name=$1 dir=$2 expect=$3 args=$4 vdir=${5:-$2}
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$vdir" "$WORK/$name.vela"
    # shellcheck disable=SC2086
    (cd "$WORK/$name.of" && createBaffles $args >log.createBaffles 2>&1) || {
        # A tutorial step OpenFOAM cannot run here (missing inputs) is skipped.
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM createBaffles failed"; return; fi
        echo "FAIL $name: OpenFOAM createBaffles failed"; fail=1; return; }
    local rc=0
    # shellcheck disable=SC2086
    (cd "$WORK/$name.vela" && "$BUILD/vela" createBaffles $args >log.createBaffles 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "refused $name: $(tail -1 "$WORK/$name.vela/log.createBaffles")"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela createBaffles failed:"; tail -3 "$WORK/$name.vela/log.createBaffles"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.createBaffles) || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "$WORK/$name.of" "$WORK/$name.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected createBaffles; then
    S=$WORK/baffle-cases
    rm -rf "$S" && mkdir -p "$S"
    # Cavity 4x4 with a vertical face zone (oriented by a cell set) and a
    # horizontal one (unoriented), a nonuniform field and pressure patch
    # types OpenFOAM writes back in its own form.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base"
    sed -i 's/(20 20 1)/(4 4 1)/' "$S/base/system/blockMeshDict"
    prepare "$S/base"
    cat >"$S/base/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name bf; type faceSet; action new; source boxToFace; box (0.049 0 -1) (0.051 0.1 1); }
    { name side; type cellSet; action new; source boxToCell; box (0.05 0 -1) (1 1 1); }
    { name bz; type faceZoneSet; action new; source setsToFaceZone; faceSet bf; cellSet side; }
    { name hf; type faceSet; action new; source boxToFace; box (0 0.049 -1) (0.05 0.051 1); }
    { name hz; type faceZoneSet; action new; source setToFaceZone; faceSet hf; }
);
DICT
    (cd "$S/base" && topoSet >log.topoSet 2>&1)
    printf '(\n (0 10)\n (1 20)\n)\n' >"$S/base/constant/table.dat"
    sed -i 's/internalField   uniform 0;/internalField   nonuniform List<scalar> 16(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16);/' \
        "$S/base/0/p"
    n=0
    for t in "fixedFluxPressure;" "prghPressure; p uniform 5;" "totalPressure; p0 uniform 3;" \
        "fanPressure; file \"<constant>/table.dat\"; outOfBounds clamp; direction in; p0 uniform 3; readerType openFoam; hasHeaderLine true;" \
        "uniformTotalPressure; p0 constant 4;" "inletOutlet; inletValue uniform 3;" "uniformFixedValue; uniformValue constant 3;" \
        "mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform 0.5;" "fixedMean; meanValue 3; value uniform 1;" \
        "fixedValue; value nonuniform List<scalar> 12(1 2 3 4 5 6 7 8 9 10 11 12);"; do
        n=$((n + 1))
        printf 'FoamFile { version 2.0; format ascii; class volScalarField; object f%s; }\ndimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> 16(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16);\nboundaryField { movingWall { type zeroGradient; } fixedWalls { type %s } frontAndBack { type empty; } }\n' \
            "$n" "$t" >"$S/base/0/f$n"
    done
    H='FoamFile { version 2.0; format ascii; class dictionary; object createBafflesDict; }'
    mk() {  # name dict-body
        rm -rf "$S/$1" && cp -r "$S/base" "$S/$1"
        printf '%s\ninternalFacesOnly true;\nbaffles\n{\n%s\n}\n' "$H" "$2" >"$S/$1/system/createBafflesDict"
    }
    mk pairs 'b1 { type faceZone; zoneName bz; patchPairs { type wall; patchFields {
        U { type fixedValue; value uniform (1 2 3); } p { type kqRWallFunction; value uniform 2; } } } }
    b2 { type faceZone; zoneName hz; patches { master { name fixedWalls; type wall; }
        slave { name newWall; type wall; patchFields { U { type noSlip; } } } } }'
    mk cyclic 'bz { type faceZone; zoneName bz; patchPairs { type cyclic; patchFields {
        p { type fan; patchType cyclic; jump uniform 0; value uniform 0; jumpTable polynomial 1((100 0)); } } } }'
    mk plate 'pl { type searchableSurface; surface plate; origin (0.05 0 -1); span (0 0.06 2);
        patches { master { name m1; type patch; } slave { name s1; type patch; } } }'
    baffle_pair createBaffles_pairs "$S/pairs" pass "-overwrite"
    baffle_pair createBaffles_newTime "$S/pairs" pass ""
    baffle_pair createBaffles_cyclic "$S/cyclic" pass "-overwrite"
    baffle_pair createBaffles_plate "$S/plate" pass "-overwrite"
    baffle_pair createBaffles_control "$S/pairs" fail "-overwrite" "$S/cyclic"
    # triSurfaceMesh selections (circuitBoardCooling's STL baffles) with
    # mappedWall pairs, without the controlDict libs (their thermal-baffle
    # types would build a region mesh: refused, as checked last).
    cp -r "$TUT/heatTransfer/buoyantSimpleFoam/circuitBoardCooling" "$S/cbc"
    (cd "$S/cbc" && find . -name '*.gz' -exec gunzip -f {} + && blockMesh >log.blockMesh 2>&1 && rm -rf 0 && cp -r 0.orig 0)
    cp -r "$S/cbc" "$S/cbcLibs"
    sed -i '/^libs/d' "$S/cbc/system/controlDict"
    cb_case() {  # name sed-expression
        rm -rf "$S/$1" && cp -r "$S/cbc" "$S/$1"
        [ -z "$2" ] || sed -i "$2" "$S/$1/system/createBafflesDict"
        baffle_pair "createBaffles_$1" "$S/$1" pass "-overwrite"
    }
    cb_case cbTriSurface ''
    cb_case cbSameGroup '/sameGroup/d'
    cb_case cbFlip 's/name        baffle1D.stl;/name baffle1D.stl; flip true;/'
    cb_case cbOffset 's/sameGroup       off;/sampleRegion region0; samplePatch baffleFacesThermoBaffle1D_master; offset (0 0.001 0);/'
    baffle_pair createBaffles_cbLibs "$S/cbcLibs" pass "-overwrite"
    rm -rf "${S:?}"/cb*

    # Every tutorial that runs createBaffles: its Allrun with OpenFOAM, and
    # at each createBaffles call both run on copies of the case.
    n_ok=0
    while read -r allrun; do
        tut=$(dirname "$allrun")
        name=createBaffles_$(echo "${tut#"$TUT"/}" | tr '/' '_')_$(basename "$allrun")
        rm -rf "$S/$name" "$S/$name.calls"
        cp -rL "$tut" "$S/$name"
        mkdir -p "$S/$name.calls"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            grep -v 'RunFunctions\|cd "${0\|^cd \|exit' "$(basename "$allrun")" >pre.sh
            cat >rf.sh <<'SH'
runApplication() {
    while [[ "$1" == -* ]]; do case "$1" in -s|-suffix) shift 2 ;; *) shift ;; esac; done
    case "$1" in
        createBaffles)
            local n
            n=$(find "$CALLS" -maxdepth 1 -name 'call_*' | wc -l)
            mkdir -p "$CALLS/call_$n"
            cp -r . "$CALLS/call_$n/case"
            shift
            echo "$*" >"$CALLS/call_$n/args"
            createBaffles "$@" >"log.createBaffles.$n" 2>&1 ;;
        blockMesh|topoSet|splitMeshRegions|subsetMesh|setFields|extrudeMesh|createPatch|extrudeToRegionMesh|\
        surfaceFeatureExtract|surfaceFeatures|snappyHexMesh|transformPoints|mirrorMesh|refineMesh|mergeOrSplitBaffles|\
        setSet|stitchMesh|mergeMeshes|renumberMesh|changeDictionary)
            "$@" >"log.$1.$RANDOM" 2>&1 ;;
        *) : ;;
    esac
}
runParallel() { :; }
restore0Dir() { rm -rf 0; [ -d 0.orig ] && cp -r 0.orig 0; return 0; }
getApplication() { echo none; }
foamListRegions() { :; }
SH
            CALLS="$S/$name.calls" bash -c '. ./rf.sh; . ./pre.sh' >pre.log 2>&1 || true
        )
        rm -rf "$S/$name"
        for c in "$S/$name.calls"/call_*; do
            [ -d "$c" ] || continue
            before=$fail
            baffle_pair "$name.$(basename "$c")" "$c/case" tutorial "$(cat "$c/args")" >"$S/result.txt"
            grep -v '^ok' "$S/result.txt" || true
            [ $fail != "$before" ] || grep -q '^refused\|^skipped' "$S/result.txt" || n_ok=$((n_ok + 1))
        done
        rm -rf "$S/$name.calls"
    done < <(grep -rl --include='All*' 'runApplication.*createBaffles' "$TUT" | sort)
    echo "ok   createBaffles tutorial calls: $n_ok identical"
fi

# Runs both transformPoints with the given arguments on copies of <dir> and
# compares the whole case. expect = pass | fail | tutorial (skipped when
# OpenFOAM itself fails). VTP_DIR, if set, gives VelaCFD another case (the
# must-fail control).
tp_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${VTP_DIR:-$dir}" "$WORK/$name.vela"
    (cd "$WORK/$name.of" && transformPoints "$@" >log.transformPoints 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM transformPoints failed"; return; fi
        echo "FAIL $name: OpenFOAM transformPoints failed"; fail=1; return; }
    local rc=0
    (cd "$WORK/$name.vela" && "$BUILD/vela" transformPoints "$@" >log.transformPoints 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "refused $name: $(tail -1 "$WORK/$name.vela/log.transformPoints")"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela transformPoints failed:"; tail -3 "$WORK/$name.vela/log.transformPoints"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.transformPoints) || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected transformPoints; then
    S=$WORK/transform-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Cavity 4x4 with vector, tensor, symmTensor, surface and point fields
    # and one field per patch type OpenFOAM writes back in its own form.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base"
    sed -i 's/(20 20 1)/(4 4 1)/' "$S/base/system/blockMeshDict"
    prepare "$S/base"
    sed -i 's/internalField   uniform (0 0 0);/internalField   nonuniform List<vector> 16((1 2 3) (4 5 6) (7 8 9) (1 0 0) (0 1 0) (0 0 1) (1 1 0) (0 1 1) (1 0 1) (2 0 0) (0 2 0) (0 0 2) (3 1 0) (0 3 1) (1 0 3) (1 1 1));/' "$S/base/0/U"
    hdr() { printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions [0 0 0 0 0 0 0];\n' "$1" "$2"; }
    { hdr volTensorField T; echo 'internalField uniform (1 2 3 4 5 6 7 8 9);'
      echo 'boundaryField { movingWall { type fixedValue; value uniform (1 0 0 0 1 0 0 0 2); } fixedWalls { type zeroGradient; } frontAndBack { type empty; } }'; } >"$S/base/0/T"
    { hdr volSymmTensorField R; echo 'internalField uniform (1 2 3 4 5 6);'
      echo 'boundaryField { movingWall { type calculated; value uniform (1 0 0 1 0 2); } fixedWalls { type zeroGradient; } frontAndBack { type empty; } }'; } >"$S/base/0/R"
    { hdr surfaceVectorField phiV; echo 'internalField uniform (1 2 3);'
      echo 'boundaryField { movingWall { type calculated; value uniform (1 0 0); } fixedWalls { type calculated; value uniform (0 1 0); } frontAndBack { type empty; value nonuniform List<vector> 0(); } }'; } >"$S/base/0/phiV"
    { hdr pointVectorField pd; echo 'internalField uniform (1 2 3);'
      echo 'boundaryField { movingWall { type fixedValue; value uniform (1 0 0); } fixedWalls { type fixedValue; value uniform (1 0 0); } frontAndBack { type empty; } }'; } >"$S/base/0/pd"
    n=0
    for t in "mixed; refValue uniform (1 0 0); refGradient uniform (0 0 0); valueFraction uniform 0.5;" \
        "inletOutlet; value uniform (1 0 0); inletValue uniform (2 0 0);" "uniformFixedValue; uniformValue (1 2 0);" \
        "uniformInletOutlet; uniformInletValue (1 0 0); phi phiX;" "pressureInletOutletVelocity; inletValue uniform (1 0 0); value uniform (1 1 0);" \
        "freestreamVelocity; freestreamValue uniform (200 0 0);" "flowRateInletVelocity; massFlowRate 0.01; rhoInlet 1000; value uniform (0 0 0);" \
        "rotatingWallVelocity; axis (0 1 0); origin (0 0 0); omega 13.2; value uniform (0 0 0);" \
        "turbulentInlet; referenceField uniform (10 0 0); fluctuationScale (0.02 0.01 0.01); value uniform (1 0 0);" \
        "SRFVelocity; inletValue uniform (0 0 -10); relative no; value uniform (0 0 0);" \
        "fixedValue; value nonuniform List<vector> 12((1 0 0) (2 0 0) (3 0 0) (4 0 0) (5 0 0) (6 0 0) (7 0 0) (8 0 0) (9 0 0) (1 1 0) (1 2 0) (1 3 0));" \
        "zeroGradient; value uniform (1 0 0);" "nutkWallFunction; Cmu 0.09; value uniform (0 0 0);"; do
        n=$((n + 1))
        { hdr volVectorField "v$n"; echo 'internalField uniform (1 2 3);'
          printf 'boundaryField { movingWall { type noSlip; } fixedWalls { type %s } frontAndBack { type empty; } }\n' "$t"; } >"$S/base/0/v$n"
    done
    for t in "fixedFluxPressure;" "totalPressure; p0 uniform 3;" "prghTotalHydrostaticPressure; p0 uniform 1; value uniform 1;" \
        "waveTransmissive; field p; psi thermo:psi; gamma 1.4; fieldInf 1; lInf 3; value uniform 1;" \
        "freestreamPressure; freestreamValue uniform 5; supersonic true;" "fixedMean; meanValue 3; value uniform 1;"; do
        n=$((n + 1))
        { hdr volScalarField "s$n"; echo 'internalField nonuniform List<scalar> 16(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16);'
          printf 'boundaryField { movingWall { type zeroGradient; } fixedWalls { type %s } frontAndBack { type empty; } }\n' "$t"; } >"$S/base/0/s$n"
    done
    tp_pair transformPoints_translate "$S/base" pass -translate '(1 2 3)' -rotateFields
    tp_pair transformPoints_rotateAngle "$S/base" pass -rotate-angle '((1 1 0) 30)' -rotateFields
    tp_pair transformPoints_rotate "$S/base" pass -rotate '((1 0 0) (1 1 0))' -rotateFields
    tp_pair transformPoints_reflect "$S/base" pass -rotate '((2 0 0) (-1 0 0))' -rotateFields
    tp_pair transformPoints_rollPitchYaw "$S/base" pass -rollPitchYaw '(10 20 30)' -rotateFields -yawPitchRoll '(1 2 3)'
    tp_pair transformPoints_yawPitchRoll "$S/base" pass -yawPitchRoll '(10 20 30)' -rotateFields
    tp_pair transformPoints_all "$S/base" pass -origin '(1 0 2)' -scale '(1 2 3)' -rotate-angle '((0 0 1) 90)' \
        -translate '(0 0 1)' -rotateFields
    tp_pair transformPoints_scale "$S/base" pass -scale 0.001
    tp_pair transformPoints_noFields "$S/base" pass -rotate-angle '((0 0 1) 45)'
    # Times: points in a time directory, a -time without a directory, a
    # controlDict start time without a directory.
    cp -r "$S/base" "$S/times"
    cp -r "$S/times/0" "$S/times/0.5"
    cp -r "$S/times/0" "$S/times/1"
    mkdir -p "$S/times/0.5/polyMesh"
    cp "$S/times/constant/polyMesh/points" "$S/times/0.5/polyMesh/"
    tp_pair transformPoints_time "$S/times" pass -rotate-angle '((0 0 1) 30)' -rotateFields -time 0.5
    tp_pair transformPoints_timeLater "$S/times" pass -rotate-angle '((0 0 1) 30)' -rotateFields -time 1
    tp_pair transformPoints_timeMissing "$S/times" pass -rotate-angle '((0 0 1) 30)' -rotateFields -time 0.7
    sed -i 's/^startTime .*/startTime 0.25;/' "$S/times/system/controlDict"
    tp_pair transformPoints_startTime "$S/times" pass -rotate-angle '((0 0 1) 30)' -rotateFields
    VTP_DIR="$S/times" tp_pair transformPoints_control "$S/base" fail -rotate-angle '((0 0 1) 30)' -rotateFields

    # Every tutorial case meshed by blockMesh alone: rotate, scale and
    # translate its mesh and fields.
    n_ok=0
    while read -r bmd; do
        c=$(dirname "$(dirname "$bmd")")
        { [ -d "$c/0" ] || [ -d "$c/0.orig" ]; } && [ ! -d "$c/constant/polyMesh" ] || continue
        name=transformPoints_$(echo "${c#"$TUT"/}" | tr '/' '_')
        rm -rf "${S:?}/${name:?}"
        cp -rL "$c" "$S/$name"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            [ -d 0 ] || cp -r 0.orig 0
            timeout 120 blockMesh >log.blockMesh 2>&1
        ) || { rm -rf "${S:?}/${name:?}"; continue; }
        before=$fail
        tp_pair "$name" "$S/$name" tutorial -rotate-angle '((1 2 3) 37)' -rotateFields -scale '(2 1 3)' \
            -translate '(1 0 0)' -origin '(0 1 0)' >"$S/result.txt"
        grep -v '^ok' "$S/result.txt" || true
        [ $fail != "$before" ] || grep -q '^refused\|^skipped' "$S/result.txt" || n_ok=$((n_ok + 1))
        rm -rf "${S:?}/${name:?}"
    done < <(find "$TUT" -path '*/system/blockMeshDict' | sort)
    echo "ok   transformPoints tutorial cases: $n_ok identical"

    # The tutorial Allrun calls, replayed on copies of the case.
    while read -r allrun; do
        tut=$(dirname "$allrun")
        name=transformPoints_call_$(echo "${tut#"$TUT"/}" | tr '/' '_')_$(basename "$allrun")
        rm -rf "${S:?}/${name:?}" "${S:?}/${name:?}.calls"
        cp -rL "$tut" "$S/$name"
        mkdir -p "$S/$name.calls"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            grep -v 'RunFunctions\|cd "${0\|^cd \|exit' "$(basename "$allrun")" >pre.sh
            cat >rf.sh <<'SH'
runApplication() {
    while [[ "$1" == -* ]]; do case "$1" in -s|-suffix) shift 2 ;; *) shift ;; esac; done
    case "$1" in
        transformPoints)
            local n
            n=$(find "$CALLS" -maxdepth 1 -name 'call_*' | wc -l)
            mkdir -p "$CALLS/call_$n"
            cp -r . "$CALLS/call_$n/case"
            shift
            printf '%q ' "$@" >"$CALLS/call_$n/args"
            transformPoints "$@" >"log.transformPoints.$n" 2>&1 ;;
        blockMesh|topoSet|setFields|extrudeMesh|createPatch|surfaceFeatureExtract|surfaceFeatures|snappyHexMesh|\
        mirrorMesh|refineMesh|createBaffles|mergeOrSplitBaffles|setSet|stitchMesh|mergeMeshes|renumberMesh|\
        changeDictionary|extrude2DMesh|polyDualMesh)
            "$@" >"log.$1.$RANDOM" 2>&1 ;;
        *) : ;;
    esac
}
runParallel() { :; }
restore0Dir() { rm -rf 0; [ -d 0.orig ] && cp -r 0.orig 0; return 0; }
getApplication() { echo none; }
foamListRegions() { :; }
SH
            CALLS="$S/$name.calls" timeout 1500 bash -c '. ./rf.sh; . ./pre.sh' >pre.log 2>&1 || true
        )
        rm -rf "${S:?}/${name:?}"
        for c in "$S/$name.calls"/call_*; do
            [ -d "$c" ] || continue
            eval "set -- $(cat "$c/args")"
            tp_pair "$name.$(basename "$c")" "$c/case" tutorial "$@"
        done
        rm -rf "${S:?}/${name:?}.calls"
    done < <(grep -rl --include='All*' '^[^#]*runApplication.*transformPoints' "$TUT" | sort)
fi

# Replays the tutorials' own calls of <utility> and compares each with
# <pair-function> (name dir sub expect args...): the outermost Allrun script
# is run with stand-in run functions (meshing tools run, solvers do not)
# that save the tutorial tree at each call, direct calls included.
replay_calls() {  # utility pair-function work-dir [grep pattern of the calls replayed]
    local util=$1 pair=$2 S=$3 pattern=${4:-"$1( |\$)"} allrun top d up parent name c n_ok=0
    mkdir -p "$S/wm/bin/tools"
    # Tutorial scripts run under /bin/sh: the stand-ins are POSIX shell.
    sed "s/UTILITY/$util/g" >"$S/wm/bin/tools/RunFunctions" <<'SH'
runApplication() {
    while :; do case "$1" in -s|-suffix) shift 2 ;; -*) shift ;; *) break ;; esac; done
    case "$1" in
        UTILITY)
            n=$(find "$CALLS" -maxdepth 1 -name 'call_*' | wc -l)
            mkdir -p "$CALLS/call_$n"
            cp -r "$ROOT" "$CALLS/call_$n/tree"
            realpath --relative-to="$ROOT" . >"$CALLS/call_$n/sub"
            shift
            : >"$CALLS/call_$n/args"
            for a in "$@"; do
                printf "'%s' " "$(printf '%s' "$a" | sed "s/'/'\\\\''/g")" >>"$CALLS/call_$n/args"
            done
            WM_PROJECT_DIR=$REAL_WM command UTILITY "$@" >"log.UTILITY.$n" 2>&1 ;;
        blockMesh|topoSet|setFields|createPatch|surfaceFeatureExtract|surfaceFeatures|snappyHexMesh|transformPoints|\
        mirrorMesh|refineMesh|createBaffles|mergeOrSplitBaffles|setSet|stitchMesh|mergeMeshes|renumberMesh|\
        changeDictionary|extrude2DMesh|polyDualMesh|extrudeMesh)
            WM_PROJECT_DIR=$REAL_WM command "$@" >>"log.$1" 2>&1 ;;
        *) : ;;
    esac
}
# Allrun helper functions sometimes call mesh tools directly.
for t in blockMesh topoSet setFields createPatch surfaceFeatureExtract setSet; do
    eval "$t() { WM_PROJECT_DIR=\$REAL_WM command $t \"\$@\"; }"
done
UTILITY() { runApplication UTILITY "$@"; }
runParallel() { :; }
restore0Dir() { rm -rf 0; if [ -d 0.orig ]; then cp -r 0.orig 0; fi; return 0; }
getApplication() { echo none; }
foamListRegions() { :; }
cleanCase() { :; }
cleanCase0() { :; }
SH
    while read -r allrun; do
        # Climb to the outermost script that runs this one's directory.
        top=$allrun
        while :; do
            d=$(dirname "$top"); up=$(dirname "$d")
            parent=$(grep -l "$(basename "$d")" "$up"/Allrun* 2>/dev/null | head -1) || true
            [ -n "$parent" ] || break
            top=$parent
        done
        name=${util}_call_$(dirname "${top#"$TUT"/}" | tr '/' '_')
        [ ! -d "$S/$name.calls" ] || continue
        rm -rf "${S:?}/${name:?}"
        cp -rL "$(dirname "$top")" "$S/$name"
        mkdir -p "$S/$name.calls"
        (
            cd "$S/$name"
            find . -name '*.gz' -exec gunzip -f {} +
            ROOT=$S/$name CALLS=$S/$name.calls REAL_WM=$WM_PROJECT_DIR WM_PROJECT_DIR=$S/wm \
                timeout 1500 bash "./$(basename "$top")" >replay.log 2>&1 || true
        )
        rm -rf "${S:?}/${name:?}"
        for c in "$S/$name.calls"/call_*; do
            [ -d "$c" ] || continue
            before=$fail
            eval "set -- $(cat "$c/args")"
            "$pair" "$name.$(basename "$c")" "$c/tree" "$(cat "$c/sub")" tutorial "$@" >"$S/result.txt"
            cat "$S/result.txt"
            if grep -q '^ok ' "$S/result.txt"; then n_ok=$((n_ok + 1)); fi
        done
        rm -rf "${S:?}/${name:?}.calls"
    done < <(grep -rlE --include='All*' "^[^#]*\b$pattern" "$TUT" | sort)
    echo "ok   $util tutorial calls: $n_ok identical"
}

# Runs both extrudeMesh on copies <name>.of / <name>.vela of <dir>, in its
# subdirectory <sub>, and compares the whole copies (compare_trees.py).
# expect = pass | fail | tutorial (skipped when OpenFOAM itself fails) |
# refuse (VelaCFD must refuse, whatever OpenFOAM does). A must-fail control changes VelaCFD's dictionary with the sed expression
# EX_EDIT.
ex_pair() {  # name dir sub expect [extrudeMesh arguments...]
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    [ -z "${EX_EDIT:-}" ] || sed -i "$EX_EDIT" "$WORK/$name.vela/$sub/system/extrudeMeshDict"
    (cd "$WORK/$name.of/$sub" && extrudeMesh "$@" >log.extrudeMesh 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM extrudeMesh failed"; return; fi
        echo "FAIL $name: OpenFOAM extrudeMesh failed"; fail=1; return; }
    local rc=0
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" extrudeMesh "$@" >log.extrudeMesh 2>&1) || rc=$?
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.extrudeMesh")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela extrudeMesh failed:"; tail -3 "$WORK/$name.vela/$sub/log.extrudeMesh"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.extrudeMesh) || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected extrudeMesh; then
    S=$WORK/extrude-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Source: the cavity at 4x4 with cell, face and point zones (face zone
    # members on internal faces, on extruded faces, both flips).
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/src"
    sed -i 's/(20 20 1)/(4 4 1)/' "$S/src/system/blockMeshDict"
    prepare "$S/src"
    zfile() {  # class object body
        printf 'FoamFile { version 2.0; format ascii; class regIOobject; location "constant/polyMesh"; object %s; }\n%s\n' "$1" "$2"
    }
    zfile faceZones '2(za { type faceZone; faceLabels List<label> 6(0 2 9 28 30 52); flipMap List<bool> 6(1 1 0 0 1 1); }
        zb { type faceZone; faceLabels List<label> 5(4 7 33 39 41); flipMap List<bool> 5(0 1 1 0 0); })' \
        >"$S/src/constant/polyMesh/faceZones"
    zfile cellZones '2(c1 { type cellZone; cellLabels List<label> 3(7 0 5); } c2 { type cellZone; cellLabels List<label> 2(12 15); })' \
        >"$S/src/constant/polyMesh/cellZones"
    zfile pointZones '2(p1 { type pointZone; pointLabels List<label> 5(30 0 2 27 13); }
        p2 { type pointZone; pointLabels List<label> 3(4 9 49); })' >"$S/src/constant/polyMesh/pointZones"
    # The same mesh with the fixedWalls faces in reverse order (side faces
    # then sit against the source faces' owners).
    cp -r "$S/src" "$S/rev"
    python3 - "$S/rev/constant/polyMesh" <<'PY'
import re, sys
d = sys.argv[1] + '/'
def split(p):
    s = open(p).read()
    i = s.index('(', s.index('}', s.index('FoamFile'))); j = s.rindex(')')
    return s[:i], s[i + 1:j], s[j:]
h, b, t = split(d + 'faces'); F = re.findall(r'\d+\([^)]*\)', b)
F[28:40] = F[28:40][::-1]; open(d + 'faces', 'w').write(h + '(\n' + '\n'.join(F) + '\n' + t)
h, b, t = split(d + 'owner'); O = b.split()
O[28:40] = O[28:40][::-1]; open(d + 'owner', 'w').write(h + '(\n' + '\n'.join(O) + '\n' + t)
s = open(d + 'faceZones').read()
s = re.sub(r'(faceLabels List<label> \d+\()([^)]*)\)',
           lambda m: m.group(1) + ' '.join(str(67 - int(x) if 28 <= int(x) <= 39 else x) for x in m.group(2).split()) + ')', s)
open(d + 'faceZones', 'w').write(s)
PY
    # Each case extrudes ../src (or ../rev) into a mesh of its own.
    ex_case() {  # name source dictionary-entries...
        local name=$1 src=$2
        shift 2
        mkdir -p "$S/$name"
        cp -r "$S/$src" "$S/$name/$src"
        mkdir -p "$S/$name/case/system" "$S/$name/case/constant"
        cp "$S/src/system/controlDict" "$S/src/system/fvSchemes" "$S/src/system/fvSolution" "$S/$name/case/system/"
        { printf 'FoamFile { version 2.0; format ascii; class dictionary; object extrudeMeshDict; }\n'
          printf 'constructFrom patch;\nsourceCase "../%s";\nflipNormals false;\nmergeFaces false;\nmergeTol 0;\n' "$src"
          printf '%s\n' "$@"; } >"$S/$name/case/system/extrudeMeshDict"
    }
    ln='extrudeModel linearNormal; linearNormalCoeffs { thickness 0.3; }'
    ex_case ex_walls src 'sourcePatches (fixedWalls); exposedPatchName movingWall;' "$ln" 'nLayers 2; expansionRatio 1.5;'
    ex_case ex_layers3 src 'sourcePatches (fixedWalls); exposedPatchName movingWall;' "$ln" 'nLayers 3; expansionRatio 1.2;'
    ex_case ex_lid src 'sourcePatches (movingWall); exposedPatchName fixedWalls;' "$ln" 'nLayers 4; expansionRatio 0.8;'
    ex_case ex_flip src 'sourcePatches (fixedWalls); exposedPatchName movingWall; flipNormals true;' "$ln" 'nLayers 2;'
    ex_case ex_exposedSame src 'sourcePatches (fixedWalls); exposedPatchName fixedWalls;' "$ln" 'nLayers 2; expansionRatio 1.5;'
    ex_case ex_twoPatches src 'sourcePatches (movingWall fixedWalls); exposedPatchName frontAndBack;' "$ln" 'nLayers 2;'
    ex_case ex_twoPatchesOrder src 'sourcePatches (fixedWalls movingWall); exposedPatchName frontAndBack;' "$ln" 'nLayers 1;'
    ex_case ex_direction src 'sourcePatches (frontAndBack); exposedPatchName frontAndBack;' \
        'extrudeModel linearDirection; linearDirectionCoeffs { direction (0 0 -2); thickness 0.1; }' 'nLayers 1;'
    ex_case ex_directionFlip src 'sourcePatches (frontAndBack); exposedPatchName frontAndBack; flipNormals true;' \
        'extrudeModel linearDirection; direction (1 1 -2); thickness 0.1;' 'nLayers 2; expansionRatio 2;'
    ex_case ex_reversed rev 'sourcePatches (fixedWalls); exposedPatchName movingWall;' "$ln" 'nLayers 2;'
    ex_case ex_reversedFlip rev 'sourcePatches (fixedWalls); exposedPatchName movingWall; flipNormals true;' "$ln" 'nLayers 2;'
    # Precision comes from the source case, the format from the case.
    ex_case ex_precision src 'sourcePatches (fixedWalls); exposedPatchName movingWall;' "$ln" 'nLayers 3; expansionRatio 1.1;'
    sed -i 's/^writePrecision .*/writePrecision 12;/' "$S/ex_precision/case/system/controlDict"
    cp -r "$S/src" "$S/bin"
    sed -i 's/^writePrecision .*/writePrecision 8;/; s/^writeFormat .*/writeFormat binary;/' "$S/bin/system/controlDict"
    ex_case ex_binarySource bin 'sourcePatches (fixedWalls); exposedPatchName movingWall;' "$ln" 'nLayers 3; expansionRatio 1.1;'
    for c in "$S"/ex_*; do ex_pair "extrudeMesh_$(basename "$c")" "$c" case pass; done
    EX_EDIT='s/thickness 0.3/thickness 0.31/' ex_pair extrudeMesh_control "$S/ex_walls" case fail
    # Wedges on the climbingRod mesh (one layer whatever nLayers says;
    # points lose their normal component about the global origin).
    cp -r "$TUT/multiphase/compressibleInterFoam/laminar/climbingRod" "$S/rod"
    prepare "$S/rod"
    wedge_case() {  # name point angle extra-entries [flip]
        cp -r "$S/rod" "$S/$1"
        sed -i "s/^ *point .*/    point $2;/; s/^ *angle .*/    angle $3;/" "$S/$1/system/extrudeMeshDict"
        [ -z "${5:-}" ] || sed -i 's/^flipNormals .*/flipNormals true;/' "$S/$1/system/extrudeMeshDict"
        echo "$4" >>"$S/$1/system/extrudeMeshDict"
        ex_pair "extrudeMesh_$1" "$S/$1" . pass
    }
    wedge_case wedge '(0 0 0)' 1 ''
    wedge_case wedgeOffset '(0 0 0.0005)' 5 'nLayers 3; expansionRatio 1.3; wedgeCoeffs { angle 7; }'
    wedge_case wedgeFlip '(-0.001 0.01 0)' 2 '' flip
    rm -rf "${S:?}"/ex_* "${S:?}"/wedge*
    # constructFrom mesh: layers added to the zoned cavity itself.
    mm_case() {  # name dictionary-entries...
        local name=$1
        shift
        cp -r "$S/src" "$S/$name"
        { printf 'FoamFile { version 2.0; format ascii; class dictionary; object extrudeMeshDict; }\n'
          printf 'constructFrom mesh;\nsourceCase "<case>";\nflipNormals false;\nmergeFaces false;\n'
          printf '%s\n' "$@"; } >"$S/$name/system/extrudeMeshDict"
    }
    mm_case mm_walls 'sourcePatches (fixedWalls);' "$ln" 'nLayers 2; expansionRatio 1.5;'
    mm_case mm_lid 'sourcePatches (movingWall);' 'extrudeModel linearDirection; linearDirectionCoeffs { direction (0.1 1 0.05); thickness 0.2; }' \
        'nLayers 3; expansionRatio 0.9;'
    mm_case mm_two 'sourcePatches (movingWall fixedWalls);' "$ln" 'nLayers 1; mergeTol 0;'
    cp -r "$S/bin" "$S/mm_binary"
    { printf 'FoamFile { version 2.0; format ascii; class dictionary; object extrudeMeshDict; }\n'
      printf 'constructFrom mesh;\nsourceCase "$FOAM_CASE";\nflipNormals false;\nmergeFaces false;\n'
      printf '%s\n' 'sourcePatches (fixedWalls);' "$ln" 'nLayers 2;'; } >"$S/mm_binary/system/extrudeMeshDict"
    sed -i 's/^writeCompression .*/writeCompression on;/' "$S/mm_binary/system/controlDict"
    for c in "$S"/mm_*; do ex_pair "extrudeMesh_$(basename "$c")" "$c" . pass; done
    EX_EDIT='s/thickness 0.3;/thickness 0.31;/' ex_pair extrudeMesh_meshControl "$S/mm_walls" . fail
    rm -rf "${S:?}"/mm_*

    # constructFrom surface: an open, bumpy plate of shuffled triangles and
    # quads (OBJ, STL, and VTK with data arrays, "-0" labels, triangle
    # strips); the tutorials' cylinder band comes in the replay below.
    mkdir -p "$S/surf"
    python3 - "$S/surf" <<'PY'
import math, random, sys
d = sys.argv[1]; random.seed(3)
nx, ny = 7, 5
P = [(i * 0.1 + 0.013 * j, j * 0.12, 0.05 * math.sin(i * 0.7) * math.cos(j * 0.5)) for j in range(ny) for i in range(nx)]
F = []
for j in range(ny - 1):
    for i in range(nx - 1):
        a = j * nx + i; b, c, e = a + 1, a + nx + 1, a + nx
        F += [[a, b, c, e]] if (i + j) % 3 == 0 else [[a, b, c], [a, c, e]]
random.shuffle(F)
F = [f[k:] + f[:k] for f in F for k in [random.randrange(len(f))]]
with open(d + '/plate.obj', 'w') as o:
    o.writelines('v %.9g %.9g %.9g\n' % p for p in P)
    o.write('g plate\n'); o.writelines('f ' + ' '.join(str(v + 1) for v in f) + '\n' for f in F)
with open(d + '/plate.vtk', 'w') as o:
    o.write('# vtk DataFile Version 2.0\nplate\nASCII\nDATASET POLYDATA\nPOINTS %d double\n' % len(P))
    o.writelines('%.12g %.12g %.12g\n' % p for p in P)
    o.write('POLYGONS %d %d\n' % (len(F), sum(len(f) + 1 for f in F)))
    o.writelines('%d %s\n' % (len(f), ' '.join(map(str, f))) for f in F)
    o.write('CELL_DATA %d\nFIELD attributes 1\nfoo 2 %d float\n' % (len(F), len(F)) + '1.5 2\n' * len(F))
    o.write('POINT_DATA %d\nSCALARS bar float\nLOOKUP_TABLE default\n' % len(P) + '0.25\n' * len(P))
    o.write('NORMALS n float\n' + '0 0 1\n' * len(P))
with open(d + '/plate.stl', 'w') as o:
    o.write('solid plate\n')
    for f in F:
        for k in range(1, len(f) - 1):
            o.write(' facet normal 0 0 1\n  outer loop\n')
            o.writelines('   vertex %.7g %.7g %.7g\n' % P[v] for v in (f[0], f[k], f[k + 1]))
            o.write('  endloop\n endfacet\n')
    o.write('endsolid plate\n')
with open(d + '/strip.vtk', 'w') as o:
    o.write('# vtk DataFile Version 2.0\nstrip\nASCII\nDATASET POLYDATA\nPOINTS 7 float\n')
    o.write('0 0 0\n1 0 0.1\n0 1 0\n1 1 0.2\n0 2 0.05\n1 2 0\n0.5 3 -0.1\n')
    o.write('TRIANGLE_STRIPS 1 8\n7 0 1 2 3 4 5 6\n')
PY
    sf_case() {  # name surface-file dictionary-entries...
        local name=$1 surf=$2
        shift 2
        mkdir -p "$S/$name/system" "$S/$name/constant/triSurface"
        cp "$S/src/system/controlDict" "$S/src/system/fvSchemes" "$S/src/system/fvSolution" "$S/$name/system/"
        cp "$S/surf/$surf" "$S/$name/constant/triSurface/"
        { printf 'FoamFile { version 2.0; format ascii; class dictionary; object extrudeMeshDict; }\n'
          printf 'constructFrom surface;\nsurface "constant/triSurface/%s";\nflipNormals false;\nmergeFaces false;\n' "$surf"
          printf '%s\n' "$@"; } >"$S/$name/system/extrudeMeshDict"
    }
    sln='extrudeModel linearNormal; linearNormalCoeffs { thickness 0.05; }'
    sf_case sf_obj plate.obj "$sln" 'nLayers 3; expansionRatio 1.2;'
    sf_case sf_stl plate.stl "$sln" 'nLayers 2; mergeTol 0;'
    sf_case sf_vtk plate.vtk "$sln" 'nLayers 3; expansionRatio 0.9;'
    sf_case sf_strip strip.vtk "$sln" 'nLayers 2;'
    sf_case sf_flip plate.vtk "$sln" 'nLayers 2; flipNormals true;'
    sf_case sf_first plate.obj 'extrudeModel linearNormal; linearNormalCoeffs { thickness 0.05; firstCellThickness 0.004; }' \
        'nLayers 4; expansionRatio 1.3;'
    sf_case sf_direction plate.vtk 'extrudeModel linearDirection; linearDirectionCoeffs { direction (0.1 0.2 -3); thickness 0.07; }' \
        'nLayers 3; expansionRatio 1.1;'
    sf_case sf_binary plate.vtk "$sln" 'nLayers 2;'
    sed -i 's/^writePrecision .*/writePrecision 12;/; s/^writeFormat .*/writeFormat binary;/' "$S/sf_binary/system/controlDict"
    for c in "$S"/sf_*; do ex_pair "extrudeMesh_$(basename "$c")" "$c" . pass; done
    EX_EDIT='s/thickness 0.05;/thickness 0.0501;/' ex_pair extrudeMesh_surfaceControl "$S/sf_vtk" . fail
    rm -rf "${S:?}"/sf_* "${S:?}/surf"


    # The tutorials' own extrudeMesh calls.
    replay_calls extrudeMesh ex_pair "$S"
fi

# Runs both mergeMeshes with the given arguments, in subdirectory <sub> of
# copies of <dir>, and compares the whole copies (compare_trees.py) and the
# logs (compare_logs.py).
# expect = pass | fail | tutorial (skipped when OpenFOAM itself fails) |
# refuse (VelaCFD must refuse, whatever OpenFOAM does). A must-fail control gives VelaCFD the arguments in MM_VELA_ARGS instead.
merge_pair() {  # name dir sub expect args...
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    (cd "$WORK/$name.of/$sub" && mergeMeshes "$@" >log.mergeMeshes 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM mergeMeshes failed"; return; fi
        echo "FAIL $name: OpenFOAM mergeMeshes failed"; fail=1; return; }
    [ -z "${MM_VELA_ARGS:-}" ] || eval "set -- $MM_VELA_ARGS"
    local rc=0
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" mergeMeshes "$@" >log.mergeMeshes 2>&1) || rc=$?
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.mergeMeshes")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela mergeMeshes failed:"; tail -3 "$WORK/$name.vela/$sub/log.mergeMeshes"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.mergeMeshes) || ok=0
    [ $ok = 0 ] || res=$(python3 "$HERE/compare_logs.py" "$WORK/$name.of/$sub/log.mergeMeshes" \
        "$WORK/$name.vela/$sub/log.mergeMeshes") || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected mergeMeshes; then
    S=$WORK/merge-cases
    rm -rf "${S:?}" && mkdir -p "$S/base"
    # Master: the cavity at 3x2. Added: a 2x2 cavity at half size, moved
    # aside, its lid renamed; then variants with zones on both, patch types
    # that clash, patches without faces and other regions.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base/m"
    sed -i 's/(20 20 1)/(3 2 1)/' "$S/base/m/system/blockMeshDict"
    prepare "$S/base/m"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base/a"
    sed -i 's/convertToMeters 0.1;/convertToMeters 0.05;/; s/(20 20 1)/(2 2 1)/; s/movingWall/lid/' \
        "$S/base/a/system/blockMeshDict"
    prepare "$S/base/a"
    (cd "$S/base/a" && transformPoints -translate '(0.2 0 0)' >log.transformPoints 2>&1)
    python3 - "$S" <<'PY'
import re, shutil, sys
S = sys.argv[1]
def cp(src, dst): shutil.copytree(S + '/' + src, S + '/' + dst)
def zones(d, kind, body):
    open('%s/%s/constant/polyMesh/%s' % (S, d, kind), 'w').write(
        'FoamFile { version 2.0; format ascii; class regIOobject; location "constant/polyMesh"; object %s; }\n%s\n' % (kind, body))
def edit(d, f):
    p = '%s/%s/constant/polyMesh/boundary' % (S, d)
    text = f(open(p).read())
    open(p, 'w').write(text)
def nfaces(d):
    return int(re.search(r'\n(\d+)\n\(', open('%s/%s/constant/polyMesh/faces' % (S, d)).read()).group(1))
def add_patch(d, text):
    def f(s):
        m = re.search(r'\n(\d+)\n\(', s)
        s = s[:m.start(1)] + str(int(m.group(1)) + 1) + s[m.end(1):]
        j = s.rindex(')')
        return s[:j] + text + '\n' + s[j:]
    edit(d, f)
cp('base', 'zones')
zones('zones/m', 'cellZones', '2(cA { type cellZone; cellLabels List<label> 2(4 1); } cB { type cellZone; cellLabels List<label> 1(0); })')
zones('zones/m', 'faceZones', '1(fA { type faceZone; faceLabels List<label> 3(5 2 12); flipMap List<bool> 3(1 0 1); })')
zones('zones/m', 'pointZones', '1(pA { type pointZone; pointLabels List<label> 2(7 3); })')
zones('zones/a', 'cellZones', '2(cB { type cellZone; cellLabels List<label> 2(3 1); } cC { type cellZone; cellLabels List<label> 1(2); })')
zones('zones/a', 'faceZones', '2(fB { type faceZone; faceLabels List<label> 1(1); flipMap List<bool> 1(1); } fA { type faceZone; faceLabels List<label> 2(0 9); flipMap List<bool> 2(0 1); })')
zones('zones/a', 'pointZones', '1(pA { type pointZone; pointLabels List<label> 3(9 0 4); })')
# Same name, other type: the added patch is renamed <name>_a.
edit('zones/a', lambda s: s.replace('type            wall;', 'type patch;'))
cp('zones', 'patches')
add_patch('patches/m', 'extra { type wall; nFaces 0; startFace %d; }' % nfaces('patches/m'))
add_patch('patches/a', 'extra2 { type wall; nFaces 0; startFace %d; }' % nfaces('patches/a'))
edit('patches/m', lambda s: s.replace('type            empty;', 'type            myGeneric;\n        zzz 1;', 1))
edit('patches/a', lambda s: s.replace('type            empty;', 'type            empty;\n        zzz 1;', 1))
cp('zones', 'regions')
shutil.move(S + '/regions/m/constant/polyMesh', S + '/regions/m/constant/r1')
shutil.move(S + '/regions/a/constant/polyMesh', S + '/regions/a/constant/r2')
for d in ('regions/m/constant/r1', 'regions/a/constant/r2'):
    shutil.move(S + '/' + d, S + '/' + d + 'tmp'); import os; os.makedirs(S + '/' + d)
    shutil.move(S + '/' + d + 'tmp', S + '/' + d + '/polyMesh')
cp('zones', 'precision')
p = S + '/precision/m/system/controlDict'
text = re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 12;', open(p).read())
open(p, 'w').write(text)
cp('zones', 'started')
p = S + '/started/m/system/controlDict'
text = re.sub(r'\nstartTime\s+[^;]*;', '\nstartTime 0.5;', open(p).read())
open(p, 'w').write(text)
# controlDicts that #include "<case>/..." (needs each case's directory) and
# write binary (binary payloads compared decoded).
cp('zones', 'incl')
for c in ('m', 'a'):
    p = S + '/incl/' + c + '/system/controlDict'
    text = re.sub(r'\nwriteFormat\s+[^;]*;', '\nwriteFormat binary;', open(p).read())
    open(p, 'w').write(text + '\n#include "<case>/system/extraDict"\n')
    open(S + '/incl/' + c + '/system/extraDict', 'w').write('extraEntry 1;\n')
PY
    merge_pair mergeMeshes_basic "$S/base" m pass . ../a -overwrite
    merge_pair mergeMeshes_caseIncludeBinary "$S/incl" m pass . ../a -overwrite
    merge_pair mergeMeshes_reversed "$S/base" a pass . ../m -overwrite
    merge_pair mergeMeshes_zones "$S/zones" m pass . ../a -overwrite
    merge_pair mergeMeshes_zonesReversed "$S/zones" a pass . ../m
    merge_pair mergeMeshes_patches "$S/patches" m pass . ../a -overwrite
    # Points at the added case's writePrecision (the controlDict read last).
    merge_pair mergeMeshes_precision "$S/precision" m pass . ../a -overwrite
    merge_pair mergeMeshes_precisionReversed "$S/precision" a pass . ../m -overwrite
    merge_pair mergeMeshes_newTime "$S/started" m pass . ../a
    merge_pair mergeMeshes_resultTime "$S/started" m pass . ../a -resultTime 7
    merge_pair mergeMeshes_overwriteResultTime "$S/started" m pass . ../a -overwrite -resultTime 3
    merge_pair mergeMeshes_absolute "$S/zones" m pass . "$S/zones/a/" -overwrite
    merge_pair mergeMeshes_regions "$S/regions" m pass . ../a -masterRegion r1 -addRegion r2 -overwrite
    merge_pair mergeMeshes_regionsNewTime "$S/regions" m pass . ../a -masterRegion r1 -addRegion r2
    MM_VELA_ARGS='. ../m -overwrite' merge_pair mergeMeshes_control "$S/zones" m fail . ../a -overwrite
    rm -rf "${S:?}/base" "${S:?}/zones" "${S:?}/patches" "${S:?}/regions" "${S:?}/started" "${S:?}/precision" "${S:?}/incl"
    replay_calls mergeMeshes merge_pair "$S"
fi

# Runs both renumberMesh with the given arguments, in subdirectory <sub> of
# copies of <dir>, and compares the whole copies (compare_trees.py).
# expect = pass | fail | tutorial (skipped when OpenFOAM itself fails) |
# refuse (VelaCFD must refuse, whatever OpenFOAM does). A must-fail control gives VelaCFD another case (RN_VELA_DIR).
renumber_pair() {  # name dir sub expect args...
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${RN_VELA_DIR:-$dir}" "$WORK/$name.vela"
    (cd "$WORK/$name.of/$sub" && renumberMesh "$@" >log.renumberMesh 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM renumberMesh failed"; return; fi
        echo "FAIL $name: OpenFOAM renumberMesh failed"; fail=1; return; }
    local rc=0
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" renumberMesh "$@" >log.renumberMesh 2>&1) || rc=$?
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.renumberMesh")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela renumberMesh failed:"; tail -3 "$WORK/$name.vela/$sub/log.renumberMesh"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.renumberMesh) || ok=0
    [ $ok = 0 ] || res=$(python3 "$HERE/compare_logs.py" "$WORK/$name.of/$sub/log.renumberMesh" \
        "$WORK/$name.vela/$sub/log.renumberMesh") || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected renumberMesh; then
    S=$WORK/renumber-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # The cavity at 4x3 with its cells shuffled (seeds), zones, sets and
    # volume, surface and point fields; two cavities side by side (two
    # separate pieces); the cavity at 20x20.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base"
    sed -i 's/(20 20 1)/(4 3 1)/' "$S/base/system/blockMeshDict"
    prepare "$S/base"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/fine"
    prepare "$S/fine"
    cp -r "$S/base" "$S/two"
    cp -r "$S/base" "$S/two-add"
    (cd "$S/two-add" && transformPoints -translate '(0.2 0 0)' >log.transformPoints 2>&1)
    (cd "$S/two" && mergeMeshes . ../two-add -overwrite >log.mergeMeshes 2>&1)
    rm -rf "${S:?}/two-add" "${S:?}/two/0"
    shuffle() {  # case seed: renumber the cells at random, add zones, sets and fields
        python3 - "$1" "$2" <<'PY'
import os, random, re, sys
case, seed = sys.argv[1], int(sys.argv[2])
d = case + '/constant/polyMesh/'
random.seed(seed)
def split(p):
    s = open(p).read()
    i = s.index('(', s.index('}', s.index('FoamFile'))); j = s.rindex(')')
    return re.sub(r'note\s+"[^"]*";', '', s[:i]), s[i + 1:j], s[j:]
h, b, t = split(d + 'faces'); F = re.findall(r'\d+\([^)]*\)', b)
ho, bo, to = split(d + 'owner'); O = list(map(int, bo.split()))
hn, bn, tn = split(d + 'neighbour'); N = list(map(int, bn.split()))
nc = max(O + N) + 1; perm = list(range(nc)); random.shuffle(perm)
nI = len(N); fl = []
for f in range(nI):
    o, n, fv = perm[O[f]], perm[N[f]], F[f]
    if o > n:
        o, n = n, o
        m = re.match(r'(\d+)\(([^)]*)\)', fv); v = m.group(2).split()
        fv = '%s(%s)' % (m.group(1), ' '.join([v[0]] + v[:0:-1]))
    fl.append((o, n, f, fv))
fl.sort(key=lambda x: (x[0], x[1]))
F[:nI] = [x[3] for x in fl]
open(d + 'faces', 'w').write(h + '(\n' + '\n'.join(F) + '\n' + t)
open(d + 'owner', 'w').write(ho + '(\n' + '\n'.join(map(str, [x[0] for x in fl] + [perm[o] for o in O[nI:]])) + '\n' + to)
open(d + 'neighbour', 'w').write(hn + '(\n' + '\n'.join(map(str, [x[1] for x in fl])) + '\n' + tn)
def w(p, cls, obj, loc, body):
    open(p, 'w').write('FoamFile { version 2.0; format ascii; class %s; location "%s"; object %s; }\n%s\n' % (cls, loc, obj, body))
pick = lambda n, k: random.sample(range(n), k)
nF = len(O)
w(d + 'cellZones', 'regIOobject', 'cellZones', 'constant/polyMesh',
  '1(cz { type cellZone; cellLabels List<label> 4(%s); })' % ' '.join(map(str, pick(nc, 4))))
fz = pick(nF, 5)
w(d + 'faceZones', 'regIOobject', 'faceZones', 'constant/polyMesh',
  '1(fz { type faceZone; faceLabels List<label> 5(%s); flipMap List<bool> 5(%s); })'
  % (' '.join(map(str, fz)), ' '.join(str(random.randint(0, 1)) for _ in fz)))
w(d + 'pointZones', 'regIOobject', 'pointZones', 'constant/polyMesh', '1(pz { type pointZone; pointLabels List<label> 2(5 3); })')
os.makedirs(d + 'sets', exist_ok=True)
w(d + 'sets/cs', 'cellSet', 'cs', 'constant/polyMesh/sets', '3(%s)' % ' '.join(map(str, pick(nc, 3))))
w(d + 'sets/fs', 'faceSet', 'fs', 'constant/polyMesh/sets', '3(%s)' % ' '.join(map(str, pick(nF, 3))))
w(d + 'sets/ps', 'pointSet', 'ps', 'constant/polyMesh/sets', '2(7 1)')
if os.path.isdir(case + '/0'):
    w(case + '/0/phi', 'surfaceScalarField', 'phi', '0', 'dimensions [0 3 -1 0 0 0 0];\ninternalField nonuniform List<scalar> %d(%s);\n'
      'boundaryField { movingWall { type calculated; value uniform 0; } fixedWalls { type calculated; value uniform 0; } '
      'frontAndBack { type empty; value nonuniform List<scalar> 0(); } }' % (nI, ' '.join(str(i + 1) for i in range(nI))))
    w(case + '/0/T', 'volScalarField', 'T', '0', 'dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> %d(%s);\n'
      'boundaryField { movingWall { type fixedValue; value uniform 1; } fixedWalls { type zeroGradient; } frontAndBack { type empty; } }'
      % (nc, ' '.join(str(10 + i) for i in range(nc))))
    w(case + '/0/pp', 'pointScalarField', 'pp', '0', 'dimensions [0 0 0 0 0 0 0];\ninternalField uniform 1;\n'
      'boundaryField { movingWall { type fixedValue; value uniform 1; } fixedWalls { type zeroGradient; } frontAndBack { type empty; } }')
PY
    }
    for seed in 1 2 3 4 5; do
        cp -r "$S/base" "$S/shuffled$seed"
        shuffle "$S/shuffled$seed" "$seed"
        renumber_pair "renumberMesh_shuffled$seed" "$S/shuffled$seed" . pass -overwrite
    done
    renumber_pair renumberMesh_newTime "$S/shuffled1" . pass
    cp -r "$S/shuffled2" "$S/dict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object renumberMeshDict; }\nmethod CuthillMcKee;\n' \
        >"$S/dict/system/renumberMeshDict"
    renumber_pair renumberMesh_dict "$S/dict" . pass -overwrite
    # With -dict (the method and writeMaps read) and -frontWidth.
    printf 'writeMaps false;\n' >>"$S/dict/system/renumberMeshDict"
    renumber_pair renumberMesh_dictOption "$S/dict" . pass -overwrite -dict system/renumberMeshDict -frontWidth
    shuffle "$S/two" 7
    renumber_pair renumberMesh_twoPieces "$S/two" . pass -overwrite
    shuffle "$S/fine" 8
    renumber_pair renumberMesh_fine "$S/fine" . pass -overwrite
    RN_VELA_DIR=$S/shuffled2 renumber_pair renumberMesh_control "$S/shuffled1" . fail -overwrite
    # Cyclic neighbours in the Cuthill-McKee graph (boxTurb16, SRF mixer),
    # .orig fields (smallPoolFire2D), controlDict libs and flowRate inlets
    # without a value (circuitBoardCooling, squareBend), startFrom
    # latestTime (multiRegionHeater, its fields in 0).
    for t in DNS/dnsFoam/boxTurb16 incompressible/SRFSimpleFoam/mixer combustion/fireFoam/LES/smallPoolFire2D \
        heatTransfer/buoyantSimpleFoam/circuitBoardCooling compressible/rhoSimpleFoam/squareBend \
        heatTransfer/chtMultiRegionFoam/multiRegionHeater; do
        n=$(basename "$t")
        cp -r "$TUT/$t" "$S/$n"
        prepare "$S/$n"
        renumber_pair "renumberMesh_$n" "$S/$n" . pass -overwrite
    done
    # Point fields: uniformFixedValue (fvMotionSolvers) without a value
    # (constant: its points of the internal field take it), a table with a
    # value (kept) and a constant with a value (re-evaluated on the mapping);
    # without the library the same types are generic.
    for v in lib generic; do
        cp -r "$S/shuffled3" "$S/point-$v"
        rm -f "$S/point-$v"/0/pp
        printf 'FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }\n%s\n' \
            'dimensions [0 1 0 0 0 0 0]; internalField uniform (0.5 0 0);
boundaryField { movingWall { type uniformFixedValue; uniformValue constant (1 2 3); }
fixedWalls { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (10 (1 1 1))); value uniform (4 4 4); junk 1; }
frontAndBack { type empty; } }' >"$S/point-$v/0/pointDisplacement"
        printf 'FoamFile { version 2.0; format ascii; class pointScalarField; object pointMotionUx; }\n%s\n' \
            'dimensions [0 1 -1 0 0 0 0]; internalField uniform 0;
boundaryField { movingWall { type uniformFixedValue; uniformValue constant 7; value uniform 2; }
fixedWalls { type uniformFixedValue; uniformValue constant 0; } frontAndBack { type empty; } }' >"$S/point-$v/0/pointMotionUx"
    done
    printf 'libs (fvMotionSolvers);\n' >>"$S/point-lib/system/controlDict"
    renumber_pair renumberMesh_pointLib "$S/point-lib" . pass -overwrite
    renumber_pair renumberMesh_pointGeneric "$S/point-generic" . pass -overwrite
    rm -rf "${S:?}"/shuffled* "${S:?}/dict" "${S:?}/two" "${S:?}/fine" "${S:?}/base" "${S:?}"/point-* \
        "${S:?}"/boxTurb16 "${S:?}"/mixer "${S:?}"/smallPoolFire2D "${S:?}"/circuitBoardCooling "${S:?}"/squareBend \
        "${S:?}"/multiRegionHeater
    replay_calls renumberMesh renumber_pair "$S"
fi

# Runs both refineMesh with the given arguments, in subdirectory <sub> of
# copies of <dir>, and compares the whole copies (compare_trees.py).
# expect = pass | fail | tutorial (skipped when OpenFOAM itself fails) |
# refuse (VelaCFD must refuse, whatever OpenFOAM does). A must-fail control gives VelaCFD another case (RF_VELA_DIR).
refine_pair() {  # name dir sub expect args...
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${RF_VELA_DIR:-$dir}" "$WORK/$name.vela"
    (cd "$WORK/$name.of/$sub" && refineMesh "$@" >log.refineMesh 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM refineMesh failed"; return; fi
        if [ "$expect" != refuse ]; then echo "FAIL $name: OpenFOAM refineMesh failed"; fail=1; return; fi; }
    local rc=0
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" refineMesh "$@" >log.refineMesh 2>&1) || rc=$?
    if [ "$expect" = refuse ] && [ $rc != 2 ]; then echo "FAIL $name: not refused (exit $rc)"; fail=1; return; fi
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.refineMesh")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela refineMesh failed:"; tail -3 "$WORK/$name.vela/$sub/log.refineMesh"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.refineMesh) || ok=0
    [ $ok = 0 ] || res=$(python3 "$HERE/compare_logs.py" "$WORK/$name.of/$sub/log.refineMesh" \
        "$WORK/$name.vela/$sub/log.refineMesh") || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected refineMesh; then
    S=$WORK/refine-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # rf_case <dir> <blocks> [grading] [wall]: the cavity with <blocks> cells,
    # optionally graded, and with walls instead of the empty front and back.
    rf_case() {
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$1"
        sed -i "s/(20 20 1)/($2)/" "$1/system/blockMeshDict"
        if [ -n "${3:-}" ]; then sed -i "s/simpleGrading (1 1 1)/simpleGrading ($3)/" "$1/system/blockMeshDict"; fi
        if [ -n "${4:-}" ]; then sed -i 's/type empty;/type wall;/' "$1/system/blockMeshDict"; fi
        prepare "$1"
    }
    # rf_setup <case> <seed> <directions> <options> [tan1] [tan2] [extra]:
    # a random cellSet "c" (a third of the cells), zones, other sets, and
    # the refineMeshDict.
    rf_setup() {
        python3 - "$@" <<'PY'
import os, random, re, sys
case, seed, dirs, opts = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
t1 = sys.argv[5] if len(sys.argv) > 5 else '(1 0 0)'
t2 = sys.argv[6] if len(sys.argv) > 6 else '(0 1 0)'
d = case + '/constant/polyMesh/'
random.seed(seed)
def count(p):
    s = open(p).read(); s = s[s.index('}', s.index('FoamFile')) + 1:]
    return int(re.search(r'(\d+)\s*\(', s).group(1)), s
nF, _ = count(d + 'owner'); _, so = count(d + 'owner'); _, sn = count(d + 'neighbour')
cells = [int(x) for x in so[so.index('(') + 1:so.rindex(')')].split()] + [int(x) for x in sn[sn.index('(') + 1:sn.rindex(')')].split()]
nc = max(cells) + 1
def w(p, cls, obj, loc, body):
    open(p, 'w').write('FoamFile { version 2.0; format ascii; class %s; location "%s"; object %s; }\n%s\n' % (cls, loc, obj, body))
pick = lambda n, k: random.sample(range(n), k)
os.makedirs(d + 'sets', exist_ok=True)
sel = pick(nc, max(1, nc // 3))
w(d + 'sets/c', 'cellSet', 'c', 'constant/polyMesh/sets', '%d(%s)' % (len(sel), ' '.join(map(str, sel))))
w(d + 'sets/other', 'cellSet', 'other', 'constant/polyMesh/sets', '2(%d 0)' % (nc - 1))
w(d + 'cellZones', 'regIOobject', 'cellZones', 'constant/polyMesh',
  '1(cz { type cellZone; cellLabels List<label> 4(%s); })' % ' '.join(map(str, pick(nc, 4))))
fz = pick(nF, 6)
w(d + 'faceZones', 'regIOobject', 'faceZones', 'constant/polyMesh',
  '1(fz { type faceZone; faceLabels List<label> 6(%s); flipMap List<bool> 6(%s); })'
  % (' '.join(map(str, fz)), ' '.join(str(random.randint(0, 1)) for _ in fz)))
w(d + 'pointZones', 'regIOobject', 'pointZones', 'constant/polyMesh', '1(pz { type pointZone; pointLabels List<label> 2(5 3); })')
w(case + '/system/refineMeshDict', 'dictionary', 'refineMeshDict', 'system',
  'set c;\ncoordinateSystem global;\nglobalCoeffs { tan1 %s; tan2 %s; }\ndirections (%s);\n%s\nwriteMesh false;' % (t1, t2, dirs, opts))
PY
    }
    shuffle_cells() {  # case seed: renumber the cells at random (faces kept upper-triangular)
        python3 - "$1" "$2" <<'PY'
import random, re, sys
case, seed = sys.argv[1], int(sys.argv[2])
d = case + '/constant/polyMesh/'
random.seed(seed)
def split(p):
    s = open(p).read()
    i = s.index('(', s.index('}', s.index('FoamFile'))); j = s.rindex(')')
    return re.sub(r'note\s+"[^"]*";', '', s[:i]), s[i + 1:j], s[j:]
h, b, t = split(d + 'faces'); F = re.findall(r'\d+\([^)]*\)', b)
ho, bo, to = split(d + 'owner'); O = list(map(int, bo.split()))
hn, bn, tn = split(d + 'neighbour'); N = list(map(int, bn.split()))
nc = max(O + N) + 1; perm = list(range(nc)); random.shuffle(perm)
nI = len(N); fl = []
for f in range(nI):
    o, n, fv = perm[O[f]], perm[N[f]], F[f]
    if o > n:
        o, n = n, o
        m = re.match(r'(\d+)\(([^)]*)\)', fv); v = m.group(2).split()
        fv = '%s(%s)' % (m.group(1), ' '.join([v[0]] + v[:0:-1]))
    fl.append((o, n, f, fv))
fl.sort(key=lambda x: (x[0], x[1]))
F[:nI] = [x[3] for x in fl]
open(d + 'faces', 'w').write(h + '(\n' + '\n'.join(F) + '\n' + t)
open(d + 'owner', 'w').write(ho + '(\n' + '\n'.join(map(str, [x[0] for x in fl] + [perm[o] for o in O[nI:]])) + '\n' + to)
open(d + 'neighbour', 'w').write(hn + '(\n' + '\n'.join(map(str, [x[1] for x in fl])) + '\n' + tn)
PY
    }
    hexOpts='useHexTopology true; geometricCut false;'
    topoOpts='useHexTopology false; geometricCut false;'
    geomOpts='useHexTopology false; geometricCut true;'
    rf_case "$S/c2d" "6 5 1"
    rf_case "$S/c3d" "4 3 3" "" wall
    rf_case "$S/graded" "4 3 3" "3 0.5 2" wall
    n=0
    for spec in "c2d|tan1|$hexOpts" "c2d|tan2 tan1|$hexOpts" "c2d|tan1 normal|$hexOpts" "c3d|tan2 normal|$hexOpts" \
                "c3d|normal tan2 tan1|$topoOpts" "c3d|tan1|$geomOpts" "graded|tan1 tan2|$geomOpts" \
                "graded|tan2 tan1 normal|$geomOpts" "graded|normal tan1|$hexOpts"; do
        n=$((n + 1))
        IFS='|' read -r base dirs opts <<<"$spec"
        cp -r "$S/$base" "$S/r$n"
        [ $((n % 2)) = 0 ] && shuffle_cells "$S/r$n" "$n"
        rf_setup "$S/r$n" "$n" "$dirs" "$opts"
        refine_pair "refineMesh_${base}_$(echo "$dirs" | tr ' ' _)_$n" "$S/r$n" . pass -overwrite
    done
    # A rotated coordinate system, a new time, exact (17 digit) points of
    # geometric cuts, -all and no dictionary on 2-D meshes.
    cp -r "$S/c3d" "$S/rot"
    rf_setup "$S/rot" 21 "tan1 tan2" "$geomOpts" "(0 1 0)" "(0 0 1)"
    refine_pair refineMesh_rotated "$S/rot" . pass -overwrite
    refine_pair refineMesh_newTime "$S/r2" . pass
    cp -r "$S/r7" "$S/exact"
    foamDictionary -entry writePrecision -set 17 "$S/exact/system/controlDict" >/dev/null
    refine_pair refineMesh_exact "$S/exact" . pass -overwrite
    refine_pair refineMesh_all "$S/r1" . pass -all -overwrite
    cp -r "$S/r2" "$S/nodict" && rm "$S/nodict/system/refineMeshDict"
    refine_pair refineMesh_noDict "$S/nodict" . pass -overwrite
    RF_VELA_DIR=$S/r3 refine_pair refineMesh_control "$S/r1" . fail -overwrite
    # coordinateSystem fieldBased: per-cell direction fields (0/<name>,
    # vectorField), applied in the order listed; added cells take their
    # parent's directions. Jittered directions keep neighbouring cuts
    # consistent (OpenFOAM defers conflicting cells to later iterations).
    rf_fields() {  # case seed name:x,y,z:jitter...
        python3 - "$@" <<'PY'
import random, re, sys
case, seed = sys.argv[1], int(sys.argv[2])
random.seed(seed)
d = case + '/constant/polyMesh/'
def body(p):
    s = open(p).read(); s = s[s.index('}', s.index('FoamFile')) + 1:]
    return s[s.index('(') + 1:s.rindex(')')]
nc = max(map(int, (body(d + 'owner') + ' ' + body(d + 'neighbour')).split())) + 1
names = []
for spec in sys.argv[3:]:
    name, v, jit = spec.split(':'); v = list(map(float, v.split(','))); jit = float(jit); names.append(name)
    with open(case + '/0/' + name, 'w') as o:
        o.write('FoamFile { version 2.0; format ascii; class vectorField; object %s; }\n%d\n(\n' % (name, nc))
        for _ in range(nc):
            o.write('(%.9g %.9g %.9g)\n' % tuple(x + random.uniform(-jit, jit) for x in v))
        o.write(')\n')
s = open(case + '/system/refineMeshDict').read()
s = s.replace('coordinateSystem global;', 'coordinateSystem fieldBased;')
s = re.sub(r'directions \([^)]*\)', 'directions (%s)' % ' '.join(names), s)
open(case + '/system/refineMeshDict', 'w').write(s)
PY
    }
    cp -r "$S/r5" "$S/fb1" && rf_fields "$S/fb1" 51 'zDir:0,0,1:0.05' 'xDir:1,0,0:0.05' 'yDir:0,1,0:0.05'
    refine_pair refineMesh_fieldBasedTopo "$S/fb1" . pass -overwrite
    cp -r "$S/r7" "$S/fb2" && rf_fields "$S/fb2" 52 'b:0,1,0:0' 'a:1,0,0:0'
    refine_pair refineMesh_fieldBasedGeometric "$S/fb2" . pass -overwrite
    RF_VELA_DIR=$S/fb2 refine_pair refineMesh_fieldBasedControl "$S/r7" . fail -overwrite
    # hexRef8 (three directions with useHexTopology, whatever geometricCut
    # and the words say; no dictionary or -all on 3-D), zones included, then
    # again on the refined mesh (hanging points, all taken as level 0) with
    # a random set of its hexahedra.
    n=0
    for spec in "c3d|tan1 tan2 normal|$hexOpts" "graded|normal tan1 tan2|$hexOpts" \
                "c3d|tan2 tan3 tan1|useHexTopology true; geometricCut true;"; do
        n=$((n + 1))
        IFS='|' read -r base dirs opts <<<"$spec"
        cp -r "$S/$base" "$S/h$n"
        [ $n = 2 ] && shuffle_cells "$S/h$n" "$((n + 30))"
        rf_setup "$S/h$n" "$((n + 30))" "$dirs" "$opts"
        refine_pair "refineMesh_hex8_${base}_$n" "$S/h$n" . pass -overwrite
    done
    cp -r "$S/h1" "$S/h1twice"
    (cd "$S/h1twice" && refineMesh -overwrite >/dev/null 2>&1) || { echo "FAIL refineMesh: OpenFOAM refineMesh failed"; fail=1; }
    python3 - "$S/h1twice" 41 <<'PY'
import random, re, sys
case, seed = sys.argv[1], int(sys.argv[2])
d = case + '/constant/polyMesh/'
def body(p):
    s = open(p).read(); s = s[s.index('}', s.index('FoamFile')) + 1:]
    return s[s.index('(') + 1:s.rindex(')')]
F = [len(f.split()) for f in re.findall(r'\d+\(([^)]*)\)', body(d + 'faces'))]
O = list(map(int, body(d + 'owner').split())); N = list(map(int, body(d + 'neighbour').split()))
nc = max(O + N) + 1; nf = [0] * nc; quad = [True] * nc
for f, c in list(enumerate(O)) + list(enumerate(N)):
    nf[c] += 1; quad[c] = quad[c] and F[f] == 4
hexes = [c for c in range(nc) if nf[c] == 6 and quad[c]]
random.seed(seed); sel = random.sample(hexes, len(hexes) // 4)
open(d + 'sets/c', 'w').write('FoamFile { version 2.0; format ascii; class cellSet; location "constant/polyMesh/sets"; object c; }\n%d(%s)\n' % (len(sel), ' '.join(map(str, sel))))
PY
    refine_pair refineMesh_hex8_twice "$S/h1twice" . pass -overwrite
    refine_pair refineMesh_hex8_twiceNewTime "$S/h1twice" . pass
    cp -r "$S/c3d" "$S/h3d" && rm -f "$S/h3d/system/refineMeshDict"
    refine_pair refineMesh_hex8_noDict3D "$S/h3d" . pass -overwrite
    refine_pair refineMesh_hex8_all3D "$S/h1" . pass -all
    # Cells that are not hexahedra in the set: OpenFOAM cuts them with the
    # cell loopers (refused).
    cp -r "$S/h1twice" "$S/h1nonhex"
    sed -i 's/^set c;/set all;/' "$S/h1nonhex/system/refineMeshDict"
    python3 - "$S/h1nonhex" <<'PY'
import re, sys
d = sys.argv[1] + '/constant/polyMesh/'
s = open(d + 'owner').read(); s = s[s.index('}', s.index('FoamFile')) + 1:]
O = list(map(int, s[s.index('(') + 1:s.rindex(')')].split())); nc = max(O) + 1
open(d + 'sets/all', 'w').write('FoamFile { version 2.0; format ascii; class cellSet; location "constant/polyMesh/sets"; object all; }\n%d(%s)\n' % (nc, ' '.join(map(str, range(nc)))))
PY
    refine_pair refineMesh_hex8_nonHex "$S/h1nonhex" . refuse -overwrite
    RF_VELA_DIR=$S/h2 refine_pair refineMesh_hex8_control "$S/h1" . fail -overwrite
    rm -rf "${S:?}"/c2d "${S:?}"/c3d "${S:?}"/graded "${S:?}"/r[0-9]* "${S:?}"/rot "${S:?}"/exact "${S:?}"/nodict
    rm -rf "${S:?}"/h[0-9]* "${S:?}"/h3d "${S:?}"/h1twice "${S:?}"/h1nonhex
    replay_calls refineMesh refine_pair "$S"
fi

# Runs both setAlphaField, in subdirectory <sub> of a copy of <dir> (the
# vela side copies SA_VELA_DIR instead when set); binary cases are switched
# to ascii in both copies, since the volume fractions agree to round-off.
alpha_pair() {  # name dir sub expect args...
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${SA_VELA_DIR:-$dir}" "$WORK/$name.vela"
    local t
    for t in of vela; do
        if grep -qE '^ *writeFormat +binary' "$WORK/$name.$t/$sub/system/controlDict"; then
            sed -i -E 's/^( *writeFormat +)binary/\1ascii/' "$WORK/$name.$t/$sub/system/controlDict"; fi
    done
    (cd "$WORK/$name.of/$sub" && setAlphaField "$@" >log.setAlphaField 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM setAlphaField failed"; return; fi
        echo "FAIL $name: OpenFOAM setAlphaField failed"; fail=1; return; }
    local rc=0
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" setAlphaField "$@" >log.setAlphaField 2>&1) || rc=$?
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.setAlphaField")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela setAlphaField failed:"; tail -3 "$WORK/$name.vela/$sub/log.setAlphaField"; fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.setAlphaField) || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected setAlphaField; then
    S=$WORK/alpha-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # sa_case <dir> <vertices> <cells> <grading> <dict body>: a one-block
    # mesh (planar faces), alpha.water with assorted patch types, the dict.
    sa_case() {
        mkdir -p "$1/system" "$1/constant" "$1/0"
        cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$1/system/"
        sed -i -E 's/^( *writePrecision +).*/\117;/' "$1/system/controlDict"
        cat >"$1/system/blockMeshDict" <<EOD
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ( $2 );
blocks ( hex (0 1 2 3 4 5 6 7) ($3) simpleGrading ($4) );
boundary
(
    a { type wall; faces ((0 4 7 3)); }
    b { type patch; faces ((2 6 5 1)); }
    c { type patch; faces ((1 5 4 0)); }
    d { type patch; faces ((3 7 6 2)); }
    e { type ${6:-patch}; faces ((0 3 2 1) (4 5 6 7)); }
);
EOD
        cat >"$1/0/alpha.water" <<'EOD'
FoamFile { version 2.0; format ascii; class volScalarField; object alpha.water; }
dimensions [0 0 0 0 0 0 0];
internalField uniform 0.25;
boundaryField
{
    a { type zeroGradient; value uniform 7; }
    b { type calculated; value uniform 3; }
    c { type inletOutlet; inletValue uniform 0; value uniform 2; }
    d { type fixedValue; value uniform 4; }
    e { type zeroGradient; }
}
EOD
        if [ "${6:-patch}" = empty ]; then sed -i 's/e { type zeroGradient; }/e { type empty; }/' "$1/0/alpha.water"; fi
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object setAlphaFieldDict; }\n%s\n' "$5" \
            >"$1/system/setAlphaFieldDict"
        (cd "$1" && blockMesh >log.blockMesh 2>&1)
    }
    cube="(0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1)"
    # An affine (sheared, rotated) block: planar faces, no axis alignment.
    skew="(0 0 0) (1 0.2 0.1) (1.3 1.1 0.3) (0.3 0.9 0.2) (0.1 -0.2 1) (1.1 0 1.1) (1.4 0.9 1.3) (0.4 0.7 1.2)"
    flat="(0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1)"
    n=0
    for spec in "cube|7 7 7|1 1 1|type sphere; radius 0.3; origin (0.47 0.52 0.49);" \
                "cube|9 8 7|3 0.5 2|type sphere; radius 0.41; origin (0.5 0.5 0.5);" \
                "skew|8 7 6|1 2 0.5|type cylinder; radius 0.27; direction (0 0.6 0.8); origin (0.6 0.5 0.6);" \
                "cube|8 8 8|1 1 1|type cylinder; radius 0.25; direction (0 1 0); origin (0.5 0 0.5);" \
                "skew|7 7 7|1 1 1|type plane; direction (0.2 0.3 1); origin (0.6 0.5 0.6);" \
                "cube|6 6 6|1 1 1|type plane; direction (1 0 1); origin (0.5 0.5 0.5);" \
                "cube|12 3 6|2 1 1|type sin; direction (1 0 0); up (0 0 1); origin (-0.5 0 0.5); period 0.7; amplitude 0.1;" \
                "flat|16 16 1|1 1 1|type cylinder; radius 0.3; direction (0 0 1); origin (0.45 0.55 0);|empty" \
                "flat|20 10 1|1 1 1|type sin; direction (0 1 0); up (1 0 0); origin (0.513 0.021 0); period 0.4; amplitude 0.07;|empty"; do
        n=$((n + 1))
        IFS='|' read -r mesh cells grading body etype <<<"$spec"
        case $mesh in cube) v=$cube ;; skew) v=$skew ;; flat) v=$flat ;; esac
        sa_case "$S/a$n" "$v" "$cells" "$grading" "field alpha.water; $body" "$etype"
        alpha_pair "setAlphaField_$(echo "$body" | cut -d' ' -f2 | tr -d ';')_$n" "$S/a$n" . pass
    done
    # A quoted field name.
    cp -r "$S/a1" "$S/bin"
    sed -i 's/field alpha.water;/field "alpha.water";/' "$S/bin/system/setAlphaFieldDict"
    alpha_pair setAlphaField_quoted "$S/bin" . pass
    cp -r "$S/a1" "$S/ctl" && sed -i 's/radius 0.3;/radius 0.31;/' "$S/ctl/system/setAlphaFieldDict"
    SA_VELA_DIR=$S/ctl alpha_pair setAlphaField_control "$S/a1" . fail
    rm -rf "${S:?}"/a[0-9]* "${S:?}"/bin "${S:?}"/ctl
    replay_calls setAlphaField alpha_pair "$S"
fi

# Runs both surfaceFeatureExtract, in subdirectory <sub> of copies of <dir>
# (the vela side copies SFE_VELA_DIR instead when set). The outputs must
# agree byte for byte after their headers (compare_feature_edges.py) and the
# whole trees token by token (OBJ date lines dropped). When OpenFOAM stops
# with an error (a tutorial naming a missing surface), VelaCFD must stop too
# and leave the same files.
sfe_pair() {  # name dir sub expect args...
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${SFE_VELA_DIR:-$dir}" "$WORK/$name.vela"
    local orc=0 rc=0
    (cd "$WORK/$name.of/$sub" && surfaceFeatureExtract "$@" >log.surfaceFeatureExtract 2>&1) || orc=$?
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" surfaceFeatureExtract "$@" >log.surfaceFeatureExtract 2>&1) || rc=$?
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.surfaceFeatureExtract")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $orc != 0 ] && [ "$expect" != tutorial ]; then
        echo "FAIL $name: OpenFOAM surfaceFeatureExtract failed"; fail=1; return; fi
    if { [ $orc = 0 ] && [ $rc != 0 ]; } || { [ $orc != 0 ] && [ $rc != 1 ]; }; then
        echo "FAIL $name: vela surfaceFeatureExtract exit code $rc (OpenFOAM $orc):"
        tail -3 "$WORK/$name.vela/$sub/log.surfaceFeatureExtract"; fail=1; return; fi
    find "$WORK/$name.of" "$WORK/$name.vela" -path '*extendedFeatureEdgeMesh/*.obj' \
        -exec sed -i '/^# Wavefront OBJ file written/d' {} +
    local res ok=1
    res=$(python3 "$HERE/compare_feature_edges.py" "$WORK/$name.of/$sub" "$WORK/$name.vela/$sub") || ok=0
    if [ $ok = 1 ]; then
        res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.surfaceFeatureExtract) || ok=0
    fi
    local note=""
    [ $orc = 0 ] || note=" (both stop with an error)"
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name$note"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected surfaceFeatureExtract; then
    S=$WORK/sfe-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    python3 "$HERE/make_feature_surfaces.py" "$S/gen"
    for c in "$S"/gen/*; do
        sfe_pair "surfaceFeatureExtract_$(basename "$c")" "$c" . pass
    done
    cp -r "$S/gen/shapes" "$S/ctl"
    sed -i '/^ball.obj/,/^}/s/includedAngle 165;/includedAngle 160;/' "$S/ctl/system/surfaceFeatureExtractDict"
    SFE_VELA_DIR=$S/ctl sfe_pair surfaceFeatureExtract_control "$S/gen/shapes" . fail
    rm -rf "${S:?}/gen" "${S:?}/ctl"
    replay_calls surfaceFeatureExtract sfe_pair "$S"
fi

# Runs both mergeOrSplitBaffles on copies <name>.of / <name>.vela of <dir>, in
# its subdirectory <sub>, and compares the whole copies (compare_trees.py;
# the faceSet unordered). expect = pass | fail | tutorial (skipped when
# OpenFOAM itself fails). A must-fail control gives VelaCFD the case
# MSB_VELA_DIR.
msb_pair() {  # name dir sub expect args...
    local name=$1 dir=$2 sub=$3 expect=$4
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${MSB_VELA_DIR:-$dir}" "$WORK/$name.vela"
    (cd "$WORK/$name.of/$sub" && mergeOrSplitBaffles "$@" >log.mergeOrSplitBaffles 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM mergeOrSplitBaffles failed"
        else echo "FAIL $name: OpenFOAM mergeOrSplitBaffles failed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; }
    local rc=0
    (cd "$WORK/$name.vela/$sub" && "$BUILD/vela" mergeOrSplitBaffles "$@" >log.mergeOrSplitBaffles 2>&1) || rc=$?
    if [ $rc = 2 ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/$sub/log.mergeOrSplitBaffles")"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela mergeOrSplitBaffles failed:"; tail -3 "$WORK/$name.vela/$sub/log.mergeOrSplitBaffles"
        fail=1; return; fi
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.mergeOrSplitBaffles) || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected mergeOrSplitBaffles; then
    S=$WORK/msb-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Cavity 6x5 with two face zones made baffles by createBaffles: on new
    # patches (emptied by the merge), and on existing patches (which keep
    # their other faces) with nonuniform and uniform patch values.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base"
    sed -i 's/(20 20 1)/(6 5 1)/' "$S/base/system/blockMeshDict"
    prepare "$S/base"
    cat >"$S/base/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name f; type faceSet; action new; source boxToFace; box (0.04 0.02 -1) (0.06 0.08 1); }
    { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet f; }
    { name g; type faceSet; action new; source boxToFace; box (0.065 0.055 -1) (0.1 0.065 1); }
    { name gc; type cellSet; action new; source boxToCell; box (0 0.06 -1) (1 1 1); }
    { name gz; type faceZoneSet; action new; source setsToFaceZone; faceSet g; cellSet gc; }
);
DICT
    (cd "$S/base" && topoSet >log.topoSet 2>&1)
    H='FoamFile { version 2.0; format ascii; class dictionary; object createBafflesDict; }'
    mk() {  # name dict-body
        rm -rf "${S:?}/$1" && cp -r "$S/base" "$S/$1"
        printf '%s\ninternalFacesOnly true;\nbaffles\n{\n%s\n}\n' "$H" "$2" >"$S/$1/system/createBafflesDict"
        (cd "$S/$1" && createBaffles -overwrite >log.createBaffles 2>&1) || { echo "FAIL $1: createBaffles failed"; fail=1; }
    }
    mk sep 'b1 { type faceZone; zoneName fz; patches { master { name m1; type wall; } slave { name s1; type wall; } } }
    b2 { type faceZone; zoneName gz; patches { master { name m2; type wall; } slave { name s2; type wall; } } }'
    sed 's/object p;/object q;/; s/internalField   uniform 0;/internalField nonuniform List<scalar> 30(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30);/' \
        "$S/base/0/p" >"$S/base/0/q"
    sed -i '/fixedWalls/,/}/s/type            zeroGradient;/type fixedValue; value nonuniform List<scalar> 16(1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16);/' "$S/base/0/q"
    sed 's/object p;/object T;/; s/internalField   uniform 0;/internalField uniform 300;/; s/type            zeroGradient;/type fixedValue; value uniform 300;/' \
        "$S/base/0/p" >"$S/base/0/T"
    sed -i '/movingWall/,/}/s/value uniform 300;/value uniform 310;/' "$S/base/0/T"
    mk part 'b1 { type faceZone; zoneName fz; patches { master { name fixedWalls; type wall; }
        slave { name s1; type wall; patchFields { q { type fixedValue; value uniform 7; } } } } }
    b2 { type faceZone; zoneName gz; patches { master { name m2; type wall; } slave { name movingWall; type wall; } } }'
    cp -r "$S/part" "$S/bin"
    (cd "$S/bin" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null)
    msb_pair mergeOrSplitBaffles_newTime "$S/sep" . pass
    msb_pair mergeOrSplitBaffles_overwrite "$S/sep" . pass -overwrite
    msb_pair mergeOrSplitBaffles_partial "$S/part" . pass -overwrite
    msb_pair mergeOrSplitBaffles_detectOnly "$S/part" . pass -detectOnly
    msb_pair mergeOrSplitBaffles_binary "$S/bin" . pass
    MSB_VELA_DIR=$S/sep msb_pair mergeOrSplitBaffles_control "$S/part" . fail -overwrite
    # -split duplicates the points inside each baffle (the duplicatedPoints
    # pointSet is written too); the part case splits only along the zones.
    msb_pair mergeOrSplitBaffles_split "$S/sep" . pass -split -overwrite
    msb_pair mergeOrSplitBaffles_splitNewTime "$S/sep" . pass -split
    msb_pair mergeOrSplitBaffles_splitPartial "$S/part" . pass -split -overwrite
    MSB_VELA_DIR=$S/sep msb_pair mergeOrSplitBaffles_splitControl "$S/part" . fail -split -overwrite
    rm -rf "${S:?}/base" "${S:?}/sep" "${S:?}/part" "${S:?}/bin"
    # The tutorial merges and splits.
    replay_calls mergeOrSplitBaffles msb_pair "$S" 'mergeOrSplitBaffles( -split)?( -overwrite)?( -split)?[[:space:]]*$'
fi

# Runs both surfaceConvert on <input> into <output-name> in <name>.of /
# <name>.vela and compares the log from "Reading" (or the precision line)
# on and the output bytes, the date line of OBJ and VTK files dropped.
# expect = pass | fail (both must stop with an error) | control (VelaCFD
# reads SC_VELA_INPUT; the outputs must differ).
sc_pair() {  # name input output-name expect [args...]
    local name=$1 input=$2 out=$3 expect=$4
    shift 4
    local b; b=$(basename "$input")
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    mkdir -p "$WORK/$name.of" "$WORK/$name.vela"
    cp "$input" "$WORK/$name.of/$b"
    cp "${SC_VELA_INPUT:-$input}" "$WORK/$name.vela/$b"
    local orc=0 rc=0
    (cd "$WORK/$name.of" && surfaceConvert "$@" "$b" "$out" >log 2>&1) || orc=$?
    (cd "$WORK/$name.vela" && "$BUILD/vela" surfaceConvert "$@" "$b" "$out" >log 2>&1) || rc=$?
    if [ "$expect" = fail ]; then
        if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   $name (both stop: $(tail -1 "$WORK/$name.vela/log"))"
        else echo "FAIL $name: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    [ $orc = 0 ] || { echo "FAIL $name: OpenFOAM surfaceConvert failed"; fail=1; return; }
    [ $rc = 0 ] || { echo "FAIL $name: vela surfaceConvert failed:"; tail -3 "$WORK/$name.vela/log"; fail=1; return; }
    local ok=1
    diff <(sed -n '/^Reading\|^Output write/,$p' "$WORK/$name.of/log") "$WORK/$name.vela/log" >/dev/null || ok=0
    python3 - "$WORK/$name.of/$out" "$WORK/$name.vela/$out" <<'PY' || ok=0
import sys
a, b = (open(p, 'rb').read() for p in sys.argv[1:3])
def strip(s):
    lines = s.split(b'\n')
    return b'\n'.join(l for l in lines if not l.startswith((b'# Wavefront OBJ file written', b'surface written')))
sys.exit(0 if strip(a) == strip(b) else 1)
PY
    if [ "$expect" = control ]; then
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    else echo "FAIL $name: log or $out differs"; fail=1; fi
}

# Runs surface tool <tool> on a copy of <input> in <name>.of / <name>.vela
# (arguments: the input's file name is substituted for @) and compares the
# log from "Reading" on and every file written (bytes, the date line of OBJ
# and VTK files dropped).
st_pair() {  # tool name input args...
    local tool=$1 name=$2 input=$3
    shift 3
    local b; b=$(basename "$input")
    local args=() a
    for a in "$@"; do if [ "$a" = @ ]; then args+=("$b"); else args+=("$a"); fi; done
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    mkdir -p "$WORK/$name.of" "$WORK/$name.vela"
    cp "$input" "$WORK/$name.of/"; cp "$input" "$WORK/$name.vela/"
    (cd "$WORK/$name.of" && "$tool" "${args[@]}" >log 2>&1) || { echo "FAIL $name: OpenFOAM $tool failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" "$tool" "${args[@]}" >log 2>&1) ||
        { echo "FAIL $name: vela $tool failed:"; tail -2 "$WORK/$name.vela/log"; fail=1; return; }
    local ok=1
    diff <(sed -n '/^Reading/,$p' "$WORK/$name.of/log") "$WORK/$name.vela/log" >/dev/null || { ok=0; echo "$name: log differs"; }
    python3 - "$WORK/$name.of" "$WORK/$name.vela" "$b" <<'PY' || ok=0
import os, sys
a, b, inp = sys.argv[1:4]
fa = sorted(f for f in os.listdir(a) if f not in (inp, 'log'))
fb = sorted(f for f in os.listdir(b) if f not in (inp, 'log'))
if fa != fb: print('files', fa, fb); sys.exit(1)
def strip(s):
    return b'\n'.join(l for l in s.split(b'\n') if not l.startswith((b'# Wavefront OBJ file written', b'surface written')))
bad = [f for f in fa if strip(open(os.path.join(a, f), 'rb').read()) != strip(open(os.path.join(b, f), 'rb').read())]
if bad: print('differ:', bad[:5]); sys.exit(1)
PY
    if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    else echo "FAIL $name"; fail=1; fi
}

if selected surfaceConvert; then
    S=$WORK/sc-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    G=$TUT/resources/geometry
    # A small OBJ: faces before any group (zone0), a named group, a group
    # used twice, an unused point.
    cat >"$S/small.obj" <<'OBJ'
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 5 5 5
f 1 2 3
f 1 3 4
g top
f 1 2 5
g side
f 2 3 5
g top
f 3 4 5
OBJ
    for o in obj stl stlb vtk; do
        sc_pair "surfaceConvert_small_$o" "$S/small.obj" "out.$o" pass
    done
    sc_pair surfaceConvert_small_group "$S/small.obj" out.stl pass -group
    sc_pair surfaceConvert_small_scalePrecision "$S/small.obj" out.obj pass -scale 0.3 -precision 12
    for f in motorBike.obj.gz flange.stl.gz blob.stl.gz; do
        [ -f "$G/$f" ] || continue
        n=${f%%.*}
        for o in obj stl vtk; do sc_pair "surfaceConvert_${n}_$o" "$G/$f" "out.$o" pass; done
        sc_pair "surfaceConvert_${n}_group" "$G/$f" out.stl pass -group
    done
    if [ -f "$G/flange.stl.gz" ]; then
        # Binary STL in (written by OpenFOAM), every format out.
        (cd "$S" && surfaceConvert "$G/flange.stl.gz" flangeb.stlb >/dev/null 2>&1 && mv flangeb.stlb flangeb.stl)
        for o in obj stl stlb; do sc_pair "surfaceConvert_binary_$o" "$S/flangeb.stl" "out.$o" pass; done
        sc_pair surfaceConvert_flange_scale "$G/flange.stl.gz" out.obj pass -scale 0.001 -precision 10
    fi
    sc_pair surfaceConvert_sameFile "$S/small.obj" small.obj fail
    # surfaceMeshInfo: the whole output (polygons, groups out of order).
    cat >"$S/poly.obj" <<'OBJ'
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 5 5 5
g b
f 1 2 3 4
g a
f 1 2 5
g b
f 2 3 5
OBJ
    smi_ok=0
    for c in "poly.obj -areas" "poly.obj -areas -xml -scale 2" "small.obj -areas" "$G/flange.stl.gz -areas" \
        "$G/motorBike.obj.gz -areas" "$G/blob.stl.gz -xml" "$S/flangeb.stl -areas"; do
        set -- $c
        [ -f "$1" ] || [ -f "$S/$1" ] || continue
        a=$(cd "$S" && surfaceMeshInfo "$@" 2>&1) || { echo "FAIL surfaceMeshInfo $c: OpenFOAM failed"; fail=1; continue; }
        b=$(cd "$S" && "$BUILD/vela" surfaceMeshInfo "$@" 2>&1) || { echo "FAIL surfaceMeshInfo $c: vela failed"; fail=1; continue; }
        if [ "$a" = "$b" ]; then smi_ok=$((smi_ok + 1)); else echo "FAIL surfaceMeshInfo $c differs"; fail=1; fi
    done
    echo "ok   surfaceMeshInfo: $smi_ok surfaces identical"
    # surfacePointMerge (repeated until no points merge; all faces lost)
    # and surfaceSplitByPatch.
    st_pair surfacePointMerge surfacePointMerge_poly "$S/poly.obj" @ 1.5 out.obj
    st_pair surfacePointMerge surfacePointMerge_small "$S/small.obj" @ 1e-3 out.stl
    if [ -f "$G/flange.stl.gz" ]; then
        gunzip -c "$G/flange.stl.gz" >"$S/flange.stl"
        st_pair surfacePointMerge surfacePointMerge_flange "$S/flange.stl" @ 1e-3 out.obj
        st_pair surfacePointMerge surfacePointMerge_flangeNone "$S/flange.stl" @ 1e-9 out.stl
        st_pair surfacePointMerge surfacePointMerge_flangeScale "$S/flange.stl" -scale 1000 @ 1 out.vtk
        st_pair surfaceSplitByPatch surfaceSplitByPatch_flange "$S/flange.stl" @
        st_pair surfaceSplitByPatch surfaceSplitByPatch_binary "$S/flangeb.stl" @
    fi
    if [ -f "$G/motorBike.obj.gz" ]; then
        gunzip -c "$G/motorBike.obj.gz" >"$S/motorBike.obj"
        st_pair surfacePointMerge surfacePointMerge_motorBike "$S/motorBike.obj" @ 1e-3 out.obj
        st_pair surfaceSplitByPatch surfaceSplitByPatch_motorBike "$S/motorBike.obj" @
    fi
    st_pair surfaceSplitByPatch surfaceSplitByPatch_poly "$S/poly.obj" @
    # surfaceFind: the whole output from "Looking" on.
    sf_ok=0
    for c in "poly.obj" "poly.obj -x 0.6 -y 0.6 -z 0.4" "flange.stl -x 0.01 -y 0.002" "flangeb.stl -z -0.01" \
        "motorBike.obj -x 1 -y 0.1 -z 0.5"; do
        set -- $c
        [ -f "$S/$1" ] || continue
        a=$(cd "$S" && surfaceFind "$@" 2>&1 | sed -n '/^Looking/,$p')
        b=$(cd "$S" && "$BUILD/vela" surfaceFind "$@" 2>&1)
        if [ "$a" = "$b" ]; then sf_ok=$((sf_ok + 1)); else echo "FAIL surfaceFind $c differs"; fail=1; fi
    done
    echo "ok   surfaceFind: $sf_ok searches identical"
    sed 's/^v 1 1 0$/v 1 1 0.01/' "$S/small.obj" >"$S/ctl.obj"
    a=$(cd "$S" && surfaceMeshInfo small.obj -areas 2>&1); b=$(cd "$S" && "$BUILD/vela" surfaceMeshInfo ctl.obj -areas 2>&1 || true)
    SC_VELA_INPUT=$S/ctl.obj sc_pair surfaceConvert_control "$S/small.obj" out.obj control
    if [ "$a" != "$b" ]; then echo "ok   surfaceMeshInfo_control (must-fail control failed as it should)"
    else echo "FAIL surfaceMeshInfo_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi

if selected surfaceOrient; then
    S=$WORK/so-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # A unit cube with inconsistent triangles, a duplicated (non-manifold)
    # face, and an open variant: points nearest a vertex, an edge, a face,
    # inside and on the surface.
    cat >"$S/cube.obj" <<'OBJ'
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 1 0 1
v 1 1 1
v 0 1 1
g bottom
f 1 3 2
f 1 4 3
g top
f 5 6 7
f 5 8 7
g sides
f 1 2 6
f 1 6 5
f 2 3 7
f 2 7 6
f 3 4 8
f 3 8 7
f 4 1 5
f 4 5 8
g lid
f 1 2 3
OBJ
    grep -v '^f 5 8 7$\|^f 1 2 3$' "$S/cube.obj" >"$S/open.obj"
    i=0
    for f in cube open; do
        for p in '(2 2 2)' '(2 2 0.5)' '(0.5 0.5 3)' '(0.5 0.5 0.5)' '(0 0 0)'; do
            i=$((i + 1))
            st_pair surfaceOrient "surfaceOrient_${f}_$i" "$S/$f.obj" @ "$p" out.obj
            st_pair surfaceOrient "surfaceOrient_${f}_${i}_inside" "$S/$f.obj" -inside @ "$p" out.stl
        done
    done
    st_pair surfaceOrient surfaceOrient_cube_scaleVtk "$S/cube.obj" -scale 2 @ '(1 1 3)' out.vtk
    st_pair surfaceOrient surfaceOrient_cube_stlb "$S/cube.obj" @ '(1 2 3)' out.stlb
    # The tutorial calls (foamyHexMesh simpleShapes, mixerVessel), and the
    # flange with a third of its triangles flipped.
    FT=$TUT/mesh/foamyHexMesh
    for f in cone sphere; do
        [ -f "$FT/simpleShapes/constant/triSurface/$f.stl" ] &&
            st_pair surfaceOrient "surfaceOrient_$f" "$FT/simpleShapes/constant/triSurface/$f.stl" @ -inside '(0 -0.5 0)' out.stl
    done
    R=$FT/mixerVessel/constant/triSurface/rawSurfaces
    for f in shaft shaftRotating stirrer; do
        [ -f "$R/$f.stl" ] && st_pair surfaceOrient "surfaceOrient_$f" "$R/$f.stl" -inside @ '(0 0.1 1)' out.stl
    done
    if [ -f "$TUT/resources/geometry/flange.stl.gz" ]; then
        gunzip -c "$TUT/resources/geometry/flange.stl.gz" | python3 -c '
import sys, random
random.seed(7)
lines = sys.stdin.read().split("\n"); out = []; i = 0
while i < len(lines):
    if lines[i].strip().startswith("outer loop"):
        v = lines[i + 1:i + 4]
        if random.random() < 0.3: v = [v[1], v[0], v[2]]
        out += [lines[i]] + v; i += 4
    else:
        out.append(lines[i]); i += 1
sys.stdout.write("\n".join(out))' >"$S/flange.stl"
        st_pair surfaceOrient surfaceOrient_flangeScrambled "$S/flange.stl" @ '(0.01 0.02 -0.03)' out.obj
        st_pair surfaceOrient surfaceOrient_flangeScrambledInside "$S/flange.stl" -inside @ '(100 100 100)' out.stl
    fi
    rc=0; (cd "$S" && "$BUILD/vela" surfaceOrient -usePierceTest cube.obj '(2 2 2)' x.obj >/dev/null 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "ok   surfaceOrient -usePierceTest refused"; else echo "FAIL surfaceOrient -usePierceTest exit code $rc"; fail=1; fi
    # Must-fail control: the point taken as inside by VelaCFD only.
    (cd "$S" && surfaceOrient cube.obj '(2 2 2)' a.obj >/dev/null 2>&1 &&
        "$BUILD/vela" surfaceOrient -inside cube.obj '(2 2 2)' b.obj >/dev/null 2>&1)
    if ! cmp -s <(grep -v '^# Wavefront' "$S/a.obj") <(grep -v '^# Wavefront' "$S/b.obj"); then
        echo "ok   surfaceOrient_control (must-fail control failed as it should)"
    else echo "FAIL surfaceOrient_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi



if selected surfaceSubset; then
    S=$WORK/ss-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    G=$TUT/resources/geometry
    printf 'v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\ng bottom\nf 1 3 2\nf 1 4 3\ng top\nf 5 6 7\nf 5 7 8\ng sides\nf 1 2 6\nf 1 6 5\nf 2 3 7\nf 2 7 6\nf 3 4 8\nf 3 8 7\nf 4 1 5\nf 4 5 8\n' >"$S/cube.obj"
    surfs=cube.obj
    [ -f "$G/flange.stl.gz" ] && gunzip -c "$G/flange.stl.gz" >"$S/flange.stl" && surfs="$surfs flange.stl"
    [ -f "$G/motorBike.obj.gz" ] && gunzip -c "$G/motorBike.obj.gz" >"$S/motorBike.obj" && surfs="$surfs motorBike.obj"
    ssd() {  # name body
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object surfaceSubsetDict; }\n%s\n' "$2" >"$S/$1"
    }
    none='localPoints (); edges (); zone (); addFaceNeighbours no;'
    ssd faces "faces (0 5); $none"
    ssd mixed 'faces (0 5 10); localPoints (3 7); edges (2 11); zone ((0 -0.01 -0.01) (0.02 0.01 0.01)); addFaceNeighbours yes; invertSelection true;'
    ssd pointNormal "faces (); $none plane { planeType pointAndNormal; pointAndNormalDict { point (0 0 0); normal (0 0 1); } distance 0.005; cosAngle 0.9; }"
    ssd embedded "faces (); $none plane { planeType embeddedPoints; embeddedPointsDict { point1 (0 0 0.001); point2 (1 0 0.002); point3 (0 1 0.001); } distance 0.01; cosAngle 0.5; }"
    ssd equation 'faces (1); localPoints (); edges (); zone ((-1 -1 -1) (0.5 0.5 0.5)); addFaceNeighbours yes; plane { planeType planeEquation; planeEquationDict { a 0; b 0; c 2; d -1; } distance 0.2; cosAngle 0.1; }'
    ssd neighbours 'faces (2 3 4 9); localPoints (5); edges (7); zone ((0 0 0) (1 1 1)); addFaceNeighbours yes;'
    ssd badPoint "faces (0); localPoints (99999999); edges (); zone (); addFaceNeighbours no;"
    ss_ok=0
    for d in faces mixed pointNormal embedded equation neighbours badPoint; do
        for f in $surfs; do
            for o in obj stl; do
                a=$(cd "$S" && surfaceSubset "$d" "$f" "of.$o" 2>&1) && ar=0 || ar=$?
                b=$(cd "$S" && "$BUILD/vela" surfaceSubset "$d" "$f" "vela.$o" 2>&1) && br=0 || br=$?
                if [ $ar != 0 ]; then
                    if [ $br = 1 ]; then ss_ok=$((ss_ok + 1)); else echo "FAIL surfaceSubset $d $f $o: OpenFOAM failed, vela exit $br"; fail=1; fi
                    continue
                fi
                [ $br = 0 ] || { echo "FAIL surfaceSubset $d $f $o: vela failed: $(echo "$b" | tail -1)"; fail=1; continue; }
                if [ "$(echo "$a" | sed -n '/^Reading dict/,$p' | sed 's/of\./X./')" = "$(echo "$b" | sed 's/vela\./X./')" ] &&
                    cmp -s <(grep -av '^# Wavefront\|^o ' "$S/of.$o") <(grep -av '^# Wavefront\|^o ' "$S/vela.$o"); then
                    ss_ok=$((ss_ok + 1))
                else echo "FAIL surfaceSubset $d $f $o differs"; fail=1; fi
            done
        done
    done
    echo "ok   surfaceSubset: $ss_ok selections identical (or both stop)"
    ssd surface "faces (); $none surface { name \"cube.obj\"; outside yes; }"
    rc=0; (cd "$S" && "$BUILD/vela" surfaceSubset surface cube.obj x.obj >/dev/null 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "ok   surfaceSubset surface entry refused"; else echo "FAIL surfaceSubset surface entry exit code $rc"; fail=1; fi
    # Must-fail control: VelaCFD selects one more face.
    ssd ctl "faces (0 6); $none"
    (cd "$S" && surfaceSubset faces cube.obj a.obj >/dev/null 2>&1 && "$BUILD/vela" surfaceSubset ctl cube.obj b.obj >/dev/null 2>&1)
    if ! cmp -s <(grep -v '^# Wavefront\|^o ' "$S/a.obj") <(grep -v '^# Wavefront\|^o ' "$S/b.obj"); then
        echo "ok   surfaceSubset_control (must-fail control failed as it should)"
    else echo "FAIL surfaceSubset_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi

if selected surfaceAdd; then
    S=$WORK/sa-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    R=$TUT/mesh/foamyHexMesh/mixerVessel/constant/triSurface/rawSurfaces
    for f in outlet vessel shaft shaftRotating gasInlet sparger stirrer baffles; do
        [ -f "$R/$f.stl" ] && cp "$R/$f.stl" "$S/"
    done
    # Cube with groups; triangles sharing an edge three times and a
    # degenerate one; points that merge into a degenerate triangle.
    printf 'v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\ng bottom\nf 1 3 2\nf 1 4 3\ng top\nf 5 6 7\nf 5 7 8\ng sides\nf 1 2 6\nf 1 6 5\nf 2 3 7\nf 2 7 6\nf 3 4 8\nf 3 8 7\nf 4 1 5\nf 4 5 8\n' >"$S/cube.obj"
    printf 'v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 -1 0\nv 0 0 1\nf 1 2 3\nf 1 2 4\nf 1 2 5\n' >"$S/fan.obj"
    printf 'v 5 5 5\nv 6 5 5\nv 5 6 5\nf 1 2 3\nf 1 2 2\n' >"$S/degen.obj"
    printf 'v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1 0 0\nv 9 9 9\nf 1 2 3\nf 1 2 4\nf 2 3 1\n' >"$S/dup.obj"
    printf '3((0 0 0) (7 7 7) (8 8 8))\n' >"$S/extra"
    sa_ok=0
    sa() {  # output args...
        local o=$1; shift
        local a b ar=0 br=0
        a=$(cd "$S" && surfaceAdd "$@" "of_$o" 2>&1) || ar=$?
        b=$(cd "$S" && "$BUILD/vela" surfaceAdd "$@" "vela_$o" 2>&1) || br=$?
        if [ $ar != 0 ] || [ $br != 0 ]; then echo "FAIL surfaceAdd $o: exit codes OpenFOAM $ar, vela $br"; fail=1; return; fi
        if [ "$(echo "$a" | sed -n '/^Reading/,$p' | sed "s/of_$o/X/")" = "$(echo "$b" | sed "s/vela_$o/X/")" ] &&
            cmp -s <(grep -av '^# Wavefront\|^o \|^surface written' "$S/of_$o") <(grep -av '^# Wavefront\|^o \|^surface written' "$S/vela_$o"); then
            sa_ok=$((sa_ok + 1))
        else echo "FAIL surfaceAdd $o ($*) differs"; fail=1; fi
    }
    if [ -f "$S/vessel.stl" ]; then
        sa vessel.stl outlet.stl vessel.stl          # the mixerVessel tutorial call
        sa vesselMerged.obj outlet.stl vessel.stl -mergeRegions
        sa vesselMerged.stl outlet.stl vessel.stl -mergeRegions
        sa shaft.vtk shaft.stl shaftRotating.stl -scale 2
        sa sparger.stl gasInlet.stl sparger.stl
        sa stirrer.obj stirrer.stl baffles.stl -mergeRegions
        sa mixed.stlb vessel.stl cube.obj
    fi
    sa cubes.obj cube.obj cube.obj                    # every triangle duplicated
    sa cubesMerged.stl cube.obj cube.obj -mergeRegions
    sa fan.obj fan.obj degen.obj
    sa dup.obj dup.obj degen.obj
    sa points.obj dup.obj unused -points extra
    echo "ok   surfaceAdd: $sa_ok additions identical"
    # Must-fail control: VelaCFD adds a different second surface.
    (cd "$S" && surfaceAdd cube.obj fan.obj a.obj >/dev/null 2>&1 && "$BUILD/vela" surfaceAdd cube.obj dup.obj b.obj >/dev/null 2>&1)
    if ! cmp -s <(grep -v '^# Wavefront\|^o ' "$S/a.obj") <(grep -v '^# Wavefront\|^o ' "$S/b.obj"); then
        echo "ok   surfaceAdd_control (must-fail control failed as it should)"
    else echo "FAIL surfaceAdd_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi

if selected surfaceClean; then
    S=$WORK/scl-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    [ -f "$TUT/resources/geometry/flange.stl.gz" ] && zcat "$TUT/resources/geometry/flange.stl.gz" >"$S/flange.stl"
    # Jittered 10x10 grids of two patches with vertices pulled close to a
    # neighbour (short edges) or onto a diagonal (slivers).
    for seed in 1 2 7 13 14; do
        python3 - "$seed" "$S/g$seed.obj" <<'EOF'
import sys, random
random.seed(int(sys.argv[1]))
n = 10
pts = []
for j in range(n + 1):
    for i in range(n + 1):
        pts.append([i + random.uniform(-0.3, 0.3) * (0 < i < n), j + random.uniform(-0.3, 0.3) * (0 < j < n),
                    0.1 * random.random()])
for k in range(n // 2 + 1):
    i = random.randint(1, n - 1)
    j = random.randint(1, n - 1)
    p = pts[j * (n + 1) + i]
    q = pts[j * (n + 1) + i + 1]
    t = random.choice([0.02, 0.95, 0.5])
    if t == 0.5:
        a = pts[(j - 1) * (n + 1) + i + 1]
        b = pts[(j + 1) * (n + 1) + i - 1]
        p[0] = 0.5 * (a[0] + b[0]) + 0.01
        p[1] = 0.5 * (a[1] + b[1])
    else:
        p[0] += (q[0] - p[0]) * t
        p[1] += (q[1] - p[1]) * t
with open(sys.argv[2], 'w') as f:
    for p in pts:
        f.write('v %.10g %.10g %.10g\n' % tuple(p))
    for r in (0, 1):
        f.write('g patch%d\n' % r)
        for j in range(n):
            for i in range(n):
                if (i >= n // 2) == r:
                    a = j * (n + 1) + i + 1
                    f.write('f %d %d %d\nf %d %d %d\n' % (a, a + 1, a + n + 2, a, a + n + 2, a + n + 1))
EOF
    done
    scl_ok=0
    scl() {  # expect(pass|refuse) output input length quality [options]
        local expect=$1 o=$2; shift 2
        local a b ar=0 br=0
        a=$(cd "$S" && timeout "$([ "$expect" = refuse ] && echo 20 || echo 120)" surfaceClean "$@" "of_$o" 2>&1) || ar=$?
        b=$(cd "$S" && "$BUILD/vela" surfaceClean "$@" "vela_$o" 2>&1) || br=$?
        if [ "$expect" = refuse ]; then
            if [ $ar != 0 ] && [ $br = 2 ]; then echo "ok   surfaceClean $o (refused: $(echo "$b" | tail -1))"
            else echo "FAIL surfaceClean $o: expected OpenFOAM to fail and vela to refuse (exit codes $ar, $br)"; fail=1; fi
            return
        fi
        if [ $ar != 0 ] || [ $br != 0 ]; then echo "FAIL surfaceClean $o: exit codes OpenFOAM $ar, vela $br"; fail=1; return; fi
        if [ "$(echo "$a" | sed -n '/^Reading surface/,$p' | sed "s/of_$o/X/")" = "$(echo "$b" | sed "s/vela_$o/X/")" ] &&
            cmp -s <(grep -av '^# Wavefront\|^o \|^surface written' "$S/of_$o") <(grep -av '^# Wavefront\|^o \|^surface written' "$S/vela_$o"); then
            scl_ok=$((scl_ok + 1))
        else echo "FAIL surfaceClean $o ($*) differs"; fail=1; fi
    }
    for seed in 1 2 7 13 14; do
        scl pass "g${seed}a.obj" "g$seed.obj" 0.3 0.01  # short edges and one sliver collapse
        scl pass "g${seed}b.obj" "g$seed.obj" 0.1 0     # short edges only
    done
    scl pass g1.stl g1.obj 0.25 0
    scl pass g2.vtk g2.obj 0.35 0.02
    scl pass g7s.obj g7.obj 0.3 0.01 -scale 2
    scl pass g7n.obj g7.obj 0.3 0.01 -noClean
    [ -f "$S/flange.stl" ] && scl pass flange.stl flange.stl 0.0002 0   # nothing to collapse
    echo "ok   surfaceClean: $scl_ok cleanings identical"
    # OpenFOAM aborts (a triangle marked onto two edges) or never stops.
    [ -f "$S/flange.stl" ] && scl refuse flangeTwoEdges.obj flange.stl 0.0004 0
    scl refuse g1Loop.obj g1.obj 0.4 0
    # Must-fail control: VelaCFD cleans with another length.
    (cd "$S" && surfaceClean g1.obj 0.3 0.01 a.obj >/dev/null 2>&1 && "$BUILD/vela" surfaceClean g1.obj 0.1 0.01 b.obj >/dev/null 2>&1)
    if ! cmp -s <(grep -v '^# Wavefront\|^o ' "$S/a.obj") <(grep -v '^# Wavefront\|^o ' "$S/b.obj"); then
        echo "ok   surfaceClean_control (must-fail control failed as it should)"
    else echo "FAIL surfaceClean_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi

if selected surfaceToPatch; then
    S=$WORK/stp-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # A walled 4x4x4 box (cavity's blockMeshDict).
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/box"
    sed -i 's/(20 20 1)/(4 4 4)/; s/type empty;/type wall;/' "$S/box/system/blockMeshDict"
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    # Box surfaces: one region per side (STL), named after the mesh patches,
    # shifted, shrunk (faces out of reach), and OBJs with two groups,
    # inward and outward.
    python3 - "$S/box" <<'EOF'
import sys
d = sys.argv[1]
def sides(x0, y0, z0, x1, y1, z1):
    P = lambda i, j, k: ((x0, x1)[i], (y0, y1)[j], (z0, z1)[k])
    return [[P(0, 0, 0), P(0, 0, 1), P(0, 1, 1), P(0, 1, 0)], [P(1, 0, 0), P(1, 1, 0), P(1, 1, 1), P(1, 0, 1)],
            [P(0, 0, 0), P(1, 0, 0), P(1, 0, 1), P(0, 0, 1)], [P(0, 1, 0), P(0, 1, 1), P(1, 1, 1), P(1, 1, 0)],
            [P(0, 0, 0), P(0, 1, 0), P(1, 1, 0), P(1, 0, 0)], [P(0, 0, 1), P(1, 0, 1), P(1, 1, 1), P(0, 1, 1)]]
def stl(name, box, names=('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')):
    with open(d + '/' + name, 'w') as f:
        for n, s in zip(names, sides(*box)):
            f.write('solid %s\n' % n)
            for t in ((s[0], s[1], s[2]), (s[0], s[2], s[3])):
                f.write(' facet normal 0 0 0\n  outer loop\n')
                for p in t:
                    f.write('   vertex %.9g %.9g %.9g\n' % p)
                f.write('  endloop\n endfacet\n')
            f.write('endsolid %s\n' % n)
def obj(name, flip):
    with open(d + '/' + name, 'w') as f:
        ss = sides(0, 0, 0, 0.1, 0.1, 0.01)
        for s in ss:
            for p in s:
                f.write('v %g %g %g\n' % p)
        for k in range(6):
            f.write('g %s\n' % ('sideA' if k < 3 else 'sideB'))
            a = 4 * k + 1
            for t in ((a, a + 1, a + 2), (a, a + 2, a + 3)):
                if flip:
                    t = (t[0], t[2], t[1])
                f.write('f %d %d %d\n' % t)
stl('box.stl', (0, 0, 0, 0.1, 0.1, 0.01))
stl('named.stl', (0, 0, 0, 0.1, 0.1, 0.01), ('fixedWalls', 'fixedWalls', 'fixedWalls', 'movingWall', 'frontAndBack', 'frontAndBack'))
stl('off.stl', (0.00005, 0, 0, 0.1, 0.1, 0.01))
stl('far.stl', (0.001, 0.001, 0, 0.099, 0.1, 0.01))
stl('boxChanged.stl', (0, 0, 0, 0.1, 0.1, 0.01), ('xmin', 'xmax', 'ymin', 'ymax', 'zmax', 'zmin'))
obj('flip.obj', True)
obj('half.obj', False)
EOF
    # ... binary, with a faceSet (half of fixedWalls) and a faceZone on it.
    cp -r "$S/box" "$S/boxBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/boxBinary/system/controlDict"
    cat >"$S/boxBinary/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name fs; type faceSet; action new; source patchToFace; patch fixedWalls; }
 { name fs; type faceSet; action subset; source boxToFace; box (-1 -1 -1) (0.05 1 1); }
 { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet fs; }
);
EOF
    (cd "$S/boxBinary" && topoSet >/dev/null 2>&1)
    # The flange snappyHexMesh tutorial mesh and its four-region surface.
    cp -r "$TUT/mesh/snappyHexMesh/flange" "$S/flange"
    cp "$TUT/resources/geometry/flange.stl.gz" "$S/flange/constant/triSurface/"
    (cd "$S/flange" && blockMesh >/dev/null 2>&1 && surfaceFeatureExtract >/dev/null 2>&1 &&
        snappyHexMesh -overwrite >/dev/null 2>&1 && zcat constant/triSurface/flange.stl.gz >flange.stl)
    stp_ok=0
    stp() {  # expect(pass|refuse|control) name case args... (control: VelaCFD reads boxChanged.stl)
        local expect=$1 n=$2 c=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$c" "$S/vela/$n"
        local rc=0
        if [ "$expect" = control ]; then
            (cd "$S/vela/$n" && "$BUILD/vela" surfaceToPatch boxChanged.stl >../$n.log 2>&1) || rc=$?
        else
            (cd "$S/vela/$n" && "$BUILD/vela" surfaceToPatch "$@" >../$n.log 2>&1) || rc=$?
        fi
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfaceToPatch_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL surfaceToPatch_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of/$n" && surfaceToPatch "$@" >../$n.log 2>&1) || { echo "FAIL surfaceToPatch_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfaceToPatch_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceToPatch_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceToPatch_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then stp_ok=$((stp_ok + 1))
        else echo "$res" | head -5; echo "FAIL surfaceToPatch_$n ($*) differs"; fail=1; fi
    }
    stp pass box box box.stl
    stp pass named box named.stl
    stp pass off box off.stl
    stp pass far box far.stl
    stp pass farTol box far.stl -tol 0.05
    stp pass flip box flip.obj -tol 0.2
    stp pass half box half.obj
    stp pass wide box box.stl -tol 0.5
    stp pass faceSet boxBinary box.stl -faceSet fs
    stp pass faceSetFlip boxBinary flip.obj -faceSet fs -tol 0.2
    stp pass binary boxBinary box.stl
    stp pass flange flange flange.stl
    stp pass flangeTol flange flange.stl -tol 0.01
    stp pass flangeWide flange flange.stl -tol 0.5
    echo "ok   surfaceToPatch: $stp_ok repatchings identical"
    stp refuse region box box.stl -region other
    stp control control box box.stl
    rm -rf "${S:?}"
fi

if selected surfacePatch; then
    S=$WORK/spa-cases
    rm -rf "${S:?}" && mkdir -p "$S/base/system" "$S/base/constant/triSurface"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/controlDict" "$S/base/system/"
    T=$S/base/constant/triSurface
    [ -f "$TUT/resources/geometry/flange.stl.gz" ] && zcat "$TUT/resources/geometry/flange.stl.gz" >"$T/flange.stl"
    # A jittered 8x8 grid of two groups (every edge a feature edge at small
    # angles), a box OBJ with two groups of three sides and a unit cube STL
    # with one solid per side.
    python3 - "$T" <<'EOF'
import sys, random
d = sys.argv[1]
random.seed(1)
n = 8
with open(d + '/grid.obj', 'w') as f:
    for j in range(n + 1):
        for i in range(n + 1):
            f.write('v %.10g %.10g %.10g\n' % (i + random.uniform(-0.3, 0.3) * (0 < i < n),
                                              j + random.uniform(-0.3, 0.3) * (0 < j < n), 0.1 * random.random()))
    for r in (0, 1):
        f.write('g patch%d\n' % r)
        for j in range(n):
            for i in range(n):
                if (i >= n // 2) == r:
                    a = j * (n + 1) + i + 1
                    f.write('f %d %d %d\nf %d %d %d\n' % (a, a + 1, a + n + 2, a, a + n + 2, a + n + 1))
def sides(x1, y1, z1):
    P = lambda i, j, k: ((0, x1)[i], (0, y1)[j], (0, z1)[k])
    return [[P(0, 0, 0), P(0, 0, 1), P(0, 1, 1), P(0, 1, 0)], [P(1, 0, 0), P(1, 1, 0), P(1, 1, 1), P(1, 0, 1)],
            [P(0, 0, 0), P(1, 0, 0), P(1, 0, 1), P(0, 0, 1)], [P(0, 1, 0), P(0, 1, 1), P(1, 1, 1), P(1, 1, 0)],
            [P(0, 0, 0), P(0, 1, 0), P(1, 1, 0), P(1, 0, 0)], [P(0, 0, 1), P(1, 0, 1), P(1, 1, 1), P(0, 1, 1)]]
with open(d + '/box.obj', 'w') as f:
    for s in sides(0.1, 0.1, 0.01):
        for p in s:
            f.write('v %g %g %g\n' % p)
    for k in range(6):
        f.write('g %s\n' % ('sideA' if k < 3 else 'sideB'))
        a = 4 * k + 1
        f.write('f %d %d %d\nf %d %d %d\n' % (a, a + 2, a + 1, a, a + 3, a + 2))
with open(d + '/box6.stl', 'w') as f:
    for nm, s in zip(('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax'), sides(1, 1, 1)):
        f.write('solid %s\n' % nm)
        for t in ((s[0], s[1], s[2]), (s[0], s[2], s[3])):
            f.write(' facet normal 0 0 0\n  outer loop\n')
            for p in t:
                f.write('   vertex %g %g %g\n' % p)
            f.write('  endloop\n endfacet\n')
        f.write('endsolid %s\n' % nm)
EOF
    spdict() {  # name geometry-names surfaces-body
        local g="" x
        for x in $2; do g="$g $x { type triSurfaceMesh; }"; done
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object surfacePatchDict; }\ngeometry {%s }\nsurfaces\n{\n%s\n}\n' "$g" "$3" >"$S/$1.dict"
    }
    # Global and per-region modifiers, regex regions (matched against the
    # names the surface was read with), single-face sub regions (kept in
    # their region), an unchanged surface, and refusals.
    spdict flange "flange.stl" 'flange.stl { type autoPatch; featureAngle 45; }'
    spdict mixed "flange.stl box.obj grid.obj box6.stl" '
    flange.stl { type autoPatch; featureAngle 10; }
    box.obj { type autoPatch; featureAngle 10; }
    grid.obj { regions { patch0 { type autoPatch; featureAngle 0; } } }
    box6.stl { regions { ".*" { type autoPatch; featureAngle 30; } } }'
    spdict both "flange.stl grid.obj" '
    flange.stl { type autoPatch; featureAngle 170; regions { patch2 { type autoPatch; featureAngle 5; } } }
    grid.obj { type autoPatch; featureAngle 3; }'
    spdict stale "grid.obj box.obj" '
    grid.obj { type autoPatch; featureAngle 5; regions { "patch.*" { type autoPatch; featureAngle 3; } patch00 { type autoPatch; featureAngle 1; } } }
    box.obj { regions { sideB { type autoPatch; featureAngle 10; } sideA { type autoPatch; featureAngle 10; } } }'
    spdict angles "grid.obj box6.stl" '
    grid.obj { type autoPatch; featureAngle 1; }
    box6.stl { type autoPatch; featureAngle 95; }'
    spdict unchanged "box6.stl grid.obj" '
    box6.stl { type autoPatch; featureAngle 95; }
    grid.obj { type autoPatch; featureAngle 89; }'
    spdict cut "box6.stl box.obj" '
    box6.stl { type cut; cutters (box.obj); }'
    spdict controlVela "flange.stl" 'flange.stl { type autoPatch; featureAngle 44; }'
    spa_ok=0
    spa() {  # expect(pass|refuse|control) name dict
        local expect=$1 n=$2 dict=$3 rc=0
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/base" "$S/of_$n" && cp -r "$S/base" "$S/vela_$n"
        cp "$S/$dict.dict" "$S/of_$n/system/surfacePatchDict"
        if [ "$expect" = control ]; then cp "$S/controlVela.dict" "$S/vela_$n/system/surfacePatchDict"
        else cp "$S/$dict.dict" "$S/vela_$n/system/surfacePatchDict"; fi
        (cd "$S/vela_$n" && "$BUILD/vela" surfacePatch >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfacePatch_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL surfacePatch_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && surfacePatch >../of_$n.log 2>&1) || { echo "FAIL surfacePatch_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfacePatch_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   surfacePatch_$n (must-fail control failed as it should)"
            else echo "FAIL surfacePatch_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then spa_ok=$((spa_ok + 1))
        else echo "$res" | head -5; echo "FAIL surfacePatch_$n differs"; fail=1; fi
    }
    for c in flange mixed both stale angles unchanged; do spa pass "$c" "$c"; done
    echo "ok   surfacePatch: $spa_ok repatchings identical"
    spa refuse cut cut
    spa control control flange
    rm -rf "${S:?}"
fi

if selected extrude2DMesh; then
    S=$WORK/e2d-cases
    rm -rf "${S:?}" && mkdir -p "$S/base/system"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/base/system/"
    # Jittered grids of quads and triangles (counter-clockwise), one with a
    # hole and OBJ groups (more open edges than OpenFOAM's EdgeMap holds
    # before it grows), and 2-D polyMeshes (2-point faces) built from them.
    python3 - "$S" <<'EOF'
import sys, os, random
S = sys.argv[1]
def surf(seed, n, out, hole):
    random.seed(seed)
    P = [(i + random.uniform(-.25, .25) * (0 < i < n), 1 + j + random.uniform(-.25, .25) * (0 < j < n), 0.0)
         for j in range(n + 1) for i in range(n + 1)]
    faces = []
    for j in range(n):
        for i in range(n):
            if hole and n // 3 <= i < 2 * n // 3 and n // 3 <= j < 2 * n // 3:
                continue
            a = j * (n + 1) + i
            b, c, d = a + 1, a + n + 2, a + n + 1
            r = random.random()
            faces += [[a, b, c, d]] if r < 0.5 else [[a, b, c], [a, c, d]] if r < 0.75 else [[a, b, d], [b, c, d]]
    with open(out, 'w') as f:
        for p in P:
            f.write('v %.9g %.9g %.9g\n' % p)
        for k, fc in enumerate(faces):
            if hole and k % 7 == 0:
                f.write('g g%d\n' % (k % 3))
            f.write('f ' + ' '.join(str(v + 1) for v in fc) + '\n')
    return P, faces
def poly2d(P, cells, out):
    emap = {}
    for c, f in enumerate(cells):
        for i in range(len(f)):
            a, b = f[i], f[(i + 1) % len(f)]
            emap.setdefault((min(a, b), max(a, b)), []).append((c, (a, b)))
    internal, bnd = [], {'lower': [], 'rest': []}
    for v in emap.values():
        if len(v) == 2:
            (c0, e0), (c1, _) = sorted(v)
            internal.append((c0, c1, e0))
        else:
            c, e = v[0]
            bnd['lower' if 0.5 * (P[e[0]][1] + P[e[1]][1]) < 1 + 1e-9 else 'rest'].append((c, e))
    internal.sort()
    faces = [e for _, _, e in internal]
    own = [c for c, _, _ in internal]
    nei = [c for _, c, _ in internal]
    starts = {}
    for k in ('lower', 'rest'):
        starts[k] = len(faces)
        for c, e in sorted(bnd[k]):
            faces.append(e)
            own.append(c)
    os.makedirs(out)
    def write(name, cls, body, note=''):
        with open(out + '/' + name, 'w') as f:
            f.write('FoamFile { version 2.0; format ascii; class %s; %s location "constant/polyMesh"; object %s; }\n%s'
                    % (cls, note, name, body))
    note = 'note "nPoints:%d  nCells:%d  nFaces:%d  nInternalFaces:%d";' % (len(P), len(cells), len(faces), len(internal))
    write('points', 'vectorField', '%d\n(\n' % len(P) + ''.join('(%.12g %.12g %.12g)\n' % p for p in P) + ')\n')
    write('faces', 'faceList', '%d\n(\n' % len(faces) + ''.join('2(%d %d)\n' % e for e in faces) + ')\n')
    write('owner', 'labelList', '%d\n(\n' % len(own) + ''.join('%d\n' % x for x in own) + ')\n', note)
    write('neighbour', 'labelList', '%d\n(\n' % len(nei) + ''.join('%d\n' % x for x in nei) + ')\n', note)
    write('boundary', 'polyBoundaryMesh', '2\n(\n lower { type wall; inGroups 1(wall); nFaces %d; startFace %d; }\n'
          ' rest { type patch; nFaces %d; startFace %d; }\n)\n'
          % (len(bnd['lower']), starts['lower'], len(bnd['rest']), starts['rest']))
small = surf(3, 3, S + '/small.obj', False)
big = surf(5, 30, S + '/big.obj', True)
poly2d(*small, S + '/small2D')
poly2d(*big, S + '/big2D')
EOF
    e2dict() {  # name model patchType nLayers ratio coeffs
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object extrude2DMeshDict; }\nextrudeModel %s;\npatchInfo {}\npatchType %s;\nnLayers %s;\nexpansionRatio %s;\n%s\n' \
            "$2" "$3" "$4" "$5" "$6" >"$S/$1.dict"
    }
    e2dict lin2 linearDirection empty 2 1.0 'linearDirectionCoeffs { direction (0 0 1); thickness 0.1; }'
    e2dict lin4 linearDirection empty 4 0.8 'linearDirectionCoeffs { direction (0.1 0.2 2); thickness 0.1; }'
    e2dict wedge wedge wedge 1 1 'sectorCoeffs { point (0 -1 0); axis (1 0 0); angle 10; }'
    e2dict sector3 sector patch 3 1.3 'sectorCoeffs { axisPt (0.5 -2 0.1); axis (1 0.05 0); angle 25.5; }'
    e2dict sector1 sector symmetryPlane 1 1 'sectorCoeffs { point (0 -0.5 0); axis (1 0 0); angle 30; }'
    e2dict onAxis wedge wedge 1 1 'sectorCoeffs { point (0 1 0); axis (1 0 0); angle 5; }'
    e2dict normal linearNormal empty 1 1 'linearNormalCoeffs { thickness 0.1; }'
    e2dict controlVela linearDirection empty 2 1.0 'linearDirectionCoeffs { direction (0 0 1); thickness 0.1000001; }'
    e2d_ok=0
    e2d() {  # expect(pass|refuse|control) name input(small.obj|big.obj|small2D|big2D) dict binary(0|1) args...
        local expect=$1 n=$2 in=$3 dict=$4 bin=$5 rc=0
        shift 5
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/base" "$S/of_$n"
        case $in in
            *.obj) cp "$S/$in" "$S/of_$n/MeshedSurface.obj" ;;
            *) mkdir -p "$S/of_$n/constant" && cp -r "$S/$in" "$S/of_$n/constant/polyMesh" ;;
        esac
        cp "$S/$dict.dict" "$S/of_$n/system/extrude2DMeshDict"
        [ "$bin" = 1 ] && sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/of_$n/system/controlDict"
        cp -r "$S/of_$n" "$S/vela_$n"
        [ "$expect" = control ] && cp "$S/controlVela.dict" "$S/vela_$n/system/extrude2DMeshDict"
        (cd "$S/vela_$n" && "$BUILD/vela" extrude2DMesh "$@" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   extrude2DMesh_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL extrude2DMesh_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && extrude2DMesh "$@" >../of_$n.log 2>&1) || { echo "FAIL extrude2DMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL extrude2DMesh_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log" | sed "s|$S/of_$n|CASE|") \
            <(sed "s|$S/vela_$n|CASE|" "$S/vela_$n.log") >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   extrude2DMesh_$n (must-fail control failed as it should)"
            else echo "FAIL extrude2DMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then e2d_ok=$((e2d_ok + 1))
        else echo "$res" | head -5; echo "FAIL extrude2DMesh_$n differs"; fail=1; fi
    }
    e2d pass surface small.obj lin2 0 MeshedSurface
    e2d pass surfaceOverwrite small.obj lin2 0 MeshedSurface -overwrite
    e2d pass surfaceHole big.obj lin4 0 MeshedSurface
    e2d pass surfaceSector big.obj sector1 1 MeshedSurface
    e2d pass wedge small2D wedge 0 polyMesh2D
    e2d pass wedgeOverwrite small2D wedge 0 polyMesh2D -overwrite
    e2d pass wedgeHole big2D wedge 0 polyMesh2D
    e2d pass sector big2D sector3 1 polyMesh2D
    e2d pass linear big2D lin4 0 polyMesh2D
    echo "ok   extrude2DMesh: $e2d_ok extrusions identical"
    e2d refuse onAxis small2D onAxis 0 polyMesh2D
    e2d refuse linearNormal small.obj normal 0 MeshedSurface
    e2d control control small.obj lin2 0 MeshedSurface
    rm -rf "${S:?}"
fi

if selected foamyQuadMesh; then
    S=$WORK/fqm-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Vela's own 2-D conformal Voronoi mesher. OpenFOAM's foamyQuadMesh
    # output depends on CGAL's internal order and random seeding (and the
    # Debian package does not ship it), so the tutorials are judged by
    # OpenFOAM's checkMesh after the tutorial's own steps (Vela's
    # surfaceFeatureExtract and extrude2DMesh), by their patches, and by a
    # second run giving identical files.
    fqm_check() {  # dir extrude-source -> prints a summary, status 0 when the mesh passes
        local d=$1 src=$2
        # square's wedge axis lies on its y=0 boundary (zero-length edges that
        # OpenFOAM collapses and vela extrude2DMesh refuses): check it planar.
        if grep -q '^extrudeModel *wedge;' "$d/system/extrude2DMeshDict"; then
            sed -i 's/^extrudeModel *wedge;/extrudeModel linearDirection;\nnLayers 1;\nexpansionRatio 1;\nlinearDirectionCoeffs { direction (0 0 1); thickness 0.1; }/; s/^patchType *wedge;/patchType empty;/' \
                "$d/system/extrude2DMeshDict"
        fi
        (cd "$d" && "$BUILD/vela" extrude2DMesh -overwrite "$src" >log.extrude2DMesh 2>&1) || return 1
        (cd "$d" && checkMesh -allGeometry -allTopology -constant -noZero >log.checkMesh 2>&1) || return 1
        grep -q '^Mesh OK' "$d/log.checkMesh" || return 1
        echo "$(grep -m1 'cells:' "$d/log.checkMesh" | awk '{print $2}') cells, non-orthogonality max" \
            "$(grep -m1 'non-orthogonality Max' "$d/log.checkMesh" | awk '{print $4}'), skewness max" \
            "$(grep -m1 'Max skewness' "$d/log.checkMesh" | awk '{print $4}')"
    }
    fqm() {  # name extrude-source endTime("" keeps the tutorial's) expected-patches...
        local n=$1 src=$2 endT=$3 rc=0 sum
        shift 3
        cp -r "$TUT/mesh/foamyQuadMesh/$n" "$S/$n"
        [ -n "$endT" ] && sed -i "s/^endTime .*/endTime $endT;/" "$S/$n/system/controlDict"
        (cd "$S/$n" && "$BUILD/vela" surfaceFeatureExtract >log.surfaceFeatureExtract 2>&1) ||
            { echo "FAIL foamyQuadMesh_$n: surfaceFeatureExtract failed"; fail=1; return; }
        cp -r "$S/$n" "$S/${n}_again"
        (cd "$S/$n" && "$BUILD/vela" foamyQuadMesh -overwrite >log.foamyQuadMesh 2>&1) || rc=$?
        if [ $rc != 0 ]; then echo "FAIL foamyQuadMesh_$n: vela failed:"; tail -3 "$S/$n/log.foamyQuadMesh"; fail=1; return; fi
        (cd "$S/${n}_again" && "$BUILD/vela" foamyQuadMesh -overwrite >log.foamyQuadMesh 2>&1)
        if ! diff -r "$S/$n/constant/polyMesh" "$S/${n}_again/constant/polyMesh" >/dev/null ||
            ! diff <(tail -n +2 "$S/$n/MeshedSurface.obj") <(tail -n +2 "$S/${n}_again/MeshedSurface.obj") >/dev/null; then
            echo "FAIL foamyQuadMesh_$n: a second run differs"; fail=1; return
        fi
        local patches
        patches=$(sed -n '/^(/,/^)/p' "$S/$n/constant/polyMesh/boundary" | awk 'NF == 1 && $1 ~ /^[A-Za-z]/ {print $1}' | xargs)
        if [ "$patches" != "$*" ]; then echo "FAIL foamyQuadMesh_$n: patches '$patches', expected '$*'"; fail=1; return; fi
        if ! sum=$(fqm_check "$S/$n" "$src"); then
            echo "FAIL foamyQuadMesh_$n: checkMesh fails:"; grep -E '\*\*\*|Failed' "$S/$n/log.checkMesh" | head -5; fail=1; return
        fi
        echo "ok   foamyQuadMesh_$n ($sum)"
    }
    fqm square polyMesh2D "" cube_inlet cube_cube.tri
    fqm jaggedBoundary MeshedSurface "" jaggedBoundary
    fqm OpenCFD polyMesh2D 0.3 letters bottom top inlet outlet
    # Refused: extrusion inside the mesher.
    cp -r "$TUT/mesh/foamyQuadMesh/square" "$S/extrudeOn"
    sed -i 's/^\( *extrude \+\)off;/\1on;/' "$S/extrudeOn/system/foamyQuadMeshDict"
    rc=0
    (cd "$S/extrudeOn" && "$BUILD/vela" foamyQuadMesh -overwrite >log.foamyQuadMesh 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "ok   foamyQuadMesh_extrudeOn (refused: $(tail -1 "$S/extrudeOn/log.foamyQuadMesh"))"
    else echo "FAIL foamyQuadMesh_extrudeOn: expected a refusal, got exit $rc"; fail=1; fi
    # Must-fail control: the square mesh with one point moved across its
    # cell fails the check.
    rm -rf "${S:?}/control" && mkdir -p "$S/control/constant"
    cp -r "$S/square_again/system" "$S/control/"
    cp -r "$S/square_again/constant/polyMesh" "$S/control/constant/"
    python3 - "$S/control/constant/polyMesh/points" <<'PYEOF'
import sys, re
p = sys.argv[1]
t = open(p).read()
i = t.index('(', t.index('}') + 1)
m = re.compile(r'\(([^()]*)\)').search(t, i + 1)
x, y, z = m.group(1).split()
t = t[:m.start()] + '(%s %s %s)' % (float(x) + 0.3, float(y) + 0.3, z) + t[m.end():]
open(p, 'w').write(t)
PYEOF
    if fqm_check "$S/control" polyMesh2D >/dev/null; then echo "FAIL foamyQuadMesh_control: must-fail control passed"; fail=1
    else echo "ok   foamyQuadMesh_control (must-fail control failed as it should)"; fi
    rm -rf "${S:?}"
fi

if selected foamyHexMesh; then
    S=$WORK/fhm-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Vela's own 3-D conformal Voronoi mesher. OpenFOAM's foamyHexMesh
    # depends on CGAL's internal order and random seeding (and the Debian
    # package does not ship it), so the tutorials are judged by OpenFOAM's
    # checkMesh (OpenFOAM's own meshes of these tutorials fail it before
    # collapseEdges), by their patches and enclosed volume, and by a second
    # run giving identical files.
    fhm_check() {  # dir time -> prints a summary, status 0 when the mesh passes
        (cd "$1" && checkMesh -allGeometry -allTopology -time "$2" >log.checkMesh 2>&1) || return 1
        grep -q '^Mesh OK' "$1/log.checkMesh" || return 1
        echo "$(grep -m1 'cells:' "$1/log.checkMesh" | awk '{print $2}') cells, volume" \
            "$(grep -m1 'Total volume' "$1/log.checkMesh" | sed 's/.*Total volume = \([^ ]*\)\..*/\1/'), non-orthogonality max" \
            "$(grep -m1 'non-orthogonality Max' "$1/log.checkMesh" | awk '{print $4}'), skewness max" \
            "$(grep -m1 'Max skewness' "$1/log.checkMesh" | awk '{print $4}')"
    }
    fhm() {  # name volume(expected, 1%) expected-patches...
        local n=$1 v=$2 rc=0 sum
        shift 2
        (cd "$S/$n" && "$BUILD/vela" foamyHexMesh >log.foamyHexMesh 2>&1) || rc=$?
        if [ $rc != 0 ]; then echo "FAIL foamyHexMesh_$n: vela failed:"; tail -3 "$S/$n/log.foamyHexMesh"; fail=1; return; fi
        local t patches
        t=$(sed -n 's/^endTime *\([^;]*\);.*/\1/p' "$S/$n/system/controlDict")
        patches=$(sed -n '/^(/,/^)/p' "$S/$n/$t/polyMesh/boundary" | awk 'NF == 1 && $1 ~ /^[A-Za-z]/ {print $1}' | xargs)
        if [ "$patches" != "$*" ]; then echo "FAIL foamyHexMesh_$n: patches '$patches', expected '$*'"; fail=1; return; fi
        if ! sum=$(fhm_check "$S/$n" "$t"); then
            echo "FAIL foamyHexMesh_$n: checkMesh fails:"; grep -E '\*\*\*|Failed' "$S/$n/log.checkMesh" | head -5; fail=1; return
        fi
        local got
        got=$(grep -m1 'Total volume' "$S/$n/log.checkMesh" | sed 's/.*Total volume = \([^ ]*\)\..*/\1/')
        if ! awk -v a="$got" -v b="$v" 'BEGIN { exit !(a > 0.99 * b && a < 1.01 * b) }'; then
            echo "FAIL foamyHexMesh_$n: volume $got, expected $v"; fail=1; return
        fi
        echo "ok   foamyHexMesh_$n ($sum)"
    }
    FT=$TUT/mesh/foamyHexMesh
    cp -r "$FT/blob" "$S/blob"
    cp "$TUT/resources/geometry/blob.stl.gz" "$S/blob/constant/triSurface/"
    cp -r "$FT/flange" "$S/flange"
    cp "$TUT/resources/geometry/flange.stl.gz" "$S/flange/constant/triSurface/"
    sed -i 's/^\( *maxSmoothingIterations \+\)[0-9]*;/\130;/' "$S/flange/system/foamyHexMeshDict"
    cp -r "$FT/simpleShapes" "$S/simpleShapes"
    chmod -R u+w "$S"
    (
        cd "$S/simpleShapes" &&
            surfaceOrient constant/triSurface/cone.stl -inside '(0 -0.5 0)' constant/triSurface/cone_orient.stl &&
            surfaceOrient constant/triSurface/sphere.stl -inside '(0 -0.5 0)' constant/triSurface/sphere_orient.stl &&
            surfaceBooleanFeatures intersection cone_orient.stl sphere_orient.stl
    ) >"$S/simpleShapes.prep.log" 2>&1 || { echo "FAIL foamyHexMesh_simpleShapes: OpenFOAM surface preparation failed"; fail=1; }
    cp -r "$S/blob" "$S/blob_again"
    cp -r "$S/blob" "$S/objOutput"
    fhm blob 3.817 blob
    (cd "$S/blob_again" && "$BUILD/vela" foamyHexMesh >log.foamyHexMesh 2>&1)
    # (checkMesh adds sets to the first run's polyMesh: compare the mesh files.)
    if ! (for f in points faces owner neighbour boundary; do cmp -s "$S/blob/80/polyMesh/$f" "$S/blob_again/80/polyMesh/$f" || exit 1; done); then
        echo "FAIL foamyHexMesh_blob: a second run differs"; fail=1
    else echo "ok   foamyHexMesh_blob_again (identical)"; fi
    fhm flange 1.5625e-05 wall plate rings outlet
    fhm simpleShapes 7.2327 sphere cone domain
    # Zone surface (meshableSide both, faceZone + cellZone inside): the
    # porous block of straightDuctImplicit. Its cellZone must hold the
    # block's volume (0.1 x 0.05 x 0.05 inside the duct) and its faceZone
    # the two cross-sections of the duct (2 x 0.05 x 0.05).
    cp -r "$TUT/incompressible/porousSimpleFoam/straightDuctImplicit" "$S/sdi"
    chmod -R u+w "$S/sdi"
    cp -r "$S/sdi" "$S/sdiBaffle"
    (cd "$S/sdi" && surfaceFeatureExtract >log.surfaceFeatureExtract 2>&1) ||
        { echo "FAIL foamyHexMesh_sdi: surfaceFeatureExtract failed"; fail=1; }
    fhm sdi 8.75e-4 walls porosityWall front inlet outlet back
    if [ -f "$S/sdi/log.checkMesh" ]; then
        zv=$(awk '/Checking basic cellZone addressing/ {z = 1} z && $1 == "porosity" {print $4; exit}' "$S/sdi/log.checkMesh")
        za=$(python3 - "$S/sdi/100/polyMesh" <<'PYEOF'
import re, sys
d = sys.argv[1]
def body(f):
    t = open(f).read()
    return t[t.index('}', t.index('FoamFile')) + 1:]
def items(f, pat):
    t = body(f)
    m = re.search(r'(\d+)\s*\(', t)
    return re.findall(pat, t[m.end():])[:int(m.group(1))]
pts = [tuple(map(float, x.split())) for x in items(d + '/points', r'\(([^()]*)\)')]
faces = [list(map(int, x.split())) for x in items(d + '/faces', r'\d+\(([^()]*)\)')]
z = re.search(r'faceLabels\s+List<label>\s*\d+\s*\(([^)]*)\)', body(d + '/faceZones')).group(1)
area = 0.0
for f in map(int, z.split()):
    p = [pts[i] for i in faces[f]]
    c = [sum(q[k] for q in p) / len(p) for k in range(3)]
    s = [0.0, 0.0, 0.0]
    for i in range(len(p)):
        a = [p[i][k] - c[k] for k in range(3)]
        b = [p[(i + 1) % len(p)][k] - c[k] for k in range(3)]
        s = [s[0] + a[1] * b[2] - a[2] * b[1], s[1] + a[2] * b[0] - a[0] * b[2], s[2] + a[0] * b[1] - a[1] * b[0]]
    area += 0.5 * sum(x * x for x in s) ** 0.5
print(area)
PYEOF
        )
        if awk -v v="$zv" -v a="$za" 'BEGIN { exit !(v > 0.99 * 2.5e-4 && v < 1.01 * 2.5e-4 && a > 0.99 * 5e-3 && a < 1.01 * 5e-3) }'; then
            echo "ok   foamyHexMesh_sdi_zones (cellZone volume $zv, faceZone area $za)"
        else
            echo "FAIL foamyHexMesh_sdi_zones: cellZone volume '$zv' (2.5e-4), faceZone area '$za' (5e-3)"; fail=1
        fi
    fi
    # Refused: a meshableSide both surface without a faceZone (a baffle).
    sed -i '/^ *faceZone \+porosity;/d; /^ *cellZone/d; /cellZoneInside/d' "$S/sdiBaffle/system/meshDict.conformationSurfaces"
    rc=0
    (cd "$S/sdiBaffle" && "$BUILD/vela" foamyHexMesh >log.foamyHexMesh 2>&1) || rc=$?
    if [ $rc = 2 ] && grep -q 'without a faceZone' "$S/sdiBaffle/log.foamyHexMesh"; then
        echo "ok   foamyHexMesh_baffleRefused"
    else echo "FAIL foamyHexMesh_baffleRefused: expected a refusal, got exit $rc"; fail=1; fi
    # Refused: OBJ debug output.
    sed -i 's/^\( *objOutput \+\)[a-z]*;/\1yes;/' "$S/objOutput/system/foamyHexMeshDict"
    rc=0
    (cd "$S/objOutput" && "$BUILD/vela" foamyHexMesh >log.foamyHexMesh 2>&1) || rc=$?
    if [ $rc = 2 ]; then echo "ok   foamyHexMesh_objOutput (refused: $(tail -1 "$S/objOutput/log.foamyHexMesh"))"
    else echo "FAIL foamyHexMesh_objOutput: expected a refusal, got exit $rc"; fail=1; fi
    # Must-fail control: the blob mesh with one point moved across its cell.
    rm -rf "${S:?}/control" && cp -r "$S/blob_again" "$S/control"
    python3 - "$S/control/80/polyMesh/points" <<'PYEOF'
import sys, re
p = sys.argv[1]
t = open(p).read()
i = t.index('(', t.index('}') + 1)
m = re.compile(r'\(([^()]*)\)').search(t, i + 1)
x, y, z = m.group(1).split()
t = t[:m.start()] + '(%s %s %s)' % (float(x) + 0.3, float(y) + 0.3, float(z) + 0.3) + t[m.end():]
open(p, 'w').write(t)
PYEOF
    if fhm_check "$S/control" 80 >/dev/null; then echo "FAIL foamyHexMesh_control: must-fail control passed"; fail=1
    else echo "ok   foamyHexMesh_control (must-fail control failed as it should)"; fi
    rm -rf "${S:?}"
fi

if selected particleTracks; then
    S=$WORK/ptr-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # The hopper tutorial without collisions (walls rebound the parcels),
    # 3300 parcels, written every 0.01 s to 0.05 s; and a variant where the
    # side walls are a plain patch and the carrier moves (parcels escape).
    cp -r "$TUT/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState" "$S/hopper"
    chmod -R u+w "$S/hopper"
    python3 - "$S/hopper" <<'EOF'
import re, sys
d = sys.argv[1]
def sub(f, a, b):
    s = open(d + '/' + f).read()
    open(d + '/' + f, 'w').write(re.sub(a, b, s))
sub('constant/kinematicCloudProperties', r'collisionModel\s+\w+;', 'collisionModel none;')
sub('constant/kinematicCloudProperties', r'patchInteractionModel\s+none;',
    'patchInteractionModel standardWallInteraction;\n    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }')
sub('system/controlDict', r'\nendTime\s+[^;]*;', '\nendTime 0.05;')
sub('system/controlDict', r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.01;')
EOF
    (cd "$S/hopper" && blockMesh >/dev/null 2>&1)
    cp -r "$S/hopper" "$S/escape"
    python3 - "$S/escape" <<'EOF'
import re, sys
d = sys.argv[1]
def sub(f, a, b):
    s = open(d + '/' + f).read()
    open(d + '/' + f, 'w').write(re.sub(a, b, s))
sub('0/U', r'internalField\s+uniform\s*\([^)]*\);', 'internalField uniform (0.3 -0.5 0);')
sub('constant/polyMesh/boundary', r'(walls\s*\{\s*type\s+)wall;\s*inGroups\s+(1|List<word> 1)\s*\(wall\);', r'\1patch;')
sub('system/controlDict', r'\nendTime\s+[^;]*;', '\nendTime 0.12;')
sub('system/controlDict', r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.03;')
EOF
    (cd "$S/hopper" && icoUncoupledKinematicParcelFoam >/dev/null 2>&1)
    (cd "$S/escape" && icoUncoupledKinematicParcelFoam >/dev/null 2>&1)
    ptprops() {  # case sampleFrequency maxPositions [setFormat]
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object particleTrackProperties; }\ncloud kinematicCloud;\nsampleFrequency %s;\nmaxPositions %s;\nsetFormat %s;\n' \
            "$2" "$3" "${4:-vtk}" >"$1/constant/particleTrackProperties"
    }
    ptprops "$S/hopper" 100 1000000
    ptprops "$S/escape" 10 1000000
    # Fine tracks at 15 digits, capped at 4 positions.
    cp -r "$S/hopper" "$S/fine"
    ptprops "$S/fine" 1 4
    sed -i 's/^writePrecision .*/writePrecision 15;/' "$S/fine/system/controlDict"
    # Parcels from three processors (origId split over origProcId), and the
    # same with ids OpenFOAM indexes past its track list with (it crashes).
    cp -r "$S/hopper" "$S/procs"
    ptprops "$S/procs" 3 1000000
    python3 - "$S/procs" <<'EOF'
import glob, re, sys
for t in glob.glob(sys.argv[1] + '/0.0*/lagrangian/kinematicCloud'):
    ids = open(t + '/origId').read()
    po = open(t + '/origProcId').read()
    vals = [int(v) for v in re.search(r'\n(\d+)\n\(\n(.*?)\n\)', ids, re.S).group(2).split('\n')]
    head = lambda s: s[:s.index('// * *')]
    open(t + '/origProcId', 'w').write(head(po) + '\n%d\n(\n%s\n)\n' % (len(vals), '\n'.join(str(v % 3) for v in vals)))
    open(t + '/origId', 'w').write(head(ids) + '\n%d\n(\n%s\n)\n' % (len(vals), '\n'.join(str(v // 3) for v in vals)))
EOF
    cp -r "$S/procs" "$S/pastEnd"
    ptprops "$S/pastEnd" 7 1000000
    cp -r "$S/hopper" "$S/raw"
    ptprops "$S/raw" 100 1000000 raw
    cp -r "$S/hopper" "$S/controlCase"
    ptprops "$S/controlCase" 110 1000000
    ptr_ok=0
    ptr() {  # expect(pass|refuse|control) name case args...
        local expect=$1 n=$2 c=$3 rc=0
        shift 3
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/$c" "$S/of_$n" && cp -r "$S/$c" "$S/vela_$n"
        [ "$expect" = control ] && cp "$S/controlCase/constant/particleTrackProperties" "$S/vela_$n/constant/"
        (cd "$S/vela_$n" && "$BUILD/vela" particleTracks "$@" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   particleTracks_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL particleTracks_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && particleTracks "$@" >../of_$n.log 2>&1) || { echo "FAIL particleTracks_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL particleTracks_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log" | sed "s|$S/of_$n|CASE|") \
            <(sed "s|$S/vela_$n|CASE|" "$S/vela_$n.log") >/dev/null || ok=0
        cmp -s "$S/of_$n/VTK/particleTracks.vtk" "$S/vela_$n/VTK/particleTracks.vtk" || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   particleTracks_$n (must-fail control failed as it should)"
            else echo "FAIL particleTracks_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then ptr_ok=$((ptr_ok + 1))
        else echo "FAIL particleTracks_$n ($c $*) differs"; fail=1; fi
    }
    ptr pass hopper hopper
    ptr pass fine fine
    ptr pass range fine -time 0.01:0.03
    ptr pass latest hopper -latestTime
    ptr pass noZero fine -noZero
    ptr pass procs procs
    ptr pass escape escape
    echo "ok   particleTracks: $ptr_ok track sets identical"
    ptr refuse pastEnd pastEnd
    ptr refuse raw raw
    ptr control control hopper
    rm -rf "${S:?}"
fi

if selected steadyParticleTracks; then
    S=$WORK/sptr-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # The hopper tutorial without collisions and with the particleTracks
    # cloud function (a sample at every face crossing) to 0.02 s.
    cp -r "$TUT/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState" "$S/tracks"
    chmod -R u+w "$S/tracks"
    python3 - "$S/tracks" <<'EOF'
import re, sys
d = sys.argv[1]
def sub(f, a, b):
    s = open(d + '/' + f).read()
    open(d + '/' + f, 'w').write(re.sub(a, b, s))
sub('constant/kinematicCloudProperties', r'collisionModel\s+\w+;', 'collisionModel none;')
sub('constant/kinematicCloudProperties', r'patchInteractionModel\s+none;',
    'patchInteractionModel standardWallInteraction;\n    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }')
sub('constant/kinematicCloudProperties', r'cloudFunctions\s*\{\s*\}',
    'cloudFunctions { particleTracks1 { type particleTracks; trackInterval 1; maxSamples 1000000; resetOnWrite yes; } }')
sub('system/controlDict', r'\nendTime\s+[^;]*;', '\nendTime 0.02;')
sub('system/controlDict', r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.01;')
EOF
    (cd "$S/tracks" && blockMesh >/dev/null 2>&1 && icoUncoupledKinematicParcelFoam >/dev/null 2>&1)
    sptdict() {  # file cloud fields
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object particleTrackDict; }\ncloud %s;\nfields %s;\n' \
            "$2" "$3" >"$1"
    }
    # Label, scalar and vector fields, a missing and a list-of-lists field.
    sptdict "$S/tracks/constant/particleTrackDict" kinematicCloudTracks '(d U origId age nope collisionRecordsWallData typeId)'
    cp -r "$S/tracks" "$S/fine"
    sed -i 's/^writePrecision .*/writePrecision 15;/' "$S/fine/system/controlDict"
    sptdict "$S/fine/system/tracksDict" kinematicCloudTracks '(U f)'
    # The plain cloud (one sample per parcel) and a cloud with no age field.
    cp -r "$S/tracks" "$S/plain"
    sptdict "$S/plain/constant/particleTrackDict" kinematicCloud '(rho d)'
    cp -r "$S/tracks" "$S/noAge"
    rm -f "$S/noAge"/0.0*/lagrangian/kinematicCloudTracks/age
    cp "$S/tracks/constant/particleTrackDict" "$S/controlDict"
    sed -i 's/fields .*/fields (d U age typeId);/' "$S/controlDict"
    spt_ok=0
    spt() {  # expect(pass|refuse|control) name case args...
        local expect=$1 n=$2 c=$3 rc=0
        shift 3
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/$c" "$S/of_$n" && cp -r "$S/$c" "$S/vela_$n"
        [ "$expect" = control ] && cp "$S/controlDict" "$S/vela_$n/constant/particleTrackDict"
        (cd "$S/vela_$n" && "$BUILD/vela" steadyParticleTracks "$@" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   steadyParticleTracks_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL steadyParticleTracks_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && steadyParticleTracks "$@" >../of_$n.log 2>&1) || { echo "FAIL steadyParticleTracks_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL steadyParticleTracks_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log" | sed "s|$S/of_$n|CASE|") \
            <(sed "s|$S/vela_$n|CASE|" "$S/vela_$n.log") >/dev/null || ok=0
        diff -r "$S/of_$n/VTK" "$S/vela_$n/VTK" >/dev/null || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   steadyParticleTracks_$n (must-fail control failed as it should)"
            else echo "FAIL steadyParticleTracks_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then spt_ok=$((spt_ok + 1))
        else echo "FAIL steadyParticleTracks_$n ($c $*) differs"; fail=1; fi
    }
    spt pass tracks tracks
    spt pass fine fine -dict system/tracksDict
    spt pass latest tracks -latestTime
    spt pass noZero fine -noZero -dict system/tracksDict
    spt pass plain plain -time 0.01
    echo "ok   steadyParticleTracks: $spt_ok track sets identical"
    spt refuse noAge noAge
    spt control control tracks
    rm -rf "${S:?}"
fi

if selected redistributePar; then
    S=$WORK/redistribute-par-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # dpdict <dir> <n> <method> <coeffs>: a decomposeParDict.
    dpdict() {
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod %s;\ncoeffs { n (%s); }\n' \
            "$2" "$3" "$4" >"$1/system/decomposeParDict"
    }
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    prepare "$S/cavity" && dpdict "$S/cavity" 2 simple "2 1 1"
    cp -r "$S/cavity" "$S/cavityBinary"
    (cd "$S/cavityBinary" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null)
    cp -r "$S/cavity" "$S/cavityOther" && dpdict "$S/cavityOther" 2 simple "1 2 1"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    prepare "$S/pitzDaily" && dpdict "$S/pitzDaily" 4 hierarchical "2 2 1"
    # Split across the cyclic: processorCyclic patches with their tags.
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$S/channel395"
    prepare "$S/channel395" && dpdict "$S/channel395" 2 simple "2 1 1"
    # MarshakRadiation (master keeps the undecomposed refValue), kqR walls.
    cp -r "$TUT/combustion/reactingFoam/RAS/SandiaD_LTS" "$S/SandiaD"
    prepare "$S/SandiaD" && dpdict "$S/SandiaD" 2 simple "2 1 1"
    # overset and cellMotion fields, binary.
    cp -r "$TUT/basic/overLaplacianDyMFoam/heatTransfer" "$S/overset"
    prepare "$S/overset" && dpdict "$S/overset" 2 simple "2 1 1"
    # Function1 entries: uniformTotalPressure p0 table, uniformFixedValue sine.
    cp -r "$TUT/compressible/rhoPimpleFoam/RAS/TJunction" "$S/TJunction"
    prepare "$S/TJunction" && dpdict "$S/TJunction" 2 simple "2 1 1"
    cp -r "$TUT/compressible/rhoPimpleFoam/laminar/sineWaveDamping" "$S/sineWave"
    prepare "$S/sineWave" && dpdict "$S/sineWave" 2 simple "2 1 1"

    # rd_pair <name> <case> <np> <expect> <args...>: OpenFOAM's
    # redistributePar under mpirun and Vela on copies; expect pass (every
    # processor directory, or with -reconstruct every time directory,
    # identical), refuse (Vela exits 2) or fail (must-fail control: Vela runs
    # on <case>Other).
    rd_pair() {
        local n=$1 dir=$2 np=$3 expect=$4
        shift 4
        local A=$S/$n.of B=$S/$n.vela rc=0 orc=0
        rm -rf "${A:?}" "${B:?}" && cp -r "$dir" "$A" && cp -r "$dir" "$B"
        [ "$expect" = fail ] && { rm -rf "${B:?}" && cp -r "${dir}Other" "$B"; }
        (cd "$B" && "$BUILD/vela" redistributePar "$@" -parallel >log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   redistributePar_$n (refused: $(tail -1 "$B/log"))"
            else echo "FAIL redistributePar_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$A" && mpirun --allow-run-as-root --oversubscribe -np "$np" redistributePar "$@" -parallel \
            >log 2>&1 </dev/null) || orc=$?
        [ $orc = 0 ] || { echo "FAIL redistributePar_$n: OpenFOAM failed"; tail -3 "$A/log"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL redistributePar_$n: vela failed:"; tail -3 "$B/log"; fail=1; return; fi
        local r=0
        python3 "$HERE/compare_trees.py" "$A" "$B" log >"$S/$n.diff" 2>&1 || r=$?
        if [ "$expect" = fail ]; then
            if [ $r != 0 ]; then echo "ok   redistributePar_$n (must-fail control failed as it should)"
            else echo "FAIL redistributePar_$n: must-fail control passed"; fail=1; fi
        elif [ $r = 0 ]; then
            echo "ok   redistributePar_$n ($(ls -d "$A"/processor* | wc -l) processors)"
        else
            echo "FAIL redistributePar_$n:"; head -5 "$S/$n.diff"; fail=1
        fi
    }
    rd_pair cavity "$S/cavity" 2 pass -decompose
    rd_pair cavityBinary "$S/cavityBinary" 2 pass -decompose
    rd_pair pitzDaily "$S/pitzDaily" 4 pass -decompose
    rd_pair channel395 "$S/channel395" 2 pass -decompose
    rd_pair SandiaD "$S/SandiaD" 2 pass -decompose
    rd_pair overset "$S/overset" 2 pass -decompose
    rd_pair TJunction "$S/TJunction" 2 pass -decompose
    rd_pair sineWave "$S/sineWave" 2 pass -decompose
    tablefile_case "$S/pitzDaily" "$S/tableFile" && dpdict "$S/tableFile" 2 simple "2 1 1"
    rd_pair tableFile "$S/tableFile" 2 pass -decompose
    # Library wall-function and thermal forms (nut*WallFunction, alphat
    # Jayatilleke, outletMachNumberPressure, ...; non-default entries, n
    # after the value, processors without faces): inlet and outlet as walls.
    rm -rf "$S/wallForms" && cp -r "$S/pitzDaily" "$S/wallForms" && rm -rf "$S/wallForms"/processor*
    cp "$TUT/incompressible/simpleFoam/pitzDaily/0/U" "$TUT/incompressible/simpleFoam/pitzDaily/0/k" "$S/wallForms/0/"
    python3 - "$S/wallForms" <<'WFEOF'
import re, sys
d = sys.argv[1]
def patch(f, name, body):
    s = open(f).read()
    s = re.sub(name + r'\s*\{[^}]*\}', name + ' { ' + body + ' }', s, count=1)
    open(f, 'w').write(s)
patch(d + '/0/nut', 'upperWall', 'type nutUSpaldingWallFunction; U U; tolerance 0.001; maxIter 20; value uniform 0;')
patch(d + '/0/nut', 'lowerWall', 'type nutUBlendedWallFunction; n 3; kappa 0.4; value uniform 0;')
patch(d + '/0/nut', 'inlet', 'type nutkRoughWallFunction; Ks uniform 1e-3; Cs uniform 0.5; value uniform 0;')
patch(d + '/0/nut', 'outlet', 'type nutLowReWallFunction; Cmu 0.0900; value uniform 0;')
patch(d + '/0/p', 'outlet', 'type outletMachNumberPressure; pBack 1e5; choked yes; c1 0.5; relax 0.1; M 0.3; U U; value uniform 0;')
patch(d + '/0/omega', 'inlet', 'type turbulentMixingLengthFrequencyInlet; mixingLength 0.01; k k; value uniform 1;')
s = open(d + '/0/nut').read()
s = s.replace('object      nut;', 'object      alphat;')
for name, body in (('inlet', 'type alphatJayatillekeWallFunction; Prt 0.9; value uniform 0;'),
                   ('outlet', 'type compressible::alphatJayatillekeWallFunction; E 9; value uniform 0;'),
                   ('upperWall', 'type convectiveHeatTransfer; L 0.25; value uniform 0;'),
                   ('lowerWall', 'type nutUWallFunction; value uniform 0;')):
    s = re.sub(name + r'\s*\{[^}]*\}', name + ' { ' + body + ' }', s, count=1)
open(d + '/0/alphat', 'w').write(s)
b = d + '/constant/polyMesh/boundary'
s = open(b).read()
for name in ('inlet', 'outlet'):
    i = s.index(name + '\n')
    j = s.index('}', i)
    s = s[:i] + s[i:j].replace('type            patch;', 'type            wall;') + s[j:]
open(b, 'w').write(s)
WFEOF
    dpdict "$S/wallForms" 2 simple "2 1 1"
    rd_pair wallForms "$S/wallForms" 2 pass -decompose
    # controlDict libs (interfaceTrackingFvMesh): freeSurfacePressure
    # without a value is pa, freeSurfaceVelocity the cells' values.
    cp -r "$TUT/incompressible/pimpleFoam/laminar/contactAngleCavity" "$S/contactAngleCavity"
    prepare "$S/contactAngleCavity" && dpdict "$S/contactAngleCavity" 2 simple "1 2 1"
    rd_pair contactAngleCavity "$S/contactAngleCavity" 2 pass -decompose
    # lumpedMassWallTemperature: mixed entries from the value, then
    # temperatureCoupledBase and Cp/mass after it.
    cp -r "$TUT/heatTransfer/buoyantPimpleFoam/hotRoom" "$S/hotRoom"
    prepare "$S/hotRoom" && dpdict "$S/hotRoom" 2 simple "1 2 1"
    rd_pair hotRoom "$S/hotRoom" 2 pass -decompose
    # writeCompression on with zones (blockMesh mergePatchPairs): every
    # file but boundary gzipped, the zones kept; file names must match too.
    cp -r "$TUT/multiphase/reactingTwoPhaseEulerFoam/RAS/LBend" "$S/LBend"
    prepare "$S/LBend" && dpdict "$S/LBend" 2 simple "2 1 1"
    rd_pair LBendCompressed "$S/LBend" 2 pass -decompose
    if [ -d "$S/LBendCompressed.of/processor0" ]; then
        if diff <(cd "$S/LBendCompressed.of" && find processor* -type f | sort) \
            <(cd "$S/LBendCompressed.vela" && find processor* -type f | sort) >/dev/null; then
            echo "ok   redistributePar_LBendCompressedNames"
        else
            echo "FAIL redistributePar_LBendCompressedNames: file names differ"; fail=1
        fi
    fi
    # uniformFixedValue constant: Zero on every processor but the master
    # (and when reconstructed), a table kept.
    cp -r "$S/cavity" "$S/cavityUfv" && ufv_cavity "$S/cavityUfv" && dpdict "$S/cavityUfv" 3 simple "1 3 1"
    rd_pair uniformValue "$S/cavityUfv" 3 pass -decompose
    rm -rf "$S/ufvDec" && cp -r "$S/uniformValue.of" "$S/ufvDec" && rm -f "$S/ufvDec/log"
    rd_pair uniformValueReconstruct "$S/ufvDec" 3 pass -reconstruct -withZero
    rd_pair cellDist "$S/cavity" 2 pass -decompose -cellDist
    # No processor directories and no mode: v1912 decomposes into the next
    # time with empty meshes elsewhere; refused.
    rd_pair cavityNoMode "$S/cavity" 2 refuse
    # -reconstruct of OpenFOAM's decomposition with two later times.
    rm -rf "$S/cavityDec" && cp -r "$S/cavity.of" "$S/cavityDec" && rm -f "$S/cavityDec/log"
    for p in "$S"/cavityDec/processor*; do
        for t in 0.1 0.2; do cp -r "$p/0" "$p/$t"; done
    done
    rd_pair reconstruct "$S/cavityDec" 2 pass -reconstruct
    rd_pair reconstructLatest "$S/cavityDec" 2 pass -reconstruct -latestTime
    rd_pair reconstructWithZero "$S/cavityDec" 2 pass -reconstruct -withZero
    # Refused: scotch. (Redistributing a decomposed case: gate
    # redistributePar, tests/parallel/redistribute_par_validation.sh.)
    cp -r "$S/cavity" "$S/cavityScotch" && dpdict "$S/cavityScotch" 2 scotch "2 1 1"
    rd_pair scotch "$S/cavityScotch" 2 refuse -decompose
    # Must-fail control: Vela splits in y, OpenFOAM in x.
    rd_pair control "$S/cavity" 2 fail -decompose
    rm -rf "${S:?}"
fi
if selected surfaceRedistributePar; then
    S=$WORK/surface-redistribute-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # cavity in 4 (simple 2 x 2) with a sphere crossing all four; motorBike
    # in 6 (hierarchical) with the motorBike OBJ (many regions).
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    prepare "$S/cavity"
    cat >"$S/cavity/system/decomposeParDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 4;
method simple;
coeffs { n (2 2 1); }
DICT
    mkdir -p "$S/cavity/constant/triSurface"
    python3 - "$S/cavity/constant/triSurface/ball.stl" <<'EOF'
import math, sys
c, r, n, m = (0.05, 0.05, 0.005), 0.03, 8, 16
def p(i, j):
    th, ph = math.pi * i / n, 2 * math.pi * j / m
    return (c[0] + r * math.sin(th) * math.cos(ph), c[1] + r * math.sin(th) * math.sin(ph), c[2] + r * math.cos(th))
with open(sys.argv[1], "w") as f:
    f.write("solid ball\n")
    for i in range(n):
        for j in range(m):
            a, b, cc, d = p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)
            for t in ((a, b, cc), (a, cc, d)):
                f.write(" facet normal 0 0 0\n  outer loop\n" + "".join("   vertex %.9g %.9g %.9g\n" % v for v in t)
                        + "  endloop\n endfacet\n")
    f.write("endsolid ball\n")
EOF
    (cd "$S/cavity" && decomposePar >log.decomposePar 2>&1)
    cp -r "$TUT/incompressible/simpleFoam/motorBike" "$S/motorBike"
    (
        cd "$S/motorBike"
        mkdir -p constant/triSurface
        gunzip -c "$TUT/resources/geometry/motorBike.obj.gz" >constant/triSurface/motorBike.obj
        cp system/decomposeParDict.6 system/decomposeParDict
        blockMesh >log.blockMesh 2>&1 && decomposePar >log.decomposePar 2>&1
    )

    # redistribute_pair <name> <case> <np> <expect> <args...>: OpenFOAM under
    # mpirun and Vela on copies; expect pass (log and every processor's
    # surface and dictionary identical), stop (both fail), refuse (Vela
    # exits 2) or fail (must-fail control: Vela keeps the unmapped
    # triangles).
    redistribute_pair() {
        local n=$1 dir=$2 np=$3 expect=$4
        shift 4
        local A=$S/$n.of B=$S/$n.vela rc=0 orc=0
        rm -rf "${A:?}" "${B:?}" && cp -r "$dir" "$A" && cp -r "$dir" "$B"
        local vargs=("$@")
        [ "$expect" = fail ] && vargs+=(-keepNonMapped)
        (cd "$B" && "$BUILD/vela" surfaceRedistributePar "${vargs[@]}" >log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfaceRedistributePar_$n (refused: $(tail -1 "$B/log"))"
            else echo "FAIL surfaceRedistributePar_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        if [ "$np" = 0 ]; then
            (cd "$A" && surfaceRedistributePar "$@" >log 2>&1) || orc=$?
        else
            (cd "$A" && PWD=$A mpirun --allow-run-as-root --oversubscribe -np "$np" surfaceRedistributePar "$@" \
                >log 2>&1) || orc=$?
        fi
        if [ "$expect" = stop ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   surfaceRedistributePar_$n (both stop)"
            else echo "FAIL surfaceRedistributePar_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL surfaceRedistributePar_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfaceRedistributePar_$n: vela failed:"; tail -3 "$B/log"; fail=1; return; fi
        local bad="" p
        norm() { sed -n '/^Create time/,$p' "$1" | grep -v '^Finalising parallel run' | sed "s|\"$n\.[a-z]*/|\"CASE/|"; }
        diff <(norm "$A/log") <(norm "$B/log") >"$S/$n.logdiff" || bad="log"
        for p in "$A"/processor*; do
            p=${p##*/}
            python3 "$HERE/compare_trees.py" "$A/$p/constant/triSurface" "$B/$p/constant/triSurface" \
                >"$S/$n.$p.diff" 2>&1 || bad="$bad $p"
        done
        if [ "$expect" = fail ]; then
            if [ -n "$bad" ]; then echo "ok   surfaceRedistributePar_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceRedistributePar_$n: must-fail control passed"; fail=1; fi
        elif [ -z "$bad" ]; then
            echo "ok   surfaceRedistributePar_$n ($(grep -c 'Triangles' "$A/log") processor stats)"
        else
            echo "FAIL surfaceRedistributePar_$n: differs in$bad"; head -5 "$S/$n.logdiff"; fail=1
        fi
    }
    redistribute_pair cavityFollow "$S/cavity" 4 pass ball.stl follow -parallel
    redistribute_pair cavityKeep "$S/cavity" 4 pass ball.stl follow -parallel -keepNonMapped
    redistribute_pair cavityFrozen "$S/cavity" 4 pass ball.stl frozen -parallel
    redistribute_pair motorBikeFollow "$S/motorBike" 6 pass motorBike.obj follow -parallel
    redistribute_pair motorBikeKeep "$S/motorBike" 6 pass motorBike.obj follow -parallel -keepNonMapped
    redistribute_pair serial "$S/cavity" 0 stop ball.stl follow
    redistribute_pair badType "$S/cavity" 4 stop ball.stl sideways -parallel
    redistribute_pair independent "$S/cavity" 4 refuse ball.stl independent -parallel
    # A second run would merge the decomposed pieces: refused.
    cp -r "$S/cavityFollow.vela" "$S/decomposed" && rm -f "$S/decomposed/log"
    redistribute_pair decomposed "$S/decomposed" 4 refuse ball.stl follow -parallel
    redistribute_pair control "$S/cavity" 4 fail ball.stl follow -parallel
fi

if selected setSet; then
    S=$WORK/set-set-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    prepare "$S/cavity"
    # Three time directories for the time command, -loop and time selection.
    cp -r "$S/cavity" "$S/cavityTimes"
    cp -r "$S/cavityTimes/0" "$S/cavityTimes/0.5" && cp -r "$S/cavityTimes/0" "$S/cavityTimes/1"
    for tut in lagrangian/reactingParcelFoam/hotBoxes lagrangian/reactingParcelFoam/splashPanel \
        combustion/fireFoam/LES/simplePMMApanel multiphase/interFoam/laminar/damBreakWithObstacle; do
        cp -rL "$TUT/$tut" "$S/${tut##*/}"
        (cd "$S/${tut##*/}" && find . -name '*.gz' -exec gunzip -f {} + && blockMesh >log.blockMesh 2>&1)
    done
    # Every source with its positional arguments, the zone sources, every
    # action, comments, an unknown command and an unknown action.
    cat >"$S/all.setSet" <<'BATCH'
# comment
cellSet c0 new boxToCell (0 0 0) (0.05 0.05 0.01)

cellSet c0 bogus
foo bar
cellSet c1 new sphereToCell (0.05 0.05 0.005) 0.02  # trailing
cellSet c1 add cylinderToCell (0 0 0) (0 0 1) 0.03
cellSet c1 subtract labelToCell (0 1 2 3)
cellSet c2 new cellToCell c1
cellSet c2 subset nbrToCell 3
cellSet c8 new rotatedBoxToCell (0.01 0 0) (0.05 0.03 0) (-0.03 0.05 0) (0 0 0.01)
cellSet c9 new fieldToCell p -1 1
cellSet c9 delete fieldToCell U 0.5 2
faceSet f1 new patchToFace movingWall
faceSet f1 add patchToFace "fixed.*"
faceSet f2 new boxToFace (0 0 0) (0.05 0.05 0.01)
faceSet f2 subtract labelToFace (0 1 2)
faceSet f3 new faceToFace f1
faceSet f4 new cellToFace c1 both
faceSet f6 new normalToFace (0 0 1) 0.01
faceSet f6 subtract normalToFace (0 1 0) 0.2
pointSet p0 new boxToPoint (0 0 0) (0.02 0.02 0.01)
pointSet p1 new faceToPoint f1 all
pointSet p2 new nearestToPoint ((0.01 0.01 0) (0.5 0.5 0.5))
pointSet p3 new labelToPoint (5 6 7)
pointSet p4 new pointToPoint p0
faceSet f5 new pointToFace p0 any
cellSet c3 new pointToCell p0 any
cellSet c4 new faceToCell f1 owner
cellSet c5 new nearestToCell ((0.01 0.01 0.005))
cellZoneSet z1 new setToCellZone c1
cellZoneSet z1 add setToCellZone c0
cellZoneSet z1 subtract setToCellZone c5
pointZoneSet pz new setToPointZone p0
cellSet c7 new zoneToCell z1
pointSet p5 new zoneToPoint pz
cellSet c2 clear
cellSet c1 invert
faceSet f2 invert
pointSet p0 invert
cellSet c4 remove
cellZoneSet z1 remove
cellSet nothere remove
list
BATCH
    # Face zones: orientation from a cell set (both ways), copies, inverts.
    cat >"$S/zones.setSet" <<'BATCH'
cellSet c new boxToCell (0.02 0.02 0) (0.07 0.06 0.01)
faceSet f new cellToFace c all
faceSet f subtract cellToFace c both
faceZoneSet fz new setsToFaceZone f c
faceSet w new patchToFace movingWall
faceZoneSet fz2 new setToFaceZone w
faceZoneSet fz2 add setsToFaceZone f c
faceZoneSet fz3 new faceZoneToFaceZone fz2
faceZoneSet fz3 subtract setToFaceZone w
faceZoneSet fz invert
faceSet f7 new zoneToFace fz3
list
faceZoneSet fz2 remove
list
BATCH
    cat >"$S/times.setSet" <<'BATCH'
cellSet c0 new boxToCell (0 0 0) (0.05 0.05 0.01)
cellSet c0 add labelToCell (399)
time 0.4
faceSet f0 new cellToFace c0 all
list
BATCH
    printf '%s\n' "cellSet c0 new boxToCell (0 0 0) (0.05 0.05 0.01)" quit "cellSet c1 new labelToCell (1)" \
        >"$S/quit.setSet"
    printf '%s\n' "cellSet c0 add boxToCell (0 0 0) (1 1 1)" "cellSet c1 new labelToCell (1)" >"$S/missing.setSet"
    printf '%s\n' "cellSet c0 new fooToCell 1" "cellSet c1 new labelToCell (1)" >"$S/unknown.setSet"
    printf '%s\n' "cellSet c0 new boxToCell (0 0 0)" "cellSet c1 new labelToCell (1)" >"$S/shortArgs.setSet"
    printf '%s\n' "cellSet c0 new labelToCell (1)" "cellSet c0 list" >"$S/listSet.setSet"
    printf '%s\n' "cellSet c0 new labelToCell (1)" "cellSet c1 new regionToCell c0 ((0.001 0.001 0.005)) 0" \
        >"$S/region.setSet"

    # setset_pair <name> <case> <expect> <batch> [options]: both setSets on
    # copies of <case>; expect pass (log, sets, zones and VTK files
    # identical), stop (OpenFOAM stops at the failing command, Vela exits 1),
    # refuse (Vela exits 2) or fail (must-fail control: Vela's batch file
    # has a box changed).
    setset_pair() {
        local n=$1 dir=$2 expect=$3 batch=$4
        shift 4
        local A=$S/$n.of B=$S/$n.vela rc=0 orc=0
        rm -rf "${A:?}" "${B:?}" && cp -r "$dir" "$A" && cp -r "$dir" "$B"
        cp "$batch" "$A/cmds" && cp "$batch" "$B/cmds"
        [ "$expect" = fail ] && sed -i 's/0\.05 0\.05/0.049 0.05/' "$B/cmds"
        (cd "$B" && "$BUILD/vela" setSet -batch cmds "$@" >log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   setSet_$n (refused: $(tail -1 "$B/log"))"
            else echo "FAIL setSet_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$A" && setSet -batch cmds "$@" >log 2>&1) || orc=$?
        if [ "$expect" = stop ]; then
            # OpenFOAM v1912 reports the error and stops (exit 0): the
            # command after the failing one never runs.
            if [ $rc = 1 ] && ! grep -q '^Doing:"cellSet c1 new labelToCell (1)"' "$A/log" &&
                ! grep -q '^Doing:"cellSet c0 invert"' "$A/log"; then
                echo "ok   setSet_$n (both stop)"
            else echo "FAIL setSet_$n: expected both to stop, vela exit $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL setSet_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL setSet_$n: vela failed:"; tail -3 "$B/log"; fail=1; return; fi
        local bad=""
        diff <(python3 "$HERE/normalize_set_set_log.py" "$A/log" "$A") \
            <(python3 "$HERE/normalize_set_set_log.py" "$B/log" "$B") >"$S/$n.logdiff" || bad="log"
        local pm
        for pm in "$A"/constant/polyMesh "$A"/[0-9]*/polyMesh; do
            [ -d "$pm" ] || continue
            python3 "$HERE/compare_topo_set.py" "$pm" "$B${pm#"$A"}" >"$S/$n.setdiff" 2>&1 || bad="$bad sets"
            if [ -s "$S/$n.setdiff" ]; then bad="$bad sets"; fi
        done
        local nv=0 f
        (cd "$A" && { find VTK -type f 2>/dev/null || true; } | sort) >"$S/$n.vtk.of"
        (cd "$B" && { find VTK -type f 2>/dev/null || true; } | sort) >"$S/$n.vtk.vela"
        cmp -s "$S/$n.vtk.of" "$S/$n.vtk.vela" || bad="$bad vtk-files"
        while read -r f; do
            nv=$((nv + 1))
            cmp -s "$A/$f" "$B/$f" || { bad="$bad $f"; break; }
        done <"$S/$n.vtk.of"
        if [ "$expect" = fail ]; then
            if [ -n "$bad" ]; then echo "ok   setSet_$n (must-fail control failed as it should)"
            else echo "FAIL setSet_$n: must-fail control passed"; fail=1; fi
        elif [ -z "$bad" ]; then
            echo "ok   setSet_$n ($(grep -c '^Doing:' "$A/log") commands, $nv VTK files)"
        else
            echo "FAIL setSet_$n: differs in$bad"; head -5 "$S/$n.logdiff" "$S/$n.setdiff"; fail=1
        fi
    }
    setset_pair all "$S/cavity" pass "$S/all.setSet"
    setset_pair allNoVTK "$S/cavity" pass "$S/all.setSet" -noVTK
    setset_pair zones "$S/cavity" pass "$S/zones.setSet"
    setset_pair times "$S/cavityTimes" pass "$S/times.setSet"
    setset_pair timesLoop "$S/cavityTimes" pass "$S/quit.setSet" -loop -time 0.5:1
    setset_pair latestTime "$S/cavityTimes" pass "$S/all.setSet" -latestTime -noZero
    setset_pair hotBoxesPatchify "$S/hotBoxes" pass \
        "$TUT/lagrangian/reactingParcelFoam/hotBoxes/patchify.setSet"
    setset_pair hotBoxesFilm "$S/hotBoxes" pass \
        "$TUT/lagrangian/reactingParcelFoam/hotBoxes/createWallFilmZone.setSet"
    setset_pair splashPanelFilm "$S/splashPanel" pass \
        "$TUT/lagrangian/reactingParcelFoam/splashPanel/wallFilmRegion.setSet"
    setset_pair splashPanelSides "$S/splashPanel" pass \
        "$TUT/lagrangian/reactingParcelFoam/splashPanel/createWallFilmRegionPatches.setSet"
    setset_pair simplePMMApanel "$S/simplePMMApanel" pass \
        "$TUT/combustion/fireFoam/LES/simplePMMApanel/system/makeFaceSet.setSet"
    # "cellSet c0 new" without a source: v1912 stops there.
    setset_pair damBreakObstacle "$S/damBreakWithObstacle" stop \
        "$TUT/multiphase/interFoam/laminar/damBreakWithObstacle/createObstacle.setSet"
    setset_pair missingSet "$S/cavity" stop "$S/missing.setSet"
    setset_pair unknownSource "$S/cavity" stop "$S/unknown.setSet"
    setset_pair shortArgs "$S/cavity" stop "$S/shortArgs.setSet"
    setset_pair listSet "$S/cavity" refuse "$S/listSet.setSet"
    setset_pair regionToCell "$S/cavity" refuse "$S/region.setSet"
    setset_pair control "$S/cavity" fail "$S/all.setSet"
fi

if selected surfaceCoarsen; then
    S=$WORK/surface-coarsen-cases
    rm -rf "${S:?}" && mkdir -p "$S/base"
    python3 - "$S/base" <<'EOF'
import sys, math, random
d = sys.argv[1]
def ico(level, c, r, rot=0.0):
    t = (1 + 5 ** 0.5) / 2
    V = [(-1,t,0),(1,t,0),(-1,-t,0),(1,-t,0),(0,-1,t),(0,1,t),(0,-1,-t),(0,1,-t),(t,0,-1),(t,0,1),(-t,0,-1),(-t,0,1)]
    F = [(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),
         (3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)]
    V = [tuple(x / math.sqrt(sum(y*y for y in v)) for x in v) for v in V]
    for _ in range(level):
        mid = {}
        def m(a, b):
            k = (min(a,b), max(a,b))
            if k not in mid:
                p = [(V[a][i]+V[b][i])/2 for i in range(3)]
                n = math.sqrt(sum(x*x for x in p)); V.append(tuple(x/n for x in p)); mid[k] = len(V)-1
            return mid[k]
        G = []
        for a,b,cc in F:
            ab, bc, ca = m(a,b), m(b,cc), m(cc,a)
            G += [(a,ab,ca),(b,bc,ab),(cc,ca,bc),(ab,bc,ca)]
        F = G
    cs, sn = math.cos(rot), math.sin(rot)
    P = []
    for x,y,z in V:
        x, y = cs*x - sn*y, sn*x + cs*y
        P.append((c[0]+r*x, c[1]+r*y, c[2]+r*z))
    return P, F
def box(c, h, n):
    # closed cube surface, n x n per face, triangulated
    P, F, idx = [], [], {}
    def pt(p):
        k = tuple(round(x, 12) for x in p)
        if k not in idx: idx[k] = len(P); P.append(p)
        return idx[k]
    for ax in range(3):
        for s in (-1, 1):
            u, v = [a for a in range(3) if a != ax]
            for i in range(n):
                for j in range(n):
                    q = []
                    for di, dj in ((0,0),(1,0),(1,1),(0,1)):
                        p = [0,0,0]; p[ax] = c[ax] + s*h
                        p[u] = c[u] - h + 2*h*(i+di)/n; p[v] = c[v] - h + 2*h*(j+dj)/n
                        q.append(pt(tuple(p)))
                    if (s > 0) == (ax == 1): q = q[::-1]
                    F += [(q[0],q[1],q[2]),(q[0],q[2],q[3])]
    return P, F
def grid(nx, ny, seed):
    random.seed(seed)
    P = []
    for j in range(ny+1):
        for i in range(nx+1):
            x, y = i/nx, j/ny
            P.append((x + 0.01*random.uniform(-1,1)*(0<i<nx), y, 0.15*math.sin(3*x)*math.cos(2*y) + 0.02*random.uniform(-1,1)))
    F = []
    for j in range(ny):
        for i in range(nx):
            a = j*(nx+1)+i
            F += [(a,a+1,a+nx+2),(a,a+nx+2,a+nx+1)]
    return P, F
def wobj(fn, P, F, groups=None):
    with open(d+'/'+fn,'w') as f:
        for p in P: f.write('v %.10g %.10g %.10g\n' % p)
        if groups is None:
            for t in F: f.write('f %d %d %d\n' % tuple(x+1 for x in t))
        else:
            for g, name in enumerate(groups[0]):
                f.write('g %s\n' % name)
                for t, gg in zip(F, groups[1]):
                    if gg == g: f.write('f %d %d %d\n' % tuple(x+1 for x in t))
def wstl(fn, P, F, names, reg):
    with open(d+'/'+fn,'w') as f:
        for g, name in enumerate(names):
            f.write('solid %s\n' % name)
            for t, gg in zip(F, reg):
                if gg != g: continue
                f.write(' facet normal 0 0 0\n  outer loop\n')
                for k in t: f.write('   vertex %.7g %.7g %.7g\n' % P[k])
                f.write('  endloop\n endfacet\n')
            f.write('endsolid %s\n' % name)
P, F = ico(2, (0.5, 0.4, 0.3), 0.25, 0.1); wobj('ball.obj', P, F)
P1, F1 = ico(2, (0.5, 0.4, 0.3), 0.25, 0.1); P2, F2 = ico(2, (1.0, 0.43, 0.31), 0.24, 0.4)
n = len(P1); wobj('two.obj', P1 + P2, F1 + [(a+n,b+n,c+n) for a,b,c in F2])
reg = [0]*len(F1) + [1]*len(F2)
wstl('two.stl', P1 + P2, F1 + [(a+n,b+n,c+n) for a,b,c in F2], ['left', 'right'], reg)
P, F = box((0.1, 0.2, 0.3), 0.5, 4); wobj('box.obj', P, F)
P, F = grid(8, 6, 3); wobj('sheet.obj', P, F, (['lo','hi'], [int(i >= len(F)//2) for i in range(len(F))]))
P, F = ico(4, (0.1, 0.2, 0.3), 1.0, 0.2); wobj('ball4.obj', P, F)
EOF
    gzip -dc "$TUT/resources/geometry/flange.stl.gz" >"$S/base/flange.stl"
    sco_ok=0
    sco() {  # expect(pass|fail|refuse|control) name input factor output [args]
        local expect=$1 n=$2 rc=0 orc=0
        shift 2
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/base" "$S/of_$n"
        cp -r "$S/base" "$S/vela_$n"
        local vargs=("$@")
        [ "$expect" = control ] && vargs[1]=$(python3 -c "print(${2}*0.9)")
        (cd "$S/vela_$n" && "$BUILD/vela" surfaceCoarsen "${vargs[@]}" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfaceCoarsen_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL surfaceCoarsen_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && surfaceCoarsen "$@" >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   surfaceCoarsen_$n (both stop)"
            else echo "FAIL surfaceCoarsen_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL surfaceCoarsen_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfaceCoarsen_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Input surface/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceCoarsen_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceCoarsen_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then sco_ok=$((sco_ok + 1))
        else echo "$res" | head -5; echo "FAIL surfaceCoarsen_$n differs"; fail=1; fi
    }
    sco pass ball ball.obj 0.5 out.obj
    sco pass ballAll ball.obj 1 out.obj
    sco pass ball4 ball4.obj 0.1 out.obj
    sco pass two two.stl 0.3 out.stl
    sco pass box box.obj 0.7 out.obj
    sco pass sheet sheet.obj 0.4 out.obj
    sco pass scaled ball.obj 0.5 out.vtk -scale 2.5
    sco pass flange flange.stl 0.2 out.stl
    echo "ok   surfaceCoarsen: $sco_ok coarsened surfaces identical"
    sco refuse empty ball.obj 0.01 out.obj
    sco fail zero ball.obj 0 out.obj
    sco fail above ball.obj 1.5 out.obj
    sco control control ball4.obj 0.1 out.obj
    rm -rf "${S:?}"
fi

if selected surfaceSplitNonManifolds; then
    S=$WORK/split-non-manifold-cases
    rm -rf "${S:?}" && mkdir -p "$S/base"
    # Cubes sharing edges (merged points in OBJ, coordinates in STL),
    # crossing open sheets and stacked cubes.
    python3 - "$S/base" <<'EOF'
import sys, math
d = sys.argv[1]
def cube(P, idx, F, R, lo, hi, n, reg, jit=0.0):
    def pt(p):
        k = tuple(round(x, 9) for x in p)
        if k not in idx: idx[k] = len(P); P.append(p)
        return idx[k]
    for ax in range(3):
        for s in (0, 1):
            u, v = [a for a in range(3) if a != ax]
            for i in range(n):
                for j in range(n):
                    q = []
                    for di, dj in ((0,0),(1,0),(1,1),(0,1)):
                        p = [0,0,0]; p[ax] = hi[ax] if s else lo[ax]
                        p[u] = lo[u] + (hi[u]-lo[u])*(i+di)/n; p[v] = lo[v] + (hi[v]-lo[v])*(j+dj)/n
                        q.append(pt(tuple(p)))
                    if (s == 1) == (ax == 1): q = q[::-1]
                    if (i + j) % 2: F += [(q[0],q[1],q[2]),(q[0],q[2],q[3])]
                    else: F += [(q[0],q[1],q[3]),(q[1],q[2],q[3])]
                    R += [reg, reg]
def wobj(fn, P, F, R=None, names=None):
    with open(d+'/'+fn,'w') as f:
        for p in P: f.write('v %.10g %.10g %.10g\n' % p)
        regs = sorted(set(R)) if R else [0]
        for g in regs:
            if names: f.write('g %s\n' % names[g])
            for t, r in zip(F, R or [0]*len(F)):
                if r == g: f.write('f %d %d %d\n' % tuple(x+1 for x in t))
def wstl(fn, P, F, R, names):
    with open(d+'/'+fn,'w') as f:
        for g in sorted(set(R)):
            f.write('solid %s\n' % names[g])
            for t, r in zip(F, R):
                if r != g: continue
                f.write(' facet normal 0 0 0\n  outer loop\n')
                for k in t: f.write('   vertex %.7g %.7g %.7g\n' % P[k])
                f.write('  endloop\n endfacet\n')
            f.write('endsolid %s\n' % names[g])
for name, n1, n2 in (('edge1', 1, 1), ('edge3', 3, 3), ('edge34', 3, 6), ('edge4', 4, 4)):
    P, idx, F, R = [], {}, [], []
    cube(P, idx, F, R, (0,0,0), (1,1,1), n1, 0)
    cube(P, idx, F, R, (1,1,0), (2,2.2,1), n2, 1)
    wobj(name + '.obj', P, F, R, ['a', 'b'])
    if name == 'edge3': wstl('edge3.stl', P, F, R, ['a', 'b'])
# three cubes: two shared edges
P, idx, F, R = [], {}, [], []
cube(P, idx, F, R, (0,0,0), (1,1,1), 3, 0)
cube(P, idx, F, R, (1,1,0), (2,2,1), 3, 1)
cube(P, idx, F, R, (-1,1,0), (0,2,1), 3, 2)
wobj('three.obj', P, F, R, ['a','b','c'])
# partially shared edge: different z ranges
P, idx, F, R = [], {}, [], []
cube(P, idx, F, R, (0,0,0), (1,1,1), 4, 0)
cube(P, idx, F, R, (1,1,0.5), (2,2,1.5), 2, 1)
wobj('partial.obj', P, F, R, ['a','b'])
# single cube: no border edges
P, idx, F, R = [], {}, [], []
cube(P, idx, F, R, (0,0,0), (1,1,1), 2, 0)
wobj('cube.obj', P, F, R)
# checkerboard of cubes touching along vertical edges (many separate lines)
P, idx, F, R = [], {}, [], []
for i in range(6):
    for j in range(6):
        if (i + j) % 2 == 0:
            cube(P, idx, F, R, (i, j, 0), (i+1, j+1, 1), 2, 0)
wobj('checker.obj', P, F, R)
# two cubes stacked on a shared face
P, idx, F, R = [], {}, [], []
cube(P, idx, F, R, (0,0,0), (1,1,1), 2, 0)
cube(P, idx, F, R, (0,0,1), (1,1,2), 2, 1)
wobj('stacked.obj', P, F, R, ['a','b'])
# two open sheets crossing along a shared line
P, idx, F, R = [], {}, [], []
def pt(p):
    k = tuple(round(x, 9) for x in p)
    if k not in idx: idx[k] = len(P); P.append(p)
    return idx[k]
n = 4
for sheet in range(2):
    for i in range(n):
        for j in range(n):
            def q(a, b):
                x, z = -1 + 2*a/n, b/n
                return pt((x, 0, z) if sheet == 0 else (0, x, z))
            a, b, c, e = q(i, j), q(i+1, j), q(i+1, j+1), q(i, j+1)
            F += [(a, b, c), (a, c, e)]; R += [sheet, sheet]
wobj('cross.obj', P, F, R, ['s0', 's1'])
EOF
    ssn_ok=0
    ssn() {  # expect(pass|fail|refuse|control) name input output [vela input]
        local expect=$1 n=$2 in=$3 out=$4 vin=${5:-$3} rc=0 orc=0
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/base" "$S/of_$n"
        cp -r "$S/base" "$S/vela_$n"
        (cd "$S/vela_$n" && "$BUILD/vela" surfaceSplitNonManifolds "$vin" "$out" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfaceSplitNonManifolds_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL surfaceSplitNonManifolds_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && surfaceSplitNonManifolds "$in" "$out" >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   surfaceSplitNonManifolds_$n (both stop)"
            else echo "FAIL surfaceSplitNonManifolds_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL surfaceSplitNonManifolds_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfaceSplitNonManifolds_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Reading surface from/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceSplitNonManifolds_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceSplitNonManifolds_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then ssn_ok=$((ssn_ok + 1))
        else echo "$res" | head -5; echo "FAIL surfaceSplitNonManifolds_$n differs"; fail=1; fi
    }
    ssn pass cube cube.obj out.obj
    ssn pass edge1 edge1.obj out.obj
    ssn pass edge3 edge3.obj out.obj
    ssn pass edge3Stl edge3.stl out.stl
    ssn pass edge4 edge4.obj split.obj
    ssn pass edge34 edge34.obj out.obj
    ssn pass three three.obj out.obj
    ssn pass partial partial.obj out.obj
    ssn pass checker checker.obj out.obj
    ssn pass cross cross.obj out.obj
    echo "ok   surfaceSplitNonManifolds: $ssn_ok surfaces identical"
    ssn fail stacked stacked.obj out.obj
    ssn fail missing nothere.obj out.obj
    ssn refuse ftr edge3.obj out.ftr
    ssn control control edge3.obj out.obj edge4.obj
    rm -rf "${S:?}"
fi

if selected surfaceInflate; then
    S=$WORK/surface-inflate-cases
    rm -rf "${S:?}" && mkdir -p "$S/base/system" "$S/base/constant/triSurface"
    sed -e 's/^endTime .*/endTime 0.05;/' -e 's/^writeInterval .*/writeInterval 2;/' \
        "$TUT/incompressible/icoFoam/cavity/cavity/system/controlDict" >"$S/base/system/controlDict"
    # Icospheres (one, and a close pair as OBJ and as STL with two solids),
    # cube pairs, a two-region sheet and an open U channel.
    python3 - "$S/base/constant/triSurface" <<'EOF'
import sys, math, random
d = sys.argv[1]
def ico(level, c, r, rot=0.0):
    t = (1 + 5 ** 0.5) / 2
    V = [(-1,t,0),(1,t,0),(-1,-t,0),(1,-t,0),(0,-1,t),(0,1,t),(0,-1,-t),(0,1,-t),(t,0,-1),(t,0,1),(-t,0,-1),(-t,0,1)]
    F = [(0,11,5),(0,5,1),(0,1,7),(0,7,10),(0,10,11),(1,5,9),(5,11,4),(11,10,2),(10,7,6),(7,1,8),
         (3,9,4),(3,4,2),(3,2,6),(3,6,8),(3,8,9),(4,9,5),(2,4,11),(6,2,10),(8,6,7),(9,8,1)]
    V = [tuple(x / math.sqrt(sum(y*y for y in v)) for x in v) for v in V]
    for _ in range(level):
        mid = {}
        def m(a, b):
            k = (min(a,b), max(a,b))
            if k not in mid:
                p = [(V[a][i]+V[b][i])/2 for i in range(3)]
                n = math.sqrt(sum(x*x for x in p)); V.append(tuple(x/n for x in p)); mid[k] = len(V)-1
            return mid[k]
        G = []
        for a,b,cc in F:
            ab, bc, ca = m(a,b), m(b,cc), m(cc,a)
            G += [(a,ab,ca),(b,bc,ab),(cc,ca,bc),(ab,bc,ca)]
        F = G
    cs, sn = math.cos(rot), math.sin(rot)
    P = []
    for x,y,z in V:
        x, y = cs*x - sn*y, sn*x + cs*y
        P.append((c[0]+r*x, c[1]+r*y, c[2]+r*z))
    return P, F
def box(c, h, n):
    # closed cube surface, n x n per face, triangulated
    P, F, idx = [], [], {}
    def pt(p):
        k = tuple(round(x, 12) for x in p)
        if k not in idx: idx[k] = len(P); P.append(p)
        return idx[k]
    for ax in range(3):
        for s in (-1, 1):
            u, v = [a for a in range(3) if a != ax]
            for i in range(n):
                for j in range(n):
                    q = []
                    for di, dj in ((0,0),(1,0),(1,1),(0,1)):
                        p = [0,0,0]; p[ax] = c[ax] + s*h
                        p[u] = c[u] - h + 2*h*(i+di)/n; p[v] = c[v] - h + 2*h*(j+dj)/n
                        q.append(pt(tuple(p)))
                    if (s > 0) == (ax == 1): q = q[::-1]
                    F += [(q[0],q[1],q[2]),(q[0],q[2],q[3])]
    return P, F
def grid(nx, ny, seed):
    random.seed(seed)
    P = []
    for j in range(ny+1):
        for i in range(nx+1):
            x, y = i/nx, j/ny
            P.append((x + 0.01*random.uniform(-1,1)*(0<i<nx), y, 0.15*math.sin(3*x)*math.cos(2*y) + 0.02*random.uniform(-1,1)))
    F = []
    for j in range(ny):
        for i in range(nx):
            a = j*(nx+1)+i
            F += [(a,a+1,a+nx+2),(a,a+nx+2,a+nx+1)]
    return P, F
def wobj(fn, P, F, groups=None):
    with open(d+'/'+fn,'w') as f:
        for p in P: f.write('v %.10g %.10g %.10g\n' % p)
        if groups is None:
            for t in F: f.write('f %d %d %d\n' % tuple(x+1 for x in t))
        else:
            for g, name in enumerate(groups[0]):
                f.write('g %s\n' % name)
                for t, gg in zip(F, groups[1]):
                    if gg == g: f.write('f %d %d %d\n' % tuple(x+1 for x in t))
def wstl(fn, P, F, names, reg):
    with open(d+'/'+fn,'w') as f:
        for g, name in enumerate(names):
            f.write('solid %s\n' % name)
            for t, gg in zip(F, reg):
                if gg != g: continue
                f.write(' facet normal 0 0 0\n  outer loop\n')
                for k in t: f.write('   vertex %.7g %.7g %.7g\n' % P[k])
                f.write('  endloop\n endfacet\n')
            f.write('endsolid %s\n' % name)
P, F = ico(2, (0.5, 0.4, 0.3), 0.25, 0.1); wobj('ball.obj', P, F)
P1, F1 = ico(2, (0.5, 0.4, 0.3), 0.25, 0.1); P2, F2 = ico(2, (1.0, 0.43, 0.31), 0.24, 0.4)
n = len(P1); wobj('two.obj', P1 + P2, F1 + [(a+n,b+n,c+n) for a,b,c in F2])
reg = [0]*len(F1) + [1]*len(F2)
wstl('two.stl', P1 + P2, F1 + [(a+n,b+n,c+n) for a,b,c in F2], ['left', 'right'], reg)
P, F = box((0.1, 0.2, 0.3), 0.5, 4); wobj('box.obj', P, F)
P, F = grid(8, 6, 3); wobj('sheet.obj', P, F, (['lo','hi'], [int(i >= len(F)//2) for i in range(len(F))]))
Pa, Fa = box((0.0, 0.0, 0.0), 0.3, 3); Pb, Fb = box((0.68, 0.05, 0.02), 0.3, 4)
n = len(Pa); wobj('boxes.obj', Pa + Pb, Fa + [(a+n,b+n,c+n) for a,b,c in Fb])
# a U-shaped open channel: inflating pushes the walls into each other
random.seed(9)
P = []; nx, ny = 10, 5
for j in range(ny+1):
    for i in range(nx+1):
        s = i/nx; ang = math.pi*s
        P.append((0.3*math.cos(ang) + 0.005*random.uniform(-1,1)*(0<i<nx), j/ny, -0.3*math.sin(ang)))
F = []
for j in range(ny):
    for i in range(nx):
        a = j*(nx+1)+i
        F += [(a,a+nx+2,a+1),(a,a+nx+1,a+nx+2)]
wobj('channel.obj', P, F)
EOF
    cp -r "$S/base" "$S/short"
    sed -i -e 's/^endTime .*/endTime 0.01;/' -e 's/^writeInterval .*/writeInterval 1;/' "$S/short/system/controlDict"
    cp -r "$S/base" "$S/runTime"
    sed -i 's/^writeControl .*/writeControl runTime;/' "$S/runTime/system/controlDict"
    cp -r "$S/base" "$S/scaled"
    mkdir -p "$S/scaled/0/triSurface" && echo "dummy" >"$S/scaled/0/triSurface/scale"
    sfi_ok=0
    sfi() {  # expect(pass|fail|refuse|control) name base args...
        local expect=$1 n=$2 base=$3 rc=0 orc=0
        shift 3
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/$base" "$S/of_$n"
        cp -r "$S/$base" "$S/vela_$n"
        local vargs=("$@")
        [ "$expect" = control ] && vargs[1]=$(python3 -c "print(${2}*1.01)")
        (cd "$S/vela_$n" && "$BUILD/vela" surfaceInflate "${vargs[@]}" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfaceInflate_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL surfaceInflate_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && surfaceInflate "$@" >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   surfaceInflate_$n (both stop)"
            else echo "FAIL surfaceInflate_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL surfaceInflate_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfaceInflate_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log" | grep -v '^ExecutionTime') \
            <(grep -v '^ExecutionTime' "$S/vela_$n.log") >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceInflate_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceInflate_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then sfi_ok=$((sfi_ok + 1))
        else echo "$res" | head -5; echo "FAIL surfaceInflate_$n differs"; fail=1; fi
    }
    sfi pass ball base ball.obj 0.05 1.5
    sfi pass ballBig base ball.obj 0.3 1.5
    sfi pass two base two.obj 0.05 1.5
    sfi pass twoSmooth base two.obj 0.05 1.5 -nSmooth 2
    sfi pass twoStl base two.stl 0.06 1.2 -nSmooth 3
    sfi pass twoSelf base two.obj 0.05 1.5 -checkSelfIntersection -nSmooth 2
    sfi pass twoDebug base two.obj 0.08 3 -debug
    sfi pass box base box.obj 0.1 1.5 -featureAngle 30
    sfi pass boxes base boxes.obj 0.12 1.5
    sfi pass boxesFeat base boxes.obj 0.12 1.5 -featureAngle 45
    sfi pass boxesSelf base boxes.obj 0.12 1.5 -featureAngle 45 -checkSelfIntersection
    sfi pass sheet base sheet.obj 0.08 2 -featureAngle 20 -nSmooth 4
    sfi pass channel base channel.obj 0.2 1.5 -featureAngle 60 -nSmooth 1
    sfi pass endTime short two.obj 0.05 1.5 -nSmooth 2
    echo "ok   surfaceInflate: $sfi_ok inflations identical"
    sfi refuse runTime runTime two.obj 0.05 1.5
    sfi refuse scaleField scaled two.obj 0.05 1.5
    sfi fail negative base two.obj -0.05 1.5
    sfi fail badFactor base two.obj 0.05 11
    sfi fail missing base nothere.obj 0.05 1.5
    sfi control control base two.obj 0.05 1.5 -nSmooth 2
    rm -rf "${S:?}"
fi

if selected selectCells; then
    S=$WORK/select-cells-cases
    rm -rf "${S:?}" && mkdir -p "$S/fine/system" "$S/fine/constant/triSurface"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/fine/system/"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }' 'scale 1;' \
        'vertices ((0 0 0) (1 0 0) (1 0.8 0) (0 0.8 0) (0 0 0.6) (1 0 0.6) (1 0.8 0.6) (0 0.8 0.6));' \
        'blocks (hex (0 1 2 3 4 5 6 7) (12 10 8) simpleGrading (1 1 1));' \
        'boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );' \
        >"$S/fine/system/blockMeshDict"
    # A twice-subdivided octahedron projected on a sphere (rotated off the
    # mesh axes) and a tetrahedron larger than the coarse cells.
    python3 - "$S/fine/constant/triSurface" <<'EOF'
import sys, math
d = sys.argv[1]
c = (0.4713, 0.4087, 0.2931); r = 0.2317
V = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
F = [(0, 2, 4), (2, 1, 4), (1, 3, 4), (3, 0, 4), (2, 0, 5), (1, 2, 5), (3, 1, 5), (0, 3, 5)]
def norm(v):
    l = math.sqrt(sum(x * x for x in v)); return tuple(x / l for x in v)
for it in range(2):
    mid = {}; NF = []
    def m(a, b):
        k = (min(a, b), max(a, b))
        if k not in mid:
            V.append(norm(tuple((V[a][i] + V[b][i]) / 2 for i in range(3)))); mid[k] = len(V) - 1
        return mid[k]
    for a, b, cc in F:
        ab, bc, ca = m(a, b), m(b, cc), m(cc, a)
        NF += [(a, ab, ca), (ab, b, bc), (ca, bc, cc), (ab, bc, ca)]
    F = NF
with open(d + '/ball.obj', 'w') as f:
    for x, y, z in V:
        a = 0.3; x, y = x * math.cos(a) - y * math.sin(a), x * math.sin(a) + y * math.cos(a)
        f.write('v %.10g %.10g %.10g\n' % (c[0] + r * x, c[1] + r * y, c[2] + r * z))
    for t in F: f.write('f %d %d %d\n' % tuple(i + 1 for i in t))
with open(d + '/tet.obj', 'w') as f:
    for p in [(0.13, 0.11, 0.07), (0.91, 0.23, 0.12), (0.41, 0.73, 0.17), (0.47, 0.39, 0.55)]:
        f.write('v %g %g %g\n' % p)
    for t in [(1, 3, 2), (1, 2, 4), (2, 3, 4), (3, 1, 4)]: f.write('f %d %d %d\n' % t)
EOF
    (cd "$S/fine" && blockMesh >../blockMesh.log 2>&1) || { echo "FAIL selectCells: blockMesh failed"; fail=1; }
    cp -r "$S/fine" "$S/coarse" && rm -rf "$S/coarse/constant/polyMesh"
    sed -i 's/(12 10 8)/(3 3 2)/' "$S/coarse/system/blockMeshDict"
    (cd "$S/coarse" && blockMesh >../blockMesh.log 2>&1) || { echo "FAIL selectCells: blockMesh failed"; fail=1; }
    cp -r "$S/fine" "$S/twoD" && printf 'FoamFile { version 2.0; format ascii; class dictionary; object motionProperties; }\ntwoDMotion true;\n' \
        >"$S/twoD/constant/motionProperties"
    sco_ok=0
    sco() {  # expect(pass|fail|refuse|control) name base dict-body
        local expect=$1 n=$2 base=$3 body=$4 rc=0 orc=0
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/$base" "$S/of_$n"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object selectCellsDict; }\n%s\n' "$body" \
            >"$S/of_$n/system/selectCellsDict"
        cp -r "$S/of_$n" "$S/vela_$n"
        [ "$expect" = control ] && sed -i 's/nearDistance 0.0617/nearDistance 0.0717/' "$S/vela_$n/system/selectCellsDict"
        (cd "$S/vela_$n" && "$BUILD/vela" selectCells >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   selectCells_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL selectCells_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && selectCells >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   selectCells_$n (both stop)"
            else echo "FAIL selectCells_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL selectCells_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL selectCells_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   selectCells_$n (must-fail control failed as it should)"
            else echo "FAIL selectCells_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then sco_ok=$((sco_ok + 1))
        else echo "$res" | head -5; echo "FAIL selectCells_$n differs"; fail=1; fi
    }
    B='surface "constant/triSurface/ball.obj"; outsidePoints ((0.05 0.05 0.05)); useSurface true;'
    T='surface "constant/triSurface/tet.obj"; outsidePoints ((0.95 0.75 0.55)); useSurface true;'
    sco pass outside fine "$B selectCut false; selectInside false; selectOutside true; nearDistance -1;"
    sco pass inside fine "$B selectCut false; selectInside true; selectOutside false; nearDistance -1;"
    sco pass cutInside fine "$B selectCut true; selectInside true; selectOutside false; nearDistance -1;"
    sco pass cutOnly fine "$B selectCut true; selectInside false; selectOutside false; nearDistance -1;"
    sco pass cutOutside fine "$B selectCut true; selectInside false; selectOutside true; nearDistance -1;"
    sco pass near fine "$B selectCut false; selectInside false; selectOutside true; nearDistance 0.0617;"
    sco pass nearBig fine "$B selectCut false; selectInside false; selectOutside true; nearDistance 0.1317;"
    sco pass nearInside fine "$B selectCut true; selectInside true; selectOutside false; nearDistance 0.0417;"
    sco pass noSurface fine 'surface "none.obj"; outsidePoints ((0.05 0.05 0.05)); useSurface false;
        selectCut false; selectInside false; selectOutside true; nearDistance -1;'
    sco pass coarseBall coarse 'surface "constant/triSurface/ball.obj"; outsidePoints ((0.95 0.75 0.55)); useSurface true;
        selectCut true; selectInside true; selectOutside false; nearDistance -1;'
    sco pass coarseTet coarse "$T selectCut false; selectInside false; selectOutside true; nearDistance -1;"
    sco pass fineTet fine "$T selectCut true; selectInside false; selectOutside true; nearDistance -1;"
    sco pass threePoints fine 'surface "constant/triSurface/ball.obj"; outsidePoints ((0.95 0.75 0.55) (0.05 0.05 0.05)
        (0.47 0.41 0.29)); useSurface true; selectCut false; selectInside false; selectOutside true; nearDistance -1;'
    echo "ok   selectCells: $sco_ok selections identical"
    sco refuse twoD twoD "$B selectCut false; selectInside false; selectOutside true; nearDistance -1;"
    sco fail pointOutside fine 'surface "constant/triSurface/ball.obj"; outsidePoints ((1.5 0.5 0.5)); useSurface true;
        selectCut false; selectInside false; selectOutside true; nearDistance -1;'
    sco control control fine "$B selectCut false; selectInside false; selectOutside true; nearDistance 0.0617;"
    rm -rf "${S:?}"
fi

if selected modifyMesh; then
    S=$WORK/modify-mesh-cases
    rm -rf "${S:?}" && mkdir -p "$S/box/system" "$S/box/constant"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/box/system/"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ((0 0 0) (1 0 0) (1 0.8 0) (0 0.8 0) (0 0 0.6) (1 0 0.6) (1 0.8 0.6) (0 0.8 0.6));
blocks (hex (0 1 2 3 4 5 6 7) (5 4 3) simpleGrading (2 1 0.5));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
           lid { type patch; faces ((0 3 2 1) (4 5 6 7)); } );
EOF
    (cd "$S/box" && blockMesh >../blockMesh.log 2>&1) || { echo "FAIL modifyMesh: blockMesh failed"; fail=1; }
    cp -r "$S/box" "$S/boxBin" && foamDictionary -entry writeFormat -set binary "$S/boxBin/system/controlDict" >/dev/null
    E='pointsToMove (); edgesToSplit (); facesToTriangulate (); edgesToCollapse ();'
    # Cell centres of the box: x 0.0686 0.2189 0.3976 0.6100 0.8627,
    # y 0.1 0.3 0.5 0.7, z 0.1359 0.3680 0.5320.
    SPLIT='cellsToSplit ( ((0.22 0.31 0.37) (0.23 0.32 0.36)) ((0.40 0.29 0.37) (0.39 0.3 0.38))
        ((0.40 0.5 0.36) (0.4 0.5 0.37)) ((0.86 0.71 0.13) (0.87 0.72 0.14)) ((0.07 0.1 0.53) (0.06 0.1 0.54)) );'
    mmo_ok=0
    mmo() {  # expect(pass|fail|refuse|control) name base dict-body [options]
        local expect=$1 n=$2 base=$3 body=$4 rc=0 orc=0
        shift 4
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/$base" "$S/of_$n"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object modifyMeshDict; }\n%s\n' "$body" \
            >"$S/of_$n/system/modifyMeshDict"
        cp -r "$S/of_$n" "$S/vela_$n"
        [ "$expect" = control ] && sed -i 's/(0.23 0.32 0.36)/(0.23 0.32 0.361)/' "$S/vela_$n/system/modifyMeshDict"
        (cd "$S/vela_$n" && "$BUILD/vela" modifyMesh "$@" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   modifyMesh_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL modifyMesh_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && modifyMesh "$@" >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   modifyMesh_$n (both stop)"
            else echo "FAIL modifyMesh_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL modifyMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL modifyMesh_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   modifyMesh_$n (must-fail control failed as it should)"
            else echo "FAIL modifyMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then mmo_ok=$((mmo_ok + 1))
        else echo "$res" | head -5; echo "FAIL modifyMesh_$n differs"; fail=1; fi
    }
    mmo pass split box "$E $SPLIT"
    mmo pass splitOverwrite box "$E $SPLIT" -overwrite
    mmo pass splitBinary boxBin "$E $SPLIT"
    # A second pass on the split mesh: cells next to pyramids are polyhedra.
    if [ -d "$S/of_split/0.005" ]; then
        cp -r "$S/of_split" "$S/poly" && rm -rf "$S/poly/system/modifyMeshDict"
        sed -i 's/^startTime .*/startTime 0.005;/' "$S/poly/system/controlDict"
        mmo pass polyhedra poly "$E cellsToSplit ( ((0.61 0.3 0.37) (0.6 0.3 0.37)) ((0.22 0.5 0.37) (0.22 0.5 0.37))
            ((0.40 0.3 0.53) (0.4 0.3 0.53)) );"
    fi
    mmo pass empty box "$E cellsToSplit ();"
    mmo pass farFromCentre box "$E cellsToSplit ( ((0.31 0.29 0.33) (0.32 0.3 0.31)) ((0.86 0.71 0.13) (0.87 0.72 0.14)) );"
    mmo pass twice box "$E cellsToSplit ( ((0.22 0.31 0.37) (0.23 0.32 0.36)) ((0.221 0.31 0.37) (0.23 0.32 0.36)) );"
    mmo pass outside box "$E cellsToSplit ( ((1.5 0.31 0.37) (0.23 0.32 0.36)) );"
    mmo pass lookups box "pointsToMove ( ((0.001 0.002 0.6) (0 0 0.61)) ((0.5 0.4 0.6) (0.5 0.4 0.6)) );
        edgesToSplit ( ((0.5 0.0001 0.0001) (0.5 0 0)) ((0.31 0.8 0.3) (0.3 0.8 0.3)) ((3 3 3) (3 3 3)) );
        facesToTriangulate ( ((0.33 0.37 0.6001) (0.33 0.37 0.6)) ((0.5 0.4 0.0) (0.5 0.4 0)) ((3 3 3) (3 3 3)) );
        edgesToCollapse (); cellsToSplit ();"
    mmo pass collapseLookups box "pointsToMove (); edgesToSplit (); facesToTriangulate ();
        edgesToCollapse ( ((0.5 0.0001 0.0001) (0.5 0 0)) ((0.5 0.0001 0.0001) (0.5 0 0)) ); cellsToSplit ();"
    C='pointsToMove (); edgesToSplit (); facesToTriangulate ();'
    mmo pass collapse box "$C edgesToCollapse ( ((0.5 0.0001 0.0001) (0.52 0 0)) ); cellsToSplit ();"
    mmo pass collapseTwo box "$C edgesToCollapse ( ((0.5 0.0001 0.0001) (0.52 0 0)) ((0.0001 0.3 0.6) (0 0.3 0.6)) );
        cellsToSplit ();"
    mmo pass collapseChain box "$C edgesToCollapse ( ((0.4 0.0001 0.0001) (0.52 0 0)) ((0.6 0.0001 0.0001) (0 0.3 0.6)) );
        cellsToSplit ();"
    mmo pass collapseLid box "$C edgesToCollapse ( ((0.4 0.4001 0.6) (0.52 0 0)) ); cellsToSplit ();"
    mmo pass collapseOverwrite box "$C edgesToCollapse ( ((0.5 0.0001 0.0001) (0.52 0 0)) ); cellsToSplit ();" -overwrite
    N='edgesToCollapse (); cellsToSplit ();'
    mmo pass splitEdge box "pointsToMove (); edgesToSplit ( ((0.5 0.0001 0.0001) (0.52 0 0)) ); facesToTriangulate (); $N"
    mmo pass movePoint box "pointsToMove ( ((0.001 0.002 0.6) (0.01 0.01 0.61)) ); edgesToSplit (); facesToTriangulate (); $N"
    mmo pass triangulate boxBin "pointsToMove (); edgesToSplit (); facesToTriangulate ( ((0.33 0.37 0.6001) (0.33 0.37 0.62)) ); $N"
    mmo pass boundaryMixed box "pointsToMove ( ((0.4946 0.0001 0.0001) (0.49 0.0 0.0)) );
        edgesToSplit ( ((0.6 0.0001 0.0001) (0.61 0 0)) ((0.0001 0.3 0.6) (0 0.3 0.6)) ((0.0001 0.0001 0.1) (0 0 0.1)) );
        facesToTriangulate ( ((0.33 0.37 0.6001) (0.33 0.37 0.62)) ((0.8 0.3 0.0001) (0.8 0.3 -0.01)) ); $N"
    mmo pass triangulateCut box "pointsToMove (); edgesToSplit ( ((0.6 0.4 0.6001) (0.61 0.4 0.6)) );
        facesToTriangulate ( ((0.6 0.5 0.6001) (0.6 0.5 0.62)) ); $N"
    mmo pass threeCuts box "pointsToMove (); edgesToSplit ( ((0.4 0.2001 0.6) (0.41 0.2 0.6)) ((0.4 0.3999 0.6) (0.39 0.4 0.6))
        ((0.3006 0.3 0.6) (0.3005 0.31 0.6)) ); facesToTriangulate (); $N" -overwrite
    echo "ok   modifyMesh: $mmo_ok modifications identical"
    mmo refuse onFace box "$E cellsToSplit ( ((0.3005000625765882 0.3 0.37) (0.3 0.3 0.37)) );"
    mmo fail twoModules box "pointsToMove ( ((0.001 0.002 0.6) (0 0 0.61)) ); edgesToSplit (); facesToTriangulate ();
        edgesToCollapse (); $SPLIT"
    mmo control control box "$E $SPLIT"
    rm -rf "${S:?}"
fi

if selected surfaceHookUp; then
    S=$WORK/hook-up-cases
    rm -rf "${S:?}" && mkdir -p "$S/base/system" "$S/base/constant/triSurface"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/controlDict" "$S/base/system/"
    # Strips of triangles with open edges a little apart: a flat pair, a
    # jittered OBJ (two groups) / STL (two solids) pair, a third strip across
    # their ends and one surface whose two halves leave a slit.
    python3 - "$S/base/constant/triSurface" <<'EOF'
import sys, random
d = sys.argv[1]
def grid(fn, x0, x1, nx, y0, y1, ny, jit=0.0, zj=0.0, seed=1, groups=None, xfun=None):
    random.seed(seed)
    P = []
    for j in range(ny + 1):
        for i in range(nx + 1):
            x = x0 + (x1 - x0) * i / nx
            y = y0 + (y1 - y0) * j / ny
            if 0 < i < nx and 0 < j < ny:
                x += jit * (x1 - x0) / nx * random.uniform(-1, 1)
                y += jit * (y1 - y0) / ny * random.uniform(-1, 1)
            if xfun and (i == 0 or i == nx):
                x += xfun(y) * (1 if i == 0 else -1) * 0
            P.append((x, y, zj * random.uniform(-1, 1)))
    T = []
    for j in range(ny):
        for i in range(nx):
            a = j * (nx + 1) + i
            g = 0 if groups is None else (i >= nx // 2)
            if (i + j) % 2:
                T.append(((a, a + 1, a + nx + 2), g)); T.append(((a, a + nx + 2, a + nx + 1), g))
            else:
                T.append(((a, a + 1, a + nx + 1), g)); T.append(((a + 1, a + nx + 2, a + nx + 1), g))
    return P, T
def wobj(fn, P, T, names=None):
    with open(d + '/' + fn, 'w') as f:
        for p in P: f.write('v %.10g %.10g %.10g\n' % p)
        gs = sorted(set(g for _, g in T))
        for g in gs:
            if names: f.write('g %s\n' % names[g])
            for t, gg in T:
                if gg == g: f.write('f %d %d %d\n' % tuple(x + 1 for x in t))
def wstl(fn, P, T, names):
    with open(d + '/' + fn, 'w') as f:
        for g in sorted(set(g for _, g in T)):
            f.write('solid %s\n' % names[g])
            for t, gg in T:
                if gg != g: continue
                f.write(' facet normal 0 0 0\n  outer loop\n')
                for k in t: f.write('   vertex %.7g %.7g %.7g\n' % P[k])
                f.write('  endloop\n endfacet\n')
            f.write('endsolid %s\n' % names[g])
# flat pair
wobj('a.obj', *grid('a', 0, 1, 3, 0, 1, 3))
wobj('b.obj', *grid('b', 1.01, 2, 4, 0.003, 1.003, 4))
# jittered pair (OBJ two groups + STL two solids) with z noise
P, T = grid('ja', 0, 1, 6, 0, 1, 7, jit=0.3, zj=0.002, seed=3, groups=1)
wobj('ja.obj', P, T, ['left', 'right'])
P, T = grid('jb', 1.004, 2, 5, -0.02, 1.02, 9, jit=0.3, zj=0.002, seed=4, groups=1)
wstl('jb.stl', P, T, ['lo', 'hi'])
# third surface across the top edges of both
P, T = grid('jc', -0.05, 2.05, 11, 1.03, 1.6, 3, jit=0.2, zj=0.001, seed=5)
wobj('jc.obj', P, T)
# one surface with a slit: two halves with different spacing, separate points
P1, T1 = grid('s1', 0, 1, 4, 0, 1, 5, jit=0.2, seed=6)
P2, T2 = grid('s2', 1.002, 2, 3, 0, 1, 7, jit=0.2, seed=7)
n = len(P1)
wobj('slit.obj', P1 + P2, T1 + [((a + n, b + n, c + n), g) for (a, b, c), g in T2])
EOF
    huk_ok=0
    huk() {  # expect(pass|fail|refuse|control) name distance surface[=dict body]...
        local expect=$1 n=$2 dist=$3 rc=0 orc=0 x extra=""
        shift 3
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/base" "$S/of_$n"
        {
            echo 'FoamFile { version 2.0; format ascii; class dictionary; object surfaceHookUpDict; }'
            for x in "$@"; do
                case $x in *=*) extra="${x#*=}"; x="${x%%=*}" ;; *) extra="type triSurfaceMesh;" ;; esac
                echo "$x { $extra }"
            done
        } >"$S/of_$n/system/surfaceHookUpDict"
        cp -r "$S/of_$n" "$S/vela_$n"
        local vdist=$dist
        [ "$expect" = control ] && vdist=$(python3 -c "print($dist*1.5)")
        (cd "$S/vela_$n" && "$BUILD/vela" surfaceHookUp "$vdist" >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   surfaceHookUp_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL surfaceHookUp_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && surfaceHookUp "$dist" >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   surfaceHookUp_$n (both stop)"
            else echo "FAIL surfaceHookUp_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL surfaceHookUp_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL surfaceHookUp_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceHookUp_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceHookUp_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then huk_ok=$((huk_ok + 1))
        else echo "$res" | head -5; echo "FAIL surfaceHookUp_$n differs"; fail=1; fi
    }
    huk pass flat 0.05 a.obj b.obj
    huk pass flatBig 0.4 a.obj b.obj
    huk pass jittered 0.03 ja.obj jb.stl
    huk pass three 0.06 ja.obj jb.stl jc.obj
    huk pass threeBig 0.2 jc.obj ja.obj jb.stl
    huk pass slit 0.01 slit.obj
    huk pass slitBig 0.3 slit.obj a.obj
    huk pass none 0.001 ja.obj jb.stl
    echo "ok   surfaceHookUp: $huk_ok hook-ups identical"
    huk refuse scaled 0.05 a.obj "b.obj=type triSurfaceMesh; scale 2;"
    huk refuse box 0.05 a.obj "box=type searchableBox; min (0 0 0); max (1 1 1);"
    huk fail missing 0.05 a.obj nothere.obj
    huk control control 0.05 ja.obj jb.stl
    rm -rf "${S:?}"
fi

if selected stitchMesh; then
    S=$WORK/stitch-mesh-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Inputs: OpenFOAM createBaffles splits faceZones into coincident patch
    # pairs, which stitchMesh -perfect joins again.
    stbaffles() {  # new-case base topoSet-actions createBaffles-entries
        cp -r "$S/$2" "$S/$1"
        cat >"$S/$1/system/topoSetDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( $3 );
EOF
        cat >"$S/$1/system/createBafflesDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object createBafflesDict; }
internalFacesOnly true;
baffles { $4 }
EOF
        (cd "$S/$1" && topoSet >/dev/null 2>&1 && createBaffles -overwrite >/dev/null 2>&1)
        rm -rf "$S/$1/constant/polyMesh/sets"
    }
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    (cd "$S/cav" && blockMesh >/dev/null 2>&1)
    # A graded, skewed box with nonuniform T and U.
    mkdir -p "$S/box/system" "$S/box/constant" "$S/box/0"
    cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/box/system/"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0)(1 0 0)(1 1.1 0)(0 1 0)(0 0 1)(1 0 1)(1 1 1.2)(0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (2 0.7 1.5));
boundary (
 walls { type wall; faces ((0 4 7 3)(2 6 5 1)(1 5 4 0)(3 7 6 2)); }
 ends { type patch; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    python3 - "$S/box" <<'EOF'
import math, re, sys
d = sys.argv[1]
nc = 120
nw = int(re.search(r'walls\s*\{[^}]*nFaces\s+(\d+)', open(d + '/constant/polyMesh/boundary').read()).group(1))
def hdr(cls, name):
    return 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' % (cls, name)
T = hdr('volScalarField', 'T') + 'dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> %d(%s);\n' % (
    nc, ' '.join('%.6g' % (300 + math.sin(i * 0.7) * 10) for i in range(nc)))
T += 'boundaryField\n{\n walls { type fixedValue; value nonuniform List<scalar> %d(%s); }\n ends { type zeroGradient; }\n}\n' % (
    nw, ' '.join('%.6g' % (310 + math.cos(i * 1.3)) for i in range(nw)))
open(d + '/0/T', 'w').write(T)
U = hdr('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d(%s);\n' % (
    nc, ' '.join('(%.6g %.6g 0)' % (math.cos(i), i * 0.01) for i in range(nc)))
U += 'boundaryField\n{\n walls { type noSlip; }\n ends { type fixedValue; value uniform (0.3 0 0); }\n}\n'
open(d + '/0/U', 'w').write(U)
EOF
    B='{ name fs; type faceSet; action new; source boxToFace; box'
    stbaffles cavPair cav "$B (0.049 -1 0.004) (0.051 1 0.006); }
        { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet fs; }" \
        "b { type faceZone; zoneName fz; patches { master { name left; type patch; } slave { name right; type patch; } } }"
    stbaffles boxPairs box "$B (0.3 -1 -1) (0.5 2 2); }
        { name fs; type faceSet; action subset; source normalToFace; normal (1 0 0); cos 0.01; }
        { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet fs; }
        { name fs2; type faceSet; action new; source boxToFace; box (-1 0.55 -1) (2 0.7 2); }
        { name fs2; type faceSet; action subset; source normalToFace; normal (0 1 0); cos 0.01; }
        { name fz2; type faceZoneSet; action new; source setToFaceZone; faceSet fs2; }" \
        "b { type faceZone; zoneName fz; patches { master { name m1; type patch; } slave { name s1; type wall; } } }
         c { type faceZone; zoneName fz2; patches { master { name m2; type patch; } slave { name s2; type patch; } } }"
    cat >"$S/boxPairs/system/stitchMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object stitchMeshDict; }
one { match perfect; master m1; slave s1; }
two { match perfect; master s2; slave m2; }
EOF
    cp -r "$S/cavPair" "$S/cavBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/cavBinary/system/controlDict"
    # Control: VelaCFD's copy has one T value changed.
    cp -r "$S/boxPairs" "$S/boxPairsChanged"
    sed -i '0,/^306.442$/{/^306.442$/s//306.443/}' "$S/boxPairsChanged/0/T"
    stc() {  # name case vela-case expect(pass|fail|refuse) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0 orc=0
        (cd "$S/vela/$n" && "$BUILD/vela" stitchMesh "$@" >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   stitchMesh_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL stitchMesh_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        { (cd "$S/of/$n" && stitchMesh "$@" >../$n.log 2>&1); } 2>/dev/null || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   stitchMesh_$n (both stop: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL stitchMesh_$n: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        [ $orc = 0 ] || { echo "FAIL stitchMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused stitchMesh_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL stitchMesh_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   stitchMesh_$n (must-fail control failed as it should)"
            else echo "FAIL stitchMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   stitchMesh_$n"
        else echo "$res" | head -5; echo "FAIL stitchMesh_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    stc cavity cavPair cavPair pass -perfect left right
    stc cavityOverwrite cavPair cavPair pass -perfect left right -overwrite
    stc cavityBinary cavBinary cavBinary pass -perfect left right
    stc boxDict boxPairs boxPairs pass
    stc boxDictOverwrite boxPairs boxPairs pass -overwrite
    stc boxOnePair boxPairs boxPairs pass -perfect m1 s1
    stc noSuchPatch cavPair cavPair fail -perfect left nowhere
    stc control boxPairs boxPairsChanged pass

    # slidingInterface: two blocks side by side with non-matching faces on
    # x = 1 (left = block A's face, right = block B's), B optionally shifted
    # (partial overlap), graded, or rotated; a curved (arc) interface.
    slbox() {  # name ny1 nz1 ny2 nz2 yb0 yb1 zb0 zb1 gradingY
        mkdir -p "$S/$1/system" "$S/$1/constant"
        cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/$1/system/"
        cat >"$S/$1/system/blockMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.2) (1 0 0.2) (1 1 0.2) (0 1 0.2)
 (1 $6 $8) (2 $6 $8) (2 $7 $8) (1 $7 $8) (1 $6 $9) (2 $6 $9) (2 $7 $9) (1 $7 $9));
blocks (hex (0 1 2 3 4 5 6 7) (3 $2 $3) simpleGrading (1 1 1)
        hex (8 9 10 11 12 13 14 15) (4 $4 $5) simpleGrading (1 ${10} 1));
boundary (
 walls { type wall; faces ((0 4 7 3) (9 10 14 13) (0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10)
                          (0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
 left { type patch; faces ((1 2 6 5)); }
 right { type patch; faces ((8 12 15 11)); }
);
EOF
        (cd "$S/$1" && blockMesh >/dev/null 2>&1)
    }
    slbox slInt 3 2 5 3 0 1 0 0.2 1
    slbox slGrad 4 3 5 2 0 1 0 0.2 3
    slbox slPart 3 2 5 3 0.3 1.4 0 0.2 1
    slbox slPart2 3 2 4 2 -0.2 0.6 0.05 0.15 1
    # Fields on the integral case (both patches end empty).
    python3 - "$S/slInt" <<'EOF'
import math, re, sys
d = sys.argv[1]
nc = int(re.search(r'nCells:\s*(\d+)', open(d + '/constant/polyMesh/owner').read()).group(1))
nw = int(re.search(r'walls\s*\{[^}]*nFaces\s+(\d+)', open(d + '/constant/polyMesh/boundary').read()).group(1))
h = lambda c, n: 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (c, n)
import os
os.makedirs(d + '/0', exist_ok=True)
open(d + '/0/T', 'w').write(h('volScalarField', 'T') + 'dimensions [0 0 0 1 0 0 0];\n'
    'internalField nonuniform List<scalar> %d(%s);\nboundaryField\n{\n'
    ' walls { type fixedValue; value nonuniform List<scalar> %d(%s); }\n left { type zeroGradient; }\n'
    ' right { type fixedValue; value uniform 300; }\n}\n' % (
        nc, ' '.join('%.6g' % (300 + math.sin(i)) for i in range(nc)),
        nw, ' '.join('%.6g' % (310 + math.cos(i)) for i in range(nw))))
open(d + '/0/U', 'w').write(h('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\n'
    'internalField uniform (1 0 0);\nboundaryField\n{\n walls { type noSlip; }\n'
    ' left { type calculated; value uniform (1 0 0); }\n right { type zeroGradient; }\n}\n')
EOF
    cp -r "$S/slInt" "$S/slIntBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/slIntBinary/system/controlDict"
    # Nonuniform patch values on patches that keep faces (partial): mapped
    # from the face each new face comes from. mixed: nonuniform refValue.
    slfields() {  # case mixed(0|1)
        mkdir -p "$1/0"
        python3 - "$1" "$2" <<'EOF'
import math, re, sys
d, mixed = sys.argv[1], sys.argv[2] == '1'
nc = int(re.search(r'nCells:\s*(\d+)', open(d + '/constant/polyMesh/owner').read()).group(1))
b = open(d + '/constant/polyMesh/boundary').read()
sz = {m.group(1): int(m.group(2)) for m in re.finditer(r'(\w+)\s*\{[^}]*nFaces\s+(\d+)', b)}
m, s = [n for n in sz if n != 'walls']
h = lambda c, n: 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (c, n)
L = lambda n, f: 'nonuniform List<scalar> %d(%s)' % (n, ' '.join('%.6g' % f(i) for i in range(n)))
LV = lambda n, f: 'nonuniform List<vector> %d(%s)' % (n, ' '.join('(%.6g %.6g %.6g)' % f(i) for i in range(n)))
mt = ('mixed; refValue %s; refGradient uniform 0; valueFraction uniform 1' % L(sz[m], lambda i: 400 + i)
      if mixed else 'fixedValue')
open(d + '/0/T', 'w').write(h('volScalarField', 'T') + 'dimensions [0 0 0 1 0 0 0];\ninternalField %s;\n'
    'boundaryField\n{\n walls { type zeroGradient; }\n %s { type %s; value %s; }\n'
    ' %s { type calculated; value %s; }\n}\n' % (L(nc, lambda i: 300 + math.sin(i)), m, mt,
                                                 L(sz[m], lambda i: 400 + i), s, L(sz[s], lambda i: 500 + 2 * i)))
open(d + '/0/U', 'w').write(h('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\n'
    'internalField uniform (1 0 0);\nboundaryField\n{\n walls { type noSlip; }\n'
    ' %s { type inletOutlet; inletValue uniform (0 0 0); value %s; }\n %s { type fixedValue; value %s; }\n}\n'
    % (m, LV(sz[m], lambda i: (i, 1, 2)), s, LV(sz[s], lambda i: (0, i * 0.5, -i))))
EOF
    }
    cp -r "$S/slPart" "$S/slPartFields" && slfields "$S/slPartFields" 0
    cp -r "$S/slPart" "$S/slPartMixed" && slfields "$S/slPartMixed" 1
    cp -r "$S/slPart" "$S/slPartRot" && (cd "$S/slPartRot" && transformPoints -rollPitchYaw '(17 33 -41)' >/dev/null 2>&1)
    # Curved: two annulus sectors meeting on r = 1.5 (7 vs 5 cells round, 2 vs 3 high).
    mkdir -p "$S/slArc/system" "$S/slArc/constant"
    cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/slArc/system/"
    python3 - "$S/slArc" <<'EOF'
import math, sys
d = sys.argv[1]
P = lambda r, t, z: '(%.12g %.12g %g)' % (r * math.cos(t), r * math.sin(t), z)
t0, t1 = 0.1, 1.3
tm = (t0 + t1) / 2
v = []
for ra, rb in ((1, 1.5), (1.5, 2)):
    for z in (0, 0.4):
        v += [P(ra, t0, z), P(rb, t0, z), P(rb, t1, z), P(ra, t1, z)]
e = ['arc %d %d %s' % (a, b, P(r, tm, z)) for a, b, r, z in
     ((0, 3, 1, 0), (1, 2, 1.5, 0), (4, 7, 1, 0.4), (5, 6, 1.5, 0.4),
      (8, 11, 1.5, 0), (9, 10, 2, 0), (12, 15, 1.5, 0.4), (13, 14, 2, 0.4))]
open(d + '/system/blockMeshDict', 'w').write(
    'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n'
    'vertices (%s);\nblocks (hex (0 1 2 3 4 5 6 7) (3 7 2) simpleGrading (1 1 1)\n'
    ' hex (8 9 10 11 12 13 14 15) (3 5 3) simpleGrading (1 1.5 1));\nedges (%s);\nboundary (\n'
    ' walls { type wall; faces ((0 4 7 3) (9 10 14 13) (0 1 5 4) (3 7 6 2) (8 9 13 12) (11 15 14 10)'
    ' (0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }\n'
    ' inner { type patch; faces ((1 2 6 5)); }\n outer { type patch; faces ((8 12 15 11)); }\n);\n'
    % ('\n'.join(v), '\n'.join(e)))
EOF
    (cd "$S/slArc" && blockMesh >/dev/null 2>&1)
    cat >"$S/slArc/constant/slideTol" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object slideTol; }
pointMergeTol 0.1;
edgeCoPlanarTol 0.5;
nFacesPerSlaveEdge 7;
EOF
    # The tutorial mesh/stitchMesh/simple-cube1 (three partial actions from
    # stitchMeshDict), meshed as its Allmesh does.
    cp -r "$TUT/mesh/stitchMesh/simple-cube1" "$S/cube"
    (cd "$S/cube" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 &&
        subsetMesh final -patch outer -resultTime 0 >/dev/null 2>&1 &&
        rm -f constant/polyMesh/cellZones constant/polyMesh/faceZones constant/polyMesh/pointZones &&
        topoSet -dict system/topoSetDict.patches >/dev/null 2>&1 && createPatch -overwrite >/dev/null 2>&1)
    rm -rf "$S/cube/constant/polyMesh/sets" "$S/cube/0/polyMesh/sets"
    # Control: one interior point of block B moved in VelaCFD's copy.
    cp -r "$S/slPart" "$S/slPartChanged"
    python3 - "$S/slPartChanged/constant/polyMesh/points" <<'EOF'
import sys
p = sys.argv[1]
t = open(p).read().split('\n')
i = next(k for k, l in enumerate(t) if l.startswith('(') and l.count(' ') == 2 and k > 25)
x = t[i][1:-1].split()
t[i] = '(%s %s %s)' % (float(x[0]) + 1e-3, x[1], x[2])
open(p, 'w').write('\n'.join(t))
EOF
    stc slideIntegral slInt slInt pass -integral left right
    stc slideIntegralOverwrite slInt slInt pass -overwrite -integral right left
    stc slideIntegralBinary slIntBinary slIntBinary pass left right
    stc slideGraded slGrad slGrad pass -overwrite -integral left right
    stc slidePartial slPart slPart pass -partial left right
    stc slidePartialOffset slPart2 slPart2 pass -overwrite -partial right left
    stc slidePartialRotated slPartRot slPartRot pass -partial left right
    stc slideArc slArc slArc pass -overwrite -integral outer inner
    stc slideArcTolerances slArc slArc pass -toleranceDict slideTol -partial inner outer
    stc slideCubeDict cube cube pass -overwrite
    stc slideCubeDictTime cube cube pass
    cp -r "$S/slArc" "$S/slArcFields" && slfields "$S/slArcFields" 0
    stc slidePartialFields slPartFields slPartFields pass -partial left right
    stc slideArcFields slArcFields slArcFields pass -overwrite -partial outer inner
    stc slidePartialMixed slPartMixed slPartMixed pass -partial left right
    # Emptied patches with mixed/inletOutlet entries (written as empty lists).
    cp -r "$S/slInt" "$S/slIntMixed" && rm -rf "$S/slIntMixed/0" && slfields "$S/slIntMixed" 1
    stc slideIntegralMixed slIntMixed slIntMixed pass -integral left right
    cp -r "$S/slIntMixed" "$S/slIntMixedBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/slIntMixedBinary/system/controlDict"
    stc slideIntegralMixedBinary slIntMixedBinary slIntMixedBinary pass -integral left right
    cp -r "$S/slPartMixed" "$S/slPartMixedBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/slPartMixedBinary/system/controlDict"
    stc slidePartialMixedBinary slPartMixedBinary slPartMixedBinary pass -partial left right
    stc slideControl slPart slPartChanged pass -partial left right
    rm -rf "${S:?}"
fi

if selected removeFaces; then
    S=$WORK/remove-faces-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    (cd "$S/cav" && blockMesh >/dev/null 2>&1)
    # Nonuniform fields: two icoFoam steps (phi removed: surface fields are
    # refused), restarted from the latest time.
    cp -r "$S/cav" "$S/ico"
    sed -i 's/^endTime .*/endTime 0.01;/; s/^writeInterval .*/writeInterval 2;/' "$S/ico/system/controlDict"
    (cd "$S/ico" && icoFoam >/dev/null 2>&1)
    rm -rf "$S/ico/0.01/phi" "$S/ico/0.01/uniform"
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$S/ico/system/controlDict"
    # A graded, skewed 6x5x4 box (volume-weighted cell merges) with
    # nonuniform T (fixedValue list on walls) and U.
    mkdir -p "$S/box/system" "$S/box/constant" "$S/box/0"
    cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/box/system/"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0)(1 0 0)(1 1.1 0)(0 1 0)(0 0 1)(1 0 1)(1 1 1.2)(0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (2 0.7 1.5));
boundary (
 walls { type wall; faces ((0 4 7 3)(2 6 5 1)(1 5 4 0)(3 7 6 2)); }
 ends { type patch; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    python3 - "$S/box" <<'EOF'
import math, re, sys
d = sys.argv[1]
nc = 120
nw = int(re.search(r'walls\s*\{[^}]*nFaces\s+(\d+)', open(d + '/constant/polyMesh/boundary').read()).group(1))
def hdr(cls, name):
    return 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' % (cls, name)
T = hdr('volScalarField', 'T') + 'dimensions [0 0 0 1 0 0 0];\ninternalField nonuniform List<scalar> %d(%s);\n' % (
    nc, ' '.join('%.6g' % (300 + math.sin(i * 0.7) * 10) for i in range(nc)))
T += 'boundaryField\n{\n walls { type fixedValue; value nonuniform List<scalar> %d(%s); }\n ends { type zeroGradient; }\n}\n' % (
    nw, ' '.join('%.6g' % (310 + math.cos(i * 1.3)) for i in range(nw)))
open(d + '/0/T', 'w').write(T)
U = hdr('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d(%s);\n' % (
    nc, ' '.join('(%.6g %.6g 0)' % (math.cos(i), i * 0.01) for i in range(nc)))
U += 'boundaryField\n{\n walls { type noSlip; }\n ends { type fixedValue; value uniform (0.3 0 0); }\n}\n'
open(d + '/0/U', 'w').write(U)
EOF
    cp -r "$S/box" "$S/boxBin"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/boxBin/system/controlDict"
    rfset() {  # new-case base topoSet-actions
        cp -r "$S/$2" "$S/$1"
        cat >"$S/$1/system/topoSetDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( $3 );
EOF
        (cd "$S/$1" && topoSet >/dev/null 2>&1)
    }
    B='{ name fs; type faceSet; action new; source boxToFace; box'
    SUB='{ name fs; type faceSet; action subset; source boxToFace; box'
    rfset line cav "$B (0.049 0.02 -1) (0.051 0.07 1); }"
    rfset cross ico "$B (0.049 0.02 -1) (0.051 0.07 1); } $SUB (-1 -1 0.004) (1 1 0.006); }
        { name fs; type faceSet; action add; source boxToFace; box (0.02 0.049 0.004) (0.08 0.051 0.006); }"
    rfset corner ico "$B (0.001 0.001 0.004) (0.012 0.012 0.006); }"
    rfset topWall ico "$B (0.02 0.08 0.004) (0.06 0.0999 0.006); }"
    rfset boundaryFace cav "$B (0.001 0.001 -1) (0.012 0.012 1); }"
    rfset boxInner box "$B (0.3 0.2 0.2) (0.7 0.6 0.6); }"
    rfset boxWall box "$B (-0.1 0.2 0.2) (0.7 0.6 0.6); } $SUB (0.001 -1 -1) (2 2 2); }"
    rfset boxEnds box "$B (0.3 0.2 -0.1) (0.7 0.6 0.6); } $SUB (-1 -1 0.001) (2 2 2); }"
    rfset boxBinary boxBin "$B (-0.1 0.2 0.2) (0.7 0.6 0.6); } $SUB (0.001 -1 -1) (2 2 2); }"
    # Control: VelaCFD's copy has one T value changed.
    cp -r "$S/boxWall" "$S/boxWallChanged"
    sed -i 's/List<scalar> 120(300 /List<scalar> 120(300.001 /' "$S/boxWallChanged/0/T"
    rfc() {  # name case vela-case expect(pass|fail) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0 orc=0
        (cd "$S/vela/$n" && "$BUILD/vela" removeFaces fs "$@" >../$n.log 2>&1) || rc=$?
        { (cd "$S/of/$n" && removeFaces fs "$@" >../$n.log 2>&1); } 2>/dev/null || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   removeFaces_$n (both stop: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL removeFaces_$n: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        [ $orc = 0 ] || { echo "FAIL removeFaces_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused removeFaces_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL removeFaces_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   removeFaces_$n (must-fail control failed as it should)"
            else echo "FAIL removeFaces_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   removeFaces_$n"
        else echo "$res" | head -5; echo "FAIL removeFaces_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    rfc line line line pass
    rfc lineOverwrite line line pass -overwrite
    rfc cross cross cross pass
    rfc corner corner corner pass
    rfc boxInner boxInner boxInner pass
    rfc boxWall boxWall boxWall pass
    rfc boxEnds boxEnds boxEnds pass -overwrite
    rfc boxBinary boxBinary boxBinary pass
    # A 2-D wall face would keep two points; a boundary face in the set.
    rfc topWall topWall topWall fail
    rfc boundaryFace boundaryFace boundaryFace fail
    rfc control boxWall boxWallChanged pass
    rm -rf "${S:?}"
fi

if selected attachMesh; then
    S=$WORK/attach-mesh-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Inputs are OpenFOAM splitMesh outputs: cavity with empty master/slave
    # patches before frontAndBack, and a 6x5x4 box.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    (cd "$S/cav" && blockMesh >/dev/null 2>&1)
    python3 - "$S/cav/constant/polyMesh/boundary" <<'EOF'
import re, sys
fn = sys.argv[1]
s = open(fn).read()
start = re.search(r'frontAndBack\s*\{[^}]*startFace\s+(\d+);', s).group(1)
add = ''.join('    %s\n    {\n        type patch;\n        nFaces 0;\n        startFace %s;\n    }\n' % (n, start)
              for n in ('master', 'slave'))
s = re.sub(r'\n(\d+)\n\(', lambda m: '\n%d\n(' % (int(m.group(1)) + 2), s, count=1)
s = s.replace('    frontAndBack\n', add + '    frontAndBack\n', 1)
open(fn, 'w').write(s)
EOF
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$S/cav/system/controlDict"
    mkdir -p "$S/box/system" "$S/box/constant"
    cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/box/system/"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0)(1 0 0)(1 1 0)(0 1 0)(0 0 1)(1 0 1)(1 1 1)(0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (1 1 1));
boundary (
 walls { type wall; faces ((0 4 7 3)(2 6 5 1)(1 5 4 0)(3 7 6 2)); }
 master { type patch; faces (); }
 slave { type patch; faces (); }
 ends { type patch; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    cp -r "$S/cav" "$S/cavBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/cavBinary/system/controlDict"
    amsplit() {  # new-case base splitMesh-args topoSet-actions
        cp -r "$S/$2" "$S/$1"
        cat >"$S/$1/system/topoSetDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( $4 );
EOF
        (cd "$S/$1" && topoSet >/dev/null 2>&1 && splitMesh fs master slave $3 >/dev/null 2>&1)
    }
    B='{ name fs; type faceSet; action new; source boxToFace; box'
    amsplit full cav "" "$B (0.049 -1 -1) (0.051 1 1); }"
    amsplit partial cav "" "$B (0.049 0.02 -1) (0.051 0.07 1); }"
    amsplit binary cavBinary "" "$B (0.049 -1 -1) (0.051 1 1); }"
    amsplit boxFull box "" "$B (0.49 -1 -1) (0.51 2 2); }"
    amsplit boxSmall box "" "$B (0.15 0.15 0.2) (0.18 0.65 0.6); }"
    # splitMesh -overwrite writes meshModifiers to 0/polyMesh: move it to
    # constant so that attachMesh finds it with the mesh.
    amsplit constantMesh cav -overwrite "$B (0.049 -1 -1) (0.051 1 1); }"
    mv "$S/constantMesh/0/polyMesh/meshModifiers" "$S/constantMesh/constant/polyMesh/"
    rm -r "$S/constantMesh/0/polyMesh"
    cp -r "$S/full" "$S/manual"
    sed -i 's/manualTrigger   false/manualTrigger   true/' "$S/manual/0.005/polyMesh/meshModifiers"
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/full" "$S/fullChanged"
    sed -i '0,/^(0.05 0.05 0)$/{/^(0.05 0.05 0)$/s//(0.05 0.05 0.0001)/}' "$S/fullChanged/0.005/polyMesh/points"
    amc() {  # name case vela-case expect(pass|fail) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0 orc=0
        (cd "$S/vela/$n" && "$BUILD/vela" attachMesh "$@" >../$n.log 2>&1) || rc=$?
        { (cd "$S/of/$n" && attachMesh "$@" >../$n.log 2>&1); } 2>/dev/null || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   attachMesh_$n (both stop: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL attachMesh_$n: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        [ $orc = 0 ] || { echo "FAIL attachMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused attachMesh_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL attachMesh_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   attachMesh_$n (must-fail control failed as it should)"
            else echo "FAIL attachMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   attachMesh_$n"
        else echo "$res" | head -5; echo "FAIL attachMesh_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    amc full full full pass
    amc fullOverwrite full full pass -overwrite
    amc boxFull boxFull boxFull pass
    amc boxSmall boxSmall boxSmall pass
    amc constantMesh constantMesh constantMesh pass
    amc manual manual manual pass
    amc noModifiers cav cav pass
    # Patch faces not in the same order: OpenFOAM's point matching is
    # garbage and it aborts; v1912 cannot read its own binary meshModifiers.
    amc partial partial partial fail
    amc binary binary binary fail
    amc control full fullChanged pass
    rm -rf "${S:?}"
fi

if selected splitMesh; then
    S=$WORK/split-mesh-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # cavity with empty master/slave patches before frontAndBack.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    (cd "$S/cav" && blockMesh >/dev/null 2>&1)
    python3 - "$S/cav/constant/polyMesh/boundary" <<'EOF'
import re, sys
fn = sys.argv[1]
s = open(fn).read()
start = re.search(r'frontAndBack\s*\{[^}]*startFace\s+(\d+);', s).group(1)
add = ''.join('    %s\n    {\n        type patch;\n        nFaces 0;\n        startFace %s;\n    }\n' % (n, start)
              for n in ('master', 'slave'))
s = re.sub(r'\n(\d+)\n\(', lambda m: '\n%d\n(' % (int(m.group(1)) + 2), s, count=1)
s = s.replace('    frontAndBack\n', add + '    frontAndBack\n', 1)
open(fn, 'w').write(s)
EOF
    # A 6x5x4 box with walls and two empty patches (3-D: interior points).
    mkdir -p "$S/box/system" "$S/box/constant"
    cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/box/system/"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0)(1 0 0)(1 1 0)(0 1 0)(0 0 1)(1 0 1)(1 1 1)(0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (1 1 1));
boundary (
 walls { type wall; faces ((0 4 7 3)(2 6 5 1)(1 5 4 0)(3 7 6 2)); }
 master { type patch; faces (); }
 slave { type patch; faces (); }
 ends { type patch; faces ((0 3 2 1)(4 5 6 7)); }
);
EOF
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    cp -r "$S/cav" "$S/cavBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/cavBinary/system/controlDict"
    smset() {  # new-case base topoSet-actions
        cp -r "$S/$2" "$S/$1"
        cat >"$S/$1/system/topoSetDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( $3 );
EOF
        (cd "$S/$1" && topoSet >/dev/null 2>&1)
    }
    B='{ name fs; type faceSet; action new; source boxToFace; box'
    A='{ name fs; type faceSet; action add; source boxToFace; box'
    smset partial cav "$B (0.049 0.02 -1) (0.051 0.07 1); }"
    smset full cav "$B (0.049 -1 -1) (0.051 1 1); }"
    smset wall cav "$B (0.049 -1 -1) (0.051 0.05 1); }"
    smset L cav "$B (0.049 0.02 -1) (0.051 0.07 1); } $A (0.05 0.069 -1) (0.08 0.071 1); }"
    smset binary cavBinary "$B (0.029 -1 -1) (0.031 0.05 1); }"
    smset boundaryFace cav "$B (0.049 0.02 -1) (0.051 0.07 1); } $A (0.04 0.0995 -1) (0.06 0.1005 1); }"
    smset zoned cav "$B (0.049 0.02 -1) (0.051 0.07 1); } { name fz; type faceZoneSet; action new; source setToFaceZone; faceSet fs; }"
    smset box3 box "$B (0.49 0.15 0.2) (0.51 0.65 1.1); }"
    # Two faces whose points all lie on fence edges: identical baffles.
    smset boxSmall box "$B (0.15 0.15 0.2) (0.18 0.65 0.6); }"
    # Corners: zone faces of corner cells are re-attached (baffle faces).
    smset boxL box "$B (0.3 0.39 0.2) (0.51 0.41 0.8); } $A (0.49 0.15 0.2) (0.51 0.65 1.1); }"
    smset boxT box "$B (0.49 -1 -1) (0.51 0.65 0.8); } $A (0.1 0.39 -1) (0.51 0.41 0.8); }"
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/partial" "$S/partialChanged"
    sed -i '0,/^(0.05 0.05 0)$/{/^(0.05 0.05 0)$/s//(0.05 0.05 0.0001)/}' "$S/partialChanged/constant/polyMesh/points"
    smc() {  # name case vela-case expect(pass|refuse|fail) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0 orc=0
        (cd "$S/vela/$n" && "$BUILD/vela" splitMesh fs master slave "$@" >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   splitMesh_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL splitMesh_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        (cd "$S/of/$n" && splitMesh fs master slave "$@" >../$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   splitMesh_$n (both stop: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL splitMesh_$n: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        [ $orc = 0 ] || { echo "FAIL splitMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused splitMesh_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL splitMesh_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   splitMesh_$n (must-fail control failed as it should)"
            else echo "FAIL splitMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   splitMesh_$n"
        else echo "$res" | head -5; echo "FAIL splitMesh_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    smc partial partial partial pass
    smc partialOverwrite partial partial pass -overwrite
    smc full full full pass
    smc wall wall wall pass
    smc L L L pass
    smc binary binary binary pass
    smc box3 box3 box3 pass
    smc boxSmall boxSmall boxSmall pass
    smc boxL boxL boxL pass
    smc boxT boxT boxT pass -overwrite
    smc boundaryFace boundaryFace boundaryFace fail
    smc zoned zoned zoned refuse
    smc control partial partialChanged pass
    rm -rf "${S:?}"
fi

if selected surfaceSplitByTopology; then
    S=$WORK/sbt-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    R=$TUT/mesh/foamyHexMesh/mixerVessel/constant/triSurface/rawSurfaces
    # A cube with a fin (baffle) on one edge, and a second box on the fin.
    printf 'v 0 0 0\nv 1 0 0\nv 1 1 0\nv 0 1 0\nv 0 0 1\nv 1 0 1\nv 1 1 1\nv 0 1 1\nv 2 0 0\nv 2 1 0\nv 2 0 1\nv 2 1 1\ng cube\nf 1 3 2\nf 1 4 3\nf 5 6 7\nf 5 7 8\nf 1 2 6\nf 1 6 5\nf 2 3 7\nf 2 7 6\nf 3 4 8\nf 3 8 7\nf 4 1 5\nf 4 5 8\ng fin\nf 2 9 10\nf 2 10 3\ng cube2\nf 9 10 12\nf 9 12 11\n' >"$S/fin.obj"
    sbt() {  # name input output
        local n=$1 in=$2 out=$3
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"; mkdir -p "$S/of_$n" "$S/vela_$n"
        cp "$in" "$S/of_$n/"; cp "$in" "$S/vela_$n/"
        local b; b=$(basename "$in")
        (cd "$S/of_$n" && surfaceSplitByTopology "$b" "$out" >log 2>&1) || { echo "FAIL surfaceSplitByTopology_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela_$n" && "$BUILD/vela" surfaceSplitByTopology "$b" "$out" >log 2>&1) ||
            { echo "FAIL surfaceSplitByTopology_$n: vela failed"; fail=1; return; }
        local ok=1 f
        diff <(sed -n '/^Reading/,$p' "$S/of_$n/log") "$S/vela_$n/log" >/dev/null || ok=0
        [ "$(ls "$S/of_$n")" = "$(ls "$S/vela_$n")" ] || ok=0
        for f in $(ls "$S/of_$n"); do
            [ "$f" = log ] && continue
            # Legacy VTK headers carry the write time to the second
            # ("surface written <date>T<time>"), so mask the time itself.
            cmp -s <(grep -av '^# Wavefront\|^o ' "$S/of_$n/$f" | sed -E 's/^(surface written ).*/\1<time>/') \
                   <(grep -av '^# Wavefront\|^o ' "$S/vela_$n/$f" | sed -E 's/^(surface written ).*/\1<time>/') || ok=0
        done
        if [ $ok = 1 ]; then echo "ok   surfaceSplitByTopology_$n ($(($(ls "$S/of_$n" | wc -l) - 2)) files)"
        else echo "FAIL surfaceSplitByTopology_$n differs"; fail=1; fi
    }
    [ -f "$R/stirrer.stl" ] && sbt stirrer "$R/stirrer.stl" stirrer.stl   # the mixerVessel call
    [ -f "$R/baffles.stl" ] && sbt baffles "$R/baffles.stl" b.vtk
    [ -f "$R/vessel.stl" ] && sbt vessel "$R/vessel.stl" v.obj
    sbt fin "$S/fin.obj" out.obj
    sbt finStl "$S/fin.obj" out.stl
    # Must-fail control: VelaCFD splits the surface with a cube face missing.
    grep -v '^f 1 3 2$' "$S/fin.obj" >"$S/ctl.obj"
    (cd "$S" && surfaceSplitByTopology fin.obj a.obj >/dev/null 2>&1 && "$BUILD/vela" surfaceSplitByTopology ctl.obj b.obj >/dev/null 2>&1)
    if ! cmp -s <(grep -v '^# Wavefront\|^o ' "$S/a.obj") <(grep -v '^# Wavefront\|^o ' "$S/b.obj"); then
        echo "ok   surfaceSplitByTopology_control (must-fail control failed as it should)"
    else echo "FAIL surfaceSplitByTopology_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi
if selected surfaceLambdaMuSmooth; then
    S=$WORK/lms-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    R=$TUT/mesh/foamyHexMesh/mixerVessel/constant/triSurface/rawSurfaces
    G=$TUT/mesh/snappyHexMesh
    lms() {  # name input output [args...]
        local n=$1 in=$2 out=$3
        shift 3
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"; mkdir -p "$S/of_$n" "$S/vela_$n"
        cp "$S"/*.eMesh "$S/of_$n/" 2>/dev/null; cp "$S"/*.eMesh "$S/vela_$n/" 2>/dev/null
        (cd "$S/of_$n" && surfaceLambdaMuSmooth "$in" "$@" "$out" >log 2>&1) || { echo "FAIL surfaceLambdaMuSmooth_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela_$n" && "$BUILD/vela" surfaceLambdaMuSmooth "$in" "$@" "$out" >log 2>&1) ||
            { echo "FAIL surfaceLambdaMuSmooth_$n: vela failed"; fail=1; return; }
        local ok=1
        diff <(sed -n '/^lambda/,$p' "$S/of_$n/log") "$S/vela_$n/log" >/dev/null || ok=0
        cmp -s <(grep -av '^# Wavefront' "$S/of_$n/$out") <(grep -av '^# Wavefront' "$S/vela_$n/$out") || ok=0
        if [ $ok = 1 ]; then echo "ok   surfaceLambdaMuSmooth_$n"
        else echo "FAIL surfaceLambdaMuSmooth_$n differs"; fail=1; fi
    }
    if [ -f "$R/stirrer.stl" ]; then
        # Feature points: every 3rd surface point, every other one moved by
        # 0.005 (inside the 0.1 match distance), plus one far point.
        "$BUILD/vela" surfaceConvert "$R/stirrer.stl" "$S/st.obj" >/dev/null
        python3 - "$S" <<'PY'
import sys
d = sys.argv[1]
pts = [l.split()[1:4] for l in open(d + "/st.obj") if l.startswith("v ")]
out = []
for i, p in enumerate(pts[::3]):
    q = [float(c) + (0.005 if i % 2 else 0.0) for c in p]
    out.append(q)
out.append([5.0, 5.0, 5.0])
with open(d + "/feat.eMesh", "w") as f:
    f.write("FoamFile\n{\n    version 2.0;\n    format ascii;\n    class edgeMesh;\n    object feat;\n}\n\n")
    f.write("%d\n(\n" % len(out) + "".join("(%.17g %.17g %.17g)\n" % tuple(q) for q in out) + ")\n\n")
    f.write("%d\n(\n" % (len(out) - 1) + "".join("(%d %d)\n" % (i, i + 1) for i in range(len(out) - 1)) + ")\n")
PY
        lms laplace "$R/stirrer.stl" a.obj 0.5 0 3
        lms taubin "$R/stirrer.stl" a.obj 0.33 0.34 10
        lms feature "$R/stirrer.stl" a.stl 0.5 0.52 4 -featureFile feat.eMesh
    fi
    [ -f "$R/vessel.stl" ] && lms vesselStl "$R/vessel.stl" v.stl 0.6 0.62 5
    [ -f "$R/baffles.stl" ] && lms zeroIter "$R/baffles.stl" b.stl 0.5 0.1 0
    [ -f "$G/gap_detection/constant/triSurface/mech_test.obj" ] &&
        lms mechObj "$G/gap_detection/constant/triSurface/mech_test.obj" m.obj 0.5 0.53 4
    [ -f "$G/motorBike_leakDetection/constant/triSurface/bag_open.obj" ] &&
        lms polygons "$G/motorBike_leakDetection/constant/triSurface/bag_open.obj" p.stl 1 1 2
    # Must-fail control: VelaCFD smooths once more than OpenFOAM.
    if [ -f "$R/stirrer.stl" ]; then
        (cd "$S" && surfaceLambdaMuSmooth "$R/stirrer.stl" 0.5 0 3 a.obj >/dev/null 2>&1 &&
            "$BUILD/vela" surfaceLambdaMuSmooth "$R/stirrer.stl" 0.5 0 4 b.obj >/dev/null 2>&1)
        if ! cmp -s <(grep -v '^# Wavefront\|^o ' "$S/a.obj") <(grep -v '^# Wavefront\|^o ' "$S/b.obj"); then
            echo "ok   surfaceLambdaMuSmooth_control (must-fail control failed as it should)"
        else echo "FAIL surfaceLambdaMuSmooth_control: must-fail control passed"; fail=1; fi
    fi
    rm -rf "${S:?}"
fi
if selected autoPatch; then
    S=$WORK/ap-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Base meshes (no fields): cavity, pitzDaily and the curved blockMesh
    # tutorials sphere and pipe; boxTurb16 (cyclics, emptied into auto
    # patches) and pipeCyclic (cyclicAMI).
    for c in incompressible/icoFoam/cavity/cavity incompressible/simpleFoam/pitzDaily mesh/blockMesh/sphere \
        mesh/blockMesh/pipe DNS/dnsFoam/boxTurb16 incompressible/simpleFoam/pipeCyclic; do
        b=$(basename "$c")
        [ -d "$TUT/$c" ] || continue
        cp -r "$TUT/$c" "$S/$b" && rm -rf "$S/$b/0"
        (cd "$S/$b" && blockMesh >/dev/null 2>&1)
    done
    # pitzDaily with patches named auto0/auto1 and a faceZone with boundary
    # faces; pitzDaily in binary.
    if [ -d "$S/pitzDaily" ]; then
        cp -r "$S/pitzDaily" "$S/named"
        sed -i 's/^    inlet$/    auto1/; s/^    outlet$/    auto0/' "$S/named/constant/polyMesh/boundary"
        printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       regIOobject;\n    location    "constant/polyMesh";\n    object      faceZones;\n}\n\n1\n(\nfz1\n{\n    type faceZone;\nfaceLabels      List<label> 6(5 17 24173 24210 24270 36670);\nflipMap         List<bool> 6(0 1 0 1 0 1);\n}\n)\n' \
            >"$S/named/constant/polyMesh/faceZones"
        cp -r "$S/pitzDaily" "$S/binary"
        (cd "$S/binary" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null &&
            foamFormatConvert -constant >/dev/null 2>&1)
    fi
    ap() {  # name base expect(pass|control) args...
        local n=$1 b=$2 expect=$3
        shift 3
        [ -d "$S/$b" ] || return 0
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$b" "$S/$n.of" && cp -r "$S/$b" "$S/$n.vela"
        local vargs=("$@")
        [ "$expect" = control ] && vargs=(45)
        (cd "$S/$n.of" && autoPatch "$@" >log.autoPatch 2>&1) || { echo "FAIL autoPatch_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" autoPatch "${vargs[@]}" >log.autoPatch 2>&1) ||
            { echo "FAIL autoPatch_$n: vela failed"; tail -3 "$S/$n.vela/log.autoPatch"; fail=1; return; }
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/$n.of/log.autoPatch" | grep -v '^Mesh read in') \
            <(grep -v '^Mesh read in' "$S/$n.vela/log.autoPatch") >/dev/null || ok=0
        python3 "$HERE/compare_trees.py" "$S/$n.of" "$S/$n.vela" log.autoPatch >/dev/null || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   autoPatch_$n (must-fail control failed as it should)"
            else echo "FAIL autoPatch_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   autoPatch_$n ($(grep -c '^Assigned' "$S/$n.vela/log.autoPatch") patches)"
        else echo "FAIL autoPatch_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
    }
    ap cavity45 cavity pass 45
    ap cavity90 cavity pass 90
    ap cavityAll cavity pass 0
    ap cavityOverwrite cavity pass -overwrite 30
    ap pitzDaily10 pitzDaily pass 10
    ap pitzDaily180 pitzDaily pass 180
    ap sphere5 sphere pass 5
    ap sphere45 sphere pass 45
    ap pipe20 pipe pass 20
    ap named named pass 30
    ap binary binary pass 30
    ap cyclic boxTurb16 pass 45
    ap cyclicAMI pipeCyclic pass 45
    # Must-fail control: VelaCFD splits pitzDaily at 45 degrees, OpenFOAM at 10.
    ap control pitzDaily control 10
    rm -rf "${S:?}"
fi
if selected objToVTK; then
    S=$WORK/o2v-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    G=$TUT/mesh/snappyHexMesh
    printf '# comment\nv 0 0 0\nv 1 0 0\nv 1 1 0.123456789\nv -1.5e-3 2 3\nl 1 2\nl 2 3 4 1\n' >"$S/lines.obj"
    printf 'v 0 0 0\nv 1 0 0\nv 1 1 0\nvn 0 0 1\nvn 0.333333333 0.2 1e-7\ng grp\nf 1/1/1 2/2/2 3/3/3\no x\nf 1 3 2\n# end\n' >"$S/faces.obj"
    python3 - "$S/random.obj" <<'PY'
import random, sys
random.seed(1)
with open(sys.argv[1], "w") as f:
    for i in range(57):
        f.write("v %r %r %r\n" % (random.uniform(-10, 10), random.uniform(-1, 1), random.random() * 1e-5))
    for i in range(20):
        f.write("l %d %d %d\n" % (random.randint(1, 57), random.randint(1, 57), random.randint(1, 57)))
    f.write("l 3  4   5\n")
PY
    o2v() {  # name input
        local n=$1 in=$2
        [ -f "$in" ] || [ -f "$S/$in" ] || return 0
        (cd "$S" && objToVTK "$in" "of_$n.vtk" >"of_$n.log" 2>&1) || { echo "FAIL objToVTK_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S" && "$BUILD/vela" objToVTK "$in" "vela_$n.vtk" >"vela_$n.log" 2>&1) ||
            { echo "FAIL objToVTK_$n: vela failed"; fail=1; return; }
        if cmp -s "$S/of_$n.vtk" "$S/vela_$n.vtk" && diff <(sed -n '/^Processing/,$p' "$S/of_$n.log") "$S/vela_$n.log" >/dev/null
        then echo "ok   objToVTK_$n"
        else echo "FAIL objToVTK_$n differs"; fail=1; fi
    }
    o2v lines lines.obj
    o2v faces faces.obj
    o2v random random.obj
    o2v naca "$G/aerofoilNACA0012_directionalRefinement/constant/triSurface/NACA0012.obj"
    o2v bag "$G/motorBike_leakDetection/constant/triSurface/bag_open.obj"
    # Must-fail control: VelaCFD converts a file with one coordinate changed.
    sed 's/^v 1 1 0.123456789$/v 1 1 0.2/' "$S/lines.obj" >"$S/ctl.obj"
    (cd "$S" && "$BUILD/vela" objToVTK ctl.obj vela_ctl.vtk >/dev/null 2>&1)
    if ! cmp -s <(tail -n +3 "$S/of_lines.vtk") <(tail -n +3 "$S/vela_ctl.vtk"); then
        echo "ok   objToVTK_control (must-fail control failed as it should)"
    else echo "FAIL objToVTK_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi
if selected surfaceMeshConvert; then
    S=$WORK/smc-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity/system" "$S/"   # OpenFOAM's needs a controlDict
    R=$TUT/mesh/foamyHexMesh/mixerVessel/constant/triSurface/rawSurfaces
    L=$TUT/mesh/snappyHexMesh/motorBike_leakDetection/constant/triSurface
    # Polygons (a concave pentagon), zones out of order.
    printf 'v 0 0 0\nv 2 0 0\nv 2 2 0\nv 1 0.5 0\nv 0 2 0\nv 3 0 0\nv 3 1 0.2\nv 4 1 0\nv 4 0 0.1\ng a\nf 1 2 3 4 5\ng b\nf 2 6 7 3\nf 6 9 8 7\ng a\nf 1 2 6\n' >"$S/poly.obj"
    smc() {  # name output input [args...]
        local n=$1 out=$2 in=$3
        shift 3
        [ -f "$in" ] || [ -f "$S/$in" ] || return 0
        (cd "$S" && surfaceMeshConvert "$in" "of_$out" "$@" >"of_$n.log" 2>&1) ||
            { echo "FAIL surfaceMeshConvert_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S" && "$BUILD/vela" surfaceMeshConvert "$in" "vela_$out" "$@" >"vela_$n.log" 2>&1) ||
            { echo "FAIL surfaceMeshConvert_$n: vela failed"; fail=1; return; }
        if cmp -s <(grep -av '^# Wavefront\|^o ' "$S/of_$out") <(grep -av '^# Wavefront\|^o ' "$S/vela_$out") &&
            diff <(sed -n '/^\/\/ \*/,$p' "$S/of_$n.log" | tail -n +2 | sed 's/"of_/"X/') \
                <(sed 's/"vela_/"X/' "$S/vela_$n.log") >/dev/null
        then echo "ok   surfaceMeshConvert_$n"
        else echo "FAIL surfaceMeshConvert_$n differs"; fail=1; fi
        rm -f "$S/of_$out" "$S/vela_$out"
    }
    smc polyTri a.obj poly.obj -tri
    smc polyStl a.stl poly.obj
    smc polyScale a.obj poly.obj -scaleIn 2 -scaleOut 0.3
    smc bagTri b.stl "$L/bag_open.obj" -scaleIn 2 -scaleOut 0.5 -tri
    smc bagObj b.obj "$L/bag_open.obj" -tri
    smc stirrer s.obj "$R/stirrer.stl" -scaleIn 1
    smc vessel s.stl "$R/vessel.stl" -scaleOut -1
    smc motorBike m.obj "$L/motorBike-wo-visor.obj" -tri
    # Must-fail control: VelaCFD scales by 2.001 instead of 2.
    (cd "$S" && surfaceMeshConvert poly.obj ca.obj -scaleIn 2 >/dev/null 2>&1 &&
        "$BUILD/vela" surfaceMeshConvert poly.obj cb.obj -scaleIn 2.001 >/dev/null 2>&1)
    if ! cmp -s <(grep -v '^# Wavefront\|^o ' "$S/ca.obj") <(grep -v '^# Wavefront\|^o ' "$S/cb.obj"); then
        echo "ok   surfaceMeshConvert_control (must-fail control failed as it should)"
    else echo "FAIL surfaceMeshConvert_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi
if selected surfaceFeatureConvert; then
    S=$WORK/sfc-cases
    rm -rf "${S:?}" && mkdir -p "$S/of" "$S/vela"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity/system" "$S/"   # OpenFOAM's needs a controlDict
    F=$TUT/mesh/snappyHexMesh/iglooWithFridges/constant/triSurface/fridgeA.eMesh
    # OBJ edges: an unused point, an "f" with two vertices (an edge) and
    # one with three (ignored), a continued line, comments, "vt".
    printf 'v 0 0 0\nv 1 0 0\nv 1 1 0\nv 5 5 5\nv 0 1 0.5\nl 1 2 3\nf 3 5\nf 1 2 3\n' >"$S/small.obj"
    python3 - "$S/big.obj" <<'PY'
import random, sys
random.seed(2)
with open(sys.argv[1], "w") as f:
    for i in range(40):
        f.write("v %r %r %r\n" % (random.uniform(-3, 3), random.uniform(-1, 1), random.random()))
    f.write("# c\n\nl 1 2 3 4 \\\n 5 6\n")
    for i in range(15):
        f.write("l %d %d\n" % (random.randint(1, 30), random.randint(1, 30)))
    f.write("f 7/1 9/2\nf 1 2 3\nvt 0 1\n")
PY
    # The written files without their dates, "o" lines and header banner;
    # the location is the output directory (of/vela).
    sfc_norm() { sed -n '/^FoamFile/,$p;/^# vtk/,$p;/^# Wavefront/,$p' "$1" | grep -v 'note  \|written 20\|^o ' | sed 's#"of"#"X"#; s#"vela"#"X"#'; }
    sfc() {  # name output input [args...]
        local n=$1 out=$2 in=$3
        shift 3
        [ -f "$in" ] || [ -f "$S/$in" ] || return 0
        (cd "$S" && surfaceFeatureConvert "$in" "of/$out" "$@" >"of/$n.log" 2>&1) ||
            { echo "FAIL surfaceFeatureConvert_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S" && "$BUILD/vela" surfaceFeatureConvert "$in" "vela/$out" "$@" >"vela/$n.log" 2>&1) ||
            { echo "FAIL surfaceFeatureConvert_$n: vela failed"; fail=1; return; }
        if cmp -s <(sfc_norm "$S/of/$out") <(sfc_norm "$S/vela/$out") &&
            diff <(sed -n '/^\/\/ \*/,$p' "$S/of/$n.log" | tail -n +2 | sed 's#"of/#"X/#; s#"vela/#"X/#') \
                <(sed 's#"of/#"X/#; s#"vela/#"X/#' "$S/vela/$n.log") >/dev/null
        then echo "ok   surfaceFeatureConvert_$n"
        else echo "FAIL surfaceFeatureConvert_$n differs"; fail=1; fi
    }
    sfc smallEMesh a.eMesh small.obj -scale 2
    sfc smallObj a.obj small.obj -scale 1
    sfc smallVtk a.vtk small.obj -scale 0.5
    sfc bigEMesh b.eMesh big.obj
    sfc bigVtk b.vtk big.obj
    sfc bigObj b.obj big.obj -scale 3
    sfc fridge f.eMesh "$F"
    sfc fridgeObj f.obj "$F" -scale 10
    sfc reread e.eMesh of/b.eMesh
    sfc rereadObj e.obj of/a.eMesh -scale -1
    # Must-fail control: VelaCFD scales by 2.5 instead of 2.
    (cd "$S" && "$BUILD/vela" surfaceFeatureConvert small.obj vela/ctl.eMesh -scale 2.5 >/dev/null 2>&1)
    if ! cmp -s <(sfc_norm "$S/of/a.eMesh") <(sfc_norm "$S/vela/ctl.eMesh" | sed 's/ctl.eMesh/a.eMesh/'); then
        echo "ok   surfaceFeatureConvert_control (must-fail control failed as it should)"
    else echo "FAIL surfaceFeatureConvert_control: must-fail control passed"; fail=1; fi
    rm -rf "${S:?}"
fi
if selected refinementLevel; then
    S=$WORK/rl-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # An 8x8 cavity refined (refineMesh, 2x2) in one corner ("once"), then
    # twice more in nested boxes ("nested": cells needing refinement for
    # 2:1); pitzDaily ascii and binary (many bins).
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/once" && rm -rf "$S/once/0"
    sed -i 's/(20 20 1)/(8 8 1)/' "$S/once/system/blockMeshDict"
    rl_refine() {  # dir box
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions ( { name c0; type cellSet; action new; source boxToCell; box %s; } );\n' "$2" >"$1/system/topoSetDict"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }\nset c0; coordinateSystem global; globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); } directions (tan1 tan2); useHexTopology no; geometricCut yes; writeMesh no;\n' >"$1/system/refineMeshDict"
        (cd "$1" && topoSet >/dev/null 2>&1 && refineMesh -overwrite >/dev/null 2>&1)
    }
    (cd "$S/once" && blockMesh >/dev/null 2>&1)
    rl_refine "$S/once" "(0 0 -1) (0.05 0.05 1)"
    cp -r "$S/once" "$S/nested"
    rl_refine "$S/nested" "(0.025 0.025 -1) (0.05 0.05 1)"
    rl_refine "$S/nested" "(0.04 0.04 -1) (0.05 0.05 1)"
    for d in once nested; do rm -rf "$S/$d/constant/polyMesh/sets" "$S/$d/0"; done
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily" && rm -rf "$S/pitzDaily/0"
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1)
    cp -r "$S/pitzDaily" "$S/binary"
    (cd "$S/binary" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null &&
        foamFormatConvert -constant >/dev/null 2>&1)
    rl() {  # name base [vela base for the control]
        local n=$1 b=$2 vb=${3:-$2}
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$b" "$S/$n.of" && cp -r "$S/$vb" "$S/$n.vela"
        (cd "$S/$n.of" && refinementLevel >log.refinementLevel 2>&1) || { echo "FAIL refinementLevel_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" refinementLevel >log.refinementLevel 2>&1) ||
            { echo "FAIL refinementLevel_$n: vela failed"; fail=1; return; }
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/$n.of/log.refinementLevel") "$S/$n.vela/log.refinementLevel" >/dev/null || ok=0
        python3 "$HERE/compare_trees.py" "$S/$n.of" "$S/$n.vela" log.refinementLevel >/dev/null || ok=0
        if [ "$b" != "$vb" ]; then
            if [ $ok = 0 ]; then echo "ok   refinementLevel_$n (must-fail control failed as it should)"
            else echo "FAIL refinementLevel_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   refinementLevel_$n ($(grep -c '^    .*cellSet vol' "$S/$n.vela/log.refinementLevel") bins)"
        else echo "FAIL refinementLevel_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
    }
    rl once once
    rl nested nested
    rl pitzDaily pitzDaily
    rl binary binary
    # Must-fail control: VelaCFD runs on the nested mesh, OpenFOAM on the other.
    rl control once nested
    rm -rf "${S:?}"
fi
if selected postProcess; then
    S=$WORK/pp-cases
    rm -rf "${S:?}" && mkdir -p "$S/shim"
    # OpenFOAM v1912 as packaged by Ubuntu 24.04 aborts reading function
    # objects (dictionary::digest); a fixed digest is preloaded.
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        >"$S/shim/digest.c"
    cc -shared -fPIC -O2 -o "$S/shim/libdigest.so" "$S/shim/digest.c"
    PP_PRELOAD="$S/shim/libdigest.so"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    # A function dictionary as a whole file and one inside a file of its name.
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object magP; }\ntype mag; libs ("libfieldFunctionObjects.so"); field p; executeControl writeTime; writeControl writeTime;\n' >"$S/cavity/system/magP"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object myMag; }\nmyMag { type magSqr; libs ("libfieldFunctionObjects.so"); field p; result sq; }\n' >"$S/cavity/system/myMag"
    cp -r "$TUT/DNS/dnsFoam/boxTurb16" "$S/boxTurb16"
    (cd "$S/boxTurb16" && blockMesh >/dev/null 2>&1 && boxTurb >/dev/null 2>&1 && dnsFoam >/dev/null 2>&1)
    cp -r "$TUT/compressible/sonicFoam/laminar/shockTube" "$S/shockTube"
    (cd "$S/shockTube" && cp -r 0.orig 0 && blockMesh >/dev/null 2>&1 && setFields >/dev/null 2>&1 &&
        LD_PRELOAD="$PP_PRELOAD" sonicFoam >/dev/null 2>&1)
    cp -r "$TUT/electromagnetics/mhdFoam/hartmann" "$S/hartmann"
    sed -i 's/^endTime .*/endTime 0.2;/; s/^writeInterval .*/writeInterval 20;/' "$S/hartmann/system/controlDict"
    (cd "$S/hartmann" && blockMesh >/dev/null 2>&1 && LD_PRELOAD="$PP_PRELOAD" mhdFoam >/dev/null 2>&1)
    # A copy of the cavity whose last velocity field is scaled (control).
    cp -r "$S/cavity" "$S/cavityScaled"
    python3 - "$S/cavityScaled/0.5/U" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('(') and len(l.split()) == 3)
x = lines[k][1:-1].split()
lines[k] = '(' + ' '.join(repr(float(v) * 1.001) for v in x) + ')'
open(p, 'w').write('\n'.join(lines))
PY
    pp() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$c" "$S/$n.of" && cp -r "$S/$vc" "$S/$n.vela"
        (cd "$S/$n.of" && LD_PRELOAD="$PP_PRELOAD" postProcess "$@" >log.postProcess 2>&1) ||
            { echo "FAIL postProcess_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" postProcess "$@" >log.postProcess 2>&1) ||
            { echo "FAIL postProcess_$n: vela failed:"; tail -3 "$S/$n.vela/log.postProcess"; fail=1; return; }
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/$n.of/log.postProcess") "$S/$n.vela/log.postProcess" >/dev/null || ok=0
        python3 "$HERE/compare_trees.py" "$S/$n.of" "$S/$n.vela" log.postProcess >/dev/null || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   postProcess_$n (must-fail control failed as it should)"
            else echo "FAIL postProcess_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   postProcess_$n"
        else echo "FAIL postProcess_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
    }
    pp fields cavity cavity -funcs '(enstrophy "mag(U)" "components(U)" vorticity Q "grad(p)" "grad(U)" "div(phi)" flowType lambVector "add(p,p)" "subtract(U,U)")' -time 0.3:0.5
    pp flux cavity cavity -funcs '(streamFunction CourantNo)' -noZero
    pp mesh cavity cavity -funcs '(writeCellCentres writeCellVolumes)' -latestTime
    pp minMax cavity cavity -funcs '(cellMax cellMin minMaxMagnitude minMaxComponents)' -time '0.1,0.5'
    pp systemDicts cavity cavity -funcs '(magP "myMag(U)")' -time 0.4:
    pp boxTurb16 boxTurb16 boxTurb16 -func enstrophy -time 9:
    pp shockTube shockTube shockTube -func sample -noZero
    pp hartmann hartmann hartmann -func sample
    # A single -time value selects the nearest time too; bad ranges are reported.
    pp nearest cavity cavity -func 'mag(U)' -time '0.32 0.45:0.5,abc,0.3:0.1'
    # Must-fail control: VelaCFD reads a velocity scaled by 1.001.
    pp control cavity cavityScaled -func 'mag(U)' -latestTime
    rm -rf "${S:?}"
fi
if selected foamRestoreFields; then
    S=$WORK/rf-cases
    rm -rf "${S:?}" && mkdir -p "$S/case"
    # Field files are only renamed, so any content will do.
    mk() { for f in "$@"; do printf 'field %s\n' "$f" >"$f"; done; }
    (cd "$S/case" && mkdir -p constant system 0 0.1 0.2 0.3 &&
        (cd 0 && mk U p UMean) &&
        (cd 0.1 && mk U p k omega nut phi UMean pMean kMean omegaMean nutMean p.orig T.orig \
            alpha.waterMean alpha.water Mean .hidMean wMean~ xMean.bak yMean.old && mk zMean.gz) &&
        (cd 0.2 && mk U p U.orig p.orig UMean qMean s1Mean s2Mean s3Mean s4Mean s5Mean s6Mean s7Mean s8Mean s9Mean &&
            mkdir dirMean) &&
        (cd 0.3 && mk U p) &&
        (cd constant && mk TMean T))
    cp -r "$S/case" "$S/proc"
    for d in processor0 processor1 processor2 processor10; do
        mkdir -p "$S/proc/$d/constant" && cp -r "$S/case/0.1" "$S/case/0.2" "$S/proc/$d/"
    done
    rm -f "$S/proc/processor1/0.2/qMean"
    # Control: the VelaCFD copy has one more Mean file.
    cp -r "$S/case" "$S/caseExtra" && printf 'field\n' >"$S/caseExtra/0.2/s10Mean"
    rf() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$c" "$S/$n.of" && cp -r "$S/$vc" "$S/$n.vela"
        # Exit codes are not compared: the Ubuntu v1912 binary exits 0 after
        # "... stopping", VelaCFD exits 1.
        (cd "$S/$n.of" && foamRestoreFields "$@" >../$n.of.log 2>&1) || true
        (cd "$S/$n.vela" && "$BUILD/vela" foamRestoreFields "$@" >../$n.vela.log 2>&1) || true
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/$n.of.log") "$S/$n.vela.log" >/dev/null || ok=0
        diff <(cd "$S/$n.of" && find . | sort) <(cd "$S/$n.vela" && find . | sort) >/dev/null || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamRestoreFields_$n (must-fail control failed as it should)"
            else echo "FAIL foamRestoreFields_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamRestoreFields_$n"
        else echo "FAIL foamRestoreFields_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" "$S/$n.of.log" "$S/$n.vela.log"
    }
    rf mean case case -method mean
    rf orig case case -method orig -verbose
    rf dryRun case case -method mean -dry-run -verbose
    rf named case case -method mean -verbose U s3 U nut missing
    rf withZero case case -method mean -withZero -time 0:0.15
    rf constant case case -method mean -constant -latestTime
    rf ranges case case -method orig -time '0.21;:0.05,abc 0.3:0.1'
    rf processor proc proc -method mean -processor -verbose
    rf processorDry proc proc -method mean -processor -dry-run -time 0.2
    rf badMethod case case -method average
    rf control case caseExtra -method mean -time 0.2
    rm -rf "${S:?}"
fi
if selected surfaceInertia; then
    S=$WORK/si-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    for g in flange blob bullet; do zcat "$TUT/resources/geometry/$g.stl.gz" >"$S/$g.stl"; done
    python3 - "$S" <<'PY'
import math, sys
d = sys.argv[1]
def box(l, R, off):
    P = [(x * l[0], y * l[1], z * l[2]) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    P = [tuple(sum(R[i][j] * p[j] for j in range(3)) + off[i] for i in range(3)) for p in P]
    F = [(0, 1, 3), (0, 3, 2), (4, 6, 7), (4, 7, 5), (0, 4, 5), (0, 5, 1),
         (2, 3, 7), (2, 7, 6), (0, 2, 6), (0, 6, 4), (1, 5, 7), (1, 7, 3)]
    return P, F
def stl(name, P, F, flip=False, shift=0.0):
    with open(f"{d}/{name}", "w") as f:
        f.write("solid s\n")
        for k, t in enumerate(F):
            if flip:
                t = (t[0], t[2], t[1])
            f.write(" facet normal 0 0 0\n  outer loop\n")
            for i in t:
                p = P[i]
                if k == 0 and i == t[0]:
                    p = (p[0] + shift, p[1], p[2])
                f.write("   vertex %.17g %.17g %.17g\n" % p)
            f.write("  endloop\n endfacet\n")
        f.write("endsolid s\n")
def obj(name, P, F):
    with open(f"{d}/{name}", "w") as f:
        for p in P:
            f.write("v %.17g %.17g %.17g\n" % p)
        for t in F:
            f.write("f %d %d %d\n" % (t[0] + 1, t[1] + 1, t[2] + 1))
a, b = 0.3, 0.5
Rz = [[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]]
Rx = [[1, 0, 0], [0, math.cos(b), -math.sin(b)], [0, math.sin(b), math.cos(b)]]
R = [[sum(Rz[i][k] * Rx[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
I = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
P, F = box((1, 2, 3), R, (0.5, -1, 2))
stl("rot.stl", P, F)
stl("rotInv.stl", P, F, flip=True)
stl("rotShifted.stl", P, F, shift=1e-6)
obj("rot.obj", P, F)
P, F = box((3, 1, 2), [[0, 0, 1], [1, 0, 0], [0, 1, 0]], (1, 1, 1))
stl("perm.stl", P, F)
P, F = box((1, 2, 3), I, (0, 0, 0))
obj("degen.obj", P, F + [(0, 0, 1)])
PY
    si() {  # name surface vela-surface args...
        local n=$1 f=$2 vf=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" && mkdir -p "$S/$n.of" "$S/$n.vela"
        (cd "$S/$n.of" && surfaceInertia "$@" "$S/$f" >log 2>&1) ||
            { echo "FAIL surfaceInertia_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" surfaceInertia "$@" "$S/$vf" >log 2>&1) ||
            { echo "FAIL surfaceInertia_$n: vela failed:"; tail -3 "$S/$n.vela/log"; fail=1; return; }
        local ok=1
        # The axes file name is printed; the control's differs only there.
        diff <(sed '1,/^\/\/ \* \* \*/d; s/ of ".*" to / of X to /' "$S/$n.of/log") \
            <(sed 's/ of ".*" to / of X to /' "$S/$n.vela/log") >/dev/null || ok=0
        cmp -s "$S/$n.of/axes.obj" "$S/$n.vela/axes.obj" || ok=0
        if [ "$f" != "$vf" ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceInertia_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceInertia_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   surfaceInertia_$n"
        else echo "FAIL surfaceInertia_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
    }
    si flange flange.stl flange.stl
    si flangeShell flange.stl flange.stl -shellProperties -density 7800
    si blob blob.stl blob.stl -shellProperties -density 2.5 -referencePoint '(1 2 3)'
    si bullet bullet.stl bullet.stl -referencePoint '(0 0 1)'
    si rotated rot.stl rot.stl
    si rotatedShell rot.stl rot.stl -shellProperties
    si insideOut rotInv.stl rotInv.stl -density 3
    si obj rot.obj rot.obj -referencePoint '(1 1 1)'
    si permuted perm.stl perm.stl
    si degenerate degen.obj degen.obj
    # Must-fail control: one vertex of VelaCFD's surface moved by 1e-6.
    si control rot.stl rotShifted.stl
    rm -rf "${S:?}"
fi
if selected surfaceCheck; then
    S=$WORK/sc-cases
    rm -rf "${S:?}" && mkdir -p "$S/in/sub"
    for g in flange blob; do zcat "$TUT/resources/geometry/$g.stl.gz" >"$S/in/$g.stl"; done
    cp "$TUT/resources/geometry/flange.stl.gz" "$S/in/flangeGz.stl.gz"
    python3 - "$S/in" <<'PY'
import sys
d = sys.argv[1]
def box(off):
    P = [(off[0] + x, off[1] + y, off[2] + z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    F = [(0, 1, 3), (0, 3, 2), (4, 6, 7), (4, 7, 5), (0, 4, 5), (0, 5, 1),
         (2, 3, 7), (2, 7, 6), (0, 2, 6), (0, 6, 4), (1, 5, 7), (1, 7, 3)]
    return P, F
def obj(name, P, F, groups=None):
    with open(f"{d}/{name}", "w") as f:
        for p in P:
            f.write("v %.17g %.17g %.17g\n" % p)
        cur = None
        for k, t in enumerate(F):
            if groups and groups[k] != cur:
                cur = groups[k]
                f.write("g %s\n" % cur)
            f.write("f %d %d %d\n" % (t[0] + 1, t[1] + 1, t[2] + 1))
P, F, G = [], [], []
for i in range(4):
    p, f = box((3 * i, 0, 0))
    n = len(P)
    P += p
    F += [(a + n, b + n, c + n) for a, b, c in f]
    G += ["g%d" % (i % 2)] * 12
obj("parts.obj", P, F, G)
obj("sub/parts.obj", P, F, G)
F2 = list(F)
for k in (0, 13):
    F2[k] = (F2[k][0], F2[k][2], F2[k][1])
obj("flipped.obj", P, F2, G)
p, f = box((0, 0, 0))
f2 = f + [(0, 0, k) for k in range(1, 8)] + [(1, 1, k) for k in (0, 2, 3, 4, 5, 6)]
f2 += [f[0], f[5], (f[6][1], f[6][0], f[6][2])]
obj("illegal.obj", p, f2)
for name, eps in (("close.obj", 1e-8), ("closeFar.obj", 1e-3)):
    obj(name, p + [(eps, 0, 0), (1 + eps, 1, 1)], f + [(0, 8, 1), (1, 8, 5)])
q, g = box((1, 1, 0))
remap = {8: 6, 9: 7}
F3 = f + [tuple(remap.get(v + 8, v + 8) for v in t) for t in g]
obj("nonmanifold.obj", p + q, F3)
PY
    sc() {  # name surface vela-surface args...
        local n=$1 f=$2 vf=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/in" "$S/$n.of" && cp -r "$S/in" "$S/$n.vela"
        [ "$f" = "$vf" ] || cp "$S/in/$vf" "$S/$n.vela/$f"
        (cd "$S/$n.of" && surfaceCheck "$@" "$f" >../$n.of.log 2>&1) ||
            { echo "FAIL surfaceCheck_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" surfaceCheck "$@" "$f" >../$n.vela.log 2>&1) ||
            { echo "FAIL surfaceCheck_$n: vela failed:"; tail -3 "$S/$n.vela.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/$n.of.log") "$S/$n.vela.log" >/dev/null || ok=0
        diff -r -I '^# Wavefront OBJ file written' "$S/$n.of" "$S/$n.vela" >/dev/null || ok=0
        if [ "$f" != "$vf" ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceCheck_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceCheck_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   surfaceCheck_$n"
        else echo "FAIL surfaceCheck_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" "$S/$n.of.log" "$S/$n.vela.log"
    }
    sc flange flange.stl flange.stl
    sc flangeGz flangeGz.stl.gz flangeGz.stl.gz
    sc blob blob.stl blob.stl -blockMesh
    sc parts parts.obj parts.obj
    sc partsLimited parts.obj parts.obj -outputThreshold 1
    sc partsNoFiles parts.obj parts.obj -outputThreshold 0
    sc subdirectory sub/parts.obj sub/parts.obj
    sc flipped flipped.obj flipped.obj
    sc illegal illegal.obj illegal.obj -outputThreshold 3
    sc close close.obj close.obj
    sc nonManifold nonmanifold.obj nonmanifold.obj
    sc splitNonManifold nonmanifold.obj nonmanifold.obj -splitNonManifold
    # Must-fail control: VelaCFD's nearby point is 1e-3 away instead of 1e-8.
    sc control close.obj closeFar.obj
    rm -rf "${S:?}"
fi
if selected foamFormatConvert; then
    S=$WORK/ffc-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    ffcFormat() {  # case format precision compression
        sed -i "s/^writeFormat .*/writeFormat $2;/; s/^writePrecision .*/writePrecision $3;/; s/^writeCompression .*/writeCompression $4;/" "$S/$1/system/controlDict"
    }
    for v in binary:binary:6:off gz:ascii:6:on p10:ascii:10:off bingz:binary:8:on; do
        IFS=: read -r n f p z <<<"$v"
        cp -r "$S/cavity" "$S/$n" && ffcFormat "$n" "$f" "$p" "$z"
    done
    # Binary files converted back to ascii (OpenFOAM converts the copy first).
    cp -r "$S/binary" "$S/back" && (cd "$S/back" && foamFormatConvert >/dev/null 2>&1) && ffcFormat back ascii 6 off
    # Zones from sets.
    cp -r "$S/cavity" "$S/zones" && rm -rf "$S/zones"/0.[1-5]
    cat >"$S/zones/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c1; type cellSet; action new; source boxToCell; sourceInfo { box (0 0 0) (0.05 0.05 1); } }
    { name f1; type faceSet; action new; source cellToFace; sourceInfo { set c1; option all; } }
    { name p1; type pointSet; action new; source cellToPoint; sourceInfo { set c1; option all; } }
    { name c2; type cellSet; action new; source boxToCell; sourceInfo { box (0.09 0.09 0) (0.1 0.1 1); } }
);
DICT
    (cd "$S/zones" && topoSet >/dev/null 2>&1 && setsToZones -noFlipMap >/dev/null 2>&1)
    cp -r "$S/zones" "$S/zonesBinary" && ffcFormat zonesBinary binary 6 off
    # A second region holding a copy of the mesh and fields.
    cp -r "$S/cavity" "$S/region" && mkdir -p "$S/region/constant/r1" "$S/region/0/r1"
    cp -r "$S/region/constant/polyMesh" "$S/region/constant/r1/" && cp "$S/region/0/U" "$S/region/0/p" "$S/region/0/r1/"
    # One cell: short and uniform lists, a $variable and a pattern key.
    mkdir -p "$S/one/system" "$S/one/0" "$S/one/constant"
    cp "$S/cavity/system/controlDict" "$S/cavity/system/fvSchemes" "$S/cavity/system/fvSolution" "$S/one/system/"
    cat >"$S/one/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (1 1 1) simpleGrading (1 1 1) );
boundary ( walls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7) ); } );
DICT
    cat >"$S/one/0/T" <<'DICT'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0];
Tval 300;
internalField uniform $Tval;
boundaryField { walls { type fixedValue; value nonuniform List<scalar> 6(1 2 3 4 5 6); } ".*" { type zeroGradient; } }
DICT
    (cd "$S/one" && blockMesh >/dev/null 2>&1)
    cp -r "$S/one" "$S/oneBinary" && ffcFormat oneBinary binary 6 off
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1)
    # Control: VelaCFD's copy has a different last velocity value.
    cp -r "$S/cavity" "$S/cavityChanged"
    python3 - "$S/cavityChanged/0.5/U" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
k = next(i for i, l in enumerate(lines) if l.startswith('(') and len(l.split()) == 3)
x = lines[k][1:-1].split()
lines[k] = '(' + ' '.join(repr(float(v) * 1.001) for v in x) + ')'
open(p, 'w').write('\n'.join(lines))
PY
    ffc() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$c" "$S/$n.of" && cp -r "$S/$vc" "$S/$n.vela"
        (cd "$S/$n.of" && foamFormatConvert "$@" >../$n.of.log 2>&1) ||
            { echo "FAIL foamFormatConvert_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" foamFormatConvert "$@" >../$n.vela.log 2>&1) ||
            { echo "FAIL foamFormatConvert_$n: vela failed:"; tail -3 "$S/$n.vela.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d; s|Reading ".*/system/controlDict"|Reading "controlDict"|' "$S/$n.of.log") \
            <(sed 's|Reading ".*/system/controlDict"|Reading "controlDict"|' "$S/$n.vela.log") >/dev/null || ok=0
        python3 - "$S/$n.of" "$S/$n.vela" <<'PY' || ok=0
import sys, os, gzip
a, b = sys.argv[1], sys.argv[2]
def body(p):
    d = gzip.open(p).read() if p.endswith('.gz') else open(p, 'rb').read()
    end = b'\\*---------------------------------------------------------------------------*/\n'
    i = d.find(end)
    return d[i + len(end):] if d.startswith(b'/*') and i >= 0 else d
def files(r):
    return sorted(os.path.relpath(os.path.join(d, f), r) for d, _, fs in os.walk(r) for f in fs)
fa, fb = files(a), files(b)
sys.exit(0 if fa == fb and all(body(os.path.join(a, f)) == body(os.path.join(b, f)) for f in fa) else 1)
PY
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamFormatConvert_$n (must-fail control failed as it should)"
            else echo "FAIL foamFormatConvert_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamFormatConvert_$n"
        else echo "FAIL foamFormatConvert_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" "$S/$n.of.log" "$S/$n.vela.log"
    }
    # Directives and "$var;" entries OpenFOAM keeps unexpanded: rotorDisk
    # (#includeEtc, $Uinlet), freePiston (binary header, ASCII body with
    # #include and "front { $back; }"), simpleCar ($intakeType1;).
    for t in incompressible/simpleFoam/rotorDisk combustion/coldEngineFoam/freePiston \
        incompressible/simpleFoam/simpleCar; do
        cp -r "$TUT/$t" "$S/$(basename "$t")"
        (cd "$S/$(basename "$t")" && blockMesh >/dev/null 2>&1)
    done
    cp -r "$S/rotorDisk" "$S/rotorDiskBinary" && ffcFormat rotorDiskBinary binary 6 off
    ffc ascii cavity cavity
    ffc binary binary binary
    ffc directives rotorDisk rotorDisk
    ffc directivesBinary rotorDiskBinary rotorDiskBinary
    ffc binaryHeader freePiston freePiston
    ffc dollarEntries simpleCar simpleCar
    ffc compressed gz gz
    ffc precision p10 p10
    ffc binaryCompressed bingz bingz
    ffc backToAscii back back
    ffc zones zones zones
    ffc zonesBinary zonesBinary zonesBinary
    ffc region region region -region r1
    ffc latest cavity cavity -latestTime -noZero
    ffc noConstant cavity cavity -noConstant -time '0.1:0.3'
    ffc oneCell one one
    ffc oneCellBinary oneBinary oneBinary
    ffc pitzDaily pitzDaily pitzDaily
    # Must-fail control: VelaCFD converts a changed velocity field.
    ffc control cavity cavityChanged -latestTime
    rm -rf "${S:?}"
fi
if selected temporalInterpolate; then
    S=$WORK/ti-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    # Patch types whose value OpenFOAM constructs on read, on a symmetry
    # front and back.
    cp -r "$S/cavity" "$S/bc" && rm -rf "$S/bc/0"
    sed -i 's/type            empty;/type            symmetry;/; s/inGroups        1(empty);/inGroups        1(symmetry);/' \
        "$S/bc/constant/polyMesh/boundary"
    (cd "$S/bc" && python3 - <<'PY'
for k, t in enumerate(['0.1', '0.2', '0.3', '0.4', '0.5']):
    for f in ['p', 'U', 'phi']:
        s = open(t + '/' + f).read()
        s = s.replace('type            empty;', 'type            symmetry;')
        s = s.replace('value           nonuniform 0();', 'value uniform 0;')
        def patch(s, name, nxt, body):
            i = s.index('    ' + name); j = s.index('    ' + nxt)
            return s[:i] + '    ' + name + '\n    {\n' + body + '    }\n' + s[j:]
        if f == 'p':
            if k == 2:
                s = patch(s, 'movingWall', 'fixedWalls', '        type mixed;\n        refValue uniform 7;\n'
                          '        refGradient uniform 0;\n        valueFraction uniform 0.25;\n')
            else:
                s = patch(s, 'movingWall', 'fixedWalls', '        type inletOutlet;\n        inletValue uniform %d;\n' % (k + 1))
            s = patch(s, 'fixedWalls', 'frontAndBack', '        type fixedFluxPressure;\n' if k % 2 == 0 else
                      '        type fixedFluxPressure;\n        gradient uniform 0;\n        value uniform %g;\n' % (0.5 * k))
        if f == 'U':
            s = patch(s, 'movingWall', 'fixedWalls', '        type uniformFixedValue;\n        uniformValue constant (%d 0 0);\n'
                      '        value uniform (9 9 9);\n' % (k + 1))
            s = patch(s, 'fixedWalls', 'frontAndBack', '        type zeroGradient;\n')
        open(t + '/' + f, 'w').write(s)
PY
    )
    cp -r "$S/cavity" "$S/binary"
    sed -i 's/^writeFormat .*/writeFormat binary;/; s/^writeCompression .*/writeCompression on;/; s/^writePrecision .*/writePrecision 8;/; s/^timePrecision .*/timePrecision 4;/; s/^timeFormat .*/timeFormat fixed;/' \
        "$S/binary/system/controlDict"
    cp -r "$S/cavity" "$S/digits"
    sed -i 's/^writePrecision .*/writePrecision 12;/; s/^timePrecision .*/timePrecision 2;/' "$S/digits/system/controlDict"
    # The bc case as region r1.
    cp -r "$S/bc" "$S/region" && mkdir -p "$S/region/constant/r1" "$S/region/system/r1"
    mv "$S/region/constant/polyMesh" "$S/region/constant/r1/"
    cp "$S/region/system/fvSchemes" "$S/region/system/fvSolution" "$S/region/system/r1/"
    for t in "$S"/region/0.*; do mkdir "$t/r1" && mv "$t/p" "$t/U" "$t/phi" "$t/r1/"; done
    # Control: VelaCFD's copy has a different first pressure value at 0.3.
    cp -r "$S/cavity" "$S/cavityChanged"
    python3 - "$S/cavityChanged/0.3/p" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
k = lines.index('(') + 1
lines[k] = repr(float(lines[k]) * 1.001 + 1e-3)
open(p, 'w').write('\n'.join(lines))
PY
    ti() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$c" "$S/$n.of" && cp -r "$S/$vc" "$S/$n.vela"
        (cd "$S/$n.of" && temporalInterpolate "$@" >../$n.of.log 2>&1) ||
            { echo "FAIL temporalInterpolate_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" temporalInterpolate "$@" >../$n.vela.log 2>&1) ||
            { echo "FAIL temporalInterpolate_$n: vela failed:"; tail -3 "$S/$n.vela.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d; s|Reading ".*/system/controlDict"|Reading "controlDict"|' "$S/$n.of.log") \
            <(sed 's|Reading ".*/system/controlDict"|Reading "controlDict"|' "$S/$n.vela.log") >/dev/null || ok=0
        python3 - "$S/$n.of" "$S/$n.vela" <<'PY' || ok=0
import sys, os, gzip
a, b = sys.argv[1], sys.argv[2]
def body(p):
    d = gzip.open(p).read() if p.endswith('.gz') else open(p, 'rb').read()
    end = b'\\*---------------------------------------------------------------------------*/\n'
    i = d.find(end)
    return d[i + len(end):] if d.startswith(b'/*') and i >= 0 else d
def files(r):
    return sorted(os.path.relpath(os.path.join(d, f), r) for d, _, fs in os.walk(r) for f in fs)
fa, fb = files(a), files(b)
sys.exit(0 if fa == fb and all(body(os.path.join(a, f)) == body(os.path.join(b, f)) for f in fa) else 1)
PY
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   temporalInterpolate_$n (must-fail control failed as it should)"
            else echo "FAIL temporalInterpolate_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   temporalInterpolate_$n"
        else echo "FAIL temporalInterpolate_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" "$S/$n.of.log" "$S/$n.vela.log"
    }
    ti linear cavity cavity
    ti divisions2 cavity cavity -divisions 2
    ti divisions0 cavity cavity -divisions 0
    ti splineFields cavity cavity -fields '(p "U.*")' -interpolationType spline -divisions 3 -time '0.1:0.3'
    ti splineUnequal cavity cavity -fields U -time '0.1,0.2,0.4' -interpolationType spline
    ti splineLatest cavity cavity -interpolationType spline -latestTime -divisions 2
    ti noZero cavity cavity -noZero -divisions 3
    ti patchValues bc bc -divisions 2
    ti patchValuesSpline bc bc -interpolationType spline -divisions 3
    ti binary binary binary -divisions 2
    ti digits digits digits -divisions 4
    ti region region region -region r1 -divisions 2
    ti regionSpline region region -region r1 -interpolationType spline -fields '("p|U")'
    ti control cavity cavityChanged
    rm -rf "${S:?}"
fi
if selected deformedGeom; then
    S=$WORK/dg-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    python3 - "$S/pitzDaily/system/controlDict" <<'PY'
import sys, re
p = sys.argv[1]
s = open(p).read()
s = s[:s.index('functions')]
s = re.sub(r'(?m)^endTime .*$', 'endTime 30;', s)
s = re.sub(r'(?m)^writeInterval .*$', 'writeInterval 10;', s)
open(p, 'w').write(s)
PY
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1 && simpleFoam >/dev/null 2>&1)
    cp -r "$S/pitzDaily" "$S/binary" && rm "$S/binary/20/U"
    sed -i 's/^writeFormat .*/writeFormat binary;/; s/^writePrecision .*/writePrecision 12;/' "$S/binary/system/controlDict"
    cp -r "$S/cavity" "$S/compressed"
    sed -i 's/^writeCompression .*/writeCompression on;/' "$S/compressed/system/controlDict"
    # Deformed points in the time directories, the mesh read at the latest.
    cp -r "$S/cavity" "$S/rerun" && (cd "$S/rerun" && deformedGeom 0.01 >/dev/null 2>&1)
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$S/rerun/system/controlDict"
    # Control: VelaCFD's copy has a different first velocity at 0.3.
    cp -r "$S/cavity" "$S/cavityChanged"
    python3 - "$S/cavityChanged/0.3/U" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split('\n')
k = lines.index('(') + 1
x = lines[k][1:-1].split()
lines[k] = '(' + ' '.join(repr(float(v) * 1.5 + 1e-3) for v in x) + ')'
open(p, 'w').write('\n'.join(lines))
PY
    dg() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$c" "$S/$n.of" && cp -r "$S/$vc" "$S/$n.vela"
        (cd "$S/$n.of" && deformedGeom "$@" >../$n.of.log 2>&1) ||
            { echo "FAIL deformedGeom_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" deformedGeom "$@" >../$n.vela.log 2>&1) ||
            { echo "FAIL deformedGeom_$n: vela failed:"; tail -3 "$S/$n.vela.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/$n.of.log") "$S/$n.vela.log" >/dev/null || ok=0
        python3 - "$S/$n.of" "$S/$n.vela" <<'PY' || ok=0
import sys, os, gzip
a, b = sys.argv[1], sys.argv[2]
def body(p):
    d = gzip.open(p).read() if p.endswith('.gz') else open(p, 'rb').read()
    end = b'\\*---------------------------------------------------------------------------*/\n'
    i = d.find(end)
    return d[i + len(end):] if d.startswith(b'/*') and i >= 0 else d
def files(r):
    return sorted(os.path.relpath(os.path.join(d, f), r) for d, _, fs in os.walk(r) for f in fs)
fa, fb = files(a), files(b)
sys.exit(0 if fa == fb and all(body(os.path.join(a, f)) == body(os.path.join(b, f)) for f in fa) else 1)
PY
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   deformedGeom_$n (must-fail control failed as it should)"
            else echo "FAIL deformedGeom_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   deformedGeom_$n"
        else echo "FAIL deformedGeom_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" "$S/$n.of.log" "$S/$n.vela.log"
    }
    dg cavity cavity cavity 0.01
    dg pitzDaily pitzDaily pitzDaily 0.001
    dg pitzDailyLarge pitzDaily pitzDaily 1000
    dg binary binary binary 0.37
    dg compressed compressed compressed 0.05
    dg rerun rerun rerun 0.02
    dg control cavity cavityChanged 0.01
    rm -rf "${S:?}"
fi
if selected orientFaceZone; then
    S=$WORK/ofz-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    cat >"$S/cavity/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name L; type faceSet; action new; source boxToFace; sourceInfo { box (0.049 0 0) (0.051 0.05 1); } }
    { name L; type faceSet; action add; source boxToFace; sourceInfo { box (0 0.049 0) (0.05 0.051 1); } }
    { name T; type faceSet; action new; source boxToFace; sourceInfo { box (0.049 0 0) (0.051 0.1 1); } }
    { name T; type faceSet; action add; source boxToFace; sourceInfo { box (0 0.049 0) (0.05 0.051 1); } }
    { name B; type faceSet; action new; source boxToFace; sourceInfo { box (0.02 0.02 -1) (0.08 0.08 1); } }
);
DICT
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 && setsToZones -noFlipMap >/dev/null 2>&1)
    # A 3-D cube: the closed surface of an L-shaped cell set, and three
    # crossing planes.
    cp -r "$S/cavity" "$S/cube" && rm -rf "$S/cube/constant/polyMesh"
    sed -i 's/(20 20 1)/(8 8 8)/; s/(0 0 0.1)/(0 0 1)/; s/(1 0 0.1)/(1 0 1)/; s/(1 1 0.1)/(1 1 1)/; s/(0 1 0.1)/(0 1 1)/; s/type empty;/type wall;/' \
        "$S/cube/system/blockMeshDict"
    cat >"$S/cube/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c; type cellSet; action new; source boxToCell; sourceInfo { box (0.02 0.02 0.02) (0.07 0.06 0.05); } }
    { name c; type cellSet; action add; source boxToCell; sourceInfo { box (0.04 0.04 0.04) (0.09 0.09 0.09); } }
    { name S; type faceSet; action new; source cellToFace; sourceInfo { set c; option all; } }
    { name S; type faceSet; action delete; source cellToFace; sourceInfo { set c; option both; } }
    { name N; type faceSet; action new; source boxToFace; sourceInfo { box (0.049 0 0) (0.051 0.1 0.1); } }
    { name N; type faceSet; action add; source boxToFace; sourceInfo { box (0 0.049 0) (0.05 0.051 0.1); } }
    { name N; type faceSet; action add; source boxToFace; sourceInfo { box (0 0 0.0745) (0.1 0.1 0.0755); } }
);
DICT
    (cd "$S/cube" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 && setsToZones -noFlipMap >/dev/null 2>&1)
    cp -r "$S/cube" "$S/flips"
    python3 - "$S/flips/constant/polyMesh/faceZones" <<'PY'
import sys, re
p = sys.argv[1]
s = open(p).read()
m = re.search(r'flipMap\s+List<bool>\s+(\d+)\{0\};', s)
n = int(m.group(1))
s = s[:m.start()] + 'flipMap List<bool> %d(%s);' % (n, ' '.join(str(k * 7 % 3 % 2) for k in range(n))) + s[m.end():]
open(p, 'w').write(s)
PY
    cp -r "$S/cube" "$S/binary" && sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/binary/system/controlDict"
    cp -r "$S/cube" "$S/compressed" && sed -i 's/^writeCompression .*/writeCompression on;/' "$S/compressed/system/controlDict"
    cp -r "$S/cube" "$S/region" && mkdir -p "$S/region/constant/r1" && mv "$S/region/constant/polyMesh" "$S/region/constant/r1/"
    # Control: VelaCFD's copy starts from other flips (another count).
    cp -r "$S/flips" "$S/cubeChanged"
    oz() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela"
        cp -r "$S/$c" "$S/$n.of" && cp -r "$S/$vc" "$S/$n.vela"
        (cd "$S/$n.of" && orientFaceZone "$@" >../$n.of.log 2>&1) ||
            { echo "FAIL orientFaceZone_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/$n.vela" && "$BUILD/vela" orientFaceZone "$@" >../$n.vela.log 2>&1) ||
            { echo "FAIL orientFaceZone_$n: vela failed:"; tail -3 "$S/$n.vela.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/$n.of.log") "$S/$n.vela.log" >/dev/null || ok=0
        python3 - "$S/$n.of" "$S/$n.vela" <<'PY' || ok=0
import sys, os, gzip
a, b = sys.argv[1], sys.argv[2]
def body(p):
    d = gzip.open(p).read() if p.endswith('.gz') else open(p, 'rb').read()
    end = b'\\*---------------------------------------------------------------------------*/\n'
    i = d.find(end)
    return d[i + len(end):] if d.startswith(b'/*') and i >= 0 else d
def files(r):
    return sorted(os.path.relpath(os.path.join(d, f), r) for d, _, fs in os.walk(r) for f in fs)
fa, fb = files(a), files(b)
sys.exit(0 if fa == fb and all(body(os.path.join(a, f)) == body(os.path.join(b, f)) for f in fa) else 1)
PY
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   orientFaceZone_$n (must-fail control failed as it should)"
            else echo "FAIL orientFaceZone_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   orientFaceZone_$n"
        else echo "FAIL orientFaceZone_$n differs"; fail=1; fi
        rm -rf "${S:?}/$n.of" "${S:?}/$n.vela" "$S/$n.of.log" "$S/$n.vela.log"
    }
    oz L cavity cavity L '(1 1 0.005)'
    oz Lflipped cavity cavity L '(0.01 0.01 0.005)'
    oz T cavity cavity T '(1 1 0.005)'
    oz Tflipped cavity cavity T '(0.01 0.01 0.005)'
    oz box cavity cavity B '(0.05 0.05 5)'
    oz surfaceOut cube cube S '(0.5 0.5 0.5)'
    oz surfaceIn cube cube S '(0.05 0.05 0.045)'
    oz flips flips flips S '(0.5 0.5 0.5)'
    oz flipsInside flips flips S '(0.03 0.03 0.03)'
    oz binary binary binary S '(0.5 0.5 0.5)'
    oz compressed compressed compressed S '(0.5 0.5 0.5)'
    oz planes cube cube N '(0.08 0.02 0.09)'
    oz region region region -region r1 S '(0.5 0.5 0.5)'
    oz control cube cubeChanged S '(0.5 0.5 0.5)'
    rm -rf "${S:?}"
fi
if selected foamToEnsight; then
    S=$WORK/fte-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    cp -r "$S/cavity" "$S/compressed"
    sed -i 's/^writeCompression .*/writeCompression on;/; s/^writeFormat .*/writeFormat binary;/' \
        "$S/compressed/system/controlDict"
    (cd "$S/compressed" && foamFormatConvert >/dev/null 2>&1)
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    python3 - "$S/pitzDaily/system/controlDict" <<'PY'
import sys, re
p = sys.argv[1]
s = open(p).read()
s = s[:s.index('functions')]
s = re.sub(r'(?m)^endTime .*$', 'endTime 30;', s)
s = re.sub(r'(?m)^writeInterval .*$', 'writeInterval 10;', s)
open(p, 'w').write(s)
PY
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1 && simpleFoam >/dev/null 2>&1)
    # Polyhedra from refineHexMesh, with symmTensor and tensor fields.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/poly"
    cat >"$S/poly/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c0; type cellSet; action new; source boxToCell; sourceInfo { box (0 0 -1) (0.05 0.05 1); } } );
DICT
    (cd "$S/poly" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 && refineHexMesh c0 -overwrite >/dev/null 2>&1)
    python3 - "$S/poly" <<'PY'
import sys, re
d = sys.argv[1]
n = int(re.search(r'nCells:\s*(\d+)', open(d + '/constant/polyMesh/owner').read()).group(1))
b = ('movingWall { type fixedValue; value uniform %s; } fixedWalls { type zeroGradient; } '
     'frontAndBack { type empty; }')
def w(name, cls, elem, vals, v):
    s = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (cls, name)
    s += 'dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<%s>\n%d\n(\n' % (elem, n)
    s += '\n'.join(vals) + '\n);\nboundaryField {\n' + b % v + '\n}\n'
    open(d + '/0/' + name, 'w').write(s)
w('S', 'volSymmTensorField', 'symmTensor', ['(%d 1 2 3 4 %g)' % (i, i * 0.5) for i in range(n)], '(1 2 3 4 5 6)')
w('T', 'volTensorField', 'tensor', ['(%d 1 2 3 4 5 6 7 %g)' % (i, i * 0.1) for i in range(n)],
  '(1 2 3 4 5 6 7 8 9)')
PY
    cp -r "$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater" "$S/regions"
    (cd "$S/regions" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 && cp -r 0.orig 0 &&
        splitMeshRegions -cellZones -overwrite >/dev/null 2>&1 &&
        for r in bottomWater heater; do changeDictionary -region $r >/dev/null 2>&1; done)
    # Control: VelaCFD's copy has another pressure at the last time.
    cp -r "$S/cavity" "$S/cavityChanged"
    python3 - "$S/cavityChanged/0.5/p" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('(\n', s.index('internalField')) + 2
open(p, 'w').write(s[:i] + '1' + s[i:])
PY
    fe() {  # name case vela-case output-dir args...
        local n=$1 c=$2 vc=$3 o=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && foamToEnsight "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamToEnsight_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" foamToEnsight "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamToEnsight_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1
        norm() { sed -E 's/^(Initial memory|Startup in|Wrote in|End:).*/\1/; s#'"$S"'/(of|vela)/#CASE/#'; }
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log" | norm) <(norm <"$S/vela/$n.log") >/dev/null || ok=0
        diff -r "$S/of/$n/$o" "$S/vela/$n/$o" >/dev/null 2>&1 || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamToEnsight_$n (must-fail control failed as it should)"
            else echo "FAIL foamToEnsight_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamToEnsight_$n"
        else echo "FAIL foamToEnsight_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    fe cavity cavity cavity EnSight
    fe cavityAscii cavity cavity EnSight -ascii
    fe range cavity cavity EnSight -time '0.1:0.4' -fields '(U)'
    fe compressed compressed compressed EnSight
    fe pitzDaily pitzDaily pitzDaily EnSight
    fe selected pitzDaily pitzDaily EnSight -ascii -fields '(p "n.*")' -patches '(inlet "out.*")'
    fe noInternal pitzDaily pitzDaily foo -no-internal -latestTime -width 4 -name foo
    fe noBoundary pitzDaily pitzDaily EnSight -no-boundary -time '10:30' -noZero
    fe noParts pitzDaily pitzDaily EnSight -no-internal -no-boundary
    fe poly poly poly EnSight
    fe polyAscii poly poly EnSight -ascii
    fe regionHeater regions regions EnSight -region heater
    fe regionWater regions regions EnSight -region bottomWater -ascii
    fe control cavity cavityChanged EnSight
    # foamToEnsightParts: cellZones (overlapping boxes, one empty), a time
    # without uniform/time and an existing output directory.
    cp -r "$S/poly" "$S/zones"
    cat >"$S/zones/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name z2; type cellZoneSet; action new; source boxToCell; sourceInfo { box (0.05 0.05 -1) (0.1 0.1 1); } }
    { name z1; type cellZoneSet; action new; source boxToCell; sourceInfo { box (0.02 0.02 -1) (0.07 0.07 1); } }
    { name z3; type cellZoneSet; action new; source boxToCell; sourceInfo { box (5 5 5) (6 6 6); } }
);
DICT
    (cd "$S/zones" && topoSet >/dev/null 2>&1)
    cp -r "$S/cavity" "$S/reuse" && rm -rf "$S/reuse/0.2/uniform" && mkdir -p "$S/reuse/Ensight/data/old"
    fp() {  # name case vela-case output-dir args...
        local n=$1 c=$2 vc=$3 o=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && foamToEnsightParts "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamToEnsightParts_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" foamToEnsightParts "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamToEnsightParts_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1
        norm() { sed -E 's/^(Initial memory|Startup in|Wrote in|End:).*/\1/; s#'"$S"'/(of|vela)/#CASE/#'; }
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log" | norm) <(norm <"$S/vela/$n.log") >/dev/null || ok=0
        diff -r "$S/of/$n/$o" "$S/vela/$n/$o" >/dev/null 2>&1 || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamToEnsightParts_$n (must-fail control failed as it should)"
            else echo "FAIL foamToEnsightParts_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamToEnsightParts_$n"
        else echo "FAIL foamToEnsightParts_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    fp cavity cavity cavity Ensight
    fp cavityAscii cavity cavity Ensight -ascii
    fp compressed compressed compressed Ensight
    fp pitzDaily pitzDaily pitzDaily Ensight
    fp index pitzDaily pitzDaily foo -index 5 -no-mesh -fields '("n.*")' -width 3 -name foo
    fp poly poly poly Ensight -ascii
    fp zones zones zones Ensight
    fp zonesAscii zones zones Ensight -ascii -time '0'
    fp regionHeater regions regions Ensight -region heater
    fp reuse reuse reuse Ensight -no-lagrangian
    fp control cavity cavityChanged Ensight
    rm -rf "${S:?}"
fi

if selected insideCells; then
    S=$WORK/ic-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1)
    python3 - "$S/cavity" <<'PY'
import sys
d = sys.argv[1]
def box(lo, hi, fn):
    def v(i): return tuple(hi[k] if (i >> k) & 1 else lo[k] for k in range(3))
    s = 'solid box\n'
    for q in [(0, 2, 3, 1), (4, 5, 7, 6), (0, 1, 5, 4), (2, 6, 7, 3), (0, 4, 6, 2), (1, 3, 7, 5)]:
        for t in ((q[0], q[1], q[2]), (q[0], q[2], q[3])):
            s += ' facet normal 0 0 0\n  outer loop\n' + ''.join('   vertex %g %g %g\n' % v(i) for i in t)
            s += '  endloop\n endfacet\n'
    open(d + '/' + fn, 'w').write(s + 'endsolid box\n')
box((0.021, 0.032, -0.5), (0.073, 0.081, 0.5), 'box.stl')
box((0.026, 0.032, -0.5), (0.073, 0.081, 0.5), 'box2.stl')
box((0.046, 0.046, -1), (0.054, 0.054, 1), 'tiny.stl')
box((2, 2, 2), (3, 3, 3), 'far.stl')
PY
    cp -r "$S/cavity" "$S/binary" && sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/binary/system/controlDict"
    cp -r "$S/cavity" "$S/compressed" && sed -i 's/^writeCompression .*/writeCompression on;/' "$S/compressed/system/controlDict"
    # 3-D blocks around the blob and the flange.
    for c in blob flange; do
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/$c"
        python3 - "$S/$c/system/blockMeshDict" "$c" <<'PY'
import sys, re
p, c = sys.argv[1], sys.argv[2]
lo, hi, n = ((-1.3, -1.1, -1.4), (0.6, 0.8, 0.5), '(23 21 22)') if c == 'blob' else \
    ((-0.03, -0.03, -0.025), (0.03, 0.025, 0.004), '(31 27 17)')
s = open(p).read()
s = re.sub(r'(?m)^(scale|convertToMeters)\s.*$', r'\1 1;', s)
pts = [(hi[0] if i in (1, 2) else lo[0], hi[1] if i in (2, 3) else lo[1], lo[2] if i < 4 else hi[2])
       for i in list(range(4)) + list(range(4))]
pts = pts[:4] + [(x, y, hi[2]) for x, y, _ in pts[4:]]
s = re.sub(r'vertices\s*\((.|\n)*?\);', 'vertices\n(\n' + ''.join('    (%g %g %g)\n' % q for q in pts) + ');', s)
s = s.replace('(20 20 1)', n).replace('type empty;', 'type wall;')
open(p, 'w').write(s)
PY
        (cd "$S/$c" && blockMesh >/dev/null 2>&1)
    done
    cp "$TUT/resources/geometry/blob.stl.gz" "$S/blob/"
    cp "$TUT/resources/geometry/flange.stl.gz" "$S/flange/"
    (cd "$S/blob" && surfaceOrient blob.stl.gz '(5 5 5)' blobOut.obj >/dev/null 2>&1)
    ic() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$c" "$S/vela/$n"
        [ "$c" = "$vc" ] || cp "$S/vela/$n/box2.stl" "$S/vela/$n/box.stl"
        (cd "$S/of/$n" && insideCells "$@" >../$n.log 2>&1) ||
            { echo "FAIL insideCells_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" insideCells "$@" >../$n.log 2>&1) ||
            { echo "FAIL insideCells_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        python3 - "$S/of/$n/constant/polyMesh/sets" "$S/vela/$n/constant/polyMesh/sets" <<'PY' || ok=0
import sys, os, gzip
a, b = sys.argv[1], sys.argv[2]
def body(p):
    d = gzip.open(p).read() if p.endswith('.gz') else open(p, 'rb').read()
    end = b'\\*---------------------------------------------------------------------------*/\n'
    i = d.find(end)
    return d[i + len(end):] if d.startswith(b'/*') and i >= 0 else d
fa, fb = sorted(os.listdir(a)), sorted(os.listdir(b))
sys.exit(0 if fa == fb and all(body(os.path.join(a, f)) == body(os.path.join(b, f)) for f in fa) else 1)
PY
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   insideCells_$n (must-fail control failed as it should)"
            else echo "FAIL insideCells_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   insideCells_$n"
        else echo "FAIL insideCells_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    ic box cavity cavity box.stl inBox
    ic binary binary binary box.stl inBox
    ic compressed compressed compressed box.stl inBox
    ic tiny cavity cavity tiny.stl tiny
    ic empty cavity cavity far.stl none
    ic blob blob blob blob.stl.gz inBlob
    ic blobObj blob blob blobOut.obj inBlob
    ic flange flange flange flange.stl.gz inFlange
    ic control cavity cavityChanged box.stl inBox
    rm -rf "${S:?}"
fi

if selected surfaceMeshExtract; then
    S=$WORK/sme-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    python3 - "$S/pitzDaily/system/controlDict" <<'PY'
import sys, re
p = sys.argv[1]
s = open(p).read()
s = s[:s.index('functions')]
s = re.sub(r'(?m)^endTime .*$', 'endTime 4;', s)
s = re.sub(r'(?m)^writeInterval .*$', 'writeInterval 2;', s)
open(p, 'w').write(s)
PY
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1 && mkdir -p 2 4 && cp 0/U 2/ && cp 0/U 4/)
    cp -r "$S/pitzDaily" "$S/zones"
    cat >"$S/zones/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name fA; type faceSet; action new; source boxToFace; sourceInfo { box (0 -1 -1) (0.0005 1 1); } }
    { name zoneA; type faceZoneSet; action new; source setToFaceZone; sourceInfo { faceSet fA; } }
    { name fB; type faceSet; action new; source boxToFace; sourceInfo { box (0.1 -1 -1) (0.1005 1 1); } }
    { name zoneB; type faceZoneSet; action new; source setToFaceZone; sourceInfo { faceSet fB; } }
);
DICT
    (cd "$S/zones" && topoSet >/dev/null 2>&1)
    cp -r "$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater" "$S/regions"
    (cd "$S/regions" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 &&
        splitMeshRegions -cellZones -overwrite >/dev/null 2>&1)
    # Control: VelaCFD's copy has a point moved.
    cp -r "$S/pitzDaily" "$S/pitzDailyChanged"
    python3 - "$S/pitzDailyChanged/constant/polyMesh/points" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('(\n(', s.index('FoamFile')) + 3
open(p, 'w').write(s[:i] + '0.5 ' + s[i:].split(' ', 1)[1])
PY
    sx() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && surfaceMeshExtract "$@" >../$n.log 2>&1) ||
            { echo "FAIL surfaceMeshExtract_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" surfaceMeshExtract "$@" >../$n.log 2>&1) ||
            { echo "FAIL surfaceMeshExtract_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1
        norm() { sed -E 's#'"$S"'/(of|vela)/#CASE/#'; }
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log" | norm) <(norm <"$S/vela/$n.log") >/dev/null || ok=0
        local f files
        files=$(cd "$S/of/$n" && ls ./*.obj ./*.stl 2>/dev/null) || true
        [ -n "$files" ] || ok=0
        for f in $files; do
            diff <(grep -v '^# Wavefront OBJ file written' "$S/of/$n/$f") \
                <(grep -v '^# Wavefront OBJ file written' "$S/vela/$n/$f" 2>/dev/null) >/dev/null || ok=0
        done
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   surfaceMeshExtract_$n (must-fail control failed as it should)"
            else echo "FAIL surfaceMeshExtract_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   surfaceMeshExtract_$n"
        else echo "FAIL surfaceMeshExtract_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    sx all pitzDaily pitzDaily out.obj
    sx selected pitzDaily pitzDaily -patches '(inlet "out.*")' -excludePatches '(lowerWall)' -latestTime o.stl
    sx exclude pitzDaily pitzDaily -excludePatches '(".*Wall")' -noZero e.obj
    sx zones zones zones -faceZones '(zoneA "zone.*")' -patches '("(in|out)let")' -excludePatches outlet -time 4 z.obj
    sx regionObj regions regions -region heater h.obj
    sx regionStl regions regions -region topAir -time 0 t.stl
    sx control pitzDaily pitzDailyChanged -time 0 c.obj
    rm -rf "${S:?}"
fi

if selected foamToSurface; then
    S=$WORK/fts-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # A run with saved times (uniform/time indices), one time without its
    # uniform/time, writePrecision 10.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/run"
    (cd "$S/run" && foamDictionary -entry endTime -set 0.015 system/controlDict >/dev/null &&
        foamDictionary -entry writeInterval -set 1 system/controlDict >/dev/null &&
        foamDictionary -entry writePrecision -set 10 system/controlDict >/dev/null &&
        blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1 && rm -rf 0.01/uniform)
    # Binary + compressed controlDict (Time's warning).
    cp -r "$S/run" "$S/binary"
    (cd "$S/binary" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null &&
        foamDictionary -entry writeCompression -set on system/controlDict >/dev/null)
    # Polygons with hanging points (refineHexMesh), walls all round.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/poly"
    sed -i 's/(20 20 1)/(6 6 6)/; s/empty/wall/; s/ 0\.1)/ 1)/' "$S/poly/system/blockMeshDict"
    cat >"$S/poly/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c0; type cellSet; action new; source boxToCell; sourceInfo { box (0 0 0) (0.05 0.05 0.5); } } );
DICT
    (cd "$S/poly" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 && mv 0 0.keep &&
        refineHexMesh c0 -overwrite >/dev/null 2>&1 && mv 0.keep 0)
    # Control: VelaCFD's copy has a point moved.
    cp -r "$S/poly" "$S/polyChanged"
    python3 - "$S/polyChanged/constant/polyMesh/points" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('(\n(', s.index('FoamFile')) + 3
open(p, 'w').write(s[:i] + '0.5 ' + s[i:].split(' ', 1)[1])
PY
    ft() {  # name case vela-case args... (the last one is the output file)
        local n=$1 c=$2 vc=$3
        shift 3
        local out=${*: -1}
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && foamToSurface "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamToSurface_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" foamToSurface "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamToSurface_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1
        norm() { sed -E 's#'"$S"'/(of|vela)/#CASE/#'; }
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log" | norm) <(norm <"$S/vela/$n.log") >/dev/null || ok=0
        [ -f "$S/of/$n/$out" ] || ok=0
        diff <(grep -v '^# Wavefront OBJ file written' "$S/of/$n/$out") \
            <(grep -v '^# Wavefront OBJ file written' "$S/vela/$n/$out" 2>/dev/null) >/dev/null || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamToSurface_$n (must-fail control failed as it should)"
            else echo "FAIL foamToSurface_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamToSurface_$n"
        else echo "FAIL foamToSurface_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    ft allTimes run run all.obj
    ft latest run run -latestTime -scale 1.23456789 l.stl
    ft noZero run run -noZero -tri nz.obj
    ft nearest run run -time 0.007 near.obj
    ft binary binary binary b.obj
    ft polyObj poly poly p.obj
    ft polyTri poly poly -tri -scale 1000 p.stl
    ft control poly polyChanged c.obj
    rm -rf "${S:?}"
fi

if selected cumulativeDisplacement; then
    S=$WORK/cd-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Moved meshes: <t>/polyMesh/points = the constant points displaced
    # smoothly (as an adjoint shape optimisation writes them).
    cat >"$S/move.py" <<'PY'
import math, os, re, sys
case, t, a = sys.argv[1], sys.argv[2], float(sys.argv[3])
sub = os.path.join(sys.argv[4], 'polyMesh') if len(sys.argv) > 4 else 'polyMesh'
s = open(os.path.join(case, 'constant', sub, 'points')).read()
j = s.index('\n', s.index('// * * *')) + 1
pts = re.findall(r'\(([-0-9.e+]+) ([-0-9.e+]+) ([-0-9.e+]+)\)', s[j:])
out = []
for x, y, z in pts:
    x, y, z = float(x), float(y), float(z)
    out.append('(%.12g %.12g %.12g)' % (x + a * math.sin(7 * y + 3 * z), y + a * math.cos(5 * x),
                                         z + 0.3 * a * math.sin(11 * x * y)))
d = os.path.join(case, t, sub)
os.makedirs(d, exist_ok=True)
hdr = s[:j].replace('"constant/', '"%s/' % t)
open(os.path.join(d, 'points'), 'w').write(hdr + '\n\n%d\n(\n' % len(out) + '\n'.join(out) + '\n)\n')
PY
    # pitzDaily (2-D, empty frontAndBack): moved at 1 and 2, 3 keeps 2's
    # points; writePrecision 17.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitz"
    (cd "$S/pitz" && blockMesh >/dev/null 2>&1 && python3 ../move.py . 1 0.0001 && python3 ../move.py . 2 0.0003 &&
        mkdir -p 3 && foamDictionary -entry writePrecision -set 17 system/controlDict >/dev/null)
    # movingCone (wedge + empty), binary output.
    cp -r "$TUT/compressible/rhoCentralDyMFoam/movingCone" "$S/cone"
    (cd "$S/cone" && foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null &&
        blockMesh >/dev/null 2>&1 && python3 ../move.py . 0.5 0.001 && python3 ../move.py . 1 0.002 &&
        foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null &&
        foamDictionary -entry writePrecision -set 17 system/controlDict >/dev/null)
    # A region of multiRegionHeater.
    cp -r "$TUT/heatTransfer/chtMultiRegionFoam/multiRegionHeater" "$S/heater"
    (cd "$S/heater" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 &&
        splitMeshRegions -cellZones -overwrite >/dev/null 2>&1 && mkdir -p 0 &&
        python3 ../move.py . 1 0.001 heater && python3 ../move.py . 2 0.002 heater &&
        foamDictionary -entry writePrecision -set 17 system/controlDict >/dev/null)
    # Control: VelaCFD's copy has time 2 moved differently.
    cp -r "$S/pitz" "$S/pitzChanged"
    (cd "$S/pitzChanged" && python3 ../move.py . 2 0.0002)
    cdx() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && cumulativeDisplacement "$@" >../$n.log 2>&1) ||
            { echo "FAIL cumulativeDisplacement_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" cumulativeDisplacement "$@" >../$n.log 2>&1) ||
            { echo "FAIL cumulativeDisplacement_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1 f files
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log" | grep -v '^ExecutionTime') \
            <(grep -v '^ExecutionTime' "$S/vela/$n.log") >/dev/null || ok=0
        files=$(cd "$S/of/$n" && find . -name '*isplacement' | sort)
        [ -n "$files" ] || ok=0
        for f in $files; do
            cmp -s <(sed -n '/^FoamFile/,$p' "$S/of/$n/$f") <(sed -n '/^FoamFile/,$p' "$S/vela/$n/$f" 2>/dev/null) ||
                ok=0
        done
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   cumulativeDisplacement_$n (must-fail control failed as it should)"
            else echo "FAIL cumulativeDisplacement_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   cumulativeDisplacement_$n"
        else echo "FAIL cumulativeDisplacement_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    cdx all pitz pitz
    cdx noZero pitz pitz -noZero
    cdx latest pitz pitz -latestTime
    cdx nearest pitz pitz -time 1.4
    cdx wedgeBinary cone cone
    cdx region heater heater -region heater
    cdx control pitz pitzChanged
    rm -rf "${S:?}"
fi

if selected snappyRefineMesh; then
    S=$WORK/snappy-refine-cases
    rm -rf "${S:?}" && mkdir -p "$S/base/system" "$S/base/constant/triSurface" "$S/base/0"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/base/system/"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }' 'scale 1;' \
        'vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));' \
        'blocks (hex (0 1 2 3 4 5 6 7) (10 10 10) simpleGrading (1 1 1));' \
        'boundary ( lid { type wall; faces ((3 7 6 2)); }' \
        '  walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (0 3 2 1) (4 5 6 7)); } );' \
        >"$S/base/system/blockMeshDict"
    # Icospheres (three subdivisions), one scaled into an ellipsoid.
    python3 - "$S/base/constant/triSurface" <<'EOF'
import sys, math
d = sys.argv[1]
def ico(name, c, r, s):
    t = (1 + 5 ** 0.5) / 2
    V = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2),
         (10, 7, 6), (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11),
         (6, 2, 10), (8, 6, 7), (9, 8, 1)]
    V = [tuple(x / math.sqrt(sum(y * y for y in v)) for x in v) for v in V]
    for _ in range(3):
        mid = {}; NF = []
        def m(a, b):
            k = (min(a, b), max(a, b))
            if k not in mid:
                p = [(V[a][i] + V[b][i]) / 2 for i in range(3)]; l = math.sqrt(sum(x * x for x in p))
                V.append(tuple(x / l for x in p)); mid[k] = len(V) - 1
            return mid[k]
        for a, b, cc in F:
            ab, bc, ca = m(a, b), m(b, cc), m(cc, a); NF += [(a, ab, ca), (b, bc, ab), (cc, ca, bc), (ab, bc, ca)]
        F = NF
    P = [tuple(c[i] + r * s[i] * v[i] for i in range(3)) for v in V]
    with open(d + '/' + name, 'w') as f:
        f.write('solid s\n')
        for a, b, cc in F:
            f.write(' facet normal 0 0 0\n  outer loop\n')
            for k in (a, b, cc): f.write('   vertex %.9g %.9g %.9g\n' % P[k])
            f.write('  endloop\n endfacet\n')
        f.write('endsolid s\n')
ico('ball.stl', (0.5, 0.5, 0.5), 0.3, (1, 1, 1))
ico('off.stl', (0.471, 0.523, 0.552), 0.2713, (1, 1, 1))
ico('ell.stl', (0.5, 0.45, 0.52), 0.3, (1.2, 0.8, 1.0))
EOF
    (cd "$S/base" && blockMesh >../blockMesh.log 2>&1) || { echo "FAIL snappyRefineMesh: blockMesh failed"; fail=1; }
    srm_ok=0
    # srm expect(pass|fail|refuse|control) name base 'dict sed' ['blockMeshDict sed'] ['controlDict sed']
    srm() {
        local expect=$1 n=$2 base=$3 ds=$4 bs=$5 cs=$6 rc=0 orc=0
        rm -rf "${S:?}/of_$n" "${S:?}/vela_$n"
        cp -r "$S/$base" "$S/of_$n"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object snappyRefineMeshDict; }' \
            'surface "constant/triSurface/ball.stl"; nCutLayers 0; cellLimit 200000; selectCut true;' \
            'selectInside false; selectOutside false; selectHanging false; minEdgeLen 0.03; maxEdgeLen 0.2;' \
            'curvature 0.9; curvatureDistance -1; outsidePoints ((0.05 0.05 0.05)); splitLevel 2;' \
            'writeMesh false; coordinateSystem global; globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }' \
            'directions (tan1 tan2 normal); useHexTopology yes; geometricCut no;' \
            >"$S/of_$n/system/snappyRefineMeshDict"
        [ -n "$ds" ] && sed -i "$ds" "$S/of_$n/system/snappyRefineMeshDict"
        [ -n "$cs" ] && sed -i "$cs" "$S/of_$n/system/controlDict"
        if [ -n "$bs" ]; then
            sed -i "$bs" "$S/of_$n/system/blockMeshDict"
            (cd "$S/of_$n" && blockMesh >../blockMesh.log 2>&1) || { echo "FAIL snappyRefineMesh_$n: blockMesh"; fail=1; }
        fi
        cp -r "$S/of_$n" "$S/vela_$n"
        [ "$expect" = control ] && sed -i 's/minEdgeLen 0.03/minEdgeLen 0.06/' "$S/vela_$n/system/snappyRefineMeshDict"
        (cd "$S/vela_$n" && "$BUILD/vela" snappyRefineMesh >../vela_$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   snappyRefineMesh_$n (refused: $(tail -1 "$S/vela_$n.log"))"
            else echo "FAIL snappyRefineMesh_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of_$n" && snappyRefineMesh >../of_$n.log 2>&1) || orc=$?
        if [ "$expect" = fail ]; then
            if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   snappyRefineMesh_$n (both stop)"
            else echo "FAIL snappyRefineMesh_$n: expected both to stop, OpenFOAM $orc vela $rc"; fail=1; fi
            return
        fi
        [ $orc = 0 ] || { echo "FAIL snappyRefineMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc != 0 ]; then echo "FAIL snappyRefineMesh_$n: vela failed:"; tail -3 "$S/vela_$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of_$n.log" | sed "s|$S/of_$n|CASE|g") \
            <(sed "s|$S/vela_$n|CASE|g" "$S/vela_$n.log") >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of_$n" "$S/vela_$n") || ok=0
        if [ "$expect" = control ]; then
            if [ $ok = 0 ]; then echo "ok   snappyRefineMesh_$n (must-fail control failed as it should)"
            else echo "FAIL snappyRefineMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then srm_ok=$((srm_ok + 1))
        else echo "$res" | head -5; echo "FAIL snappyRefineMesh_$n differs"; fail=1; fi
    }
    srm pass ball base ''
    srm pass noHex base 's/useHexTopology yes/useHexTopology no/'
    srm pass off base 's|ball.stl|off.stl|'
    srm pass ell base 's|ball.stl|ell.stl|'
    srm pass split3 base 's/splitLevel 2/splitLevel 3/'
    srm pass twoDir base 's/directions (tan1 tan2 normal)/directions (tan1 tan2)/'
    srm pass tan2 base 's/directions (tan1 tan2 normal)/directions (tan2)/'
    srm pass insideOutside base 's/selectInside false; selectOutside false/selectInside true; selectOutside true/'
    srm pass oneRound base 's/minEdgeLen 0.03/minEdgeLen 0.06/'
    srm pass noRound base 's/minEdgeLen 0.03/minEdgeLen 0.2/'
    srm pass cellLimit base 's/cellLimit 200000/cellLimit 5000/'
    srm pass cellLimit0 base 's/cellLimit 200000/cellLimit 2000/'
    srm pass aniso base '' 's/(10 10 10)/(9 11 13)/'
    srm pass graded base '' 's/simpleGrading (1 1 1)/simpleGrading (2 0.5 1.5)/'
    srm pass binary base '' '' 's/^writeFormat .*/writeFormat binary;/'
    srm pass precision base '' '' 's/^writePrecision .*/writePrecision 12;/'
    # A second run on the refined mesh (mesh and refinementLevel in 0/).
    if [ -d "$S/of_ball/0/polyMesh" ]; then
        rm -rf "$S/again" && cp -r "$S/of_ball" "$S/again"
        srm pass again again 's/minEdgeLen 0.03/minEdgeLen 0.02/;s/cellLimit 200000/cellLimit 2000000/'
    fi
    echo "ok   snappyRefineMesh: $srm_ok runs identical"
    srm refuse cutLayers base 's/nCutLayers 0/nCutLayers 1/'
    srm refuse hanging base 's/selectHanging false/selectHanging true/'
    srm refuse geometric base 's/geometricCut no/geometricCut yes/'
    srm refuse writeMesh base 's/writeMesh false/writeMesh true/'
    srm fail pointOutside base 's/outsidePoints ((0.05 0.05 0.05))/outsidePoints ((1.5 0.5 0.5))/'
    srm control control base ''
    rm -rf "${S:?}"
fi

if selected foamToGMV; then
    S=$WORK/gmv-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    conv() {  # case startTime format
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object conversionProperties; }\nstartTime %s;\nvector U;\nformat %s;\ncells hex;\n' \
            "$2" "$3" >"$S/$1/constant/conversionProperties"
    }
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    conv cavity 0.2 ascii
    cp -r "$S/cavity" "$S/ieee" && conv ieee 0.2 ieeei4r8
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1)
    sed -i 's/^writePrecision .*/writePrecision 8;/' "$S/pitzDaily/system/controlDict"
    conv pitzDaily -1 ascii
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/poly"
    cat >"$S/poly/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c0; type cellSet; action new; source boxToCell; sourceInfo { box (0 0 -1) (0.05 0.05 1); } } );
DICT
    (cd "$S/poly" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 && refineHexMesh c0 -overwrite >/dev/null 2>&1)
    conv poly -1 ascii
    # Degenerate blocks: prisms + hexahedra, a tetrahedron, a pyramid + hexahedron.
    for c in prisms tet pyramid; do
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/$c"
        rm -rf "$S/$c/0" && mkdir -p "$S/$c/0"
        for f in p U; do
            [ $f = p ] && { cls=volScalarField; v=1.5; } || { cls=volVectorField; v='(1 2 3)'; }
            printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions [0 2 -2 0 0 0 0];\ninternalField uniform %s;\nboundaryField { walls { type zeroGradient; } }\n' \
                $cls $f "$v" >"$S/$c/0/$f"
        done
        conv $c -1 ascii
    done
    cat >"$S/prisms/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (1 0 0) (0.5 1 0) (0 0 1) (1 0 1) (0.5 1 1) (2 0 0) (2 0 1) );
blocks ( hex (0 1 2 2 3 4 5 5) (3 3 2) simpleGrading (1 1 1)
         hex (1 6 2 2 4 7 5 5) (3 3 2) simpleGrading (1 1 1) );
boundary ( walls { type wall; faces ( (0 1 4 3) (1 6 7 4) (6 2 5 7) (2 0 3 5) (0 2 2 1) (1 2 2 6) (3 4 5 5) (4 7 5 5) ); } );
DICT
    cat >"$S/tet/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (1 0 0) (0.5 1 0) (0.5 0.3 1) );
blocks ( hex (0 1 2 2 3 3 3 3) (1 1 1) simpleGrading (1 1 1) );
boundary ( walls { type wall; faces ( (0 1 3 3) (1 2 3 3) (2 0 3 3) (0 2 2 1) ); } );
DICT
    cat >"$S/pyramid/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0.5 0.5 1) (0 0 -1) (1 0 -1) (1 1 -1) (0 1 -1) );
blocks ( hex (0 1 2 3 4 4 4 4) (1 1 1) simpleGrading (1 1 1)
         hex (5 6 7 8 0 1 2 3) (1 1 1) simpleGrading (1 1 1) );
boundary ( walls { type wall; faces ( (0 1 4 4) (1 2 4 4) (2 3 4 4) (3 0 4 4) (5 8 7 6) (5 6 1 0) (6 7 2 1) (7 8 3 2) (8 5 0 3) ); } );
DICT
    for c in prisms tet pyramid; do (cd "$S/$c" && blockMesh >/dev/null 2>&1); done
    # Control: VelaCFD's copy has another pressure at the last time.
    cp -r "$S/cavity" "$S/cavityChanged"
    python3 - "$S/cavityChanged/0.5/p" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('(\n', s.index('internalField')) + 2
open(p, 'w').write(s[:i] + '1' + s[i:])
PY
    gm() {  # name case vela-case
        local n=$1 c=$2 vc=$3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && foamToGMV >../$n.log 2>&1) ||
            { echo "FAIL foamToGMV_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" foamToGMV >../$n.log 2>&1) ||
            { echo "FAIL foamToGMV_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1 f files
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        files=$(cd "$S/of/$n" && ls plotGMV.* 2>/dev/null) || true
        [ -n "$files" ] || ok=0
        [ "$(cd "$S/of/$n" && ls plotGMV.* 2>/dev/null)" = "$(cd "$S/vela/$n" && ls plotGMV.* 2>/dev/null)" ] || ok=0
        for f in $files; do cmp -s "$S/of/$n/$f" "$S/vela/$n/$f" || ok=0; done
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamToGMV_$n (must-fail control failed as it should)"
            else echo "FAIL foamToGMV_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamToGMV_$n"
        else echo "FAIL foamToGMV_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    gm cavity cavity cavity
    gm ieee ieee ieee
    gm pitzDaily pitzDaily pitzDaily
    gm poly poly poly
    gm prisms prisms prisms
    gm tet tet tet
    gm pyramid pyramid pyramid
    gm control cavity cavityChanged
    rm -rf "${S:?}"
fi

if selected foamDataToFluent; then
    S=$WORK/dtf-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    python3 - "$S/pitzDaily/system/controlDict" <<'PY'
import sys, re
p = sys.argv[1]
s = open(p).read()
s = s[:s.index('functions')]
s = re.sub(r'(?m)^endTime .*$', 'endTime 4;', s)
s = re.sub(r'(?m)^writeInterval .*$', 'writeInterval 2;', s)
open(p, 'w').write(s)
PY
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1 && simpleFoam >/dev/null 2>&1)
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object foamDataToFluentDict; }\np 1;\nU 2;\nk 3;\nnut 0;\nepsilon 4;\n' \
        >"$S/pitzDaily/system/foamDataToFluentDict"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/symmetry"
    (cd "$S/symmetry" && blockMesh >/dev/null 2>&1 &&
        sed -i '/fixedWalls/,/}/s/type *wall;/type symmetry;/; /inGroups/d' constant/polyMesh/boundary &&
        sed -i '/fixedWalls/,/}/s/type *zeroGradient;/type symmetry;/' 0/p &&
        sed -i '/fixedWalls/,/}/s/type *noSlip;/type symmetry;/' 0/U &&
        sed -i 's/^writePrecision .*/writePrecision 8;/' system/controlDict && icoFoam >/dev/null 2>&1)
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object foamDataToFluentDict; }\np 7;\nU -1;\n' \
        >"$S/symmetry/system/foamDataToFluentDict"
    # Transformed constraint values (wedge, symmetryPlane; symmetry above)
    # of a random velocity field: LadenburgJet60psi and forwardStep; parallel
    # cyclic values (interpolated with cyclicFvPatch weights) and header
    # warnings (0/nu.xy): boundaryWallFunctions.
    for t in compressible/rhoCentralFoam/LadenburgJet60psi compressible/rhoCentralFoam/forwardStep \
        incompressible/boundaryFoam/boundaryWallFunctions; do
        c=$(basename "$t")
        [ -d "$TUT/$t" ] || continue
        cp -r "$TUT/$t" "$S/$c"
        (cd "$S/$c" && { [ -d 0 ] || cp -r 0.orig 0; } && blockMesh >/dev/null 2>&1 && python3 - <<'PY'
import re, random
random.seed(7)
n = int(re.search(rb'nCells:\s*(\d+)', open('constant/polyMesh/owner', 'rb').read()).group(1))
s = open('0/U').read()
v = '\n'.join('(%r %r %r)' % tuple(random.uniform(-3, 3) for _ in range(3)) for _ in range(n))
s = re.sub(r'(?m)^internalField\s+[^;]*;', 'internalField nonuniform List<vector> %d\n(\n%s\n);' % (n, v), s, count=1)
open('0/U', 'w').write(s)
PY
        )
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object foamDataToFluentDict; }\nU 2;\n' \
            >"$S/$c/system/foamDataToFluentDict"
    done
    # Control: VelaCFD's copy has another pressure at the last time.
    cp -r "$S/pitzDaily" "$S/pitzDailyChanged"
    python3 - "$S/pitzDailyChanged/4/p" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('(\n', s.index('internalField')) + 2
open(p, 'w').write(s[:i] + '1' + s[i:])
PY
    df() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && foamDataToFluent "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamDataToFluent_$n: OpenFOAM failed"; fail=1; return; }
        (cd "$S/vela/$n" && "$BUILD/vela" foamDataToFluent "$@" >../$n.log 2>&1) ||
            { echo "FAIL foamDataToFluent_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; }
        local ok=1
        diff <(sed '1,/^\/\/ \* \* \*/d' "$S/of/$n.log" | sed "s|$S/of/$n|<case>|g") \
            <(sed "s|$S/vela/$n|<case>|g" "$S/vela/$n.log") >/dev/null || ok=0
        diff -r "$S/of/$n/fluentInterface" "$S/vela/$n/fluentInterface" >/dev/null 2>&1 || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   foamDataToFluent_$n (must-fail control failed as it should)"
            else echo "FAIL foamDataToFluent_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   foamDataToFluent_$n"
        else echo "FAIL foamDataToFluent_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    df pitzDaily pitzDaily pitzDaily
    df symmetry symmetry symmetry
    df latest symmetry symmetry -latestTime
    df range symmetry symmetry -time '0.1:0.3' -noZero
    [ -d "$S/LadenburgJet60psi" ] && df wedge LadenburgJet60psi LadenburgJet60psi
    [ -d "$S/forwardStep" ] && df symmetryPlane forwardStep forwardStep
    [ -d "$S/boundaryWallFunctions" ] && df cyclic boundaryWallFunctions boundaryWallFunctions
    df control pitzDaily pitzDailyChanged
    rm -rf "${S:?}"
fi

if selected singleCellMesh; then
    S=$WORK/scm-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cavity"
    (cd "$S/cavity" && blockMesh >/dev/null 2>&1 && icoFoam >/dev/null 2>&1)
    # A field only from 0.3 on (fixedValue list, inletOutlet without a
    # value), U missing at 0.2, tensor fields at 0.5.
    cp -r "$S/cavity" "$S/extra"
    (cd "$S/extra" && rm 0.2/U && python3 - <<'PY'
import re
s = open('0.3/p').read().replace('object      p;', 'object      T;')
s = re.sub(r'movingWall\s*\{[^}]*\}', 'movingWall { type fixedValue; value nonuniform List<scalar> 20('
           + ' '.join(str(0.5 + i * 0.01) for i in range(20)) + '); }', s)
s = re.sub(r'fixedWalls\s*\{[^}]*\}', 'fixedWalls { type inletOutlet; inletValue uniform 3; }', s)
open('0.3/T', 'w').write(s)
s = open('0.5/U').read()
i, j = s.index('internalField'), s.index('boundaryField')
vals = re.findall(r'\(([-\d.e ]+)\)', s[i:j])
for cls, name, nc, lt, b in (('volTensorField', 'gradU', 9, 'tensor', '1 2 3 4 5 6 7 8 9'),
                             ('volSymmTensorField', 'sU', 6, 'symmTensor', '1 2 3 4 5 6')):
    rows = []
    for v in vals:
        c = (v.split() * 3)[:nc]
        c[0] = repr(float(c[0]) + 1.5)
        rows.append('(' + ' '.join(c) + ')')
    h = s[:i].replace('volVectorField', cls).replace('object      U;', 'object      %s;' % name)
    t = ('internalField nonuniform List<%s> %d(%s);\nboundaryField\n{\n'
         '    movingWall { type fixedValue; value uniform (%s); }\n'
         '    fixedWalls { type calculated; value uniform (%s); }\n'
         '    frontAndBack { type empty; }\n}\n') % (lt, len(rows), ' '.join(rows), b, b)
    open('0.5/' + name, 'w').write(h + t)
PY
    )
    cp -r "$S/cavity" "$S/binary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/binary/system/controlDict"
    cp -r "$S/cavity" "$S/compressed"
    sed -i 's/^writeCompression .*/writeCompression on;/' "$S/compressed/system/controlDict"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pitzDaily"
    python3 - "$S/pitzDaily/system/controlDict" <<'PY'
import sys, re
p = sys.argv[1]
s = open(p).read()
s = s[:s.index('functions')]
s = re.sub(r'(?m)^endTime .*$', 'endTime 4;', s)
s = re.sub(r'(?m)^writeInterval .*$', 'writeInterval 2;', s)
open(p, 'w').write(s)
PY
    (cd "$S/pitzDaily" && blockMesh >/dev/null 2>&1 && simpleFoam >/dev/null 2>&1)
    cp -r "$S/cavity" "$S/zones"
    cat >"$S/zones/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0 0 -1) (0.05 0.05 1); }
    { name z1; type cellZoneSet; action new; source setToCellZone; set c1; }
    { name f1; type faceSet; action new; source cellToFace; set c1; option all; }
    { name fz; type faceZoneSet; action new; source setsToFaceZone; faceSet f1; cellSet c1; }
    { name p1; type pointSet; action new; source boxToPoint; box (0 0 -1) (0.03 0.03 1); }
    { name pz; type pointZoneSet; action new; source setToPointZone; set p1; }
);
DICT
    (cd "$S/zones" && topoSet >/dev/null 2>&1 && rm -rf constant/polyMesh/sets)
    # Control: VelaCFD's copy has another pressure at the last time.
    cp -r "$S/cavity" "$S/cavityChanged"
    python3 - "$S/cavityChanged/0.5/p" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('(\n', s.index('internalField')) + 2
open(p, 'w').write(s[:i] + '1' + s[i:])
PY
    sc() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && singleCellMesh "$@" >../$n.log 2>&1) ||
            { echo "FAIL singleCellMesh_$n: OpenFOAM failed"; fail=1; return; }
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" singleCellMesh "$@" >../$n.log 2>&1) || rc=$?
        if [ $rc = 2 ]; then echo "refused singleCellMesh_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then
            echo "FAIL singleCellMesh_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   singleCellMesh_$n (must-fail control failed as it should)"
            else echo "FAIL singleCellMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   singleCellMesh_$n"
        else echo "$res" | head -5; echo "FAIL singleCellMesh_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    sc cavity cavity cavity
    sc latest cavity cavity -latestTime
    sc binary binary binary
    sc compressed compressed compressed -latestTime
    sc extra extra extra
    sc range extra extra -time '0.25:0.45'
    sc constant extra extra -noZero -constant
    sc pitzDaily pitzDaily pitzDaily -latestTime
    sc zones zones zones
    # controlDict libs (patch types in their library form, a 0-face wall
    # function patch) and flowRateInletVelocity without a value.
    cp -r "$TUT/incompressible/overPimpleDyMFoam/simpleRotor" "$S/rotor"
    (cd "$S/rotor" && { [ -d 0 ] || cp -r 0.orig 0; } && blockMesh >/dev/null 2>&1)
    sc libForms rotor rotor
    cp -r "$TUT/compressible/rhoSimpleFoam/squareBend" "$S/squareBend"
    (cd "$S/squareBend" && { [ -d 0 ] || cp -r 0.orig 0; } && blockMesh >/dev/null 2>&1)
    sc flowRateNoValue squareBend squareBend
    # Cyclic patches (kept as read; cyclic patch fields write only their type).
    cp -r "$TUT/incompressible/boundaryFoam/boundaryWallFunctions" "$S/cyclic"
    (cd "$S/cyclic" && blockMesh >/dev/null 2>&1 && rm -f 0/*.xy && python3 - <<'PY'
import re
s = open('0/k').read()
s = re.sub(r'front\s*\{[^}]*\}', 'front { type cyclic; value nonuniform List<scalar> 80(%s); }'
           % ' '.join(str(0.1 + i * 0.01) for i in range(80)), s)
s = re.sub(r'back\s*\{[^}]*\}', 'back { type cyclic; value uniform 3; }', s)
open('0/k', 'w').write(s)
PY
    )
    sc cyclic cyclic cyclic
    cp -r "$S/cyclic" "$S/cyclicBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/cyclicBinary/system/controlDict"
    sc cyclicBinary cyclicBinary cyclicBinary
    sc control cavity cavityChanged -latestTime
    rm -rf "${S:?}"
fi

if selected surfaceMeshImport || selected surfaceMeshExport; then
    S=$WORK/smi-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/base"
    cp "$TUT/resources/geometry/building_wtc2.obj" "$TUT/resources/geometry/flange.stl.gz" "$S/base/"
    cp -r "$S/base" "$S/noTime" && rm -rf "${S:?}/noTime/0"
    for v in "binary off" "ascii on" "binary on"; do
        set -- $v
        cp -r "$S/base" "$S/fmt_$1_$2"
        sed -i "s/^writeFormat .*/writeFormat $1;/; s/^writeCompression .*/writeCompression $2;/;
                s/^writePrecision .*/writePrecision 12;/" "$S/fmt_$1_$2/system/controlDict"
    done
    # Export inputs, written by OpenFOAM: 0/surfaces/bld, a binary
    # 0/surfaces/default, points in -1 with faces in constant.
    cp -r "$S/base" "$S/exp"
    (cd "$S/exp" && surfaceMeshImport building_wtc2.obj -name bld >/dev/null 2>&1 &&
        surfaceMeshImport flange.stl.gz -scaleIn 0.001 >/dev/null 2>&1 &&
        surfaceMeshImport flange.stl.gz -name fl >/dev/null 2>&1 && mkdir -p constant/surfaces ./-1/surfaces/fl/surfMesh &&
        mv 0/surfaces/fl constant/surfaces/ && cp constant/surfaces/fl/surfMesh/points ./-1/surfaces/fl/surfMesh/ &&
        sed -i '0,/^([-0-9]/{/^([-0-9]/s/^([^ ]*/(1.5/}' ./-1/surfaces/fl/surfMesh/points)
    cp -r "$S/fmt_binary_off" "$S/expBin"
    (cd "$S/expBin" && surfaceMeshImport flange.stl.gz >/dev/null 2>&1)
    # Controls: VelaCFD's copies have another input.
    cp -r "$S/base" "$S/baseChanged"
    sed -i '0,/^v /s/^v \([^ ]*\)/v 0.5/' "$S/baseChanged/building_wtc2.obj"
    cp -r "$S/exp" "$S/expChanged"
    sed -i '0,/^([-0-9]/{/^([-0-9]/s/^([^ ]*/(0.5/}' "$S/expChanged/0/surfaces/bld/surfMesh/points"
    sm() {  # tool name case vela-case args...
        local tool=$1 n=$2 c=$3 vc=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && $tool "$@" >../$n.log 2>&1) || { echo "FAIL ${tool}_$n: OpenFOAM failed"; fail=1; return; }
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" $tool "$@" >../$n.log 2>&1) || rc=$?
        if [ $rc = 2 ]; then echo "refused ${tool}_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL ${tool}_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed '1,/^\/\/ \* \* \*/d; s|'"$S/of/$n"'|CASE|' "$S/of/$n.log") \
            <(sed 's|'"$S/vela/$n"'|CASE|' "$S/vela/$n.log") >/dev/null || ok=0
        sed -i '/^# Wavefront OBJ file written/d' "$S"/of/$n/*.obj "$S"/vela/$n/*.obj 2>/dev/null || true
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   ${tool}_$n (must-fail control failed as it should)"
            else echo "FAIL ${tool}_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   ${tool}_$n"
        else echo "$res" | head -5; echo "FAIL ${tool}_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    if selected surfaceMeshImport; then
        sm surfaceMeshImport obj base base building_wtc2.obj -name bld
        sm surfaceMeshImport stl base base flange.stl.gz -scaleIn 2 -scaleOut 0.001
        sm surfaceMeshImport noTime noTime noTime flange.stl.gz -name fl
        sm surfaceMeshImport binary fmt_binary_off fmt_binary_off flange.stl.gz
        sm surfaceMeshImport compressed fmt_ascii_on fmt_ascii_on building_wtc2.obj
        sm surfaceMeshImport binaryCompressed fmt_binary_on fmt_binary_on flange.stl.gz
        sm surfaceMeshImport control base baseChanged building_wtc2.obj -name bld
    fi
    if selected surfaceMeshExport; then
        sm surfaceMeshExport obj exp exp -name bld out.obj
        sm surfaceMeshExport stl exp exp -name bld out.stl -scaleIn 3 -scaleOut 0.5
        sm surfaceMeshExport default exp exp flange.obj
        sm surfaceMeshExport instances exp exp -name fl fl.stl
        sm surfaceMeshExport binary expBin expBin f.obj
        sm surfaceMeshExport control exp expChanged -name bld out.obj
    fi
    rm -rf "${S:?}"
fi

if selected postChannel; then
    S=$WORK/pc-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$S/ch"
    (cd "$S/ch" && rm -rf 0.orig && blockMesh >/dev/null 2>&1 && mkdir -p 200 && cp 0/U* 200/)
    # Synthetic averaged fields (any values do: postChannel only averages).
    mkfields() {  # case time scale
        python3 - "$@" <<'PY'
import re, sys, math, os
case, t, seed = sys.argv[1], sys.argv[2], float(sys.argv[3])
nc = int(re.search(r'nCells:\s*(\d+)', open(case + '/constant/polyMesh/owner').read()).group(1))
pt = re.findall(r'\n\s+(\w+)\s*\{[^}]*?type\s+(\w+);', open(case + '/constant/polyMesh/boundary').read())
os.makedirs(case + '/' + t, exist_ok=True)
def write(name, cls, n, f):
    lt = {1: 'scalar', 3: 'vector', 6: 'symmTensor'}[n]
    zero = '0' if n == 1 else '(' + ' '.join(['0'] * n) + ')'
    vals = [repr(f(i)) if n == 1 else '(' + ' '.join(repr(x) for x in f(i)) + ')' for i in range(nc)]
    s = ('FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions [0 2 -2 0 0 0 0];\n'
         'internalField nonuniform List<%s> %d(%s);\nboundaryField\n{\n') % (cls, name, lt, nc, ' '.join(vals))
    for p, ty in pt:
        s += ('    %s { type cyclic; }\n' % p) if ty == 'cyclic' else ('    %s { type calculated; value uniform %s; }\n' % (p, zero))
    open('%s/%s/%s' % (case, t, name), 'w').write(s + '}\n')
write('UMean', 'volVectorField', 3,
      lambda i: (seed * (1.5 + math.sin(i * 0.0137)), 0.1 * math.cos(i * 0.021), 0.01 * ((i * 7) % 13 - 6)))
write('UPrime2Mean', 'volSymmTensorField', 6,
      lambda i: (0.2 + 0.1 * math.sin(i * 0.003), 0.01 * math.cos(i * 0.5), -0.02 * math.sin(i * 0.11),
                 0.05 + 0.01 * math.cos(i * 0.007), 0.001 * i % 3, -0.03 + 0.04 * math.sin(i * 0.013)))
write('pPrime2Mean', 'volScalarField', 1, lambda i: 0.001 * (i % 17) + 0.3 * math.sin(i * 0.0001))
PY
    }
    mkfields "$S/ch" 600 2.0
    mkfields "$S/ch" 1000 1.0
    variant() {  # name graphFormat precision symmetric component patches...
        local n=$1 gf=$2 pr=$3 sy=$4 co=$5
        shift 5
        cp -r "$S/ch" "$S/$n"
        sed -i "s/^writePrecision .*/writePrecision $pr;/" "$S/$n/system/controlDict"
        echo "graphFormat $gf;" >>"$S/$n/system/controlDict"
        sed -i "s/^patches .*/patches ( $* );/; s/^component .*/component $co;/; s/^symmetric .*/symmetric $sy;/" \
            "$S/$n/constant/postChannelDict"
    }
    variant gnuplot gnuplot 10 false y bottomWall
    variant xmgr xmgr 6 true y topWall
    variant jplot jplot 8 false x inout1_half0 inout2_half0
    variant raw raw 12 false z sides1_half0 sides2_half0
    # Control: VelaCFD's copy has another UMean at 1000.
    cp -r "$S/ch" "$S/chChanged"
    mkfields "$S/chChanged" 1000 1.001
    pc() {  # name case vela-case args...
        local n=$1 c=$2 vc=$3
        shift 3
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        (cd "$S/of/$n" && postChannel "$@" >../$n.log 2>&1) || { echo "FAIL postChannel_$n: OpenFOAM failed"; fail=1; return; }
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" postChannel "$@" >../$n.log 2>&1) || rc=$?
        if [ $rc = 2 ]; then echo "refused postChannel_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL postChannel_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        diff -r "$S/of/$n/graphs" "$S/vela/$n/graphs" >/dev/null 2>&1 || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   postChannel_$n (must-fail control failed as it should)"
            else echo "FAIL postChannel_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   postChannel_$n"
        else echo "FAIL postChannel_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    pc channel ch ch
    pc latest ch ch -latestTime
    pc gnuplot gnuplot gnuplot
    pc xmgr xmgr xmgr -time 600
    pc cyclicX jplot jplot
    pc cyclicZ raw raw -noZero
    pc control ch chChanged -latestTime
    rm -rf "${S:?}"
fi

if selected refineWallLayer; then
    S=$WORK/rwl-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    (cd "$S/cav" && blockMesh >/dev/null 2>&1)
    cp -r "$S/cav" "$S/cs"
    cat >"$S/cs/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c0; type cellSet; action new; source boxToCell; box (0 0.05 -1) (0.05 1 1); } );
EOF
    (cd "$S/cs" && topoSet >/dev/null 2>&1)
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pd"
    (cd "$S/pd" && blockMesh >/dev/null 2>&1)
    mkdir -p "$S/box/system"
    cp "$S/cav/system/controlDict" "$S/cav/system/fvSchemes" "$S/cav/system/fvSolution" "$S/box/system/"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (5 4 3) simpleGrading (1 2 1));
boundary (
 bottom { type wall; faces ((0 3 2 1)); }
 top { type patch; faces ((4 5 6 7)); }
 sides { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOF
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/cav" "$S/cavChanged"
    sed -i '0,/^(0 0 0)$/{/^(0 0 0)$/s//(0 0 1e-6)/}' "$S/cavChanged/constant/polyMesh/points"
    # Refusal: a cyclic pair.
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$S/ch"
    (cd "$S/ch" && blockMesh >/dev/null 2>&1)
    rw() {  # name case vela-case expect(pass|refuse) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" refineWallLayer "$@" >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   refineWallLayer_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL refineWallLayer_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        (cd "$S/of/$n" && refineWallLayer "$@" >../$n.log 2>&1) || { echo "FAIL refineWallLayer_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused refineWallLayer_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL refineWallLayer_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   refineWallLayer_$n (must-fail control failed as it should)"
            else echo "FAIL refineWallLayer_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   refineWallLayer_$n"
        else echo "$res" | head -5; echo "FAIL refineWallLayer_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    rw cavity cav cav pass '(movingWall)' 0.3
    rw regex cav cav pass '("fixed.*")' 0.5
    rw overwrite cav cav pass '(movingWall)' 0.1 -overwrite
    rw empty cav cav pass '(frontAndBack)' 0.5
    rw useSet cs cs pass '(movingWall)' 0.3 -useSet c0
    rw useSetOverwrite cs cs pass '(movingWall)' 0.3 -useSet c0 -overwrite
    rw group pd pd pass '(wall)' 0.3
    rw twoPatches pd pd pass '(upperWall inlet)' 0.25
    rw box box box pass '(bottom)' 0.4
    rw boxGroup box box pass '(wall)' 0.3
    rw boxOpposite box box pass '(bottom top)' 0.5 -overwrite
    rw cyclic ch ch refuse '(topWall)' 0.3
    rw unknown cav cav refuse '(movingWall nothing)' 0.3
    rw control cav cavChanged pass '(movingWall)' 0.3
    rm -rf "${S:?}"
fi

if selected splitCells; then
    S=$WORK/split-cells-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # refined <dir> <blockMesh cells> <box max> <directions>: the cavity at
    # the given resolution with the cells in a corner box cut by refineMesh,
    # so that their neighbours have flat (180 degree) face pairs.
    refined() {
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$1"
        sed -i "s/(20 20 1)/($2)/" "$1/system/blockMeshDict"
        cat >"$1/system/topoSetDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c0; type cellSet; action new; source boxToCell; box (0 0 -1) ($3); } );
EOF
        cat >"$1/system/refineMeshDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set c0; coordinateSystem global; globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions ($4); useHexTopology no; geometricCut yes; writeMesh no;
EOF
        (cd "$1" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 &&
            refineMesh -dict system/refineMeshDict -overwrite >/dev/null 2>&1)
    }
    refined "$S/cav" "4 4 1" "0.05 0.05 1" "tan1 tan2"
    refined "$S/box" "4 4 4" "0.05 0.05 0.05" "tan1 tan2 normal"
    sed -i 's/^convertToMeters.*/convertToMeters 0.1;/; s/type empty;/type wall;/' "$S/box/system/blockMeshDict"
    rm -rf "$S/box/constant/polyMesh"
    (cd "$S/box" && blockMesh >/dev/null 2>&1 && topoSet >/dev/null 2>&1 &&
        refineMesh -dict system/refineMeshDict -overwrite >/dev/null 2>&1)
    cp -r "$S/box" "$S/boxSet"
    cat >"$S/boxSet/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name pick; type cellSet; action new; source boxToCell; box (0 0 0) (0.08 0.06 0.1); } );
EOF
    (cd "$S/boxSet" && topoSet >/dev/null 2>&1)
    # A sheared box: its hex cells have 121 degree edges.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/shear"
    python3 - "$S/shear/system/blockMeshDict" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
s = s.replace('(20 20 1)', '(4 4 4)').replace('type empty;', 'type wall;')
s = re.sub(r'convertToMeters\s+[^;]+;', 'convertToMeters 0.1;', s)
i = s.index('vertices'); j = s.index(');', i)
def f(m):
    x, y, z = map(float, m.group(1).split())
    return '(%g %g %g)' % (x - 0.6 * y + 0.1 * z, y, z)
open(p, 'w').write(s[:i] + re.sub(r'\(([-\d.e ]+)\)', f, s[i:j]) + s[j:])
PY
    (cd "$S/shear" && blockMesh >/dev/null 2>&1)
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/cav" "$S/cavChanged"
    sed -i '0,/^(0 0 0)$/{/^(0 0 0)$/s//(0 0 1e-6)/}' "$S/cavChanged/constant/polyMesh/points"
    # The box with cell, face and point zones.
    cp -r "$S/box" "$S/boxZones"
    cat >"$S/boxZones/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name cz; type cellSet; action new; source boxToCell; box (0 0 0) (0.06 0.05 0.1); }
 { name fz; type faceSet; action new; source boxToFace; box (0 0 0) (0.07 0.1 0.1); }
 { name fz; type faceSet; action subset; source cellToFace; set cz; option all; }
 { name fzs; type faceZoneSet; action new; source setsToFaceZone; faceSet fz; cellSet cz; }
 { name pz; type pointSet; action new; source boxToPoint; box (0 0 0) (0.03 0.1 0.1); }
);
EOF
    (cd "$S/boxZones" && topoSet >/dev/null 2>&1 && rm -f constant/polyMesh/sets/c0 constant/polyMesh/sets/refinedCells \
        constant/polyMesh/sets/fz && setsToZones -noFlipMap >/dev/null 2>&1)
    # Refusals: a cyclic pair; cells in two zones.
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$S/ch"
    (cd "$S/ch" && blockMesh >/dev/null 2>&1)
    cp -r "$S/cav" "$S/zoned"
    (cd "$S/zoned" && setsToZones >/dev/null 2>&1)
    sc() {  # name case vela-case expect(pass|refuse) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" splitCells "$@" >../$n.log 2>../$n.err) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   splitCells_$n (refused: $(tail -1 "$S/vela/$n.err"))"
            else echo "FAIL splitCells_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        # OpenFOAM's warnings (stderr) are left out of the log comparison.
        (cd "$S/of/$n" && splitCells "$@" >../$n.log 2>../$n.err) || { echo "FAIL splitCells_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused splitCells_$n: $(tail -1 "$S/vela/$n.err")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL splitCells_$n: vela failed:"; tail -3 "$S/vela/$n.err"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   splitCells_$n (must-fail control failed as it should)"
            else echo "FAIL splitCells_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   splitCells_$n"
        else echo "$res" | head -5; echo "FAIL splitCells_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    sc cavity cav cav pass 170
    sc cavityOverwrite cav cav pass 170 -overwrite
    sc cavityGeometry cav cav pass 170 -geometry
    sc cavityTol cav cav pass 170 -tol 0.05 -overwrite
    sc box box box pass 170
    sc boxAngle box box pass 175 -overwrite
    sc boxGeometry box box pass 170 -geometry -overwrite
    sc boxSet boxSet boxSet pass 170 -set pick
    sc boxSetOverwrite boxSet boxSet pass 150 -set pick -overwrite
    sc shear shear shear pass 100 -overwrite
    sc shearNewTime shear shear pass 100
    sc shearGeometry shear shear pass 100 -geometry
    sc boxZones boxZones boxZones pass 170
    sc cyclic ch ch refuse 170
    sc zones zoned zoned refuse 170
    sc control cav cavChanged pass 170
    rm -rf "${S:?}"
fi

if selected pdfPlot; then
    S=$WORK/pdf-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    pdfcase() {  # name graphFormat writePrecision pdfDict-lines...
        local n=$1 fm=$2 wp=$3
        shift 3
        mkdir -p "$S/$n/system" "$S/$n/constant"
        cp "$TUT/incompressible/icoFoam/cavity/cavity/system/controlDict" "$S/$n/system/"
        sed -i "s/^writePrecision .*/writePrecision  $wp;/" "$S/$n/system/controlDict"
        echo "graphFormat $fm;" >>"$S/$n/system/controlDict"
        { echo 'FoamFile { version 2.0; format ascii; class dictionary; object pdfDict; }'; printf '%s\n' "$@"; } \
            >"$S/$n/constant/pdfDict"
    }
    pdfcase rosinRammler raw 6 'nIntervals 20;' 'nSamples 1500;' 'writeData true;' 'type RosinRammler;' \
        'RosinRammlerDistribution { minValue 1e-06; maxValue 0.00015; d 0.00015; n 3; }'
    pdfcase uniform raw 6 'nIntervals 10;' 'nSamples 2000;' 'writeData false;' 'type uniform;' \
        'uniformDistribution { minValue 0.1; maxValue 2; }'
    pdfcase normal gnuplot 12 'nIntervals 25;' 'nSamples 5000;' 'writeData true;' 'type normal;' \
        'normalDistribution { expectation 1; variance 0.3; minValue 0.2; maxValue 1.9; }'
    pdfcase exponential xmgr 8 'nIntervals 15;' 'nSamples 3000;' 'writeData true;' 'type exponential;' \
        'exponentialDistribution { lambda 2; minValue 0; maxValue 3; }'
    pdfcase general jplot 6 'nIntervals 12;' 'nSamples 4000;' 'writeData true;' 'type general;' \
        'generalDistribution { distribution ((0 0) (1 2) (2 3) (3 1) (4 0.5) (5 0)); }'
    pdfcase massRosinRammler raw 6 'nIntervals 12;' 'nSamples 400;' 'writeData true;' 'type massRosinRammler;' \
        'massRosinRammlerDistribution { minValue 1e-6; maxValue 1e-4; d 5e-5; n 3; }'
    # Control: VelaCFD's copy has another RosinRammler exponent.
    cp -r "$S/rosinRammler" "$S/rosinRammlerChanged"
    sed -i 's/ n 3;/ n 3.001;/' "$S/rosinRammlerChanged/constant/pdfDict"
    pp() {  # name case vela-case expect(pass|refuse)
        local n=$1 c=$2 vc=$3 expect=$4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" pdfPlot >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   pdfPlot_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL pdfPlot_$n: expected a refusal, got exit $rc"; fail=1; fi
            return
        fi
        (cd "$S/of/$n" && pdfPlot >../$n.log 2>&1) || { echo "FAIL pdfPlot_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused pdfPlot_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL pdfPlot_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log" | sed 's|'"$S/of/$n"'|CASE|') \
            <(sed 's|'"$S/vela/$n"'|CASE|' "$S/vela/$n.log") >/dev/null || ok=0
        diff -r "$S/of/$n/pdf" "$S/vela/$n/pdf" >/dev/null 2>&1 || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   pdfPlot_$n (must-fail control failed as it should)"
            else echo "FAIL pdfPlot_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   pdfPlot_$n"
        else echo "FAIL pdfPlot_$n differs"; fail=1; fi
    }
    for n in rosinRammler uniform normal exponential general; do pp $n $n $n pass; done
    pp massRosinRammler massRosinRammler massRosinRammler refuse
    pp control rosinRammler rosinRammlerChanged pass
    rm -rf "${S:?}"
fi

if selected PDRMesh; then
    S=$WORK/pdrmesh-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/combustion/PDRFoam/flamePropagationWithObstacles" "$S/fp"
    (cd "$S/fp" && rm -rf 0 && cp -r 0.orig 0 && blockMesh >/dev/null 2>&1 && changeDictionary >/dev/null 2>&1 &&
        topoSet >/dev/null 2>&1)
    # No coupled baffles (the cyclic patches stay empty).
    cp -r "$S/fp" "$S/noCoupled"
    sed -i '/^coupledFaces/,/^}/c coupledFaces { }' "$S/noCoupled/system/PDRMeshDict"
    cp -r "$S/fp" "$S/binary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/binary/system/controlDict"
    cp -r "$S/fp" "$S/compressed"
    sed -i 's/^writePrecision .*/writePrecision 12;/' "$S/compressed/system/controlDict"
    echo 'writeCompression on;' >>"$S/compressed/system/controlDict"
    # Refusal: a patch type VelaCFD does not map onto the exposed faces.
    cp -r "$S/fp" "$S/totalP"
    sed -i '0,/waveTransmissive/s//totalPressure; p0 uniform 100000/' "$S/totalP/0/p"
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/fp" "$S/fpChanged"
    sed -i '0,/^(0 0 0)$/{/^(0 0 0)$/s//(0 0 1e-6)/}' "$S/fpChanged/constant/polyMesh/points"
    pm() {  # name case vela-case expect(pass|refuse) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" PDRMesh "$@" >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   PDRMesh_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL PDRMesh_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        (cd "$S/of/$n" && PDRMesh "$@" >../$n.log 2>&1) || { echo "FAIL PDRMesh_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused PDRMesh_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL PDRMesh_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log") "$S/vela/$n.log" >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   PDRMesh_$n (must-fail control failed as it should)"
            else echo "FAIL PDRMesh_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   PDRMesh_$n"
        else echo "$res" | head -5; echo "FAIL PDRMesh_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    pm overwrite fp fp pass -overwrite
    pm twoTimes fp fp pass
    pm noCoupled noCoupled noCoupled pass -overwrite
    pm binary binary binary pass
    pm compressed compressed compressed pass -overwrite
    pm totalPressure totalP totalP refuse -overwrite
    pm control fp fpChanged pass -overwrite
    rm -rf "${S:?}"
fi

if selected collapseEdges; then
    S=$WORK/collapse-edges-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # The biconic tutorial: datToFoam points, edges on the axis collapse.
    cp -r "$TUT/compressible/rhoCentralFoam/biconic25-55Run35" "$S/bic"
    (cd "$S/bic" && blockMesh >/dev/null 2>&1 && datToFoam grid256.dat >/dev/null 2>&1 &&
        cat constant/pointsHeader constant/points.tmp >constant/polyMesh/points)
    ce_box() {  # dir vertices-and-blocks minimumEdgeLength maximumMergeAngle
        mkdir -p "$S/$1/system"
        cp "$TUT/incompressible/icoFoam/cavity/cavity/system/"{controlDict,fvSchemes,fvSolution} "$S/$1/system/"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n%s\n' "$2" \
            >"$S/$1/system/blockMeshDict"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object collapseDict; }\n%s\n' \
            "collapseEdgesCoeffs { minimumEdgeLength $3; maximumMergeAngle $4; }" >"$S/$1/system/collapseDict"
        (cd "$S/$1" && blockMesh >/dev/null 2>&1)
    }
    # Three blocks, the middle one 1e-8 thick: collapses that would
    # collapse cells are undone, one edge goes.
    ce_box thin 'vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1)
 (1.00000001 0 0) (1.00000001 1 0) (1.00000001 0 1) (1.00000001 1 1) (2 0 0) (2 1 0) (2 0 1) (2 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (3 2 2) simpleGrading (1 1 1) hex (1 8 9 2 5 10 11 6) (1 2 2) simpleGrading (1 1 1)
 hex (8 12 13 9 10 14 15 11) (2 2 2) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (12 13 15 14)); }
 sides { type patch; faces ((0 1 5 4) (1 8 10 5) (8 12 14 10) (3 7 6 2) (2 6 11 9) (9 11 15 13) (0 3 2 1)
 (1 2 9 8) (8 9 13 12) (4 5 6 7) (5 10 11 6) (10 14 15 11)); } );' 1e-6 30
    # A block with a degenerate edge: strings of short edges.
    ce_box deg 'vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1e-8));
blocks (hex (0 1 2 3 4 5 6 7) (4 4 4) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5)); }
 sides { type patch; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );' 0.2 10
    # ... with sets (indirectPatchFaces included), renumbered in place.
    cp -r "$S/deg" "$S/degSets"
    cat >"$S/degSets/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name c0; type cellSet; action new; source boxToCell; box (0 0.5 0) (0.6 1 1); }
 { name f0; type faceSet; action new; source boxToFace; box (0 0.5 0) (0.6 1 1); }
 { name p0; type pointSet; action new; source boxToPoint; box (0 0.5 0) (0.6 1 1); }
 { name indirectPatchFaces; type faceSet; action new; source patchToFace; patch walls; }
);
EOF
    (cd "$S/degSets" && topoSet >/dev/null 2>&1)
    # ... with cell, face (flipped too) and point zones, renumbered.
    cp -r "$S/deg" "$S/degZones"
    cat >"$S/degZones/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name c0; type cellSet; action new; source boxToCell; box (0 0.5 0) (0.6 1 1); }
 { name cz; type cellZoneSet; action new; source setToCellZone; set c0; }
 { name f0; type faceSet; action new; source boxToFace; box (0 0.3 0) (0.8 1 1); }
 { name fz; type faceZoneSet; action new; source setAndNormalToFaceZone; faceSet f0; normal (0 1 0); }
 { name p0; type pointSet; action new; source boxToPoint; box (0 0.5 0) (0.6 1 1); }
 { name pz; type pointZoneSet; action new; source setToPointZone; set p0; }
);
EOF
    (cd "$S/degZones" && topoSet >/dev/null 2>&1 && rm -rf constant/polyMesh/sets)
    # ... with point priorities (masters by priority).
    cp -r "$S/deg" "$S/degPriority"
    mkdir -p "$S/degPriority/0"
    python3 - "$S/degPriority/0/pointPriority" <<'EOF'
import sys
n = 125
v = [(i * 7) % 5 - 2 for i in range(n)]
open(sys.argv[1], 'w').write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       labelList;\n'
                             '    location    "0";\n    object      pointPriority;\n}\n\n' + str(n) + '\n(\n'
                             + '\n'.join(map(str, v)) + '\n)\n')
EOF
    # Points inserted into edges: in-line ones merge, a kinked one stays.
    ce_box merge 'vertices ((0 0 0) (3 0 0) (3 2 0) (0 2 0) (0 0 1) (3 0 1) (3 2 1) (0 2 1));
blocks (hex (0 1 2 3 4 5 6 7) (3 2 2) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5)); }
 sides { type patch; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );' 1e-6 10
    python3 - "$S/merge" 0 1 0 1 2 0.3 17 18 0.01 <<'EOF'
import sys, re
pm = sys.argv[1] + '/constant/polyMesh/'
def rd(f):
    t = open(pm + f).read()
    i = t.index('(', t.index('// * *'))
    j = t.rindex(')')
    return t[:i], t[i + 1:j], t[j + 1:]
h, b, tail = rd('points')
P = [list(map(float, x.split())) for x in re.findall(r'\(([^()]*)\)', b)]
hf, bf, tf = rd('faces')
F = [list(map(int, x.split())) for x in re.findall(r'\d+\(([^()]*)\)', bf)]
a = sys.argv[2:]
for k in range(0, len(a), 3):
    p, q, off = int(a[k]), int(a[k + 1]), float(a[k + 2])
    m = [(P[p][i] + P[q][i]) / 2 for i in range(3)]
    m[2] += off
    P.append(m)
    for f in F:
        for i in range(len(f)):
            if {f[i], f[(i + 1) % len(f)]} == {p, q}:
                f.insert(i + 1, len(P) - 1)
                break
def wr(fn, hdr, items, tail):
    hdr = hdr[:hdr.rindex('\n', 0, len(hdr) - 1)] + '\n'
    open(pm + fn, 'w').write(hdr + str(len(items)) + '\n(\n' + ''.join(items) + ')\n' + tail)
wr('points', h, ['(%.17g %.17g %.17g)\n' % tuple(p) for p in P], tail)
wr('faces', hf, ['%d(%s)\n' % (len(f), ' '.join(map(str, f))) for f in F], tf)
EOF
    # Face collapsing (collapseFacesCoeffs as the foamyHexMesh tutorials),
    # with and without mesh-quality control.
    ce_faces() {  # dir controlMeshQuality(on|off)
        cp "$TUT/mesh/foamyHexMesh/blob/system/meshQualityDict" "$S/$1/system/"
        local edges
        edges=$(grep '^collapseEdgesCoeffs' "$S/$1/system/collapseDict")
        cat >"$S/$1/system/collapseDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object collapseDict; }
controlMeshQuality $2;
$edges
collapseFacesCoeffs { initialFaceLengthFactor 0.5; maxCollapseFaceToPointSideLengthCoeff 0.3;
    allowEarlyCollapseToPoint on; allowEarlyCollapseCoeff 0.2; guardFraction 0.1; }
controlMeshQualityCoeffs { #include "meshQualityDict"
    edgeReductionFactor 0.5; faceReductionFactor 0.5; maximumSmoothingIterations 2;
    maximumIterations 10; maxPointErrorCount 3; }
EOF
    }
    # A 0.01 thick middle block: its side faces are slivers (collapsed to
    # edges; the axis-aligned squares print OpenFOAM's complex-eigenvalue
    # warnings).
    ce_box thinFaces 'vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1)
 (1.01 0 0) (1.01 1 0) (1.01 0 1) (1.01 1 1) (2 0 0) (2 1 0) (2 0 1) (2 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (3 2 2) simpleGrading (1 1 1) hex (1 8 9 2 5 10 11 6) (1 2 2) simpleGrading (1 1 1)
 hex (8 12 13 9 10 14 15 11) (2 2 2) simpleGrading (1 1 1));
boundary ( walls { type wall; faces ((0 4 7 3) (12 13 15 14)); }
 sides { type patch; faces ((0 1 5 4) (1 8 10 5) (8 12 14 10) (3 7 6 2) (2 6 11 9) (9 11 15 13) (0 3 2 1)
 (1 2 9 8) (8 9 13 12) (4 5 6 7) (5 10 11 6) (10 14 15 11)); } );' 1e-6 30
    ce_faces thinFaces off
    cp -r "$S/thinFaces" "$S/thinFacesQuality" && ce_faces thinFacesQuality on
    cp -r "$S/degSets" "$S/degFaces" && ce_faces degFaces on
    # Vela's own foamyHexMesh blob mesh, collapsed as the tutorial does
    # (-latestTime -collapseFaces, then -collapseFaceSet indirectPatchFaces
    # on the result).
    cp -r "$TUT/mesh/foamyHexMesh/blob" "$S/blob" && chmod -R u+w "$S/blob"
    cp "$TUT/resources/geometry/blob.stl.gz" "$S/blob/constant/triSurface/"
    (cd "$S/blob" && "$BUILD/vela" foamyHexMesh >log.foamyHexMesh 2>&1 && rm -f log.foamyHexMesh) ||
        { echo "FAIL collapseEdges_blob: vela foamyHexMesh failed"; fail=1; }
    cp -r "$S/blob" "$S/blob1" && (cd "$S/blob1" && collapseEdges -latestTime -collapseFaces >/dev/null 2>&1)
    # pitzDaily: every short edge would collapse a cell.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pd"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object collapseDict; }\n%s\n' \
        "collapseEdgesCoeffs { minimumEdgeLength 6e-4; maximumMergeAngle 10; }" >"$S/pd/system/collapseDict"
    (cd "$S/pd" && blockMesh >/dev/null 2>&1)
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/deg" "$S/degChanged"
    sed -i '0,/^(1 1 1)$/{/^(1 1 1)$/s//(1 1 1.001)/}' "$S/degChanged/constant/polyMesh/points"
    ce() {  # name case vela-case expect(pass|refuse) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" collapseEdges "$@" >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   collapseEdges_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL collapseEdges_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        (cd "$S/of/$n" && collapseEdges "$@" >../$n.log 2>&1) || { echo "FAIL collapseEdges_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused collapseEdges_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL collapseEdges_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log" | grep -v '^ExecutionTime') \
            <(grep -v '^ExecutionTime' "$S/vela/$n.log") >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   collapseEdges_$n (must-fail control failed as it should)"
            else echo "FAIL collapseEdges_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   collapseEdges_$n"
        else echo "$res" | head -5; echo "FAIL collapseEdges_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    ce biconic bic bic pass -overwrite
    ce biconicTime bic bic pass
    ce thin thin thin pass -overwrite
    ce deg deg deg pass -overwrite
    ce degSets degSets degSets pass
    ce degZones degZones degZones pass -overwrite
    ce degPriority degPriority degPriority pass -overwrite
    ce merge merge merge pass -overwrite
    ce pitzDaily pd pd pass -overwrite
    ce thinFaces thinFaces thinFaces pass -collapseFaces -overwrite
    ce thinFacesQuality thinFacesQuality thinFacesQuality pass -collapseFaces -overwrite
    ce degFaces degFaces degFaces pass -collapseFaces
    ce degFaceSet degFaces degFaces pass -collapseFaceSet indirectPatchFaces -overwrite
    ce blobCollapseFaces blob blob pass -latestTime -collapseFaces
    ce blobCollapseFacesOverwrite blob blob pass -latestTime -collapseFaces -overwrite
    ce blobCollapseFaceSet blob1 blob1 pass -latestTime -collapseFaceSet indirectPatchFaces
    ce noTimeRefused deg deg refuse -time 5 -collapseFaces
    ce control deg degChanged pass -overwrite
    rm -rf "${S:?}"
fi

if selected combinePatchFaces; then
    S=$WORK/combine-patch-faces-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    (cd "$S/cav" && blockMesh >/dev/null 2>&1)
    # Merges adjacent cells of an ascii polyMesh (removes the face between
    # them), so cells get several faces on one patch.
    cpf_merge() {  # case a1 b1 a2 b2 ...
        python3 - "$S/$1/constant/polyMesh" "${@:2}" <<'EOF'
import sys, re
d = sys.argv[1]
a = list(map(int, sys.argv[2:]))
def rd(fn):
    s = open(d + '/' + fn).read()
    j = s.index('}', s.index('FoamFile'))
    m = re.search(r'\n(\d+)\s*\n\(', s[j:])
    return re.sub(r'note\s+"[^"]*";', '', s[:j + 1]), s[j + m.end():s.rindex(')')]
fh, fb = rd('faces')
F = [x.split() for x in re.findall(r'\d+\(([^)]*)\)', fb)]
oh, ob = rd('owner')
O = list(map(int, ob.split()))
nh, nb = rd('neighbour')
N = list(map(int, nb.split()))
nc = max(O + N) + 1
cm = list(range(nc))
for k in range(0, len(a), 2):
    cm[a[k + 1]] = a[k]
new = {c: i for i, c in enumerate(sorted(set(cm)))}
cm = [new[c] for c in cm]
inter = []
for f in range(len(N)):
    o, n, fc = cm[O[f]], cm[N[f]], F[f]
    if o == n:
        continue
    if o > n:
        o, n, fc = n, o, [fc[0]] + fc[1:][::-1]
    inter.append((o, n, fc))
inter.sort(key=lambda t: (t[0], t[1]))
removed = len(N) - len(inter)
bF = F[len(N):]
bO = [cm[o] for o in O[len(N):]]
def wr(fn, h, items):
    open(d + '/' + fn, 'w').write(h + '\n\n%d\n(\n%s)\n' % (len(items), ''.join(x + '\n' for x in items)))
wr('faces', fh, ['%d(%s)' % (len(f), ' '.join(f)) for f in [t[2] for t in inter] + bF])
wr('owner', oh, [str(t[0]) for t in inter] + list(map(str, bO)))
wr('neighbour', nh, [str(t[1]) for t in inter])
s = open(d + '/boundary').read()
s = re.sub(r'startFace\s+(\d+);', lambda m: 'startFace %d;' % (int(m.group(1)) - removed), s)
open(d + '/boundary', 'w').write(s)
EOF
    }
    # cavity with merged cells: coplanar wall faces of one cell.
    cp -r "$S/cav" "$S/cavMerged"
    cpf_merge cavMerged 0 1 2 22 399 379
    # A 4x4x4 box, walls all round, merged cells: in-line points go too.
    cp -r "$S/cav" "$S/box"
    rm -rf "$S/box/constant/polyMesh"
    sed -i 's/(20 20 1)/(4 4 4)/; s/type empty;/type wall;/' "$S/box/system/blockMeshDict"
    (cd "$S/box" && blockMesh >/dev/null 2>&1)
    cpf_merge box 0 1 5 9 21 37 63 62
    # ... binary, with a cell set (removed) and a cell zone (kept).
    cp -r "$S/box" "$S/boxBinary"
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/boxBinary/system/controlDict"
    cat >"$S/boxBinary/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name c0; type cellSet; action new; source boxToCell; box (0 0 0) (0.05 0.05 0.05); }
 { name cz; type cellZoneSet; action new; source setToCellZone; set c0; }
);
EOF
    (cd "$S/boxBinary" && topoSet >/dev/null 2>&1)
    # The flange snappyHexMesh tutorial (castellated, snapped, layers).
    cp -r "$TUT/mesh/snappyHexMesh/flange" "$S/flange"
    cp "$TUT/resources/geometry/flange.stl.gz" "$S/flange/constant/triSurface/"
    (cd "$S/flange" && blockMesh >/dev/null 2>&1 && surfaceFeatureExtract >/dev/null 2>&1 &&
        snappyHexMesh -overwrite >/dev/null 2>&1)
    # The merged box with frontAndBack split into a cyclic pair: coupled
    # faces are never combined, wall faces still are.
    cp -r "$S/box" "$S/boxCyclic"
    python3 - "$S/boxCyclic/constant/polyMesh/boundary" <<'EOF'
import re, sys
fn = sys.argv[1]
s = open(fn).read()
m = re.search(r'frontAndBack\s*\{[^}]*?nFaces\s+(\d+);[^}]*?startFace\s+(\d+);[^}]*\}', s)
n, st = int(m.group(1)) // 2, int(m.group(2))
pair = ('back\n    {\n        type cyclic;\n        nFaces %d;\n        startFace %d;\n        neighbourPatch front;\n    }\n'
        '    front\n    {\n        type cyclic;\n        nFaces %d;\n        startFace %d;\n        neighbourPatch back;\n    }'
        % (n, st, n, st + n))
s = s[:m.start()] + pair + s[m.end():]
s = re.sub(r'\n(\d+)\s*\n\(', lambda k: '\n%d\n(' % (int(k.group(1)) + 1), s, count=1)
open(fn, 'w').write(s)
EOF
    # Control: VelaCFD's copy has one point moved.
    cp -r "$S/box" "$S/boxChanged"
    sed -i '0,/^(0.05 0.05 0.005)$/{/^(0.05 0.05 0.005)$/s//(0.05 0.05 0.0051)/}' "$S/boxChanged/constant/polyMesh/points"
    cpf() {  # name case vela-case expect(pass|refuse) args...
        local n=$1 c=$2 vc=$3 expect=$4
        shift 4
        rm -rf "${S:?}/of" "${S:?}/vela" && mkdir -p "$S/of" "$S/vela"
        cp -r "$S/$c" "$S/of/$n" && cp -r "$S/$vc" "$S/vela/$n"
        local rc=0
        (cd "$S/vela/$n" && "$BUILD/vela" combinePatchFaces "$@" >../$n.log 2>&1) || rc=$?
        if [ "$expect" = refuse ]; then
            if [ $rc = 2 ]; then echo "ok   combinePatchFaces_$n (refused: $(tail -1 "$S/vela/$n.log"))"
            else echo "FAIL combinePatchFaces_$n: expected a refusal, got exit $rc"; fail=1; fi
            rm -rf "${S:?}/of" "${S:?}/vela"
            return
        fi
        (cd "$S/of/$n" && combinePatchFaces "$@" >../$n.log 2>&1) ||
            { echo "FAIL combinePatchFaces_$n: OpenFOAM failed"; fail=1; return; }
        if [ $rc = 2 ]; then echo "refused combinePatchFaces_$n: $(tail -1 "$S/vela/$n.log")"; return; fi
        if [ $rc != 0 ]; then echo "FAIL combinePatchFaces_$n: vela failed:"; tail -3 "$S/vela/$n.log"; fail=1; return; fi
        local ok=1 res
        diff <(sed -n '/^Create time/,$p' "$S/of/$n.log" | grep -v '^ExecutionTime') \
            <(grep -v '^ExecutionTime' "$S/vela/$n.log") >/dev/null || ok=0
        res=$(python3 "$HERE/compare_trees.py" "$S/of/$n" "$S/vela/$n") || ok=0
        if [ "$c" != "$vc" ]; then
            if [ $ok = 0 ]; then echo "ok   combinePatchFaces_$n (must-fail control failed as it should)"
            else echo "FAIL combinePatchFaces_$n: must-fail control passed"; fail=1; fi
        elif [ $ok = 1 ]; then echo "ok   combinePatchFaces_$n"
        else echo "$res" | head -5; echo "FAIL combinePatchFaces_$n differs"; fail=1; fi
        rm -rf "${S:?}/of" "${S:?}/vela"
    }
    cpf unchanged cav cav pass 45 -overwrite
    cpf cavity cav cav pass 100 -overwrite
    cpf cavityTime cav cav pass 100
    cpf merged cavMerged cavMerged pass 45 -overwrite
    cpf mergedConcave cavMerged cavMerged pass 45 -concaveAngle 10
    cpf box box box pass 30 -overwrite
    cpf boxBinary boxBinary boxBinary pass 30
    cpf flange flange flange pass 30 -overwrite
    cpf flangeWide flange flange pass 120 -overwrite
    cpf boxCyclic boxCyclic boxCyclic pass 30 -overwrite
    cpf meshQuality box box refuse 30 -meshQuality -overwrite
    cpf control box boxChanged pass 30 -overwrite
    rm -rf "${S:?}"
fi

# Runs both zipUpMesh on copies <name>.of / <name>.vela of <dir> (extra
# arguments passed on) and compares the log from "Create time" on and the
# trees (compare_trees.py). expect = pass | fail (both must stop with an
# error) | control (VelaCFD's copy is ZU_VELA_DIR; the results must differ).
zu_pair() {  # name dir expect [args...]
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${ZU_VELA_DIR:-$dir}" "$WORK/$name.vela"
    local orc=0 rc=0
    { (cd "$WORK/$name.of" && zipUpMesh "$@" >log.zipUpMesh 2>&1); } 2>/dev/null || orc=$?
    (cd "$WORK/$name.vela" && "$BUILD/vela" zipUpMesh "$@" >log.zipUpMesh 2>&1) || rc=$?
    if [ "$expect" = fail ]; then
        if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   $name (both stop: $(tail -1 "$WORK/$name.vela/log.zipUpMesh"))"
        else echo "FAIL $name: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    [ $orc = 0 ] || { echo "FAIL $name: OpenFOAM zipUpMesh failed"; fail=1; return; }
    [ $rc = 0 ] || { echo "FAIL $name: vela zipUpMesh failed:"; tail -3 "$WORK/$name.vela/log.zipUpMesh"; fail=1; return; }
    local ok=1
    diff <(sed -n '/^Create time/,$p' "$WORK/$name.of/log.zipUpMesh") "$WORK/$name.vela/log.zipUpMesh" >/dev/null || ok=0
    python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.zipUpMesh >/dev/null || ok=0
    if [ "$expect" = control ]; then
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    if [ $ok = 1 ]; then echo "ok   $name ($(grep -c '^Cycle' "$WORK/$name.of/log.zipUpMesh") cycles)"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    else echo "FAIL $name: log or mesh differs"; fail=1; fi
}

if selected zipUpMesh; then
    S=$WORK/zu-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    HANG=$HERE/make_hanging_points.py
    # A 2x2x1 and a 3x3x3 cavity block and pitzDaily, ASCII, no fields.
    for m in 2x2 3x3; do
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/$m"
        rm -rf "$S/$m/0"
        if [ $m = 2x2 ]; then sed -i 's/(20 20 1)/(2 2 1)/' "$S/$m/system/blockMeshDict"
        else sed -i 's/(20 20 1)/(3 3 3)/' "$S/$m/system/blockMeshDict"; fi
        (cd "$S/$m" && blockMesh >/dev/null 2>&1 && foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null)
    done
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pd" && rm -rf "$S/pd/0"
    (cd "$S/pd" && blockMesh >/dev/null 2>&1 && foamDictionary -entry writeFormat -set ascii system/controlDict >/dev/null)
    mk() {  # name base hang-args...
        local n=$1 b=$2; shift 2
        rm -rf "${S:?}/$n" && cp -r "$S/$b" "$S/$n"
        [ $# = 0 ] || python3 "$HANG" "$S/$n/constant/polyMesh" "$@"
    }
    mk one 2x2 edge 4 13 0.5 0                      # internal edge, one face
    mk boundary 2x2 edge 0 1 0.5 10                  # boundary edge
    mk unchanged 2x2                                 # nothing to zip: no write
    mk two 2x2 edge 4 13 0.3 2
    python3 "$HANG" "$S/two/constant/polyMesh" edge 18 13 0.5 2   # two points, one face
    mk split 2x2 edge 4 13 0.3 0
    python3 "$HANG" "$S/split/constant/polyMesh" edge 4 13 0.7 2  # different points per face
    for c in one boundary unchanged two split; do zu_pair "zipUpMesh_$c" "$S/$c" pass; done
    for s in 21 22 23; do mk "cube$s" 3x3 random $s 60; zu_pair "zipUpMesh_cube$s" "$S/cube$s" pass; done
    mk pdSparse pd random 1 40; zu_pair zipUpMesh_pitzDailySparse "$S/pdSparse" pass
    # Dense: several cycles and "already modified edge" skips.
    mk pdDense pd random 11 3000; zu_pair zipUpMesh_pitzDailyDense "$S/pdDense" pass
    sed -i 's/^writeFormat .*/writeFormat binary;/' "$S/pdDense/system/controlDict"
    zu_pair zipUpMesh_pitzDailyBinary "$S/pdDense" pass
    # Zones (topoSet) and a named region.
    mk zones 3x3
    cat >"$S/zones/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c0; type cellSet; action new; source boxToCell; box (0 0 0) (0.05 0.05 0.01); }
    { name c0; type cellZoneSet; action new; source setToCellZone; set c0; }
    { name f0; type faceSet; action new; source boxToFace; box (0 0 0) (0.05 0.05 0.01); }
    { name f0; type faceZoneSet; action new; source setToFaceZone; faceSet f0; }
);
EOF
    (cd "$S/zones" && topoSet >/dev/null 2>&1)
    python3 "$HANG" "$S/zones/constant/polyMesh" random 5 60
    zu_pair zipUpMesh_zones "$S/zones" pass
    mk region 3x3 random 21 60
    mkdir -p "$S/region/constant/reg" && mv "$S/region/constant/polyMesh" "$S/region/constant/reg/"
    zu_pair zipUpMesh_region "$S/region" pass -region reg
    # An edge used three times in a cell: both stop.
    mk bad 2x2
    sed -i 's/^4(0 3 4 1)$/6(0 3 4 13 10 1)/' "$S/bad/constant/polyMesh/faces"
    zu_pair zipUpMesh_problemCell "$S/bad" fail
    ZU_VELA_DIR=$S/split zu_pair zipUpMesh_control "$S/two" control
    rm -rf "${S:?}"
fi
# Runs both flattenMesh on copies <name>.of / <name>.vela of <dir> and
# compares the points (compare_trees.py) and the log from "Create time" on.
# expect = pass | fail (both must stop with an error) | control (VelaCFD's
# copy is FM_VELA_DIR, the results must differ).
fm_pair() {  # name dir expect
    local name=$1 dir=$2 expect=$3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${FM_VELA_DIR:-$dir}" "$WORK/$name.vela"
    local orc=0 rc=0
    { (cd "$WORK/$name.of" && flattenMesh >log.flattenMesh 2>&1); } 2>/dev/null || orc=$?
    (cd "$WORK/$name.vela" && "$BUILD/vela" flattenMesh >log.flattenMesh 2>&1) || rc=$?
    if [ "$expect" = fail ]; then
        if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   $name (both stop: $(tail -1 "$WORK/$name.vela/log.flattenMesh"))"
        else echo "FAIL $name: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    [ $orc = 0 ] || { echo "FAIL $name: OpenFOAM flattenMesh failed"; fail=1; return; }
    [ $rc = 0 ] || { echo "FAIL $name: vela flattenMesh failed:"; tail -3 "$WORK/$name.vela/log.flattenMesh"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.flattenMesh) || ok=0
    diff <(sed -n '/^Create time/,$p' "$WORK/$name.of/log.flattenMesh" | grep -v '^    From \|^    in file' |
        sed "s#$WORK/$name.of#CASE#") <(sed "s#$WORK/$name.vela#CASE#" "$WORK/$name.vela/log.flattenMesh") >/dev/null ||
        { ok=0; res="log differs"; }
    if [ "$expect" = control ]; then
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
}

if selected flattenMesh; then
    S=$WORK/fm-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # pitzDaily with every point moved by up to 1e-8 in x and y and 1e-7
    # in z (seeded), so both the plane projection and the edge correction
    # move points.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pd"
    prepare "$S/pd"
    python3 - "$S/pd/constant/polyMesh/points" <<'PY'
import re, random, sys
random.seed(1)
p = sys.argv[1]; s = open(p).read(); i = s.index('(\n(') + 2
def f(m):
    x, y, z = map(float, m.group(1).split())
    return '(%.15g %.15g %.15g)' % (x + random.uniform(-1e-8, 1e-8), y + random.uniform(-1e-8, 1e-8),
                                    z + random.uniform(-1e-7, 1e-7))
open(p, 'w').write(s[:i] + re.sub(r'\(([-0-9.e+]+ [-0-9.e+]+ [-0-9.e+]+)\)', f, s[i:]))
PY
    fm_pair flattenMesh_pitzDaily "$S/pd" pass
    # The same turned so that y is the empty direction, written in binary.
    cp -r "$S/pd" "$S/rot"
    (cd "$S/rot" && transformPoints -rotate '((0 0 1) (0 1 0))' >/dev/null 2>&1 &&
        foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null)
    fm_pair flattenMesh_yNormalBinary "$S/rot" pass
    # Points in the start time directory.
    cp -r "$S/pd" "$S/tp" && mkdir -p "$S/tp/0/polyMesh" && mv "$S/tp/constant/polyMesh/points" "$S/tp/0/polyMesh/"
    cp "$S/pd/constant/polyMesh/points" "$S/tp/constant/polyMesh/"
    fm_pair flattenMesh_timePoints "$S/tp" pass
    # No empty patches: both stop (no plane normal).
    cp -r "$S/pd" "$S/3d" && sed -i 's/type            empty;/type wall;/' "$S/3d/constant/polyMesh/boundary"
    fm_pair flattenMesh_3D "$S/3d" fail
    # Must-fail control: VelaCFD flattens the unperturbed mesh.
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/plain" && prepare "$S/plain"
    FM_VELA_DIR=$S/plain fm_pair flattenMesh_control "$S/pd" control
    rm -rf "${S:?}"
fi

# Runs both rotateMesh on copies <name>.of / <name>.vela of <dir> and
# compares the whole copies (points and every rewritten field,
# compare_trees.py) and the log from "Create time" on (case path and
# warning locations dropped). expect = pass | fail. A must-fail control
# gives VelaCFD other arguments in RM_VELA_ARGS.
rm_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    (cd "$WORK/$name.of" && rotateMesh "$@" >log.rotateMesh 2>&1) || {
        echo "FAIL $name: OpenFOAM rotateMesh failed"; fail=1; return; }
    local rc=0
    if [ -n "${RM_VELA_ARGS:-}" ]; then eval "set -- $RM_VELA_ARGS"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" rotateMesh "$@" >log.rotateMesh 2>&1) || rc=$?
    [ $rc = 0 ] || { echo "FAIL $name: vela rotateMesh failed:"; tail -3 "$WORK/$name.vela/log.rotateMesh"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.rotateMesh) || ok=0
    diff <(sed -n '/^Create time/,$p' "$WORK/$name.of/log.rotateMesh" | grep -v '^    From \|^    in file' |
        sed "s#$WORK/$name.of#CASE#") <(sed "s#$WORK/$name.vela#CASE#" "$WORK/$name.vela/log.rotateMesh") >/dev/null ||
        { ok=0; res="log differs"; }
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    fi
}

if selected rotateMesh; then
    S=$WORK/rm-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # Cavity solved to two write times, plus tensor, symmTensor and surface
    # vector fields (fixedValue, calculated, inletOutlet, zeroGradient,
    # empty), ten vector fields (hash-table order) and backup files.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    prepare "$S/cav"
    (cd "$S/cav" && foamDictionary -entry endTime -set 0.01 system/controlDict >/dev/null &&
        foamDictionary -entry writeInterval -set 1 system/controlDict >/dev/null && icoFoam >log.icoFoam 2>&1) ||
        { echo "FAIL rotateMesh: icoFoam failed"; fail=1; }
    cat >"$S/cav/0/Tt" <<'F'
FoamFile { version 2.0; format ascii; class volTensorField; object Tt; }
dimensions [0 0 0 0 0 0 0];
internalField uniform (1 2 3 4 5 6 7 8 9);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0 0 2 0 0.5 0 3); }
    fixedWalls { type zeroGradient; }
    frontAndBack { type empty; }
}
F
    cat >"$S/cav/0/Ss" <<'F'
FoamFile { version 2.0; format ascii; class volSymmTensorField; object Ss; }
dimensions [0 0 0 0 0 0 0];
internalField uniform (1 2 3 4 5 6);
boundaryField
{
    movingWall { type calculated; value uniform (1 0 0 2 0 3); }
    fixedWalls { type inletOutlet; inletValue uniform (0 0 0 1 0 0); value uniform (0 1 0 1 0 0); }
    frontAndBack { type empty; }
}
F
    cat >"$S/cav/0/Uf" <<'F'
FoamFile { version 2.0; format ascii; class surfaceVectorField; object Uf; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    movingWall { type calculated; value uniform (0 1 0); }
    fixedWalls { type calculated; value uniform (0 0 1); }
    frontAndBack { type empty; value nonuniform List<vector> 0(); }
}
F
    for n in a b c d e f g h; do sed "s/object U;/object V$n;/" "$S/cav/0/U" >"$S/cav/0/V$n"; done
    cp "$S/cav/0/U" "$S/cav/0/W.orig"; cp "$S/cav/0/U" "$S/cav/0/X.bak"
    rm_pair rotateMesh_axes "$S/cav" pass '(1 0 0)' '(0 1 0)'
    rm_pair rotateMesh_general "$S/cav" pass '(1 0.3 0.2)' '(0.1 1 -0.4)'
    rm_pair rotateMesh_opposite "$S/cav" pass '(1 2 3)' '(-1 -2 -3)'
    rm_pair rotateMesh_latestTime "$S/cav" pass -latestTime '(1 0 0)' '(0 0 1)'
    rm_pair rotateMesh_noZero "$S/cav" pass -noZero '(1 0 0)' '(0 0 1)'
    RM_VELA_ARGS="'(1 0.3 0.2)' '(0.1 1 -0.39)'" rm_pair rotateMesh_control "$S/cav" fail '(1 0.3 0.2)' '(0.1 1 -0.4)'
    # Points in the start time (0.005/polyMesh); no time directories at all
    # (OpenFOAM warns and selects constant).
    cp -r "$S/cav" "$S/pts"
    mkdir -p "$S/pts/0.005/polyMesh" && cp "$S/pts/constant/polyMesh/points" "$S/pts/0.005/polyMesh/"
    (cd "$S/pts" && foamDictionary -entry startTime -set 0.005 system/controlDict >/dev/null)
    rm_pair rotateMesh_timePoints "$S/pts" pass '(1 2 3)' '(3 2 1)'
    cp -r "$S/cav" "$S/none" && rm -rf "$S/none/0" "$S/none/0.005" "$S/none/0.01"
    rm_pair rotateMesh_noTimes "$S/none" pass '(0 1 0)' '(0 0 1)'
    # pitzDaily after 4 simpleFoam iterations in binary (wall-function
    # patch types read as generic).
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily" "$S/pd"
    prepare "$S/pd"
    (cd "$S/pd" && foamDictionary -entry functions -remove system/controlDict >/dev/null 2>&1;
        foamDictionary -entry endTime -set 4 system/controlDict >/dev/null &&
        foamDictionary -entry writeInterval -set 2 system/controlDict >/dev/null &&
        foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null && simpleFoam >log.simpleFoam 2>&1) ||
        { echo "FAIL rotateMesh: simpleFoam failed"; fail=1; }
    rm_pair rotateMesh_pitzDailyBinary "$S/pd" pass '(1 1 0)' '(0 1 1)'
    rm -rf "${S:?}"
fi

# Runs both setsToZones on copies <name>.of / <name>.vela of <dir> and
# compares the whole copies (zones, compare_trees.py) and the log from
# "Create time" on. expect = pass | fail (both must stop with an error).
stz_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    local orc=0 rc=0
    { (cd "$WORK/$name.of" && setsToZones "$@" >log.setsToZones 2>&1); } 2>/dev/null || orc=$?
    (cd "$WORK/$name.vela" && "$BUILD/vela" setsToZones "$@" >log.setsToZones 2>&1) || rc=$?
    if [ "$expect" = fail ]; then
        if [ $orc != 0 ] && [ $rc = 1 ]; then echo "ok   $name (both stop: $(tail -1 "$WORK/$name.vela/log.setsToZones"))"
        else echo "FAIL $name: exit codes OpenFOAM $orc, vela $rc (both should fail)"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    [ $orc = 0 ] || { echo "FAIL $name: OpenFOAM setsToZones failed"; fail=1; return; }
    [ $rc = 0 ] || { echo "FAIL $name: vela setsToZones failed:"; tail -3 "$WORK/$name.vela/log.setsToZones"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.setsToZones) || ok=0
    diff <(sed -n '/^Create time/,$p' "$WORK/$name.of/log.setsToZones") "$WORK/$name.vela/log.setsToZones" >/dev/null ||
        { ok=0; res="log differs"; }
    if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
}

if selected setsToZones; then
    S=$WORK/stz-cases
    rm -rf "${S:?}" && mkdir -p "$S"
    # The mixerVessel2D tutorials that turn the rotor cellSet back into the
    # rotor cellZone (makeMesh: m4, blockMesh, topoSet, setsToZones -noFlipMap).
    for t in multiphase/interFoam/laminar/mixerVessel2D multiphase/multiphaseInterFoam/laminar/mixerVessel2D; do
        n=$(echo "$t" | cut -d/ -f2)
        cp -r "$TUT/$t" "$S/$n"
        (cd "$S/$n" && m4 system/blockMeshDict.m4 >system/blockMeshDict && blockMesh >log.blockMesh 2>&1 &&
            topoSet >log.topoSet 2>&1) || { echo "FAIL setsToZones_$n: OpenFOAM mesh steps failed"; fail=1; continue; }
        stz_pair "setsToZones_$n" "$S/$n" pass -noFlipMap
    done
    # Cavity 8x6 with 14 sets of every kind (hash-table order of the set
    # names and of each kind), an existing cellZone overwritten, face sets
    # with <set>SlaveCells cell sets (internal faces both ways, boundary
    # faces both ways), ASCII and binary.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$S/cav"
    sed -i 's/(20 20 1)/(8 6 1)/' "$S/cav/system/blockMeshDict"
    prepare "$S/cav"
    cat >"$S/cav/system/topoSetDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name f; type faceSet; action new; source boxToFace; box (0.049 0.02 -1) (0.051 0.08 1); }
    { name fSlaveCells; type cellSet; action new; source boxToCell; box (0.05 0 -1) (1 1 1); }
    { name wall; type faceSet; action new; source patchToFace; patch movingWall; }
    { name wallSlaveCells; type cellSet; action new; source boxToCell; box (0 0 -1) (0.05 1 1); }
    { name left; type cellSet; action new; source boxToCell; box (0 0 -1) (0.03 1 1); }
    { name right; type cellSet; action new; source boxToCell; box (0.07 0 -1) (1 1 1); }
    { name bottom; type cellSet; action new; source boxToCell; box (0 0 -1) (1 0.03 1); }
    { name top; type cellSet; action new; source boxToCell; box (0 0.07 -1) (1 1 1); }
    { name mid; type cellSet; action new; source boxToCell; box (0.03 0.03 -1) (0.07 0.07 1); }
    { name pts; type pointSet; action new; source boxToPoint; box (0 0 -1) (0.05 0.05 1); }
    { name pts2; type pointSet; action new; source boxToPoint; box (0.05 0.05 -1) (1 1 1); }
    { name a1; type cellSet; action new; source boxToCell; box (0 0 -1) (0.02 0.02 1); }
    { name a2; type cellSet; action new; source boxToCell; box (0 0 -1) (0.04 0.02 1); }
    { name existing; type cellZoneSet; action new; source setToCellZone; set mid; }
);
DICT
    (cd "$S/cav" && topoSet >log.topoSet 2>&1) || { echo "FAIL setsToZones: OpenFOAM topoSet failed"; fail=1; }
    stz_pair setsToZones_flipMap "$S/cav" pass
    stz_pair setsToZones_noFlipMap "$S/cav" pass -noFlipMap
    cp -r "$S/cav" "$S/bin"
    (cd "$S/bin" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null)
    stz_pair setsToZones_binary "$S/bin" pass
    # A face set whose faces have neither side in the slave cell set.
    cp -r "$S/cav" "$S/bad"
    (cd "$S/bad" && sed -i 's/box (0.049 0.02 -1) (0.051 0.08 1)/box (0.04 0.02 -1) (0.06 0.08 1)/' system/topoSetDict &&
        topoSet >log.topoSet 2>&1)
    stz_pair setsToZones_badSlaveCells "$S/bad" fail
    # Must-fail control: VelaCFD's copy has one more cell in the a1 set.
    cp -r "$S/cav" "$S/ctl"
    sed -i 's/^2(0 1)$/3(0 1 47)/' "$S/ctl/constant/polyMesh/sets/a1"
    rm -rf "$WORK/ctl.of" "$WORK/ctl.vela"; cp -r "$S/cav" "$WORK/ctl.of"; cp -r "$S/ctl" "$WORK/ctl.vela"
    (cd "$WORK/ctl.of" && setsToZones -noFlipMap >log.setsToZones 2>&1) || true
    (cd "$WORK/ctl.vela" && "$BUILD/vela" setsToZones -noFlipMap >log.setsToZones 2>&1) || true
    if python3 "$HERE/compare_trees.py" "$WORK/ctl.of" "$WORK/ctl.vela" log.setsToZones constant/polyMesh/sets >/dev/null; then
        echo "FAIL setsToZones_control: must-fail control passed"; fail=1
    else echo "ok   setsToZones_control (must-fail control failed as it should)"; fi
    rm -rf "${S:?}" "$WORK/ctl.of" "$WORK/ctl.vela"
fi

# Runs both reconstructParMesh on copies <name>.of / <name>.vela of the
# decomposed case <dir> and compares the whole copies (merged mesh, zones,
# every processor's addressing files, -cellDist output; compare_trees.py).
# expect = pass | fail | refused (VelaCFD must stop with exit code 2). A
# must-fail control gives VelaCFD the case RPM_VELA_DIR.
rpm_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "${RPM_VELA_DIR:-$dir}" "$WORK/$name.vela"
    local rc=0
    (cd "$WORK/$name.vela" && "$BUILD/vela" reconstructParMesh "$@" >log.reconstructParMesh 2>&1) || rc=$?
    if [ "$expect" = refused ]; then
        if [ $rc = 2 ]; then echo "ok   $name refused: $(tail -1 "$WORK/$name.vela/log.reconstructParMesh" | cut -c1-90)"
        else echo "FAIL $name: expected a refusal, exit code $rc"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela reconstructParMesh failed:"; tail -3 "$WORK/$name.vela/log.reconstructParMesh"; fail=1; return; fi
    (cd "$WORK/$name.of" && reconstructParMesh "$@" >log.reconstructParMesh 2>&1) || {
        echo "FAIL $name: OpenFOAM reconstructParMesh failed"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.reconstructParMesh) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected reconstructParMesh; then
    R=$WORK/rpm-cases
    rm -rf "${R:?}" && mkdir -p "$R"
    # Sheared, graded 3D box with a cell zone, a flipped face zone and a
    # point zone, decomposed into 2 to 8 processors (trees of every shape).
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$R/box"
    (
        cd "$R/box"
        rm -rf 0
        cat >system/blockMeshDict <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ((0 0 0) (1 0 0.05) (1.07 1 0.05) (0.07 1 0) (0 0 1) (1 0 1.05) (1.07 1 1.05) (0.07 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (12 10 9) simpleGrading (1 1.5 1));
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
DICT
        blockMesh >log.blockMesh 2>&1
        cat >system/topoSetDict <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name c1; type cellSet; action new; source boxToCell; box (0.2 0.3 0.1) (0.7 0.8 0.6); }
    { name cz1; type cellZoneSet; action new; source setToCellZone; set c1; }
    { name f1; type faceSet; action new; source boxToFace; box (0.3 0.45 -1) (0.9 0.55 2); }
    { name fz1; type faceZoneSet; action new; source setsToFaceZone; faceSet f1; cellSet c1; }
    { name p1; type pointSet; action new; source boxToPoint; box (0 0 0) (0.5 0.5 0.5); }
    { name pz1; type pointZoneSet; action new; source setToPointZone; set p1; }
);
DICT
        topoSet >log.topoSet 2>&1
        rm -rf constant/polyMesh/sets
    )
    rpm_dec() {  # name method "nx ny nz" [source]
        rm -rf "${R:?}/$1" && cp -r "${4:-$R/box}" "$R/$1"
        write_dpd "$R/$1/system/decomposeParDict" "$2" "$3"
        (cd "$R/$1" && decomposePar >log.decomposePar 2>&1 && rm -rf constant/polyMesh) || {
            echo "FAIL $1: decomposePar failed"; fail=1; }
    }
    rpm_dec simple231 simple "2 3 1"
    rpm_dec h511 hierarchical "5 1 1"
    rpm_dec s117 simple "1 1 7"
    rpm_dec h222 hierarchical "2 2 2"
    rpm_dec h321 hierarchical "3 2 1"
    rpm_pair reconstructParMesh_simple231 "$R/simple231" pass -constant -mergeTol 1e-6 -cellDist
    rpm_pair reconstructParMesh_hierarchical511 "$R/h511" pass -constant -mergeTol 1e-6
    rpm_pair reconstructParMesh_simple117 "$R/s117" pass -constant -mergeTol 1e-6
    rpm_pair reconstructParMesh_hierarchical222 "$R/h222" pass -constant -mergeTol 1e-6 -cellDist
    rpm_pair reconstructParMesh_fullMatch "$R/h321" pass -constant -mergeTol 1e-6 -fullMatch
    cp -r "$R/simple231" "$R/bin"
    (cd "$R/bin" && foamDictionary -entry writeFormat -set binary system/controlDict >/dev/null)
    rpm_pair reconstructParMesh_binary "$R/bin" pass -constant
    RPM_VELA_DIR=$R/h321 rpm_pair reconstructParMesh_control "$R/h222" fail -constant -mergeTol 1e-6
    # Meshes changed in parallel (refineMesh -parallel splits faces on both
    # sides of the processor patches) in a new time: default, -latestTime,
    # -constant with -cellDist, -withZero with a 0/ without a mesh, -time.
    cp -r "$R/h321" "$R/refine"
    (
        cd "$R/refine"
        cat >system/topoSetDict <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions ( { name c1; type cellSet; action new; source boxToCell; box (0.2 0.3 0.1) (0.7 0.8 0.6); } );
DICT
        cat >system/refineMeshDict <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set c1;
coordinateSystem global;
globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions (tan1 tan2 normal);
useHexTopology no;
geometricCut yes;
writeMesh no;
DICT
        mpirun --allow-run-as-root --oversubscribe -np 6 topoSet -parallel >log.topoSet 2>&1 &&
            mpirun --allow-run-as-root --oversubscribe -np 6 refineMesh -parallel >log.refineMesh 2>&1 &&
            mkdir -p processor0/0 processor1/0
    ) || { echo "FAIL reconstructParMesh: parallel refineMesh failed"; fail=1; }
    rpm_pair reconstructParMesh_refined "$R/refine" pass -mergeTol 1e-6
    rpm_pair reconstructParMesh_refinedLatest "$R/refine" pass -latestTime -mergeTol 1e-6
    rpm_pair reconstructParMesh_refinedConstant "$R/refine" pass -constant -mergeTol 1e-6 -cellDist
    rpm_pair reconstructParMesh_refinedWithZero "$R/refine" pass -withZero -mergeTol 1e-6
    rpm_pair reconstructParMesh_refinedTime "$R/refine" pass -time 0:1 -constant -mergeTol 1e-6
    # A second region (splitMeshRegions -cellZones), with its mapped wall.
    cp -r "$R/box" "$R/regions"
    (
        cd "$R/regions"
        splitMeshRegions -cellZones -overwrite >log.splitMeshRegions 2>&1
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object regionProperties; }\nregions ( fluid (domain0) solid (cz1) );\n' \
            >constant/regionProperties
        write_dpd system/decomposeParDict simple "3 1 1"
        for r in cz1 domain0; do mkdir -p system/$r && cp system/decomposeParDict system/$r/; done
        rm -rf 0
        decomposePar -allRegions >log.decomposePar 2>&1
        rm -rf constant/cz1/polyMesh constant/domain0/polyMesh
    ) || { echo "FAIL reconstructParMesh: region case setup failed"; fail=1; }
    rpm_pair reconstructParMesh_region "$R/regions" pass -constant -region cz1 -mergeTol 1e-6 -cellDist
    # channel395: cyclics kept on their processors (preservePatches) pass;
    # split cyclics (processorCyclic patches, which v1912 leaves in the
    # merged mesh) are refused.
    cp -r "$TUT/incompressible/pimpleFoam/LES/channel395" "$R/channel"
    (
        cd "$R/channel"
        rm -rf 0 0.orig
        blockMesh >log.blockMesh 2>&1
        write_dpd system/decomposeParDict simple "1 2 2"
        cp -r constant/polyMesh constant/polyMesh.orig
        decomposePar >log.decomposePar 2>&1
        rm -rf constant/polyMesh
    ) || { echo "FAIL reconstructParMesh: channel setup failed"; fail=1; }
    rpm_pair reconstructParMesh_processorCyclic "$R/channel" refused -constant -mergeTol 1e-6
    mv "$R/channel" "$R/channelPreserved"
    (
        cd "$R/channelPreserved"
        rm -rf processor* && mv constant/polyMesh.orig constant/polyMesh
        echo 'preservePatches (sides1_half0 sides1_half1 sides2_half0 sides2_half1 inout1_half0 inout1_half1 inout2_half0 inout2_half1);' \
            >>system/decomposeParDict
        decomposePar >log.decomposePar 2>&1
        rm -rf constant/polyMesh
    ) || { echo "FAIL reconstructParMesh: channel setup failed"; fail=1; }
    rpm_pair reconstructParMesh_cyclicPreserved "$R/channelPreserved" pass -constant -mergeTol 1e-6 -cellDist
    rm -rf "${R:?}"
fi

# Runs both surfaceRefineRedGreen on <input> into <output-name> (the
# extension picks the format) in <name>.of / <name>.vela and compares the
# output bytes, the date line of OBJ and VTK files dropped. expect = pass |
# fail | tutorial (refusals and OpenFOAM failures are skipped). A must-fail
# control gives VelaCFD the input SRG_VELA_INPUT.
srg_pair() {  # name input output-name expect
    local name=$1 input=$2 out=$3 expect=$4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    mkdir -p "$WORK/$name.of" "$WORK/$name.vela"
    cp "$input" "$WORK/$name.of/in.${input##*.}"
    cp "${SRG_VELA_INPUT:-$input}" "$WORK/$name.vela/in.${input##*.}"
    (cd "$WORK/$name.of" && surfaceRefineRedGreen "in.${input##*.}" "$out" >log 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM surfaceRefineRedGreen failed"
        else echo "FAIL $name: OpenFOAM surfaceRefineRedGreen failed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; }
    local rc=0
    (cd "$WORK/$name.vela" && "$BUILD/vela" surfaceRefineRedGreen "in.${input##*.}" "$out" >log 2>&1) || rc=$?
    if [ $rc = 2 ] && [ "$expect" = tutorial ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/log" | cut -c1-90)"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela surfaceRefineRedGreen failed:"; tail -3 "$WORK/$name.vela/log"; fail=1; return; fi
    local ok=1
    python3 - "$WORK/$name.of/$out" "$WORK/$name.vela/$out" <<'PY' || ok=0
import sys
a, b = (open(p, 'rb').read() for p in sys.argv[1:3])
def strip(s):
    lines = s.split(b'\n')
    return b'\n'.join(l for l in lines if not l.startswith((b'# Wavefront OBJ file written', b'surface written')))
sys.exit(0 if strip(a) == strip(b) else 1)
PY
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: $out differs"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected surfaceRefineRedGreen; then
    G=$WORK/srg-cases
    rm -rf "${G:?}" && mkdir -p "$G"
    # Two named regions given in interleaved groups, an unused point.
    cat >"$G/two.obj" <<'SURF'
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0.5 0.5 1
v 9 9 9
g bottom
f 1 3 2
g sides
f 1 2 5
g bottom
f 1 4 3
g sides
f 2 3 5
f 3 4 5
f 4 1 5
SURF
    for e in obj stl stlb vtk; do srg_pair "surfaceRefineRedGreen_two_$e" "$G/two.obj" "out.$e" pass; done
    # The distributedTriSurfaceMesh tutorial's chain (four levels here).
    B=$TUT/mesh/snappyHexMesh/distributedTriSurfaceMesh/constant/triSurface/box_12.obj
    if [ -f "$B" ]; then
        cp "$B" "$G/box_12_0.obj"
        for i in 1 2 3 4; do
            srg_pair "surfaceRefineRedGreen_box12_$i" "$G/box_12_$((i - 1)).obj" out.obj pass
            (cd "$G" && surfaceRefineRedGreen "box_12_$((i - 1)).obj" "box_12_$i.obj" >/dev/null 2>&1)
        done
        srg_pair surfaceRefineRedGreen_box12_vtk "$G/box_12_2.obj" out.vtk pass
        SRG_VELA_INPUT=$G/box_12_1.obj srg_pair surfaceRefineRedGreen_control "$G/box_12_0.obj" out.obj fail
    fi
    # Every tutorial OBJ and STL surface under 2 MB, to OBJ, and every
    # fourth one also to ASCII and binary STL.
    k=0
    while IFS= read -r f; do
        k=$((k + 1))
        n=$(echo "${f#"$TUT"/}" | tr '/.' '__')
        srg_pair "surfaceRefineRedGreen_$n" "$f" out.obj tutorial
        if [ $((k % 4)) = 0 ]; then
            srg_pair "surfaceRefineRedGreen_${n}_stl" "$f" out.stl tutorial
            srg_pair "surfaceRefineRedGreen_${n}_stlb" "$f" out.stlb tutorial
        fi
    done < <(find "$TUT" -path '*triSurface*' \( -name '*.obj' -o -name '*.stl' \) -size -2M | sort)
    rm -rf "${G:?}"
fi

if selected createZeroDirectory; then
    Z=$WORK/createZeroDirectory
    rm -rf "${Z:?}" && mkdir -p "$Z"
    CZ=$TUT/preProcessing/createZeroDirectory
    cz_pair() {  # name dir [args...]: run both on copies, compare log and files
        local name=$1 dir=$2
        shift 2
        rm -rf "$dir.of" "$dir.vela"
        cp -r "$dir" "$dir.of" && cp -r "$dir" "$dir.vela"
        local orc=0 vrc=0
        if [ "${1:-}" = -parallel ]; then
            (cd "$dir.of" && PWD=$dir.of mpirun --allow-run-as-root --oversubscribe -np 2 createZeroDirectory "$@" \
                >log.czd 2>&1) || orc=$?
        else
            (cd "$dir.of" && PWD=$dir.of createZeroDirectory "$@" >log.czd 2>&1) || orc=$?
        fi
        (cd "$dir.vela" && "$BUILD/vela" createZeroDirectory "$@" >log.czd 2>&1) || vrc=$?
        if [ $orc -ne 0 ]; then
            if [ $vrc -ne 0 ]; then echo "ok   $name (both stop)"
            else echo "FAIL $name: OpenFOAM stops, vela createZeroDirectory does not"; fail=1; fi
            return
        fi
        if [ $vrc -ne 0 ]; then echo "FAIL $name: vela createZeroDirectory failed: $(tail -1 "$dir.vela/log.czd")"; fail=1; return; fi
        # VelaCFD's own templates (no OpenFOAM installation): the same files.
        rm -rf "$dir.velab" && cp -r "$dir" "$dir.velab"
        if ! (cd "$dir.velab" && WM_PROJECT_DIR=$dir.velab/noOpenFOAM "$BUILD/vela" createZeroDirectory "$@" \
            >log.czd 2>&1); then
            echo "FAIL $name: vela createZeroDirectory with its own templates failed: $(tail -1 "$dir.velab/log.czd")"
            fail=1; return
        fi
        if ! diff -r -x log.czd "$dir.vela" "$dir.velab" >/dev/null; then
            echo "FAIL $name: VelaCFD's own templates give other files"; fail=1; return; fi
        if ! diff <(sed -n '/^Create time/,$p' "$dir.of/log.czd") "$dir.vela/log.czd" >/dev/null; then
            echo "FAIL $name: logs differ"; fail=1; return; fi
        local f n=0
        while IFS= read -r f; do
            n=$((n + 1))
            if ! diff <(sed -n '/^FoamFile/,$p' "$dir.of/$f") <(sed -n '/^FoamFile/,$p' "$dir.vela/$f") >/dev/null; then
                echo "FAIL $name: $f differs"; fail=1; return; fi
        done < <(cd "$dir.of" && find . -path '*/0/*' -type f -o -path '*polyMesh/boundary' | sort)
        if [ "$(cd "$dir.of" && find . -path '*/0/*' -type f | sort)" != "$(cd "$dir.vela" && find . -path '*/0/*' -type f | sort)" ]; then
            echo "FAIL $name: different files written"; fail=1; return; fi
        echo "ok   $name ($n files)"
    }
    # cavity (laminar icoFoam)
    cp -r "$CZ/cavity" "$Z/cavity"
    (cd "$Z/cavity" && PWD=$Z/cavity blockMesh >/dev/null 2>&1)
    cz_pair createZeroDirectory_cavity "$Z/cavity"
    # The tutorial's icoFoam run on the written case: OpenFOAM on its own
    # createZeroDirectory output, vela on vela's, 20 steps, tight solvers.
    for k in of vela; do
        sed -i -e 's/^endTime .*/endTime 0.1;/' -e 's/^writeInterval .*/writeInterval 20;/' \
            -e 's/^writePrecision .*/writePrecision 17;/' "$Z/cavity.$k/system/controlDict"
        sed -i -e 's/tolerance  *[0-9.e-]*;/tolerance 1e-15;/' -e 's/relTol  *[0-9.e-]*;/relTol 0;/' \
            "$Z/cavity.$k/system/fvSolution"
    done
    if (cd "$Z/cavity.of" && icoFoam > log.icoFoam 2>&1) &&
        "$BUILD/vela" -strict -case "$Z/cavity.vela" > "$Z/cavity.vela/log.vela" 2>&1 &&
        python3 "$HERE/../solvers/compare_fields.py" "$Z/cavity.vela/0.1" "$Z/cavity.of/0.1" 1e-9 U p phi \
            > "$Z/cavity.compare" 2>&1; then
        echo "ok   createZeroDirectory_cavity icoFoam (20 steps)"
        # Must-fail control: nu 0.01 -> 0.01001.
        rm -rf "$Z/cavity.ctl" && cp -r "$Z/cavity.vela" "$Z/cavity.ctl" && rm -rf "$Z/cavity.ctl/0.1"
        sed -i 's/0\.01;/0.01001;/' "$Z/cavity.ctl/constant/transportProperties"
        if "$BUILD/vela" -strict -case "$Z/cavity.ctl" > "$Z/cavity.ctl/log.vela" 2>&1 &&
            python3 "$HERE/../solvers/compare_fields.py" "$Z/cavity.ctl/0.1" "$Z/cavity.of/0.1" 1e-9 U p phi > /dev/null 2>&1; then
            echo "FAIL createZeroDirectory_cavity icoFoam control (nu x 1.001) matched"; fail=1
        fi
    else
        echo "FAIL createZeroDirectory_cavity icoFoam run"; cat "$Z/cavity.compare" 2>/dev/null; fail=1
    fi
    # motorBike (simpleFoam, kOmegaSST, binary boundary): the blockMesh
    # patches plus motorbike parts in motorBikeGroup and a zero-face patch.
    cp -r "$CZ/motorBike" "$Z/motorBike"
    (cd "$Z/motorBike" && PWD=$Z/motorBike blockMesh >/dev/null 2>&1)
    python3 - "$Z/motorBike/constant/polyMesh/boundary" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p, "rb").read().decode("latin-1")
i = s.rindex(")")
parts = [("motorBike_frt-fairing:001%1", "wall", "2(wall motorBikeGroup)", 12),
         ("motorBike_rider-body", "wall", "1(motorBikeGroup)", 3), ("emptyOne", "patch", None, 0)]
extra = "".join("    %s\n    {\n        type            %s;\n%s        nFaces          %d;\n        startFace       9999;\n    }\n"
                % (n, t, ("        inGroups        %s;\n" % g) if g else "", f) for n, t, g, f in parts)
s = s[:i] + extra + s[i:]
s = re.sub(r"\n(\d+)\n\(", lambda m: "\n%d\n(" % (int(m.group(1)) + len(parts)), s, count=1)
open(p, "wb").write(s.encode("latin-1"))
PY
    cz_pair createZeroDirectory_motorBike "$Z/motorBike"
    # Selectors: a pattern and a group, a later condition overriding an
    # earlier one; extra caseProperties entries; kEpsilon.
    cp -r "$Z/motorBike" "$Z/selectors"
    python3 - "$Z/selectors/system/caseProperties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("initialConditions\n{", 'note "extra entry";\nlevel 3;\n\ninitialConditions\n{\n    epsilon     uniform 14.855;', 1)
s = s.replace("patches         (upperWall);", 'patches         ("upper.*" lowerWall);')
s = s.replace("patches         (motorBikeGroup);", "patches         (motorBikeGroup wall);")
open(p, "w").write(s)
PY
    sed -i 's/RASModel .*/RASModel        kEpsilon;/' "$Z/selectors/constant/turbulenceProperties"
    cz_pair createZeroDirectory_selectors "$Z/selectors"
    sed -i 's/simulationType .*/simulationType  laminar;/' "$Z/selectors/constant/turbulenceProperties"
    cz_pair createZeroDirectory_laminar "$Z/selectors"
    # Failures: a patch no condition names, an unknown condition type, a
    # VALUE the values do not set.
    cp -r "$Z/selectors" "$Z/undefined"
    sed -i 's/patches         (motorBikeGroup wall);/patches         (wall);/' "$Z/undefined/system/caseProperties"
    cz_pair createZeroDirectory_undefinedPatch "$Z/undefined"
    cp -r "$Z/cavity" "$Z/badType" && sed -i '0,/type            noSlip;/s//type            sticky;/' "$Z/badType/system/caseProperties"
    cz_pair createZeroDirectory_unknownType "$Z/badType"
    cp -r "$Z/cavity" "$Z/noValue" && sed -i 's/            U           uniform (1 0 0);//' "$Z/noValue/system/caseProperties"
    cz_pair createZeroDirectory_missingValue "$Z/noValue"
    # snappyMultiRegionHeater (chtMultiRegionFoam, 5 regions).
    cp -r "$CZ/snappyMultiRegionHeater" "$Z/heater"
    python3 "$HERE/czd_fake_boundaries.py" "$Z/heater"
    cz_pair createZeroDirectory_heater "$Z/heater"
    # -parallel on the decomposed cavity (processor patches).
    cp -r "$Z/cavity" "$Z/parallel"
    cat >"$Z/parallel/system/decomposeParDict" <<'DD'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
coeffs { n (2 1 1); }
DD
    (cd "$Z/parallel" && mkdir -p 0 && PWD=$Z/parallel decomposePar -force >/dev/null 2>&1 && rm -rf 0)
    cz_pair createZeroDirectory_parallel "$Z/parallel" -parallel
    # The same in binary format (processor patches' matchTolerance).
    cp -r "$Z/cavity" "$Z/parallelBinary"
    cp "$Z/parallel/system/decomposeParDict" "$Z/parallelBinary/system/"
    sed -i 's/^writeFormat .*/writeFormat     binary;/' "$Z/parallelBinary/system/controlDict"
    (cd "$Z/parallelBinary" && mkdir -p 0 && PWD=$Z/parallelBinary decomposePar -force >/dev/null 2>&1 && rm -rf 0)
    cz_pair createZeroDirectory_parallelBinary "$Z/parallelBinary" -parallel
    # Must-fail control: another case's field.
    if ! diff <(sed -n '/^FoamFile/,$p' "$Z/cavity.of/0/U") <(sed -n '/^FoamFile/,$p' "$Z/motorBike.vela/0/U") >/dev/null; then
        echo "ok   createZeroDirectory_control (must-fail control failed as it should)"
    else echo "FAIL createZeroDirectory_control: must-fail control passed"; fail=1; fi
    rm -rf "${Z:?}"
fi

if selected patchSummary; then
    ps_pair() {  # name dir [options...]: compare the logs of both tools
        local name=$1 dir=$2
        shift 2
        local orc=0 vrc=0
        (cd "$dir" && PWD=$dir patchSummary "$@" >log.ps.of 2>&1) || orc=$?
        (cd "$dir" && "$BUILD/vela" patchSummary "$@" >log.ps.vela 2>log.ps.err) || vrc=$?
        if [ $orc -ne 0 ]; then
            if [ $vrc -ne 0 ]; then echo "ok   $name (both stop)"
            else echo "FAIL $name: OpenFOAM stops, vela patchSummary does not"; fail=1; fi
        elif [ $vrc -eq 2 ]; then echo "skip $name: $(tail -1 "$dir/log.ps.err")"
        elif [ $vrc -ne 0 ]; then echo "FAIL $name: vela patchSummary failed: $(tail -1 "$dir/log.ps.err")"; fail=1
        elif out=$(python3 "$HERE/compare_patch_summary.py" "$dir/log.ps.of" "$dir/log.ps.vela"); then echo "ok   $name"
        else echo "FAIL $name: $out"; fail=1; fi
    }
    P=$WORK/patchSummary
    rm -rf "${P:?}" && mkdir -p "$P"
    # Cavity variants.
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$P/cavity"
    (cd "$P/cavity" && PWD=$P/cavity blockMesh >/dev/null 2>&1)
    ps_pair patchSummary_cavity "$P/cavity"
    ps_pair patchSummary_cavityExpand "$P/cavity" -expand
    cp -r "$P/cavity" "$P/groups"
    # Same types on all walls; two groups cover both walls (the first in
    # OpenFOAM's hash order wins), a third only one of them.
    sed -i 's/type            noSlip;/type            fixedValue; value uniform (1 0 0);/' "$P/groups/0/U"
    sed -i 's/inGroups        1(wall);/inGroups        3(wall grpA walls2);/' "$P/groups/constant/polyMesh/boundary"
    sed -i '0,/inGroups        3(wall grpA walls2);/s//inGroups        4(wall grpA walls2 onlyMoving);/' \
        "$P/groups/constant/polyMesh/boundary"
    cp "$P/groups/0/p" "$P/groups/0/p.orig" && cp "$P/groups/0/p" "$P/groups/0/p~" && cp "$P/groups/0/p" "$P/groups/0/p.bak"
    gzip -c "$P/groups/0/U" >"$P/groups/0/Ugz.gz"
    printf '1 2 3\n' >"$P/groups/0/data.xy"
    printf '\n// comment\n/* block\n*/ (1 2)\n' >"$P/groups/0/table"
    : >"$P/groups/0/empty"
    # A point field (constraint override on the empty patch) and an
    # unknown condition (generic).
    cat >"$P/groups/0/pointDisplacement" <<'PD'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { movingWall { type fixedValue; value uniform (0 0 0); } ".*" { type someUnknownType; value uniform (0 0 0); } }
PD
    sed 's/zeroGradient/someUnknownType;\n        value uniform 0/' "$P/groups/0/p" >"$P/groups/0/q"
    sed -i 's/object      p;/object      q;/' "$P/groups/0/q"
    for t in 0.5 1; do cp -r "$P/groups/0" "$P/groups/$t"; done
    rm "$P/groups/1/U"
    ps_pair patchSummary_groups "$P/groups"
    ps_pair patchSummary_groupsExpand "$P/groups" -expand
    ps_pair patchSummary_latestTime "$P/groups" -latestTime
    ps_pair patchSummary_time "$P/groups" -time '0.5:1' -noZero
    ps_pair patchSummary_constant "$P/groups" -constant -time 0
    # No time directories: warning, then constant.
    cp -r "$P/cavity" "$P/noTime" && rm -rf "$P/noTime/0"
    ps_pair patchSummary_noTime "$P/noTime"
    # Unknown patch type (genericPatch) and a library adding types.
    cp -r "$P/cavity" "$P/libs"
    sed -i '0,/type            wall;/s//type            someNewPatch;/' "$P/libs/constant/polyMesh/boundary"
    cat >"$P/libs/0/k" <<'KF'
FoamFile { version 2.0; format ascii; class volScalarField; object k; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0.1;
boundaryField { movingWall { type fixedValue; value uniform 0.1; } fixedWalls { type kqRWallFunction; value uniform 0.1; } frontAndBack { type empty; } }
KF
    ps_pair patchSummary_genericPatch "$P/libs"
    echo 'libs ("libincompressibleTurbulenceModels.so");' >>"$P/libs/system/controlDict"
    ps_pair patchSummary_libs "$P/libs"
    # A region (cavity mesh and fields under constant/r1 and 0/r1).
    mkdir -p "$P/region/constant/r1" "$P/region/0" "$P/region/system"
    cp -r "$P/cavity/system/." "$P/region/system/" && cp -r "$P/cavity/constant/polyMesh" "$P/region/constant/r1/"
    ps_pair patchSummary_regionNoSchemes "$P/region" -region r1
    mkdir -p "$P/region/system/r1" && cp "$P/cavity/system/fvSchemes" "$P/cavity/system/fvSolution" "$P/region/system/r1/"
    cp -r "$P/groups/0" "$P/region/0/r1"
    ps_pair patchSummary_region "$P/region" -region r1
    # -parallel: the master's summary (processor patches).
    cp -r "$P/groups" "$P/parallel"
    cat >"$P/parallel/system/decomposeParDict" <<'DD'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
coeffs { n (2 1 1); }
DD
    (cd "$P/parallel" && PWD=$P/parallel decomposePar -time 0 >/dev/null 2>&1)
    orc=0
    (cd "$P/parallel" && PWD=$P/parallel mpirun --allow-run-as-root --oversubscribe -np 2 patchSummary -parallel \
        >log.ps.of 2>&1) || orc=$?
    (cd "$P/parallel" && "$BUILD/vela" patchSummary -parallel >log.ps.vela 2>log.ps.err) || orc=1
    if [ $orc -eq 0 ] && out=$(python3 "$HERE/compare_patch_summary.py" "$P/parallel/log.ps.of" "$P/parallel/log.ps.vela"); then
        echo "ok   patchSummary_parallel"
    else echo "FAIL patchSummary_parallel: ${out:-a run failed}"; fail=1; fi
    # Must-fail control: the vela log of another case.
    if ! python3 "$HERE/compare_patch_summary.py" "$P/groups/log.ps.of" "$P/cavity/log.ps.vela" >/dev/null; then
        echo "ok   patchSummary_control (must-fail control failed as it should)"
    else echo "FAIL patchSummary_control: must-fail control passed"; fail=1; fi
    # Every fourth tutorial with a blockMeshDict (coded conditions need a
    # compiler and a non-root user in OpenFOAM: skipped).
    k=0
    while IFS= read -r bm; do
        k=$((k + 1))
        [ $((k % 4)) -eq 1 ] || continue
        c=$(dirname "$(dirname "$bm")")
        rel=${c#"$TUT"/}
        case $rel in */oscillatingCylinder | */pipeCyclic) continue ;; esac
        d=$P/t_$(echo "$rel" | tr '/' '_')
        cp -r "$c" "$d"
        [ -d "$d/0" ] || { [ -d "$d/0.orig" ] && cp -r "$d/0.orig" "$d/0"; }
        (cd "$d" && PWD=$d timeout 120 blockMesh >/dev/null 2>&1) || { rm -rf "$d"; continue; }
        ps_pair "patchSummary_$(echo "$rel" | tr '/' '_')" "$d"
        rm -rf "$d"
    done < <(find "$TUT" -path '*/system/blockMeshDict' | sort)
    rm -rf "${P:?}"
fi

if selected foamList; then
    # A case with constant/, 0/, odd time names and processor directories.
    L=$WORK/foamList-case
    rm -rf "${L:?}" && mkdir -p "$L/system" "$L/constant"
    cp "$TUT/incompressible/icoFoam/cavity/cavity/system/controlDict" "$L/system/"
    for t in 0 0.5 1 1e-05 2 10 100 0.orig 1.5e+2 007; do mkdir -p "$L/$t"; done
    for p in 0 1 2; do for t in constant 0 3 4.5; do mkdir -p "$L/processor$p/$t"; done; done
    lt_pair() {  # name [options...]
        local name=$1
        shift
        local oo vo orc=0 vrc=0
        oo=$(cd "$L" && PWD=$L foamListTimes "$@" 2>/dev/null) || orc=$?
        vo=$(cd "$L" && "$BUILD/vela" foamListTimes "$@" 2>/dev/null) || vrc=$?
        if [ "$oo" = "$vo" ] && [ $((orc == 0)) = $((vrc == 0)) ]; then echo "ok   $name"
        else echo "FAIL $name: foamListTimes $* differs"; fail=1; fi
    }
    lt_pair foamListTimes_default
    lt_pair foamListTimes_latest -latestTime
    lt_pair foamListTimes_withZero -withZero
    lt_pair foamListTimes_constant -constant -withZero
    lt_pair foamListTimes_noZero -noZero -withZero
    lt_pair foamListTimes_ranges -time '0.5:2,100'
    lt_pair foamListTimes_open -time ':1 50:'
    lt_pair foamListTimes_nearest -time '3,0' -withZero
    lt_pair foamListTimes_rangeLatest -time ':1' -latestTime
    lt_pair foamListTimes_processor -processor
    lt_pair foamListTimes_processorLatest -processor -latestTime -noZero
    lt_pair foamListTimes_processorZero -processor -withZero -constant
    lt_pair foamListTimes_case -case "$L" -latestTime
    if [ "$(cd "$L" && PWD=$L foamListTimes -withZero 2>/dev/null)" != "$(cd "$L" && "$BUILD/vela" foamListTimes 2>/dev/null)" ]; then
        echo "ok   foamListTimes_control (must-fail control failed as it should)"
    else echo "FAIL foamListTimes_control: must-fail control passed"; fail=1; fi
    # -rm: compare what is left.
    cp -r "$L" "$L.of" && cp -r "$L" "$L.vela"
    (cd "$L.of" && PWD=$L.of foamListTimes -rm -time '1:10' >/dev/null 2>&1)
    (cd "$L.vela" && "$BUILD/vela" foamListTimes -rm -time '1:10' >/dev/null 2>&1)
    (cd "$L.of" && PWD=$L.of foamListTimes -rm -processor -latestTime >/dev/null 2>&1)
    (cd "$L.vela" && "$BUILD/vela" foamListTimes -rm -processor -latestTime >/dev/null 2>&1)
    if diff <(cd "$L.of" && find . | sort) <(cd "$L.vela" && find . | sort) >/dev/null; then echo "ok   foamListTimes_rm"
    else echo "FAIL foamListTimes_rm: remaining directories differ"; fail=1; fi
    rm -rf "${L:?}" "${L:?}.of" "${L:?}.vela"
    # foamListRegions on every tutorial with constant/regionProperties.
    while IFS= read -r f; do
        c=$(dirname "$(dirname "$f")")
        n=foamListRegions_$(echo "${c#"$TUT"/}" | tr '/' '_')
        for args in "" "solid" "fluid solid" "solid nosuch"; do
            # shellcheck disable=SC2086
            oo=$(cd "$c" && PWD=$c foamListRegions $args 2>&1)
            # shellcheck disable=SC2086
            vo=$(cd "$c" && "$BUILD/vela" foamListRegions $args 2>&1)
            if [ "$oo" != "$vo" ]; then echo "FAIL $n ($args): differs"; fail=1; continue 2; fi
        done
        echo "ok   $n"
    done < <(find "$TUT" -path '*/constant/regionProperties' | sort)
fi

# Runs both foamDictionary in copies of tutorial case <case> on <file> with
# the given options and compares the standard output, the success and the
# file afterwards (from the first divider line: the banners differ).
# expect = pass | fail. A must-fail control gives VelaCFD FD_VELA_ARGS.
fd_pair() {  # name case file expect [foamDictionary options...]
    local name=$1 c=$2 f=$3 expect=$4
    shift 4
    local W=$WORK/$name
    rm -rf "${W:?}" && mkdir -p "$W"
    cp -r "$TUT/$c" "$W/of" && cp -r "$TUT/$c" "$W/vela"
    local oo vo orc=0 vrc=0
    oo=$(cd "$W/of" && PWD="$W/of" foamDictionary "$f" "$@" 2>/dev/null) || orc=$?
    if [ -n "${FD_VELA_ARGS:-}" ]; then
        # shellcheck disable=SC2086
        vo=$(cd "$W/vela" && "$BUILD/vela" foamDictionary "$f" $FD_VELA_ARGS 2>"$W/vela.err") || vrc=$?
    else
        vo=$(cd "$W/vela" && "$BUILD/vela" foamDictionary "$f" "$@" 2>"$W/vela.err") || vrc=$?
    fi
    if [ $vrc = 2 ]; then echo "FAIL $name: refused: $(tail -1 "$W/vela.err")"; fail=1; return; fi
    local ok=1
    [ "$oo" = "$vo" ] || ok=0
    [ $((orc == 0)) = $((vrc == 0)) ] || ok=0
    cmp -s <(sed -n '/^\/\/ \* \* \*/,$p' "$W/of/$f") <(sed -n '/^\/\/ \* \* \*/,$p' "$W/vela/$f") || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${W:?}"; else echo "FAIL $name: output or $f differs"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; rm -rf "${W:?}"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected foamDictionary; then
    C=incompressible/icoFoam/cavity/cavity
    P=incompressible/simpleFoam/pitzDaily
    fd_pair foamDictionary_set "$C" system/controlDict pass -entry endTime -set 4
    fd_pair foamDictionary_value "$C" system/controlDict pass -entry endTime -value
    fd_pair foamDictionary_entry "$C" system/controlDict pass -entry endTime
    fd_pair foamDictionary_keywords "$C" system/controlDict pass -keywords
    fd_pair foamDictionary_subKeywords "$C" 0/U pass -entry boundaryField -keywords
    fd_pair foamDictionary_setValue "$C" 0/U pass -entry boundaryField.movingWall.value -set 'uniform (2 0 0)'
    fd_pair foamDictionary_slash "$C" 0/U pass -entry boundaryField/movingWall/value -value
    fd_pair foamDictionary_colon "$C" 0/U pass -entry boundaryField:movingWall:type
    fd_pair foamDictionary_setDict "$C" 0/U pass -entry boundaryField.movingWall \
        -set '{type uniformFixedValue; uniformValue (2 0 0);}'
    fd_pair foamDictionary_dictValue "$C" 0/U pass -entry boundaryField.movingWall -value
    fd_pair foamDictionary_addDict "$C" 0/U pass -entry boundaryField.newPatch -add '{type zeroGradient;}'
    fd_pair foamDictionary_addMissingDict "$C" 0/U pass -entry boundaryField.newPatch.type -add zeroGradient
    fd_pair foamDictionary_remove "$C" 0/U pass -entry boundaryField.fixedWalls -remove
    fd_pair foamDictionary_removeTop "$C" 0/U pass -entry internalField -remove
    fd_pair foamDictionary_solver "$C" system/fvSolution pass -entry solvers.p.solver -set PCG
    fd_pair foamDictionary_newSub "$C" system/fvSolution pass -entry PISO.nCorrectors -set 3
    fd_pair foamDictionary_precision "$C" system/controlDict pass -entry deltaT -value -precision 10
    fd_pair foamDictionary_printPrecision "$C" system/controlDict pass -precision 3
    fd_pair foamDictionary_diffSelf "$C" system/fvSchemes pass -diff system/fvSchemes
    fd_pair foamDictionary_diff "$C" system/fvSchemes pass -diff "$TUT/$P/system/fvSchemes"
    fd_pair foamDictionary_diffEntry "$C" system/fvSchemes pass -entry divSchemes -diff "$TUT/$P/system/fvSchemes"
    fd_pair foamDictionary_missing "$C" system/controlDict pass -entry nosuch -value
    fd_pair foamDictionary_pitzDaily "$P" 0/U pass -entry boundaryField.inlet.value -set 'uniform (5 0 0)'
    fd_pair foamDictionary_dimensioned "$P" constant/transportProperties pass -entry nu
    fd_pair foamDictionary_queryIncludeFunc "$P" system/controlDict pass -entry endTime -value
    fd_pair foamDictionary_pattern incompressible/pimpleFoam/RAS/TJunction system/fvSolution pass \
        -entry solvers.kFinal -value
    fd_pair foamDictionary_quotedKeys combustion/PDRFoam/pipeLattice system/fvSolution pass \
        -entry solvers.p.solver -set PBiCGStab
    FD_VELA_ARGS="-entry endTime -set 5" fd_pair foamDictionary_control "$C" system/controlDict fail -entry endTime -set 4
    # Every third tutorial dictionary (system, constant, 0, 0.orig; no
    # meshes or surfaces) printed whole. OpenFOAM failures and VelaCFD
    # refusals (#includeFunc, #eval, nested or undefined variables) are
    # counted, not failed.
    k=0 same=0 refused=0
    while IFS= read -r f; do
        k=$((k + 1))
        [ $((k % 3)) = 0 ] || continue
        d=$(dirname "$f")
        while case $(basename "$d") in system | constant | 0 | 0.orig) false ;; *) true ;; esac && [ "$d" != / ]; do
            d=$(dirname "$d")
        done
        c=$(dirname "$d")
        r=${f#"$c"/}
        oo=$(cd "$c" && PWD=$c foamDictionary "$r" 2>/dev/null) || continue
        vrc=0
        vo=$(cd "$c" && "$BUILD/vela" foamDictionary "$r" 2>/dev/null) || vrc=$?
        if [ $vrc = 2 ]; then refused=$((refused + 1)); continue; fi
        if [ $vrc != 0 ] || [ "$oo" != "$vo" ]; then echo "FAIL foamDictionary_print ${f#"$TUT"/}"; fail=1
        else same=$((same + 1)); fi
    done < <(find "$TUT" -type f \( -path '*/system/*' -o -path '*/constant/*' -o -path '*/0/*' -o -path '*/0.orig/*' \) \
        ! -path '*/polyMesh/*' ! -path '*/triSurface/*' -size -300k \
        ! \( -name '*.gz' -o -name '*.stl' -o -name '*.obj' -o -name '*.eMesh' -o -name '*.dat' -o -name '*.csv' \
        -o -name '*.ftr' -o -name '*.vtk' -o -name '*.png' -o -name '*.orig' \) | sort)
    echo "ok   foamDictionary_print: $same files identical, $refused refused"
fi

# Runs both surfaceTransformPoints on <input> (copied under its own name)
# into out.obj in <name>.of / <name>.vela with the given options and
# compares the bytes, the date line dropped. expect = pass | fail |
# tutorial (refusals and OpenFOAM failures are skipped). A must-fail
# control gives VelaCFD the input STP_VELA_INPUT.
stp_pair() {  # name input expect [surfaceTransformPoints options...]
    local name=$1 input=$2 expect=$3
    shift 3
    local in
    in=$(basename "$input")
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    mkdir -p "$WORK/$name.of" "$WORK/$name.vela"
    cp "$input" "$WORK/$name.of/$in"
    cp "${STP_VELA_INPUT:-$input}" "$WORK/$name.vela/$in"
    (cd "$WORK/$name.of" && surfaceTransformPoints "$@" "$in" out.obj >log 2>&1) || {
        if [ "$expect" = tutorial ]; then echo "skipped $name: OpenFOAM surfaceTransformPoints failed"
        else echo "FAIL $name: OpenFOAM surfaceTransformPoints failed"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; }
    local rc=0
    (cd "$WORK/$name.vela" && "$BUILD/vela" surfaceTransformPoints "$@" "$in" out.obj >log 2>&1) || rc=$?
    if [ $rc = 2 ] && [ "$expect" = tutorial ]; then
        echo "refused $name: $(tail -1 "$WORK/$name.vela/log" | cut -c1-90)"
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return; fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela surfaceTransformPoints failed:"; tail -3 "$WORK/$name.vela/log"; fail=1; return; fi
    local ok=1
    cmp -s <(tail -n +2 "$WORK/$name.of/out.obj") <(tail -n +2 "$WORK/$name.vela/out.obj") || ok=0
    if [ "$expect" != fail ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: out.obj differs"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected surfaceTransformPoints; then
    G=$WORK/stp-cases
    rm -rf "${G:?}" && mkdir -p "$G"
    # The two tutorial commands (box.obj stands in at 3 refinement levels).
    B=$TUT/mesh/snappyHexMesh/distributedTriSurfaceMesh/constant/triSurface/box_12.obj
    if [ -f "$B" ]; then
        cp "$B" "$G/box_12_0.obj"
        for i in 1 2 3; do (cd "$G" && surfaceRefineRedGreen "box_12_$((i - 1)).obj" "box_12_$i.obj" >/dev/null 2>&1); done
        stp_pair surfaceTransformPoints_distributedTriSurfaceMesh "$G/box_12_3.obj" pass \
            -rotate '((1 0 0)(1 0.8 0.9))' -translate '(0.1 0.101 0.103)'
        STP_VELA_INPUT=$G/box_12_2.obj stp_pair surfaceTransformPoints_control "$G/box_12_3.obj" fail \
            -rotate '((1 0 0)(1 0.8 0.9))'
    fi
    S=$TUT/preProcessing/decompositionConstraints/geometric/constant/triSurface/blob.stl.gz
    [ -f "$S" ] && stp_pair surfaceTransformPoints_geometric "$S" pass \
        -translate '(0 0 5)' -origin '(0 0 5)' -rotate-angle '((1 0 0) 45)'
    # OBJ details: faces before any group, polygons, a group given twice
    # out of order, an empty group, comments, '\' continuation, v/vt/vn
    # indices, records MeshedSurface skips.
    cat >"$G/poly.obj" <<'SURF'
# comment
o thing
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 \
  0
v 0.5 0.5 1.25
vt 0 0
f 1 2 3 4
g sides
f 1/1 2/1 5/1
g empty
g top
f 2//1 3//1 5//1
g sides
f 3 4 5
f 4 1 5
l 1 2
SURF
    stp_pair surfaceTransformPoints_poly_translate "$G/poly.obj" pass -translate '(0.1 -2 3e-3)'
    stp_pair surfaceTransformPoints_poly_rpy "$G/poly.obj" pass -origin '(0.5 0.5 0)' -rollPitchYaw '(10 20 30)' -scale 2
    stp_pair surfaceTransformPoints_poly_ypr "$G/poly.obj" pass -yawPitchRoll '(30 -20 10)' -scale '(1 2 0.001)'
    stp_pair surfaceTransformPoints_poly_flip "$G/poly.obj" pass -rotate '((0 0 1)(0 0 -1))'
    stp_pair surfaceTransformPoints_poly_origin_only "$G/poly.obj" pass -translate '(0.3 0.1 0.7)' -origin '(1.1 2.3 0.7)'
    # ASCII STL: an unnamed solid and named solids out of order.
    cat >"$G/solids.stl" <<'SURF'
solid
  facet normal 0 0 -1
    outer loop
      vertex 0 0 0
      vertex 1 1 0
      vertex 1 0 0
    endloop
  endfacet
endsolid
solid b
  facet normal 0 0 1
    outer loop
      vertex 0 0 0
      vertex 1 0 0
      vertex 0.5 0.5 1
    endloop
  endfacet
endsolid b
solid a
  facet normal 0 0 1
    outer loop
      vertex 1 0 0
      vertex 1 1 0
      vertex 0.5 0.5 1
    endloop
  endfacet
endsolid a
solid b
  facet normal 0 0 1
    outer loop
      vertex 1 1 0
      vertex 0 1 0
      vertex 0.5 0.5 1
    endloop
  endfacet
endsolid b
SURF
    stp_pair surfaceTransformPoints_stl_solids "$G/solids.stl" pass -rotate-angle '((1 1 1) 33)' -scale 0.5
    (cd "$G" && surfaceConvert solids.stl solidsb.stlb >/dev/null 2>&1 && mv solidsb.stlb solidsb.stl) &&
        stp_pair surfaceTransformPoints_stl_binary "$G/solidsb.stl" pass -translate '(1 2 3)' -rollPitchYaw '(0 90 0)'
    # Every tutorial OBJ and STL surface under 2 MB.
    while IFS= read -r f; do
        n=$(echo "${f#"$TUT"/}" | tr '/.' '__')
        stp_pair "surfaceTransformPoints_$n" "$f" tutorial \
            -translate '(0.01 -0.02 0.03)' -origin '(1 2 3)' -rollPitchYaw '(15 -25 35)' -scale '(1.5 0.5 2)'
    done < <(find "$TUT" -path '*triSurface*' \( -name '*.obj' -o -name '*.stl' -o -name '*.obj.gz' -o -name '*.stl.gz' \) -size -2M | sort)
    rm -rf "${G:?}"
fi

etr_pair() {  # name input-dir expect [extrudeToRegionMesh args...]
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    if [ -n "${ETR_VELA_SED:-}" ]; then
        sed -i "$ETR_VELA_SED" "$WORK/$name.vela"/system/extrudeToRegionMeshDict*
    fi
    local rc=0
    (cd "$WORK/$name.vela" && "$BUILD/vela" extrudeToRegionMesh "$@" >log.etr 2>&1) || rc=$?
    if [ "$expect" = refused ]; then
        if [ $rc = 2 ]; then echo "ok   $name refused: $(tail -1 "$WORK/$name.vela/log.etr" | cut -c1-90)"
        else echo "FAIL $name: expected a refusal, exit code $rc"; fail=1; fi
        rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; return
    fi
    if [ $rc != 0 ]; then
        echo "FAIL $name: vela extrudeToRegionMesh failed:"; tail -3 "$WORK/$name.vela/log.etr"; fail=1; return; fi
    (cd "$WORK/$name.of" && extrudeToRegionMesh "$@" >log.etr 2>&1) || {
        echo "FAIL $name: OpenFOAM extrudeToRegionMesh failed"; fail=1; return; }
    local res ok=1
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.etr | cut -c1-300) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

etr_case() {  # dir topoSet-actions extrudeToRegionMeshDict-body
    local d=$1
    rm -rf "$d" && mkdir -p "$d/system" "$d/constant"
    cat >"$d/system/controlDict" <<DICT
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application icoFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 0.1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 8; writeCompression off;
timeFormat general; timePrecision 6;
DICT
    cat >"$d/system/fvSchemes" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
DICT
    echo 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }' >"$d/system/fvSolution"
    # A sheared, graded box: patches bottom (wall), top, sides (wall).
    cat >"$d/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ((0 0 0) (1 0 0.05) (1.07 1 0.05) (0.07 1 0) (0 0 1) (1 0 1.05) (1.07 1 1.05) (0.07 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (1 1.3 1));
boundary (
 bottom { type wall; faces ((0 3 2 1)); }
 top { type patch; faces ((4 5 6 7)); }
 sides { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2)); }
);
DICT
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions ( %s );\n' \
        "$2" >"$d/system/topoSetDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object extrudeToRegionMeshDict; }\n%s\n' \
        "$3" >"$d/system/extrudeToRegionMeshDict"
    (cd "$d" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1)
}

if selected extrudeToRegionMesh; then
    E=$WORK/etr-cases
    rm -rf "${E:?}" && mkdir -p "$E"
    # Synthetic zones on the sheared box: an internal plane (y ~ 0.45) with
    # its two orientations, split into two adjacent zones (inter-zone
    # cyclics), an inner piece of it (zone side patch), part of a wall.
    MID='{ name lo; type cellSet; action new; source boxToCell; box (-1 -1 -1) (2 0.45 2); }
 { name pl; type faceSet; action new; source cellToFace; set lo; option all; }
 { name hi; type cellSet; action new; source cellToCell; set lo; } { name hi; type cellSet; action invert; }
 { name pl; type faceSet; action subset; source cellToFace; set hi; option all; }'
    TWO="$MID { name a; type faceSet; action new; source faceToFace; set pl; }
 { name a; type faceSet; action subset; source boxToFace; box (-1 -1 -1) (0.5 2 2); }
 { name b; type faceSet; action new; source faceToFace; set pl; } { name b; type faceSet; action subtract; source faceToFace; set a; }
 { name za; type faceZoneSet; action new; source setsToFaceZone; faceSet a; cellSet lo; }
 { name zb; type faceZoneSet; action new; source setsToFaceZone; faceSet b; cellSet hi; }"
    INNER="$MID { name pl; type faceSet; action subset; source boxToFace; box (0.2 -1 0.3) (0.8 2 0.8); }
 { name fz; type faceZoneSet; action new; source setsToFaceZone; faceSet pl; cellSet lo; }"
    BND='{ name b; type faceSet; action new; source patchToFace; patch bottom; }
 { name b; type faceSet; action subset; source boxToFace; box (0.3 -1 -1) (2 2 0.6); }
 { name fb; type faceZoneSet; action new; source setToFaceZone; faceSet b; }'
    BASE='region film; oneD false; sampleMode nearestPatchFace; extrudeModel linearNormal; adaptMesh true;
linearNormalCoeffs { thickness 0.02; }'
    etr_case "$E/internal" "$MID { name fz; type faceZoneSet; action new; source setsToFaceZone; faceSet pl; cellSet lo; }" \
        "$BASE faceZones (fz); nLayers 3; expansionRatio 1.3;"
    etr_case "$E/flipped" "$MID { name fz; type faceZoneSet; action new; source setsToFaceZone; faceSet pl; cellSet hi; }" \
        "$BASE faceZones (fz); nLayers 2;"
    etr_case "$E/twoZones" "$TWO" "$BASE faceZones (za zb); nLayers 2;"
    etr_case "$E/inner" "$INNER" "$BASE faceZones (fz); nLayers 1;"
    etr_case "$E/boundary" "$BND" "$BASE faceZones (fb); nLayers 2; expansionRatio 0.8;"
    etr_case "$E/oneD" "$BND" "region film; oneD true; nonManifold true; oneDPolyPatchType empty; sampleMode nearestCell;
extrudeModel linearNormal; adaptMesh true; linearNormalCoeffs { thickness 0.02; firstCellThickness 0.004; }
faceZones (fb); nLayers 3; expansionRatio 1.2;"
    etr_case "$E/linearDirection" "$INNER" "region film; oneD false; sampleMode nearestPatchFace; extrudeModel linearDirection;
adaptMesh false; linearDirectionCoeffs { direction (0.1 1 0); thickness 0.03; } faceZones (fz); nLayers 2;"
    etr_case "$E/wedge" "$BND" "region film; oneD true; oneDPolyPatchType wedge; sampleMode nearestPatchFace;
extrudeModel linearNormal; adaptMesh true; linearNormalCoeffs { thickness 0.02; } faceZones (fb); nLayers 3;"
    for c in internal flipped twoZones inner boundary oneD linearDirection; do
        etr_pair "extrudeToRegionMesh_$c" "$E/$c" pass -overwrite
    done
    etr_pair extrudeToRegionMesh_newTime "$E/inner" pass
    etr_pair extrudeToRegionMesh_wedge "$E/wedge" refused -overwrite
    ETR_VELA_SED='s/thickness 0.02;/thickness 0.0201;/' etr_pair extrudeToRegionMesh_control "$E/internal" fail -overwrite
    # A second region: the mesh in constant/fluid, run with -region fluid.
    cp -r "$E/inner" "$E/region"
    (cd "$E/region" && mkdir -p constant/fluid system/fluid && mv constant/polyMesh constant/fluid/ &&
        mv system/extrudeToRegionMeshDict system/fluid/ && cp system/fv* system/fluid/)
    etr_pair extrudeToRegionMesh_region "$E/region" pass -region fluid -overwrite
    # The tutorials, with their Allrun steps before extrudeToRegionMesh.
    etr_tutorial() {  # name tutorial-path extrude-args -- commands...
        local name=$1 src=$TUT/$2 args=$3
        shift 4
        [ -d "$src" ] || return 0
        rm -rf "${E:?}/$name" && cp -r "$src" "$E/$name" && chmod -R u+w "$E/$name"
        [ -d "$E/$name/0.orig" ] && [ ! -d "$E/$name/0" ] && cp -r "$E/$name/0.orig" "$E/$name/0"
        local c
        for c in "$@"; do
            (cd "$E/$name" && eval "$c" >>log.prepare 2>&1) || { echo "FAIL $name: OpenFOAM '$c' failed"; fail=1; return 0; }
        done
        # shellcheck disable=SC2086
        etr_pair "extrudeToRegionMesh_$name" "$E/$name" pass $args
    }
    P=lagrangian/reactingParcelFoam
    F=combustion/fireFoam/LES
    etr_tutorial cylinder $P/cylinder -overwrite -- blockMesh topoSet
    etr_tutorial splashPanel $P/splashPanel -overwrite -- blockMesh "topoSet -dict system/wallFilmRegion.topoSet"
    etr_tutorial rivuletPanel $P/rivuletPanel -overwrite -- blockMesh "topoSet -dict system/wallFilmRegion.topoSet"
    etr_tutorial hotBoxes $P/hotBoxes -overwrite -- blockMesh topoSet "subsetMesh c0 -patch wallFilm -overwrite" \
        ./patchifyObstacles
    etr_tutorial oppositeBurningPanels $F/oppositeBurningPanels -overwrite -- blockMesh \
        "topoSet -dict system/cRefine.topoSetDict" "refineMesh -overwrite -dict system/refineMeshDict" \
        "topoSet -dict system/f.topoSetDict"
    etr_tutorial simplePMMApanel $F/simplePMMApanel -overwrite -- blockMesh topoSet
    etr_tutorial flameSpreadFilm $F/flameSpreadWaterSuppressionPanel \
        "-dict system/extrudeToRegionMeshDictFilm -overwrite" -- blockMesh topoSet "createPatch -overwrite"
    etr_tutorial flameSpreadPyrolysis $F/flameSpreadWaterSuppressionPanel \
        "-dict system/extrudeToRegionMeshDictPyr -overwrite" -- blockMesh topoSet "createPatch -overwrite" \
        "extrudeToRegionMesh -dict system/extrudeToRegionMeshDictFilm -overwrite"
    rm -rf "${E:?}"
fi

ecg_pair() {  # name input-dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    if [ -n "${ECG_VELA_SED:-}" ]; then sed -i "$ECG_VELA_SED" "$WORK/$name.vela/system/controlDict"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" createExternalCoupledPatchGeometry "$@" >log.ecg 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.ecg"; fail=1; return; }
    (cd "$WORK/$name.of" && createExternalCoupledPatchGeometry "$@" >log.ecg 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local ok=1
    diff -r -x 'log.*' -x 'system' "$WORK/$name.of" "$WORK/$name.vela" >/dev/null || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else diff -r -x 'log.*' -x system "$WORK/$name.of" "$WORK/$name.vela" | head -5 || true; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected createExternalCoupledPatchGeometry; then
    X=$WORK/ecg-cases
    rm -rf "${X:?}" && mkdir -p "$X"
    S=$TUT/compressible/rhoPimpleFoam/RAS/externalCoupledSquareBendLiq
    H=$TUT/heatTransfer/chtMultiRegionFoam/externalCoupledHeater
    if [ -d "$S" ]; then
        cp -r "$S" "$X/sb" && chmod -R u+w "$X/sb"
        (cd "$X/sb" && blockMesh >log.blockMesh 2>&1 && changeDictionary >log.changeDictionary 2>&1)
        ecg_pair createExternalCoupledPatchGeometry_squareBend "$X/sb" pass coupleGroup
        ecg_pair createExternalCoupledPatchGeometry_regex "$X/sb" pass '"(coupleGroup|walls)"' -commsDir comms2
        ecg_pair createExternalCoupledPatchGeometry_groupRegex "$X/sb" pass '"couple.*"'
        ECG_VELA_SED='s/writePrecision .*/writePrecision 5;/' \
            ecg_pair createExternalCoupledPatchGeometry_control "$X/sb" fail coupleGroup
    fi
    if [ -d "$H" ]; then
        cp -r "$H" "$X/heater" && chmod -R u+w "$X/heater"
        (
            cd "$X/heater" && cp -r 0.orig 0 && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1 &&
                splitMeshRegions -cellZones -overwrite >log.split 2>&1
            for r in bottomWater topAir heater leftSolid rightSolid; do changeDictionary -region $r >log.cd.$r 2>&1; done
        )
        ecg_pair createExternalCoupledPatchGeometry_heater "$X/heater" pass -regions '(topAir heater)' coupleGroup
        ecg_pair createExternalCoupledPatchGeometry_heaterRegion "$X/heater" pass -region heater coupleGroup
    fi
    rm -rf "${X:?}"
fi

fa_pair() {  # name input-dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    if [ -n "${FA_VELA_SED:-}" ]; then sed -i "$FA_VELA_SED" "$WORK/$name.vela/constant/viewFactorsDict"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" faceAgglomerate "$@" >log.fa 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.fa"; fail=1; return; }
    (cd "$WORK/$name.of" && faceAgglomerate "$@" >log.fa 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local ok=1 res
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.fa constant/viewFactorsDict) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected faceAgglomerate; then
    A=$WORK/fa-cases
    rm -rf "${A:?}" && mkdir -p "$A"
    fa_case() {  # dir blockMesh-body viewFactorsDict-body
        mkdir -p "$1/system" "$1/constant" "$1/0"
        local h='FoamFile { version 2.0; format ascii; class dictionary; object'
        printf '%s controlDict; }\napplication none; startFrom startTime; startTime 0; stopAt endTime; endTime 1;\ndeltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 6;\n' "$h" >"$1/system/controlDict"
        printf '%s fvSchemes; }\nddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n' "$h" >"$1/system/fvSchemes"
        printf '%s fvSolution; }\n' "$h" >"$1/system/fvSolution"
        printf '%s blockMeshDict; }\nscale 1;\n%s\n' "$h" "$2" >"$1/system/blockMeshDict"
        printf '%s viewFactorsDict; }\n%s\n' "$h" "$3" >"$1/constant/viewFactorsDict"
        (cd "$1" && blockMesh >log.blockMesh 2>&1)
    }
    # A curved (arc) mesh: feature angles matter; a regex entry; mergeLevels.
    fa_case "$A/annulus" '
vertices ( (1 0 0) (2 0 0) (0 2 0) (0 1 0) (1 0 0.5) (2 0 0.5) (0 2 0.5) (0 1 0.5) );
blocks ( hex (0 1 2 3 4 5 6 7) (7 23 5) simpleGrading (1.5 1 1) );
edges ( arc 1 2 (1.41421356 1.41421356 0) arc 0 3 (0.70710678 0.70710678 0)
        arc 5 6 (1.41421356 1.41421356 0.5) arc 4 7 (0.70710678 0.70710678 0.5) );
boundary ( inner { type wall; faces ((0 4 7 3)); } outer { type wall; faces ((1 2 6 5)); }
 sides { type patch; faces ((0 1 5 4) (3 7 6 2)); } top { type wall; faces ((4 5 6 7)); }
 bottom { type wall; faces ((0 3 2 1)); } );' '
writeFacesAgglomeration true;
inner { nFacesInCoarsestLevel 9; featureAngle 5; }
outer { nFacesInCoarsestLevel 4; featureAngle 30; mergeLevels 1; }
"(top|bottom)" { nFacesInCoarsestLevel 13; }
sides { nFacesInCoarsestLevel 3; featureAngle 10; mergeLevels 3; }'
    fa_pair faceAgglomerate_annulus "$A/annulus" pass -dict constant/viewFactorsDict
    FA_VELA_SED='s/nFacesInCoarsestLevel 9;/nFacesInCoarsestLevel 500;/' \
        fa_pair faceAgglomerate_control "$A/annulus" fail -dict constant/viewFactorsDict
    # Graded box with cyclic patches (never agglomerated), uniform sub-lists.
    fa_case "$A/box" '
vertices ( (0 0 0) (2 0 0) (2 1.2 0) (0 1.2 0) (0 0 0.6) (2 0 0.6) (2 1.2 0.6) (0 1.2 0.6) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 12 6) simpleGrading (1 2 1) );
boundary ( left { type wall; faces ((0 4 7 3)); } right { type wall; faces ((1 2 6 5)); }
 lower { type wall; faces ((0 1 5 4)); } upper { type patch; faces ((3 7 6 2)); }
 front { type cyclic; neighbourPatch back; faces ((4 5 6 7)); }
 back { type cyclic; neighbourPatch front; faces ((0 3 2 1)); } );' '
writeFacesAgglomeration false;
"(left|right)" { nFacesInCoarsestLevel 5; }
lower { nFacesInCoarsestLevel 1; }
upper { nFacesInCoarsestLevel 50; featureAngle 45; }
front { nFacesInCoarsestLevel 10; }'
    fa_pair faceAgglomerate_box "$A/box" pass -dict constant/viewFactorsDict
    # 2-D: empty patches, short lists.
    for n in 1 3; do
        fa_case "$A/small$n" '
vertices ( (0 0 0) (2 0 0) (2 1.2 0) (0 1.2 0) (0 0 0.6) (2 0 0.6) (2 1.2 0.6) (0 1.2 0.6) );
blocks ( hex (0 1 2 3 4 5 6 7) (3 4 1) simpleGrading (1 1 1) );
boundary ( left { type wall; faces ((0 4 7 3)); } right { type wall; faces ((1 2 6 5)); }
 lower { type wall; faces ((0 1 5 4)); } upper { type patch; faces ((3 7 6 2)); }
 front { type empty; faces ((4 5 6 7)); } back { type empty; faces ((0 3 2 1)); } );' "
writeFacesAgglomeration true;
\".*\" { nFacesInCoarsestLevel $n; }"
        fa_pair faceAgglomerate_small$n "$A/small$n" pass -dict constant/viewFactorsDict
    done
    # The tutorials, after their Allrun.pre steps.
    R=$TUT/heatTransfer/chtMultiRegionSimpleFoam/multiRegionHeaterRadiation
    if [ -d "$R" ]; then
        cp -r "$R" "$A/mhr" && chmod -R u+w "$A/mhr"
        (
            cd "$A/mhr" && cp -r 0.orig 0 && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1 &&
                splitMeshRegions -cellZones -overwrite >log.split 2>&1
            for r in bottomAir topAir heater leftSolid rightSolid; do changeDictionary -region $r >log.cd.$r 2>&1; done
        )
        for r in bottomAir topAir; do
            fa_pair faceAgglomerate_heaterRadiation_$r "$A/mhr" pass -region $r -dict constant/viewFactorsDict
        done
    fi
    R=$TUT/heatTransfer/chtMultiRegionFoam/externalSolarLoad
    if [ -d "$R" ]; then
        cp -r "$R" "$A/esl" && chmod -R u+w "$A/esl"
        (
            cd "$A/esl" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1 &&
                splitMeshRegions -cellZones -overwrite >log.split 2>&1
            rm -rf 0 0/domain3 constant/domain3 system/domain3 && cp -r 0.orig 0
            for r in air floor solid; do changeDictionary -region $r -subDict dictionaryReplacement >log.cd.$r 2>&1; done
        )
        fa_pair faceAgglomerate_externalSolarLoad "$A/esl" pass -region air -dict constant/viewFactorsDict
    fi
    rm -rf "${A:?}"
fi

vfg_pair() {  # name input-dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    if [ -n "${VFG_VELA_CMD:-}" ]; then (cd "$WORK/$name.vela" && eval "$VFG_VELA_CMD"); fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" viewFactorsGen "$@" >log.vfg 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.vfg"; fail=1; return; }
    (cd "$WORK/$name.of" && viewFactorsGen "$@" >log.vfg 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local ok=1 res
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.vfg constant/polyMesh) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected viewFactorsGen; then
    V=$WORK/vfg-cases
    rm -rf "${V:?}" && mkdir -p "$V"
    vfg_case() {  # dir blockMesh-body viewFactorsDict-body (then OpenFOAM's faceAgglomerate)
        mkdir -p "$1/system" "$1/constant" "$1/0"
        local h='FoamFile { version 2.0; format ascii; class dictionary; object'
        printf '%s controlDict; }\napplication none; startFrom startTime; startTime 0; stopAt endTime; endTime 1;\ndeltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 6;\n' "$h" >"$1/system/controlDict"
        printf '%s fvSchemes; }\nddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n' "$h" >"$1/system/fvSchemes"
        printf '%s fvSolution; }\n' "$h" >"$1/system/fvSolution"
        printf '%s blockMeshDict; }\nscale 1;\n%s\n' "$h" "$2" >"$1/system/blockMeshDict"
        printf '%s viewFactorsDict; }\n%s\n' "$h" "$3" >"$1/constant/viewFactorsDict"
        (cd "$1" && blockMesh >log.blockMesh 2>&1 && faceAgglomerate -dict constant/viewFactorsDict >log.fa 2>&1)
    }
    G='inGroups (viewFactorWall);'
    # Curved walls, agglomerated with feature angles.
    vfg_case "$V/annulus" "
vertices ( (1 0 0) (2 0 0) (0 2 0) (0 1 0) (1 0 0.5) (2 0 0.5) (0 2 0.5) (0 1 0.5) );
blocks ( hex (0 1 2 3 4 5 6 7) (7 23 5) simpleGrading (1.5 1 1) );
edges ( arc 1 2 (1.41421356 1.41421356 0) arc 0 3 (0.70710678 0.70710678 0)
        arc 5 6 (1.41421356 1.41421356 0.5) arc 4 7 (0.70710678 0.70710678 0.5) );
boundary ( inner { type wall; $G faces ((0 4 7 3)); } outer { type wall; $G faces ((1 2 6 5)); }
 sides { type patch; faces ((0 1 5 4) (3 7 6 2)); } top { type wall; $G faces ((4 5 6 7)); }
 bottom { type wall; $G faces ((0 3 2 1)); } );" "
writeFacesAgglomeration false; writeViewFactorMatrix true;
inner { nFacesInCoarsestLevel 9; featureAngle 5; }
outer { nFacesInCoarsestLevel 4; featureAngle 30; mergeLevels 1; }
\"(top|bottom)\" { nFacesInCoarsestLevel 13; }"
    vfg_pair viewFactorsGen_annulus "$V/annulus" pass
    # An L-shaped room: walls hide each other; a wall patch outside the group.
    vfg_case "$V/lroom" "
vertices ( (0 0 0) (1 0 0) (2 0 0) (0 1 0) (1 1 0) (2 1 0) (0 2 0) (1 2 0)
           (0 0 1) (1 0 1) (2 0 1) (0 1 1) (1 1 1) (2 1 1) (0 2 1) (1 2 1) );
blocks ( hex (0 1 4 3 8 9 12 11) (5 5 4) simpleGrading (1 1 1)
         hex (1 2 5 4 9 10 13 12) (5 5 4) simpleGrading (1 1 1)
         hex (3 4 7 6 11 12 15 14) (5 5 4) simpleGrading (1 1 1) );
boundary ( walls { type wall; $G faces ((0 8 11 3) (3 11 14 6) (0 1 9 8) (1 2 10 9) (2 5 13 10)
     (4 5 13 12) (4 12 15 7) (6 14 15 7)); }
 floor { type wall; $G faces ((0 3 4 1) (1 4 5 2) (3 6 7 4)); }
 ceiling { type wall; faces ((8 9 12 11) (9 10 13 12) (11 12 15 14)); } );" "
writeFacesAgglomeration false; writeViewFactorMatrix true;
walls { nFacesInCoarsestLevel 12; }
floor { nFacesInCoarsestLevel 5; }"
    vfg_pair viewFactorsGen_lroom "$V/lroom" pass
    cp -r "$V/lroom" "$V/lroomRays" && echo 'dumpRays true;' >>"$V/lroomRays/constant/viewFactorsDict"
    vfg_pair viewFactorsGen_dumpRays "$V/lroomRays" pass
    VFG_VELA_CMD="sed -i '0,/2(viewFactorWall wall)/s//1(wall)/' constant/polyMesh/boundary" \
        vfg_pair viewFactorsGen_control "$V/lroom" fail
    # 2-D (empty patches): the crossed-strings formula.
    vfg_case "$V/flat" "
vertices ( (0 0 0) (2 0 0) (2 1.2 0) (0 1.2 0) (0 0 0.6) (2 0 0.6) (2 1.2 0.6) (0 1.2 0.6) );
blocks ( hex (0 1 2 3 4 5 6 7) (8 6 1) simpleGrading (1 1 1) );
boundary ( left { type wall; $G faces ((0 4 7 3)); } right { type wall; $G faces ((1 2 6 5)); }
 lower { type wall; $G faces ((0 1 5 4)); } upper { type wall; $G faces ((3 7 6 2)); }
 front { type empty; faces ((4 5 6 7)); } back { type empty; faces ((0 3 2 1)); } );" "
writeFacesAgglomeration false; writeViewFactorMatrix true;
\"(lower|upper)\" { nFacesInCoarsestLevel 3; }"
    vfg_pair viewFactorsGen_2D "$V/flat" pass
    # The tutorials, after their Allrun.pre steps and faceAgglomerate.
    R=$TUT/heatTransfer/chtMultiRegionSimpleFoam/multiRegionHeaterRadiation
    if [ -d "$R" ]; then
        cp -r "$R" "$V/mhr" && chmod -R u+w "$V/mhr"
        (
            cd "$V/mhr" && cp -r 0.orig 0 && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1 &&
                splitMeshRegions -cellZones -overwrite >log.split 2>&1
            for r in bottomAir topAir heater leftSolid rightSolid; do changeDictionary -region $r >log.cd.$r 2>&1; done
            for r in bottomAir topAir; do faceAgglomerate -region $r -dict constant/viewFactorsDict >log.fa.$r 2>&1; done
        )
        for r in bottomAir topAir; do
            vfg_pair viewFactorsGen_heaterRadiation_$r "$V/mhr" pass -region $r
        done
    fi
    R=$TUT/heatTransfer/chtMultiRegionFoam/externalSolarLoad
    if [ -d "$R" ]; then
        cp -r "$R" "$V/esl" && chmod -R u+w "$V/esl"
        (
            cd "$V/esl" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1 &&
                splitMeshRegions -cellZones -overwrite >log.split 2>&1
            rm -rf 0 0/domain3 constant/domain3 system/domain3 && cp -r 0.orig 0
            for r in air floor solid; do changeDictionary -region $r -subDict dictionaryReplacement >log.cd.$r 2>&1; done
            faceAgglomerate -region air -dict constant/viewFactorsDict >log.fa 2>&1
        )
        vfg_pair viewFactorsGen_externalSolarLoad "$V/esl" pass -region air
    fi
    rm -rf "${V:?}"
fi

mm_pair() {  # name input-dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    if [ -n "${MM_VELA_SED:-}" ]; then sed -i "$MM_VELA_SED" "$WORK/$name.vela/system/mirrorMeshDict"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" mirrorMesh "$@" >log.mm 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.mm"; fail=1; return; }
    (cd "$WORK/$name.of" && mirrorMesh "$@" >log.mm 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local ok=1 res
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.mm) || ok=0
    [ $ok = 0 ] || res=$(python3 "$HERE/compare_logs.py" "$WORK/$name.of/log.mm" "$WORK/$name.vela/log.mm") || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected mirrorMesh; then
    M=$WORK/mm-cases
    rm -rf "${M:?}" && mkdir -p "$M"
    C=$TUT/incompressible/icoFoam/cavity/cavity
    if [ -d "$C" ]; then
        cp -r "$C" "$M/cav" && chmod -R u+w "$M/cav"
        (
            cd "$M/cav" && blockMesh >log.blockMesh 2>&1
            printf 'FoamFile{version 2.0;format ascii;class dictionary;object topoSetDict;}\nactions ( { name c0; type cellSet; action new; source boxToCell; box (0 0 0)(0.05 0.05 1); } { name c0z; type cellZoneSet; action new; source setToCellZone; set c0; } );\n' >system/topoSetDict
            topoSet >log.topoSet 2>&1
        )
        mm_case() {  # name plane-entries tolerance
            rm -rf "${M:?}/$1" && cp -r "$M/cav" "$M/$1"
            printf 'FoamFile{version 2.0;format ascii;class dictionary;object mirrorMeshDict;}\n%s\nplaneTolerance %s;\n' "$2" "$3" >"$M/$1/system/mirrorMeshDict"
        }
        mm_case eq 'planeType planeEquation; planeEquationDict { a 0; b 1; c 0; d -0.1; }' 1e-6
        mm_pair mirrorMesh_planeEquation "$M/eq" pass -overwrite
        mm_case emb 'planeType embeddedPoints; embeddedPointsDict { point1 (0.1 0 0); point2 (0 0.1 0); point3 (0 0.1 0.01); }' 1e-6
        mm_pair mirrorMesh_embeddedPoints "$M/emb" pass -overwrite
        mm_case mid 'planeType pointAndNormal; pointAndNormalDict { basePoint (0.05 0 0); normalVector (1 0 0); }' 1e-3
        mm_pair mirrorMesh_inside "$M/mid" pass
        MM_VELA_SED='s/planeTolerance .*/planeTolerance 1e-9;/' mm_pair mirrorMesh_control "$M/mid" fail
        mm_case bin 'planeType pointAndNormal; pointAndNormalDict { point (0 0 0); normal (0 -2 0); }' 1e-6
        sed -i 's/writeFormat .*/writeFormat binary;/' "$M/bin/system/controlDict"
        mm_pair mirrorMesh_binary "$M/bin" pass -overwrite
    fi
    E=$TUT/incompressible/pimpleFoam/RAS/ellipsekkLOmega
    if [ -d "$E" ]; then
        cp -r "$E" "$M/ell" && chmod -R u+w "$M/ell"
        (cd "$M/ell" && blockMesh >log.blockMesh 2>&1 && transformPoints -scale '(1.6666 1 1)' >log.tp 2>&1)
        mm_pair mirrorMesh_ellipseX "$M/ell" pass -dict system/mirrorMeshDict.X -overwrite
        (cd "$M/ell" && mirrorMesh -dict system/mirrorMeshDict.X -overwrite >log.x 2>&1)
        mm_pair mirrorMesh_ellipseY "$M/ell" pass -dict system/mirrorMeshDict.Y -overwrite
        mm_pair mirrorMesh_ellipseNewTime "$M/ell" pass -dict system/mirrorMeshDict.Y
    fi
    # channel395 coarsened, writePrecision 8: mirrored at its bottom wall
    # (points on the plane stay as read), the coupled-patch warnings in
    # the middle of the faces line, the origin at writePrecision.
    Y=$TUT/incompressible/pimpleFoam/LES/channel395
    if [ -d "$Y" ]; then
        cp -r "$Y" "$M/chan" && chmod -R u+w "$M/chan"
        sed -i 's/(40 25 30)/(6 5 4)/' "$M/chan/system/blockMeshDict"
        sed -i 's/^writePrecision .*/writePrecision  8;/' "$M/chan/system/controlDict"
        (cd "$M/chan" && blockMesh >log.blockMesh 2>&1)
        printf 'FoamFile{version 2.0;format ascii;class dictionary;object mirrorMeshDict;}\nplaneType pointAndNormal;\npointAndNormalDict { point (0 -1.23456789e-12 0); normal (0 -1 0); }\nplaneTolerance 1e-6;\n' >"$M/chan/system/mirrorMeshDict"
        mm_pair mirrorMesh_channelCyclic "$M/chan" pass -overwrite
    fi
    rm -rf "${M:?}"
fi

rh_pair() {  # name input-dir expect args...
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    if [ -n "${RH_VELA_CMD:-}" ]; then (cd "$WORK/$name.vela" && eval "$RH_VELA_CMD"); fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" refineHexMesh "$@" >log.rh 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.rh"; fail=1; return; }
    (cd "$WORK/$name.of" && refineHexMesh "$@" >log.rh 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local ok=1 res
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.rh) || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

if selected refineHexMesh; then
    H=$WORK/rh-cases
    rm -rf "${H:?}" && mkdir -p "$H"
    P=$TUT/incompressible/simpleFoam/pipeCyclic
    if [ -d "$P" ]; then
        cp -r "$P" "$H/pipe" && chmod -R u+w "$H/pipe"
        (cd "$H/pipe" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1)
        rh_pair refineHexMesh_pipeCyclic "$H/pipe" pass c0 -overwrite
    fi
    C=$TUT/incompressible/icoFoam/cavity/cavity
    if [ -d "$C" ]; then
        # 2-D: every point on the boundary changes OpenFOAM's edge order.
        cp -r "$C" "$H/cav" && chmod -R u+w "$H/cav" && rm -rf "${H:?}/cav/0"
        (
            cd "$H/cav" && blockMesh >log.blockMesh 2>&1
            printf 'FoamFile{version 2.0;format ascii;class dictionary;object topoSetDict;}\nactions ( { name c0; type cellSet; action new; source boxToCell; box (0.02 0.03 -1)(0.07 0.06 1); } );\n' >system/topoSetDict
            topoSet >log.topoSet 2>&1
        )
        rh_pair refineHexMesh_cavity2D "$H/cav" pass c0 -overwrite
        rh_pair refineHexMesh_cavity2DNewTime "$H/cav" pass c0
        RH_VELA_CMD="python3 -c \"import re,sys; p='constant/polyMesh/sets/c0'; s=open(p).read(); h,b=s.split('(',1); ls=b.split(')')[0].split(); open(p,'w').write(re.sub(r'\\d+\\s*\$','',h.rstrip())+str(len(ls)-1)+'\\n(\\n'+'\\n'.join(ls[:-1])+'\\n)\\n')\"" \
            rh_pair refineHexMesh_control "$H/cav" fail c0 -overwrite
        # Skewed, graded 3-D box with a sphere of cells.
        mkdir -p "$H/box/system" "$H/box/constant"
        cp "$H/cav/system/"{controlDict,fvSchemes,fvSolution} "$H/box/system/"
        cat >"$H/box/system/blockMeshDict" <<'EOF2'
FoamFile{version 2.0;format ascii;class dictionary;object blockMeshDict;}
scale 1;
vertices ( (0 0 0) (1 0.1 0) (1.1 1 0.05) (0 1 0) (0 0 1) (1 0 1.2) (1 1 1) (0.1 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (1 2 0.5) );
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
  top { type patch; faces ((4 5 6 7)); } bottom { type patch; faces ((0 3 2 1)); } );
EOF2
        printf 'FoamFile{version 2.0;format ascii;class dictionary;object topoSetDict;}\nactions ( { name c0; type cellSet; action new; source sphereToCell; centre (0.5 0.5 0.5); radius 0.35; } );\n' >"$H/box/system/topoSetDict"
        (cd "$H/box" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1)
        rh_pair refineHexMesh_skewedBox "$H/box" pass c0
    fi
    rm -rf "${H:?}"
fi

if selected chemkinToFoam; then
    K=$WORK/chemkinToFoam
    rm -rf "${K:?}" && mkdir -p "$K"
    ck_pair() {  # name dir chem therm [-newFormat]: run both, compare files
        local name=$1 dir=$2 chem=$3 therm=$4
        shift 4
        local orc=0 vrc=0
        (cd "$dir" && PWD=$dir chemkinToFoam "$@" "$chem" "$therm" transportProperties r.of t.of >log.of 2>&1) || orc=$?
        (cd "$dir" && "$BUILD/vela" chemkinToFoam "$@" "$chem" "$therm" transportProperties r.vela t.vela >log.vela 2>&1) ||
            vrc=$?
        if [ $orc -ne 0 ]; then
            local om vm
            om=$(grep -A1 'FATAL ERROR' "$dir/log.of" | tail -1)
            vm=$(sed -n 2p "$dir/log.vela")
            # Same message (OpenFOAM prints the failing reaction on later lines).
            if [ $vrc -ne 0 ] && [[ "${vm//\"/}" == "${om//\"/}"* ]]; then
                echo "ok   $name (both stop)"
            else echo "FAIL $name: OpenFOAM stops ($om), vela: $vm"; fail=1; fi
            return
        fi
        if [ $vrc -ne 0 ]; then echo "FAIL $name: vela chemkinToFoam failed: $(tail -1 "$dir/log.vela")"; fail=1; return; fi
        if ! cmp -s "$dir/r.of" "$dir/r.vela"; then echo "FAIL $name: reactions differ"; fail=1; return; fi
        if ! cmp -s "$dir/t.of" "$dir/t.vela"; then echo "FAIL $name: thermo differs"; fail=1; return; fi
        echo "ok   $name ($(grep -c ' type ' "$dir/r.of") reactions, $(grep -c '^    specie$' "$dir/t.of") species)"
    }
    for c in chemFoam/gri chemFoam/h2 chemFoam/ic8h18 chemFoam/nc7h16 reactingFoam/RAS/SandiaD_LTS; do
        n=$(basename "$c")
        cp -r "$TUT/combustion/$c/chemkin" "$K/$n"
        chem=$(cd "$K/$n" && ls | grep -E '^(chem.inp|grimech30.dat)$')
        therm=$(cd "$K/$n" && ls | grep -E '^(therm.dat|thermo30.dat)$')
        ck_pair "chemkinToFoam_$n" "$K/$n" "$chem" "$therm"
    done
    # Crafted mechanism: REV, LT/RLT, JAN, FIT1, HIGH/LOW with Troe and SRI
    # (3 and 4/5 coefficients), named third bodies, efficiencies, FORD/RORD,
    # UNITS, DUP, '&', a '+' specie name, an isotope weight; thermo from the
    # h2 tutorial plus a copy of O2 named Q2+.
    C=$K/crafted
    mkdir -p "$C"
    cp "$TUT/combustion/chemFoam/h2/chemkin/"{therm.dat,transportProperties} "$C/"
    python3 - "$C/therm.dat" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split("\n")
k = next(i for i, l in enumerate(lines) if l.startswith("O2 ") and l.rstrip().endswith("1"))
blk = lines[k:k + 4]
blk[0] = "Q2+" + blk[0][3:]
e = max(i for i, l in enumerate(lines) if l.strip() == "END")
open(p, "w").write("\n".join(lines[:e] + blk + lines[e:]))
PY
    cat >"$C/mechanism" <<'EOF2'
! crafted mechanism exercising the CHEMKIN reader
ELEMENTS
H O
N /14.0/
AR  END
SPECIES
H2 H O2 O OH HO2 H2O2 H2O AR N2 Q2+
H2  ! duplicate
END
REACTIONS
H+O2=>O+OH            1.0E14  0.0  1000.0   ! irreversible
O+H2=H+OH             5.0E4   2.67 6290.0
 REV / 1.0E4 2.6 4000.0 /
H+H+M=H2+M            1.0E18 -1.0  0.0
 H2O/6.0/ AR/0.7/
 REV/ 1.0E17 -1.0 100.0 /
H2+O2=OH+OH           1.0E13  0.0  40000.0
 LT / 1.0 2.0 /
H2+O2=HO2+H           1.0E13  0.5  30000.0
 LT / 1.5 2.5 /
 REV / 2.0E12 0.1 100.0 /
 RLT / 3.0 4.0 /
H+O=OH                1.0E10  0.0  0.0
 JAN / 1 2 3 4 5 6 7 8 9 /
H+OH=H2O              2.0D10  0.0  0.0
 FIT1 / 1.0 2.0 3.0 4.0 /
H+OH(+M)=H2O(+M)      1.0E10  0.0  0.0
 HIGH / 1.0E14 0.0 0.0 /
 TROE / 0.5 100.0 1000.0 /
 H2O/12.0/
H+O2(+M)=HO2(+M)      4.5E13  0.0  0.0
 LOW / 1.0E19 -1.2 0.0 /
 SRI / 0.5 100.0 1000.0 /
H+O2(+AR)=HO2(+AR)    4.5E13  0.0  0.0
 LOW / 1.0E19 -1.2 0.0 /
 SRI / 0.5 100.0 1000.0 2.0 0.1 /
O+O(+M)=O2(+M)        1.0E13  0.0  0.0
 LOW / 1.0E17 -1.0 0.0 /
 TROE / 0.6 50.0 500.0 5000.0 /
H+OH(+N2)=H2O(+N2)    1.0E10  0.0  0.0
 HIGH / 1.0E14 0.0 0.0 /
2H2+O2=>2H2O          1.0E10  0.0  0.0
 FORD / H2 1.5 /
 FORD / O2 0.8 /
H2O2=OH+OH            1.0E12  0.0  45000.0
 RORD / OH 1.5 /
H2+O+O=H2O+O          1.0E15  0.0  0.0
H2+0.5O2=>H2O         1.0E10  0.0  0.0
 UNITS /KCAL/
H+HO2=H2+O2           1.0E13  0.0  1.0
 DUP
H+HO2=H2+O2           2.0E13  0.0  2.0
 DUPLICATE
 UNITS/KELV/
Q2+=O2                1.0E5   0.0  0.0
H+O2&
=HO2                  1.0E12  0.5  0.0
O2+H=OH+O             3.0E13  0.0  0.0
 UNITS / JOUL /
O+OH=O2+H             1.0E13  0.0  10.0
 UNITS / KJOU /
END
EOF2
    for u in "" "KCAL/MOLE  MOLES" KELVINS JOULES/MOLE; do
        tag=${u%%/*}
        tag=${tag%% *}
        sed "s|^REACTIONS\$|REACTIONS $u|" "$C/mechanism" >"$C/chem$tag.inp"
        ck_pair "chemkinToFoam_crafted${tag:+_$tag}" "$C" "chem$tag.inp" therm.dat
        ck_pair "chemkinToFoam_crafted${tag:+_$tag}_newFormat" "$C" "chem$tag.inp" therm.dat -newFormat
    done
    # Failures (both must stop with the same message).
    i=0
    while IFS= read -r body; do
        i=$((i + 1))
        printf 'ELEMENTS\nH O AR N\nEND\nSPECIES\nH2 H O2 O OH HO2 H2O2 H2O AR N2\nEND\nREACTIONS\n%b\nEND\n' "$body" >"$C/bad$i.inp"
        ck_pair "chemkinToFoam_failure$i" "$C" "bad$i.inp" therm.dat
    done <<'EOF2'
H+O2=OH 1e10 0 0
H+XX=OH 1e10 0 0
H+O2=HO2+H 1e10 0 0\n LOW / 1 2 3 /
H+O2(+M)=HO2(+M) 1e10 0 0\n LOW / 1 2 3 /\n TROE / 1 2 /
H+O2(+M)=HO2(+M) 1e10 0 0\n LOW / 1 2 /
H+O2+M=HO2 1e10 0 0
H+O2(+M)=HO2(+N2) 1e10 0 0\n LOW / 1 2 3 /
H+O2=HO2 1e10 0 0\n REV / 1 2 /
H+O2=HO2 1e10 0 0\n XYZ / 1 2 /
H+O2=HO2 1e10 0 0\n HV / 1 /

EOF2
    rm -rf "${K:?}"
fi

if selected PDRblockMesh; then
    P=$WORK/PDRblockMesh
    rm -rf "${P:?}" && mkdir -p "$P"
    pdr_pair() {  # name dir [args...]: run both on copies, compare log and mesh
        local name=$1 dir=$2
        shift 2
        rm -rf "$dir.of" "$dir.vela"
        cp -r "$dir" "$dir.of" && cp -r "$dir" "$dir.vela"
        local orc=0 vrc=0
        (cd "$dir.of" && PWD=$dir.of PDRblockMesh "$@" >log.pdr 2>&1) || orc=$?
        (cd "$dir.vela" && "$BUILD/vela" PDRblockMesh "$@" >log.pdr 2>&1) || vrc=$?
        if [ $orc -ne 0 ]; then
            if [ $vrc -ne 0 ]; then echo "ok   $name (both stop)"
            else echo "FAIL $name: OpenFOAM stops, vela PDRblockMesh does not"; fail=1; fi
            return
        fi
        if [ $vrc -ne 0 ]; then echo "FAIL $name: vela PDRblockMesh failed: $(tail -1 "$dir.vela/log.pdr")"; fail=1; return; fi
        # (warnings compared by their text only)
        if ! diff <(sed -n '/^Create time/,$p' "$dir.of/log.pdr" | grep -v 'FOAM Warning\|    From \|    in file' |
            sed 's/^    Patch: /Warning: Patch: /') "$dir.vela/log.pdr" >/dev/null; then
            echo "FAIL $name: logs differ"; fail=1; return; fi
        local inst=constant
        [ "${1:-}" = -time ] && inst=$2
        local res
        if ! res=$(python3 "$HERE/compare_block_mesh.py" "$dir.of/$inst/polyMesh" "$dir.vela/$inst/polyMesh"); then
            echo "$res" | head -5; echo "FAIL $name"; fail=1; return; fi
        if [ "$(cd "$dir.of" && find . -path '*polyMesh*' | sort)" != "$(cd "$dir.vela" && find . -path '*polyMesh*' | sort)" ]; then
            echo "FAIL $name: different files"; fail=1; return; fi
        echo "ok   $name ($res)"
    }
    for c in mesh/PDRblockMesh/box0 combustion/PDRFoam/pipeLattice preProcessing/PDRsetFields/simplePipeCage; do
        n=$(basename "$c")
        cp -r "$TUT/$c" "$P/$n"
        rm -rf "$P/$n/constant/polyMesh"
        pdr_pair "PDRblockMesh_$n" "$P/$n"
    done
    # Variants of box0.
    B=$P/box0
    pdr_variant() {  # name python-edit [args...]
        local name=$1 edit=$2
        shift 2
        rm -rf "$P/$name" && cp -r "$B" "$P/$name"
        python3 - "$P/$name/system/PDRblockMeshDict" "$edit" <<'PY'
import sys
p, edit = sys.argv[1], sys.argv[2]
s = open(p).read()
for part in edit.split("|"):
    a, b = part.split("=>")
    s = s.replace(a, b)
open(p, "w").write(s)
PY
        pdr_pair "PDRblockMesh_$name" "$P/$name" "$@"
    }
    pdr_variant noRatios "    ratios  ( -5.16 1 5.16 );=>"
    pdr_variant uniform "nCells  ( 10 10 );=>nCells  ( 4 4 );|ratios  ( 1 5.16 );=>ratios  ( 2 2 );"
    pdr_variant scale "scale   1;=>scale   0.001;"
    pdr_variant noDefault "defaultPatch=>otherPatch|faces   ( 4 );=>faces   ( 4 4 7 1 );"
    pdr_variant allDefault "boundary=>boundaryUnused"
    pdr_variant notMonotonic "( 0.00 4.80 17.26 )=>( 0.00 18 17.26 )"
    pdr_variant badCount "nCells  ( 10 10 );=>nCells  ( 10 );"
    pdr_variant oneCell "nCells  ( 10 10 );=>nCells  ( 1 3 );"
    pdr_variant time "scale   1;=>scale   1;" -time 0.5
    mkdir -p "$P/time/constant/polyMesh/sets" && touch "$P/time/constant/polyMesh/sets/x"
    pdr_pair PDRblockMesh_noClean "$P/time" -noClean
    cp "$B/system/PDRblockMeshDict" "$P/time/system/otherDict"
    pdr_pair PDRblockMesh_dict "$P/time" -dict system/otherDict
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${P:?}"
fi

if selected snappyHexMesh; then
    # Castellation (snap and addLayers off): compartmentFire as its Allrun
    # runs it, then shell and sphere-surface variants on a plain and a
    # sheared, graded block.
    S=$WORK/snappyHexMesh
    rm -rf "${S:?}" && mkdir -p "$S"
    # Residuals below 1e-12 are round-off (the shrinker's solves "converge"
    # in one iteration against a huge normalisation factor).
    shm_norm() { sed -n '/^Create time/,$p' "$1" | grep -v 'FOAM Warning\|    From \|    in file' | sed -E 's/= [0-9.e+-]+ s/= T s/; s#"[^"]*/system/snappyHexMeshDict#"<dict>#; s/(residual = )[0-9.]+e-(1[3-9]|[2-9][0-9]|[1-9][0-9][0-9])/\1~0/g'; }
    shm_pair() {  # name dir [args...]: run both on copies of dir, compare
        local name=$1 dir=$2
        shift 2
        rm -rf "$dir.of" "$dir.vela" && cp -r "$dir" "$dir.of" && cp -r "$dir" "$dir.vela"
        local orc=0 vrc=0
        (cd "$dir.of" && PWD=$dir.of snappyHexMesh "$@" >log.shm 2>&1) || orc=$?
        (cd "$dir.vela" && "$BUILD/vela" snappyHexMesh "$@" >log.shm 2>&1) || vrc=$?
        if [ $orc -ne 0 ]; then echo "FAIL $name: OpenFOAM failed"; fail=1; return; fi
        if [ $vrc -ne 0 ]; then echo "FAIL $name: vela failed: $(tail -1 "$dir.vela/log.shm")"; fail=1; return; fi
        local inst=constant
        [ "${1:-}" = -overwrite ] || inst=$(cd "$dir.of" && ls -d [0-9]* | grep -v '^0$' | sort -g | tail -1)
        local res bad=""
        if ! res=$(python3 "$HERE/compare_block_mesh.py" "$dir.of/$inst/polyMesh" "$dir.vela/$inst/polyMesh" 2>&1); then
            echo "$res" | tail -3; echo "FAIL $name"; fail=1; return; fi
        shm_body() { if [ -e "$1.gz" ]; then zcat "$1.gz"; else cat "$1"; fi | sed -n '/^FoamFile/,$p' | grep -av '^ *arch '; }
        for f in cellLevel pointLevel surfaceIndex level0Edge sets/wrongFaces cellZones faceZones pointZones; do
            if ls "$dir.of/$inst/polyMesh/$f"* >/dev/null 2>&1 || ls "$dir.vela/$inst/polyMesh/$f"* >/dev/null 2>&1; then
                cmp -s <(shm_body "$dir.of/$inst/polyMesh/$f") <(shm_body "$dir.vela/$inst/polyMesh/$f") || bad="$bad $f"
            fi
        done
        for f in ${SHM_FIELDS:-}; do  # extra case files to compare (e.g. 0/cellLevel)
            cmp -s <(shm_body "$dir.of/$f") <(shm_body "$dir.vela/$f") || bad="$bad $f"
        done
        diff -q <(shm_norm "$dir.of/log.shm") <(shm_norm "$dir.vela/log.shm") >/dev/null || bad="$bad log"
        if [ -n "$bad" ]; then echo "FAIL $name: differs:$bad"; fail=1; return; fi
        echo "ok   $name ($res)"
        [ -n "${VELA_KEEP:-}" ] || rm -rf "${dir:?}.of" "${dir:?}.vela"
    }
    # windAroundBuildings castellation and snapping with explicit feature
    # attraction (400k-triangle OBJ.gz, binary eMesh, nCellsBetweenLevels 3,
    # maxLocalCells reached); layers off.
    WAB=$TUT/incompressible/simpleFoam/windAroundBuildings
    if [ -d "$WAB" ]; then
        cp -r "$WAB" "$S/wab" && chmod -R u+w "$S/wab"
        sed -i 's/^addLayers .*/addLayers       false;/' "$S/wab/system/snappyHexMeshDict"
        (cd "$S/wab" && surfaceFeatureExtract >log.sfe 2>&1 && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_windAroundBuildings "$S/wab" -overwrite
    fi
    # simpleCarSolarPanel: explicit snapping with multiRegionFeatureSnap
    # (renamed STL regions, 20 feature iterations); layers off.
    SCSP=$TUT/heatTransfer/buoyantSimpleFoam/simpleCarSolarPanel
    if [ -d "$SCSP" ]; then
        cp -r "$SCSP" "$S/scsp" && chmod -R u+w "$S/scsp"
        sed -i 's/^addLayers .*/addLayers       false;/' "$S/scsp/system/snappyHexMeshDict"
        (cd "$S/scsp" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_simpleCarSolarPanel "$S/scsp" -overwrite
    fi
    # flange: extendedFeatureEdgeMesh features, multi-region explicit
    # snapping and the scalarLevels fields; layers off.
    FL=$TUT/mesh/snappyHexMesh/flange
    if [ -d "$FL" ] && [ -f "$TUT/resources/geometry/flange.stl.gz" ]; then
        cp -r "$FL" "$S/flange" && chmod -R u+w "$S/flange"
        mkdir -p "$S/flange/constant/triSurface" && cp "$TUT/resources/geometry/flange.stl.gz" "$S/flange/constant/triSurface/"
        sed -i 's/^addLayers .*/addLayers       false;/' "$S/flange/system/snappyHexMeshDict"
        (cd "$S/flange" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        SHM_FIELDS="0/cellLevel 0/pointLevel" shm_pair snappyHexMesh_flange "$S/flange" -overwrite
    fi
    # flange with distance-mode refinement regions: three bands around the
    # flange surface itself (also a refinement surface: its triangle levels
    # take the bands), two around a searchableBox and two around the hole
    # sphere; snapped.
    if [ -d "$FL" ] && [ -f "$TUT/resources/geometry/flange.stl.gz" ]; then
        cp -r "$FL" "$S/flangeDist" && chmod -R u+w "$S/flangeDist"
        mkdir -p "$S/flangeDist/constant/triSurface" && cp "$TUT/resources/geometry/flange.stl.gz" "$S/flangeDist/constant/triSurface/"
        python3 - "$S/flangeDist/system/snappyHexMeshDict" <<'PYEOF'
import sys
f = sys.argv[1]
s = open(f).read()
s = s.replace("    refineHole\n    {\n        type    sphere;",
              "    refineBox\n    {\n        type    searchableBox;\n        min     (-0.01 -0.01 -0.015);\n"
              "        max     (0.005 0.01 -0.005);\n    }\n    refineHole\n    {\n        type    sphere;", 1)
i = s.index('    refinementRegions')
j = s.index('{', i)
depth = 0
for m in range(j, len(s)):
    depth += {'{': 1, '}': -1}.get(s[m], 0)
    if depth == 0:
        break
s = s[:j + 1] + """
        flange { mode distance; levels ((0.0008 3) (0.002 2) (0.004 1)); }
        refineBox { mode distance; levels ((0.001 2) (0.003 1)); }
        refineHole { mode distance; levels ((0.002 3) (0.004 2)); }
    """ + s[m:]
s = s.replace('\naddLayers       true;', '\naddLayers       false;')
open(f, 'w').write(s)
PYEOF
        (cd "$S/flangeDist" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_flangeDistanceShells "$S/flangeDist" -overwrite
    fi
    # flange with limitRegions: a box of level -1 (its cells removed, with
    # exposed faces that find no patch), a box capping refinement at level 1
    # and distance bands around the hole sphere; snapped.
    if [ -d "$FL" ] && [ -f "$TUT/resources/geometry/flange.stl.gz" ]; then
        cp -r "$FL" "$S/flangeLimit" && chmod -R u+w "$S/flangeLimit"
        mkdir -p "$S/flangeLimit/constant/triSurface" && cp "$TUT/resources/geometry/flange.stl.gz" "$S/flangeLimit/constant/triSurface/"
        python3 - "$S/flangeLimit/system/snappyHexMeshDict" <<'PYEOF'
import sys
f = sys.argv[1]
s = open(f).read()
s = s.replace("    refineHole\n    {\n        type    sphere;",
              "    limBox { type searchableBox; min (0.012 -0.03 -0.03); max (0.03 0.03 0.01); }\n"
              "    capBox { type searchableBox; min (-0.03 -0.03 -0.03); max (-0.01 0.03 0.01); }\n"
              "    refineHole\n    {\n        type    sphere;", 1)
s = s.replace("    refinementRegions",
              "    limitRegions\n    {\n        limBox { mode inside; levels ((1E15 -1)); }\n"
              "        capBox { mode inside; levels ((1E15 1)); }\n"
              "        refineHole { mode distance; levels ((0.001 2) (0.002 1)); }\n    }\n\n    refinementRegions", 1)
open(f, 'w').write(s)
PYEOF
        (cd "$S/flangeLimit" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_flangeLimitRegions "$S/flangeLimit" -overwrite
    fi
    # injectorPipe: patchInfo with patch types, OptimisationSwitches in
    # controlDict, binary output; layers on, but the layer specification
    # matches no patch (warnings, no layers).
    IP=$TUT/compressible/rhoSimpleFoam/gasMixing/injectorPipe
    if [ -d "$IP" ]; then
        cp -r "$IP" "$S/injpipe" && chmod -R u+w "$S/injpipe"
        (cd "$S/injpipe" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_injectorPipe "$S/injpipe" -overwrite
    fi
    # motorBike (simpleFoam), serial: 70-region OBJ with coincident "shadow"
    # surfaces, so every baffle patch depends on the octree line-search tie
    # order; layers on (medial-axis mover on 70 patches, layer sets and
    # layer fields written).
    MB=$TUT/incompressible/simpleFoam/motorBike
    if [ -d "$MB" ] && [ -f "$TUT/resources/geometry/motorBike.obj.gz" ]; then
        cp -r "$MB" "$S/motorbike" && chmod -R u+w "$S/motorbike"
        mkdir -p "$S/motorbike/constant/triSurface"
        cp "$TUT/resources/geometry/motorBike.obj.gz" "$S/motorbike/constant/triSurface/"
        (cd "$S/motorbike" && surfaceFeatureExtract >log.sfe 2>&1 && blockMesh >log.blockMesh 2>&1)
        SHM_FIELDS="0/cellLevel 0/pointLevel 0/nSurfaceLayers 0/thickness 0/thicknessFraction
            constant/polyMesh/sets/addedCells constant/polyMesh/sets/layerFaces" \
            shm_pair snappyHexMesh_motorBike "$S/motorbike" -overwrite
    fi
    # interFoam motorBike, serial: mergePatchFaces off (only 4-face sets
    # merged after castellation, nothing after snapping).
    IM=$TUT/multiphase/interFoam/RAS/motorBike
    if [ -d "$IM" ] && [ -f "$TUT/resources/geometry/motorBike.obj.gz" ]; then
        cp -r "$IM" "$S/intermotorbike" && chmod -R u+w "$S/intermotorbike"
        cp "$TUT/resources/geometry/motorBike.obj.gz" "$S/intermotorbike/constant/triSurface/"
        (cd "$S/intermotorbike" && surfaceFeatureExtract >log.sfe 2>&1 && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_interFoamMotorBike "$S/intermotorbike" -overwrite
    fi
    # annularCombustorTurbine (XiDyMFoam) before its createPatch steps:
    # the surface regions inlet, outlet and walls reuse the blockMesh
    # patches of the same names (their faces re-intersected).
    ACT=$TUT/combustion/XiDyMFoam/annularCombustorTurbine
    if [ -d "$ACT" ]; then
        cp -r "$ACT" "$S/annularct" && chmod -R u+w "$S/annularct"
        (cd "$S/annularct" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_annularExistingPatches "$S/annularct" -overwrite
        # Its real order: createPatch makes the rotational cyclicSlip pair
        # first. Castellation across the cyclics (snap false), the tutorial
        # itself (implicit feature snapping across the cyclicSlip pair), and
        # with its blade layers switched on (medial-axis shrinking across the
        # pair, rotating zone kept as baffles). Layers on walls, which touch
        # the cyclics, must be refused.
        cp -r "$ACT" "$S/annularcyc" && chmod -R u+w "$S/annularcyc"
        (cd "$S/annularcyc" && blockMesh >log.blockMesh 2>&1 &&
            createPatch -dict system/createPatchDict.cyclic -overwrite >log.createPatch 2>&1)
        cp -r "$S/annularcyc" "$S/annularcycsnap"
        sed -i 's/^snap .*/snap false;/' "$S/annularcyc/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_annularCyclic "$S/annularcyc" -overwrite
        cp -r "$S/annularcycsnap" "$S/annularcyclayers"
        cp -r "$S/annularcycsnap" "$S/annularcycwalls"
        shm_pair snappyHexMesh_annularCyclicSnap "$S/annularcycsnap" -overwrite
        sed -i 's/^addLayers .*/addLayers true;/' "$S/annularcyclayers/system/snappyHexMeshDict" \
            "$S/annularcycwalls/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_annularCyclicLayers "$S/annularcyclayers" -overwrite
        sed -i 's/^\(\s*\)"blade."$/\1"(blade.|walls)"/' "$S/annularcycwalls/system/snappyHexMeshDict"
        if (cd "$S/annularcycwalls" && "$BUILD/vela" snappyHexMesh -overwrite >log.shm 2>&1); then
            echo "FAIL snappyHexMesh_cyclicLayersRefused: vela ran"; fail=1
        elif grep -q "layers on patches that touch cyclic patches" "$S/annularcycwalls/log.shm"; then
            echo "ok   snappyHexMesh_cyclicLayersRefused"
        else echo "FAIL snappyHexMesh_cyclicLayersRefused: $(tail -1 "$S/annularcycwalls/log.shm")"; fail=1; fi
    fi
    # turbineSiting (simpleFoam) as its Allrun calls it, run serially:
    # -decomposeParDict is read only in parallel runs.
    TS=$TUT/incompressible/simpleFoam/turbineSiting
    if [ -d "$TS" ]; then
        cp -r "$TS" "$S/turbinesiting" && chmod -R u+w "$S/turbinesiting"
        (cd "$S/turbinesiting" && rm -rf 0 && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_turbineSiting "$S/turbinesiting" -overwrite -decomposeParDict system/decomposeParDict.ptscotch
    fi
    # motorBike_leakDetection (serial): the outside location is reachable,
    # so both stop after writing the shortestPathSet leak path (ensight
    # tracks) to postProcessing/<instance>; with and without -overwrite.
    LK=$TUT/mesh/snappyHexMesh/motorBike_leakDetection
    if [ -d "$LK" ]; then
        cp -r "$LK" "$S/leak" && chmod -R u+w "$S/leak"
        (cd "$S/leak" && surfaceFeatureExtract >log.sfe 2>&1 && blockMesh >log.blockMesh 2>&1)
        for args in -overwrite "" vtk; do
            inst=constant
            [ -n "$args" ] || inst=1
            files="case mesh 000.leakPath"
            rm -rf "$S/leak.of" "$S/leak.vela" && cp -r "$S/leak" "$S/leak.of" && cp -r "$S/leak" "$S/leak.vela"
            if [ "$args" = vtk ]; then  # the default setFormat
                sed -i '/^setFormat /d' "$S/leak.of/system/snappyHexMeshDict" "$S/leak.vela/system/snappyHexMeshDict"
                args=-overwrite files=vtk
            fi
            orc=0 vrc=0
            (cd "$S/leak.of" && PWD=$S/leak.of snappyHexMesh $args >log.shm 2>&1) || orc=$?
            (cd "$S/leak.vela" && "$BUILD/vela" snappyHexMesh $args >log.shm 2>&1) || vrc=$?
            bad=""
            [ $orc -ne 0 ] && [ $vrc -ne 0 ] || bad="$bad exit($orc,$vrc)"
            for f in $files; do
                cmp -s "$S/leak.of/postProcessing/$inst/leakPath_leakPath.$f" \
                    "$S/leak.vela/postProcessing/$inst/leakPath_leakPath.$f" || bad="$bad $f"
            done
            lk_log() { shm_norm "$1" | sed '/FATAL ERROR/,$d' | sed -e :a -e '/^\n*$/{$d;N;ba' -e '}'; }
            diff -q <(lk_log "$S/leak.of/log.shm") <(lk_log "$S/leak.vela/log.shm") >/dev/null || bad="$bad log"
            lk_msg() { grep -A2 'FATAL ERROR' "$1" | sed -n '2,3p' | sed "s#$2#CASE#"; }
            [ "$(lk_msg "$S/leak.of/log.shm" "$S/leak.of")" = "$(lk_msg "$S/leak.vela/log.shm" "$S/leak.vela")" ] ||
                bad="$bad message"
            name=snappyHexMesh_leakPath_${files%% *}${args:+_overwrite}
            if [ -n "$bad" ]; then echo "FAIL $name: differs:$bad"; fail=1
            else echo "ok   $name (postProcessing/$inst)"; fi
        done
        [ -n "${VELA_KEEP:-}" ] || rm -rf "${S:?}/leak.of" "${S:?}/leak.vela"
    fi
    # MPPICFoam cyclone: two cell-cell segments run exactly along a surface
    # edge, where only the octree leaf walk decides hit or miss.
    CY=$TUT/lagrangian/MPPICFoam/cyclone
    if [ -d "$CY" ] && [ -f "$TUT/resources/geometry/cyclone.stl.gz" ]; then
        cp -r "$CY" "$S/cyclone" && chmod -R u+w "$S/cyclone"
        mkdir -p "$S/cyclone/constant/triSurface"
        cp "$TUT/resources/geometry/cyclone.stl.gz" "$S/cyclone/constant/triSurface/"
        (cd "$S/cyclone" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_cyclone "$S/cyclone" -overwrite
    fi
    # symmetryPlane patches (snapping slides along the plane's normal):
    # the overSimpleFoam aeroFoil background and aeroFoil meshes, and
    # wingMotion with its surface given as an explicit .obj.gz (as
    # propeller names propellerTip.obj.gz); layers off on the background, on (3 wing layers) for aeroFoil and wingMotion.
    AF=$TUT/incompressible/overSimpleFoam/aeroFoil
    if [ -d "$AF/background_snappyHexMesh" ] && [ -d "$AF/aeroFoil_snappyHexMesh" ]; then
        for c in background_snappyHexMesh aeroFoil_snappyHexMesh; do
            cp -r "$AF/$c" "$S/$c" && chmod -R u+w "$S/$c"
            # aeroFoil_snappyHexMesh as the tutorial runs it: 3 wing layers
            # (medial-axis mover, symmetryPlane sides).
            [ $c = aeroFoil_snappyHexMesh ] || sed -i 's/^addLayers .*/addLayers false;/' "$S/$c/system/snappyHexMeshDict"
            (cd "$S/$c" && blockMesh >log.blockMesh 2>&1)
            shm_pair "snappyHexMesh_aeroFoil_$c" "$S/$c" -overwrite
        done
    fi
    WM=$TUT/incompressible/pimpleFoam/RAS/wingMotion/wingMotion_snappyHexMesh
    if [ -d "$WM" ]; then
        cp -r "$WM" "$S/wingmotion" && chmod -R u+w "$S/wingmotion"
        sed -i 's/wing_5degrees\.obj/wing_5degrees.obj.gz/' \
            "$S/wingmotion/system/snappyHexMeshDict"
        gzip "$S/wingmotion/constant/triSurface/wing_5degrees.obj"
        (cd "$S/wingmotion" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_wingMotion "$S/wingmotion" -overwrite
    fi
    # iglooWithFridges: a searchableSurfaceCollection of two scaled, moved
    # copies of a box (mergeSubRegions), an unsized edgeMesh feature file
    # and a regions key that matches no region; then with its layers
    # (displacementMotionSolver shrinker: displacementLaplacian, quadratic
    # inverseDistance, OpenFOAM's sequential DICPCG).
    IG=$TUT/heatTransfer/buoyantBoussinesqSimpleFoam/iglooWithFridges
    if [ -d "$IG" ]; then
        cp -r "$IG" "$S/igloolayers" && chmod -R u+w "$S/igloolayers"
        (cd "$S/igloolayers" && blockMesh >log.blockMesh 2>&1)
        cp -r "$S/igloolayers" "$S/igloo"
        sed -i 's/^addLayers .*/addLayers false;/' "$S/igloo/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_iglooWithFridges "$S/igloo" -overwrite
        shm_pair snappyHexMesh_iglooWithFridgesLayers "$S/igloolayers" -overwrite
        # The same with the default solverSelection (auto): the shrinker's
        # sequential PCG keeps its dictionary preconditioner (no GAMG swap).
        VELA_SOLVER_SELECTION=auto shm_pair snappyHexMesh_iglooWithFridgesLayersAuto "$S/igloolayers" -overwrite
    fi
    # Surface zones: snappyMultiRegionHeater as its Allrun meshes it (5
    # closed multi-region named surfaces, faceZone + cellZone inside,
    # faceType internal; snapped through zone baffles), and its
    # castellation alone.
    MR=$TUT/preProcessing/createZeroDirectory/snappyMultiRegionHeater
    if [ -d "$MR" ]; then
        cp -r "$MR" "$S/heater" && chmod -R u+w "$S/heater"
        (cd "$S/heater" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        cp -r "$S/heater" "$S/heatercast"
        sed -i 's/^snap .*/snap            false;/' "$S/heatercast/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_snappyMultiRegionHeater "$S/heater" -overwrite
        shm_pair snappyHexMesh_snappyMultiRegionHeater_castellated "$S/heatercast" -overwrite
    fi
    # chtMultiRegionFoam snappyMultiRegionHeater: one unnamed surface and
    # five locationsInMesh with cellZones; faceZones "<a>_to_<b>" between
    # the cellZones, their patches, snapped through those zone baffles.
    CH=$TUT/heatTransfer/chtMultiRegionFoam/snappyMultiRegionHeater
    if [ -d "$CH" ]; then
        cp -r "$CH" "$S/chtheater" && chmod -R u+w "$S/chtheater"
        (cd "$S/chtheater" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_chtSnappyMultiRegionHeater "$S/chtheater" -overwrite
    fi
    # rotatingFanInRoom (pimpleFoam): a zoned surface of faceType boundary
    # (its points duplicated per side, the AMI patches kept), multi-region
    # implicit feature snapping.
    RF=$TUT/incompressible/pimpleFoam/RAS/rotatingFanInRoom
    if [ -d "$RF" ]; then
        cp -r "$RF" "$S/fanroom" && chmod -R u+w "$S/fanroom"
        (cd "$S/fanroom" && surfaceFeatureExtract >log.sfe 2>&1 && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_rotatingFanInRoom "$S/fanroom" -overwrite
    fi
    # annularThermalMixer (rhoPimpleFoam): faceZones of faceType baffle
    # without cellZones (free-standing zone faces oriented per connected
    # region, allowFreeStandingZoneFaces true), kept as baffle pairs.
    AT=$TUT/compressible/rhoPimpleFoam/RAS/annularThermalMixer
    if [ -d "$AT" ]; then
        cp -r "$AT" "$S/annular" && chmod -R u+w "$S/annular"
        (cd "$S/annular" && surfaceFeatureExtract >log.sfe 2>&1 && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_annularThermalMixer "$S/annular" -overwrite
    fi
    # box_snappyHexMesh (relativeMotion): searchableCylinder zones of
    # faceType boundary and searchableBox surfaces on a one-cell-thick
    # (empty) block, snapped with twoDPointCorrector; block coarsened from
    # 250x250 to 100x100 because v1912's 2-D correction is quadratic in the
    # number of normal edges (8 minutes on the tutorial's block).
    BX=$TUT/mesh/moveDynamicMesh/relativeMotion/box_snappyHexMesh
    if [ -d "$BX" ]; then
        cp -r "$BX" "$S/box2d" && chmod -R u+w "$S/box2d"
        sed -i 's/(250 250 1)/(100 100 1)/' "$S/box2d/system/blockMeshDict"
        (cd "$S/box2d" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_box2D "$S/box2d" -overwrite
    fi
    # addLayersToFaceZone: no castellation (castellatedMesh false), the
    # topoSet faceZones A (layers on both sides: zone baffles, duplicated
    # points merged back) and B (no layers) on a 2-D mesh.
    AZ=$TUT/mesh/snappyHexMesh/addLayersToFaceZone
    if [ -d "$AZ" ]; then
        cp -r "$AZ" "$S/alfz" && chmod -R u+w "$S/alfz"
        (cd "$S/alfz" && blockMesh >log.blockMesh 2>&1 && topoSet >log.topoSet 2>&1)
        keep=${VELA_KEEP:-}
        VELA_KEEP=1 shm_pair snappyHexMesh_addLayersToFaceZone "$S/alfz" -overwrite
        # The tutorial's simpleFoam run (100 iterations, tight solvers):
        # OpenFOAM on its own mesh, vela on the mesh vela wrote.
        for k in of vela; do
            sed -i -e 's/tolerance  *[0-9.e-]*;/tolerance 1e-15;/' -e 's/relTol  *[0-9.e-]*;/relTol 0;/' \
                "$S/alfz.$k/system/fvSolution"
            sed -i -e 's/^writeInterval .*/writeInterval 100;/' -e 's/^writePrecision .*/writePrecision 17;/' \
                -e 's/^writeFormat .*/writeFormat ascii;/' "$S/alfz.$k/system/controlDict"
        done
        cp -r "$S/alfz.vela" "$S/alfz.ctl"
        sed -i "s/^nu .*/nu 1.5015e-05;/" "$S/alfz.ctl/constant/transportProperties"
        grep -q "1.5015e-05" "$S/alfz.ctl/constant/transportProperties" || echo "addLayersToFaceZone: control did not apply"
        if (cd "$S/alfz.of" && simpleFoam > log.simpleFoam 2>&1) &&
            "$BUILD/vela" -strict -case "$S/alfz.vela" > "$S/alfz.vela/log.vela" 2>&1 &&
            "$BUILD/vela" -strict -case "$S/alfz.ctl" > "$S/alfz.ctl/log.vela" 2>&1 &&
            python3 "$HERE/../solvers/compare_fields.py" "$S/alfz.vela/100" "$S/alfz.of/100" 1e-9 U p phi > "$S/alfz.compare" 2>&1; then
            if python3 "$HERE/../solvers/compare_fields.py" "$S/alfz.ctl/100" "$S/alfz.of/100" 1e-9 U p phi > /dev/null 2>&1; then
                echo "FAIL snappyHexMesh_addLayersToFaceZone simpleFoam: control (nu x 1.001) matched"; fail=1
            else
                echo "ok   snappyHexMesh_addLayersToFaceZone simpleFoam (100 iterations)"
            fi
        else
            echo "FAIL snappyHexMesh_addLayersToFaceZone simpleFoam run"; cat "$S/alfz.compare" 2>/dev/null; fail=1
        fi
        [ -n "$keep" ] || rm -rf "${S:?}/alfz.of" "${S:?}/alfz.vela" "${S:?}/alfz.ctl"
    fi
    # flange: gzipped STL with multi-region explicit feature snapping;
    # layers switched on (one layer on the flange_.* patches).
    FL=$TUT/mesh/snappyHexMesh/flange
    if [ -d "$FL" ] && [ -f "$TUT/resources/geometry/flange.stl.gz" ]; then
        cp -r "$FL" "$S/flange" && chmod -R u+w "$S/flange"
        mkdir -p "$S/flange/constant/triSurface" && cp "$TUT/resources/geometry/flange.stl.gz" "$S/flange/constant/triSurface/"
        sed -i 's/^addLayers .*/addLayers true;/' "$S/flange/system/snappyHexMeshDict"
        (cd "$S/flange" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_flange "$S/flange" -overwrite
    fi
    # gap_detection (run serially): shell gapLevel with gapMode outside,
    # surface-only refinement at gaps, small-feature and big-gap
    # refinement; plus a gapMode mixed variant.
    GD=$TUT/mesh/snappyHexMesh/gap_detection
    if [ -d "$GD" ]; then
        cp -r "$GD" "$S/gapdet" && chmod -R u+w "$S/gapdet"
        (cd "$S/gapdet" && blockMesh >log.blockMesh 2>&1)
        cp -r "$S/gapdet" "$S/gapdetmixed"
        sed -i 's/gapMode     outside;/gapMode     mixed;/' "$S/gapdetmixed/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_gap_detection "$S/gapdet" -overwrite
        shm_pair snappyHexMesh_gap_detection_mixed "$S/gapdetmixed" -overwrite
    fi
    # opposite_walls: blockLevel gap blocking (cells removed between
    # opposite walls), shell gapLevel inside, snapped; plus a surface
    # gapLevel variant.
    OW=$TUT/mesh/snappyHexMesh/opposite_walls
    if [ -d "$OW" ]; then
        cp -r "$OW" "$S/oppwalls" && chmod -R u+w "$S/oppwalls"
        (cd "$S/oppwalls" && blockMesh >log.blockMesh 2>&1)
        cp -r "$S/oppwalls" "$S/oppwallsgap"
        sed -i 's/^\( *\)blockLevel  2;/&\n\1gapLevel (2 0 3);\n\1gapMode outside;/' "$S/oppwallsgap/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_opposite_walls "$S/oppwalls" -overwrite
        shm_pair snappyHexMesh_opposite_walls_surfgap "$S/oppwallsgap" -overwrite
    fi
    # Directional refinement (levelIncrement): aerofoilNACA0012_directional-
    # Refinement as it runs, a variant splitting levels 0-2 in x, y and z
    # (geometric cuts of split-face cells next to finer cells), that variant
    # with layers on the aerofoil (medial-axis mover), and
    # iglooWithFridgesDirectionalRefinement with layers off (two shells,
    # z increments 1 and 2, an old-form coordinateSystem transform).
    AD=$TUT/mesh/snappyHexMesh/aerofoilNACA0012_directionalRefinement
    if [ -d "$AD" ]; then
        cp -r "$AD" "$S/aerodir" && chmod -R u+w "$S/aerodir"
        (cd "$S/aerodir" && blockMesh >log.blockMesh 2>&1)
        cp -r "$S/aerodir" "$S/aerodirxyz"
        sed -i 's/levelIncrement  (0 1 (0 1 1));/levelIncrement  (0 2 (1 1 1));/' "$S/aerodirxyz/system/snappyHexMeshDict"
        cp -r "$S/aerodirxyz" "$S/aerodirlayers"
        sed -i -e 's/^addLayers .*/addLayers       true;/' -e 's/"two\.\*"/NACA0012/' \
            -e 's/meshShrinker displacementMotionSolver;/meshShrinker displacementMedialAxis;\n    nSmoothSurfaceNormals 1;\n    nSmoothNormals 3;\n    minMedialAxisAngle 90;\n    maxThicknessToMedialRatio 0.3;\n    nMedialAxisIter 10;\n    nBufferCellsNoExtrude 0;\n    nLayerIter 50;/' \
            "$S/aerodirlayers/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_aerofoilDirectional "$S/aerodir" -overwrite
        shm_pair snappyHexMesh_aerofoilDirectional_xyz "$S/aerodirxyz" -overwrite
        shm_pair snappyHexMesh_aerofoilDirectional_layers "$S/aerodirlayers" -overwrite
    fi
    IGD=$TUT/mesh/snappyHexMesh/iglooWithFridgesDirectionalRefinement
    if [ -d "$IGD" ]; then
        cp -r "$IGD" "$S/igloodir" && chmod -R u+w "$S/igloodir"
        sed -i 's/^addLayers .*/addLayers       false;/' "$S/igloodir/system/snappyHexMeshDict"
        (cd "$S/igloodir" && blockMesh >log.blockMesh 2>&1)
        # locationsOutsideMesh: a point inside a fridge (a removed region)
        # and one beyond the mesh.
        cp -r "$S/igloodir" "$S/igloodirout"
        sed -i 's/^\(\s*\)locationInMesh \(.*\);/&\n\1locationsOutsideMesh ((2.5 2.5 1) (100 100 100));/' \
            "$S/igloodirout/system/snappyHexMeshDict"
        shm_pair snappyHexMesh_iglooDirectional "$S/igloodir" -overwrite
        shm_pair snappyHexMesh_locationsOutsideMesh "$S/igloodirout" -overwrite
    fi
    # membrane (reactingFoam): a named surface with cellZoneInside
    # insidePoint, regions renamed with patchInfo groups, snapped.
    MB=$TUT/combustion/reactingFoam/RAS/membrane
    if [ -d "$MB" ] && [ -f "$TUT/resources/geometry/membrane-membrane.stl.gz" ]; then
        cp -r "$MB" "$S/membrane" && chmod -R u+w "$S/membrane"
        cp "$TUT/resources/geometry/membrane-boundaries.stl.gz" "$TUT/resources/geometry/membrane-membrane.stl.gz" \
            "$S/membrane/constant/triSurface/"
        (cd "$S/membrane" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_membrane "$S/membrane" -overwrite
    fi
    # rotorDisk (simpleFoam): an ungrouped OBJ surface (region zone0) that
    # is both a zoned refinement surface and an inside shell whose
    # orientation shellSurfaces flips; surface-level inGroups ignored.
    RD=$TUT/incompressible/simpleFoam/rotorDisk
    if [ -d "$RD" ]; then
        cp -r "$RD" "$S/rotordisk" && chmod -R u+w "$S/rotordisk"
        (cd "$S/rotordisk" && blockMesh >log.blockMesh 2>&1 && surfaceFeatureExtract >log.sfe 2>&1)
        shm_pair snappyHexMesh_rotorDisk "$S/rotordisk" -overwrite
    fi
    # cavitatingBullet: castellation and snapping (symmetry patches, region
    # renaming, gzipped STL); layer addition switched off.
    CB=$TUT/multiphase/interPhaseChangeFoam/cavitatingBullet
    if [ -d "$CB" ] && [ -f "$TUT/resources/geometry/bullet.stl.gz" ]; then
        cp -r "$CB" "$S/bullet" && chmod -R u+w "$S/bullet"
        mkdir -p "$S/bullet/constant/triSurface" && cp "$TUT/resources/geometry/bullet.stl.gz" "$S/bullet/constant/triSurface/"
        sed -i 's/^addLayers .*/addLayers false;/' "$S/bullet/system/snappyHexMeshDict"
        (cd "$S/bullet" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_cavitatingBullet "$S/bullet" -overwrite
    fi
    # sloshingCylinder as its Allrun runs it: a closed OBJ surface that is
    # also an inside shell, snapping with the feature iterations (no
    # attraction).
    SC=$TUT/multiphase/interFoam/laminar/sloshingCylinder
    if [ -d "$SC" ]; then
        cp -r "$SC" "$S/slosh" && chmod -R u+w "$S/slosh"
        (cd "$S/slosh" && blockMesh >log.blockMesh 2>&1)
        shm_pair snappyHexMesh_sloshingCylinder "$S/slosh" -overwrite
    fi
    CF=$TUT/combustion/fireFoam/LES/compartmentFire
    if [ -d "$CF" ]; then
        cp -r "$CF" "$S/cf" && chmod -R u+w "$S/cf"
        (cd "$S/cf" && m4 system/blockMeshDict.m4 >system/blockMeshDict && blockMesh >log.blockMesh 2>&1 &&
            topoSet >log.topoSet 2>&1)
        shm_pair snappyHexMesh_compartmentFire "$S/cf" -overwrite
        # Shell variants: a 10x8x6 block (plain and sheared + graded).
        for v in plain graded; do
            mkdir -p "$S/$v/system" "$S/$v/constant"
            cp "$CF/system/"{controlDict,fvSchemes,fvSolution} "$S/$v/system/"
            top="(0 0 0.6) (1 0 0.6) (1 0.8 0.6) (0 0.8 0.6)"
            grading="1 1 1"
            if [ $v = graded ]; then top="(0.1 0 0.6) (1.1 0 0.7) (1.1 0.8 0.7) (0.1 0.8 0.6)"; grading="3 0.5 2"; fi
            cat >"$S/$v/system/blockMeshDict" <<EOF2
FoamFile{version 2.0;format ascii;class dictionary;object blockMeshDict;}
scale 1;
vertices ( (0 0 0) (1 0 0) (1 0.8 0) (0 0.8 0) $top );
blocks ( hex (0 1 2 3 4 5 6 7) (10 8 6) simpleGrading ($grading) );
boundary ( walls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) (3 7 6 2) ); }
  top { type patch; faces ((4 5 6 7)); } bottom { type patch; faces ((0 3 2 1)); } );
EOF2
            (cd "$S/$v" && blockMesh >log.blockMesh 2>&1)
        done
        shm_variant() {  # name base geometry regions extra [args...]
            local name=$1 base=$2 geom=$3 regions=$4 extra=$5
            shift 5
            rm -rf "${S:?}/$name" && cp -r "$S/$base" "$S/$name"
            if [ -n "${TRI:-}" ]; then mkdir -p "$S/$name/constant/triSurface" && cp "$TRI" "$S/$name/constant/triSurface/"; fi
            if [ -n "${EMESH:-}" ]; then mkdir -p "$S/$name/constant/triSurface" && cp "$EMESH" "$S/$name/constant/triSurface/"; fi
            cat >"$S/$name/system/snappyHexMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object snappyHexMeshDict; }
castellatedMesh true;
snap ${SNAP:-false};
addLayers false;
geometry { $geom }
castellatedMeshControls
{
    maxLocalCells 1000000; maxGlobalCells 2000000; minRefinementCells 0; nCellsBetweenLevels 1;
    features ${FEAT:-()}; refinementSurfaces { ${SURF:-} } resolveFeatureAngle 30;
    refinementRegions { $regions }
    locationInMesh ${LOC:-(0.51 0.41 0.31)};
    allowFreeStandingZoneFaces true;
    $extra
}
snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5; ${SNAPX:-} }
addLayersControls { relativeSizes true; layers {} expansionRatio 1.0; finalLayerThickness 0.3; minThickness 0.1;
    nGrow 0; featureAngle 30; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3; nSmoothThickness 10;
    maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3; minMedianAxisAngle 90; nBufferCellsNoExtrude 0;
    nLayerIter 50; }
meshQualityControls
{
    maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80; minVol 1e-13;
    minTetVol 1e-20; minTetQuality -1; minArea -1; minTwist 0.05; minDeterminant ${MINDET:-1}; minFaceWeight 0.05;
    minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75;
}
mergeTolerance 1e-6;
EOF2
            shm_pair "snappyHexMesh_$name" "$S/$name" "$@"
        }
        BOX='bx { type searchableBox; min (0.2 0.2 0.1); max (0.6 0.6 0.5); }'
        BALL='ball { type searchableSphere; centre (0.5 0.4 0.3); radius 0.22; }'
        CYL='cyl { type searchableCylinder; point1 (0.2 0.4 0.1); point2 (0.9 0.4 0.5); radius 0.15; }'
        shm_variant box plain "$BOX" 'bx { mode inside; levels ((1E15 1)); }' '' -overwrite
        shm_variant boxNewTime plain "$BOX" 'bx { mode inside; levels ((1E15 1)); }' ''
        shm_variant sphere2 plain "$BALL" 'ball { mode inside; levels ((1E15 2)); }' '' -overwrite
        shm_variant boxOutside plain "$BOX" 'bx { mode outside; levels ((1E15 1)); }' '' -overwrite
        shm_variant level3Buffer2 plain "$BOX" 'bx { mode inside; levels ((1E15 3)); }' 'nCellsBetweenLevels 2;' -overwrite
        shm_variant level3Buffer3 graded "$BALL" 'ball { mode inside; levels ((1E15 3)); }' 'nCellsBetweenLevels 3;' -overwrite
        shm_variant twoShells plain "$BOX $BALL" 'bx { mode inside; levels ((1E15 1)); } ball { mode inside; levels ((1E15 2)); }' '' -overwrite
        shm_variant gradedSphere graded "$BALL" 'ball { mode inside; levels ((1E15 2)); }' '' -overwrite
        shm_variant gradedCylinderOutside graded "$CYL" 'cyl { mode outside; levels ((1E15 2)); }' 'nCellsBetweenLevels 2;' -overwrite
        # Stage 2: a sphere as refinement surface (removal beyond it with a
        # buffer layer, baffles, problem cells, region split, free-standing
        # baffle merge on the graded block).
        OUT='(0.05 0.05 0.05)'
        BALL2='ball2 { type searchableSphere; centre (0.75 0.7 0.7); radius 0.15; }'
        EDGE='ball { type searchableSphere; centre (0.9 0.5 0.5); radius 0.3; }'
        SURF='ball { level (1 1); }' LOC=$OUT shm_variant surfaceOutside plain "$BALL" '' '' -overwrite
        SURF='ball { level (2 2); }' shm_variant surfaceInside plain "$BALL" '' ''
        SURF='ball { level (1 1); patchInfo { type patch; } }' LOC=$OUT shm_variant surfaceShell plain "$BALL $BOX" \
            'bx { mode inside; levels ((1E15 2)); }' '' -overwrite
        SURF='ball { level (2 2); }' LOC=$OUT shm_variant surfaceBuffer2 plain "$BALL" '' 'nCellsBetweenLevels 2;' -overwrite
        SURF='ball { level (2 2); }' LOC=$OUT shm_variant surfaceBuffer4 graded "$BALL $BOX" \
            'bx { mode inside; levels ((1E15 1)); }' 'nCellsBetweenLevels 4;' -overwrite
        SURF='ball { level (1 1); }' LOC=$OUT shm_variant surfaceNoSnapProblems plain "$BALL" '' 'handleSnapProblems false;' -overwrite
        SURF='ball { level (2 2); }' LOC=$OUT shm_variant surfaceCut plain "$EDGE" '' '' -overwrite
        SURF='ball { level (1 1); } ball2 { level (2 2); }' LOC=$OUT shm_variant surfaceTwo plain "$BALL $BALL2" '' '' -overwrite
        SURF='ball { level (1 1); }' LOC=$OUT shm_variant surfaceGraded graded "$BALL" '' '' -overwrite
        SURF='ball { level (2 2); }' LOC=$OUT shm_variant surfaceGraded2 graded "$BALL" '' '' -overwrite
        # Triangulated surfaces (generated icosphere STL, 320 triangles).
        python3 "$HERE/make_icosphere_stl.py" 2 0.5 0.4 0.3 0.22 >"$S/ball.stl"
        python3 "$HERE/make_icosphere_stl.py" 2 0.5 0.4 0.3 0.22 two >"$S/ball2r.stl"
        TRIBALL='ball { type triSurfaceMesh; file "ball.stl"; }'
        TRI=$S/ball.stl SURF='ball { level (1 1); }' LOC=$OUT shm_variant stlOutside plain "$TRIBALL" '' '' -overwrite
        TRI=$S/ball.stl SURF='ball { level (2 2); }' LOC=$OUT shm_variant stlGraded graded "$TRIBALL" '' '' -overwrite
        # distributedTriSurfaceMesh: in a serial run every query is triSurfaceMesh's.
        SNAP=true MINDET=0.001 TRI=$S/ball.stl SURF='ball { level (1 1); }' LOC=$OUT shm_variant stlDistributed plain \
            'ball { type distributedTriSurfaceMesh; file "ball.stl"; distributionType independent; }' '' '' -overwrite
        # With a box shell: coplanar split boundary faces merged, straight
        # edge points removed, merges undone on the graded block (its cells
        # fail minDeterminant), transition refinement at level 3.
        SHB='b { type searchableBox; min (0.3 0.2 0.1); max (0.55 0.6 0.5); }'
        TRI=$S/ball.stl SURF='ball { level (1 1); }' LOC=$OUT shm_variant stlShellMerge plain "$TRIBALL $SHB" \
            'b { mode inside; levels ((1E15 2)); }' '' -overwrite
        TRI=$S/ball.stl SURF='ball { level (1 1); }' LOC=$OUT shm_variant stlShellMergeUndo graded "$TRIBALL $SHB" \
            'b { mode inside; levels ((1E15 2)); }' '' -overwrite
        TRI=$S/ball.stl SURF='ball { level (2 2); }' LOC=$OUT shm_variant stlShellTransition plain "$TRIBALL $SHB" \
            'b { mode inside; levels ((1E15 3)); }' '' -overwrite
        # A finer top region: its baffle points are non-manifold and get duplicated.
        TRI=$S/ball2r.stl SURF='ball { level (1 1); regions { top { level (2 2); patchInfo { type patch; } } } }' \
            LOC=$OUT shm_variant stlRegionLevels plain 'ball { type triSurfaceMesh; file "ball2r.stl"; }' '' '' -overwrite
        # Graded block, level-3 shell: removed straight-edge points restored.
        SURF='ball { level (2 2); }' LOC=$OUT shm_variant surfaceGradedShell3 graded \
            "$BALL b { type searchableBox; min (0.1 0.1 0.1); max (0.45 0.5 0.45); }" \
            'b { mode inside; levels ((1E15 3)); }' '' -overwrite
        # Curvature refinement (surface level min < max).
        SURF='ball { level (0 2); }' LOC=$OUT shm_variant surfaceCurvature graded "$BALL" '' '' -overwrite
        TRI=$S/ball.stl SURF='ball { level (1 3); }' shm_variant stlCurvature plain "$TRIBALL" '' \
            'resolveFeatureAngle 10;' -overwrite
        TRI=$S/ball2r.stl SURF='ball { level (1 1); }' shm_variant stlTwoRegions plain \
            'ball { type triSurfaceMesh; file "ball2r.stl"; }' '' '' -overwrite
        # Feature edges (eMesh from OpenFOAM's surfaceFeatureExtract of a
        # generated box STL): tracked along the edges, distance levels, a
        # grid-aligned box, features without surfaces (big-gap stage) and a
        # graded case that merges an unsplittable baffle.
        shm_box() {  # name cx cy cz hx hy hz angleZ angleX
            local d=$S/fe_$1
            rm -rf "$d" && cp -r "$S/plain" "$d" && mkdir -p "$d/constant/triSurface"
            python3 "$HERE/make_box_stl.py" "${@:2}" >"$d/constant/triSurface/$1.stl"
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object surfaceFeatureExtractDict; }\n%s.stl { extractionMethod extractFromSurface; extractFromSurfaceCoeffs { includedAngle 150; } writeObj no; }\n' "$1" \
                >"$d/system/surfaceFeatureExtractDict"
            (cd "$d" && surfaceFeatureExtract >log.sfe 2>&1)
        }
        shm_box tbox 0.48 0.41 0.29 0.17 0.13 0.11 23 17
        shm_box gbox 0.5 0.4 0.3 0.2 0.2 0.2 0 0
        TB=$S/fe_tbox/constant/triSurface; GB=$S/fe_gbox/constant/triSurface
        TBOX='tbox { type triSurfaceMesh; file "tbox.stl"; }'
        TRI=$TB/tbox.stl EMESH=$TB/tbox.eMesh FEAT='({ file "tbox.eMesh"; level 2; })' SURF='tbox { level (1 1); }' \
            LOC=$OUT shm_variant featureEdges plain "$TBOX" '' '' -overwrite
        TRI=$TB/tbox.stl EMESH=$TB/tbox.eMesh FEAT='({ file "tbox.eMesh"; levels ((0.05 3) (0.12 1)); })' \
            SURF='tbox { level (1 1); }' LOC=$OUT shm_variant featureDistance plain "$TBOX" '' '' -overwrite
        TRI=$TB/tbox.stl EMESH=$TB/tbox.eMesh FEAT='({ file "tbox.eMesh"; level 3; })' SURF='tbox { level (1 2); }' \
            LOC=$OUT shm_variant featureGradedShell graded \
            "$TBOX b { type searchableBox; min (0.1 0.1 0.1); max (0.45 0.5 0.45); }" \
            'b { mode inside; levels ((1E15 2)); }' '' -overwrite
        TRI=$GB/gbox.stl EMESH=$GB/gbox.eMesh FEAT='({ file "gbox.eMesh"; level 2; })' SURF='gbox { level (1 1); }' \
            LOC=$OUT shm_variant featureAligned plain 'gbox { type triSurfaceMesh; file "gbox.stl"; }' '' '' -overwrite
        EMESH=$TB/tbox.eMesh FEAT='({ file "tbox.eMesh"; level 2; })' shm_variant featureOnly plain '' '' '' -overwrite
        # Snapping (no feature snapping): spheres and icosphere/box STLs, a
        # strict determinant that makes the displacement scale back, a new
        # time directory.
        SNAP=true MINDET=0.001 SURF='ball { level (1 1); }' shm_variant snapSphere plain "$BALL" '' '' -overwrite
        SNAP=true SURF='ball { level (1 1); }' shm_variant snapScaleBack plain "$BALL" '' '' -overwrite
        SNAP=true MINDET=0.001 SURF='ball { level (1 1); } ball2 { level (2 2); }' shm_variant snapTwoSpheres plain \
            "$BALL $BALL2" '' '' -overwrite
        SNAP=true MINDET=0.001 SURF='ball { level (1 1); }' shm_variant snapGraded graded "$BALL" '' ''
        SNAP=true MINDET=0.001 TRI=$S/ball.stl SURF='ball { level (2 2); }' shm_variant snapStlGraded graded \
            "$TRIBALL" '' '' -overwrite
        # Background mesh with split (non-hex) cells, as DTCHull makes with
        # refineMesh (useHexTopology no, x-y directions): fine while
        # refinement stays away from them (OpenFOAM aborts otherwise).
        rm -rf "${S:?}/splitcells" && cp -r "$S/plain" "$S/splitcells"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions ( { name c0; type cellSet; action new; source boxToCell; sourceInfo { box (-1 -1 -1) (0.1 0.35 2); } } );\n' \
            >"$S/splitcells/system/topoSetDict"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }\nset c0;\ncoordinateSystem global;\nglobalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }\ndirections ( tan1 tan2 );\nuseHexTopology no;\ngeometricCut yes;\nwriteMesh no;\n' \
            >"$S/splitcells/system/refineMeshDict"
        (cd "$S/splitcells" && topoSet >log.topoSet 2>&1 && refineMesh -dict system/refineMeshDict -overwrite >log.refineMesh 2>&1 &&
            rm -rf constant/polyMesh/sets)
        SURF='ball { level (1 1); }' LOC=$OUT shm_variant splitCells splitcells "$BALL" '' '' -overwrite
        SNAP=true MINDET=0.001 SURF='ball { level (1 1); }' LOC=$OUT shm_variant splitCellsSnap splitcells "$BALL" '' '' -overwrite
        SURF='ball { level (2 2); }' LOC=$OUT shm_variant splitCellsLevel2 splitcells "$BALL" '' '' -overwrite
        SNAP=true MINDET=0.001 TRI=$TB/tbox.stl SURF='tbox { level (1 2); }' shm_variant snapStlBox plain "$TBOX" '' '' \
            -overwrite
        SNAP=true MINDET=0.001 TRI=$S/ball2r.stl \
            SURF='ball { level (1 1); regions { top { level (2 2); patchInfo { type patch; } } } }' \
            shm_variant snapStlRegions plain 'ball { type triSurfaceMesh; file "ball2r.stl"; }' '' '' -overwrite
        # Closed triangulated shells (closedTriSurfaceMesh and a closed
        # triSurfaceMesh) and the feature-iteration scheme without attraction.
        TRI=$S/ball.stl shm_variant triShellInside graded 'ball { type closedTriSurfaceMesh; file "ball.stl"; }' \
            'ball { mode inside; levels ((1E15 2)); }' '' -overwrite
        TRI=$S/ball.stl shm_variant triShellOutside plain 'ball { type triSurfaceMesh; file "ball.stl"; }' \
            'ball { mode outside; levels ((1E15 1)); }' '' -overwrite
        SNAP=true MINDET=0.001 TRI=$S/ball.stl SURF='ball { level (1 1); }' \
            SNAPX='nFeatureSnapIter 5; explicitFeatureSnap false; implicitFeatureSnap false;' \
            shm_variant snapFeatureIter graded "ball { type closedTriSurfaceMesh; file \"ball.stl\"; } $BOX" \
            'bx { mode inside; levels ((1E15 2)); }' '' -overwrite
        # Implicit feature snapping (corners and edges of a box STL, a sphere).
        SNAP=true MINDET=0.001 TRI=$TB/tbox.stl SURF='tbox { level (1 2); }' \
            SNAPX='nFeatureSnapIter 10; explicitFeatureSnap false; implicitFeatureSnap true;' \
            shm_variant snapImplicitBox plain "$TBOX" '' '' -overwrite
        SNAP=true MINDET=0.001 TRI=$TB/tbox.stl SURF='tbox { level (1 1); }' \
            SNAPX='nFeatureSnapIter 4; explicitFeatureSnap false; implicitFeatureSnap true;' \
            shm_variant snapImplicitBoxGraded graded "$TBOX" '' '' -overwrite
        SNAP=true MINDET=0.001 TRI=$S/ball.stl SURF='ball { level (1 2); }' \
            SNAPX='nFeatureSnapIter 5; explicitFeatureSnap false; implicitFeatureSnap true;' \
            shm_variant snapImplicitBall graded "$TRIBALL" '' '' -overwrite
        # Explicit feature snapping (attraction to the eMesh edges and points;
        # implicit + explicit together; a sphere with no feature points).
        SNAP=true MINDET=0.001 TRI=$TB/tbox.stl EMESH=$TB/tbox.eMesh FEAT='({ file "tbox.eMesh"; level 1; })' \
            SURF='tbox { level (1 2); }' SNAPX='nFeatureSnapIter 10;' \
            shm_variant snapExplicitBox plain "$TBOX" '' '' -overwrite
        SNAP=true MINDET=0.001 TRI=$TB/tbox.stl EMESH=$TB/tbox.eMesh FEAT='({ file "tbox.eMesh"; level 1; })' \
            SURF='tbox { level (1 1); }' SNAPX='nFeatureSnapIter 4; implicitFeatureSnap true; explicitFeatureSnap true;' \
            shm_variant snapExplicitImplicitGraded graded "$TBOX" '' '' -overwrite
        # Must-fail control: the same case with a slightly larger sphere for vela.
        rm -rf "$S/ctl.of" "$S/ctl.vela" && cp -r "$S/sphere2" "$S/ctl.of" && cp -r "$S/sphere2" "$S/ctl.vela"
        sed -i 's/radius 0.22/radius 0.23/' "$S/ctl.vela/system/snappyHexMeshDict"
        (cd "$S/ctl.of" && PWD=$S/ctl.of snappyHexMesh -overwrite >log.shm 2>&1)
        (cd "$S/ctl.vela" && "$BUILD/vela" snappyHexMesh -overwrite >log.shm 2>&1)
        if python3 "$HERE/compare_block_mesh.py" "$S/ctl.of/constant/polyMesh" "$S/ctl.vela/constant/polyMesh" >/dev/null 2>&1; then
            echo "FAIL snappyHexMesh_control: must-fail control passed"; fail=1
        else echo "ok   snappyHexMesh_control (must-fail control failed as it should)"; fi
        # Not ported yet: mergeAcrossPatches (merging patch faces across
        # patches) is refused, not approximated.
        IGR=$TUT/heatTransfer/buoyantBoussinesqSimpleFoam/iglooWithFridges
        if [ -d "$IGR" ]; then
            rm -rf "$S/refused" && cp -r "$IGR" "$S/refused" && chmod -R u+w "$S/refused"
            sed -i 's/^castellatedMesh .*/&\nmergeAcrossPatches true;/' "$S/refused/system/snappyHexMeshDict"
            grep -q '^mergeAcrossPatches true;' "$S/refused/system/snappyHexMeshDict" ||
                { echo "FAIL snappyHexMesh_refused: mergeAcrossPatches not set"; fail=1; }
            (cd "$S/refused" && blockMesh >log.blockMesh 2>&1)
            if (cd "$S/refused" && "$BUILD/vela" snappyHexMesh -overwrite >log.shm 2>&1); then
                echo "FAIL snappyHexMesh_refused: vela ran"; fail=1
            elif grep -q "mergeAcrossPatches" "$S/refused/log.shm"; then echo "ok   snappyHexMesh_refused"
            else echo "FAIL snappyHexMesh_refused: $(tail -1 "$S/refused/log.shm")"; fail=1; fi
        fi
    fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${S:?}"
fi

if selected createBoxTurb; then
    # decayIsoTurb as its Allrun runs it (createBoxTurb -createBlockMesh,
    # decomposePar, createBoxTurb -parallel), smaller and with fewer modes,
    # serial and on 2, 3 and 4 processors, binary and ASCII: mesh, log and the
    # U, k and div(U) files (headers included) must be identical.
    B=$WORK/createBoxTurb
    rm -rf "${B:?}" && mkdir -p "$B"
    DIT=$TUT/incompressible/pimpleFoam/LES/decayIsoTurb
    cbt_norm() { sed -n '/^Create time/,$p' "$1" | sed -E 's/^ExecutionTime = .*/ExecutionTime/'; }
    cbt_body() { sed -n '/^FoamFile/,$p' "$1"; }
    cbt_pair() {  # name "Nx Ny Nz" nModes np controlDict-sed decomposition-n [vela-dict-sed]
        local name=$1 N=$2 nm=$3 np=$4 csed=$5 nvec=$6 vsed=${7:-}
        local D=$B/$name bad=""
        cp -r "$DIT" "$D.of" && chmod -R u+w "$D.of"
        sed -i "s/(64 64 64)/($N)/; s/nModes      5000/nModes      $nm/" "$D.of/constant/createBoxTurbDict"
        [ -n "$csed" ] && sed -i "$csed" "$D.of/system/controlDict"
        rm -rf "$D.of/0" && cp -r "$D.of/0.orig" "$D.of/0"
        cp -r "$D.of" "$D.vela"
        [ -n "$vsed" ] && sed -i "$vsed" "$D.vela/constant/createBoxTurbDict"
        (cd "$D.of" && PWD=$D.of createBoxTurb -createBlockMesh >log.cbm 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
        (cd "$D.vela" && "$BUILD/vela" createBoxTurb -createBlockMesh >log.cbm 2>&1) || {
            echo "FAIL $name: vela failed: $(tail -1 "$D.vela/log.cbm")"; fail=1; return; }
        diff -q <(cbt_norm "$D.of/log.cbm") <(cbt_norm "$D.vela/log.cbm") >/dev/null || bad="$bad log.cbm"
        python3 "$HERE/compare_block_mesh.py" "$D.of/constant/polyMesh" "$D.vela/constant/polyMesh" >/dev/null || bad="$bad mesh"
        [ "$(ls "$D.of/constant/polyMesh")" = "$(ls "$D.vela/constant/polyMesh")" ] || bad="$bad polyMesh-files"
        local dirs=.
        if [ "$np" -gt 1 ]; then
            for d in "$D.of" "$D.vela"; do
                sed -i "s/numberOfSubdomains.*/numberOfSubdomains $np;/; s/n           (2 2 2)/n           ($nvec)/" \
                    "$d/system/decomposeParDict"
                (cd "$d" && PWD=$d decomposePar >log.dp 2>&1)
            done
            (cd "$D.of" && PWD=$D.of mpirun --allow-run-as-root --oversubscribe -np "$np" createBoxTurb -parallel \
                >log.cbt 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
            (cd "$D.vela" && "$BUILD/vela" createBoxTurb -parallel >log.cbt 2>&1) || {
                echo "FAIL $name: vela failed: $(tail -1 "$D.vela/log.cbt")"; fail=1; return; }
            dirs=$(cd "$D.of" && ls -d processor*)
        else
            (cd "$D.of" && PWD=$D.of createBoxTurb >log.cbt 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
            (cd "$D.vela" && "$BUILD/vela" createBoxTurb >log.cbt 2>&1) || {
                echo "FAIL $name: vela failed: $(tail -1 "$D.vela/log.cbt")"; fail=1; return; }
        fi
        diff -q <(cbt_norm "$D.of/log.cbt") <(cbt_norm "$D.vela/log.cbt") >/dev/null || bad="$bad log"
        local p f
        for p in $dirs; do
            for f in U k "div(U)"; do
                cmp -s <(cbt_body "$D.of/$p/0/$f") <(cbt_body "$D.vela/$p/0/$f") || bad="$bad $p/$f"
            done
        done
        if [ -n "$vsed" ]; then
            if [ -n "$bad" ]; then echo "ok   $name (must-fail control failed as it should)"
            else echo "FAIL $name: must-fail control passed"; fail=1; fi
            return
        fi
        if [ -n "$bad" ]; then echo "FAIL $name: differs:$bad"; fail=1; return; fi
        echo "ok   $name"
        [ -n "${VELA_KEEP:-}" ] || rm -rf "${D:?}.of" "${D:?}.vela"
    }
    if [ -d "$DIT" ]; then
        ASCII='s/^writeFormat     binary;/writeFormat     ascii;/'
        cbt_pair createBoxTurb_serial "6 5 4" 30 1 "" ""
        cbt_pair createBoxTurb_ascii "5 7 3" 40 1 "$ASCII; s/^writePrecision  6;/writePrecision  12;/" ""
        cbt_pair createBoxTurb_parallel2 "6 5 4" 30 2 "" "2 1 1"
        cbt_pair createBoxTurb_parallel3 "6 5 4" 20 3 "" "1 3 1"
        cbt_pair createBoxTurb_parallel4 "6 6 4" 25 4 "$ASCII" "2 2 1"
        cbt_pair createBoxTurb_control "6 5 4" 30 1 "" "" "s/nModes      30/nModes      31/"
    fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${B:?}"
fi

pd_pair() {  # name input-dir expect args... (PD_VELA_ARGS replaces vela's args)
    local name=$1 dir=$2 expect=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of"
    cp -r "$dir" "$WORK/$name.vela"
    local vargs=("$@")
    if [ -n "${PD_VELA_ARGS:-}" ]; then read -r -a vargs <<<"$PD_VELA_ARGS"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" polyDualMesh "${vargs[@]}" >log.pd 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.pd"; fail=1; return; }
    (cd "$WORK/$name.of" && polyDualMesh "$@" >log.pd 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local ok=1 res
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.pd) || ok=0
    # The log from "Create time" on (OpenFOAM's banner dropped).
    if ! diff <(sed -n '/^Create time/,$p' "$WORK/$name.of/log.pd") <(sed -n '/^Create time/,$p' "$WORK/$name.vela/log.pd") >/dev/null; then
        ok=0; res="$res
log differs"
    fi
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

# polyDualMesh: tetrahedral, perturbed hex and L-shaped meshes (concave
# feature edges) with zones from topoSet and nonuniform fields; every
# option; pitzDaily with the tutorial's fields; binary output.
if selected polyDualMesh; then
    D=$WORK/pd-cases
    rm -rf "${D:?}" && mkdir -p "$D"
    C=$TUT/incompressible/icoFoam/cavity/cavity
    if [ -d "$C" ]; then
        mkdir -p "$D/sys"
        cp "$C/system/controlDict" "$C/system/fvSchemes" "$C/system/fvSolution" "$D/sys/"
        sed -i 's/writePrecision .*/writePrecision  12;/' "$D/sys/controlDict"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }' \
            'actions (' \
            '{ name c0; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.5 0.5 0.5); }' \
            '{ name cz0; type cellZoneSet; action new; source setToCellZone; set c0; }' \
            '{ name c1; type cellSet; action new; source boxToCell; box (0.3 0.3 -1) (2 2 2); }' \
            '{ name cz1; type cellZoneSet; action new; source setToCellZone; set c1; }' \
            '{ name f0; type faceSet; action new; source cellToFace; set c0; option both; }' \
            '{ name f1; type faceSet; action new; source boxToFace; box (-1 -1 -1) (0.5 0.5 0.5); }' \
            '{ name f1; type faceSet; action delete; source faceToFace; set f0; }' \
            '{ name fz0; type faceZoneSet; action new; source setsToFaceZone; faceSet f1; cellSet c0; }' \
            '{ name p0; type pointSet; action new; source boxToPoint; box (0.2 0.2 -1) (0.8 0.8 2); }' \
            '{ name pz0; type pointZoneSet; action new; source setToPointZone; set p0; }' \
            ');' >"$D/topoSetDict"
        pd_case() {  # name zones(0|1) generator-args...
            local name=$1 zones=$2
            shift 2
            python3 "$HERE/poly_dual_cases.py" "$D/$name" "$@" --fields
            cp -r "$D/sys" "$D/$name/system"
            if [ "$zones" = 1 ]; then
                cp "$D/topoSetDict" "$D/$name/system/"
                (cd "$D/$name" && topoSet >log.topoSet 2>&1 && rm -rf constant/polyMesh/sets)
            fi
        }
        pd_case tet 0 3 2 2 --tet --perturb 0.25
        pd_pair polyDualMesh_tet "$D/tet" pass 30 -overwrite
        pd_case hex 1 3 3 3 --perturb 0.2
        pd_pair polyDualMesh_hexZones "$D/hex" pass 30 -overwrite
        pd_case lsh 1 4 4 2 --lshape --perturb 0.1
        pd_pair polyDualMesh_concave "$D/lsh" pass 30 -concaveMultiCells
        pd_pair polyDualMesh_noFaceZones "$D/lsh" pass 30 -overwrite -doNotPreserveFaceZones
        PD_VELA_ARGS="45 -concaveMultiCells" pd_pair polyDualMesh_control "$D/lsh" fail 30 -concaveMultiCells
        pd_case ltet 1 4 4 2 --lshape --tet --perturb 0.2
        pd_pair polyDualMesh_tetConcave "$D/ltet" pass 10 -overwrite -concaveMultiCells
        pd_pair polyDualMesh_splitAllFaces "$D/ltet" pass 20 -splitAllFaces
        pd_case flat 0 4 3 1
        sed -i 's/writeFormat .*/writeFormat     binary;/' "$D/flat/system/controlDict"
        pd_pair polyDualMesh_binary "$D/flat" pass 30 -overwrite
    fi
    P=$TUT/incompressible/simpleFoam/pitzDaily
    if [ -d "$P" ]; then
        cp -r "$P" "$D/pitz" && chmod -R u+w "$D/pitz"
        (cd "$D/pitz" && blockMesh >log.blockMesh 2>&1)
        pd_pair polyDualMesh_pitzDaily "$D/pitz" pass 30 -overwrite
    fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${D:?}"
fi

if [ $fail = 0 ]; then echo "== all utility checks passed"; else echo "== utility checks FAILED"; fi
exit $fail
