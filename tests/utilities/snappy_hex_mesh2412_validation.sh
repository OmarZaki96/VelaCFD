#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela snappyHexMesh` on an OpenFOAM v2412 case against the log and files
# v2412's snappyHexMesh wrote, stored gzipped in
# tests/utilities/data/snappyHexMesh2412 (CI has no v2412). Synthetic case:
# a 1.6 m box (blockMesh, 12 cells a side, meshed by `vela blockMesh`)
# around a searchableSphere "ball" refined to level 2 and removed from the
# mesh (locationInMesh outside it), two layers on the ball (final layer
# thickness and expansion ratio), cell and point levels written. It covers
# v2412's castellation log (curvature line, decomposition line), the
# single-pass removal with boundary buffer cells and the nearest-patch walk
# warning, the interface refinement test, the layer log (layer
# specification, outer iteration, mesh sizes and target layers) and the
# level fields' headers. Further cases: "zone" (growCellZone), "feat" and
# "foil" (feature-snap and layer round-off), "strict" (the foil's sides as
# surface regions, strictRegionSnap, relaxed layer quality from the first
# iteration: nRelaxedIter 0) and "buf" (mesh type
# castellatedBufferLayer: the buffer layer on a faceZone and a wall patch,
# inflated by laplacian point smoothing, before one snap iteration) and
# "shrink" (the layer shrinker displacementMotionSolver with
# displacementPointSmoothing), "lap" (a spheroid ball, a box in a
# collection with `rotation none`, the shrinker displacementLaplacian with
# quadratic inverseDistance), "gap" (blockLevel between close
# opposite surfaces), "inpts" (a cellZone from a list of insidePoints) and
# "leak" (a box surface with a hole between locationInMesh and
# locationsOutsideMesh, closed by useLeakClosure: the closure faces, the
# frozen points the snap keeps, the leak path in v2412's ensight layout and
# the closure-face .vtp; case paths in the log masked) and "hole" (the same
# with a wider hole: closure faces with inner frozen points that the buffer
# layers skip, so an exposed face takes the nearest patch) and "track"
# (explicit feature edges on mesh faces: v2412's particle tracking) and
# "curv" (a cylinder with curvatureLevel: curvature-based levels) and
# "curvr" (the same at levels 1-2: curvature refinement by radius) and
# "split" (a rotated box snapped to its edges with face splitting) and
# "sym" (the foil between two tilted symmetryPlanes) and "fzn" (the rotated
# box with three surface regions as a zoned surface with faceZoneNaming
# region: a faceZone and master/slave patches per region, one cellZone)
# and "geo" (the main case with useTopologicalSnapDetection false) and
# "dist" ("split" with a distributedTriSurfaceMesh and its decomposition
# entries).
#
# The log from "Create time" on (timings masked, and smoother residuals
# below 1e-12: the uniform layer thickness smooths to round-off, and so
# do the converged displacementLaplacian solves' final residuals) and every polyMesh file
# and level field (from the FoamFile line) must be identical.
# Must-fail control: the ball's radius 0.43 instead of 0.42 must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# SNAPPY_V2606=1 (snappy_hex_mesh2606_validation.sh): the "lap" case as an
# OpenFOAM v2606 case (refs in tests/utilities/data/snappyHexMesh2606, from
# v2606), with a region key of the ball that matches no region: v2606's
# inverseDistance diffusivity takes the cells' distances on every patch,
# and v2606 warns about the unused region key; and "har" (fvSchemes geometry
# highAspectRatio, see make_case). Must-fail controls: "lap" with a v2412
# banner and "har" with geometry basic must FAIL against the v2606
# reference.
#
# SNAPPY_ESI=2212 or 2406 (snappy_hex_mesh_esi_validation.sh): the cases
# that release runs, as cases of that release (refs in
# tests/utilities/data/snappyHexMeshEsi/<release>, from that release's
# snappyHexMesh): each rule from the release that brought it. Must-fail
# control: the case named in ESI_CONTROL with a v2412 banner must FAIL
# against the reference.
#
# Usage: tests/utilities/snappy_hex_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "snappy_hex_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: snappy_hex_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/snappyHexMesh2412"
V2606=${SNAPPY_V2606:-}
CASES="case zone feat foil strict buf shrink lap gap inpts leak hole track curv curvr sint split sym fzn geo dist"
[ -n "$V2606" ] && REF="$HERE/data/snappyHexMesh2606" CASES="lap har"
ESI=${SNAPPY_ESI:-}
case "$ESI" in
    "") ;;
    2212) CASES="case feat foil buf lap dist strict gap track curv curvr sint split sym fzn geo" ESI_CONTROL=case ;;
    2406) CASES="case zone feat foil buf lap dist strict gap inpts track curv curvr sint split sym fzn geo" ESI_CONTROL=sym ;;
    *) echo "SNAPPY_ESI must be 2212 or 2406"; exit 1 ;;
esac
[ -n "$ESI" ] && REF="$HERE/data/snappyHexMeshEsi/$ESI"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

BANNER='/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/'

[ -n "$V2606" ] && BANNER=${BANNER/Version:  v2412 /Version:  v2606 }
[ -n "$ESI" ] && BANNER=${BANNER/Version:  v2412 /Version:  v$ESI }

header() {  # object
    printf '%s\nFoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object %s;\n}\n' \
        "$BANNER" "$1"
}

make_case() {  # dir, ball radius [zone]
    local d=$1 zone=${3:-}
    local surf='ball { level (2 2); patchInfo { type wall; } }' steps='castellatedMesh true;
snap true;
addLayers true;' grow='' free=true plate=''
    local ball="ball { type searchableSphere; centre (0.03 0.02 0.01); radius $2; }"
    local lkey=ball relaxed=''
    local snapFeat='implicitFeatureSnap false;' fmt=ascii loc=0.57 nfs=10 nz=12 zmax=0.8 sides='' layers='nSurfaceLayers 2; } }
    expansionRatio 1.2; finalLayerThickness 0.4;' shrink='' extra='' solvers=''
    local leaky=false feats='' keep='' sint='' expl=false top='' geometry=''
    if [ "$zone" = leak ] || [ "$zone" = hole ]; then
        # "leak": a box surface with a hole (side 0.1) in its +x face; the
        # mesh is kept inside it, so the outside point leaks in through the
        # hole and v2412 closes the leak (holeToFace) before snapping.
        ball='ball { type triSurfaceMesh; file "leakbox.stl"; }'
        mkdir -p "$d/constant/triSurface"
        # "hole": a wider hole (side 0.2): the hole closure has inner
        # points (pointZone frozenPoints), which the buffer layers skip, so
        # an exposed face gets the nearest patch (v2412 splitMesh warning).
        python3 "$HERE/make_snappy2412_leakbox.py" "$d/constant/triSurface/leakbox.stl" \
            "$( [ "$zone" = hole ] && echo 0.2 || echo 0.1)"
        leaky=true
        surf='ball { level (2 2); patchInfo { type wall; } }'
        steps='castellatedMesh true;
snap true;
addLayers false;'
        loc=0.01 extra='locationsOutsideMesh ((0.61 0.63 0.57)); useLeakClosure true;'
        nfs=3
    elif [ "$zone" = split ] || [ "$zone" = dist ]; then
        # "split": a rotated box STL whose edges (an edgeMesh) are snapped
        # to explicitly, with face splitting every second feature-snap
        # iteration (v2412 nFaceSplitInterval: faces across an attracted
        # diagonal split in two, splits next to bad faces undone, the snap
        # continued on the new mesh).
        ball='ball { type triSurfaceMesh; file "rotbox.stl"; }'
        mkdir -p "$d/constant/triSurface"
        header featureEdgeMesh | python3 "$HERE/make_snappy2412_rotbox.py" \
            "$d/constant/triSurface/rotbox.stl" "$d/constant/triSurface/rotbox.eMesh"
        feats='{ file "rotbox.eMesh"; level 2; }'
        surf='ball { level (2 2); patchInfo { type wall; } }'
        steps='castellatedMesh true;
snap true;
addLayers false;'
        snapFeat='implicitFeatureSnap false; nFaceSplitInterval 2;' expl=true nfs=5
        top='mergePatchFaces false;'  # (keeps the split faces in the mesh)
        # "dist": "split" with the surface a distributedTriSurfaceMesh and
        # its decomposition entries (a serial run queries it as a
        # triSurfaceMesh).
        [ "$zone" = dist ] && ball='ball { type distributedTriSurfaceMesh; file "rotbox.stl";
    numberOfSubdomains 2; method hierarchical; n (2 1 1); decomposeUsingBbs false;
    distributionType independent; }'
    elif [ "$zone" = geo ]; then
        # "geo": the main case with v2412's geometric snap-problem
        # detection (useTopologicalSnapDetection false: a trial snap, then
        # baffles on the internal faces of the cells it squashes).
        extra='useTopologicalSnapDetection false;'
    elif [ "$zone" = fzn ]; then
        # "fzn": the rotated box, three solids (regions), zoned per region
        # (faceZoneNaming region; side1 renamed in the geometry), its
        # inside a cellZone, snapped without layers.
        ball='ball { type triSurfaceMesh; file "rotbox.stl"; regions { side1 { name myside; } } }'
        mkdir -p "$d/constant/triSurface"
        header featureEdgeMesh | python3 "$HERE/make_snappy2412_rotbox.py" \
            "$d/constant/triSurface/rotbox.stl" "$d/constant/triSurface/rotbox.eMesh" regions
        surf='ball { level (1 1); faceZoneNaming region; cellZone boxCells; cellZoneInside inside; }'
        steps='castellatedMesh true;
snap true;
addLayers false;'
        nfs=3 free=false
    elif [ "$zone" = sint ]; then
        # "sint": the main case snapped without layers, the points between
        # refinement levels smoothed in the first patch smoothing
        # iteration (v2412 nSmoothInternal: moved to their cells' average
        # centre).
        steps='castellatedMesh true;
snap true;
addLayers false;'
        sint='nSmoothInternal 1;'
    elif [ "$zone" = inpts ]; then
        # "inpts": castellation only; the ball's cellZone found from a list
        # of insidePoints (one outside the ball, one inside: both regions).
        surf='ball { level (2 2); faceZone ballFaces; cellZone ballCells; cellZoneInside insidePoint;
              insidePoints ((0.61 0.63 0.57) (0.03 0.02 0.01)); }'
        steps='castellatedMesh true;
snap false;
addLayers false;'
        free=false
    elif [ "$zone" = curv ] || [ "$zone" = curvr ]; then
        # "curv": castellation only; a cylinder STL with curvatureLevel:
        # v2412 sets each triangle's level from the measured surface
        # curvature (zeroed around the sharp rims) and refines the cells
        # holding triangle centres (small-feature curvature refinement).
        ball='ball { type triSurfaceMesh; file "cyl.stl"; }'
        mkdir -p "$d/constant/triSurface"
        python3 "$HERE/make_snappy2412_cylinder.py" "$d/constant/triSurface/cyl.stl"
        surf='ball { level (0 0); curvatureLevel (10 0 3 -1); }'
        # "curvr": levels 1-2, so the cells are also refined for curvature
        # where two hits' radius of curvature is below the cell size
        # (highCurvature with a length scale, as any surface has a
        # curvatureLevel).
        [ "$zone" = curvr ] && surf='ball { level (1 2); curvatureLevel (10 0 3 -1); }'
        steps='castellatedMesh true;
snap false;
addLayers false;'
        free=false
    elif [ "$zone" = track ]; then
        # "track": castellation only; explicit feature edges (an edgeMesh
        # of a box's 12 edges and a line on the domain's -z wall) lying on
        # mesh faces, refined to level 1 by v2412's particle tracking
        # (its locate and tet-face hit tolerance decide the cell of a
        # track along a face), with two keep points (locationsInMesh).
        ball="ball { type searchableBox; min (-0.4 -0.4 -0.4); max (0.4 0.4 0.4); }"
        surf='ball { level (0 0); }'
        steps='castellatedMesh true;
snap false;
addLayers false;'
        mkdir -p "$d/constant/triSurface"
        { header featureEdgeMesh
          printf '%s\n' '10 ((-0.4 -0.4 -0.4) (0.4 -0.4 -0.4) (0.4 0.4 -0.4) (-0.4 0.4 -0.4)' \
              '(-0.4 -0.4 0.4) (0.4 -0.4 0.4) (0.4 0.4 0.4) (-0.4 0.4 0.4) (-0.8 0.4 -0.8) (0.8 0.4 -0.8))' \
              '13 ((0 1) (1 2) (2 3) (3 0) (4 5) (5 6) (6 7) (7 4) (0 4) (1 5) (2 6) (3 7) (8 9))'
        } > "$d/constant/triSurface/box.eMesh"
        feats='{ file "box.eMesh"; level 1; }'
        keep='locationsInMesh (((0.61 0.63 0.57) outer) ((0.03 0.02 0.01) inner));'
        free=false
    elif [ "$zone" = gap ]; then
        # "gap": castellation only; two boxes (the "ball" and the "plate")
        # 0.03 apart with blockLevel 2: v2412 blocks the cells between
        # close opposite surfaces (markFakeGapRefinement).
        ball="ball { type searchableBox; min (-0.3 -0.3 -0.25); max (0.3 0.3 -0.015); }"
        plate='plate { type searchableBox; min (-0.3 -0.3 0.015); max (0.3 0.3 0.25); }'
        surf='ball { level (2 2); blockLevel 2; } plate { level (2 2); blockLevel 2; }'
        steps='castellatedMesh true;
snap false;
addLayers false;'
        free=false
    elif [ "$zone" = lap ]; then
        # "lap": the ball a spheroid (per-axis radii), a box in a v2412
        # collection (rotation none) as a second wall, and the layer
        # shrinker displacementMotionSolver with displacementLaplacian and
        # quadratic inverseDistance from the ball (the other walls' faces
        # zeroGradient in v2412's wall distance).
        ball="ball { type searchableSphere; centre (0.03 0.02 0.01); radius (0.42 0.36 0.3); }
              box1 { type searchableBox; min (-0.12 -0.12 -0.12); max (0.12 0.12 0.12); }
              coll { type collection; mergeSubRegions true;
                     cube { surface box1; scale (1 1 1); transform { origin (-0.5 -0.5 -0.45); rotation none; } } }"
        surf='ball { level (2 2); patchInfo { type wall; } } coll { level (1 1); patchInfo { type wall; } }'
        [ -n "$V2606" ] && surf='ball { level (2 2); patchInfo { type wall; } regions { "none.*" { level (2 2); } } }
              coll { level (1 1); patchInfo { type wall; } }'
        shrink='meshShrinker displacementMotionSolver; solver displacementLaplacian;
    displacementLaplacianCoeffs { diffusivity quadratic inverseDistance (ball); }'
        solvers='solvers { cellDisplacement { solver PCG; preconditioner DIC; tolerance 1e-08; relTol 0; } }'
    elif [ "$zone" = har ] || [ "$zone" = harbasic ]; then
        # "har" (v2606 run): the main case with four thin layers and fvSchemes
        # geometry highAspectRatio (minAspect 1.5, maxAspect 4): every check
        # of the castellation, snap and layers takes the blended centres;
        # "harbasic" (its control) the same with geometry basic.
        layers='nSurfaceLayers 4; } }
    expansionRatio 1.0; finalLayerThickness 0.15;'
        geometry=highAspectRatio
        [ "$zone" = harbasic ] && geometry=basic
    elif [ "$zone" = shrink ]; then
        # "shrink": the main case with the layer shrinker
        # displacementMotionSolver moving the mesh by laplacian point
        # smoothing (displacementPointSmoothing).
        shrink='meshShrinker displacementMotionSolver; solver displacementPointSmoothing;
    displacementPointSmoothingCoeffs { pointSmoother laplacian; nPointSmootherIter 20; }'
    elif [ "$zone" = feat ]; then
        # "feat": a box (the "ball" surface) whose edges and corners the
        # implicit feature snap finds, then three layers (v2412 face-centre
        # offsets and layer slice thickness change the last bits, so the
        # points are written in binary).
        ball="ball { type searchableBox; min (-0.31 -0.27 -0.29); max (0.33 0.29 0.31); }"
        snapFeat='implicitFeatureSnap true;' fmt=binary
        layers='nSurfaceLayers 3; } }
    expansionRatio 1.3; finalLayerThickness 0.7;'
    elif [ "$zone" = foil ]; then
        # "foil": a synthetic aerofoil STL crossing a two-cell-thick box,
        # snapped to its trailing edge (v2412 face-centre offsets).
        ball='ball { type triSurfaceMesh; file "foil.stl"; }'
        loc=0.01 nz=2 zmax=0.1 sides=' frontAndBack { type patch; faces ((0 3 2 1) (4 5 6 7)); }'
        mkdir -p "$d/constant/triSurface"
        python3 "$HERE/make_snappy2412_foil.py" "$d/constant/triSurface/foil.stl"
        snapFeat='implicitFeatureSnap true;' fmt=binary
        layers='nSurfaceLayers 3; } }
    expansionRatio 1.3; finalLayerThickness 0.7;'
    elif [ "$zone" = sym ]; then
        # "sym": the foil between two tilted symmetryPlanes (v2412 plane
        # normal: the normalised sum of the face area vectors, which the
        # constrained snap displacements carry to the last bits), ten
        # feature-snap iterations and three layers.
        ball='ball { type triSurfaceMesh; file "foil.stl"; }'
        loc=0.01 nz=2 zmax=0.1 sides=' front { type symmetryPlane; faces ((0 3 2 1)); } back { type symmetryPlane; faces ((4 5 6 7)); }'
        mkdir -p "$d/constant/triSurface"
        python3 "$HERE/make_snappy2412_foil.py" "$d/constant/triSurface/foil.stl"
        snapFeat='implicitFeatureSnap true;' fmt=binary
        layers='nSurfaceLayers 3; } }
    expansionRatio 1.3; finalLayerThickness 0.7;'
    elif [ "$zone" = strict ]; then
        # "strict": the foil with its upper and lower sides as surface
        # regions (patches ball_upper, ball_lower), snapped with
        # strictRegionSnap (each patch's points to its own region only),
        # one feature-snap iteration, and layers checked against the
        # relaxed quality controls from the first iteration (nRelaxedIter 0).
        ball='ball { type triSurfaceMesh; file "foil.stl"; }'
        loc=0.01 nz=2 zmax=0.1 sides=' frontAndBack { type patch; faces ((0 3 2 1) (4 5 6 7)); }'
        mkdir -p "$d/constant/triSurface"
        python3 "$HERE/make_snappy2412_foil.py" "$d/constant/triSurface/foil.stl" regions
        snapFeat='implicitFeatureSnap true; strictRegionSnap true;' fmt=binary nfs=1
        layers='nSurfaceLayers 3; } }
    expansionRatio 1.3; finalLayerThickness 0.7; nRelaxedIter 0;'
        lkey='"ball.*"'
        relaxed='relaxed { maxNonOrtho 75; minTetQuality -1e30; minTwist -1; }'
    elif [ "$zone" = buf ]; then
        # "buf": mesh type castellatedBufferLayer; the ball is an internal
        # faceZone (baffled for the snap, its points duplicated per side)
        # next to an unzoned box; before snapping both get one layer of
        # cells inside the mesh, the faceZone points are merged back and
        # the layer inflated by laplacian point smoothing.
        surf='ball { level (2 2); faceZone ballFaces; faceType internal; }
              plate { level (1 1); }'
        steps='type castellatedBufferLayer;
castellatedMesh true;
snap true;
addLayers false;'
        plate='plate { type searchableBox; min (0.47 -0.31 -0.29); max (0.93 0.33 0.27); }'
        snapFeat='implicitFeatureSnap false;
    solver displacementPointSmoothing;
    displacementPointSmoothingCoeffs { pointSmoother laplacian; nPointSmootherIter 10; }'
        # (One feature-snap iteration: later ones smooth the displacement
        # with the point normals of the baffle points, the round-off sum of
        # opposite face normals, where v2412 and Vela part.)
        nfs=1 free=false
    elif [ -n "$zone" ]; then
        # "zone": castellation only; the ball is a faceZone with an inside
        # cellZone that v2412 grows by one layer (nCellZoneErodeIter -1),
        # next to an unnamed box whose baffles the growth clears.
        surf='ball { level (2 2); faceZone ballFaces; cellZone ballCells; cellZoneInside inside; }
              plate { level (1 1); }'
        steps='castellatedMesh true;
snap false;
addLayers false;'
        grow='nCellZoneErodeIter -1;'
        plate='plate { type searchableBox; min (0.47 -0.31 -0.29); max (0.69 0.33 0.27); }'
        free=false
    fi
    mkdir -p "$d/system" "$d/constant"
    { header controlDict
      printf '%s\n' 'application snappyHexMesh;' 'startFrom startTime;' 'startTime 0;' 'stopAt endTime;' \
          'endTime 1;' 'deltaT 1;' 'writeControl timeStep;' 'writeInterval 1;' "writeFormat $fmt;" \
          'writePrecision 8;' 'writeCompression off;' 'timeFormat general;' 'timePrecision 6;'
    } > "$d/system/controlDict"
    { header blockMeshDict
      local walls='(0 3 2 1) (4 5 6 7) ' nxy=12
      [ -n "$sides" ] && walls='' nxy=16
      # (za..zd: the -z/+z planes' heights at y -0.8 and 0.8; tilted
      # for "sym")
      local za=-$zmax zb=-$zmax zc=$zmax zd=$zmax
      [ "$zone" = sym ] && za=-0.107 zb=-0.093 zc=0.093 zd=0.107
      printf '%s\n' "vertices ((-0.8 -0.8 $za) (0.8 -0.8 $za) (0.8 0.8 $zb) (-0.8 0.8 $zb)" \
          "(-0.8 -0.8 $zc) (0.8 -0.8 $zc) (0.8 0.8 $zd) (-0.8 0.8 $zd));" \
          "blocks (hex (0 1 2 3 4 5 6 7) ($nxy $nxy $nz) simpleGrading (1 1 1));" \
          "boundary ( walls { type wall; faces (${walls}(0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }$sides );"
    } > "$d/system/blockMeshDict"
    { header fvSchemes
      printf '%s\n' 'ddtSchemes { default Euler; }' 'gradSchemes { default Gauss linear; }' \
          'divSchemes { default none; }' 'laplacianSchemes { default Gauss linear corrected; }' \
          'interpolationSchemes { default linear; }' 'snGradSchemes { default corrected; }'
      [ -n "$geometry" ] && echo "geometry { type $geometry; minAspect 1.5; maxAspect 4; }"
    } > "$d/system/fvSchemes"
    { header fvSolution; echo "$solvers"; } > "$d/system/fvSolution"
    { header snappyHexMeshDict
      printf '%s\n' "$steps" \
          "geometry { $ball $plate }" \
          'castellatedMeshControls {' '    maxLocalCells 100000; maxGlobalCells 2000000; minRefinementCells 0;' \
          "    maxLoadUnbalance 0.1; nCellsBetweenLevels 1; features ($feats);" \
          "    refinementSurfaces { $surf }" \
          "    resolveFeatureAngle 30; refinementRegions {}; ${keep:-locationInMesh ($( [ $leaky = true ] && echo '0.03 0.02' || echo '0.61 0.63') $loc);} $grow $extra" \
          "    allowFreeStandingZoneFaces $free; }" \
          'snapControls { nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5;' \
          "    nFeatureSnapIter $nfs; $sint" \
          "    $snapFeat explicitFeatureSnap $expl; multiRegionFeatureSnap false; }" \
          "addLayersControls { relativeSizes true; layers { $lkey { $layers" \
          '    minThickness 0.1; nGrow 0; featureAngle 60;' \
          '    slipFeatureAngle 30; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3;' \
          '    nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3;' \
          "    minMedialAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50; $shrink }" \
          'meshQualityControls { maxNonOrtho 65; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80;' \
          '    minVol 1e-13; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant 0.001;' \
          "    minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75; $relaxed }" \
          'writeFlags (scalarLevels);' 'mergeTolerance 1e-6;' "$top" "$( [ $leaky = true ] && echo 'setFormat ensight;')"
    } > "$d/system/snappyHexMeshDict"
    (cd "$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
}

logpart() {  # log -> from "Create time", timings and the case path masked
    local dir
    dir=$(cd "$(dirname "$1")" && pwd)
    # (v2606 prints "Memory per-node = (<kB>)", which Vela leaves out)
    sed -n '/^Create time/,$p' "$1" | sed "s|$dir|CASE|g" | grep -v '^Memory per-node = ' |
        sed -E 's/ in = [0-9.e+-]+ s(\.?)$/ in = T s\1/; s/^(ExecutionTime|ClockTime|TotalTime) = .*/\1 = T/' |
        sed -E 's/residual -?[0-9.]+e-(1[3-9]|[2-9][0-9])$/residual ~0/; s/Final residual = [0-9.]+e-(1[3-9]|[2-9][0-9]),/Final residual = ~0,/'
}
outputs() {  # case dir -> the files snappyHexMesh wrote (relative)
    (cd "$1" && for t in constant/polyMesh 0 postProcessing; do if [ -d "$t" ]; then find "$t" -type f ! -name blockMeshDict; fi; done | sort)
}
body() {  # file -> from the FoamFile line (postProcessing files whole)
    case "$1" in */postProcessing/*) cat "$1" ;; *) sed -n '/^FoamFile/,$p' "$1" 2>/dev/null ;; esac
}
run() {  # command, case dir
    (cd "$2" && $1 -overwrite > log.snappyHexMesh 2>&1)
}

rm -rf "$WORK/case" "$WORK/control" "$WORK/zone" "$WORK/feat" "$WORK/foil" "$WORK/strict" "$WORK/buf" "$WORK/shrink" "$WORK/lap" "$WORK/gap" "$WORK/inpts" "$WORK/leak" "$WORK/hole" "$WORK/track" "$WORK/curv" "$WORK/curvr" "$WORK/sint" "$WORK/split" "$WORK/sym" "$WORK/fzn" "$WORK/geo" "$WORK/dist" "$WORK/har" "$WORK/harbasic"
make_case "$WORK/case" 0.42
if [ -n "$V2606" ]; then
    # (the v2606 lap case as a v2412 case)
    make_case "$WORK/control" 0.42 lap
    sed -i 's/Version:  v2606 /Version:  v2412 /' "$WORK/control"/system/*
elif [ -n "$ESI" ]; then
    # (the control case with a v2412 banner)
    make_case "$WORK/control" 0.42 "$([ "$ESI_CONTROL" = case ] || echo "$ESI_CONTROL")"
    sed -i "s/Version:  v$ESI /Version:  v2412 /" "$WORK/control"/system/*
else
    make_case "$WORK/control" 0.43
fi
make_case "$WORK/zone" 0.42 zone
make_case "$WORK/feat" 0.42 feat
make_case "$WORK/foil" 0.42 foil
make_case "$WORK/strict" 0.42 strict
make_case "$WORK/sym" 0.42 sym
make_case "$WORK/buf" 0.42 buf
make_case "$WORK/shrink" 0.42 shrink
make_case "$WORK/lap" 0.42 lap
make_case "$WORK/har" 0.42 har
make_case "$WORK/harbasic" 0.42 harbasic
make_case "$WORK/track" 0.42 track
make_case "$WORK/curv" 0.42 curv
make_case "$WORK/curvr" 0.42 curvr
make_case "$WORK/sint" 0.42 sint
make_case "$WORK/split" 0.42 split
make_case "$WORK/gap" 0.42 gap
make_case "$WORK/inpts" 0.42 inpts
make_case "$WORK/leak" 0.42 leak
make_case "$WORK/hole" 0.42 hole
make_case "$WORK/fzn" 0.42 fzn
make_case "$WORK/geo" 0.42 geo
make_case "$WORK/dist" 0.42 dist

# Case dir -> its reference (the main case at the top, "zone" below it).
refdir() {
    [ -n "$V2606" ] && { case "$(basename "$1")" in har | harbasic) echo "$REF/har" ;; *) echo "$REF/lap" ;; esac; return; }
    [ -n "$ESI" ] && [ "$(basename "$1")" = control ] && { [ "$ESI_CONTROL" = case ] && echo "$REF" || echo "$REF/$ESI_CONTROL"; return; }
    case "$(basename "$1")" in zone | feat | foil | strict | buf | shrink | lap | gap | inpts | leak | hole | track | curv | curvr | sint | split | sym | fzn | geo | dist) echo "$REF/$(basename "$1")" ;; *) echo "$REF" ;; esac
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v snappyHexMesh > /dev/null || { echo "OpenFOAM v2412 (v2606 with SNAPPY_V2606, v<release> with SNAPPY_ESI) is not sourced"; exit 1; }
    rm -rf "$REF" && mkdir -p "$REF"
    for c in $CASES; do
        d="$WORK/$c"
        R=$(refdir "$d")
        mkdir -p "$R"
        if ! run snappyHexMesh "$d"; then
            # (SNAPPY_ESI: list the cases that release cannot run)
            [ -n "$ESI" ] && { echo "OFFAIL $c"; rm -rf "$R"; continue; }
            echo "OpenFOAM failed"; tail -5 "$d/log.snappyHexMesh"; exit 1
        fi
        logpart "$d/log.snappyHexMesh" | gzip -9n > "$R/log.gz"
        outputs "$d" > "$R/files"
        while read -r f; do
            mkdir -p "$R/$(dirname "$f")"
            body "$d/$f" | gzip -9n > "$R/$f.gz"
        done < "$R/files"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir
    local r=0 f R
    R=$(refdir "$1")
    cmp -s <(gunzip -c "$R/log.gz") <(logpart "$1/log.snappyHexMesh") ||
        { echo "  log differs:"; diff <(gunzip -c "$R/log.gz") <(logpart "$1/log.snappyHexMesh") | head -6; r=1; }
    cmp -s "$R/files" <(outputs "$1") || { echo "  written files differ"; r=1; }
    while read -r f; do
        cmp -s <(gunzip -c "$R/$f.gz") <(body "$1/$f") ||
            { echo "  $f differs"; r=1; }
    done < "$R/files"
    return $r
}

fail=0
for c in $CASES; do
    if run "$BUILD/vela snappyHexMesh" "$WORK/$c" && compare "$WORK/$c"; then
        echo "PASS $c"
    else
        echo "FAIL $c"; tail -3 "$WORK/$c/log.snappyHexMesh"; fail=1
    fi
done
if [ -n "$V2606" ]; then
    if run "$BUILD/vela snappyHexMesh" "$WORK/harbasic" && compare "$WORK/harbasic" > /dev/null; then
        echo "FAIL control (har with geometry basic) matched"; fail=1
    else
        echo "control (har with geometry basic) FAILED as expected"
    fi
fi
if run "$BUILD/vela snappyHexMesh" "$WORK/control" && compare "$WORK/control" > /dev/null; then
    echo "FAIL control matched"; fail=1
else
    echo "control ($([ -n "$V2606$ESI" ] && echo "v2412 banner" || echo "radius 0.43")) FAILED as expected"
fi
name=snappyHexMesh2412
[ -n "$V2606" ] && name=snappyHexMesh2606
[ -n "$ESI" ] && name=snappyHexMeshEsi$ESI
[ $fail = 0 ] && echo "$name validation PASSED" || { echo "$name validation FAILED"; exit 1; }
