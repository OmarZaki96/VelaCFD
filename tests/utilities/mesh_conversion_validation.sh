#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Mesh converters against OpenFOAM v1912: `vela <converter>` and the
# OpenFOAM converter run on copies of the same case and the whole written
# constant/ tree (points, faces, owner, neighbour, boundary, cell/face/point
# zones, sets) must agree (tests/utilities/compare_trees.py).
#
#   gmshToFoam    synthetic Gmsh meshes (tests/utilities/make_gmsh_mesh.py)
#                 in formats 1, 2.2 and 4.1: hexahedra, prisms, pyramids,
#                 tetrahedra, inside-out cells (corrected, and kept with
#                 -keepOrientation), physical volumes (cellZones + sets),
#                 physical surfaces as patches and as an internal faceZone,
#                 faces without a physical surface (defaultFaces), point and
#                 line elements, -region
#   fluentMeshToFoam  the elbow tutorial (2-D TGrid mesh; also with -scale,
#                 -2D, -writeSets, -writeZones) and synthetic meshes
#                 (tests/utilities/make_fluent_mesh.py): hexahedra, prisms,
#                 pyramids, tetrahedra, 2-D quads and triangles, uniform and
#                 mixed face and cell groups, TGrid cell headers, two cell
#                 zones (sets, zones, boundaryAdjacentCellZones), interior
#                 face zones, a zone id above 9 (decimal in the zone
#                 section), faces in no zone and an outlet declared interior
#                 (default_wall), also with sets (none for the unnamed zone)
#
#   fluent3DMeshToFoam  the synthetic 3-D meshes (also with -scale,
#                 -ignoreCellGroups, -ignoreFaceGroups, -cubit) and a
#                 polyhedral mesh written by OpenFOAM's foamMeshToFluent
#                 (polyDualMesh of a block); binary sections and face
#                 trees refused
#   ideasUnvToFoam  synthetic universal files
#                 (tests/utilities/make_unv_mesh.py): hexahedra and prisms,
#                 linear and quadratic tetrahedra, boundary faces given
#                 either way round, skipped rods and unsupported elements,
#                 groups as patches, cellZones and an internal faceZone,
#                 millimetre units (164 with D exponents) and a file
#                 without groups (defaultFaces, no zone files)
#   netgenNeutralToFoam / tetgenToFoam  a box of tetrahedra, half inside
#                 out (tests/utilities/make_tet_mesh.py): empty and unlisted
#                 regions, triangles either way round, a second domain;
#                 TetGen comments, shuffled node ids with attributes,
#                 element attributes, internal triangles in the .face file,
#                 -noFaceFile
#   mshToFoam     the same tetrahedra and the hexahedra of the box in the
#                 Adventure layout (-hex)
#   plot3dToFoam  synthetic grids (tests/utilities/make_plot3d_grid.py):
#                 two curved blocks sharing a face (merged points), one
#                 left-handed, comments and blanking values, -scale,
#                 -singleBlock -noBlank, -2D; collapsed cells refused
#   gambitToFoam  a synthetic neutral file (tests/utilities/make_gambit_mesh.py)
#                 with bricks, wedges, pyramids and tetrahedra, shuffled
#                 elements, an element group, boundary sets with values and
#                 unlisted faces (defaultFaces, empty), -scale; other
#                 element types and 2-D coordinates refused
#   cfx4ToFoam    three glued curved blocks, one left-handed
#                 (tests/utilities/make_cfx4_geo.py): every 2-D patch type,
#                 a repeated patch name, a volume patch, -scale; a patch
#                 range outside its block refused
#   star4ToFoam   the nacaAirfoil PROSTAR mesh (examples/resources/geometry;
#                 -ascii compared; binary meshes give the same checkMesh report)
#                 and a synthetic mesh (tests/utilities/make_star_mesh.py):
#                 prisms, a polyhedron, pyramids and tetrahedra, a solid cell
#                 (-solids), a shell, baffles, a monitoring faceZone, an
#                 empty region; cyclic regions and existing cellTable files
#                 refused
#   vtkUnstructuredToFoam  synthetic legacy VTK grids
#                 (tests/utilities/make_vtk_mesh.py): hexahedra, wedges (one
#                 upside down), pyramids, tetrahedra, skipped vertices,
#                 lines, faces and polyhedra, point/cell data of every kind,
#                 split CELLS blocks; string arrays and repeated points
#                 refused
#   fireToFoam    synthetic AVL/FIRE meshes, ASCII and binary
#                 (tests/utilities/make_fire_mesh.py): prisms, a polyhedron,
#                 shuffled faces, cell/face/node selections with names to
#                 clean, an empty face selection, missed faces, a face of
#                 three cells, -scale, binary output; duplicate patch names
#                 and -check refused
#   foamToFireMesh  byte-compares meshExport*.fpma/.fpmb with OpenFOAM's for
#                 the fireToFoam mesh (cell zones, unsorted internal faces)
#                 and an edited copy (a zone name clashing with a BND_ name,
#                 an empty zone and an empty patch), -scale, with and
#                 without -case; time options and time-directory meshes
#                 refused
#   foamToStarMesh  byte-compares meshExport*.vrt/.cel/.bnd with OpenFOAM's
#                 for the star4ToFoam, nacaAirfoil, fireToFoam and gmsh test
#                 meshes (cell tables, polyhedra, cellZones only, v1912's
#                 pyramid matcher quirk) and an edited STAR mesh
#                 (boundaryRegion types, Default_Boundary_Region in the
#                 middle, solid cells), -noBnd, -scale, with and without
#                 -case; a cellTable without cellTableId and time options
#                 refused
#
#   ansysToFoam   the flange tutorial (-scale 0.001) and synthetic files
#                 (tests/utilities/make_ansys_mesh.py): degenerate 8-node
#                 hexahedra, prisms, pyramids and tetrahedra, gaps in node
#                 and element numbers, unused nodes, named element types
#                 (cellZones, one empty, cells before any TYPE), SFE sets on
#                 the outside, an internal SFE set (faceZone only) and an
#                 empty patch
#   kivaToFoam    the kivaTest tutorial grid and synthetic grids
#                 (tests/utilities/make_kiva_grid.py): every bc kind
#                 (piston, two valves, liner, cylinder head from fv 6, liner
#                 faces moved to the head, symmetryPlane, axis, inflow,
#                 outflow, presin, presout, bc 4 holes), KIVA-3 files,
#                 -zHeadMin, a 2-D wedge opened to 2.5 degrees, and
#                 constant/region0/cellZoning
#   datToFoam     the biconic25-55Run35 tutorial grid (constant/points.tmp
#                 byte for byte), with writePrecision 6, and a 3x3 grid
#                 (one-line list)
#   foamMeshToFluent  the elbow tutorial (after fluentMeshToFoam), the mixed
#                 Gmsh mesh (hexahedra, prisms, pyramids; wall, symmetry,
#                 patch and an empty patch), a graded block with a
#                 symmetryPlane and its polyDualMesh (polyhedra): fluentInterface/<case>.msh byte
#                 for byte
#   boxTurb       the boxTurb16 tutorial (0/U to 1e-12, graphs/0/Ek.xy to
#                 1e-9 of its peak) and a 12x8x10 box of half size with
#                 Ea 3, k0 20, writePrecision 12 and fixedValue walls on
#                 one pair of patches
#   applyBoundaryLayer  the pitzDaily tutorial with a uniform 0/U (whole 0/
#                 tree): -ybl, -Cbl, and an edited copy (uniformFixedValue,
#                 inletOutlet and slip patches, writePrecision 12)
#   engineSwirl   the kivaTest tutorial mesh with swirl entries added, a box
#                 swirled about an oblique off-centre axis (patch types
#                 written back as read, writePrecision 12) and about the x
#                 axis (the other frame); U and the logged Umax
#   wallFunctionTable  SpaldingsLaw in log10(Re) and in Re (a span that v1912
#                 truncates, writePrecision 12, compressed, one-letter
#                 switches) and general (log10 y+ in generalCoeffs; both
#                 columns log10 in the top-level dictionary): the table
#                 from its data entry on, and the header note
#   foamUpgradeCyclics  two old-style cyclics in constant/ and 1/polyMesh,
#                 vol/surface/point fields (values dropped, regex and
#                 already-split entries), writePrecision 8, -latestTime,
#                 -time, -noZero, -dry-run, an existing boundary.old, and a
#                 mesh split earlier with fields still naming the old
#                 patches: every file after its header, backups included
#   setExprFields  a graded box with every operator and function, variables,
#                 $[...] expansion, conditions, created fields, dimension,
#                 two times (pos()'s shared face centres included), -time,
#                 -noZero, -dry-run, and the TJunctionAverage tutorial:
#                 every time directory and the "Set ... cells" log lines
#   setExprBoundaryFields  a 2-D box (short lists, an empty patch) with
#                 every patch function, logical results, variables, $name
#                 and $[...] expansion, comments, replaced and new entries,
#                 two times, -time, -noZero, -dry-run, -backup, and the
#                 TJunctionAverage tutorial plus 25-face lists: every file
#                 after its header and the whole log
#   writeMeshObj  a graded 3-D box, a 2-D box with an empty patch, the box
#                 with its internal points numbered first and its
#                 polyDualMesh, every option, cell and face sets of several
#                 sizes, -constant/-noZero/-latestTime and a case without
#                 time directories: every .obj file byte for byte and the log
#   mapFieldsPar  a graded box onto a uniform one and both ways with its
#                 polyhedral dual (scalar, vector, symmTensor and tensor
#                 fields; fixedValue, inletOutlet, mixed with a refGradient,
#                 fixedGradient, noSlip and constraint patches), existing
#                 fields, -subtract, -fields, nearest/-sourceTime/latestTime
#                 source times, the icoFoam cavity onto a coarser mesh and
#                 pitzDaily after 15 simpleFoam iterations: every target file
#                 to 1e-10 (uniform and nonuniform forms of equal values
#                 match)
#   PDRsetFields  synthetic obstacle sets on a graded PDRblockMesh
#                 (tests/utilities/make_pdr_case.py): overlapping, porous
#                 and partly outside boxes, wall beams, gratings, x/y/z
#                 cylinders crossing boxes, diagonal beams (one made a box),
#                 rectangular patches and louvres, groups with locations,
#                 scale and disabled entries; every PDRsetFieldsDict option,
#                 -time, -dry-run, no obstacles and the simplePipeCage
#                 tutorial: every written file, the log and the VTK
#                 obstacles byte for byte
#
# Must-fail controls: the inside-out Gmsh mesh converted by VelaCFD with
# -keepOrientation against OpenFOAM without it, and the elbow converted by
# VelaCFD with -scale 1.001, the flange with -scale 0.001001, the KIVA box
# with -zHeadMin in VelaCFD only, and the biconic grid with one coordinate
# changed in VelaCFD's copy, and boxTurb16 with Ea 10.001 in VelaCFD's
# copy, and the mixed mesh with one patch turned from wall to patch for
# foamMeshToFluent, pitzDaily with -ybl 0.00501 in VelaCFD only, and
# kivaTest with swirlRPMRatio 2.50001 in VelaCFD's engineGeometry, and
# SpaldingsLaw with kappa 0.4101 in VelaCFD's wallFunctionDict, and
# foamUpgradeCyclics with -noZero in VelaCFD only, and setExprFields with
# a variable 7.0001 instead of 7 in VelaCFD's dictionary, and
# setExprBoundaryFields with pos().y()*2.0001 in VelaCFD's dictionary,
# and writeMeshObj with one point moved by 1e-9 in VelaCFD's mesh, and
# mapFieldsPar from a source with one value changed by 1e-6 in VelaCFD's
# copy, and PDRsetFields with one box moved by 1e-4 in VelaCFD's obstacle
# file must FAIL. PDRsetFields with an unknown obstacle type, a
# non-integer diagonal beam width or a louvre of non-zero thickness must
# fail in both; -legacy, legacyObsSpec, a missing time directory, a mesh in
# a time directory and -parallel must stop VelaCFD. mapFieldsPar -subtract with an empty patch and a source
# patch missing from the target must fail in both. Field
# references, a logical field value and pow() of a dimensioned base must
# fail in both. Refusals: binary Gmsh files,
# point/line elements in Gmsh format 4, binary Fluent sections and
# polyhedral Fluent cells, KIVA wedge faces that do not pair up, SFE labels that are not four characters long
# boxTurb with graphFormat gnuplot, foamMeshToFluent with a
# regionCoupledWall patch, applyBoundaryLayer -writeTurbulenceFields and
# wallDist method Poisson, engineSwirl with unit names in dimensions and
# -region, wallFunctionTable -region, and foamUpgradeCyclics with
# writeFormat binary, a patch matched only by a regular expression or
# -region, and setExprFields with patch values vol() leaves uninitialised,
# rand(), cellSet, correctResultBoundaryFields, the command-line form or
# -region, and setExprBoundaryFields with rand(), a point field, pos() on
# an empty patch, operators grouped by type ("s + v & p"), -backup over an
# existing .backup entry, a regex-only patch entry, writeFormat binary or
# -region, and writeMeshObj with -region or a mesh in a time directory,
# and mapFieldsPar without -consistent, with other mapping methods,
# -sourceRegion, clouds, sphericalTensor fields, a target patch type other
# than the source's, an unmapped patch type or patches that do not cover
# each other must stop VelaCFD with an error. setExprBoundaryFields field
# references and unknown patches must fail in both. Determinism: two
# VelaCFD runs must write identical bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/mesh_conversion_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching groups.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: mesh_conversion_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v gmshToFoam >/dev/null || { echo "OpenFOAM is not sourced (gmshToFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
echo "== OpenFOAM: $(command -v gmshToFoam), work dir: $WORK"

fail=0
selected() {
    { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ $VELA_CASES ]]; } &&
        { [ -z "${VELA_SKIP_CASES:-}" ] || ! [[ "$1" =~ $VELA_SKIP_CASES ]]; }
}

# An empty case: converters only read system/controlDict.
BASE=$WORK/base
rm -rf "${BASE:?}" && mkdir -p "$BASE/system" "$BASE/constant"
cat >"$BASE/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     icoFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  6;
writeCompression off;
timeFormat      general;
timePrecision   6;
EOF

# Runs both converters on copies <name>.of / <name>.vela of the empty case and
# compares constant/. expect = pass | fail. VELA_EXTRA adds VelaCFD-only args,
# VELA_FILE replaces the first argument for VelaCFD only;
# CONV_BASE replaces the empty case.
conv_pair() {  # name expect converter args...
    local name=$1 expect=$2 conv=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "${CONV_BASE:-$BASE}" "$WORK/$name.of"
    cp -r "${CONV_BASE:-$BASE}" "$WORK/$name.vela"
    chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    # shellcheck disable=SC2086
    local vargs=("$@")
    if [ -n "${VELA_FILE:-}" ]; then vargs=("$VELA_FILE" "${@:2}"); fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" "$conv" "${vargs[@]}" ${VELA_EXTRA:-} >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    (cd "$WORK/$name.of" && "$conv" "$@" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; tail -3 "$WORK/$name.of/log.conv"; fail=1; return; }
    local ok=1 res
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of/constant" "$WORK/$name.vela/constant") || ok=0
    if [ "$expect" = pass ]; then
        if [ $ok = 1 ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "$res" | head -5; echo "FAIL $name"; fail=1; fi
    else
        if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    fi
}

# VelaCFD must stop with an "unsupported" error.
refused() {  # name converter args...
    local name=$1 conv=$2
    shift 2
    rm -rf "${WORK:?}/${name:?}.vela" && cp -r "${CONV_BASE:-$BASE}" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.vela"
    if (cd "$WORK/$name.vela" && "$BUILD/vela" "$conv" "$@" >log.conv 2>&1); then
        echo "FAIL $name: vela accepted it"; fail=1
    elif grep -q unsupported "$WORK/$name.vela/log.conv"; then
        echo "ok   $name (refused)"; rm -rf "${WORK:?}/${name:?}.vela"
    else
        echo "FAIL $name: vela failed without a refusal"; tail -3 "$WORK/$name.vela/log.conv"; fail=1
    fi
}

if selected gmshToFoam; then
    G=$WORK/gmsh
    rm -rf "${G:?}" && mkdir -p "$G"
    mk() { python3 "$HERE/make_gmsh_mesh.py" "$G/$1.msh" "${@:2}" >/dev/null; }
    for v in 1 2 4; do
        mk mixed$v $v; mk flip$v $v flip; mk tet$v $v tet flip
        conv_pair gmshToFoam_mixed_v$v pass gmshToFoam "$G/mixed$v.msh"
        conv_pair gmshToFoam_insideOut_v$v pass gmshToFoam "$G/flip$v.msh"
        conv_pair gmshToFoam_tet_v$v pass gmshToFoam "$G/tet$v.msh"
    done
    conv_pair gmshToFoam_keepOrientation pass gmshToFoam -keepOrientation "$G/flip2.msh"
    mk extra2 2 extra
    conv_pair gmshToFoam_pointLineElements pass gmshToFoam "$G/extra2.msh"
    conv_pair gmshToFoam_region pass gmshToFoam -region fluid "$G/mixed4.msh"
    VELA_EXTRA=-keepOrientation conv_pair gmshToFoam_control fail gmshToFoam "$G/flip4.msh"

    sed 's/^2.2 0 8/2.2 1 8/' "$G/mixed2.msh" >"$G/binary.msh"
    refused gmshToFoam_binary gmshToFoam "$G/binary.msh"
    mk extra4 4 extra
    refused gmshToFoam_pointElementsV4 gmshToFoam "$G/extra4.msh"

    D=$WORK/gmsh-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" gmshToFoam "$G/flip4.msh" >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" gmshToFoam "$G/flip4.msh" >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   gmshToFoam_determinism"; else echo "FAIL gmshToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${G:?}" "${D:?}"
fi

if selected fluentMeshToFoam; then
    F=$WORK/fluent
    rm -rf "${F:?}" && mkdir -p "$F"
    TUT=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/incompressible/icoFoam/elbow/elbow.msh" ]; then TUT=$d; break; fi
    done
    if [ -n "$TUT" ]; then
        E=$TUT/incompressible/icoFoam/elbow/elbow.msh
        conv_pair fluentMeshToFoam_elbow pass fluentMeshToFoam "$E"
        conv_pair fluentMeshToFoam_elbowOptions pass fluentMeshToFoam "$E" -scale 0.001 -2D 3 -writeSets -writeZones
        VELA_EXTRA="-scale 1.001" conv_pair fluentMeshToFoam_control fail fluentMeshToFoam "$E"
    else
        echo "FAIL fluentMeshToFoam: elbow tutorial not found"; fail=1
    fi
    fl() { python3 "$HERE/make_fluent_mesh.py" "$F/$1.msh" "${@:2}" >/dev/null; }
    fl hex 3d; fl tet tet mixedFaces; fl mixed 3d mixedFaces mixedCells noSym; fl interiorBoundary 3d interiorBoundary
    fl quad 2d; fl quadMixed 2d mixedCells; fl tgrid 2d tgrid
    for c in hex tet mixed interiorBoundary quad quadMixed tgrid; do
        conv_pair fluentMeshToFoam_$c pass fluentMeshToFoam "$F/$c.msh"
    done
    conv_pair fluentMeshToFoam_hexSetsZones pass fluentMeshToFoam "$F/hex.msh" -writeSets -writeZones
    conv_pair fluentMeshToFoam_mixedSets pass fluentMeshToFoam "$F/mixed.msh" -writeSets
    conv_pair fluentMeshToFoam_quadSetsZones pass fluentMeshToFoam "$F/quadMixed.msh" -writeSets -writeZones -2D 0.05

    sed 's/^(12 (1 /(2012 (1 /' "$F/hex.msh" >"$F/binary.msh"
    refused fluentMeshToFoam_binary fluentMeshToFoam "$F/binary.msh"
    sed '/^(12 (1 /{n;s/^ [0-9]/ 7/}' "$F/hex.msh" >"$F/poly.msh"
    refused fluentMeshToFoam_polyhedra fluentMeshToFoam "$F/poly.msh"

    D=$WORK/fluent-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" fluentMeshToFoam "$F/mixed.msh" -writeSets -writeZones >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" fluentMeshToFoam "$F/mixed.msh" -writeSets -writeZones >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   fluentMeshToFoam_determinism"; else echo "FAIL fluentMeshToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${F:?}" "${D:?}"
fi

if selected fluent3DMeshToFoam; then
    F=$WORK/fluent3d
    rm -rf "${F:?}" && mkdir -p "$F"
    fl() { python3 "$HERE/make_fluent_mesh.py" "$F/$1.msh" "${@:2}" >/dev/null; }
    fl hex 3d; fl tet tet mixedFaces; fl mixed 3d mixedFaces mixedCells noSym; fl interiorBoundary 3d interiorBoundary
    for c in hex tet mixed interiorBoundary; do
        conv_pair fluent3DMeshToFoam_$c pass fluent3DMeshToFoam "$F/$c.msh"
    done
    conv_pair fluent3DMeshToFoam_scale pass fluent3DMeshToFoam "$F/mixed.msh" -scale 0.001
    conv_pair fluent3DMeshToFoam_ignore pass fluent3DMeshToFoam "$F/hex.msh" -ignoreCellGroups '(left)' \
        -ignoreFaceGroups '(baffle-4)'
    conv_pair fluent3DMeshToFoam_cubit pass fluent3DMeshToFoam "$F/hex.msh" -cubit
    VELA_EXTRA="-scale 1.001" conv_pair fluent3DMeshToFoam_control fail fluent3DMeshToFoam "$F/hex.msh"
    # Polyhedra and polygonal faces: the polyDualMesh of a block, written
    # by OpenFOAM's foamMeshToFluent.
    P=$F/dualcase
    cp -r "$BASE" "$P"
    cat >"$P/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 1) (2 0 1) (2 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (5 3 4) simpleGrading (2 1 0.5));
boundary
(
    bottom { type wall; faces ((0 3 2 1)); }
    top { type symmetry; faces ((4 5 6 7)); }
    sides { type patch; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOF
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n' >"$P/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$P/system/fvSolution"
    (cd "$P" && blockMesh >log.blockMesh 2>&1 && polyDualMesh 60 -overwrite >log.polyDualMesh 2>&1 &&
        foamMeshToFluent >log.foamMeshToFluent 2>&1) || { echo "FAIL fluent3DMeshToFoam: dual mesh"; fail=1; }
    conv_pair fluent3DMeshToFoam_polyhedra pass fluent3DMeshToFoam "$P/fluentInterface/dualcase.msh"

    sed 's/^(12 (1 /(2012 (1 /' "$F/hex.msh" >"$F/binary.msh"
    refused fluent3DMeshToFoam_binary fluent3DMeshToFoam "$F/binary.msh"
    printf '(59 (1 2 3 4)\n())\n' | cat "$F/hex.msh" - >"$F/tree.msh"
    refused fluent3DMeshToFoam_hangingNodes fluent3DMeshToFoam "$F/tree.msh"

    D=$WORK/fluent3d-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" fluent3DMeshToFoam "$F/mixed.msh" >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" fluent3DMeshToFoam "$F/mixed.msh" >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   fluent3DMeshToFoam_determinism"; else echo "FAIL fluent3DMeshToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${F:?}" "${D:?}"
fi

if selected ideasUnvToFoam; then
    U=$WORK/unv
    rm -rf "${U:?}" && mkdir -p "$U"
    mu() { python3 "$HERE/make_unv_mesh.py" "$U/$1.unv" "${@:2}" >/dev/null; }
    mu hex hex; mu hexmm hex mm; mu tet tet; mu tetq tet quadratic
    for c in hex hexmm tet tetq; do
        conv_pair ideasUnvToFoam_$c pass ideasUnvToFoam "$U/$c.unv"
    done
    sed 's/1.0000000000000000D+03/1.0010000000000000D+03/' "$U/hexmm.unv" >"$U/hexmmCtl.unv"
    VELA_FILE=$U/hexmmCtl.unv conv_pair ideasUnvToFoam_control fail ideasUnvToFoam "$U/hexmm.unv"
    mu nogroups hex nogroups
    conv_pair ideasUnvToFoam_nogroups pass ideasUnvToFoam "$U/nogroups.unv"
    printf '    -1\n   757\n         1\nfixed\n         7\n    -1\n' | cat "$U/hex.unv" - >"$U/dof.unv"
    refused ideasUnvToFoam_dofSets ideasUnvToFoam "$U/dof.unv"
    D=$WORK/unv-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" ideasUnvToFoam "$U/tetq.unv" >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" ideasUnvToFoam "$U/tetq.unv" >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   ideasUnvToFoam_determinism"; else echo "FAIL ideasUnvToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${U:?}" "${D:?}"
fi

if selected netgenNeutralToFoam; then
    N=$WORK/netgen
    rm -rf "${N:?}" && mkdir -p "$N"
    python3 "$HERE/make_tet_mesh.py" netgen "$N/box.vol"
    conv_pair netgenNeutralToFoam_box pass netgenNeutralToFoam "$N/box.vol"
    awk 'NR == 30 { $1 = $1 + 1e-3 } { print }' "$N/box.vol" >"$N/ctl.vol"
    VELA_FILE=$N/ctl.vol conv_pair netgenNeutralToFoam_control fail netgenNeutralToFoam "$N/box.vol"
    python3 - "$N/box.vol" "$N/dup.vol" <<'PY'
import sys
lines = open(sys.argv[1]).read().splitlines()
f = 1 + int(lines[0]) + 1 + int(lines[1 + int(lines[0])])  # face count line
lines[f] = str(int(lines[f]) + 1)
lines.append(lines[-1])  # the last triangle twice
open(sys.argv[2], 'w').write('\n'.join(lines) + '\n')
PY
    refused netgenNeutralToFoam_duplicateFace netgenNeutralToFoam "$N/dup.vol"
    D=$WORK/netgen-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" netgenNeutralToFoam "$N/box.vol" >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" netgenNeutralToFoam "$N/box.vol" >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   netgenNeutralToFoam_determinism"; else echo "FAIL netgenNeutralToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${N:?}" "${D:?}"
fi

if selected tetgenToFoam; then
    T=$WORK/tetgen
    rm -rf "${T:?}" && mkdir -p "$T"
    python3 "$HERE/make_tet_mesh.py" tetgen "$T/box"
    python3 "$HERE/make_tet_mesh.py" tetgen "$T/inner" internal
    conv_pair tetgenToFoam_box pass tetgenToFoam "$T/box"
    conv_pair tetgenToFoam_internalFaces pass tetgenToFoam "$T/inner"
    conv_pair tetgenToFoam_noFaceFile pass tetgenToFoam "$T/box" -noFaceFile
    cp "$T/box.ele" "$T/ctl.ele" && cp "$T/box.face" "$T/ctl.face"
    awk 'NR == 6 { $2 = $2 + 1e-3 } { print }' "$T/box.node" >"$T/ctl.node"
    VELA_FILE=$T/ctl conv_pair tetgenToFoam_control fail tetgenToFoam "$T/box"
    cp "$T/box.node" "$T/dup.node" && cp "$T/box.ele" "$T/dup.ele"
    { awk 'NR == 1 { $1 = $1 + 1 } { print }' "$T/box.face"; tail -1 "$T/box.face"; } >"$T/dup.face"
    refused tetgenToFoam_duplicateFace tetgenToFoam "$T/dup"
    D=$WORK/tetgen-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" tetgenToFoam "$T/inner" >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" tetgenToFoam "$T/inner" >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   tetgenToFoam_determinism"; else echo "FAIL tetgenToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${T:?}" "${D:?}"
fi

if selected mshToFoam; then
    M=$WORK/adventure
    rm -rf "${M:?}" && mkdir -p "$M"
    python3 "$HERE/make_tet_mesh.py" adventure "$M/tet.msh"
    python3 "$HERE/make_tet_mesh.py" adventure "$M/hex.msh" hex
    conv_pair mshToFoam_tet pass mshToFoam "$M/tet.msh"
    conv_pair mshToFoam_hex pass mshToFoam "$M/hex.msh" -hex
    awk '{ if (NF == 3 && !done) { $3 = $3 + 1e-3; done = 1 } print }' "$M/tet.msh" >"$M/ctl.msh"
    VELA_FILE=$M/ctl.msh conv_pair mshToFoam_control fail mshToFoam "$M/tet.msh"
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${M:?}"
fi

if selected plot3dToFoam; then
    P=$WORK/plot3d
    rm -rf "${P:?}" && mkdir -p "$P"
    mp() { python3 "$HERE/make_plot3d_grid.py" "$P/$1.xyz" "${@:2}"; }
    mp two; mp single single noblank; mp flat 2d; mp collapsed collapsed
    conv_pair plot3dToFoam_twoBlocks pass plot3dToFoam "$P/two.xyz"
    conv_pair plot3dToFoam_scaled pass plot3dToFoam "$P/two.xyz" -scale 0.001
    conv_pair plot3dToFoam_single pass plot3dToFoam "$P/single.xyz" -singleBlock -noBlank
    conv_pair plot3dToFoam_2D pass plot3dToFoam "$P/flat.xyz" -2D 0.05
    VELA_EXTRA="-scale 1.001" conv_pair plot3dToFoam_control fail plot3dToFoam "$P/two.xyz"
    refused plot3dToFoam_collapsed plot3dToFoam "$P/collapsed.xyz"
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${P:?}"
fi

if selected gambitToFoam; then
    B=$WORK/gambit
    rm -rf "${B:?}" && mkdir -p "$B"
    python3 "$HERE/make_gambit_mesh.py" "$B/box.neu"
    conv_pair gambitToFoam_mixed pass gambitToFoam "$B/box.neu"
    conv_pair gambitToFoam_scaled pass gambitToFoam "$B/box.neu" -scale 1000
    VELA_EXTRA="-scale 1.001" conv_pair gambitToFoam_control fail gambitToFoam "$B/box.neu"
    awk '/ELEMENTS\/CELLS/ { e = 1 } e && $2 == 6 { $2 = 3; e = 0 } { print }' "$B/box.neu" >"$B/tri.neu"
    refused gambitToFoam_otherElement gambitToFoam "$B/tri.neu"
    sed 's/^\( *[0-9]*\)\(   *[-0-9.e+]*\)\(   *[-0-9.e+]*\)   *[-0-9.e+]*$/\1\2\3/' "$B/box.neu" >"$B/twoD.neu"
    refused gambitToFoam_2Dcoordinates gambitToFoam "$B/twoD.neu"
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${B:?}"
fi

if selected cfx4ToFoam; then
    X=$WORK/cfx4
    rm -rf "${X:?}" && mkdir -p "$X"
    python3 "$HERE/make_cfx4_geo.py" "$X/blocks.geo"
    conv_pair cfx4ToFoam_blocks pass cfx4ToFoam "$X/blocks.geo"
    conv_pair cfx4ToFoam_scaled pass cfx4ToFoam "$X/blocks.geo" -scale 0.01
    VELA_EXTRA="-scale 1.001" conv_pair cfx4ToFoam_control fail cfx4ToFoam "$X/blocks.geo"
    sed 's/^\(BLKBDY  *b21  *3  *\)1 1 1 2 1 2/\11 1 1 3 1 2/' "$X/blocks.geo" >"$X/range.geo"
    refused cfx4ToFoam_badRange cfx4ToFoam "$X/range.geo"
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${X:?}"
fi

if selected star4ToFoam; then
    S=$WORK/star
    rm -rf "${S:?}" && mkdir -p "$S"
    NACA=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/resources/geometry/nacaAirfoil/nacaAirfoil.vrt.gz" ]; then NACA=$d/resources/geometry/nacaAirfoil; break; fi
    done
    if [ -n "$NACA" ]; then
        for e in vrt cel bnd; do gunzip -c "$NACA/nacaAirfoil.$e.gz" >"$S/nacaAirfoil.$e"; done
        conv_pair star4ToFoam_nacaAirfoil pass star4ToFoam "$S/nacaAirfoil" -ascii
        # Default binary output: checkMesh reports the same on both meshes.
        ck() {  # dir converter...
            rm -rf "$1" && cp -r "$BASE" "$1"
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n' >"$1/system/fvSchemes"
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$1/system/fvSolution"
            (cd "$1" && "${@:2}" "$S/nacaAirfoil" >log.conv 2>&1 && grep -q "^ *format *binary" constant/polyMesh/points &&
                { checkMesh >log.raw 2>&1 || true; } &&
                grep -vE "^(Build|Arch|Exec|Date|Time|PID|I/O|Case|Host|nProcs|.*ExecutionTime|.*ClockTime)" log.raw >log.check)
        }
        if ck "$S/bin.vela" "$BUILD/vela" star4ToFoam && ck "$S/bin.of" star4ToFoam &&
            grep -q "cells: *40000" "$S/bin.of/log.check" && diff -q "$S/bin.of/log.check" "$S/bin.vela/log.check" >/dev/null; then
            echo "ok   star4ToFoam_nacaAirfoil_binary"
        else echo "FAIL star4ToFoam_nacaAirfoil_binary"; fail=1; fi
    else
        echo "FAIL star4ToFoam: nacaAirfoil geometry not found"; fail=1
    fi
    python3 "$HERE/make_star_mesh.py" "$S/box"
    python3 "$HERE/make_star_mesh.py" "$S/cyc" cyclic
    conv_pair star4ToFoam_mixed pass star4ToFoam "$S/box" -ascii
    conv_pair star4ToFoam_solids pass star4ToFoam "$S/box" -ascii -solids
    cp "$S/box.cel" "$S/ctl.cel" && cp "$S/box.bnd" "$S/ctl.bnd"
    awk 'NR == 6 { $2 = $2 + 0.001 } { print }' "$S/box.vrt" >"$S/ctl.vrt"
    VELA_FILE=$S/ctl conv_pair star4ToFoam_control fail star4ToFoam "$S/box" -ascii
    refused star4ToFoam_cyclic star4ToFoam "$S/cyc" -ascii
    rm -rf "$S/old" && cp -r "$BASE" "$S/old" && echo "FoamFile {}" >"$S/old/constant/cellTable"
    CONV_BASE=$S/old refused star4ToFoam_existingCellTable star4ToFoam "$S/box" -ascii
    rm -rf "$S/d1" "$S/d2" && cp -r "$BASE" "$S/d1" && cp -r "$BASE" "$S/d2"
    (cd "$S/d1" && "$BUILD/vela" star4ToFoam "$S/box" >log 2>&1)
    (cd "$S/d2" && "$BUILD/vela" star4ToFoam "$S/box" >log 2>&1)
    if diff -r "$S/d1/constant" "$S/d2/constant" >/dev/null; then echo "ok   star4ToFoam_determinism"; else echo "FAIL star4ToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${S:?}"
fi

if selected vtkUnstructuredToFoam; then
    V=$WORK/vtk
    rm -rf "${V:?}" && mkdir -p "$V"
    for o in default nodata split string degenerate; do python3 "$HERE/make_vtk_mesh.py" "$V/$o.vtk" "$o"; done
    conv_pair vtkUnstructuredToFoam_mixed pass vtkUnstructuredToFoam "$V/default.vtk"
    conv_pair vtkUnstructuredToFoam_nodata pass vtkUnstructuredToFoam "$V/nodata.vtk"
    conv_pair vtkUnstructuredToFoam_split pass vtkUnstructuredToFoam "$V/split.vtk"
    awk '/^POINTS/ { n = NR } n && NR == n + 3 { $2 = $2 + 0.001 } { print }' "$V/default.vtk" >"$V/ctl.vtk"
    VELA_FILE=$V/ctl.vtk conv_pair vtkUnstructuredToFoam_control fail vtkUnstructuredToFoam "$V/default.vtk"
    refused vtkUnstructuredToFoam_stringArray vtkUnstructuredToFoam "$V/string.vtk"
    refused vtkUnstructuredToFoam_repeatedPoints vtkUnstructuredToFoam "$V/degenerate.vtk"
    rm -rf "$V/d1" "$V/d2" && cp -r "$BASE" "$V/d1" && cp -r "$BASE" "$V/d2"
    (cd "$V/d1" && "$BUILD/vela" vtkUnstructuredToFoam "$V/default.vtk" >log 2>&1)
    (cd "$V/d2" && "$BUILD/vela" vtkUnstructuredToFoam "$V/default.vtk" >log 2>&1)
    if diff -r "$V/d1/constant" "$V/d2/constant" >/dev/null; then echo "ok   vtkUnstructuredToFoam_determinism"; else echo "FAIL vtkUnstructuredToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${V:?}"
fi

if selected fireToFoam; then
    F=$WORK/fire
    rm -rf "${F:?}" && mkdir -p "$F"
    python3 "$HERE/make_fire_mesh.py" "$F/m.fpma"
    python3 "$HERE/make_fire_mesh.py" "$F/m.fpmb"
    python3 "$HERE/make_fire_mesh.py" "$F/third.fpma" third
    python3 "$HERE/make_fire_mesh.py" "$F/dup.fpma" duplicate
    conv_pair fireToFoam_ascii pass fireToFoam "$F/m.fpma" -ascii
    conv_pair fireToFoam_binaryInput pass fireToFoam "$F/m.fpmb" -ascii
    conv_pair fireToFoam_binaryOutput pass fireToFoam "$F/m.fpmb"
    conv_pair fireToFoam_scaled pass fireToFoam "$F/m.fpma" -ascii -scale 0.001
    conv_pair fireToFoam_thirdCell pass fireToFoam "$F/third.fpma" -ascii
    VELA_EXTRA="-scale 1.001" conv_pair fireToFoam_control fail fireToFoam "$F/m.fpma" -ascii
    refused fireToFoam_duplicateNames fireToFoam "$F/dup.fpma"
    refused fireToFoam_check fireToFoam "$F/m.fpma" -check
    rm -rf "$F/d1" "$F/d2" && cp -r "$BASE" "$F/d1" && cp -r "$BASE" "$F/d2"
    (cd "$F/d1" && "$BUILD/vela" fireToFoam "$F/m.fpmb" >log 2>&1)
    (cd "$F/d2" && "$BUILD/vela" fireToFoam "$F/m.fpmb" >log 2>&1)
    if diff -r "$F/d1/constant" "$F/d2/constant" >/dev/null; then echo "ok   fireToFoam_determinism"; else echo "FAIL fireToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${F:?}"
fi

if selected foamToFireMesh; then
    E=$WORK/fireExport
    rm -rf "${E:?}" && mkdir -p "$E"
    python3 "$HERE/make_fire_mesh.py" "$E/m.fpma"
    cp -r "$BASE" "$E/c" && (cd "$E/c" && fireToFoam -ascii ../m.fpma >log 2>&1)
    cp -r "$E/c" "$E/edited"
    python3 - "$E/edited/constant/polyMesh" <<'PY2'
import re, sys
d = sys.argv[1]
z = open(d + "/cellZones").read()
z = z.replace("fluidzone", "BND_inlet", 1)
z = re.sub(r"\n\)\s*\n\n// \*+ //\s*$", "\nemptyZone\n{\n    type cellZone;\n    cellLabels List<label> 0();\n}\n)\n", z)
z = re.sub(r"^3\n\(", "4\n(", z, count=1, flags=re.M)
open(d + "/cellZones", "w").write(z)
b = open(d + "/boundary").read()
total = int(re.search(r"__MISSED_FACES__\s*\{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);", b).group(1)) + \
    int(re.search(r"__MISSED_FACES__\s*\{[^}]*startFace\s+(\d+);", b).group(1))
b = b.replace("\n4\n(", "\n5\n(", 1)
b = b.replace("    walls\n", "    nothing\n    {\n        type patch;\n        nFaces 0;\n        startFace %d;\n    }\n    walls\n" % 0, 1)
open(d + "/boundary", "w").write(b)
PY2
    fx() {  # name expect case-dir mode(case|cwd) args...
        local name=$1 expect=$2 cdir=$3 mode=$4
        shift 4
        rm -rf "$E/$name.of" "$E/$name.vela"
        if [ "$mode" = cwd ]; then
            cp -r "$cdir" "$E/$name.of" && cp -r "$cdir" "$E/$name.vela"
            (cd "$E/$name.of" && foamToFireMesh "$@" >log 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
            (cd "$E/$name.vela" && "$BUILD/vela" foamToFireMesh "$@" ${VELA_EXTRA:-} >log 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
        else
            mkdir -p "$E/$name.of" "$E/$name.vela"
            (cd "$E/$name.of" && foamToFireMesh -case "$cdir" "$@" >log 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
            (cd "$E/$name.vela" && "$BUILD/vela" foamToFireMesh -case "$cdir" "$@" ${VELA_EXTRA:-} >log 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
        fi
        local a b ok=1
        a=$(cd "$E/$name.of" && ls meshExport*.fpm? 2>/dev/null)
        b=$(cd "$E/$name.vela" && ls meshExport*.fpm? 2>/dev/null)
        { [ -n "$a" ] && [ "$a" = "$b" ] && cmp -s "$E/$name.of/$a" "$E/$name.vela/$b"; } || ok=0
        if [ "$expect" = pass ]; then
            if [ $ok = 1 ]; then echo "ok   $name"; else echo "FAIL $name ($a vs $b)"; fail=1; fi
        else
            if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
        fi
    }
    fx foamToFireMesh_ascii pass "$E/c" case -ascii
    fx foamToFireMesh_binary pass "$E/c" case
    fx foamToFireMesh_edited pass "$E/edited" case -ascii -scale 2
    fx foamToFireMesh_editedBinary pass "$E/edited" cwd
    VELA_EXTRA="-scale 1.001" fx foamToFireMesh_control fail "$E/c" case -ascii
    CONV_BASE=$E/c refused foamToFireMesh_latestTime foamToFireMesh -latestTime
    cp -r "$E/c" "$E/timeMesh" && mkdir -p "$E/timeMesh/1" && cp -r "$E/c/constant/polyMesh" "$E/timeMesh/1/"
    CONV_BASE=$E/timeMesh refused foamToFireMesh_timeMesh foamToFireMesh
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${E:?}"
fi

if selected foamToStarMesh; then
    X=$WORK/starExport
    rm -rf "${X:?}" && mkdir -p "$X"
    mkc() { rm -rf "${X:?}/$1" && cp -r "$BASE" "$X/$1" && (cd "$X/$1" && "${@:2}" >log 2>&1); }
    python3 "$HERE/make_star_mesh.py" "$X/box"
    python3 "$HERE/make_fire_mesh.py" "$X/m.fpma"
    python3 "$HERE/make_gmsh_mesh.py" "$X/gm.msh" 2 >/dev/null
    mkc star star4ToFoam -ascii "$X/box"
    mkc fire fireToFoam -ascii "$X/m.fpma"
    mkc zones fireToFoam -ascii "$X/m.fpma" && rm "$X/zones/constant/cellTable" "$X/zones/constant/polyMesh/cellTableId"
    mkc gmsh gmshToFoam "$X/gm.msh"
    mkc edited star4ToFoam -ascii -solids "$X/box"
    sed -i 's/^    Default_Boundary_Region$/    rest/; s/^    outl_2$/    Default_Boundary_Region/' "$X/edited/constant/polyMesh/boundary"
    cat >"$X/edited/constant/boundaryRegion" <<'EOF2'
FoamFile { version 2.0; format ascii; class IOMap<dictionary>; object boundaryRegion; }
3
(
1 { Label inle_1; BoundaryType inlet; }
5 { Label wall_3; BoundaryType wall; }
2 { Label rest; }
)
EOF2
    NACA=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/resources/geometry/nacaAirfoil/nacaAirfoil.vrt.gz" ]; then NACA=$d/resources/geometry/nacaAirfoil; break; fi
    done
    if [ -n "$NACA" ]; then
        for e in vrt cel bnd; do gunzip -c "$NACA/nacaAirfoil.$e.gz" >"$X/nacaAirfoil.$e"; done
        mkc naca star4ToFoam "$X/nacaAirfoil"
    fi
    sx() {  # name expect case-dir mode(case|cwd) args...
        local name=$1 expect=$2 cdir=$3 mode=$4
        shift 4
        rm -rf "$X/$name.of" "$X/$name.vela"
        if [ "$mode" = cwd ]; then
            cp -r "$cdir" "$X/$name.of" && cp -r "$cdir" "$X/$name.vela"
            (cd "$X/$name.of" && foamToStarMesh "$@" >log 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
            (cd "$X/$name.vela" && "$BUILD/vela" foamToStarMesh "$@" ${VELA_EXTRA:-} >log 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
        else
            mkdir -p "$X/$name.of" "$X/$name.vela"
            (cd "$X/$name.of" && foamToStarMesh -case "$cdir" "$@" >log 2>&1) || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
            (cd "$X/$name.vela" && "$BUILD/vela" foamToStarMesh -case "$cdir" "$@" ${VELA_EXTRA:-} >log 2>&1) || { echo "FAIL $name: vela failed"; fail=1; return; }
        fi
        local a b ok=1 f
        a=$(cd "$X/$name.of" && ls meshExport*.??? 2>/dev/null | tr '\n' ' ')
        b=$(cd "$X/$name.vela" && ls meshExport*.??? 2>/dev/null | tr '\n' ' ')
        [ -n "$a" ] && [ "$a" = "$b" ] || ok=0
        for f in $a; do cmp -s "$X/$name.of/$f" "$X/$name.vela/$f" || ok=0; done
        if [ "$expect" = pass ]; then
            if [ $ok = 1 ]; then echo "ok   $name"; else echo "FAIL $name ($a vs $b)"; fail=1; fi
        else
            if [ $ok = 0 ]; then echo "ok   $name (must-fail control failed as it should)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
        fi
    }
    sx foamToStarMesh_star pass "$X/star" case
    sx foamToStarMesh_fire pass "$X/fire" case
    sx foamToStarMesh_cellZones pass "$X/zones" case
    sx foamToStarMesh_gmsh pass "$X/gmsh" case
    sx foamToStarMesh_edited pass "$X/edited" cwd
    sx foamToStarMesh_noBnd pass "$X/gmsh" case -noBnd -scale 1
    if [ -n "$NACA" ]; then sx foamToStarMesh_nacaAirfoil pass "$X/naca" case; else echo "FAIL foamToStarMesh: nacaAirfoil geometry not found"; fail=1; fi
    VELA_EXTRA="-scale 1001" sx foamToStarMesh_control fail "$X/gmsh" case
    CONV_BASE=$X/star refused foamToStarMesh_latestTime foamToStarMesh -latestTime
    cp -r "$X/fire" "$X/noIds" && rm "$X/noIds/constant/polyMesh/cellTableId"
    CONV_BASE=$X/noIds refused foamToStarMesh_cellTableWithoutIds foamToStarMesh
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${X:?}"
fi

if selected ansysToFoam; then
    A=$WORK/ansys
    rm -rf "${A:?}" && mkdir -p "$A"
    FL=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/basic/laplacianFoam/flange/flange.ans" ]; then FL=$d/basic/laplacianFoam/flange/flange.ans; break; fi
    done
    if [ -n "$FL" ]; then
        conv_pair ansysToFoam_flange pass ansysToFoam "$FL" -scale 0.001
        VELA_EXTRA="-scale 0.001001" conv_pair ansysToFoam_control fail ansysToFoam "$FL" -scale 0.001
    else
        echo "FAIL ansysToFoam: flange tutorial not found"; fail=1
    fi
    python3 "$HERE/make_ansys_mesh.py" "$A/mixed.ans" >/dev/null
    python3 "$HERE/make_ansys_mesh.py" "$A/tet.ans" tet >/dev/null
    conv_pair ansysToFoam_mixed pass ansysToFoam "$A/mixed.ans"
    conv_pair ansysToFoam_tet pass ansysToFoam "$A/tet.ans" -scale 2
    sed '0,/PRES/s/PRES/PRESS/' "$A/mixed.ans" >"$A/label5.ans"
    refused ansysToFoam_sfeLabel ansysToFoam "$A/label5.ans"
    D=$WORK/ansys-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$BASE" "$D/a" && cp -r "$BASE" "$D/b"
    (cd "$D/a" && "$BUILD/vela" ansysToFoam "$A/mixed.ans" >log 2>&1)
    (cd "$D/b" && "$BUILD/vela" ansysToFoam "$A/mixed.ans" >log 2>&1)
    if diff -r "$D/a/constant" "$D/b/constant" >/dev/null; then echo "ok   ansysToFoam_determinism"; else echo "FAIL ansysToFoam_determinism"; fail=1; fi
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${A:?}" "${D:?}"
fi

if selected kivaToFoam; then
    K=$WORK/kiva
    rm -rf "${K:?}" && mkdir -p "$K"
    kv() {  # name grid generator-args...
        mkdir -p "$K/$1" && cp -r "$BASE/system" "$BASE/constant" "$K/$1/"
        python3 "$HERE/make_kiva_grid.py" "$K/$1/otape17" "${@:2}" >/dev/null
    }
    KT=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/combustion/XiEngineFoam/kivaTest/otape17" ]; then KT=$d/combustion/XiEngineFoam/kivaTest; break; fi
    done
    if [ -n "$KT" ]; then
        CONV_BASE=$KT conv_pair kivaToFoam_kivaTest pass kivaToFoam -file otape17
    else
        echo "FAIL kivaToFoam: kivaTest tutorial not found"; fail=1
    fi
    kv box box; kv kiva3 box kiva3; kv wedge wedge; kv cyclic wedge cyclic
    CONV_BASE=$K/box conv_pair kivaToFoam_box pass kivaToFoam
    CONV_BASE=$K/box conv_pair kivaToFoam_zHeadMin pass kivaToFoam -zHeadMin 0.0145
    CONV_BASE=$K/kiva3 conv_pair kivaToFoam_kiva3 pass kivaToFoam -version kiva3
    CONV_BASE=$K/wedge conv_pair kivaToFoam_wedge pass kivaToFoam
    # The placeholder file keeps CI's OpenFOAM result cache (keyed on the
    # case's files, so blind to an empty directory) from replaying the
    # kivaToFoam_box run, which wrote no cellZoning.
    mkdir -p "$K/box/constant/region0" && echo keep >"$K/box/constant/region0/placeholder"
    CONV_BASE=$K/box conv_pair kivaToFoam_cellZoning pass kivaToFoam
    rm -r "${K:?}/box/constant/region0"
    CONV_BASE=$K/box VELA_EXTRA="-zHeadMin 0.0145" conv_pair kivaToFoam_control fail kivaToFoam
    CONV_BASE=$K/cyclic refused kivaToFoam_cyclic kivaToFoam
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${K:?}"
fi

# Runs both datToFoam on copies of <dir> and compares constant/points.tmp
# byte for byte. VELA_SED edits VelaCFD's copy of <file>.
dat_pair() {  # name dir expect file
    local name=$1 dir=$2 expect=$3 file=$4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/$file"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" datToFoam "$file" >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    (cd "$WORK/$name.of" && datToFoam "$file" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    if cmp -s "$WORK/$name.of/constant/points.tmp" "$WORK/$name.vela/constant/points.tmp"; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "FAIL $name: points.tmp differs"; fail=1; fi
    fi
}

if selected datToFoam; then
    B=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/compressible/rhoCentralFoam/biconic25-55Run35/grid256.dat" ]; then B=$d/compressible/rhoCentralFoam/biconic25-55Run35; break; fi
    done
    if [ -n "$B" ]; then
        T=$WORK/dat
        rm -rf "${T:?}" && mkdir -p "$T" && cp -r "$B" "$T/biconic" && chmod -R u+w "$T/biconic"
        dat_pair datToFoam_biconic "$T/biconic" pass grid256.dat
        cp -r "$T/biconic" "$T/prec6" && sed -i 's/^writePrecision .*/writePrecision  6;/' "$T/prec6/system/controlDict"
        dat_pair datToFoam_precision6 "$T/prec6" pass grid256.dat
        VELA_SED='200s/^   0\./   1./' dat_pair datToFoam_control "$T/biconic" fail grid256.dat
        mkdir -p "$T/small/constant" && cp -r "$T/biconic/system" "$T/small/"
        printf ' variables = x y\n zone t="zone one", i=  3  j=  3  f=block\n 0 1 2 0 1 2 0 1 2\n 0 0 0 1 1 1 2 2 2\n' >"$T/small/s.dat"
        dat_pair datToFoam_small "$T/small" pass s.dat
        [ -n "${VELA_KEEP:-}" ] || rm -rf "${T:?}"
    else
        echo "FAIL datToFoam: biconic25-55Run35 tutorial not found"; fail=1
    fi
fi

# Runs OpenFOAM's blockMesh + boxTurb on <dir> (once, into <dir>.of) and
# vela boxTurb on a copy with the same mesh, then compares 0/U and the
# energy spectrum. VELA_SED edits VelaCFD's constant/boxTurbDict.
box_pair() {  # name dir expect
    local name=$1 dir=$2 expect=$3 ok=1
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && chmod -R u+w "$WORK/$name.of"
    (cd "$WORK/$name.of" && blockMesh >log.blockMesh 2>&1) || {
        echo "FAIL $name: OpenFOAM blockMesh failed"; fail=1; return; }
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/constant/boxTurbDict"; fi
    (cd "$WORK/$name.of" && boxTurb >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" boxTurb >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    python3 "$HERE/compare_set_fields.py" "$WORK/$name.vela/0" "$WORK/$name.of/0" U >"$WORK/$name.vela/compare.txt" || ok=0
    python3 - "$WORK/$name.vela" "$WORK/$name.of" >>"$WORK/$name.vela/compare.txt" <<'PY' || ok=0
import re, sys
v, c = sys.argv[1:]
A = [list(map(float, l.split())) for l in open(f"{v}/graphs/0/Ek.xy")]
B = [list(map(float, l.split())) for l in open(f"{c}/graphs/0/Ek.xy")]
ref = max(abs(r[1]) for r in B)
err = max(max(abs(p[0] - q[0]), abs(p[1] - q[1])) for p, q in zip(A, B)) / ref if len(A) == len(B) else 1
k = [re.findall(r"^k\(0\) = (\S+)$", open(f).read(), re.M) for f in (f"{v}/log.conv", f"{c}/log.conv")]
print(f"  Ek.xy: {len(A)} points, rel {err:.2e}; k(0) {k[0]} vs {k[1]}")
sys.exit(0 if err <= 1e-9 and k[0] == k[1] and k[0] else 1)
PY
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "FAIL $name: results differ"; cat "$WORK/$name.vela/compare.txt"; fail=1; fi
    fi
}

# Runs both foamMeshToFluent on copies of <dir> (a case with a mesh) and
# compares fluentInterface/<name>.msh. VELA_SED edits VelaCFD's boundary file.
fmf_pair() {  # name dir expect
    local name=$1 dir=$2 expect=$3
    rm -rf "${WORK:?}/fmf-of/${name:?}" "${WORK:?}/fmf-vela/${name:?}"
    mkdir -p "$WORK/fmf-of" "$WORK/fmf-vela"
    cp -r "$dir" "$WORK/fmf-of/$name" && cp -r "$dir" "$WORK/fmf-vela/$name" && chmod -R u+w "$WORK/fmf-of/$name" "$WORK/fmf-vela/$name"
    rm -rf "$WORK/fmf-of/$name/fluentInterface" "$WORK/fmf-vela/$name/fluentInterface"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/fmf-vela/$name/constant/polyMesh/boundary"; fi
    (cd "$WORK/fmf-vela/$name" && "$BUILD/vela" foamMeshToFluent >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/fmf-vela/$name/log.conv"; fail=1; return; }
    (cd "$WORK/fmf-of/$name" && foamMeshToFluent >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    if cmp -s "$WORK/fmf-of/$name/fluentInterface/$name.msh" "$WORK/fmf-vela/$name/fluentInterface/$name.msh"; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/fmf-of/${name:?}" "${WORK:?}/fmf-vela/${name:?}"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "FAIL $name: $name.msh differs"; fail=1; fi
    fi
}

if selected foamMeshToFluent; then
    F=$WORK/fmf-src
    rm -rf "${F:?}" && mkdir -p "$F"
    E=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/incompressible/icoFoam/elbow/elbow.msh" ]; then E=$d/incompressible/icoFoam/elbow; break; fi
    done
    if [ -n "$E" ]; then
        cp -r "$E" "$F/elbow" && chmod -R u+w "$F/elbow"
        (cd "$F/elbow" && fluentMeshToFoam elbow.msh >log.fluentMeshToFoam 2>&1) || { echo "FAIL foamMeshToFluent: elbow conversion"; fail=1; }
        fmf_pair elbow "$F/elbow" pass
    else
        echo "FAIL foamMeshToFluent: elbow tutorial not found"; fail=1
    fi
    cp -r "$BASE" "$F/mixed"
    python3 "$HERE/make_gmsh_mesh.py" "$F/mixed/m.msh" 2 >/dev/null
    (cd "$F/mixed" && gmshToFoam m.msh >log.gmshToFoam 2>&1) || { echo "FAIL foamMeshToFluent: gmshToFoam"; fail=1; }
    python3 - "$F/mixed/constant/polyMesh/boundary" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
for name, t in (("walls", "wall"), ("inlet", "symmetry"), ("defaultFaces", "empty")):
    s = re.sub(r"(\n\s*%s\s*\{\s*type\s+)\w+;" % name, r"\g<1>%s;" % t, s)
open(p, "w").write(s)
PY
    fmf_pair mixed "$F/mixed" pass
    # A box with a symmetryPlane, a wall and plain patches.
    cp -r "$BASE" "$F/box"
    cat >"$F/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 1) (2 0 1) (2 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (5 3 2) simpleGrading (2 1 0.5));
boundary
(
    sym { type symmetryPlane; faces ((0 3 2 1)); }
    top { type wall; faces ((4 5 6 7)); }
    sides { type patch; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOF
    (cd "$F/box" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL foamMeshToFluent: blockMesh"; fail=1; }
    fmf_pair box "$F/box" pass
    # The dual of the box: polyhedra next to the boundary. (The dual of the
    # mixed mesh aborts OpenFOAM's cell shape matcher.)
    cp -r "$F/box" "$F/dual"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n' >"$F/dual/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$F/dual/system/fvSolution"
    (cd "$F/dual" &&
        polyDualMesh 60 -overwrite >log.polyDualMesh 2>&1) || { echo "FAIL foamMeshToFluent: polyDualMesh"; fail=1; }
    fmf_pair dual "$F/dual" pass
    VELA_SED='0,/type            wall;/s//type            patch;/' fmf_pair mixed "$F/mixed" fail
    D=$WORK/fmf-det
    rm -rf "${D:?}" && mkdir -p "$D" && cp -r "$F/dual" "$D/a" && cp -r "$F/dual" "$D/b"
    (cd "$D/a" && "$BUILD/vela" foamMeshToFluent >/dev/null 2>&1) && (cd "$D/b" && "$BUILD/vela" foamMeshToFluent >/dev/null 2>&1) &&
        cmp -s "$D/a/fluentInterface/a.msh" "$D/b/fluentInterface/b.msh" &&
        echo "ok   foamMeshToFluent_determinism" || { echo "FAIL foamMeshToFluent_determinism"; fail=1; }
    cp -r "$F/mixed" "$F/rc" && sed -i '0,/type            wall;/s//type            regionCoupledWall;/' "$F/rc/constant/polyMesh/boundary"
    CONV_BASE=$F/rc refused foamMeshToFluent_regionCoupledWall foamMeshToFluent
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${F:?}" "${D:?}"
fi

if selected boxTurb; then
    B=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/DNS/dnsFoam/boxTurb16/constant/boxTurbDict" ]; then B=$d/DNS/dnsFoam/boxTurb16; break; fi
    done
    if [ -n "$B" ]; then
        T=$WORK/box
        rm -rf "${T:?}" && mkdir -p "$T" && cp -r "$B" "$T/box16" && chmod -R u+w "$T/box16"
        box_pair boxTurb_box16 "$T/box16" pass
        VELA_SED='s/^Ea .*/Ea 10.001;/' box_pair boxTurb_control "$T/box16" fail
        cp -r "$T/box16" "$T/walls"
        python3 - "$T/walls" <<'PY'
import re, sys
d = sys.argv[1]
p = f"{d}/system/blockMeshDict"; s = open(p).read()
s = s.replace("(16 16 16)", "(12 8 10)").replace("scale   1;", "scale   0.5;")
s = re.sub(r"(patch0_half[01]\s*\{\s*)type cyclic;\s*neighbourPatch \w+;", r"\1type wall;", s)
open(p, "w").write(s)
p = f"{d}/0/U"; s = open(p).read()
s = re.sub(r"internalField[^;]*;", "internalField   uniform (0 0 0);", s, flags=re.S)
s = s.replace("patch0_half0\n    {\n        type            cyclic;",
              "patch0_half0\n    {\n        type            fixedValue;\n        value           uniform (1 0 0);")
s = s.replace("patch0_half1\n    {\n        type            cyclic;",
              "patch0_half1\n    {\n        type            fixedValue;\n        value           uniform (0 0.5 0);")
open(p, "w").write(s)
p = f"{d}/constant/boxTurbDict"; s = open(p).read()
s = re.sub(r"\nEa .*", "\nEa 3;", s); s = re.sub(r"\nk0 .*", "\nk0 20;", s)
open(p, "w").write(s)
p = f"{d}/system/controlDict"; s = open(p).read()
open(p, "w").write(re.sub(r"\nwritePrecision .*", "\nwritePrecision  12;", s))
PY
        grep -q fixedValue "$T/walls/0/U" && grep -q "type wall" "$T/walls/system/blockMeshDict" ||
            { echo "FAIL boxTurb_walls: case edit did not apply"; fail=1; }
        box_pair boxTurb_walls "$T/walls" pass
        # Determinism: two VelaCFD runs on the tutorial write the same bytes.
        rm -rf "$T/d1" && cp -r "$T/box16" "$T/d1" && (cd "$T/d1" && blockMesh >/dev/null 2>&1)
        cp -r "$T/d1" "$T/d2"
        (cd "$T/d1" && "$BUILD/vela" boxTurb >/dev/null 2>&1) && (cd "$T/d2" && "$BUILD/vela" boxTurb >/dev/null 2>&1) &&
            cmp -s "$T/d1/0/U" "$T/d2/0/U" && cmp -s "$T/d1/graphs/0/Ek.xy" "$T/d2/graphs/0/Ek.xy" &&
            echo "ok   boxTurb_determinism" || { echo "FAIL boxTurb_determinism"; fail=1; }
        rm -rf "$T/gp" && cp -r "$T/d1" "$T/gp" && sed -i 's/^graphFormat .*/graphFormat gnuplot;/' "$T/gp/system/controlDict"
        CONV_BASE=$T/gp refused boxTurb_gnuplot boxTurb
        [ -n "${VELA_KEEP:-}" ] || rm -rf "${T:?}"
    else
        echo "FAIL boxTurb: boxTurb16 tutorial not found"; fail=1
    fi
fi

# Runs OpenFOAM's and VelaCFD's applyBoundaryLayer on copies of <dir> (a
# case with a mesh) and compares the whole 0/ tree and the logged
# thickness. VELA_ARGS replaces
# VelaCFD's arguments (for the must-fail control).
abl_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3 res ok=1
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    (cd "$WORK/$name.of" && applyBoundaryLayer "$@" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local -a vargs=("$@")
    if [ -n "${VELA_ARGS:-}" ]; then read -r -a vargs <<<"$VELA_ARGS"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" applyBoundaryLayer "${vargs[@]}" >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of/0" "$WORK/$name.vela/0") || ok=0
    [ "$(grep 'of thickness' "$WORK/$name.of/log.conv")" = "$(grep 'of thickness' "$WORK/$name.vela/log.conv")" ] || { ok=0; res="logged thickness differs"; }
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "$res" | head -5; echo "FAIL $name: 0/ differs"; fail=1; fi
    fi
}

if selected applyBoundaryLayer; then
    P=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/incompressible/simpleFoam/pitzDaily/system/blockMeshDict" ]; then P=$d/incompressible/simpleFoam/pitzDaily; break; fi
    done
    if [ -n "$P" ]; then
        T=$WORK/abl
        rm -rf "${T:?}" && mkdir -p "$T" && cp -r "$P" "$T/pd" && chmod -R u+w "$T/pd"
        (cd "$T/pd" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL applyBoundaryLayer: blockMesh"; fail=1; }
        sed -i 's/^internalField .*/internalField   uniform (10 0.5 0);/' "$T/pd/0/U"
        abl_pair applyBoundaryLayer_ybl "$T/pd" pass -ybl 0.005
        abl_pair applyBoundaryLayer_Cbl "$T/pd" pass -Cbl 0.8
        VELA_ARGS="-ybl 0.00501" abl_pair applyBoundaryLayer_control "$T/pd" fail -ybl 0.005
        cp -r "$T/pd" "$T/pe"
        python3 - "$T/pe" <<'PY'
import re, sys
d = sys.argv[1]
p = f"{d}/0/U"; s = open(p).read()
s = re.sub(r"(\n    inlet\n    \{\n)[^}]*\}", r"\1        type            uniformFixedValue;\n        uniformValue    constant (10 0 0);\n    }", s)
s = re.sub(r"(\n    outlet\n    \{\n)[^}]*\}", r"\1        type            inletOutlet;\n        inletValue      uniform (0 0 0);\n    }", s)
s = re.sub(r"(\n    upperWall\n    \{\n)[^}]*\}", r"\1        type            slip;\n    }", s)
open(p, "w").write(s)
p = f"{d}/system/controlDict"; s = open(p).read()
open(p, "w").write(re.sub(r"\nwritePrecision .*", "\nwritePrecision  12;", s))
PY
        grep -q uniformFixedValue "$T/pe/0/U" && grep -q inletOutlet "$T/pe/0/U" && grep -q "type            slip" "$T/pe/0/U" ||
            { echo "FAIL applyBoundaryLayer_edited: case edit did not apply"; fail=1; }
        abl_pair applyBoundaryLayer_edited "$T/pe" pass -Cbl 0.5
        # Determinism: two VelaCFD runs write the same bytes.
        rm -rf "${T:?}/d1" "${T:?}/d2" && cp -r "$T/pe" "$T/d1" && cp -r "$T/pe" "$T/d2"
        (cd "$T/d1" && "$BUILD/vela" applyBoundaryLayer -Cbl 0.5 >/dev/null 2>&1) && (cd "$T/d2" && "$BUILD/vela" applyBoundaryLayer -Cbl 0.5 >/dev/null 2>&1) &&
            cmp -s "$T/d1/0/U" "$T/d2/0/U" && ! cmp -s "$T/d1/0/U" "$T/pe/0/U" &&
            echo "ok   applyBoundaryLayer_determinism" || { echo "FAIL applyBoundaryLayer_determinism"; fail=1; }
        CONV_BASE=$T/pd refused applyBoundaryLayer_writeTurbulenceFields applyBoundaryLayer -ybl 0.005 -writeTurbulenceFields
        rm -rf "${T:?}/poisson" && cp -r "$T/pd" "$T/poisson" && sed -i 's/method meshWave;/method Poisson;/' "$T/poisson/system/fvSchemes"
        CONV_BASE=$T/poisson refused applyBoundaryLayer_Poisson applyBoundaryLayer -ybl 0.005
        [ -n "${VELA_KEEP:-}" ] || rm -rf "${T:?}"
    else
        echo "FAIL applyBoundaryLayer: pitzDaily tutorial not found"; fail=1
    fi
fi

# Runs OpenFOAM's and VelaCFD's engineSwirl on copies of <dir> and compares
# the start-time U. VELA_SED edits VelaCFD's constant/engineGeometry.
swirl_pair() {  # name dir time expect
    local name=$1 dir=$2 time=$3 expect=$4 res ok=1
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/constant/engineGeometry"; fi
    (cd "$WORK/$name.of" && engineSwirl >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" engineSwirl >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of/$time" "$WORK/$name.vela/$time") || ok=0
    [ "$(grep '^Umax' "$WORK/$name.of/log.conv")" = "$(grep '^Umax' "$WORK/$name.vela/log.conv")" ] || { ok=0; res="Umax differs"; }
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "$res" | head -5; echo "FAIL $name: U differs"; fail=1; fi
    fi
}

if selected engineSwirl; then
    S=$WORK/swirl
    rm -rf "${S:?}" && mkdir -p "$S"
    K=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/combustion/XiEngineFoam/kivaTest/otape17" ]; then K=$d/combustion/XiEngineFoam/kivaTest; break; fi
    done
    if [ -n "$K" ]; then
        cp -r "$K" "$S/kiva" && chmod -R u+w "$S/kiva"
        (cd "$S/kiva" && kivaToFoam -file otape17 >log.kivaToFoam 2>&1) || { echo "FAIL engineSwirl: kivaToFoam"; fail=1; }
        printf 'swirlAxis (0 0 1);\nswirlCenter (0 0 0);\nswirlRPMRatio swirlRPMRatio [0 0 0 0 0 0 0] 2.5;\nswirlProfile swirlProfile [0 0 0 0 0 0 0] 2.5;\n' >>"$S/kiva/constant/engineGeometry"
        swirl_pair engineSwirl_kivaTest "$S/kiva" -180 pass
        VELA_SED='s/^swirlRPMRatio .*/swirlRPMRatio 2.50001;/' swirl_pair engineSwirl_control "$S/kiva" -180 fail
    else
        echo "FAIL engineSwirl: kivaTest tutorial not found"; fail=1
    fi
    # A box about an oblique axis off the origin (only some cells inside the
    # bore), patch types written back as read, writePrecision 12.
    cp -r "$BASE" "$S/box" && mkdir -p "$S/box/0"
    sed -i 's/^writePrecision .*/writePrecision  12;/' "$S/box/system/controlDict"
    cat >"$S/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((-1 -1 0) (1 -1 0) (1 1 0) (-1 1 0) (-1 -1 1) (1 -1 1) (1 1 1) (-1 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (9 8 5) simpleGrading (1 2 1));
boundary
(
    head { type wall; faces ((4 5 6 7)); }
    piston { type wall; faces ((0 3 2 1)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    sides { type patch; faces ((0 1 5 4) (3 7 6 2)); }
);
EOF
    cat >"$S/box/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0.5 -0.25 1);
boundaryField
{
    head { type noSlip; }
    piston { type movingWallVelocity; value uniform (0 0 0); }
    inlet { type uniformFixedValue; uniformValue constant (2 0 0); }
    outlet { type inletOutlet; inletValue uniform (0 0 0); }
    sides { type zeroGradient; }
}
EOF
    cat >"$S/box/constant/engineGeometry" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object engineGeometry; }
bore            bore [0 1 0 0 0 0 0] 1.7;
rpm             [0 0 -1 0 0 0 0] 2000;
swirlAxis       (1 2 3);
swirlCenter     (0.1 -0.2 0.3);
swirlRPMRatio   3.1;
swirlProfile    swirlProfile 1.8;
EOF
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n' >"$S/box/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$S/box/system/fvSolution"
    (cd "$S/box" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL engineSwirl: blockMesh"; fail=1; }
    swirl_pair engineSwirl_box "$S/box" 0 pass
    # Axis along x: the other frame.
    cp -r "$S/box" "$S/xaxis" && sed -i 's/^swirlAxis .*/swirlAxis (2 0 0);/' "$S/xaxis/constant/engineGeometry"
    swirl_pair engineSwirl_xAxis "$S/xaxis" 0 pass
    rm -rf "${S:?}/d1" "${S:?}/d2" && cp -r "$S/box" "$S/d1" && cp -r "$S/box" "$S/d2"
    (cd "$S/d1" && "$BUILD/vela" engineSwirl >/dev/null 2>&1) && (cd "$S/d2" && "$BUILD/vela" engineSwirl >/dev/null 2>&1) &&
        cmp -s "$S/d1/0/U" "$S/d2/0/U" && ! cmp -s "$S/d1/0/U" "$S/box/0/U" &&
        echo "ok   engineSwirl_determinism" || { echo "FAIL engineSwirl_determinism"; fail=1; }
    cp -r "$S/box" "$S/units" && sed -i 's/^bore .*/bore [mm] 1700;/' "$S/units/constant/engineGeometry"
    CONV_BASE=$S/units refused engineSwirl_unitNames engineSwirl
    CONV_BASE=$S/box refused engineSwirl_region engineSwirl -region other
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${S:?}"
fi

# Runs OpenFOAM's and VelaCFD's wallFunctionTable on copies of <dir> and
# compares the written table (<table>, maybe gzipped) from its data entry on,
# plus the header note. VELA_SED edits VelaCFD's constant/wallFunctionDict.
wft_pair() {  # name dir table expect
    local name=$1 dir=$2 table=$3 expect=$4 ok=1 a b
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/constant/wallFunctionDict"; fi
    (cd "$WORK/$name.of" && wallFunctionTable >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" wallFunctionTable >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    for side in of vela; do
        f=$WORK/$name.$side/constant/$table
        if [ -f "$f.gz" ]; then gzip -dc "$f.gz" >"$f.txt"; elif [ -f "$f" ]; then cp "$f" "$f.txt"; else : >"$f.txt"; fi
    done
    a=$WORK/$name.of/constant/$table.txt b=$WORK/$name.vela/constant/$table.txt
    [ -s "$a" ] && cmp -s <(sed -n '/^data/,$p' "$a") <(sed -n '/^data/,$p' "$b") &&
        [ "$(grep ' note ' "$a")" = "$(grep ' note ' "$b")" ] || ok=0
    [ -f "$WORK/$name.of/constant/$table.gz" ] && [ -f "$WORK/$name.vela/constant/$table.gz" ] ||
        { [ ! -f "$WORK/$name.of/constant/$table.gz" ] && [ ! -f "$WORK/$name.vela/constant/$table.gz" ]; } || ok=0
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else diff <(sed -n '/^data/,$p' "$a") <(sed -n '/^data/,$p' "$b") | head -5; echo "FAIL $name: table differs"; fail=1; fi
    fi
}

if selected wallFunctionTable; then
    W=$WORK/wft
    rm -rf "${W:?}" && mkdir -p "$W"
    # OpenFOAM reads a mesh it does not use: a single cell.
    cp -r "$BASE" "$W/base"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n' >"$W/base/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$W/base/system/fvSolution"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\nvertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));\nblocks (hex (0 1 2 3 4 5 6 7) (1 1 1) simpleGrading (1 1 1));\nboundary ();\n' >"$W/base/system/blockMeshDict"
    (cd "$W/base" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL wallFunctionTable: blockMesh"; fail=1; }
    wdict() {  # case body
        cp -r "$W/base" "$W/$1"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object wallFunctionDict; }\n%s\n' "$2" >"$W/$1/constant/wallFunctionDict"
    }
    # SpaldingsLaw in log10(Re), the usual table.
    wdict spalding 'invertedTableName uPlusWallFunctionData; x0 -3; xMax 7; dx 0.2; log10 yes; bound no;
tabulatedWallFunction SpaldingsLaw; SpaldingsLawCoeffs { kappa 0.41; E 9.8; }'
    wft_pair wallFunctionTable_spalding "$W/spalding" uPlusWallFunctionData pass
    VELA_SED='s/kappa 0.41;/kappa 0.4101;/' wft_pair wallFunctionTable_control "$W/spalding" uPlusWallFunctionData fail
    # SpaldingsLaw in Re (a non-integer span, truncated as v1912 does),
    # writePrecision 12, compressed, single-letter switches.
    wdict linear 'invertedTableName table1; x0 1; xMax 2500.7; dx 37.5; log10 n; bound y;
tabulatedWallFunction SpaldingsLaw; SpaldingsLawCoeffs { kappa 0.4; E 9; }'
    sed -i 's/^writePrecision .*/writePrecision  12;/; s/^writeCompression .*/writeCompression on;/' "$W/linear/system/controlDict"
    wft_pair wallFunctionTable_linearRe "$W/linear" table1 pass
    # general: log10 y+ input, coefficients in generalCoeffs, bound on.
    wdict general 'invertedTableName myTable; x0 0.5; xMax 2.9; dx 0.3; bound on;
tabulatedWallFunction general;
generalCoeffs { interpType linear; log10YPlus true; log10UPlus false; inputTable ((-1 0.1) (0 1) (1 8) (2 15) (3 22)); }'
    sed -i 's/^writePrecision .*/writePrecision  12;/' "$W/general/system/controlDict"
    wft_pair wallFunctionTable_general "$W/general" myTable pass
    # general in log10(Re) with both columns as log10 and the coefficients
    # in the top-level dictionary (no generalCoeffs).
    wdict generalLog 'invertedTableName t2; x0 -1; xMax 4; dx 0.25; log10 1; interpType linear; log10YPlus on;
log10UPlus yes; tabulatedWallFunction general; inputTable 4((-2 -2) (0 0.5) (1.5 1.1) (3 1.4));'
    wft_pair wallFunctionTable_generalLog10 "$W/generalLog" t2 pass
    rm -rf "${W:?}/d1" "${W:?}/d2" && cp -r "$W/spalding" "$W/d1" && cp -r "$W/spalding" "$W/d2"
    (cd "$W/d1" && "$BUILD/vela" wallFunctionTable >/dev/null 2>&1) && (cd "$W/d2" && "$BUILD/vela" wallFunctionTable >/dev/null 2>&1) &&
        cmp -s "$W/d1/constant/uPlusWallFunctionData" "$W/d2/constant/uPlusWallFunctionData" &&
        echo "ok   wallFunctionTable_determinism" || { echo "FAIL wallFunctionTable_determinism"; fail=1; }
    CONV_BASE=$W/spalding refused wallFunctionTable_region wallFunctionTable -region other
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${W:?}"
fi

# Runs OpenFOAM's and VelaCFD's foamUpgradeCyclics on copies of <dir> (with
# the given options) and compares every file of both trees after the header
# divider (backups included); the file lists must agree too.
fuc_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3 ok=1 res
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    (cd "$WORK/$name.of" && foamUpgradeCyclics "$@" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local -a vargs=("$@")
    if [ -n "${VELA_ARGS:-}" ]; then read -r -a vargs <<<"$VELA_ARGS"; fi
    (cd "$WORK/$name.vela" && "$BUILD/vela" foamUpgradeCyclics "${vargs[@]}" >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    res=$(python3 - "$WORK/$name.of" "$WORK/$name.vela" <<'PY'
import os, sys
a, b = sys.argv[1:]
def files(root):
    out = set()
    for d, _, fs in os.walk(root):
        for f in fs:
            if not f.startswith("log."):
                out.add(os.path.relpath(os.path.join(d, f), root))
    return out
def body(p):
    s = open(p, errors="replace").read()
    i = s.find("// * * * *")
    return s[i:] if i >= 0 else s
fa, fb = files(a), files(b)
bad = [f"only in OpenFOAM: {f}" for f in sorted(fa - fb)] + [f"only in VelaCFD: {f}" for f in sorted(fb - fa)]
bad += [f"differs: {f}" for f in sorted(fa & fb) if body(os.path.join(a, f)) != body(os.path.join(b, f))]
print("\n".join(bad) if bad else "same")
sys.exit(1 if bad else 0)
PY
) || ok=0
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "$res" | head -5; echo "FAIL $name: trees differ"; fail=1; fi
    fi
}

if selected foamUpgradeCyclics; then
    U=$WORK/fuc
    rm -rf "${U:?}" && mkdir -p "$U"
    cp -r "$BASE" "$U/old"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\nlaplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n' >"$U/old/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$U/old/system/fvSolution"
    cat >"$U/old/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (3 2 2) simpleGrading (1 1 1));
boundary
(
    walls { type wall; faces ((0 3 2 1) (4 5 6 7)); }
    left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }
    front { type cyclic; neighbourPatch back; faces ((0 1 5 4)); }
    back { type cyclic; neighbourPatch front; faces ((3 7 6 2)); }
);
EOF
    (cd "$U/old" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL foamUpgradeCyclics: blockMesh"; fail=1; }
    # Old-style cyclics xPer (left+right) and yPer (front+back); fields of
    # every kind in 0/ and 1/, a mesh in 1/polyMesh, writePrecision 8.
    python3 - "$U/old" <<'PY'
import os, re, sys
d = sys.argv[1]
p = f"{d}/constant/polyMesh/boundary"; s = open(p).read()
def merged(name, a, extra):
    m = re.search(r"\n    %s\n    \{[^}]*nFaces\s+(\d+);\s*startFace\s+(\d+);" % a, s)
    return "    %s\n    {\n        type            cyclic;\n%s        nFaces          %d;\n        startFace       %s;\n    }\n" % (
        name, extra, 2 * int(m.group(1)), m.group(2))
x = merged("xPer", "left", "        featureCos      0.9;\n")
y = merged("yPer", "front", "        inGroups        1(cyclic);\n")
i = s.index("    left\n"); s = s[:i] + x + y + ")\n\n// ************************************************************************* //\n"
s = s.replace("\n5\n(", "\n3\n(")
open(p, "w").write(s)
os.makedirs(f"{d}/0", exist_ok=True); os.makedirs(f"{d}/1/polyMesh", exist_ok=True)
open(f"{d}/1/polyMesh/boundary", "w").write(s.replace('location    "constant/polyMesh";', 'location    "1/polyMesh";'))
def field(path, cls, dims, internal, bf):
    open(path, "w").write("FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\ninternalField %s;\nboundaryField\n{\n%s}\n" % (cls, os.path.basename(path), dims, internal, bf))
field(f"{d}/0/U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (1 0.123456789123 0)",
      "    walls { type noSlip; }\n    yPer { type cyclic; value uniform (1 0 0); }\n    xPer { type cyclic; }\n")
field(f"{d}/0/p", "volScalarField", "[0 2 -2 0 0 0 0]", "nonuniform List<scalar> 12(1 2 3 4 5 6 7 8 9 10 11 12.123456789)",
      "    \"(walls|other)\" { type zeroGradient; }\n    xPer { type cyclic; }\n    yPer { type cyclic; }\n")
field(f"{d}/0/T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 300", "    walls { type fixedValue; value uniform 350; }\n")
field(f"{d}/0/phi", "surfaceScalarField", "[0 3 -1 0 0 0 0]", "nonuniform List<scalar> 3(0.1 0.2 0.3)",
      "    walls { type calculated; value uniform 0; }\n    xPer { type cyclic; value nonuniform List<scalar> 8(1 2 3 4 5 6 7 8); }\n    yPer { type cyclic; value uniform 0; }\n")
field(f"{d}/0/pointDisplacement", "pointVectorField", "[0 1 0 0 0 0 0]", "uniform (0 0 0)",
      "    walls { type fixedValue; value uniform (0 0 0); }\n    xPer { type cyclic; }\n    yPer { type cyclic; }\n")
field(f"{d}/0/R", "volSymmTensorField", "[0 2 -2 0 0 0 0]", "uniform (1 0 0 1 0 1)",
      "    walls { type zeroGradient; }\n    xPer { type cyclic; }\n    yPer { type cyclic; }\n")
field(f"{d}/1/U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (2 0 0)",
      "    walls { type noSlip; }\n    xPer { type cyclic; }\n    yPer_half0 { type cyclic; }\n    yPer { type cyclic; }\n")
c = f"{d}/system/controlDict"; s = open(c).read()
open(c, "w").write(re.sub(r"\nwritePrecision .*", "\nwritePrecision  8;", s))
PY
    fuc_pair foamUpgradeCyclics_old "$U/old" pass
    fuc_pair foamUpgradeCyclics_latestTime "$U/old" pass -latestTime
    fuc_pair foamUpgradeCyclics_time "$U/old" pass -time 0.4
    fuc_pair foamUpgradeCyclics_noZero "$U/old" pass -noZero
    fuc_pair foamUpgradeCyclics_dryRun "$U/old" pass -dry-run
    VELA_ARGS="-noZero" fuc_pair foamUpgradeCyclics_control "$U/old" fail
    # A backup already taken: boundary.old exists (the next is .old01).
    cp -r "$U/old" "$U/bak" && cp "$U/bak/constant/polyMesh/boundary" "$U/bak/constant/polyMesh/boundary.old"
    fuc_pair foamUpgradeCyclics_backups "$U/bak" pass
    # A mesh already split by an earlier run: fields still naming xPer.
    rm -rf "${U:?}/split" && cp -r "$U/old" "$U/split" && (cd "$U/split" && foamUpgradeCyclics >/dev/null 2>&1) &&
        rm -f "$U"/split/constant/polyMesh/*.old "$U"/split/0/*.old "$U"/split/1/*.old "$U"/split/1/polyMesh/*.old &&
        cp "$U/old/0/p" "$U/old/0/U" "$U/split/0/"
    fuc_pair foamUpgradeCyclics_split "$U/split" pass
    rm -rf "${U:?}/d1" "${U:?}/d2" && cp -r "$U/old" "$U/d1" && cp -r "$U/old" "$U/d2"
    (cd "$U/d1" && "$BUILD/vela" foamUpgradeCyclics >/dev/null 2>&1) && (cd "$U/d2" && "$BUILD/vela" foamUpgradeCyclics >/dev/null 2>&1) &&
        diff -r "$U/d1/0" "$U/d2/0" >/dev/null && cmp -s "$U/d1/constant/polyMesh/boundary" "$U/d2/constant/polyMesh/boundary" &&
        echo "ok   foamUpgradeCyclics_determinism" || { echo "FAIL foamUpgradeCyclics_determinism"; fail=1; }
    cp -r "$U/old" "$U/binary" && sed -i 's/^writeFormat .*/writeFormat     binary;/' "$U/binary/system/controlDict"
    CONV_BASE=$U/binary refused foamUpgradeCyclics_binary foamUpgradeCyclics
    cp -r "$U/old" "$U/regex" && sed -i 's/    xPer { type cyclic; }/    "x.*" { type cyclic; }/' "$U/regex/0/R"
    CONV_BASE=$U/regex refused foamUpgradeCyclics_regexOnly foamUpgradeCyclics
    CONV_BASE=$U/old refused foamUpgradeCyclics_region foamUpgradeCyclics -region other
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${U:?}"
fi

# Runs OpenFOAM's and VelaCFD's setExprFields (with the given options) on
# copies of <dir> and compares every time directory (compare_trees.py) and
# the "Set ... cells" / "Time =" log lines. VELA_SED edits VelaCFD's
# system/setExprFieldsDict.
sef_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3 ok=1 t
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/system/setExprFieldsDict"; fi
    (cd "$WORK/$name.of" && setExprFields "$@" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" setExprFields "$@" >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    : >"$WORK/$name.of/compare.log"
    for t in $(cd "$WORK/$name.of" && ls -d [0-9]*); do
        python3 "$HERE/compare_trees.py" "$WORK/$name.of/$t" "$WORK/$name.vela/$t" >>"$WORK/$name.of/compare.log" 2>&1 || ok=0
    done
    cmp -s <(grep -E '^(Time =|Set |Writing|\(dry-run\))' "$WORK/$name.of/log.conv") \
        <(grep -E '^(Time =|Set |Writing|\(dry-run\))' "$WORK/$name.vela/log.conv") || ok=0
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else head -5 "$WORK/$name.of/compare.log"; echo "FAIL $name: fields or log differ"; fail=1; fi
    fi
}

# An expression OpenFOAM rejects (no refusal): both must fail.
sef_bothfail() {  # name dir
    local name=$1 dir=$2
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if (cd "$WORK/$name.of" && setExprFields >log.conv 2>&1); then echo "FAIL $name: OpenFOAM accepted it"; fail=1; return; fi
    if (cd "$WORK/$name.vela" && "$BUILD/vela" setExprFields >log.conv 2>&1); then echo "FAIL $name: vela accepted it"; fail=1
    elif grep -q unsupported "$WORK/$name.vela/log.conv"; then echo "FAIL $name: vela refused instead of failing"; fail=1
    else echo "ok   $name (both fail)"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; fi
}

# Replaces the expressions list of <dir>'s setExprFieldsDict with one entry.
sef_one() {  # dir field expression [extra entries]
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object setExprFieldsDict; }\nexpressions ( e { field %s; expression "%s"; %s } );\n' \
        "$2" "$3" "${4:-}" >"$1/system/setExprFieldsDict"
}

if selected setExprFields; then
    E=$WORK/sef
    rm -rf "${WORK:?}/sef" && mkdir -p "$E/box/system" "$E/box/0"
    cp "$BASE/system/controlDict" "$E/box/system/" && sed -i 's/^writePrecision .*/writePrecision  15;/' "$E/box/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n' >"$E/box/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$E/box/system/fvSolution"
    cat >"$E/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.5) (1 0 0.5) (1 1 0.5) (0 1 0.5));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (2 1 0.5));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    sym { type symmetry; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    cat >"$E/box/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    inlet { type fixedValue; value uniform 300; }
    outlet { type inletOutlet; inletValue uniform 300; value uniform 300; }
    walls { type calculated; value uniform 1; }
    sym { type symmetry; }
}
EOF
    cat >"$E/box/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type calculated; value uniform (0 0 0); }
    walls { type noSlip; }
    sym { type symmetry; }
}
EOF
    cat >"$E/box/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type fixedFluxPressure; gradient uniform 0; value uniform 0; }
    sym { type symmetry; }
}
EOF
    # Every operator and function, variables, $[...] expansion, comments,
    # conditions, created fields, dimension, a second time (time() and the
    # face centres that pos() - c leaves shifted for the rest of the run).
    cat >"$E/box/system/setExprFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setExprFieldsDict; }
expressions
(
    T
    {
        field T;
        constants { k 2.5; c (0.2 0.3 0.1); }
        variables ( "a = 2*pos().x(); b = sqr(a) - 1" "d = $[constants.k] * a" );
        expression #{ 300 + 50*sin(pos().x()*pi()) * cos(2*pos().y()) + max(pos().z(), 0.1) - min(pos()).x()
            + a*b/(b + 3) - d % 0.7 + mag(pos() - $[(vector)constants.c]) // comment
            /* block */ + sum(a)/average(b + 2) - max(d) + (pos().x() == 0.5 ? 1 : 2) + mag(pos().y() > 0.5) #};
    }
    U
    {
        field U;
        variables "w = pos() - average(pos())";
        expression "mag(w) > 0.3 ? w/mag(w) : w*2 + (vector(pos().y(), -pos().x(), 0) ^ vector(0,0,1)) * (pos() & vector(1,1,1)) - min(w, vector(0.1,0.1,0.1)) + max(-w, 2*w)";
    }
    p
    {
        field p;
        dimension [1 -1 -2 0 0 0 0];
        expression "pow(mag(pos())/1, 1.5) % 0.3 + atan2(pos().y(), pos().x()) - hypot(1, pos().z()) + floor(pos().x()*10)/10 + ceil(pos().y()*7) - round(pos().z()*9) + sign(pos().x()-0.5) + pos0(pos().y()-0.5) + neg(pos().z()-0.2) + neg0(pos().x() - 0.25) + log10(1+mag(pos())) + exp(-pos().z()) + cbrt(pos().x()) + sqrt(pos().y()) + tanh(pos().z()) + degToRad(30)*time() + radToDeg()*asin(0.5*pos().x()) + acos(pos().y()) + atan(pos().z()) + sinh(pos().x()) + cosh(pos().y()) + tan(pos().z()) + log(2 + pos().x()) + magSqr(pos()) + magSqr(-3) - Zero + -pos().x()*-2";
    }
    alpha
    {
        field alpha;
        create yes;
        condition "pos().x() < 0.5 && !(pos().y() > 0.6) || pos().z() == 0.125 || bool(0)";
        expression "bool(pos().x() - 0.2) ? 1.5 : pos().y()";
    }
    Uc
    {
        field Uc;
        create true;
        dimension [0 1 -1 0 0 0 0];
        expression "vector(sum(pos().x()), average(pos().y()), max(pos()).z()) + pos() + degToRad(pos()) - min(2*pos() + vector(1,2,3), (pos().y() > 0.3 ? pos() : 2*pos()))";
    }
    Tc
    {
        field T;
        condition "pos().x() > 0.6";
        expression "T0 * 2";
        variables ( "T0 = 7" );
    }
);
EOF
    (cd "$E/box" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL setExprFields: blockMesh"; fail=1; }
    cp -r "$E/box/0" "$E/box/0.5"
    sef_pair setExprFields_box "$E/box" pass
    sef_pair setExprFields_time "$E/box" pass -time 0.5
    sef_pair setExprFields_noZero "$E/box" pass -noZero
    sef_pair setExprFields_dryRun "$E/box" pass -dry-run
    VELA_SED='s/T0 = 7"/T0 = 7.0001"/' sef_pair setExprFields_control "$E/box" fail
    TJ=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/compressible/rhoPimpleFoam/RAS/TJunctionAverage/system/setExprFieldsDict" ]; then TJ=$d/compressible/rhoPimpleFoam/RAS/TJunctionAverage; break; fi
    done
    if [ -n "$TJ" ]; then
        cp -r "$TJ" "$E/tj" && chmod -R u+w "$E/tj" && (cd "$E/tj" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL setExprFields: TJunction blockMesh"; fail=1; }
        sef_pair setExprFields_TJunctionAverage "$E/tj" pass
    else
        echo "FAIL setExprFields: TJunctionAverage tutorial not found"; fail=1
    fi
    rm -rf "${WORK:?}/sef/d1" "${WORK:?}/sef/d2" && cp -r "$E/box" "$E/d1" && cp -r "$E/box" "$E/d2"
    (cd "$E/d1" && "$BUILD/vela" setExprFields >/dev/null 2>&1) && (cd "$E/d2" && "$BUILD/vela" setExprFields >/dev/null 2>&1) &&
        diff -r "$E/d1/0" "$E/d2/0" >/dev/null && diff -r "$E/d1/0.5" "$E/d2/0.5" >/dev/null &&
        echo "ok   setExprFields_determinism" || { echo "FAIL setExprFields_determinism"; fail=1; }
    mko() { rm -rf "${WORK:?}/sef/${1:?}" && cp -r "$E/box" "$E/$1" && sef_one "$E/$1" "${@:2}"; }
    mko fieldRef T "T*2"; sef_bothfail setExprFields_fieldReference "$E/fieldRef"
    mko logical T "pos().x() > 0.5"; sef_bothfail setExprFields_logicalValue "$E/logical"
    mko powDims T "pow(mag(pos()), 2)"; sef_bothfail setExprFields_powDimensions "$E/powDims"
    mko vol T "vol()"; CONV_BASE=$E/vol refused setExprFields_uninitialisedPatches setExprFields
    mko rand T "rand()"; CONV_BASE=$E/rand refused setExprFields_rand setExprFields
    mko cset T "cellSet(c1) ? 1 : 0"; CONV_BASE=$E/cset refused setExprFields_cellSet setExprFields
    mko correct T "1" "correctResultBoundaryFields true;"; CONV_BASE=$E/correct refused setExprFields_correctBoundaries setExprFields
    CONV_BASE=$E/box refused setExprFields_commandLine setExprFields -field T -expression 1
    CONV_BASE=$E/box refused setExprFields_region setExprFields -region other
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${WORK:?}/sef"
fi

# Runs OpenFOAM's and VelaCFD's setExprBoundaryFields (with the given
# options) on copies of <dir> and compares every file after its header and
# the log from "Time =" on (case paths replaced). VELA_SED edits VelaCFD's
# system/setExprBoundaryFieldsDict.
sebf_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3 ok=1
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/system/setExprBoundaryFieldsDict"; fi
    (cd "$WORK/$name.of" && setExprBoundaryFields "$@" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" setExprBoundaryFields "$@" >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    python3 - "$WORK/$name.of" "$WORK/$name.vela" >"$WORK/$name.of/compare.log" <<'PY' || ok=0
import os, sys
a, b = sys.argv[1:]
def files(root):
    out = set()
    for d, _, fs in os.walk(root):
        for f in fs:
            if not f.startswith("log.") and f != "compare.log":
                out.add(os.path.relpath(os.path.join(d, f), root))
    return out
def body(p):
    s = open(p, errors="replace").read()
    i = s.find("// * * * *")
    return s[i:] if i >= 0 else s
def log(root):
    s = open(os.path.join(root, "log.conv"), errors="replace").read()
    i = s.find("\nTime = ")
    return s[i:].replace(os.path.abspath(root), "CASE") if i >= 0 else s
fa, fb = files(a), files(b)
bad = [f"only in OpenFOAM: {f}" for f in sorted(fa - fb)] + [f"only in VelaCFD: {f}" for f in sorted(fb - fa)]
bad += [f"differs: {f}" for f in sorted(fa & fb) if body(os.path.join(a, f)) != body(os.path.join(b, f))]
if log(a) != log(b):
    bad.append("log differs")
print("\n".join(bad) if bad else "same")
sys.exit(1 if bad else 0)
PY
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else head -5 "$WORK/$name.of/compare.log"; echo "FAIL $name: files or log differ"; fail=1; fi
    fi
}

# An expression OpenFOAM rejects (no refusal): both must fail.
sebf_bothfail() {  # name dir
    local name=$1 dir=$2
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if (cd "$WORK/$name.of" && setExprBoundaryFields >log.conv 2>&1); then echo "FAIL $name: OpenFOAM accepted it"; fail=1; return; fi
    if (cd "$WORK/$name.vela" && "$BUILD/vela" setExprBoundaryFields >log.conv 2>&1); then echo "FAIL $name: vela accepted it"; fail=1
    elif grep -q unsupported "$WORK/$name.vela/log.conv"; then echo "FAIL $name: vela refused instead of failing"; fail=1
    else echo "ok   $name (both fail)"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"; fi
}

# Replaces <dir>'s setExprBoundaryFieldsDict with one expression for T.
sebf_one() {  # dir patch target expression
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object setExprBoundaryFieldsDict; }\ne { field T; expressions ( { patch %s; target %s; expression "%s"; } ); }\n' \
        "$2" "$3" "$4" >"$1/system/setExprBoundaryFieldsDict"
}

if selected setExprBoundaryFields; then
    E=$WORK/sebf
    rm -rf "${WORK:?}/sebf" && mkdir -p "$E/box/system" "$E/box/0"
    cp "$BASE/system/controlDict" "$E/box/system/" && sed -i 's/^writePrecision .*/writePrecision  15;/' "$E/box/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n' >"$E/box/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$E/box/system/fvSolution"
    # A 2-D box: patches of 2 to 6 faces (one-line lists) and an empty one.
    cat >"$E/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.5) (1 0 0.5) (1 1 0.5) (0 1 0.5));
blocks (hex (0 1 2 3 4 5 6 7) (3 2 1) simpleGrading (2 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    sym { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    cat >"$E/box/0/T" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object T; }
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    inlet { type fixedValue; value uniform 300; }
    outlet { type inletOutlet; inletValue uniform 300; value uniform 300; }
    walls { type mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform 1; value uniform 1; }
    sym { type empty; }
}
EOF
    cat >"$E/box/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0];
internalField uniform (1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    sym { type empty; }
}
EOF
    # Every patch function, reductions, variables, logical results, $name
    # (fixed notation) and $[...] expansion, comments, replaced entries in
    # the middle of a patch, new entries, an empty patch, a missing field,
    # a non-dictionary entry and an empty expressions list.
    cat >"$E/box/system/setExprBoundaryFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setExprBoundaryFieldsDict; }
foo 1;
missing { field Q; expressions ( { patch inlet; target value; expression "1"; } ); }
none { field T; expressions ( ); }
tset
{
    field T;
    expressions
    (
        { patch outlet; target value; expression "300 + pos().y() + pos().x()/7"; }
        { patch outlet; target inletValue; expression "pos().y()*2"; }
        { patch walls; target refValue; expression "weightSum(face())"; }
        { patch walls; target newArea; expression "area()"; }
        { patch inlet; target value; expression "time() + 1 + average(pos().y())"; }
        { patch sym; target value; expression "1"; }
        { patch inlet; target viaVars; variables ( "a = pos().y()*2" "b = a + 1" ); expression "b*max(area()) - sqrt(mag(pos()))"; }
        { patch outlet; target flag; expression "pos().y() > 0.5"; }
        { patch walls; target flags; expression "!(pos().x() > 0) || false"; }
        {
            patch walls; target expanded; k 3.5; c (1 2 3);
            expression #{ $k * pos().x() /* c */ + ($[(vector)c] & pos()) // tail
            #};
        }
        { patch walls; target misc; expression "pi() + degToRad(30) + radToDeg() + cbrt(8) + hypot(3, area()) + floor(1.5) + pow(2, 3) + mag(-pos().x()) + min(pos().y()) + sum(area())"; }
    );
}
uset
{
    field U;
    expressions
    (
        { patch inlet; target value; expression "vector(weightAverage(pos().y()), 0, min(pos().z()))"; }
        { patch outlet; target newFace; expression "face()/3 + weightAverage(face())"; }
        { patch walls; target sumP; expression "sum(pos()) ^ pos()"; }
    );
}
EOF
    (cd "$E/box" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL setExprBoundaryFields: blockMesh"; fail=1; }
    cp -r "$E/box/0" "$E/box/0.5" && sed -i 's/uniform 300;/uniform 350;/' "$E/box/0.5/T"
    sebf_pair setExprBoundaryFields_box "$E/box" pass
    sebf_pair setExprBoundaryFields_time "$E/box" pass -time 0.5
    sebf_pair setExprBoundaryFields_noZero "$E/box" pass -noZero
    sebf_pair setExprBoundaryFields_dryRun "$E/box" pass -dry-run
    sebf_pair setExprBoundaryFields_backup "$E/box" pass -backup -latestTime
    VELA_SED='s/pos().y()\*2"/pos().y()*2.0001"/' sebf_pair setExprBoundaryFields_control "$E/box" fail
    TJ=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -f "$d/compressible/rhoPimpleFoam/RAS/TJunctionAverage/system/setExprBoundaryFieldsDict" ]; then TJ=$d/compressible/rhoPimpleFoam/RAS/TJunctionAverage; break; fi
    done
    if [ -n "$TJ" ]; then
        cp -r "$TJ" "$E/tj" && chmod -R u+w "$E/tj" && (cd "$E/tj" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL setExprBoundaryFields: TJunction blockMesh"; fail=1; }
        sebf_pair setExprBoundaryFields_TJunctionAverage "$E/tj" pass
        # 25-face patches: multi-line lists, logical and vector entries.
        cp -r "$E/tj" "$E/tj2"
        cat >"$E/tj2/system/setExprBoundaryFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setExprBoundaryFieldsDict; }
a { field T; expressions (
    { patch outlet1; target v; expression "pos().z() > 0.01"; }
    { patch outlet1; target v2; expression "face()"; }
    { patch outlet1; target refValue; expression "vector(1, pos().z(), 2)"; }
    { patch outlet2; target value; expression #{ 300 + pos().y()/3 #}; }
    { patch inlet; target inletValue; variables "q = 2*weightSum(area()); r=q*q"; expression "r + pos().z()"; }
); }
b { field U; expressions ( { patch outlet2; target value; expression "vector(0, 1, 0)*weightAverage(pos().x())"; } ); }
EOF
        sebf_pair setExprBoundaryFields_TJunctionLists "$E/tj2" pass
        sebf_pair setExprBoundaryFields_TJunctionDryRun "$E/tj2" pass -dry-run
    else
        echo "FAIL setExprBoundaryFields: TJunctionAverage tutorial not found"; fail=1
    fi
    rm -rf "${WORK:?}/sebf/d1" "${WORK:?}/sebf/d2" && cp -r "$E/box" "$E/d1" && cp -r "$E/box" "$E/d2"
    (cd "$E/d1" && "$BUILD/vela" setExprBoundaryFields >/dev/null 2>&1) && (cd "$E/d2" && "$BUILD/vela" setExprBoundaryFields >/dev/null 2>&1) &&
        diff -r "$E/d1/0" "$E/d2/0" >/dev/null && diff -r "$E/d1/0.5" "$E/d2/0.5" >/dev/null &&
        echo "ok   setExprBoundaryFields_determinism" || { echo "FAIL setExprBoundaryFields_determinism"; fail=1; }
    mkb() { rm -rf "${WORK:?}/sebf/${1:?}" && cp -r "$E/box" "$E/$1" && sebf_one "$E/$1" "${@:2}"; }
    mkb fieldRef outlet v "mag(U)"; sebf_bothfail setExprBoundaryFields_fieldReference "$E/fieldRef"
    mkb noPatch nopatch v "1"; sebf_bothfail setExprBoundaryFields_unknownPatch "$E/noPatch"
    mkb rand outlet v "rand()"; CONV_BASE=$E/rand refused setExprBoundaryFields_rand setExprBoundaryFields
    mkb pts outlet v "pts().x()"; CONV_BASE=$E/pts refused setExprBoundaryFields_pointField setExprBoundaryFields
    mkb emptyPos sym v "pos().x()"; CONV_BASE=$E/emptyPos refused setExprBoundaryFields_emptyGeometry setExprBoundaryFields
    mkb grouping outlet v "pos().x() + vector(1,2,3) & pos()"; CONV_BASE=$E/grouping refused setExprBoundaryFields_typedGrouping setExprBoundaryFields
    mkb backupTwice outlet value "1"; sed -i 's/    outlet { type inletOutlet;/    outlet { value.backup uniform 2; type inletOutlet;/' "$E/backupTwice/0/T"
    CONV_BASE=$E/backupTwice refused setExprBoundaryFields_backupExists setExprBoundaryFields -backup
    mkb regex outlet value "1"; sed -i 's/^    outlet { /    "out.*" { /' "$E/regex/0/T"
    CONV_BASE=$E/regex refused setExprBoundaryFields_regexOnly setExprBoundaryFields
    mkb binary outlet value "1"; sed -i 's/^writeFormat .*/writeFormat     binary;/' "$E/binary/system/controlDict"
    CONV_BASE=$E/binary refused setExprBoundaryFields_binary setExprBoundaryFields
    CONV_BASE=$E/box refused setExprBoundaryFields_region setExprBoundaryFields -region other
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${WORK:?}/sebf"
fi

# Runs OpenFOAM's and VelaCFD's writeMeshObj (with the given options) on
# copies of <dir> and byte-compares every .obj file and the log from
# "Create time" on (case paths replaced). VELA_SED edits VelaCFD's points.
wmo_pair() {  # name dir expect args...
    local name=$1 dir=$2 expect=$3 ok=1
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$dir" "$WORK/$name.of" && cp -r "$dir" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${VELA_SED:-}" ]; then sed -i "$VELA_SED" "$WORK/$name.vela/constant/polyMesh/points"; fi
    (cd "$WORK/$name.of" && writeMeshObj "$@" >log.conv 2>&1) || {
        echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    (cd "$WORK/$name.vela" && "$BUILD/vela" writeMeshObj "$@" >log.conv 2>&1) || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.conv"; fail=1; return; }
    python3 - "$WORK/$name.of" "$WORK/$name.vela" >"$WORK/$name.of/compare.log" <<'PY' || ok=0
import glob, os, sys
a, b = sys.argv[1:]
fa = sorted(os.path.basename(f) for f in glob.glob(os.path.join(a, "*.obj")))
fb = sorted(os.path.basename(f) for f in glob.glob(os.path.join(b, "*.obj")))
bad = [f"only in OpenFOAM: {f}" for f in fa if f not in fb] + [f"only in VelaCFD: {f}" for f in fb if f not in fa]
bad += [f"differs: {f}" for f in fa if f in fb and open(os.path.join(a, f), "rb").read() != open(os.path.join(b, f), "rb").read()]
def log(root):
    s = open(os.path.join(root, "log.conv"), errors="replace").read()
    i = s.find("Create time")
    return s[i:].replace(os.path.abspath(root), "CASE") if i >= 0 else s
if log(a) != log(b):
    bad.append("log differs")
if not fa:
    bad.append("no files written")
print("\n".join(bad) if bad else "same")
sys.exit(1 if bad else 0)
PY
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else head -5 "$WORK/$name.of/compare.log"; echo "FAIL $name: files or log differ"; fail=1; fi
    fi
}

if selected writeMeshObj; then
    W=$WORK/wmo
    rm -rf "${WORK:?}/wmo" && mkdir -p "$W/box/system" "$W/box/0"
    cp "$BASE/system/controlDict" "$W/box/system/" && sed -i 's/^writePrecision .*/writePrecision  15;/' "$W/box/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }\nddtSchemes {} gradSchemes {} divSchemes {} laplacianSchemes {} interpolationSchemes {} snGradSchemes {}\n' >"$W/box/system/fvSchemes"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }\n' >"$W/box/system/fvSolution"
    cp -r "$W/box" "$W/flat"
    # A graded 3-D box (internal points) and a 2-D box (every point on
    # the boundary, an empty patch).
    cat >"$W/box/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.5) (1 0 0.5) (1 1 0.5) (0 1 0.5));
blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (2 1 0.5));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    sym { type symmetry; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    sed -e 's/(6 5 4) simpleGrading (2 1 0.5)/(3 2 1) simpleGrading (2 1 1)/' -e 's/sym { type symmetry;/sym { type empty;/' \
        "$W/box/system/blockMeshDict" >"$W/flat/system/blockMeshDict"
    (cd "$W/box" && blockMesh >log.blockMesh 2>&1) && (cd "$W/flat" && blockMesh >log.blockMesh 2>&1) ||
        { echo "FAIL writeMeshObj: blockMesh"; fail=1; }
    # Cell and face sets of several sizes (labels in random order) and a
    # copy with the internal points numbered first (grouped edge order).
    python3 - "$W/box/constant/polyMesh" <<'PY'
import os, random, re, sys
d = sys.argv[1]
os.makedirs(f"{d}/sets", exist_ok=True)
for n, mx, cls in ((5, 120, "cellSet"), (64, 120, "cellSet"), (100, 120, "cellSet"), (5, 434, "faceSet"), (70, 434, "faceSet"), (200, 434, "faceSet")):
    random.seed(n * 7 + mx)
    name = ("c" if cls == "cellSet" else "f") + str(n)
    with open(f"{d}/sets/{name}", "w") as o:
        o.write('FoamFile { version 2.0; format ascii; class %s; location "constant/polyMesh/sets"; object %s; }\n' % (cls, name))
        o.write("%d\n(\n%s\n)\n" % (n, "\n".join(map(str, random.sample(range(mx), n)))))
PY
    cp -r "$W/box" "$W/ordered"
    python3 - "$W/ordered/constant/polyMesh" <<'PY'
import random, re, sys
d = sys.argv[1]
random.seed(3)
def split(name):
    s = open(f"{d}/{name}").read()
    h = s.index("}", s.index("FoamFile")) + 1
    return s[:h], s[h:]
ph, pb = split("points")
fh, fb = split("faces")
pts = re.findall(r"\(([-0-9.e+ ]+)\)", pb)
faces = [list(map(int, b.split())) for _, b in re.findall(r"(\d+)\(([0-9 ]+)\)", fb)]
nif = int(re.search(r"nInternalFaces:\s*(\d+)", open(f"{d}/owner").read()).group(1))
bnd = set(p for f in faces[nif:] for p in f)
internal = [p for p in range(len(pts)) if p not in bnd]
boundary = [p for p in range(len(pts)) if p in bnd]
random.shuffle(internal)
random.shuffle(boundary)
order = internal + boundary
new = {o: i for i, o in enumerate(order)}
open(f"{d}/points", "w").write(ph + "\n\n%d\n(\n" % len(pts) + "".join("(%s)\n" % pts[p] for p in order) + ")\n")
open(f"{d}/faces", "w").write(fh + "\n\n%d\n(\n" % len(faces) + "".join("%d(%s)\n" % (len(f), " ".join(str(new[p]) for p in f)) for f in faces) + ")\n")
PY
    cp -r "$W/box" "$W/dual" && (cd "$W/dual" && polyDualMesh 60 -overwrite >log.polyDualMesh 2>&1 && rm -f ./*.obj) ||
        { echo "FAIL writeMeshObj: polyDualMesh"; fail=1; }
    cp -r "$W/flat/0" "$W/flat/0.5"
    wmo_pair writeMeshObj_box "$W/box" pass
    wmo_pair writeMeshObj_boxOptions "$W/box" pass -patchFaces -patchEdges -cell 17 -face 300 -point 40
    wmo_pair writeMeshObj_cellSets "$W/box" pass -cellSet c64 -faceSet f5
    wmo_pair writeMeshObj_sets "$W/box" pass -cellSet c5 -faceSet f70
    wmo_pair writeMeshObj_largeSets "$W/box" pass -cellSet c100 -faceSet f200
    wmo_pair writeMeshObj_flat "$W/flat" pass
    wmo_pair writeMeshObj_flatOptions "$W/flat" pass -patchFaces -patchEdges -point 5 -face 7
    wmo_pair writeMeshObj_constantNoZero "$W/flat" pass -constant -noZero
    wmo_pair writeMeshObj_latestTime "$W/flat" pass -latestTime
    wmo_pair writeMeshObj_internalPointsFirst "$W/ordered" pass
    wmo_pair writeMeshObj_internalPointsFirstOptions "$W/ordered" pass -point 3 -cellSet c64 -patchEdges -patchFaces
    wmo_pair writeMeshObj_polyhedra "$W/dual" pass
    wmo_pair writeMeshObj_polyhedraOptions "$W/dual" pass -cell 10 -point 7 -patchEdges -patchFaces
    mkdir -p "$W/meshOnly" && cp -r "$W/box/system" "$W/box/constant" "$W/meshOnly/"
    wmo_pair writeMeshObj_noTimes "$W/meshOnly" pass
    VELA_SED='0,/^(1 0 0)$/s//(1.000000001 0 0)/' wmo_pair writeMeshObj_control "$W/box" fail
    rm -rf "${WORK:?}/wmo/d1" "${WORK:?}/wmo/d2" && cp -r "$W/box" "$W/d1" && cp -r "$W/box" "$W/d2"
    (cd "$W/d1" && "$BUILD/vela" writeMeshObj -patchFaces -patchEdges -cellSet c64 >/dev/null 2>&1) &&
        (cd "$W/d2" && "$BUILD/vela" writeMeshObj -patchFaces -patchEdges -cellSet c64 >/dev/null 2>&1) &&
        diff -r "$W/d1" "$W/d2" >/dev/null &&
        echo "ok   writeMeshObj_determinism" || { echo "FAIL writeMeshObj_determinism"; fail=1; }
    CONV_BASE=$W/box refused writeMeshObj_region writeMeshObj -region other
    cp -r "$W/flat" "$W/moving" && cp -r "$W/moving/constant/polyMesh" "$W/moving/0.5/"
    CONV_BASE=$W/moving refused writeMeshObj_movingMesh writeMeshObj
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${WORK:?}/wmo"
fi

# Runs OpenFOAM's and VelaCFD's mapFieldsPar in copies <name>.of / <name>.vela
# of the target case and compares every file of the target (except the log,
# constant/ and system/; values equal to round-off may be uniform on one
# side). expect = pass | fail | bothfail. VELA_SRC replaces the source case
# for VelaCFD only.
mfp_pair() {  # name target source expect args...
    local name=$1 tgt=$2 src=$3 expect=$4 ok=1 res
    shift 4
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$tgt" "$WORK/$name.of" && cp -r "$tgt" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    local orc=0 vrc=0
    (cd "$WORK/$name.of" && mapFieldsPar "$src" "$@" >log.map 2>&1) || orc=1
    (cd "$WORK/$name.vela" && "$BUILD/vela" mapFieldsPar "${VELA_SRC:-$src}" "$@" >log.map 2>&1) || vrc=1
    if [ "$expect" = bothfail ]; then
        if [ $orc = 1 ] && [ $vrc = 1 ] && ! grep -q unsupported "$WORK/$name.vela/log.map"; then
            echo "ok   $name (fails in both)"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: OpenFOAM rc $orc, VelaCFD rc $vrc (both must fail)"; fail=1; fi
        return
    fi
    [ $orc = 0 ] || { echo "FAIL $name: OpenFOAM failed"; tail -3 "$WORK/$name.of/log.map"; fail=1; return; }
    [ $vrc = 0 ] || { echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.map"; fail=1; return; }
    res=$(VELA_TREES_UNIFORM=1 python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.map constant system) || ok=0
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "$res" | head -5; echo "FAIL $name: fields differ"; fail=1; fi
    fi
}

if selected mapFieldsPar; then
    M=$WORK/mfp
    rm -rf "${WORK:?}/mfp" && mkdir -p "$M"
    mk() { python3 "$HERE/make_map_fields_case.py" "$@"; }
    mesh() { (cd "$1" && blockMesh >log.blockMesh 2>&1) || { echo "FAIL mapFieldsPar: blockMesh $1"; fail=1; }; }
    # Graded source box with fields, uniform target box, their duals.
    mk mesh "$M/src" 6 7 5 0 1 "2 0.5 1.5" && mesh "$M/src" && mk fields "$M/src" 0
    mk mesh "$M/tgt" 9 5 8 && mesh "$M/tgt"
    cp -r "$M/tgt" "$M/dual" && (cd "$M/dual" && polyDualMesh 60 -overwrite >log.dual 2>&1) ||
        { echo "FAIL mapFieldsPar: polyDualMesh"; fail=1; }
    cp -r "$M/dual" "$M/dualSrc" && mk fields "$M/dualSrc" 0
    mfp_pair mapFieldsPar_newFields "$M/tgt" "$M/src" pass -consistent
    mfp_pair mapFieldsPar_polyhedralTarget "$M/dual" "$M/src" pass -consistent
    mfp_pair mapFieldsPar_polyhedralSource "$M/tgt" "$M/dualSrc" pass -consistent
    mfp_pair mapFieldsPar_polyhedra "$M/dual" "$M/dualSrc" pass -consistent
    # Existing target fields (the mapped ones, then mapped again).
    cp -r "$M/tgt" "$M/tgtFields" && (cd "$M/tgtFields" && mapFieldsPar "$M/dualSrc" -consistent >log.map 2>&1) ||
        { echo "FAIL mapFieldsPar: OpenFOAM failed to make the target fields"; fail=1; }
    mfp_pair mapFieldsPar_existing "$M/tgtFields" "$M/src" pass -consistent
    mfp_pair mapFieldsPar_subtract "$M/tgtFields" "$M/src" pass -consistent -subtract
    mfp_pair mapFieldsPar_fields "$M/tgtFields" "$M/src" pass -consistent -fields '(T "[RS]")'
    mfp_pair mapFieldsPar_fieldsWord "$M/tgt" "$M/src" pass -consistent -fields U
    # Source time nearest the target's start time, -sourceTime, latestTime.
    cp -r "$M/src" "$M/times" && mkdir -p "$M/times/0.3" "$M/times/2" && cp "$M/src/0/U" "$M/times/0.3/" &&
        cp "$M/src/0/T" "$M/times/2/" && sed -i 's/startTime 0;/startTime 0.2;/' "$M/tgt/system/controlDict"
    mfp_pair mapFieldsPar_nearestTime "$M/tgt" "$M/times" pass -consistent
    mfp_pair mapFieldsPar_sourceTime "$M/tgt" "$M/times" pass -consistent -sourceTime 1.4
    mfp_pair mapFieldsPar_latestTime "$M/tgt" "$M/times" pass -consistent -sourceTime latestTime
    sed -i 's/startTime 0.2;/startTime 0;/' "$M/tgt/system/controlDict"
    # A 2-D case run by icoFoam (empty patches, existing fields, phi moved to
    # phi.unmapped).
    TUT=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity/cavity" ]; then TUT=$d; break; fi
    done
    if [ -n "$TUT" ]; then
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$M/cavity" && chmod -R u+w "$M/cavity"
        (cd "$M/cavity" && blockMesh >log.blockMesh 2>&1 && icoFoam >log.icoFoam 2>&1) ||
            { echo "FAIL mapFieldsPar: cavity"; fail=1; }
        cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$M/cavityT" && chmod -R u+w "$M/cavityT"
        sed -i 's/(20 20 1)/(27 13 1)/' "$M/cavityT/system/blockMeshDict"
        sed -i 's/^writePrecision .*/writePrecision  15;/' "$M/cavityT/system/controlDict"
        mesh "$M/cavityT" && cp "$M/cavity/0.5/phi" "$M/cavityT/0/"
        mfp_pair mapFieldsPar_cavity "$M/cavityT" "$M/cavity" pass -consistent -sourceTime 0.5
        mfp_pair mapFieldsPar_cavitySubtract "$M/cavityT" "$M/cavity" bothfail -consistent -subtract
        # pitzDaily after 15 simpleFoam iterations onto a coarser mesh (wall
        # functions, graded multi-block mesh).
        P=$TUT/incompressible/simpleFoam/pitzDaily
        cp -r "$P" "$M/pitz" && cp -r "$P" "$M/pitzT" && chmod -R u+w "$M/pitz" "$M/pitzT"
        sed -i '/^functions/,$d' "$M/pitz/system/controlDict" "$M/pitzT/system/controlDict"
        sed -i 's/^endTime .*/endTime 15;/; s/^writeInterval .*/writeInterval 15;/' "$M/pitz/system/controlDict"
        sed -i 's/^writePrecision .*/writePrecision 15;/' "$M/pitzT/system/controlDict"
        sed -i 's/(18 30 1)/(13 23 1)/; s/(180 27 1)/(140 21 1)/; s/(180 30 1)/(140 23 1)/;
                s/(25 27 1)/(20 21 1)/; s/(25 30 1)/(20 23 1)/' "$M/pitzT/system/blockMeshDict"
        (cd "$M/pitz" && blockMesh >log.blockMesh 2>&1 && simpleFoam >log.simpleFoam 2>&1) ||
            { echo "FAIL mapFieldsPar: pitzDaily"; fail=1; }
        mesh "$M/pitzT"
        mfp_pair mapFieldsPar_pitzDaily "$M/pitzT" "$M/pitz" pass -consistent -sourceTime latestTime
    else
        echo "SKIP mapFieldsPar cavity/pitzDaily: no OpenFOAM tutorials found"
    fi
    # Must-fail control: one source value changed in VelaCFD's copy.
    cp -r "$M/src" "$M/srcCtl" && sed -i 's/\(List<scalar> [0-9]*(\)298 /\1298.000001 /' "$M/srcCtl/0/T"
    cmp -s "$M/src/0/T" "$M/srcCtl/0/T" && { echo "FAIL mapFieldsPar_control: no change made"; fail=1; }
    VELA_SRC=$M/srcCtl mfp_pair mapFieldsPar_control "$M/tgt" "$M/src" fail -consistent
    # A source patch missing from the target fails in both.
    cp -r "$M/tgt" "$M/renamed" && sed -i 's/^\( *\)top$/\1lid/' "$M/renamed/constant/polyMesh/boundary"
    mfp_pair mapFieldsPar_missingPatch "$M/renamed" "$M/src" bothfail -consistent
    # Determinism.
    rm -rf "${WORK:?}/mfp/d1" "${WORK:?}/mfp/d2" && cp -r "$M/tgtFields" "$M/d1" && cp -r "$M/tgtFields" "$M/d2"
    (cd "$M/d1" && "$BUILD/vela" mapFieldsPar "$M/src" -consistent >/dev/null 2>&1) &&
        (cd "$M/d2" && "$BUILD/vela" mapFieldsPar "$M/src" -consistent >/dev/null 2>&1) &&
        diff -r "$M/d1" "$M/d2" >/dev/null &&
        echo "ok   mapFieldsPar_determinism" || { echo "FAIL mapFieldsPar_determinism"; fail=1; }
    # Refusals.
    CONV_BASE=$M/tgt refused mapFieldsPar_notConsistent mapFieldsPar "$M/src"
    CONV_BASE=$M/tgt refused mapFieldsPar_direct mapFieldsPar "$M/src" -consistent -mapMethod direct
    CONV_BASE=$M/tgt refused mapFieldsPar_corrected mapFieldsPar "$M/src" -consistent -mapMethod correctedCellVolumeWeight
    CONV_BASE=$M/tgt refused mapFieldsPar_patchMapNearest mapFieldsPar "$M/src" -consistent -patchMapMethod nearestFaceAMI
    CONV_BASE=$M/tgt refused mapFieldsPar_sourceRegion mapFieldsPar "$M/src" -consistent -sourceRegion r
    cp -r "$M/src" "$M/lag" && mkdir -p "$M/lag/0/lagrangian/cloud"
    CONV_BASE=$M/tgt refused mapFieldsPar_lagrangian mapFieldsPar "$M/lag" -consistent
    cp -r "$M/src" "$M/sph" && sed 's/volScalarField/volSphericalTensorField/; s/object T;/object I;/' "$M/src/0/T" >"$M/sph/0/I"
    CONV_BASE=$M/tgt refused mapFieldsPar_sphericalTensor mapFieldsPar "$M/sph" -consistent
    cp -r "$M/tgtFields" "$M/otherType" && sed -i 's/type  *zeroGradient;/type calculated; value uniform (0 0 0);/' "$M/otherType/0/U"
    CONV_BASE=$M/otherType refused mapFieldsPar_otherPatchType mapFieldsPar "$M/src" -consistent
    cp -r "$M/src" "$M/uniFV" && sed -i 's/type fixedValue; value uniform 310;/type uniformFixedValue; uniformValue constant 310;/' "$M/uniFV/0/T"
    CONV_BASE=$M/tgt refused mapFieldsPar_unmappedType mapFieldsPar "$M/uniFV" -consistent
    mk mesh "$M/longer" 7 6 4 0.4 1.5 && mesh "$M/longer"
    CONV_BASE=$M/longer refused mapFieldsPar_uncoveredPatch mapFieldsPar "$M/src" -consistent
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${WORK:?}/mfp"
fi

# Runs OpenFOAM's and VelaCFD's PDRsetFields in copies <name>.of / <name>.vela
# of a meshed case and compares every written file (fields, sets,
# PDRMeshDict, panelList; logs skipped), the log from "Reading
# PDRsetFieldsDict" on and VTK/Obstacles.vtp byte for byte. expect = pass |
# fail | bothfail. PDR_EDIT runs in VelaCFD's copy first.
pdr_pair() {  # name case expect args...
    local name=$1 base=$2 expect=$3 ok=1 res
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$base" "$WORK/$name.of" && cp -r "$base" "$WORK/$name.vela" && chmod -R u+w "$WORK/$name.of" "$WORK/$name.vela"
    if [ -n "${PDR_EDIT:-}" ]; then (cd "$WORK/$name.vela" && eval "$PDR_EDIT"); fi
    local orc=0 vrc=0
    (cd "$WORK/$name.of" && PDRsetFields "$@" >log.pdr 2>&1) || orc=1
    (cd "$WORK/$name.vela" && "$BUILD/vela" PDRsetFields "$@" >log.pdr 2>&1) || vrc=1
    if [ "$expect" = bothfail ]; then
        if [ $orc = 1 ] && [ $vrc = 1 ] && ! grep -q unsupported "$WORK/$name.vela/log.pdr"; then
            echo "ok   $name (fails in both)"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: OpenFOAM rc $orc, VelaCFD rc $vrc (both must fail)"; fail=1; fi
        return
    fi
    [ $orc = 0 ] || { echo "FAIL $name: OpenFOAM failed"; tail -3 "$WORK/$name.of/log.pdr"; fail=1; return; }
    [ $vrc = 0 ] || { echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela/log.pdr"; fail=1; return; }
    res=$(python3 "$HERE/compare_trees.py" "$WORK/$name.of" "$WORK/$name.vela" log.pdr VTK) || ok=0
    logs() { sed -n '/^Reading PDRsetFieldsDict/,$p' "$1" | grep -v ' (VTK) to '; }
    diff <(logs "$WORK/$name.of/log.pdr") <(logs "$WORK/$name.vela/log.pdr") >/dev/null || { ok=0; res="log differs"; }
    if [ -e "$WORK/$name.of/VTK/Obstacles.vtp" ] || [ -e "$WORK/$name.vela/VTK/Obstacles.vtp" ]; then
        cmp -s "$WORK/$name.of/VTK/Obstacles.vtp" "$WORK/$name.vela/VTK/Obstacles.vtp" || { ok=0; res="Obstacles.vtp differs"; }
    fi
    if [ $ok = 1 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name"; rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "$res" | head -5; echo "FAIL $name: output differs"; fail=1; fi
    fi
}

if selected PDRsetFields; then
    D=$WORK/pdr
    rm -rf "${WORK:?}/pdr" && mkdir -p "$D"
    # Synthetic cases meshed by OpenFOAM's PDRblockMesh.
    pdr_case() {  # dir set [entries...]
        python3 "$HERE/make_pdr_case.py" "$@" && (cd "$1" && PDRblockMesh >log.mesh 2>&1) ||
            { echo "FAIL PDRsetFields: case $1"; fail=1; }
    }
    for s in blocks cylinders beams patches mixed; do
        pdr_case "$D/$s" "$s"
        pdr_pair "PDRsetFields_$s" "$D/$s" pass
    done
    pdr_case "$D/opt1" mixed two_d=true yCyclic=true newFields=false outerCombFac=0.5 deluge=true \
        blockedFacesWallFn=true 'UPatchBc="slip;"'
    pdr_pair PDRsetFields_options1 "$D/opt1" pass
    pdr_case "$D/opt2" cylinders overlaps=1 obs_expand=0.01 min_width=0.2 noIntersectN=false Cb_r=0.05 Cd_s=1.5 \
        maxCR=5 blockageNoCT=0.5
    pdr_pair PDRsetFields_options2 "$D/opt2" pass
    pdr_case "$D/opt3" mixed overlaps=2 blockedFacePar=0.6 blockedCellPoros=0.3 nFacesToBlockC=2 nPairsToBlockC=1 \
        congRegionMaxBetav=0.99 empty_lobs_fac=2
    pdr_pair PDRsetFields_options3 "$D/opt3" pass
    pdr_case "$D/opt4" mixed overlaps=5 outer_orthog=1 min_overlap_vol=0.01 min_overlap_area=0.05 gridPointTol=0.05 \
        writePrecision=12
    pdr_pair PDRsetFields_options4 "$D/opt4" pass
    pdr_case "$D/opt5" blocks overlaps=0 Cb_s=0.1 Cd_r=1.0 def_grating_slat_w=0.05 obs_expand=0.003 maxCR=2
    pdr_pair PDRsetFields_options5 "$D/opt5" pass
    pdr_case "$D/none" blocks 'obsFileNames=()'
    pdr_pair PDRsetFields_noObstacles "$D/none" pass
    mkdir -p "$D/blocks/0.5"
    pdr_pair PDRsetFields_time "$D/blocks" pass -time 0.5
    pdr_pair PDRsetFields_dryRun "$D/mixed" pass -dry-run
    # Hand-written obstacle files: verbose, louvre messages, group ids.
    pdr_edge() {  # name expect body
        cp -r "$D/patches" "$D/$1"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object o; }\n%s\n' "$3" >"$D/$1/geometry/obstacles0"
        pdr_pair "PDRsetFields_$1" "$D/$1" "$2"
    }
    pdr_edge verbose pass 'verbose 1; g { obstacles ( box { point (1 1 1); size (2 2 1); }
        cyl { point (0 1 1); length 3; diameter 0.4; direction x; } ); }'
    pdr_edge louvres pass 'g { obstacles ( louver { name p1; point (6 0.5 0.6); size (0 2 1.6); pressure 0.2;
        type 1; time 2; } louver { name p2; point (2 6 0.3); size (2 0 1); pressure -1; } ); }'
    pdr_edge groups pass 'a { obstacles ( box { point (1 1 1); size (2 2 1); } ); }
        b { groupId 10; obstacles ( box { point (3 1 1); size (2 2 1); } ); }
        c { obstacles ( cyl { point (0 1 1); length 3; diameter 0.4; direction y; } ); }'
    pdr_edge unknownType bothfail 'g { obstacles ( blob { point (1 2 0.4); } ); }'
    pdr_edge beamWidth bothfail 'g { obstacles ( diag { point (1 2 0.4); length 6; width (0.5 2); angle 30;
        direction x; } ); }'
    pdr_edge thickLouvre bothfail 'g { obstacles ( louver { name p; point (6 0.5 0.6); size (0.2 2 1.6);
        pressure 0.2; } ); }'
    # The simplePipeCage tutorial.
    TUT=""
    for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
        if [ -n "$d" ] && [ -d "$d/preProcessing/PDRsetFields/simplePipeCage" ]; then TUT=$d; break; fi
    done
    if [ -n "$TUT" ]; then
        cp -r "$TUT/preProcessing/PDRsetFields/simplePipeCage" "$D/cage" && chmod -R u+w "$D/cage"
        (cd "$D/cage" && PDRblockMesh >log.mesh 2>&1 && cp -r 0.orig 0 && topoSet >log.topoSet 2>&1) ||
            { echo "FAIL PDRsetFields: simplePipeCage"; fail=1; }
        pdr_pair PDRsetFields_simplePipeCage "$D/cage" pass
    else
        echo "SKIP PDRsetFields_simplePipeCage: no OpenFOAM tutorials found"
    fi
    # Must-fail control: one box moved by 1e-4 in VelaCFD's copy.
    PDR_EDIT="sed -i 's/point (1.6 1.3 0.9)/point (1.6001 1.3 0.9)/' geometry/obstacles0" \
        pdr_pair PDRsetFields_control "$D/blocks" fail
    # Determinism.
    rm -rf "${WORK:?}/pdr/d1" "${WORK:?}/pdr/d2" && cp -r "$D/mixed" "$D/d1" && cp -r "$D/mixed" "$D/d2"
    (cd "$D/d1" && "$BUILD/vela" PDRsetFields >/dev/null 2>&1) && (cd "$D/d2" && "$BUILD/vela" PDRsetFields >/dev/null 2>&1) &&
        diff -r "$D/d1" "$D/d2" >/dev/null &&
        echo "ok   PDRsetFields_determinism" || { echo "FAIL PDRsetFields_determinism"; fail=1; }
    # Refusals.
    CONV_BASE=$D/blocks refused PDRsetFields_legacy PDRsetFields -legacy
    cp -r "$D/blocks" "$D/legacyObs" && echo "legacyObsSpec true;" >>"$D/legacyObs/system/PDRsetFieldsDict"
    CONV_BASE=$D/legacyObs refused PDRsetFields_legacyObsSpec PDRsetFields
    cp -r "$D/blocks" "$D/noTime" && rm -rf "$D/noTime/0"
    CONV_BASE=$D/noTime refused PDRsetFields_noTimeDir PDRsetFields
    cp -r "$D/blocks" "$D/movedMesh" && cp -r "$D/blocks/constant/polyMesh" "$D/movedMesh/0/"
    CONV_BASE=$D/movedMesh refused PDRsetFields_meshInTimeDir PDRsetFields
    CONV_BASE=$D/blocks refused PDRsetFields_parallel PDRsetFields -parallel
    [ -n "${VELA_KEEP:-}" ] || rm -rf "${WORK:?}/pdr"
fi

if [ $fail = 0 ]; then echo "== all mesh conversion checks passed"; else echo "== mesh conversion checks FAILED"; fi
exit $fail
