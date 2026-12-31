#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's extrudeMesh (its log: the extrudeModel coefficients,
# the source case's switches, bounding box, merge distance and edge
# collapse counts; surfaces read through v2412's VTK reader, whose debug
# log is on by default) against the files and logs v2412 wrote for the
# same synthetic case (stored gzipped in tests/utilities/data/extrudeMesh2412;
# CI has no v2412). The case is make_decompose_par2412_cases.py's "cyclic"
# (graded blocks; its cyclics made a wall and a patch), meshed by
# `vela blockMesh`:
#   normal    patch front, linearNormal, 3 layers, expansion 1.2
#   direction patch back, linearDirection, mergeTol 0
#   wedge     patch front, wedge about an axis off the mesh
#   wedgeOff  patch back (off the plane through the origin), wedge, with
#             nLayers 3 (v2412 warns and makes one)
#   mesh      constructFrom mesh on patch top (cellSet addedCells)
#   source    patch front of a source case in a sub-directory whose
#             writePrecision (12) the log follows
#   surface   a legacy VTK surface (points, polygons, point normals,
#             texture coordinates, cell scalars and a FIELD array)
#   polyArc   the polyline model along line, arc, line edges (a zero
#             "region" FIELD in the VTK file; the start off the surface, so
#             v2412 warns for each point)
#   polySpline the polyline model along one spline edge, expansion 1.1
#   zones     patch front with flipNormals, the side faces taking the
#             faceZones of the boundary faces next to the patch (one with
#             flips): v2412 sets each side face's flip from the source
#             face's against the mesh edge from its lower point label
#   fzBox     constructFrom mesh from sourceFaceZones: the faces around a
#             box of cells (oriented away from it, some flipped, some on the
#             walls, across the two cellZones), one layer grown outwards
#             into the mesh (the cells outside take the new points)
#   fzPlane   the same from a regular expression matching a faceZone
#             across the mesh (all faces flipped), 2 layers, expansion 1.2
# Every file of the case (from its FoamFile line on) and the log from
# "Create time" on (the case path written as CASE) must be identical.
# Extruding a patch next to the cyclics (v2412 aborts) must be refused.
# Must-fail controls: the case with one vertex of "cyclic" moved by 0.01
# must FAIL; wedgeOff with VELA_EXTRUDE_WEDGE_PROJECT=1 (the point's normal
# component dropped first) must FAIL. MAKE_REFERENCE=1 with v2412 sourced
# rewrites the reference.
# EXTRUDE_ESI=2212 or 2406 runs the surface steps (v2412's rules hold for
# them from v2206) with the case's banner set to that release, against
# tests/utilities/data/extrudeMeshEsi/<release> (MAKE_REFERENCE=1 with that
# release sourced).
#
# Usage: tests/utilities/extrude_mesh2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "extrude_mesh2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: extrude_mesh2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/extrudeMesh2412"
ESI=${EXTRUDE_ESI:-}
case $ESI in
    "") ;;
    2212 | 2406) REF="$HERE/data/extrudeMeshEsi/$ESI" ;;
    *) echo "EXTRUDE_ESI must be 2212 or 2406"; exit 1 ;;
esac
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

EXTRUDE=("$BUILD/vela" extrudeMesh)
[ "${MAKE_REFERENCE:-}" = 1 ] && EXTRUDE=(extrudeMesh)

STEPS="normal direction wedge wedgeOff mesh surface source polyArc polySpline zones fzBox fzPlane"
[ -n "$ESI" ] && STEPS="surface polyArc polySpline"

dictOf() {  # step -> extrudeMeshDict entries
    echo 'FoamFile { version 2.0; format ascii; class dictionary; object extrudeMeshDict; }'
    case $1 in
        normal) echo 'constructFrom patch; sourceCase "<case>"; sourcePatches (front); exposedPatchName back;
extrudeModel linearNormal; nLayers 3; expansionRatio 1.2; linearNormalCoeffs { thickness 0.4; }
flipNormals false; mergeFaces false;' ;;
        direction) echo 'constructFrom patch; sourceCase "<case>"; sourcePatches (back); exposedPatchName front;
extrudeModel linearDirection; nLayers 2; direction (0.1 0.2 1); thickness 0.3;
flipNormals false; mergeFaces false; mergeTol 0;' ;;
        wedge) echo 'constructFrom patch; sourceCase "<case>"; sourcePatches (front); exposedPatchName back;
extrudeModel wedge; sectorCoeffs { point (0 -0.5 0); axis (1 0 0); angle 5; }
flipNormals false; mergeFaces false;' ;;
        wedgeOff) echo 'constructFrom patch; sourceCase "<case>"; sourcePatches (back); exposedPatchName front;
extrudeModel wedge; nLayers 3; sectorCoeffs { point (0 -0.5 0); axis (1 0 0); angle 5; }
flipNormals false; mergeFaces false;' ;;
        mesh) echo 'constructFrom mesh; sourceCase "<case>"; sourcePatches (top);
extrudeModel linearNormal; nLayers 2; expansionRatio 1; linearNormalCoeffs { thickness 0.3; }
flipNormals false; mergeFaces false;' ;;
        source) echo 'constructFrom patch; sourceCase "source"; sourcePatches (front); exposedPatchName back;
extrudeModel linearNormal; nLayers 2; expansionRatio 1.3; linearNormalCoeffs { thickness 0.123456789123; }
flipNormals false; mergeFaces false;' ;;
        polyArc) echo 'constructFrom surface; surface "<constant>/triSurface/plate.vtk";
extrudeModel polyline; nLayers 8; expansionRatio 1; mergeTol 0; flipNormals false; mergeFaces false;
polylineCoeffs { vertices 4 ((1.5 1 0) (1.5 1 1) (1.5 0 2) (1.5 -1 2));
    edges (line 0 1 arc 1 2 (1.5 0.7071067811865476 1.7071067811865475) line 2 3); toleranceCheck 1e-6; }' ;;
        polySpline) echo 'constructFrom surface; surface "<constant>/triSurface/plate.vtk";
extrudeModel polyline; nLayers 5; expansionRatio 1.1; flipNormals false; mergeFaces false;
polylineCoeffs { vertices ((1.5 1 0) (1.5 -1 2)); edges (spline 0 1 ((1.5 1 0.5) (1.5 0.8 1.5) (1.5 0 2))); }' ;;
        zones) echo 'constructFrom patch; sourceCase "<case>"; sourcePatches (front); exposedPatchName back;
extrudeModel linearNormal; nLayers 2; expansionRatio 1; linearNormalCoeffs { thickness 0.2; }
flipNormals true; mergeFaces false;' ;;
        fzBox) echo 'constructFrom mesh; sourceCase "<case>"; sourceFaceZones (zBox);
extrudeModel linearNormal; linearNormalCoeffs { thickness 0.05; } flipNormals false; mergeFaces false;' ;;
        fzPlane) echo 'constructFrom mesh; sourceCase "<case>"; sourceFaceZones ("zP.*");
extrudeModel linearNormal; nLayers 2; expansionRatio 1.2; linearNormalCoeffs { thickness 0.1; }
flipNormals false; mergeFaces false;' ;;
        surface) echo 'constructFrom surface; surface "<constant>/triSurface/plate.vtk";
extrudeModel linearNormal; nLayers 2; expansionRatio 1.1; linearNormalCoeffs { thickness 0.25; }
flipNormals false; mergeFaces false;' ;;
    esac
}

writeVtk() {  # file: a 3 x 2 quad plate with one quad split in two triangles
    cat > "$1" << 'EOF'
# vtk DataFile Version 4.0
vtk output
ASCII
DATASET POLYDATA
POINTS 12 float
0 0 0 1 0 0.1 2 0 0 3 0 0.2
0 1 0 1 1 0 2 1 0.1 3 1 0
0 2 0.1 1 2 0 2 2 0 3 2 0.1
POLYGONS 7 33
4 0 1 5 4
4 1 2 6 5
4 2 3 7 6
4 4 5 9 8
4 5 6 10 9
3 6 7 11
3 6 11 10
CELL_DATA 7
SCALARS height float 1
LOOKUP_TABLE default
0 1 2 3 4 5 6
FIELD FieldData 1
cellId 1 7 int
0 0 0 1 1 1 1
POINT_DATA 12
NORMALS Normals float
0 0 1 0 0 1 0 0 1 0 0 1
0 0 1 0 0 1 0 0 1 0 0 1
0 0 1 0 0 1 0 0 1 0 0 1
TEXTURE_COORDINATES TCoords 2 float
0 0 1 0 2 0 3 0 0 1 1 1 2 1 3 1 0 2 1 2 2 2 3 2
EOF
}

prepare() {  # generated cases dir, copy, step[, keep cyclics] -> meshed copy
    local c=$2
    rm -rf "$c" && cp -r "$1/cyclic" "$c"
    # (v2412 aborts when side faces would go to a cyclic: walls instead.)
    if [ -z "$4" ]; then
        sed -i 's/type cyclic; neighbourPatch right;/type wall;/; s/type cyclic; neighbourPatch left;/type patch;/' \
            "$c/system/blockMeshDict"
    fi
    rm -rf "$c/0" "$c/system/finite-area" "$c/args" "$c/faMesh" "$c/post.py"
    # (v2412 reads system/fvSchemes in full.)
    cat >> "$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    rm -f "$c"/log.*
    dictOf "$3" > "$c/system/extrudeMeshDict"
    if [ -n "$ESI" ]; then
        sed -i "s/Version:  v2412/Version:  v$ESI/" "$c"/system/* "$c"/constant/polyMesh/* 2> /dev/null || true
        printf '%s\n' "/*--------------------------------*- C++ -*----------------------------------*\\" \
            "| =========                 |                                                 |" \
            "|  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |" \
            "|   \\\\    /   O peration     | Version:  v$ESI                                 |" \
            "\\*---------------------------------------------------------------------------*/" \
            | cat - "$c/system/extrudeMeshDict" > "$c/system/emd" && mv "$c/system/emd" "$c/system/extrudeMeshDict"
    fi
    if [ "$3" = source ]; then
        # The source case in a sub-directory, at writePrecision 12 (the
        # log then follows it, the case's controlDict says 6).
        cp -r "$c" "$c.src" && mv "$c.src" "$c/source"
        sed -i 's/^writePrecision .*/writePrecision  12;/' "$c/source/system/controlDict"
        rm -rf "$c/constant/polyMesh" "$c/source/system/extrudeMeshDict"
    fi
    if [ "$3" = zones ]; then
        cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name tb; type faceSet; action new; source patchToFace; patch top; }
    { name tb; type faceSet; action add; source patchToFace; patch bottom; }
    { name lr; type faceSet; action new; source patchToFace; patch left; }
    { name lr; type faceSet; action add; source patchToFace; patch right; }
    { name none; type cellSet; action new; source boxToCell; box (10 10 10) (11 11 11); }
    { name zTB; type faceZoneSet; action new; source setToFaceZone; faceSet tb; }
    { name zLR; type faceZoneSet; action new; source setsToFaceZone; faceSet lr; cellSet none; }
);
EOF
        (cd "$c" && "$BUILD/vela" topoSet > log.topoSet 2>&1)
        rm -f "$c"/log.* && rm -rf "$c/constant/polyMesh/sets"
    fi
    case $3 in fz*)
        cat > "$c/system/topoSetDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name box; type cellSet; action new; source boxToCell; box (1.9 -1 -1) (2.9 0.6 0.35); }
    { name boxF; type faceSet; action new; source cellToFace; set box; option outside; }
    { name zBox; type faceZoneSet; action new; source setsToFaceZone; faceSet boxF; cellSet box; }
    { name hi; type cellSet; action new; source boxToCell; box (2.5 -1 -1) (9 9 9); }
    { name pl; type faceSet; action new; source boxToFace; box (2.49 -1 -1) (2.51 9 9); }
    { name zPlane; type faceZoneSet; action new; source setsToFaceZone; faceSet pl; cellSet hi; }
);
EOF
        (cd "$c" && "$BUILD/vela" topoSet > log.topoSet 2>&1)
        rm -f "$c"/log.* && rm -rf "$c/constant/polyMesh/sets"
        ;;
    esac
    if [ "$3" = surface ]; then
        mkdir -p "$c/constant/triSurface"
        writeVtk "$c/constant/triSurface/plate.vtk"
        rm -rf "$c/constant/polyMesh"
    fi
    case $3 in poly*)
        mkdir -p "$c/constant/triSurface"
        sed -n '1,/^3 6 11 10$/p' <(writeVtk /dev/stdout) > "$c/constant/triSurface/plate.vtk"
        printf '%s\n' 'CELL_DATA 7' 'FIELD attributes 1' 'region 1 7 float' '0 0 0 0 0 0 0' \
            >> "$c/constant/triSurface/plate.vtk"
        rm -rf "$c/constant/polyMesh"
        ;;
    esac
}

logBody() {  # log, case dir -> the log from "Create time" on, the case's
    # absolute path written as CASE
    sed -n '/^Create time/,$p' "$1" | sed "s|$2|CASE|g"
}

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c
    mkdir -p "$o"
    for s in $STEPS; do
        c=$o/$s.case
        prepare "$g" "$c" "$s"
        (cd "$c" && "${EXTRUDE[@]}" > log.extrudeMesh 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$c" "$o/$s" .
        logBody "$c/log.extrudeMesh" "$c" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v extrudeMesh > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.extrudeMesh; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

if [ -z "$ESI" ]; then
echo "== a patch next to cyclics (v2412 aborts in polyTopoChange) must be refused"
prepare "$WORK/cases" "$WORK/refuse" normal keep
rc=0
(cd "$WORK/refuse" && "${EXTRUDE[@]}" > log.extrudeMesh 2>&1) || rc=$?
if [ $rc = 2 ]; then echo "PASS refused: $(tail -n 1 "$WORK/refuse/log.extrudeMesh")"; else echo "FAIL: exit $rc, not refused"; fail=1; fi
fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ -z "$ESI" ]; then
echo "== must-fail control (wedgeOff, VELA_EXTRUDE_WEDGE_PROJECT=1)"
prepare "$WORK/cases" "$WORK/wedge-ctl.case" wedgeOff
(cd "$WORK/wedge-ctl.case" && VELA_EXTRUDE_WEDGE_PROJECT=1 "${EXTRUDE[@]}" > log.extrudeMesh 2>&1) || true
python3 "$HERE/case_bundle.py" "$WORK/wedge-ctl.case" "$WORK/wedge-ctl" . > /dev/null 2>&1 || true
if cmp -s <(gunzip -c "$REF/wedgeOff.gz") "$WORK/wedge-ctl"; then
    echo "must-fail control PASSED: the projection changes nothing"; fail=1
else
    echo "PASS must-fail control"
fi
fi

if [ "$fail" = 0 ]; then echo "== extrudeMesh${ESI:-2412} validation: PASS"; else echo "== extrudeMesh${ESI:-2412} validation: FAIL"; exit 1; fi
