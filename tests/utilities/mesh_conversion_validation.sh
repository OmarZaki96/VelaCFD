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
# Must-fail controls: the inside-out Gmsh mesh converted by VelaCFD with
# -keepOrientation against OpenFOAM without it, and the elbow converted by
# VelaCFD with -scale 1.001, must FAIL. Refusals: binary Gmsh files,
# point/line elements in Gmsh format 4, binary Fluent sections and
# polyhedral Fluent cells must stop VelaCFD with an error. Determinism: two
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
# compares constant/. expect = pass | fail. VELA_EXTRA adds VelaCFD-only args.
conv_pair() {  # name expect converter args...
    local name=$1 expect=$2 conv=$3
    shift 3
    rm -rf "${WORK:?}/${name:?}.of" "${WORK:?}/${name:?}.vela"
    cp -r "$BASE" "$WORK/$name.of"
    cp -r "$BASE" "$WORK/$name.vela"
    # shellcheck disable=SC2086
    (cd "$WORK/$name.vela" && "$BUILD/vela" "$conv" ${VELA_EXTRA:-} "$@" >log.conv 2>&1) || {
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
    rm -rf "${WORK:?}/${name:?}.vela" && cp -r "$BASE" "$WORK/$name.vela"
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

if [ $fail = 0 ]; then echo "== all mesh conversion checks passed"; else echo "== mesh conversion checks FAILED"; fi
exit $fail
