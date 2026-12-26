#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela createZones` (OpenFOAM 13's createZones, system/createZonesDict)
# against zone files OpenFOAM 13 wrote for the same cases, stored gzipped in
# tests/utilities/data/createZones (CI installs OpenFOAM v1912, which has no
# createZones). The mesh is made by `vela blockMesh` here and by OpenFOAM
# 13's blockMesh for the reference (the two are bit-identical on these
# blocks); the zone files after the header must be identical.
#
#   generators  two disconnected blocks (12 x 6 x 5 and 12 x 4 x 5 cells):
#               box (min/max, box, boxes, select outside), sphere (points),
#               cylinder (faces), annulus, containsPoints, face (cellFaces
#               all, inner, outer, outerInternal), plane (all and closest),
#               point, union (cells; oriented and unoriented faces),
#               difference, a volume generator over a zone (`zone`,
#               `zones`), `name`, lookup by dictionary, plate and OBJ
#               surfaces
#   binary      the same dictionary with writeFormat binary
#   rerun       createZones run twice (zones replaced in place; lookups of
#               zones read back from the files)
#   baffles     createBaffles with OpenFOAM 13's dictionary (owner and
#               neighbour patches, `type surface`): a cyclic pair from a
#               plane face zone cutting both blocks (OpenFOAM 13 orders the
#               new cyclic faces by walking each of the two regions from a
#               seed face), a plate of wall baffles and a cylinder of wall
#               baffles (searchableSurfaceSelection); the mesh files must
#               hold the same tokens
#   regions     -region air with -dict createZonesDict.air (a bare name, read
#               from system/air): intersection (cells, oriented faces),
#               remove, disk and cylinder surfaces, a radius read from
#               another file with $params!geom/r; zone files and log
#   cylBaffles  createBaffles with a cylinder surface (the faces whose
#               owner-to-neighbour centre segment crosses it, flipped by the
#               surface normal) on a mesh whose vertices #codeStream makes
#               with transformField.H (Rz, transform, pointField append)
#   cyclicPlanes  a wedge with a cyclic pair across its ends: plane zones
#               (a union of planes written by #codeStream from $<label> and
#               $<scalar> variables of another file, dictionaryEntry,
#               dictionary::entries, word(i)), the cells across the cyclics
#               taken from the other side; createBaffles with one wall patch
#               for both sides (settings of an existing patch not used);
#               mesh files against OpenFOAM 13's
#   zeroDimensionalMesh  OpenFOAM 13's one-cell mesh (files and log)
#   splitBaffles  OpenFOAM 13's splitBaffles on the baffles case (the points
#               the two sides of the plate share are duplicated, the cyclic
#               pair joins its cells); mesh files and log against stored
#               ones, also with -noOverwrite (mesh in time 1)
#
# Must-fail controls: the box of the first generator moved by 0.01 and the
# regions case with the disk 0.02 wider must FAIL. MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/create_zones_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "create_zones_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: create_zones_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/createZones"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir format x0
    local c=$1 fmt=$2 x0=$3
    rm -rf "$c"; mkdir -p "$c/system" "$c/constant/geometry"
    { header dictionary controlDict
      echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1; writeFormat $fmt; writePrecision 12;"
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (1 0 0) (1 0.4 0) (0 0.4 0) (0 0 0.6) (1 0 0.6) (1 0.4 0.6) (0 0.4 0.6)
    (0 0.5 0) (1 0.5 0) (1 0.8 0) (0 0.8 0) (0 0.5 0.6) (1 0.5 0.6) (1 0.8 0.6) (0 0.8 0.6)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (12 6 5) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (12 4 5) simpleGrading (1 1 1)
);
boundary
(
    lower { type wall; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOF
    } > "$c/system/blockMeshDict"
    cat > "$c/constant/geometry/tri.obj" <<'EOF'
v 0.61 -0.1 -0.1
v 0.61 0.9 -0.1
v 0.61 -0.1 0.31
v 0.61 0.9 0.31
f 1 2 3
f 4 3 2
EOF
    { header dictionary createZonesDict
      cat <<EOF
boxCell { type box; zoneType cell; min ($x0 0.13 0.11); max (0.62 0.71 0.43); }
boxesOut
{
    type box; zoneType cell; select outside;
    boxes ((0 0 0) (0.31 0.31 0.31) (0.7 0.45 0.2) (1 0.8 0.6));
}
sph { type sphere; zoneType point; centre (0.48 0.37 0.29); radius 0.23; }
cyl { type cylinder; zoneType face; point1 (0.07 0.2 0.3); point2 (0.93 0.6 0.3); radius 0.17; }
ann { type annulus; zoneType cell; point1 (0.5 0.4 -0.1); point2 (0.5 0.4 0.7); outerRadius 0.37; innerRadius 0.19; }
cp { type containsPoints; points ((0.33 0.21 0.17) (0.71 0.55 0.41) (0.5 0.45 0.3)); }
allF { type face; boxCell; }
innerF { type face; cellFaces inner; boxCell; }
outerF { type face; cellFaces outer; ann; }
outerIntF { type face; cellFaces outerInternal; boxCell; }
plane1 { type plane; point (0.43 0 0); normal (1 0 0); }
planeY { type plane; point (0 0.31 0); normal (0 -1 0.2); }
planeC { type plane; point (0.55 0.71 0.2); normal (1 0.1 0); include closest; }
pts { type point; cyl; cp; }
uni { type union; zoneType cell; boxCell; ann; }
uniF { type union; plane1; planeY; }
uniMixed { type union; plane1; cyl; }
dif { type difference; boxesOut; boxCell; }
volZone { type box; zoneType face; min (0 0 0); max (1 0.35 0.6); zone plane1; }
volZones
{
    type sphere; zoneType cell; centre (0.5 0.4 0.3); radius 0.3; select outside;
    zones { ann; boxCell; inline { type box; zoneType cell; min (0 0.5 0); max (0.2 0.8 0.6); } }
}
renamed { type box; zoneType cell; name otherName; box (0.2 0.2 0.2) (0.4 0.4 0.4); }
lookedUp { type union; zoneType cell; otherName { zoneType cell; } cp; }
plate { type surface; surface plate; origin (0.31 0.05 0.05); span (0 0.3 0.45); }
triSurf { type surface; surface triSurface; file "tri.obj"; }
EOF
    } > "$c/system/createZonesDict"
}

setUpBaffles() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/system" "$c/constant"
    { header dictionary controlDict
      echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12;"
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (1 0 0) (1 0.4 0) (0 0.4 0) (0 0 0.6) (1 0 0.6) (1 0.4 0.6) (0 0.4 0.6)
    (0 0.5 0) (1 0.5 0) (1 0.8 0) (0 0.8 0) (0 0.5 0.6) (1 0.5 0.6) (1 0.8 0.6) (0 0.8 0.6)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (12 6 5) simpleGrading (1 1.3 1)
    hex (8 9 10 11 12 13 14 15) (12 4 5) simpleGrading (1 1 1)
);
boundary
(
    walls { type wall; faces ((0 3 2 1) (4 5 6 7) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
    inlet { type patch; faces ((0 4 7 3)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary createZonesDict
      cat <<'EOF'
midFaces { type plane; point (0.43 0 0); normal (1 0 0); }
EOF
    } > "$c/system/createZonesDict"
    { header dictionary createBafflesDict
      cat <<'EOF'
internalFacesOnly true;
baffles
{
    cyc
    {
        type faceZone; zoneName midFaces;
        owner { name cyc0; type cyclic; neighbourPatch cyc1; }
        neighbour { name cyc1; type cyclic; neighbourPatch cyc0; }
    }
    plate
    {
        type surface; surface plate; origin (0.81 0.05 0.1); span (0 0.3 0.3);
        patches
        {
            owner { name plate0; type wall; }
            neighbour { name plate1; type wall; }
        }
    }    cyl
    {
        type surface; surface cylinder; point1 (0.2 0.18 -1); point2 (0.2 0.18 1); radius 0.11;
        owner { name cyl0; type wall; }
        neighbour { name cyl1; type wall; }
    }
}
EOF
    } > "$c/system/createBafflesDict"
}

setUpCylBaffles() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/system" "$c/constant"
    { header dictionary controlDict
      echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12;"
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOF2'
halfWidth 0.5;
vertices #codeStream
{
    codeInclude
    #{
        #include "pointField.H"
        #include "transformField.H"
    #};
    code
    #{
        const pointField corner({point(-$halfWidth, -$halfWidth, 0)});
        pointField points;
        for (label i = 0; i < 4; i++)
        {
            points.append(transform(Rz(degToRad(i*90)), corner));
        }
        points.append(points + vector(0, 0, 0.1));
        os << points;
    #};
};
blocks ( hex (0 1 2 3 4 5 6 7) (17 15 1) simpleGrading (1 1.2 1) );
boundary ( walls { type wall; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); } );
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary createBafflesDict
      cat <<'EOF2'
internalFacesOnly true;
baffles
{
    ring
    {
        type surface; surface cylinder; point1 (0.03 -0.02 -100); point2 (0.03 -0.02 100); radius 0.31;
        owner { name ring1; type patch; }
        neighbour { name ring2; type patch; }
    }
}
EOF2
    } > "$c/system/createBafflesDict"
}

setUpRegions() {  # dir disk-radius
    local c=$1 r=$2
    rm -rf "$c"; mkdir -p "$c/system/air"
    { header dictionary controlDict
      echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12;"
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (1 0 0) (1 0.8 0) (0 0.8 0) (0 0 0.6) (1 0 0.6) (1 0.8 0.6) (0 0.8 0.6)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (14 11 8) simpleGrading (1.2 1 0.9)
);
boundary
(
    walls { type wall; faces ((0 3 2 1) (4 5 6 7) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOF
    } > "$c/system/air/blockMeshDict"
    { header dictionary params
      echo "geom { r $r; }"
    } > "$c/system/air/params"
    { header dictionary createZonesDict.air
      cat <<'EOF'
diskF { type surface; surface disk; origin (0.47 0.41 0.31); normal (0.1 0.2 1); radius $params!geom/r; }
cylF { type surface; surface cylinder; point1 (0.2 0.37 0.1); point2 (0.75 0.4 0.47); radius 0.23; }
boxC { type box; zoneType cell; min (0.1 0.1 0.05); max (0.7 0.6 0.5); }
sphC { type sphere; zoneType cell; centre (0.5 0.4 0.3); radius 0.33; }
both { type intersection; boxC; sphC; }
facesIn { type intersection; cylF; boxF { type box; zoneType face; min (0 0 0); max (0.6 0.8 0.6); } }
gone { type remove; cellZone sphC; faceZones (cylF); }
EOF
    } > "$c/system/air/createZonesDict.air"
}

# A wedge of 0.6 m by 0.2 m, cyclic from y = 0 to y = 0.6: plane zones at
# the layers the code places, and one at y = 0.001 whose only faces are the
# cyclic pair (the cells across seen from this side); the internal faces
# turned into wall baffles.
setUpCyclic() {  # dir
    local c=$1
    rm -rf "$c"; mkdir -p "$c/system"
    { header dictionary controlDict
      echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12;"
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOF'
height 0.6;
radius 0.2;
nLayers 5;
vertices
(
    (0 0 0) (0 $height 0) ($radius 0 -0.01) ($radius $height -0.01) ($radius 0 0.01) ($radius $height 0.01)
);
blocks
(
    hex (1 0 2 3 1 0 4 5) (18 7 1) simpleGrading (1 1 1)
);
boundary
(
    walls { type wall; faces ((2 3 5 4)); }
    bottom { type cyclic; neighbourPatch top; faces ((0 0 2 4)); }
    top { type cyclic; neighbourPatch bottom; faces ((1 1 3 5)); }
    back { type wedge; faces ((0 1 3 2)); }
    front { type wedge; faces ((0 1 5 4)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary createZonesDict
      cat <<'EOF'
layers
{
    type union;
    ends { type plane; point (0 0.001 0); normal (0 1 0); }
    #codeStream
    {
        code
        #{
            const label n = $<label>blockMeshDict!nLayers;
            for (label i = 0; i < n; i++)
            {
                const scalar y = $<scalar>blockMeshDict!height*scalar(2*i + 1)/(2*n) + 0.01*i;
                os << dictionaryEntry
                (
                    word("layer" + word(i)),
                    dict,
                    dictionary::entries("type", "plane", "point", vector(0, y, 0), "normal", vector(0, 1, 0))
                );
            }
        #};
    }
}
EOF
    } > "$c/system/createZonesDict"
    { header dictionary createBafflesDict
      cat <<'EOF'
internalFacesOnly true;
baffles
{
    trays
    {
        type faceZone; zoneName layers;
        owner { name trays; type wall; }
        neighbour { $owner; }
    }
}
EOF
    } > "$c/system/createBafflesDict"
}

ZONES="cellZones faceZones pointZones"
MESH="boundary faces owner neighbour points faceZones cellZones"
CASES="generators binary"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v createZones >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    for k in $CASES; do
        fmt=ascii; [ "$k" = binary ] && fmt=binary
        setUp "$WORK/$k" "$fmt" 0.2
        (cd "$WORK/$k" && blockMesh > log.blockMesh 2>&1 && createZones > log.createZones 2>&1) ||
            { echo "OpenFOAM failed for $k"; exit 1; }
        mkdir -p "$REF/$k"
        for f in $ZONES; do gzip -9 -c "$WORK/$k/constant/polyMesh/$f" > "$REF/$k/$f.gz"; done
        if [ "$k" = generators ]; then
            (cd "$WORK/$k" && createZones > log.createZones2 2>&1) || { echo "OpenFOAM rerun failed"; exit 1; }
            mkdir -p "$REF/rerun"
            for f in $ZONES; do gzip -9 -c "$WORK/$k/constant/polyMesh/$f" > "$REF/rerun/$f.gz"; done
        fi
    done
    setUpBaffles "$WORK/baffles"
    (cd "$WORK/baffles" && blockMesh > log.blockMesh 2>&1 && createZones > log.createZones 2>&1 &&
        createBaffles > log.createBaffles 2>&1) || { echo "OpenFOAM failed for baffles"; exit 1; }
    mkdir -p "$REF/baffles"
    for f in $MESH; do
        [ -f "$WORK/baffles/constant/polyMesh/$f" ] || continue
        gzip -9 -c "$WORK/baffles/constant/polyMesh/$f" > "$REF/baffles/$f.gz"
    done
    sed -n '/^Create time/,$p' "$WORK/baffles/log.createBaffles" | gzip -9n > "$REF/baffles/log.gz"
    (cd "$WORK/baffles" && splitBaffles > log.splitBaffles 2>&1) || { echo "OpenFOAM splitBaffles failed"; exit 1; }
    mkdir -p "$REF/splitBaffles"
    for f in $MESH; do
        [ -f "$WORK/baffles/constant/polyMesh/$f" ] || continue
        gzip -9 -c "$WORK/baffles/constant/polyMesh/$f" > "$REF/splitBaffles/$f.gz"
    done
    sed -n '/^Create time/,$p' "$WORK/baffles/log.splitBaffles" | gzip -9 > "$REF/splitBaffles/log.gz"
    setUpCylBaffles "$WORK/cylBaffles"
    (cd "$WORK/cylBaffles" && blockMesh > log.blockMesh 2>&1 && createBaffles > log.createBaffles 2>&1) ||
        { echo "OpenFOAM failed for cylBaffles"; exit 1; }
    mkdir -p "$REF/cylBaffles"
    for f in $MESH; do
        [ -f "$WORK/cylBaffles/constant/polyMesh/$f" ] || continue
        gzip -9 -n -c "$WORK/cylBaffles/constant/polyMesh/$f" > "$REF/cylBaffles/$f.gz"
    done
    setUpRegions "$WORK/regions" 0.19
    (cd "$WORK/regions" && blockMesh -region air > log.blockMesh 2>&1 &&
        createZones -region air -dict createZonesDict.air > log.createZones 2>&1) ||
        { echo "OpenFOAM failed for regions"; exit 1; }
    mkdir -p "$REF/regions"
    for f in $ZONES; do
        [ -f "$WORK/regions/constant/air/polyMesh/$f" ] || continue
        gzip -9 -c "$WORK/regions/constant/air/polyMesh/$f" > "$REF/regions/$f.gz"
    done
    sed -n '/^Create time/,$p' "$WORK/regions/log.createZones" | gzip -9 > "$REF/regions/log.gz"
    setUpCyclic "$WORK/cyclicPlanes"
    (cd "$WORK/cyclicPlanes" && blockMesh > log.blockMesh 2>&1 && createZones > log.createZones 2>&1 &&
        mkdir -p "$REF/cyclicPlanes/zones" && cp constant/polyMesh/faceZones "$REF/cyclicPlanes/zones/" &&
        createBaffles > log.createBaffles 2>&1) || { echo "OpenFOAM failed for cyclicPlanes"; exit 1; }
    gzip -9n "$REF/cyclicPlanes/zones/faceZones"
    for f in $MESH; do
        [ -f "$WORK/cyclicPlanes/constant/polyMesh/$f" ] || continue
        gzip -9n -c "$WORK/cyclicPlanes/constant/polyMesh/$f" > "$REF/cyclicPlanes/$f.gz"
    done
    rm -rf "$WORK/zeroD" && mkdir -p "$WORK/zeroD/system"
    { header dictionary controlDict
      echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
      echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 6;"
    } > "$WORK/zeroD/system/controlDict"
    (cd "$WORK/zeroD" && zeroDimensionalMesh > log.zeroDimensionalMesh 2>&1) || { echo "OpenFOAM zeroDimensionalMesh failed"; exit 1; }
    mkdir -p "$REF/zeroDimensionalMesh"
    for f in boundary faces owner neighbour points; do
        gzip -9 -c "$WORK/zeroD/constant/polyMesh/$f" > "$REF/zeroDimensionalMesh/$f.gz"
    done
    sed -n '/^Create time/,$p' "$WORK/zeroD/log.zeroDimensionalMesh" | gzip -9 > "$REF/zeroDimensionalMesh/log.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

# The zone file after its header (from the list size on).
body() { sed -n '/^[0-9][0-9]*$/,$p' | sed '/^\/\/ \*/d'; }

compare() {  # reference-case dir -> 0 if every zone file matches
    local ok=0 f
    for f in $ZONES; do
        if ! cmp -s <(gunzip -c "$REF/$1/$f.gz" | body) <(body < "$2/constant/polyMesh/$f"); then
            echo "  $f differs from OpenFOAM 13's:"
            diff <(gunzip -c "$REF/$1/$f.gz" | body) <(body < "$2/constant/polyMesh/$f") | head -10 || true
            ok=1
        else
            echo "  $f identical"
        fi
    done
    return $ok
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1) ||
        { echo "vela failed in $1"; tail -5 "$1/log.createZones"; exit 1; }
}

fail=0
for k in $CASES; do
    fmt=ascii; [ "$k" = binary ] && fmt=binary
    setUp "$WORK/$k" "$fmt" 0.2
    runVela "$WORK/$k"
    echo "== $k"
    if compare "$k" "$WORK/$k"; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

echo "== rerun"
(cd "$WORK/generators" && "$BUILD/vela" createZones > log.createZones2 2>&1) || { echo "vela rerun failed"; exit 1; }
if compare rerun "$WORK/generators"; then echo "PASS rerun"; else echo "FAIL rerun"; fail=1; fi

# The tokens of a mesh file after its header (list layouts differ:
# OpenFOAM 13 writes word lists one per line).
tokens() { sed '1,/^}/d' | sed 's|//.*||' | tr -s ' \n\t' ' ' | sed 's/List<[a-z]*> //g; s/ *( */(/g; s/ *) */)/g'; }

echo "== baffles"
setUpBaffles "$WORK/baffles"
(cd "$WORK/baffles" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1 &&
    "$BUILD/vela" createBaffles > log.createBaffles 2>&1) || { echo "vela failed for baffles"; tail -5 "$WORK/baffles"/log.*; exit 1; }
bok=0
for f in $MESH; do
    if [ ! -f "$REF/baffles/$f.gz" ]; then
        if [ -f "$WORK/baffles/constant/polyMesh/$f" ]; then echo "  $f written (OpenFOAM 13 writes none)"; bok=1; fi
        continue
    fi
    if [ ! -f "$WORK/baffles/constant/polyMesh/$f" ]; then echo "  $f missing"; bok=1; continue; fi
    if [ "$(gunzip -c "$REF/baffles/$f.gz" | tokens)" = "$(tokens < "$WORK/baffles/constant/polyMesh/$f")" ]; then
        echo "  $f same tokens"
    else
        echo "  $f differs from OpenFOAM 13's"; bok=1
    fi
done
if cmp -s <(gunzip -c "$REF/baffles/log.gz") <(sed -n '/^Create time/,$p' "$WORK/baffles/log.createBaffles"); then
    echo "  log identical"
else
    echo "  log differs:"; diff <(gunzip -c "$REF/baffles/log.gz") <(sed -n '/^Create time/,$p' "$WORK/baffles/log.createBaffles") | head -5 || true; bok=1
fi
if [ "$bok" = 0 ]; then echo "PASS baffles"; else echo "FAIL baffles"; fail=1; fi

meshSame() {  # reference dir, polyMesh dir -> prints and returns 1 on a difference
    local f r=0
    for f in $MESH; do
        if [ ! -f "$1/$f.gz" ]; then
            if [ -f "$2/$f" ]; then echo "  $f written (OpenFOAM 13 writes none)"; r=1; fi
            continue
        fi
        if [ ! -f "$2/$f" ]; then echo "  $f missing"; r=1; continue; fi
        if [ "$(gunzip -c "$1/$f.gz" | tokens)" = "$(tokens < "$2/$f")" ]; then
            echo "  $f same tokens"
        else
            echo "  $f differs from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

echo "== splitBaffles"
cp -r "$WORK/baffles" "$WORK/baffles1"
sok=0
(cd "$WORK/baffles" && "$BUILD/vela" splitBaffles > log.splitBaffles 2>&1) || { echo "vela splitBaffles failed"; tail -3 "$WORK/baffles/log.splitBaffles"; exit 1; }
meshSame "$REF/splitBaffles" "$WORK/baffles/constant/polyMesh" || sok=1
if cmp -s <(gunzip -c "$REF/splitBaffles/log.gz") "$WORK/baffles/log.splitBaffles"; then echo "  log identical"; else
    echo "  log differs:"; diff <(gunzip -c "$REF/splitBaffles/log.gz") "$WORK/baffles/log.splitBaffles" | head -5 || true; sok=1; fi
(cd "$WORK/baffles1" && "$BUILD/vela" splitBaffles -noOverwrite > log.splitBaffles 2>&1) || { echo "vela splitBaffles -noOverwrite failed"; exit 1; }
echo "  -noOverwrite:"
meshSame "$REF/splitBaffles" "$WORK/baffles1/1/polyMesh" || sok=1
grep -q "^Writing mesh to time 1$" "$WORK/baffles1/log.splitBaffles" || { echo "  -noOverwrite log has no 'Writing mesh to time 1'"; sok=1; }
if [ "$sok" = 0 ]; then echo "PASS splitBaffles"; else echo "FAIL splitBaffles"; fail=1; fi

runRegions() {  # dir disk-radius -> 0 when zone files and log match
    local c=$1 f r=0
    setUpRegions "$c" "$2"
    (cd "$c" && "$BUILD/vela" blockMesh -region air > log.blockMesh 2>&1 &&
        "$BUILD/vela" createZones -region air -dict createZonesDict.air > log.createZones 2>&1) ||
        { echo "  vela failed"; tail -3 "$c/log.createZones"; return 1; }
    for f in $ZONES; do
        if [ ! -f "$REF/regions/$f.gz" ]; then
            [ ! -f "$c/constant/air/polyMesh/$f" ] || { echo "  $f written (OpenFOAM 13 writes none)"; r=1; }
            continue
        fi
        if cmp -s <(gunzip -c "$REF/regions/$f.gz" | body) <(body < "$c/constant/air/polyMesh/$f"); then
            echo "  $f identical"
        else
            echo "  $f differs from OpenFOAM 13's"; r=1
        fi
    done
    cmp -s <(gunzip -c "$REF/regions/log.gz") <(sed -n '/^Create time/,$p' "$c/log.createZones") && echo "  log identical" ||
        { echo "  log differs"; r=1; }
    return $r
}

echo "== cylBaffles (createBaffles with a cylinder surface)"
setUpCylBaffles "$WORK/cylBaffles"
(cd "$WORK/cylBaffles" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createBaffles > log.createBaffles 2>&1) || { echo "vela failed for cylBaffles"; tail -5 "$WORK/cylBaffles"/log.*; exit 1; }
if meshSame "$REF/cylBaffles" "$WORK/cylBaffles/constant/polyMesh"; then echo "PASS cylBaffles"; else echo "FAIL cylBaffles"; fail=1; fi

echo "== regions"
if runRegions "$WORK/regions" 0.19; then echo "PASS regions"; else echo "FAIL regions"; fail=1; fi

echo "== cyclicPlanes"
cok=0
setUpCyclic "$WORK/cyclicPlanes"
(cd "$WORK/cyclicPlanes" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" createZones > log.createZones 2>&1) || { echo "vela createZones failed"; tail -5 "$WORK/cyclicPlanes/log.createZones"; exit 1; }
if cmp -s <(gunzip -c "$REF/cyclicPlanes/zones/faceZones.gz" | body) <(body < "$WORK/cyclicPlanes/constant/polyMesh/faceZones"); then
    echo "  faceZones identical"
else
    echo "  faceZones differs from OpenFOAM 13's"; cok=1
fi
(cd "$WORK/cyclicPlanes" && "$BUILD/vela" createBaffles > log.createBaffles 2>&1) ||
    { echo "vela createBaffles failed"; tail -5 "$WORK/cyclicPlanes/log.createBaffles"; exit 1; }
meshSame "$REF/cyclicPlanes" "$WORK/cyclicPlanes/constant/polyMesh" || cok=1
if [ "$cok" = 0 ]; then echo "PASS cyclicPlanes"; else echo "FAIL cyclicPlanes"; fail=1; fi

echo "== zeroDimensionalMesh"
rm -rf "$WORK/zeroD" && mkdir -p "$WORK/zeroD/system"
{ header dictionary controlDict
  echo "application foamRun; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;"
  echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 6;"
} > "$WORK/zeroD/system/controlDict"
(cd "$WORK/zeroD" && "$BUILD/vela" zeroDimensionalMesh > log.zeroDimensionalMesh 2>&1) || { echo "vela zeroDimensionalMesh failed"; exit 1; }
zok=0
for f in boundary faces owner neighbour points; do
    if [ "$(gunzip -c "$REF/zeroDimensionalMesh/$f.gz" | tokens)" = "$(tokens < "$WORK/zeroD/constant/polyMesh/$f")" ]; then
        echo "  $f same tokens"
    else
        echo "  $f differs from OpenFOAM 13's"; zok=1
    fi
done
cmp -s <(gunzip -c "$REF/zeroDimensionalMesh/log.gz") "$WORK/zeroD/log.zeroDimensionalMesh" && echo "  log identical" || { echo "  log differs"; zok=1; }
if [ "$zok" = 0 ]; then echo "PASS zeroDimensionalMesh"; else echo "FAIL zeroDimensionalMesh"; fail=1; fi

echo "== must-fail control (splitBaffles output against createBaffles reference)"
if meshSame "$REF/baffles" "$WORK/baffles/constant/polyMesh" > "$WORK/split-control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the duplicated points"; fail=1
else
    echo "PASS splitBaffles must-fail control"
fi

echo "== must-fail control (box moved by 0.01)"
setUp "$WORK/control" ascii 0.21
runVela "$WORK/control"
if compare generators "$WORK/control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved box"; fail=1
else
    echo "PASS must-fail control"
fi

echo "== must-fail control (regions, disk 0.02 wider)"
if runRegions "$WORK/regions-control" 0.21 > "$WORK/regions-control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the wider disk"; fail=1
else
    echo "PASS regions must-fail control"
fi

[ "$fail" = 0 ] && echo "== createZones validation: PASS" || { echo "== createZones validation: FAIL"; exit 1; }
