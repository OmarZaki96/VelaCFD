#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of two OpenFOAM 13 file and mesh-utility rules that
# tutorial Allruns depend on:
# - OpenFOAM 13's mesh utilities overwrite the mesh by default (the
#   setNoOverwrite rule: -noOverwrite writes it to the next time, and
#   -overwrite is accepted as deprecated). Checked with collapseEdges,
#   autoPatch and splitMeshRegions on a small OpenFOAM 13 case.
# - Written files carry a seven-line banner before FoamFile, as OpenFOAM's
#   do: shockFluid/biconic25-55Run35's Allrun keeps the first 17 lines of
#   blockMesh's points file (banner, FoamFile, separator, two blank lines)
#   and appends datToFoam's points.
# Must-fail control: the same collapseEdges call on an OpenFOAM v1912 case
# (no -overwrite) must write a new time directory.
#
# Usage: tests/utilities/of13_mesh_overwrite_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of13_mesh_overwrite_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: of13_mesh_overwrite_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
VELA=$BUILD/vela
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
unset WM_PROJECT_DIR FOAM_TUTORIALS

# case <dir> <version line ("" for OpenFOAM 13)> [application]: a 4x2x1 box whose x = 0.5
# column of cells is 1e-4 thick (its x edges collapse), two cell zones.
mkcase() {
    local d=$1 v=$2 app=${3:-foamRun}
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant"
    hdr() { printf 'FoamFile\n{\n%s    format      ascii;\n    class       dictionary;\n    object      %s;\n}\n' "$v" "$1"; }
    { hdr controlDict; cat <<'X'
application     APP;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  10;
X
    } > "$d/system/controlDict"
    sed -i "s/APP;/$app;/" "$d/system/controlDict"
    { hdr blockMeshDict; cat <<'X'
vertices
(
    (0 0 0) (0.5 0 0) (0.5001 0 0) (1 0 0)
    (0 1 0) (0.5 1 0) (0.5001 1 0) (1 1 0)
    (0 0 1) (0.5 0 1) (0.5001 0 1) (1 0 1)
    (0 1 1) (0.5 1 1) (0.5001 1 1) (1 1 1)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) left (2 2 1) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) left (1 2 1) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) right (2 2 1) simpleGrading (1 1 1)
);
boundary
(
    walls { type wall; faces ((0 8 12 4) (3 7 15 11) (0 1 9 8) (1 2 10 9) (2 3 11 10)
                              (4 12 13 5) (5 13 14 6) (6 14 15 7)
                              (0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)); }
);
X
    } > "$d/system/blockMeshDict"
    { hdr collapseDict; echo "collapseEdgesCoeffs { minimumEdgeLength 1e-3; maximumMergeAngle 5; }"; } \
        > "$d/system/collapseDict"
}

FAILED=""
pass() { echo "   PASS: $1"; }
fail() { echo "   FAILED: $1"; FAILED="$FAILED $2"; }
# Time directories other than 0 (collapseEdges writes 0/pointPriority).
times() { find "$1" -maxdepth 1 -mindepth 1 -type d -name '[0-9]*' ! -name 0 -printf '%f\n' | sort | tr '\n' ' '; }

echo "== work dir: $WORK"
echo "-- banner: seven lines before FoamFile in blockMesh's points file"
C=$WORK/banner
mkcase "$C" ""
(cd "$C" && "$VELA" blockMesh > log.blockMesh 2>&1)
n=$(grep -n '^FoamFile' "$C/constant/polyMesh/points" | head -1 | cut -d: -f1)
if [ "$n" = 8 ] && sed -n '16,17p' "$C/constant/polyMesh/points" | grep -qv .; then
    pass "FoamFile on line 8, lines 16-17 blank"
else
    fail "FoamFile on line $n" banner
fi
# The biconic splice: the first 17 lines and a points list appended.
P=$C/constant/polyMesh/points
cp "$P" "$WORK/points.orig"
sed -n '18,$p' "$WORK/points.orig" | sed '$d' > "$WORK/points.body"
sed -i -ne '1,17p' "$P"
cat "$WORK/points.body" >> "$P"
if (cd "$C" && "$VELA" checkMesh > log.checkMesh 2>&1); then pass "spliced points file reads"; else fail "spliced points file" splice; fi

echo "-- OpenFOAM 13: collapseEdges, autoPatch and splitMeshRegions overwrite by default"
for tool in "collapseEdges" "autoPatch 45" "splitMeshRegions -cellZones"; do
    C=$WORK/of13-${tool%% *}
    mkcase "$C" ""
    (cd "$C" && "$VELA" blockMesh > log.blockMesh 2>&1)
    cp "$C/constant/polyMesh/faces" "$C/faces.before"
    # shellcheck disable=SC2086
    if ! (cd "$C" && "$VELA" $tool > log.tool 2>&1); then
        fail "$tool failed (see $C/log.tool)" "${tool%% *}"
        continue
    fi
    t=$(times "$C")
    if [ -n "$t" ]; then fail "$tool wrote time directories: $t" "${tool%% *}"; else pass "$tool wrote no time directory"; fi
done
C=$WORK/of13-collapseEdges
if grep -q 'Writing collapsed mesh to time 0$' "$C/log.tool"; then
    pass "collapseEdges wrote the mesh at time 0 (constant)"
else
    fail "collapseEdges: $(grep 'Writing collapsed' "$C/log.tool")" collapse-constant
fi
C=$WORK/of13-splitMeshRegions
if [ -f "$C/constant/left/polyMesh/owner" ] && [ -f "$C/constant/right/polyMesh/owner" ]; then
    pass "splitMeshRegions wrote constant/left and constant/right"
else
    fail "splitMeshRegions regions not in constant/" split-constant
fi

echo "-- OpenFOAM 13: collapseEdges -noOverwrite writes the next time"
C=$WORK/of13-noOverwrite
mkcase "$C" ""
(cd "$C" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" collapseEdges -noOverwrite > log.tool 2>&1)
t=$(times "$C")
if [ "$t" = "1 " ] && [ -f "$C/1/polyMesh/faces" ]; then pass "mesh in 1/polyMesh"; else fail "time dirs '$t'" noOverwrite; fi

echo "-- control: an OpenFOAM v1912 case keeps v1912's rule (must FAIL the overwrite check)"
C=$WORK/v1912
mkcase "$C" "    version     2.0;
" icoFoam
(cd "$C" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" collapseEdges > log.tool 2>&1)
t=$(times "$C")
if [ -n "$t" ]; then
    echo "   control: FAILED as it must (v1912 collapseEdges wrote time $t)"
else
    echo "   control: the v1912 case wrote no time directory"
    FAILED="$FAILED control"
fi

if [ -n "$FAILED" ]; then
    echo "== OpenFOAM 13 mesh overwrite validation: FAILED:$FAILED"
    exit 1
fi
echo "== OpenFOAM 13 mesh overwrite validation: PASS"
