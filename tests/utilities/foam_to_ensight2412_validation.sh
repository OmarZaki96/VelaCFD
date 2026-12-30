#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's foamToEnsight (one EnSight case per region under
# EnSight/<region>/, the geometry in data/constant/geometry, one part per
# non-empty cellZone after the unzoned cells, data directories numbered by
# each time's uniform/time index, "filename numbers" when those are not
# 0..n-1, a time without uniform/time skipped, the v2412 log) against the
# files and logs v2412 wrote for the same synthetic case (stored in
# tests/utilities/data/foamToEnsight2412; CI has no v2412). The case: a
# 4x3x2 blockMesh box with cellZone "left" (x < 0.5) and the empty zone
# "none", copied to the regions fluid, data and solid (regionProperties),
# times 0, 0.5 (index 3), 0.75 (no uniform/time) and 1 (index 6), T and U
# with per-cell values. Steps:
#   all      -allRegions
#   regions  -regions '(solid "fl.*")' -time '0.5:'
#   single   the default region (the box in constant/polyMesh), -noZero
#   ascii    -region solid -ascii -no-boundary
# Every EnSight file and the log from its options lines on (memory and
# seconds written as N) must be identical.
# Must-fail control: the same steps with one value of 1/fluid/T changed
# must FAIL.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/foam_to_ensight2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foam_to_ensight2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foam_to_ensight2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foamToEnsight2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

FTE=("$BUILD/vela" foamToEnsight)
[ "${MAKE_REFERENCE:-}" = 1 ] && FTE=(foamToEnsight)

STEPS="all regions single ascii"

banner() {
    cat << 'EOF'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
EOF
}

dict() {  # object [class] [location]
    banner
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n' "${2:-dictionary}"
    [ -n "$3" ] && printf '    location    "%s";\n' "$3"
    printf '    object      %s;\n}\n\n' "$1"
}

fields() {  # dir region-tag time-value control
    python3 - "$1" "$2" "$3" "$4" << 'EOF'
import sys
d, tag, t, control = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4] == "1"
import os
BANNER = open(os.environ["BANNER_FILE"]).read()
def head(cls, obj):
    return BANNER + ("FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
                     "    class       %s;\n    object      %s;\n}\n\n") % (cls, obj)
n = 24
T = [300 + 10 * tag + 0.25 * c + t for c in range(n)]
if control:
    T[5] += 1e-3
U = [(0.1 * c, -0.05 * c + t, tag + 0.5) for c in range(n)]
bT = "".join("    %s { type fixedValue; value uniform %g; }\n" % (p, 290 + i + tag)
             for i, p in enumerate(["left", "right", "walls"]))
bU = "".join("    %s { type fixedValue; value uniform (%g 0 0); }\n" % (p, i + tag)
             for i, p in enumerate(["left", "right", "walls"]))
with open(d + "/T", "w") as f:
    f.write(head("volScalarField", "T") + "dimensions [0 0 0 1 0 0 0];\n\ninternalField nonuniform List<scalar>\n%d\n(\n" % n
            + "".join("%.10g\n" % v for v in T) + ")\n;\n\nboundaryField\n{\n" + bT + "}\n")
with open(d + "/U", "w") as f:
    f.write(head("volVectorField", "U") + "dimensions [0 1 -1 0 0 0 0];\n\ninternalField nonuniform List<vector>\n%d\n(\n" % n
            + "".join("(%.10g %.10g %.10g)\n" % v for v in U) + ")\n;\n\nboundaryField\n{\n" + bU + "}\n")
EOF
}

uniformTime() {  # dir value index
    mkdir -p "$1/uniform"
    { dict time dictionary "$(basename "$1")/uniform"
      printf 'value           %s;\n\nname            "%s";\n\nindex           %s;\n\ndeltaT          0.25;\n\ndeltaT0         0.25;\n' \
          "$2" "$2" "$3"; } > "$1/uniform/time"
}

makeCase() {  # dir control
    local c=$1
    rm -rf "${c:?}" && mkdir -p "$c/system" "$c/constant"
    banner > "$WORK/.banner"
    export BANNER_FILE="$WORK/.banner"
    { dict controlDict
      printf 'application foamToEnsight;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\n'
      printf 'deltaT 0.25;\nwriteControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 6;\n'
      printf 'timeFormat general;\ntimePrecision 6;\n'; } > "$c/system/controlDict"
    { dict fvSchemes
      printf 'ddtSchemes { default Euler; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\n'
      printf 'laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\n'
      printf 'snGradSchemes { default corrected; }\n'; } > "$c/system/fvSchemes"
    { dict fvSolution; printf '\n'; } > "$c/system/fvSolution"
    { dict blockMeshDict
      cat << 'EOF'
vertices ((0 0 0) (1 0 0) (1 0.6 0) (0 0.6 0) (0 0 0.4) (1 0 0.4) (1 0.6 0.4) (0 0.6 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (4 3 2) simpleGrading (1 1 1));
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { dict topoSetDict
      cat << 'EOF'
actions
(
    { name left; type cellZoneSet; action new; source boxToCell; box (-1 -1 -1) (0.5 1 1); }
    { name none; type cellZoneSet; action new; source boxToCell; box (5 5 5) (6 6 6); }
);
EOF
    } > "$c/system/topoSetDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1)
    { dict regionProperties dictionary constant
      printf 'regions\n(\n    fluid (fluid data)\n    solid (solid)\n);\n'; } > "$c/constant/regionProperties"
    local r t tag=0
    for r in fluid data solid; do
        mkdir -p "$c/constant/$r" "$c/system/$r"
        cp -r "$c/constant/polyMesh" "$c/constant/$r/"
        cp "$c/system/fvSchemes" "$c/system/fvSolution" "$c/system/$r/"
        tag=$((tag + 1))
        for t in 0 0.5 0.75 1; do
            mkdir -p "$c/$t/$r"
            fields "$c/$t/$r" "$tag" "$t" "$([ "$t$r" = 1fluid ] && echo "$2" || echo 0)"
        done
    done
    for t in 0 0.5 0.75 1; do fields "$c/$t" 0 "$t" 0; done
    uniformTime "$c/0.5" 0.5 3
    uniformTime "$c/1" 1 6
}

run() {  # case step -> runs foamToEnsight into EnSight + log.<step>
    local c=$1 s=$2 args=()
    case $s in
        all) args=(-allRegions) ;;
        regions) args=(-regions '(solid "fl.*")' -time '0.5:') ;;
        single) args=(-noZero) ;;
        ascii) args=(-region solid -ascii -no-boundary) ;;
    esac
    rm -rf "${c:?}/EnSight"
    (cd "$c" && "${FTE[@]}" "${args[@]}" > "log.$s" 2>&1) || { cat "$c/log.$s"; return 1; }
}

normLog() {  # log -> from the options lines on, numbers of memory/seconds as N
    sed -n '/^internal: /,$p' "$1" |
        sed -E 's/[0-9.]+ kB/N kB/g; s/in [0-9.e-]+ s/in N s/g; s/End: [0-9.e-]+ s/End: N s/'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}" && mkdir -p "$REF"
    makeCase "$WORK/ref/box" 0
    for s in $STEPS; do
        run "$WORK/ref/box" "$s"
        mkdir -p "$REF/$s"
        cp -r "$WORK/ref/box/EnSight" "$REF/$s/"
        normLog "$WORK/ref/box/log.$s" > "$REF/$s/log"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # control -> 0 if every step matches
    local c="$WORK/case$1/box" bad=0 s
    makeCase "$c" "$1"
    for s in $STEPS; do
        run "$c" "$s" || { bad=1; continue; }
        if ! diff -r "$REF/$s/EnSight" "$c/EnSight" > "$WORK/diff.$s.$1" 2>&1; then
            echo "  $s: EnSight files differ"; head -5 "$WORK/diff.$s.$1"; bad=1
        fi
        if ! diff "$REF/$s/log" <(normLog "$c/log.$s") > "$WORK/logdiff.$s.$1"; then
            echo "  $s: log differs"; head -10 "$WORK/logdiff.$s.$1"; bad=1
        fi
        [ "$1" = 0 ] && [ "$bad" = 0 ] && echo "  $s: identical"
    done
    return $bad
}

echo "== foamToEnsight v2412 forms"
compare 0 || { echo "FAILED"; exit 1; }
echo "== must-fail control (one value of 1/fluid/T changed)"
if compare 1 > "$WORK/control.log" 2>&1; then
    cat "$WORK/control.log"; echo "control did not fail"; exit 1
fi
echo "  control failed as required"
echo "foamToEnsight v2412 validation passed"
