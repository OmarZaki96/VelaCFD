#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the utility rules of the ESI releases between v1912
# and v2412. A case from such a release gets each v2412 rule from the
# release that introduced it (io::esiSince). The case is a graded 2-D
# channel (30x12 cells); the compared utilities:
#  - topoSet (box, cylinder, cylinder annulus, sphere, patch, face and
#    nearest sources, a cellZoneSet, a subtraction): sets and zones list
#    their elements in hash order from v2006 (v1912: sorted); a set read
#    back for the subtraction goes into a table of 128 before v2406.
#  - topoSet in a binary case: the set files' header says binary from v2006
#    (the labels are text in every release).
#  - checkMesh -writeFields '(nonOrthoAngle cellVolume)': written from
#    v2006 (v1912 has no -writeFields).
#  - foamToEnsight: the v2412 converter from v2106, whose case file names
#    the release ("Written by OpenFOAM v2106").
#  - setExprFields: from v2112 only the cells (and coupled patches) are
#    set; before, the whole field, its patches too.
#  - setExprBoundaryFields: expressions find fields in the time's files
#    from v2106.
# Each output is compared with stored OpenFOAM v2006, v2106 and v2212 output
# (data/esiReleaseUtilities/<rel>.tar.gz), to 1e-9 of each file's largest
# number. Must-fail controls: the case with a v1912 banner against v2006's
# output, and with a v2012 banner against v2106's, must FAIL.
#
# MAKE_REFERENCE=<rel>: run inside that release's OpenFOAM environment and
# store data/esiReleaseUtilities/<rel>.tar.gz.
#
# Usage: tests/utilities/esi_release_utilities_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_utilities_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: esi_release_utilities_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/esiReleaseUtilities"
COMPARE="$HERE/../functionObjects/compare_release_tree.py"
TOL=1e-9

header() {  # class object [release]
    if [ -n "$3" ]; then
        printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
        printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
        printf '|  \\\\    /   O peration     | Version:  v%s                                 |\n' "$3"
        printf '\\*---------------------------------------------------------------------------*/\n'
    fi
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

field() {  # dir name class dimensions internal inlet
    { header "$3" "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$4" "$5"
      printf '    inlet { type fixedValue; value uniform %s; }\n' "$6"
      printf '    outlet { type zeroGradient; }\n    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n'
    } > "$1/0/$2"
}

setUp() {  # dir release
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary controlDict "$2"; cat <<'EOF'
application simpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 10;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict; cat <<'EOF'
vertices
(
    (0 -0.025 -0.005) (0.3 -0.02 -0.005) (0.3 0.02 -0.005) (0 0.025 -0.005)
    (0 -0.025 0.005) (0.3 -0.02 0.005) (0.3 0.02 0.005) (0 0.025 0.005)
);
blocks ( hex (0 1 2 3 4 5 6 7) (30 12 1) simpleGrading (2 ((0.5 0.5 3) (0.5 0.5 0.333333)) 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; echo 'solvers {} SIMPLE { nNonOrthogonalCorrectors 0; }'; } > "$c/system/fvSolution"
    { header dictionary topoSetDict; cat <<'EOF'
actions
(
    { name c0; type cellSet; action new; source boxToCell; box (0 -0.01 -1) (0.1 0.01 1); }
    { name c1; type cellSet; action new; source cylinderToCell; p1 (0 0 -1); p2 (0 0 1); radius 0.02; }
    { name c2; type cellSet; action new; source cylinderAnnulusToCell; p1 (0.1 0 -1); p2 (0.1 0 1); outerRadius 0.02; innerRadius 0.01; }
    { name c3; type cellSet; action new; source sphereToCell; centre (0.2 0 0); radius 0.015; }
    { name f0; type faceSet; action new; source patchToFace; patch outlet; }
    { name f1; type faceSet; action new; source boxToFace; box (0.05 -0.03 -1) (0.06 0.03 1); }
    { name c4; type cellSet; action new; source faceToCell; set f0; option any; }
    { name p0; type pointSet; action new; source boxToPoint; box (0 -0.01 -1) (0.01 0.01 1); }
    { name z0; type cellZoneSet; action new; source setToCellZone; set c0; }
    { name c5; type cellSet; action new; source zoneToCell; zone z0; }
    { name c6; type cellSet; action new; source nearestToCell; points ((0.1 0 0) (0.2 0.01 0)); }
    { name c1; type cellSet; action subtract; source boxToCell; box (-1 -1 -1) (0.005 0 1); }
);
EOF
    } > "$c/system/topoSetDict"
    { header dictionary setExprFieldsDict; cat <<'EOF'
expressions
(
    U { field U; condition "pos().x() < 0.1"; expression "vector(5, 0, 0)"; }
    p { field p; expression "100*pos().y()"; }
    T { field T; expression "300 + 100*pos().x()"; }
);
EOF
    } > "$c/system/setExprFieldsDict"
    { header dictionary setExprBoundaryFieldsDict
      echo 'setU { field U; expressions ( { patch inlet; target value; expression #{ vector(10 + 100*pos().y(), 0, 0) #}; } ); }'
      # (fields are found in the time's files from v2106)
      if [ "$2" -ge 2106 ]; then
          echo 'setP { field p; expressions ( { patch inlet; target value; expression #{ 1 + 2*mag(U) #}; } ); }'
      fi
    } > "$c/system/setExprBoundaryFieldsDict"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-5;'; } > "$c/constant/transportProperties"
    field "$c" U volVectorField '[0 1 -1 0 0 0 0]' '(0 0 0)' '(10 0 0)'
    field "$c" p volScalarField '[0 2 -2 0 0 0 0]' 0 0
    # (a calculated outlet: setExprFields sets it before v2112 only)
    field "$c" T volScalarField '[0 0 0 1 0 0 0]' 300 300
    sed -i 's/outlet { type zeroGradient; }/outlet { type calculated; value uniform 300; }/' "$c/0/T"
}

# steps <dir> <vela|of>: blockMesh, then each utility in a copy of the case
UTILS="topo topob check ens sef sebf"
steps() {
    local c=$1 how=$2 u
    run1() { if [ "$how" = of ]; then "$@"; else OMP_NUM_THREADS=1 "$BUILD/vela" "$@"; fi; }
    (cd "$c" && run1 blockMesh > log.blockMesh 2>&1) || return 1
    for u in $UTILS; do
        rm -rf "$c.$u"; cp -r "$c" "$c.$u"
        case $u in
            topo) (cd "$c.$u" && run1 topoSet > log.topoSet 2>&1) ;;
            topob) (cd "$c.$u" && sed -i 's/writeFormat ascii;/writeFormat binary;/' system/controlDict &&
                run1 topoSet > log.topoSet 2>&1) ;;
            check) (cd "$c.$u" && run1 checkMesh -writeFields '(nonOrthoAngle cellVolume)' > log.checkMesh 2>&1) ;;
            ens) (cd "$c.$u" && run1 foamToEnsight > log.foamToEnsight 2>&1) ;;
            sef) (cd "$c.$u" && run1 setExprFields > log.setExprFields 2>&1) ;;
            sebf) (cd "$c.$u" && run1 setExprBoundaryFields > log.setExprBoundaryFields 2>&1) ;;
        esac || echo "$u stopped" >> "$c/stopped"
    done
}

# keep <dir> <out>: the compared output of each utility
keep() {
    rm -rf "$2"; mkdir -p "$2/topo" "$2/check" "$2/ens" "$2/sef" "$2/sebf"
    mkdir -p "$2/topob"
    if [ -f "$1.topob/constant/polyMesh/sets/c0" ]; then cp "$1.topob/constant/polyMesh/sets/c0" "$2/topob/"; fi
    for u in sef sebf; do for f in U p T; do if [ -f "$1.$u/0/$f" ]; then cp "$1.$u/0/$f" "$2/$u/"; fi; done; done
    if [ -d "$1.topo/constant/polyMesh/sets" ]; then cp -r "$1.topo/constant/polyMesh/sets" "$2/topo/"; fi
    if [ -f "$1.topo/constant/polyMesh/cellZones" ]; then cp "$1.topo/constant/polyMesh/cellZones" "$2/topo/"; fi
    for f in nonOrthoAngle cellVolume; do if [ -f "$1.check/0/$f" ]; then cp "$1.check/0/$f" "$2/check/"; fi; done
    if [ -d "$1.ens/EnSight" ]; then cp -r "$1.ens/EnSight" "$2/ens/"; fi
}

if [ -n "$MAKE_REFERENCE" ]; then
    r=$MAKE_REFERENCE
    c="$WORK/ref$r/case"
    setUp "$c" "$r"
    steps "$c" of || { tail -n 20 "$c"/log.*; echo "OpenFOAM v$r failed"; exit 1; }
    if [ -f "$c/stopped" ]; then cat "$c/stopped"; echo "OpenFOAM v$r: a utility stopped"; exit 1; fi
    keep "$c" "$WORK/keep$r"
    mkdir -p "$DATA"
    tar -C "$WORK/keep$r" --sort=name --owner=0 --group=0 --numeric-owner --mtime='2000-01-01' -cf - . |
        gzip -9 -n > "$DATA/$r.tar.gz"
    echo "stored $DATA/$r.tar.gz"
    exit 0
fi

fail=0
# check <name> <banner release> <reference release> <pass|fail>
check() {
    # (every case dir is named "case": foamToEnsight names its files after it)
    local c="$WORK/$1/case" ref="$WORK/$1/ref$3"
    setUp "$c" "$2"
    steps "$c" vela || { tail -n 20 "$c"/log.*; echo "FAIL Vela blockMesh ($1)"; fail=1; return; }
    rm -rf "$ref"; mkdir -p "$ref"; tar -C "$ref" -xzf "$DATA/$3.tar.gz"
    keep "$c" "$c/keep"
    # (The tree compare skips the FoamFile header: the binary set's format
    # line is compared as text.)
    local hdr=1
    : > "$c/compare.log"
    [ "$(grep -m1 ' format ' "$ref/topob/c0" 2>/dev/null)" = "$(grep -m1 ' format ' "$c/keep/topob/c0" 2>/dev/null)" ] ||
        { echo "  binary set header differs" >> "$c/compare.log"; hdr=0; }
    if [ $hdr = 1 ] && python3 "$COMPARE" "$c/keep" "$ref" "$TOL" >> "$c/compare.log" 2>&1; then
        if [ "$4" = pass ]; then echo "PASS $1 = OpenFOAM v$3"; else
            cat "$c/compare.log"; echo "FAIL must-fail control $1 matched OpenFOAM v$3"; fail=1; fi
    else
        if [ "$4" = pass ]; then cat "$c/compare.log"; [ -f "$c/stopped" ] && cat "$c/stopped"
            echo "FAIL $1 against OpenFOAM v$3"; fail=1; else
            echo "PASS must-fail control $1 differs from OpenFOAM v$3 ($(tail -n 1 "$c/compare.log"))"; fi
    fi
}

check v2006 2006 2006 pass
check v2106 2106 2106 pass
check v2212 2212 2212 pass
check control2006 1912 2006 fail
check control2106 2012 2106 fail
check control2212 2106 2212 fail

[ "$fail" = 0 ] && echo "== ESI release utility rules validation: PASS" ||
    { echo "== ESI release utility rules validation: FAIL"; exit 1; }
