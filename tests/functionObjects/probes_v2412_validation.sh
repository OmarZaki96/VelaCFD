#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's probe file layout: v2412 writes one
# left-aligned "# Time" header line and left-aligned columns of width
# writePrecision + 7 (v1912: right-aligned columns under "# Probe" and
# "# Time" lines), and with includeOutOfBounds false leaves out the columns of
# probes outside the mesh. OpenFOAM v1912, which CI installs, writes the old
# layout, so the files are compared byte for byte with what OpenFOAM v2412
# wrote for the same case, stored in tests/functionObjects/data/probesV2412.
#
# The case: icoFoam lid-driven cavity (20 x 20 cells) with the v2412 banner
# in system/controlDict (so VelaCFD follows v2412), tight solver tolerances,
# 10 steps, writePrecision 8; probes of p and U at three points, one of them
# outside the mesh, once with the default includeOutOfBounds (true) and once
# with false.
# Then the same case run again from its start time (the written times
# removed, postProcessing kept): OpenFOAM's probes open their files anew and
# overwrite them; VelaCFD used to write p_0, U_0 beside them instead.
# Must-fail control: the same case with a v1912 banner must NOT reproduce the
# v2412 files.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/probes_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "probes_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: probes_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/probesV2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

banner() {  # version
    printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        "| =========                 |                                                 |" \
        "| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |" \
        "|  \\\\    /   O peration     | Version:  $1                                 |" \
        '\*---------------------------------------------------------------------------*/'
}
header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir banner-version
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
scale 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { banner "$2"
      header dictionary controlDict
      cat <<'EOF'
application icoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.05; deltaT 0.005;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 8;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    probesAll
    {
        type probes; libs (sampling);
        writeControl timeStep; writeInterval 1;
        fields (p U);
        probeLocations ((0.05 0.05 0.005) (0.02 0.08 0.005) (5 5 5));
    }
    probesIn
    {
        type probes; libs (sampling);
        writeControl timeStep; writeInterval 2;
        includeOutOfBounds false;
        fields (p U);
        probeLocations ((5 5 5) (0.0125 0.0875 0.005) (0.07 0.03 0.005));
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 3000; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 3000; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'nu 0.01;'; } > "$c/constant/transportProperties"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { "(movingWall|fixedWalls)" { type zeroGradient; } frontAndBack { type empty; } }'
    } > "$c/0/p"
    { header volVectorField U
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);'
      echo 'boundaryField { movingWall { type fixedValue; value uniform (1 0 0); }'
      echo '    fixedWalls { type noSlip; } frontAndBack { type empty; } }'
    } > "$c/0/U"
}

FILES="probesAll/0/p probesAll/0/U probesIn/0/p probesIn/0/U"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/cavity_of
    makeCase "$of" v2412
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && icoFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    for f in $FILES; do
        mkdir -p "$REF/$(dirname "$f")"
        cp "$of/postProcessing/$f" "$REF/$f"
    done
    echo "references written to $REF"
    exit 0
fi

# runCase dir [vela options] -> 0 when every probe file equals the reference
# byte for byte, 1 when one differs, 2 when vela fails
runCase() {
    local c=$1 ok=0 f
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" "$@" -case . > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 2; }
    for f in $FILES; do
        if cmp -s "$c/postProcessing/$f" "$REF/$f"; then
            echo "  $f: identical"
        else
            echo "  $f: DIFFERS"
            diff "$REF/$f" "$c/postProcessing/$f" | head -6
            ok=1
        fi
    done
    return $ok
}

fail=0
echo "-- v2412 banner"
makeCase "$WORK/cavity" v2412
runCase "$WORK/cavity" -strict || fail=1

echo "-- run again from the start time"
find "$WORK/cavity" -mindepth 1 -maxdepth 1 -type d -name '0.*' -exec rm -rf {} +
runCase "$WORK/cavity" -strict || fail=1
extra=$(find "$WORK/cavity/postProcessing" -type f -name '*_0*' | head -3)
if [ -n "$extra" ]; then echo "  extra probe files: $extra"; fail=1; else echo "  no extra probe files"; fi

echo "-- must-fail control: v1912 banner"
makeCase "$WORK/cavity_control" v1912
# Not -strict: v1912 ignores includeOutOfBounds (a notice).
rc=0
runCase "$WORK/cavity_control" > "$WORK/cavity_control/compare.log" 2>&1 || rc=$?
if [ $rc = 1 ]; then
    echo "must-fail control (v1912 banner): FAIL as required"
else
    cat "$WORK/cavity_control/compare.log"
    echo "must-fail control: expected the files to differ (runCase returned $rc)"; fail=1
fi

[ $fail = 0 ] && echo "v2412 probes layout validation: PASS" ||
    { echo "v2412 probes layout validation: FAIL"; exit 1; }
