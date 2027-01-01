#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the regionSizeDistribution function object in a case
# whose controlDict banner names OpenFOAM v2412 (io::v2412Dialect()).
# v2412 writes through a coordSetWriter: one file per field,
# diameter_<f>_sum_<f>_avg_<f>_dev.<ext> (and diameter_count.<ext>), as
# raw (.xy) or gnuplot (.gplt, which v1912 does not have), with the fields
# in sorted order, the bins written even with no droplet; its maximum
# droplet volume is the sphere's, pi d^3/6 (v1912: d^3/6), which decides
# which regions count as background.
#
# The case is an own 24 x 20 box (2-D, graded) with four alpha regions set
# by setFields, one of volume 0.045 (background under v1912's d^3/6 = 0.036
# for d = 0.6, a droplet under v2412's 0.113); vela -postProcess runs a
# raw and a gnuplot regionSizeDistribution on the time-0 fields. OpenFOAM
# v1912, which CI installs, has no v2412, so the files are compared byte
# for byte with what OpenFOAM v2412's simpleFoam -postProcess wrote for the
# same case, stored in tests/functionObjects/data/v2412RegionSize. The same
# case with a v1912 banner must refuse the gnuplot format and, raw only,
# write different files.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored output
# (MAKE_REFERENCE=v2106 or v2212 with that release sourced: its raw files).
#
# Usage: tests/functionObjects/v2412_region_size_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_region_size_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_region_size_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412RegionSize"
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

# makeCase <dir> <release> <with gnuplot: 1|0>
makeCase() {
    local c=$1 rel=$2 plot=$3
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    hdr() {
        printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
        printf '| =========                 |                                                 |\n'
        printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
        printf '|  \\\\    /   O peration     | Version:  %s                                 |\n' "$rel"
        printf '|   \\\\  /    A nd           | Website:  www.openfoam.com                      |\n'
        printf '|    \\\\/     M anipulation  |                                                 |\n'
        printf '\\*---------------------------------------------------------------------------*/\n'
        printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
    }
    local rsdPlot=""
    [ "$plot" = 1 ] && rsdPlot='    rsdPlot { type regionSizeDistribution; libs (fieldFunctionObjects); field alpha; threshold 0.5; nBins 5; maxDiameter 0.5; setFormat gnuplot; fields (U p); patches (bottom); }'
    { hdr dictionary controlDict; cat <<EOF
application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12; timePrecision 6;
functions
{
    rf { type readFields; libs (fieldFunctionObjects); fields (alpha); }
    rsdRaw { type regionSizeDistribution; libs (fieldFunctionObjects); field alpha; threshold 0.5; nBins 8; maxDiameter 0.6; minDiameter 0.01; setFormat raw; fields (p U alpha); patches (left); }
$rsdPlot
}
EOF
    } > "$c/system/controlDict"
    { hdr dictionary blockMeshDict; cat <<'EOF'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (24 20 1) simpleGrading (1 1.5 1));
boundary
(
    left { type wall; faces ((0 4 7 3)); }
    right { type patch; faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { hdr dictionary fvSchemes; echo 'ddtSchemes { default steadyState; } gradSchemes { default Gauss linear; } divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; } laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; } snGradSchemes { default corrected; }'; } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; echo 'solvers { p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; } U { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; } } SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }'; } > "$c/system/fvSolution"
    { hdr dictionary setFieldsDict; cat <<'EOF'
defaultFieldValues ( volScalarFieldValue alpha 0 volVectorFieldValue U (0 0 0) volScalarFieldValue p 0 );
regions
(
    boxToCell { box (0 0 -1) (0.3 0.25 1); fieldValues ( volScalarFieldValue alpha 1 volVectorFieldValue U (1 0.5 0) volScalarFieldValue p 2 ); }
    boxToCell { box (0.45 0.2 -1) (1.0 1.0 1); fieldValues ( volScalarFieldValue alpha 0.9 volVectorFieldValue U (-0.25 2 0) volScalarFieldValue p -3 ); }
    cylinderToCell { p1 (0.2 0.75 -1); p2 (0.2 0.75 1); radius 0.12; fieldValues ( volScalarFieldValue alpha 1 volVectorFieldValue U (0.1 0.2 0) volScalarFieldValue p 5 ); }
    boxToCell { box (0.9 0 -1) (1 0.1 1); fieldValues ( volScalarFieldValue alpha 0.7 ); }
);
EOF
    } > "$c/system/setFieldsDict"
    { hdr dictionary transportProperties; echo 'transportModel Newtonian; nu 0.01;'; } > "$c/constant/transportProperties"
    { hdr dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    local bf='boundaryField { left { type zeroGradient; } right { type zeroGradient; } bottom { type zeroGradient; } top { type zeroGradient; } frontAndBack { type empty; } }'
    { hdr volScalarField alpha; echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0; $bf"; } > "$c/0/alpha"
    { hdr volScalarField p; echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0; $bf"; } > "$c/0/p"
    { hdr volVectorField U; echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0); boundaryField { left { type noSlip; } right { type zeroGradient; } bottom { type noSlip; } top { type zeroGradient; } frontAndBack { type empty; } }"; } > "$c/0/U"
}

if [ "$MAKE_REFERENCE" = v2106 ] || [ "$MAKE_REFERENCE" = v2212 ]; then
    c="$WORK/box.of$MAKE_REFERENCE"
    makeCase "$c" $MAKE_REFERENCE 0
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        simpleFoam -postProcess -time 0 > log.postProcess 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    rm -rf "${REF:?}/$MAKE_REFERENCE"
    mkdir -p "$REF/$MAKE_REFERENCE" && cp "$c/postProcessing/rsdRaw/0/"* "$REF/$MAKE_REFERENCE/"
    echo "references written to $REF/$MAKE_REFERENCE"
    exit 0
fi
if [ -n "$MAKE_REFERENCE" ]; then
    c="$WORK/box.of"
    makeCase "$c" v2412 1
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1 &&
        simpleFoam -postProcess -time 0 > log.postProcess 2>&1) || { echo "OpenFOAM failed in $c"; exit 1; }
    rm -rf "${REF:?}/rsdRaw" "${REF:?}/rsdPlot"
    for fo in rsdRaw rsdPlot; do mkdir -p "$REF/$fo" && cp "$c/postProcessing/$fo/0/"* "$REF/$fo/"; done
    echo "references written to $REF"
    exit 0
fi

fail=0
for rel in v2412 v1912; do
    c="$WORK/box.$rel"
    plot=1
    [ $rel = v1912 ] && plot=0
    makeCase "$c" $rel $plot
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "vela blockMesh/setFields failed in $c"; exit 1; }
    if ! (cd "$c" && "$BUILD/vela" -strict -postProcess -time 0 > log.vela 2>&1); then
        echo "vela -postProcess failed in $c"; tail -5 "$c/log.vela"; exit 1
    fi
    if [ $rel = v2412 ]; then
        echo "== regionSizeDistribution, v2412 banner: raw and gnuplot files against OpenFOAM v2412"
        grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
            { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
        for fo in rsdRaw rsdPlot; do
            for f in "$REF/$fo"/*; do
                n=$(basename "$f")
                if cmp -s "$f" "$c/postProcessing/$fo/0/$n"; then echo "  $fo/$n: identical"
                else echo "  $fo/$n: differs  FAILED"; fail=1; fi
            done
            extra=$(cd "$c/postProcessing/$fo/0" && for n in *; do [ -e "$REF/$fo/$n" ] || echo "$n"; done)
            [ -z "$extra" ] || { echo "  $fo: files v2412 does not write: $extra  FAILED"; fail=1; }
        done
    else
        same=1
        for f in "$REF/rsdRaw"/*; do cmp -s "$f" "$c/postProcessing/rsdRaw/0/$(basename "$f")" || same=0; done
        if [ $same = 1 ]; then echo "  v1912 banner: the raw files match the v2412 ones  FAILED"; fail=1
        else echo "  v1912 banner: the raw files differ from the v2412 ones, as they should"; fi
        makeCase "$c.plot" v1912 1
        (cd "$c.plot" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1)
        if (cd "$c.plot" && "$BUILD/vela" -strict -postProcess -time 0 > log.vela 2>&1); then
            echo "  v1912 banner: setFormat gnuplot accepted  FAILED"; fail=1
        elif grep -q "setFormat gnuplot" "$c.plot/log.vela"; then
            echo "  v1912 banner: setFormat gnuplot refused, as v1912 has no such writer"
        else
            echo "  v1912 banner: failed for another reason  FAILED"; tail -3 "$c.plot/log.vela"; fail=1
        fi
    fi
done

# Earlier ESI releases (raw only): v2106 writes one file per value, as
# v1912, and v2212 already the v2412 layout (coordSetWriter, v2206 on), with
# v1912's droplet volume (pi arrives in v2306). Stored from OpenFOAM v2106
# and v2212 runs of the same case (MAKE_REFERENCE=v2106|v2212).
for rel in v2106 v2212; do
    c="$WORK/box.$rel"
    makeCase "$c" $rel 0
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" -strict -postProcess -time 0 > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    echo "== regionSizeDistribution, $rel banner: raw files against OpenFOAM $rel"
    for f in "$REF/$rel"/*; do
        n=$(basename "$f")
        if cmp -s "$f" "$c/postProcessing/rsdRaw/0/$n"; then echo "  $n: identical"
        else echo "  $n: differs  FAILED"; fail=1; fi
    done
    extra=$(cd "$c/postProcessing/rsdRaw/0" && for n in *; do [ -e "$REF/$rel/$n" ] || echo "$n"; done)
    [ -z "$extra" ] || { echo "  files $rel does not write: $extra  FAILED"; fail=1; }
done
# No droplets (every region is background for d = 0.01): OpenFOAM (every
# version) writes no distribution files.
c="$WORK/box.none"
makeCase "$c" v2412 0
sed -i 's/maxDiameter 0.6; minDiameter 0.01;/maxDiameter 0.01; minDiameter 0.001;/' "$c/system/controlDict"
(cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
    "$BUILD/vela" -strict -postProcess -time 0 > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
if [ -n "$(ls "$c/postProcessing/rsdRaw/0" 2>/dev/null)" ]; then
    echo "  no droplets: distribution files written  FAILED"; fail=1
else echo "  no droplets: no distribution files, as in OpenFOAM"; fi

[ $fail -eq 0 ] && echo "v2412 regionSizeDistribution: matches OpenFOAM v2412" || { echo "v2412 regionSizeDistribution: FAILED"; exit 1; }
