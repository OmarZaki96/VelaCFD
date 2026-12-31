#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's extractEulerianParticles in a
# decomposed run (4 processors, simple 2 1 2) against stored v2412 output.
#
# The case is the fallingDrops case of tests/multiphase/openfoam_validation.sh
# (two water drops and a cube fall through an internal faceZone `mid`,
# nLocations 4, and leave through the bottom patch, faceZone `outlet`,
# nLocations 2) with a v2412 banner. The decomposition splits both zones in
# x and z, so the drops' regions cross processors.
#
# v2412 rules checked: regions joined across processors through coupled
# edges and numbered by the processor of their smallest seed; the slot
# lists max-reduced; each particle reduced over the tree (sumParticleOp)
# and held by the master only (processor0's cloud, collectedVolume 0 on the
# others); nLocations split per processor (tags numbered after the lower
# processors' coarse faces); every processor's cloudProperties lists all
# processors' counts; empty clouds write empty tag/soi/d/U lists.
#
# Compared at 0.01, 0.02 and 0.03 s: every processor's cloud files,
# cloudProperties and functionObjectProperties (compare_clouds.py, 1e-9),
# and the objects' log lines (1e-12 relative).
#
# Must-fail control: midParticles alphaThreshold 0.3.
#
# Usage: tests/functionObjects/v2412_extract_eulerian_parallel_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored output.

set -eo pipefail
trap 'echo "v2412_extract_eulerian_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_extract_eulerian_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412ExtractEulerianParallel"
CLOUDS="$HERE/compare_clouds.py"
TIMES="0.01 0.02 0.03"
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
V="$BUILD/vela"

makeCase() {  # dir midAlphaThreshold
    local c="$1" thr="$2"
    rm -rf "${c:?}" && mkdir -p "$c/system" "$c/constant" "$c/0"
    hdr() { printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"; }
    { hdr dictionary blockMeshDict; cat <<'D'
    scale 0.001;
    vertices ( (0 0 0) (20 0 0) (20 40 0) (0 40 0) (0 0 20) (20 0 20) (20 40 20) (0 40 20) );
    blocks ( hex (0 1 2 3 4 5 6 7) (20 40 20) simpleGrading (1 1 1) );
    boundary
    (
        walls { type wall; faces ( (0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7) ); }
        bottom { type patch; faces ( (1 5 4 0) ); }
        top { type patch; faces ( (3 7 6 2) ); }
    );
D
    } > "$c/system/blockMeshDict"
    { hdr dictionary topoSetDict; cat <<'D'
    actions
    (
        { name midFaces; type faceSet; action new; source boxToFace; box (-1 0.0199 -1) (1 0.0201 1); }
        { name mid; type faceZoneSet; action new; source setToFaceZone; faceSet midFaces; }
        { name outFaces; type faceSet; action new; source patchToFace; patch bottom; }
        { name outlet; type faceZoneSet; action new; source setToFaceZone; faceSet outFaces; }
    );
D
    } > "$c/system/topoSetDict"
    { hdr dictionary setFieldsDict; cat <<'D'
    defaultFieldValues ( volScalarFieldValue alpha.water 0 volVectorFieldValue U (0 0 0) );
    regions
    (
        sphereToCell { centre (0.007 0.030 0.008); radius 0.0035; fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0 -1.5 0) ); }
        sphereToCell { centre (0.014 0.034 0.013); radius 0.003; fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0.1 -1.2 0) ); }
        boxToCell { box (0.004 0.024 0.012) (0.008 0.028 0.016); fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (0 -1 0.05) ); }
    );
D
    } > "$c/system/setFieldsDict"
    { hdr dictionary controlDict; cat <<'D'
    application interFoam;
    startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 1e-4;
    writeControl timeStep; writeInterval 100; purgeWrite 0;
    writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
    runTimeModifiable false; adjustTimeStep no; maxCo 0.5; maxAlphaCo 1; maxDeltaT 1;
    functions
    {
        midParticles { type extractEulerianParticles; libs (fieldFunctionObjects); writeControl writeTime;
            faceZone mid; alpha alpha.water; nLocations 4; }
        outParticles { type extractEulerianParticles; libs (fieldFunctionObjects); writeControl writeTime;
            faceZone outlet; alpha alpha.water; alphaThreshold 0.2; nLocations 2; }
    }
D
    } > "$c/system/controlDict"
    { hdr dictionary fvSchemes; cat <<'D'
    ddtSchemes { default Euler; }
    gradSchemes { default Gauss linear; }
    divSchemes
    {
        div(rhoPhi,U) Gauss upwind;
        div(phi,alpha) Gauss vanLeer;
        div(phirb,alpha) Gauss linear;
        div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    }
    laplacianSchemes { default Gauss linear orthogonal; }
    interpolationSchemes { default linear; }
    snGradSchemes { default orthogonal; }
D
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; cat <<'D'
    solvers
    {
        alpha.water { nAlphaCorr 1; nAlphaSubCycles 1; cAlpha 1; MULESCorr no; nLimiterIter 3; }
        "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
        p_rgh { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
        p_rghFinal { $p_rgh; }
        "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    }
    PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; }
    relaxationFactors { equations { ".*" 1; } }
D
    } > "$c/system/fvSolution"
    { hdr uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } > "$c/constant/g"
    { hdr dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { hdr dictionary transportProperties; cat <<'D'
    phases (water air);
    water
    {
        transportModel Newtonian;
        nu 1e-06;
        rho 1000;
    }
    air
    {
        transportModel Newtonian;
        nu 1.48e-05;
        rho 1;
    }
    sigma 0.07;
D
    } > "$c/constant/transportProperties"
    { hdr volVectorField U; cat <<'D'
    dimensions [0 1 -1 0 0 0 0];
    internalField uniform (0 0 0);
    boundaryField
    {
        walls { type noSlip; }
        "(bottom|top)" { type pressureInletOutletVelocity; value uniform (0 0 0); }
    }
D
    } > "$c/0/U"
    { hdr volScalarField alpha.water; cat <<'D'
    dimensions [0 0 0 0 0 0 0];
    internalField uniform 0;
    boundaryField
    {
        walls { type zeroGradient; }
        "(bottom|top)" { type inletOutlet; inletValue uniform 0; value uniform 0; }
    }
D
    } > "$c/0/alpha.water"
    { hdr volScalarField p_rgh; cat <<'D'
    dimensions [1 -1 -2 0 0 0 0];
    internalField uniform 0;
    boundaryField
    {
        walls { type fixedFluxPressure; value uniform 0; }
        "(bottom|top)" { type totalPressure; p0 uniform 0; value uniform 0; }
    }
D
    } > "$c/0/p_rgh"
    sed -i "s/faceZone mid; alpha alpha.water; nLocations 4;/faceZone mid; alpha alpha.water; alphaThreshold $thr; nLocations 4;/" \
        "$c/system/controlDict"
    sed -i '1i /*\n| Version:  v2412 |\n*/' "$c/system/controlDict"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 1 2); }\n' \
        > "$c/system/decomposeParDict"
}
logLines() {  # log -> the objects' lines
    grep -E '^extractEulerianParticles|^    (Collected|Discarded|Particles in progress|faceZone|faces)|^Created' "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interFoam > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/ref"
    makeCase "$c" 0.1
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && setFields > log.setFields 2>&1 &&
        decomposePar > log.decomposePar 2>&1 && $MPIRUN -np 4 interFoam -parallel > log.interFoam 2>&1) ||
        { tail -20 "$c/log.interFoam"; exit 1; }
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for p in 0 1 2 3; do
        for t in $TIMES; do
            (cd "$c/processor$p" && find "$t/lagrangian" "$t/uniform/lagrangian" "$t/uniform/functionObjects" -type f) |
                while read -r f; do mkdir -p "$REF/processor$p/$(dirname "$f")"; gzip -9n -c "$c/processor$p/$f" > "$REF/processor$p/$f.gz"; done
        done
    done
    logLines "$c/log.interFoam" | gzip -9n > "$REF/log.gz"
    echo "reference written to $REF"
    exit 0
fi

mkdir -p "$WORK/ref"
cp -r "$REF"/. "$WORK/ref/"
find "$WORK/ref" -name '*.gz' -exec gunzip -f {} +
runVela() {  # case dir
    (cd "$1" && "$V" blockMesh > log.blockMesh 2>&1 && "$V" topoSet > log.topoSet 2>&1 &&
        "$V" setFields > log.setFields 2>&1 && "$V" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 "$V" -strict -parallel > log.vela 2>&1) ||
        { echo "$1: vela failed"; tail -n 20 "$1"/log.*; return 1; }
}
compareAll() {  # case dir -> 0 when everything matches
    local r=0 p t
    for p in 0 1 2 3; do
        for t in $TIMES; do
            echo "  processor$p/$t"
            python3 "$CLOUDS" "$1/processor$p/$t" "$WORK/ref/processor$p/$t" 1e-9 || r=1
        done
    done
    logLines "$1/log.vela" > "$1/lines.vela"
    python3 - "$1/lines.vela" "$WORK/ref/log" << 'PY' || r=1
import re, sys
a = open(sys.argv[1]).read().splitlines(); b = open(sys.argv[2]).read().splitlines()
num = re.compile(r"[-+]?\d[\d.]*(?:[eE][-+]?\d+)?")
bad = len(a) != len(b)
for x, y in zip(a, b):
    nx, ny = num.findall(x), num.findall(y)
    if num.sub("#", x) != num.sub("#", y) or len(nx) != len(ny):
        bad = True; print("  log: " + x + " | " + y); break
    for u, v in zip(nx, ny):
        if abs(float(u) - float(v)) > 1e-12 * max(abs(float(v)), 1e-300):
            bad = True
    if bad:
        print("  log: " + x + " | " + y); break
print("  log lines: %d against %d%s" % (len(a), len(b), "  FAILED" if bad else ""))
sys.exit(1 if bad else 0)
PY
    return $r
}

fail=0
echo "== fallingDrops, 4 processors: Vela against v2412's decomposed run"
makeCase "$WORK/case" 0.1
if runVela "$WORK/case"; then compareAll "$WORK/case" || { echo "  FAILED"; fail=1; }; else fail=1; fi

echo "== must-fail control: midParticles alphaThreshold 0.3"
makeCase "$WORK/control" 0.3
if runVela "$WORK/control"; then
    if compareAll "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"; echo "  control matches the reference  FAILED"; fail=1
    else
        echo "  control differs, as it must"
    fi
else
    fail=1
fi

[ $fail = 0 ] && echo "PASS: v2412ExtractEulerianParallel" || { echo "FAIL: v2412ExtractEulerianParallel"; exit 1; }
