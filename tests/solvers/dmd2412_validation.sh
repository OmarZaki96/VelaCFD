#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 DMD function object (DMDModel
# STDMD). OpenFOAM v1912, which CI installs, has no DMD, so the results are
# compared with what OpenFOAM v2412 wrote, stored in
# tests/solvers/data/dmd2412.
#
# DMD is very sensitive to its input (the reduced Koopman operator comes
# from pseudo-inverses of nearly singular matrices), so both codes run it
# on the same fields: the twelve time steps of a laminar pimpleFoam run of
# the les2412 duct (10 x 8 x 6 cells, a swirling start) that OpenFOAM
# v2412 computed, stored with the reference. Vela runs
# `pimpleFoam -postProcess` over them with six DMD objects:
#   d1 U (cells), firstSnapshot          d2 p on outlet (all zero: v2412
#   d3 U, maxRank 4, kouZhang               warns and writes nothing)
#   d4 p on walls, firstSnapshot         d5 U, nModes 2, fMax 3, kiewat
#   d6 p, maxRank 2
# Every dynamics and filtered_dynamics table must be identical, character
# for character, and the mode fields and snapshot0 files must hold the
# same numbers as v2412's.
# Two more DMD objects (r1 U, r2 p with maxRank 4 and kiewat) run on the
# region `coarse` that a mapFields object maps U and p onto at every step,
# as v2412 keeps the mapped fields in the region. The region has the same
# cells as the case, so every cell maps from one overlap with weight 1 and
# the mapped fields are exact in both codes (DMD would amplify any
# round-off of the mapping): its tables, modes and snapshot0 files must
# match v2412's as those of the case do.
# maxRank is even in every object: on the first compression v2412 reads
# one value past its eigenvalue list (heap memory), which the packaged
# v2412 happens to find zero, as VelaCFD takes it, for these sizes only.
# Must-fail control: d1 with modeSorter kiewat (other magnitudes and
# order).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/dmd2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "dmd2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: dmd2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/dmd2412"
TIMES="0.005 0.01 0.015 0.02 0.025 0.03 0.035 0.04 0.045 0.05 0.055 0.06"
T=0.06
MODES="modeRe_0_U_d1 modeIm_0_U_d1 modeRe_1_U_d1 modeIm_1_U_d1 modeRe_0_p_d4 modeIm_0_p_d4 modeRe_1_U_d3
 coarse/modeRe_0_U_r1 coarse/modeIm_1_U_r1 coarse/modeRe_2_p_r2"
SNAPS="snapshot0_d1_U snapshot0_d2_p snapshot0_d4_p coarse/snapshot0_r1_U coarse/snapshot0_r2_p"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

header() {
    cat <<'EOB'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
EOB
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# controlDict: with DMD objects (sorter of d1 as $2) or none ("run").
controlDict() {
    { header dictionary controlDict
      echo "application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime $T; deltaT 0.005;"
      echo "writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision $1; writeCompression off;"
      echo 'timeFormat general; timePrecision 6; runTimeModifiable false;'
      if [ -n "$2" ]; then
          local c='libs (fieldFunctionObjects); DMDModel STDMD; executeControl timeStep; executeInterval 1; writeControl onEnd;'
          cat <<EOF
functions {
 d1 { type DMD; $c field U; modeSorter $2; }
 d2 { type DMD; $c field p; patch outlet; modeSorter kiewat; }
 d3 { type DMD; $c field U; maxRank 4; modeSorter kouZhang; }
 d4 { type DMD; $c field p; patch walls; }
 d5 { type DMD; $c field U; nModes 2; fMax 3; modeSorter kiewat; }
 d6 { type DMD; $c field p; maxRank 2; }
 mapFields1 { type mapFields; libs (fieldFunctionObjects); mapRegion coarse; mapMethod cellVolumeWeight; consistent yes;
   fields (U p); executeControl timeStep; executeInterval 1; writeControl onEnd; }
 r1 { type DMD; $c field U; region coarse; }
 r2 { type DMD; $c field p; region coarse; maxRank 4; modeSorter kiewat; }
}
EOF
      fi
    } > "$3/system/controlDict"
}

makeCase() {
    local c=$1
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    controlDict 17 "" "$c"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.4) (1 0 0.4) (1 0.5 0.4) (0 0.5 0.4));
blocks (hex (0 1 2 3 4 5 6 7) (10 8 6) simpleGrading (1 ((0.5 0.5 3) (0.5 0.5 0.333)) 1.5));
edges ();
boundary ( inlet { type patch; faces ((0 4 7 3)); } outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
EOD
    } > "$c/system/blockMeshDict"
    mkdir -p "$c/system/coarse"
    cp "$c/system/blockMeshDict" "$c/system/coarse/"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default backward; } gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers { "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; } "(p|pcorr)Final" { $p; }
 U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; } UFinal { $U; } }
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    cp "$c/system/fvSchemes" "$c/system/fvSolution" "$c/system/coarse/"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-03;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { header volVectorField U; echo 'dimensions [0 1 -1 0 0 0 0];'; echo 'internalField nonuniform List<vector> 480 ('
      python3 -c "
import math
for k in range(6):
  for j in range(8):
    for i in range(10):
      x=(i+.5)/10; y=(j+.5)/8; z=(k+.5)/6
      print('(%r %r %r)'%(1+0.3*math.sin(5*y+2*z), 0.6*math.sin(3*z+x), 0.5*math.cos(4*y+3*x)))"
      echo ');'
      echo 'boundaryField { inlet { type fixedValue; value uniform (1 0 0); } outlet { type zeroGradient; }'
      echo '  walls { type noSlip; } }'; } > "$c/0/U"
    { header volScalarField p; echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }'
      echo '  walls { type zeroGradient; } }'; } > "$c/0/p"
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF/fields" "$REF/out"
    makeCase "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && blockMesh -region coarse > log.blockMesh.coarse 2>&1 &&
        pimpleFoam > log.pimpleFoam 2>&1) ||
        { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    for t in $TIMES; do
        for f in U p; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/fields/${f}_$t.gz"; done
    done
    controlDict 15 firstSnapshot "$WORK/ref"
    (cd "$WORK/ref" && pimpleFoam -postProcess -fields '(U p)' -time '0.005:' > log.dmd 2>&1) ||
        { tail -30 "$WORK/ref/log.dmd"; exit 1; }
    (cd "$WORK/ref/postProcessing" && find . -name '*.dat' | sort | while read -r f; do
        gzip -9n -c "$f" > "$REF/out/$(echo "${f#./}" | sed 's|/|@|g').gz"; done)
    for f in $MODES; do gzip -9n -c "$WORK/ref/$T/$f" > "$REF/out/${f//\//@}.gz"; done
    for f in $SNAPS; do gzip -9n -c "$WORK/ref/0/$f" > "$REF/out/${f//\//@}.gz"; done
    echo "reference written to $REF"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# run dir sorter: Vela's -postProcess over the stored v2412 fields.
run() {
    local c="$WORK/$1"
    makeCase "$c"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" blockMesh -region coarse > log.bmc 2>&1) ||
        { cat "$c/log.blockMesh" "$c/log.bmc"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$c/$t"
        for f in U p; do gunzip -c "$REF/fields/${f}_$t.gz" > "$c/$t/$f"; done
    done
    controlDict 15 "$2" "$c"
    (cd "$c" && "$BUILD/vela" -postProcess -time '0.005:' -case . > log.dmd 2>&1) || { tail -30 "$c/log.dmd"; exit 1; }
}

# compare dir: tables by text, fields by their numbers.
compare() {
    local c="$WORK/$1" ok=0 n=0 f
    for f in "$REF"/out/*.dat.gz; do
        local name rel
        name=$(basename "$f" .gz)
        rel=${name//@//}
        n=$((n + 1))
        if [ ! -f "$c/postProcessing/$rel" ]; then
            echo "  missing postProcessing/$rel"
            ok=1
        elif ! cmp -s <(gunzip -c "$f") "$c/postProcessing/$rel"; then
            echo "  differs: postProcessing/$rel"
            ok=1
        fi
    done
    if [ -d "$c/postProcessing/d2" ]; then
        echo "  d2 (all-zero snapshots) wrote output"
        ok=1
    fi
    python3 - "$c" "$REF/out" "$T" "$MODES" "$SNAPS" <<'EOP' || ok=1
import gzip, re, sys
case, ref, t, modes, snaps = sys.argv[1:6]
num = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
def numbers(text):
    return num.findall(text.split('}', 1)[1].split('*/', 1)[-1])
bad = 0
for f, d in [(m, t) for m in modes.split()] + [(s, '0') for s in snaps.split()]:
    want = numbers(gzip.open(f'{ref}/{f.replace("/", "@")}.gz', 'rt').read())
    try:
        got = numbers(open(f'{case}/{d}/{f}').read())
    except OSError:
        print(f'  missing {d}/{f}'); bad = 1; continue
    if [float(x) for x in got] != [float(x) for x in want]:
        print(f'  differs: {d}/{f}'); bad = 1
sys.exit(bad)
EOP
    echo "  $n tables compared"
    return $ok
}

run dmd firstSnapshot
echo "== DMD on the stored v2412 fields (must PASS)"
compare dmd || { echo "FAIL: dmd2412"; exit 1; }
run kiewat kiewat
echo "== d1 with modeSorter kiewat (must FAIL)"
if compare kiewat; then
    echo "FAIL: the must-fail control (modeSorter kiewat) passed"
    exit 1
fi
echo "PASS: dmd2412 (and its must-fail control failed as it should)"
