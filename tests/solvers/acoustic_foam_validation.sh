#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of acousticFoam (OpenFOAM v2412) and the
# acousticWaveTransmissive condition. OpenFOAM v1912 has neither, and the
# wave equation d2dt2(pa) = c0^2 laplacian(pa) with an explicit Laplacian is
# a direct update of each cell, so the reference is an independent
# implementation of v2412's algorithm (acoustic_reference.py) on a uniform
# 2-D grid: a Gaussian pulse in a box, acousticWaveTransmissive left and right,
# zeroGradient walls, 150 steps; with 1 and with 2 correctors per step.
# (Against OpenFOAM v2412 itself, run locally, VelaCFD agrees to 1e-15 on
# this case and to 1e-13 on a sheared mesh.)
# Must-fail control: the reference with advectiveSpeed 300 instead of 340.
#
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: acoustic_foam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
REF="$HERE/acoustic_reference.py"
echo "== work dir: $WORK"

NX=80 NY=40 LX=1 LY=0.5 C0=340 SPEED=340 DT=1e-5 STEPS=150
header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

makeCase() {  # dir nCorrectors
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    cat > "$c/system/blockMeshDict" <<EOF
$(header dictionary blockMeshDict)
convertToMeters 1;
vertices ((0 0 0) ($LX 0 0) ($LX $LY 0) (0 $LY 0) (0 0 0.01) ($LX 0 0.01) ($LX $LY 0.01) (0 $LY 0.01));
blocks (hex (0 1 2 3 4 5 6 7) ($NX $NY 1) simpleGrading (1 1 1));
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    cat > "$c/system/controlDict" <<EOF
$(header dictionary controlDict)
application     acousticFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.0015;
deltaT          $DT;
writeControl    timeStep;
writeInterval   $STEPS;
writeFormat     ascii;
writePrecision  17;
timeFormat      general;
timePrecision   8;
EOF
    cat > "$c/system/fvSchemes" <<EOF
$(header dictionary fvSchemes)
ddtSchemes { default Euler; }
d2dt2Schemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<EOF
$(header dictionary fvSolution)
solvers { "pa|paFinal" { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; } }
PIMPLE { nCorrectors $2; }
EOF
    cat > "$c/constant/transportProperties" <<EOF
$(header dictionary transportProperties)
c0  $C0;
rho 1.2;
EOF
    "$BUILD/vela" blockMesh -case "$c" > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
    python3 "$REF" init "$c" $NX $NY $LX $LY
    sed -i "s/SPEED/$SPEED/" "$c/0/pa"
}

compare() {  # vela-pa-file reference-file tolerance
    python3 - "$1" "$2" "$3" <<'EOF'
import re, sys
s = open(sys.argv[1]).read()
m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\n?(\d+)\s*\((.*?)\n\)\s*;', s, re.S)
a = [float(x) for x in m.group(2).split()]
b = [float(x) for x in open(sys.argv[2]).read().split()]
assert len(a) == len(b), (len(a), len(b))
d = max(abs(x - y) for x, y in zip(a, b))
ref = max(abs(y) for y in b)
print(f"  pa: max |diff| = {d:.3e} (max |ref| = {ref:.3e}, rel {d / ref:.2e})")
sys.exit(0 if d <= float(sys.argv[3]) * ref else 1)
EOF
}

fail=0
for ncorr in 1 2; do
    c="$WORK/box$ncorr"
    echo "== acousticFoam, nCorrectors $ncorr"
    makeCase "$c" $ncorr
    "$BUILD/vela" -strict -case "$c" > "$c/log.vela" 2>&1 || { echo "  vela failed"; tail "$c/log.vela"; fail=1; continue; }
    python3 "$REF" run "$c" $NX $NY $LX $LY $C0 $SPEED $DT $STEPS $ncorr "$c/reference"
    compare "$c/0.0015/pa" "$c/reference" 1e-12 || fail=1
    python3 "$REF" run "$c" $NX $NY $LX $LY $C0 300 $DT $STEPS $ncorr "$c/reference_control"
    if compare "$c/0.0015/pa" "$c/reference_control" 1e-12 > "$c/compare_control.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the advective speed"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then
    echo "acousticFoam gates FAILED"
    exit 1
fi
echo "acousticFoam gates passed"
