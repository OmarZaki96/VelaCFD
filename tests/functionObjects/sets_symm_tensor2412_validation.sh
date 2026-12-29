#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's sets function object on a symmetric-tensor field, as
# the v2412 nonOrthogonalChannel tutorial samples turbulenceProperties:R
# with postProcess: cellPoint interpolation with the point constraints of
# the symmetry, symmetryPlane and wedge patches applied to the tensor
# (the transforms and corner constraints), all fields of a set in one raw
# file (scalars, then symmetric tensors), and v2412's "Sampled set:" log.
# A 2-D skewed block (empty front and back, symmetry top, symmetryPlane
# outlet, fixedValue wall); R and k vary from cell to cell. The .xy files
# against OpenFOAM v2412's, stored in tests/functionObjects/data/
# setsSymmTensor2412, to 1e-12 of each file's largest value, and the log
# lines of the sets.
# Must-fail control: interpolationScheme cell must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/sets_symm_tensor2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "sets_symm_tensor2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: sets_symm_tensor2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/setsSymmTensor2412"
TOL=${VELA_SETS_SYMM_TOL:-1e-12}
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# Fields that vary from cell to cell, by cell index (blockMesh numbers the
# cells alike for both codes).
writeFields() {  # <case dir> <nCells>
    python3 - "$1" "$2" <<'PY'
import math, sys
c, n = sys.argv[1], int(sys.argv[2])
hdr = lambda cls, obj: ('/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
                        f'FoamFile {{ version 2.0; format ascii; class {cls}; object {obj}; }}\n')
R = []
k = []
for i in range(n):
    a = 0.01 * (1 + 0.5 * math.sin(0.37 * i))
    R.append((a, 0.3 * a * math.cos(0.11 * i), 0.1 * a, 0.7 * a + 0.002 * (i % 5), -0.2 * a, 0.5 * a))
    k.append(0.5 * (R[-1][0] + R[-1][3] + R[-1][5]))
bf = ('boundaryField\n{\n    inlet { type zeroGradient; }\n    outlet { type symmetryPlane; }\n'
      '    top { type symmetry; }\n    frontAndBack { type empty; }\n    wall { type fixedValue; value uniform %s; }\n}\n')
with open(f'{c}/1/turbulenceProperties:R', 'w') as f:
    f.write(hdr('volSymmTensorField', 'turbulenceProperties:R'))
    f.write('dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<symmTensor>\n%d\n(\n' % n)
    for r in R:
        f.write('(%s)\n' % ' '.join('%.17g' % x for x in r))
    f.write(')\n;\n' + bf % '(1e-4 2e-5 0 3e-4 0 2e-4)')
with open(f'{c}/1/k', 'w') as f:
    f.write(hdr('volScalarField', 'k'))
    f.write('dimensions [0 2 -2 0 0 0 0];\ninternalField nonuniform List<scalar>\n%d\n(\n' % n)
    for x in k:
        f.write('%.17g\n' % x)
    f.write(')\n;\n' + bf % '3e-4')
PY
}

makeCase() {  # <dir> <interpolationScheme>
    local c=$1 s=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/1"
    { hdr dictionary blockMeshDict; cat <<'X'
vertices ((0 0 0) (1 0.2 0) (1 1 0) (0.3 1 0) (0 0 0.1) (1 0.2 0.1) (1 1 0.1) (0.3 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (9 7 1) simpleGrading (1.3 0.7 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type symmetryPlane; faces ((1 2 6 5)); }
    top { type symmetry; faces ((3 7 6 2)); }
    wall { type wall; faces ((0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { hdr dictionary controlDict; cat <<'X'
application simpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
X
    } > "$c/system/controlDict"
    # A function file of its own, run with postProcess -func (which reads
    # the fields it names), as the tutorial's sampleR.
    { hdr dictionary sampleR; cat <<X
type sets; libs (sampling); interpolationScheme $s; setFormat raw;
executeControl writeTime; writeControl writeTime;
fields (turbulenceProperties:R k);
sets
{
    onTop { type cloud; axis xyz; points ((0.6 1 0.05) (1 1 0.05) (0.65 0.6 0.05)); }
    line { type midPoint; axis y; start (0.5 0.05 0.05); end (0.5 1 0.05); }
    across { type uniform; axis distance; start (0.05 0.5 0.05); end (1 0.62 0.05); nPoints 13; }
}
X
    } > "$c/system/sampleR"
    { hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$c/system/fvSchemes"
    { hdr dictionary fvSolution; echo "solvers {}"; } > "$c/system/fvSolution"
}

FILES="onTop_k_turbulenceProperties:R.xy line_k_turbulenceProperties:R.xy across_k_turbulenceProperties:R.xy"

# The sets' log lines: from "Sampled set:" to the blank line after it.
setLog() {  # <log>
    sed -n '/^Sampled set:/,/^$/p' "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" cellPoint
    (cd "$of" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed (see $of)"; exit 1; }
    writeFields "$of" 63
    (cd "$of" && postProcess -func sampleR -latestTime > log.sets 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $FILES; do cp "$of/postProcessing/sampleR/1/$f" "$REF/$f"; done
    setLog "$of/log.sets" > "$REF/log.sets"
    echo "references written to $REF"
    exit 0
fi

compareFiles() {  # <dir>
    python3 - "$1" "$REF" "$TOL" $FILES <<'PY'
import os, sys
d, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
bad = False
for f in sys.argv[4:]:
    p = os.path.join(d, f)
    r = [[float(x) for x in l.split()] for l in open(os.path.join(ref, f))]
    a = [[float(x) for x in l.split()] for l in open(p)] if os.path.exists(p) else None
    if a is None or len(a) != len(r) or any(len(x) != len(y) for x, y in zip(a, r)):
        print(f"  {f}: {'missing' if a is None else len(a)} rows, reference {len(r)}  FAILED")
        bad = True
        continue
    top = max([1e-300] + [abs(v) for y in r for v in y])
    worst = max([0.0] + [abs(x - y) for u, w in zip(a, r) for x, y in zip(u, w)]) / top
    print(f"  {f}: {worst:.3e} of max  {'ok' if worst <= tol else 'FAILED'}")
    bad |= worst > tol
sys.exit(1 if bad else 0)
PY
}

run() {  # <dir> <scheme>
    makeCase "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed (see $1)"; return 1; }
    writeFields "$1" 63
    (cd "$1" && "$BUILD/vela" postProcess -func sampleR -latestTime > log.sets 2>&1) ||
        { echo "vela postProcess failed (see $1)"; tail -5 "$1/log.sets"; return 1; }
}

echo "sets on a symmetric tensor (v2412):"
run "$WORK/vela" cellPoint
ok=1
compareFiles "$WORK/vela/postProcessing/sampleR/1" || ok=0
if diff <(setLog "$WORK/vela/log.sets") "$REF/log.sets" > /dev/null; then
    echo "  log: ok"
else
    echo "  log: FAILED"
    diff <(setLog "$WORK/vela/log.sets") "$REF/log.sets" || true
    ok=0
fi
[ $ok = 1 ] || { echo "sets symmetric tensor: FAILED"; exit 1; }

echo "must-fail control (interpolationScheme cell):"
run "$WORK/control" cell
if compareFiles "$WORK/control/postProcessing/sampleR/1"; then
    echo "control unexpectedly passed"
    exit 1
fi
echo "control failed as required"
echo "sets symmetric tensor: PASSED"
