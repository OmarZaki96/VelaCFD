#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 legacy-application cases: `vela -solver
# laplacianFoam` on a case in the OpenFOAM 13 form (controlDict without an
# `application` entry, FoamFile headers without `version`, DT in
# constant/physicalProperties). VelaCFD must run it in the Foundation
# dialect, whose face centres (OpenFOAM 13 face::areaAndCentre) differ from
# v1912's on non-planar faces. OpenFOAM v1912, which CI installs, is not
# OpenFOAM 13, so the run is compared with the result OpenFOAM 13 computed,
# stored gzipped in tests/solvers/data/foundationLegacyLaplacian.
#
# Case: one 12x12x4 block whose vertices are moved off a box, so that most
# faces are non-planar; T fixed at 273 and 573 on two opposite sides,
# Gauss linear corrected with 2 non-orthogonal correctors, 20 Euler steps.
# T must agree to 1e-10 relative.
# Must-fail control: the same case with `version 2.0;` in every header (a
# v1912 case, so v1912 face centres) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/solvers/foundation_legacy_laplacian_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_legacy_laplacian_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_legacy_laplacian_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationLegacyLaplacian"
END=0.2
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object> [version]
    printf 'FoamFile\n{\n%s    format      ascii;\n    class       %s;\n    object      %s;\n}\n' \
        "${3:+    version     2.0;
}" "$1" "$2"
}

# setup <dir> [version]: the case in the OpenFOAM 13 form (with a v1912
# `version` header entry when the second argument is given).
setup() {
    local d=$1 v=${2:-}
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict "$v"; cat <<'X'
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.2;
deltaT          0.01;
writeControl    timeStep;
writeInterval   20;
writeFormat     ascii;
writePrecision  17;
timePrecision   6;
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict "$v"; cat <<'X'
vertices
(
    (0 0 0) (1.1 0.05 0.08) (1.25 1.3 -0.1) (-0.1 1.0 0.12)
    (0.07 -0.06 0.4) (1.0 0.1 0.55) (1.15 1.2 0.38) (0.05 1.12 0.6)
);
blocks ( hex (0 1 2 3 4 5 6 7) (12 12 4) simpleGrading (1 1 1) );
boundary
(
    cold { type patch; faces ((0 4 7 3)); }
    hot { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes "$v"; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default none; laplacian(DT,T) Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution "$v"; cat <<'X'
solvers { T { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; } }
SIMPLE { nNonOrthogonalCorrectors 2; }
X
    } > "$d/system/fvSolution"
    { header dictionary physicalProperties "$v"; echo "DT DT [0 2 -1 0 0 0 0] 0.05;"; } > "$d/constant/physicalProperties"
    { header volScalarField T "$v"; cat <<'X'
dimensions [0 0 0 1 0 0 0];
internalField uniform 273;
boundaryField
{
    cold { type fixedValue; value uniform 273; }
    hot { type fixedValue; value uniform 573; }
    walls { type zeroGradient; }
}
X
    } > "$d/0/T"
    # v1912's laplacianFoam reads DT from transportProperties.
    [ -n "$v" ] && cp "$d/constant/physicalProperties" "$d/constant/transportProperties"
    return 0
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setup "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && laplacianFoam > log.laplacianFoam 2>&1)
    gzip -9 -n -c "$WORK/ref/$END/T" > "$REF/T.gz"
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <dir> [version]
run() {
    setup "$1" "${2:-}"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    (cd "$1" && "$BUILD/vela" -strict -solver laplacianFoam > log.laplacianFoam 2>&1) || {
        echo "   vela failed (see $1/log.laplacianFoam)"
        tail -5 "$1/log.laplacianFoam" || true
        return 1
    }
}

# compare <file in ref> <file>: internal values within 1e-10 relative.
compare() {
    python3 - "$1" "$2" <<'PY'
import gzip, re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def values(text):
    i = text.find("internalField")
    body = text[i:] if i >= 0 else text[text.index("// *"):]
    body = body[: body.find("boundaryField")] if "boundaryField" in body else body
    return [float(x) for x in num.findall(body)][1:]
a = values(gzip.open(sys.argv[1], "rt").read())
b = values(open(sys.argv[2]).read())
if len(a) != len(b):
    print(f"   {sys.argv[2]}: {len(b)} values, reference {len(a)}")
    sys.exit(1)
d = max(abs(x - y) for x, y in zip(a, b)) / max(abs(x) for x in a)
print(f"   {sys.argv[2].split('/')[-1]}: max |diff| / max |ref| = {d:.3e}")
sys.exit(0 if d <= 1e-10 else 1)
PY
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
echo "-- laplacianFoam, OpenFOAM 13 form (20 steps)"
if run "$WORK/vela" && compare "$REF/points.gz" "$WORK/vela/constant/polyMesh/points" &&
    compare "$REF/T.gz" "$WORK/vela/$END/T"; then
    echo "   PASS"
else
    echo "   FAILED"
    FAILED="$FAILED of13"
fi

echo "-- control: the same case with v1912 headers (must FAIL)"
if ! run "$WORK/control" v1912; then
    FAILED="$FAILED control"
elif compare "$REF/T.gz" "$WORK/control/$END/T" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with v1912 face centres"
    FAILED="$FAILED control"
else
    echo "   control: FAILED as it must ($(tail -1 "$WORK/control.log" | sed 's/^ *//'))"
fi

if [ -n "$FAILED" ]; then
    echo "== foundation legacy laplacianFoam validation: FAILED:$FAILED"
    exit 1
fi
echo "== foundation legacy laplacianFoam validation: PASS"
