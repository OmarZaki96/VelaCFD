#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 potentialFoam cases: the OpenFOAM 13 command
# line (`potentialFoam -functionObjects -writePhi -writep`, which always
# writes phi), a coded function object using OpenFOAM 13's
# polyBoundaryMesh::findIndex, and blockMesh's OpenFOAM 13
# `arc <a> <b> <angle> (<axis>)` edges, including a helical one. OpenFOAM
# v1912, which CI installs, is not OpenFOAM 13, so the run is compared with
# the results OpenFOAM 13 computed, stored gzipped in
# tests/solvers/data/foundationPotential.
#
# Case "channel": a 2-D 24x12 channel whose lower wall is a 30 degree arc,
# uniform inflow, Phi/U/p/phi and the coded field idx within 1e-10.
# Case "helix": one 6x6x8 block whose four axial edges are helical arcs
# (90 degrees about z with rise 1); the points within 1e-12.
# Must-fail control: the channel with a 32 degree arc must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/solvers/foundation_potential_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_potential_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_potential_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationPotential"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

common() {  # <dir>
    mkdir -p "$1/system" "$1/constant" "$1/0"
    { header dictionary controlDict; cat <<'X'
startFrom       startTime;
startTime       0;
stopAt          nextWrite;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  17;
X
    } > "$1/system/controlDict"
}

channel() {  # <dir> <arc angle>
    local d=$1
    rm -rf "${d:?}"
    common "$d"
    cat >> "$d/system/controlDict" <<'X'
functions
{
    idx
    {
        type            coded;
        libs            ("libutilityFunctionObjects.so");
        codeEnd
        #{
            const volVectorField& U = mesh().lookupObject<volVectorField>("U");
            const label outletI = mesh().boundaryMesh().findIndex("outlet");
            volScalarField idx("idx", mag(U)*scalar(outletI + 1));
            idx.write();
        #};
    }
}
X
    { header dictionary blockMeshDict; cat <<X
vertices ( (0 0 0) (3 0 0) (3 1 0) (0 1 0) (0 0 0.1) (3 0 0.1) (3 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 12 1) simpleGrading (1 1 1) );
edges ( arc 0 1 $2 (0 0 1) arc 4 5 $2 (0 0 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default none; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) bounded Gauss linear; div(div(phi,U)) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    Phi { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 10000; }
    p { $Phi; }
}
potentialFlow { nNonOrthogonalCorrectors 3; }
X
    } > "$d/system/fvSolution"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    walls { type slip; }
    frontAndBack { type empty; }
}
X
    } > "$d/0/U"
    { header volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
X
    } > "$d/0/p"
}

helix() {  # <dir>
    rm -rf "${1:?}"
    common "$1"
    { header dictionary blockMeshDict; cat <<'X'
vertices ( (1 0 0) (2 0 0) (2 0.5 0) (1 0.5 0) (0 1 1) (0 2 1) (-0.5 2 1) (-0.5 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 6 8) simpleGrading (1 1 2) );
edges ( arc 0 4 90 (0 0 1) arc 1 5 90 (0 0 1) arc 2 6 90 (0 0 1) arc 3 7 90 (0 0 1) );
boundary ( walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); } );
X
    } > "$1/system/blockMeshDict"
}

FIELDS="Phi U p phi idx"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF/channel" "$REF/helix"
    channel "$WORK/ref" 30
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 &&
        potentialFoam -functionObjects -writePhi -writep > log.potentialFoam 2>&1)
    for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/0/$f" > "$REF/channel/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/channel/points.gz"
    helix "$WORK/refh"
    (cd "$WORK/refh" && blockMesh > log.blockMesh 2>&1)
    gzip -9 -n -c "$WORK/refh/constant/polyMesh/points" > "$REF/helix/points.gz"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# compare <file in ref> <file> <tolerance>: internal values (or points)
# within the tolerance relative to the largest reference value.
compare() {
    python3 - "$1" "$2" "$3" <<'PY'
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
sys.exit(0 if d <= float(sys.argv[3]) else 1)
PY
}

# runChannel <dir> <angle>
runChannel() {
    channel "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -3 "$1/log.blockMesh"; return 1; }
    (cd "$1" && "$BUILD/vela" -strict -solver potentialFoam -functionObjects -writePhi -writep \
        > log.potentialFoam 2>&1) || {
        echo "   vela failed (see $1/log.potentialFoam)"
        tail -5 "$1/log.potentialFoam" || true
        return 1
    }
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
echo "-- channel: potentialFoam -functionObjects -writePhi -writep, coded findIndex, arc angle form"
ok=1
if runChannel "$WORK/channel" 30; then
    compare "$REF/channel/points.gz" "$WORK/channel/constant/polyMesh/points" 1e-12 || ok=0
    for f in $FIELDS; do compare "$REF/channel/$f.gz" "$WORK/channel/0/$f" 1e-10 || ok=0; done
else
    ok=0
fi
if [ $ok = 1 ]; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED channel"; fi

echo "-- helix: helical arc edges"
helix "$WORK/helix"
if (cd "$WORK/helix" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) &&
    compare "$REF/helix/points.gz" "$WORK/helix/constant/polyMesh/points" 1e-12; then
    echo "   PASS"
else
    echo "   FAILED"
    FAILED="$FAILED helix"
fi

echo "-- control: the channel with a 32 degree arc (must FAIL)"
if ! runChannel "$WORK/control" 32; then
    FAILED="$FAILED control"
elif compare "$REF/channel/U.gz" "$WORK/control/0/U" 1e-10 > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with a different arc"
    FAILED="$FAILED control"
else
    echo "   control: FAILED as it must ($(tail -1 "$WORK/control.log" | sed 's/^ *//'))"
fi

if [ -n "$FAILED" ]; then
    echo "== foundation potentialFoam validation: FAILED:$FAILED"
    exit 1
fi
echo "== foundation potentialFoam validation: PASS"
