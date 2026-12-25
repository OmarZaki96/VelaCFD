#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's surfaceFieldValue with a zone generator
# in place of a faceZone name (OpenFOAM 13 generatedFaceZone, as in its
# potentialFreeSurfaceOscillatingBox tutorial):
#   lidAvg    faceZone { type box; ...; zone { type patch; patch movingWall; } }
#             (the lid faces with centres in a box), areaAverage of p and U
#   wallsSum  faceZone { type patch; patches (...); name walls; }, sum of p
# and OpenFOAM 13's weights (weightField, or the product of weightFields,
# applied to sum, average and areaAverage alike; v1912 weights only its
# weighted* operations):
#   weightedSum       sum of p and U on movingWall, weightField p
#   weightedAverages  areaAverage of p and U on movingWall, weightFields (p p)
#   weightedMean      average of p on fixedWalls, weightField p
# and the Foundation's residuals (res, fields (p U)): the columns in the
# listed order, U's solved components only, an N/A row at the start time;
# and a volFieldValue of a field made only after the start (mag(U) with
# executeAtStart no): its file in the first step's time directory.
# on a laminar 2-D lid-driven cavity (OpenFOAM 13 incompressibleFluid, 4
# steps, linear schemes, tight tolerances). OpenFOAM v1912, which CI
# installs, is not OpenFOAM 13, so the output files are compared with the
# ones OpenFOAM 13 wrote, stored gzipped in
# tests/functionObjects/data/foundationGeneratedZone: the header lines
# exactly ("# Selection : faceZone(faceZone)", Faces, Area), the rows to
# 1e-9 relative, with OpenFOAM 13's row at the start time.
# Must-fail control: the box shortened (x <= 0.06 instead of 0.07) must
# FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/foundation_generated_zone_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_generated_zone_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_generated_zone_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationGeneratedZone"
FOS="lidAvg wallsSum weightedSum weightedAverages weightedMean res volMagU"
datFile() {  # the file under postProcessing/<name>/
    case $1 in
        res) echo 0/residuals.dat ;;
        volMagU) echo 0.005/volFieldValue.dat ;;
        *) echo 0/surfaceFieldValue.dat ;;
    esac
}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() { printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"; }

# setup <dir> <box upper x>
setup() {
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict; cat <<X
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.02; deltaT 0.005;
writeControl timeStep; writeInterval 4; writeFormat ascii; writePrecision 10;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    lidAvg
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields no;
        faceZone
        {
            type box;
            box (0.02 -1 -1) ($2 1 1);
            zone { type patch; patch movingWall; }
        }
        operation areaAverage;
        fields (p U);
    }
    wallsSum
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields no;
        faceZone { type patch; patches (fixedWalls movingWall); name walls; }
        operation sum;
        fields (p);
    }
    weightedSum
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields no;
        patch movingWall;
        operation sum;
        fields (p U);
        weightField p;
    }
    weightedAverages
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields no;
        patch movingWall;
        operation areaAverage;
        fields (p U);
        weightFields (p p);
    }
    magU { type mag; libs ("libfieldFunctionObjects.so"); field U; executeAtStart no; }
    volMagU
    {
        type volFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields no;
        operation volIntegrate; cellZone all; fields (mag(U));
    }
    res
    {
        type residuals; libs ("libutilityFunctionObjects.so");
        writeControl timeStep; writeInterval 1;
        fields (p U);
    }
    weightedMean
    {
        type surfaceFieldValue; libs ("libfieldFunctionObjects.so");
        writeControl timeStep; writeInterval 1; writeFields no;
        patch fixedWalls;
        operation average;
        fields (p);
        weightField p;
    }
}
X
    } > "$c/system/controlDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    pFinal { $p; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo "viscosityModel constant; nu [0 2 -1 0 0 0 0] 0.01;"; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo "simulationType laminar;"; } > "$c/constant/momentumTransport"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/U"
    { header volScalarField p; cat <<'X'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    movingWall { type zeroGradient; }
    fixedWalls { type zeroGradient; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setup "$WORK/ref" 0.07
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
    for f in $FOS; do gzip -9 -n -c "$WORK/ref/postProcessing/$f/$(datFile $f)" > "$REF/$f.dat.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <dir> <box upper x>
run() {
    setup "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) || {
        echo "   vela failed (see $1/log.vela)"; tail -5 "$1/log.vela" || true; return 1
    }
}

# compare <dir>: every function object's file against the stored one.
compare() {
    python3 - "$REF" "$1" $FOS <<'PY'
import gzip, re, sys
ref, out, fos = sys.argv[1], sys.argv[2], sys.argv[3:]
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
ok = True
for fo in fos:
    a = gzip.open(f"{ref}/{fo}.dat.gz", "rt").read().splitlines()
    try:
        dat = {"res": "0/residuals.dat", "volMagU": "0.005/volFieldValue.dat"}.get(fo, "0/surfaceFieldValue.dat")
        b = open(f"{out}/postProcessing/{fo}/{dat}").read().splitlines()
    except OSError:
        print(f"   {fo}: no output"); ok = False; continue
    ha = [l for l in a if l.startswith("#")]
    hb = [l for l in b if l.startswith("#")]
    ra = [l for l in a if not l.startswith("#")]
    rb = [l for l in b if not l.startswith("#")]
    if ha != hb:
        print(f"   {fo}: header differs:\n     {ha}\n     {hb}"); ok = False; continue
    if len(ra) != len(rb):
        print(f"   {fo}: {len(rb)} rows, reference {len(ra)}"); ok = False; continue
    worst = 0.0
    for x, y in zip(ra, rb):
        va = [float(v) for v in num.findall(x)]
        vb = [float(v) for v in num.findall(y)]
        if len(va) != len(vb) or x.count("N/A") != y.count("N/A"):
            worst = float("inf"); break
        scale = max([abs(v) for v in va[1:]] + [0]) or 1
        worst = max(worst, max(abs(p - q) for p, q in zip(va, vb)) / scale)
    flag = worst <= 1e-9
    ok &= flag
    print(f"   {fo}: header identical, {len(rb)} rows, max relative difference {worst:.2e}"
          + ("" if flag else "  > 1e-9"))
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
echo "-- cavity with generated face zones (4 steps)"
if run "$WORK/vela" 0.07 && compare "$WORK/vela"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED zones"; fi

echo "-- control: the box shortened to x <= 0.06 (must FAIL)"
if ! run "$WORK/control" 0.06; then
    FAILED="$FAILED control"
elif compare "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with another box"; FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

if [ -n "$FAILED" ]; then echo "== foundation generated zone validation: FAILED:$FAILED"; exit 1; fi
echo "== foundation generated zone validation: PASS"
