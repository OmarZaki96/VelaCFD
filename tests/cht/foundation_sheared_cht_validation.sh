#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's heat fluxes on non-orthogonal meshes in
# a steady foamMultiRun case (regionSolvers { solid solid; fluid fluid; })
# against stored OpenFOAM 13 results.
# OpenFOAM 13's solid heat flux (and the fluid's Fourier and eddyDiffusivity
# models) is -laplacian(kappa, T) taken explicitly, with T's patch values
# just evaluated, plus an implicit correction in the energy; its
# non-orthogonal part therefore comes from the evaluated wall temperatures,
# not from the energy's face values of the last evaluation. The default
# laminar model (unityLewisFourier, no constant/fluid/thermophysicalTransport)
# is -laplacian(alphahe, he), whose non-orthogonal part keeps those old face
# values.
#
# Case: a 2-D sheared channel (x shifted by y/2, every face 26.6 degrees
# non-orthogonal): an aluminium plate (20x6 cells, base at 400 K, e solved
# with GAMG) under laminar water (20x6 cells, inlet 2 mm/s at 300 K,
# inletOutlet outlet), coupledTemperature on the interface, everything
# starting at 300 K; the tutorial shellAndTubeHeatExchanger's thermo,
# schemes and controls; 3 steady iterations, the solid solved first.
# Two cases: the default laminar model and `laminar { model Fourier; }`.
# Compared: T of both regions relative to its change from 300 K, U and
# p_rgh relative to their largest values; tolerance 1e-8 (the two models
# differ by 1.7e-3).
# Also a probes function object in the solid region: OpenFOAM 13 writes it
# to postProcessing/solid/<name>/0/T (v1912: <name>/solid/0/T), with the
# start-time row; compared to the stored file within the same tolerance.
# Must-fail control: the default-model run against the Fourier reference.
#
# The meshes (OpenFOAM 13 blockMesh + splitMeshRegions -cellZones) are
# stored with the reference. MAKE_REFERENCE=1 with OpenFOAM 13 sourced
# rewrites the stored reference.
#
# Usage: tests/cht/foundation_sheared_cht_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_sheared_cht_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_sheared_cht_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationShearedCht"
END=3
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

# setup <dir> <default|fourier>: everything but the region meshes.
setup() {
    local d=$1 model=$2
    rm -rf "${d:?}"
    mkdir -p "$d/system/fluid" "$d/system/solid" "$d/constant/fluid" "$d/constant/solid" "$d/0/fluid" "$d/0/solid"
    { header dictionary controlDict; cat <<'X'
regionSolvers
{
    solid           solid;
    fluid           fluid;
}
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         3;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  15;
timePrecision   6;
functions
{
    solidProbe
    {
        type probes; libs ("libsampling.so"); region solid;
        probeLocations ((0.05 0.004 0.0025)); fields (T);
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.01;
vertices
(
    (0 0 0)     (10 0 0)     (10.5 1 0)   (0.5 1 0)
    (0 0 0.5)   (10 0 0.5)   (10.5 1 0.5) (0.5 1 0.5)
    (11 2 0)    (1 2 0)      (11 2 0.5)   (1 2 0.5)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) solid (20 6 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) fluid (20 6 1) simpleGrading (1 1 1)
);
boundary
(
    inlet  { type patch; faces ((3 7 11 9)); }
    outlet { type patch; faces ((2 8 10 6)); }
    top    { type wall; faces ((9 11 10 8)); }
    base   { type wall; faces ((0 1 5 4)); }
    solidSides { type wall; faces ((0 4 7 3) (1 2 6 5)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; echo; } > "$d/system/fvSchemes"
    { header dictionary fvSolution; echo "PIMPLE { nOuterCorrectors 1; }"; } > "$d/system/fvSolution"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss upwind;
    div(phi,h)      Gauss upwind;
    div(phi,K)      Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fluid/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    "p_rgh.*" { solver GAMG; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
    "(U|h).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
}
PIMPLE { momentumPredictor yes; }
relaxationFactors
{
    fields { rho 1.0; p_rgh 0.7; }
    equations { U 0.3; h 0.7; }
}
X
    } > "$d/system/fluid/fvSolution"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/solid/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers { "e.*" { solver GAMG; smoother symGaussSeidel; tolerance 1e-12; relTol 0; } }
PIMPLE { nNonOrthogonalCorrectors 0; }
X
    } > "$d/system/solid/fvSolution"
    { header dictionary physicalProperties; cat <<'X'
thermoType
{
    type            heRhoThermo;
    mixture         pureMixture;
    transport       const;
    thermo          hConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { rho 1000; }
    thermodynamics { Cp 4181; hf 0; }
    transport { mu 959e-6; Pr 6.62; }
}
X
    } > "$d/constant/fluid/physicalProperties"
    { header dictionary momentumTransport; echo "simulationType laminar;"; } > "$d/constant/fluid/momentumTransport"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n'; } > "$d/constant/fluid/g"
    if [ "$model" = fourier ]; then
        { header dictionary thermophysicalTransport; echo "laminar { model Fourier; }"; } \
            > "$d/constant/fluid/thermophysicalTransport"
    fi
    { header dictionary physicalProperties; cat <<'X'
thermoType
{
    type            heSolidThermo;
    mixture         pureMixture;
    transport       constIsoSolid;
    thermo          eConst;
    equationOfState rhoConst;
    specie          specie;
    energy          sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 27; }
    equationOfState { rho 2700; }
    transport { kappa 200; }
    thermodynamics { hf 0; Cv 900; }
}
X
    } > "$d/constant/solid/physicalProperties"
    { header volScalarField T; cat <<'X'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet  { type fixedValue; value uniform 300; }
    outlet { type inletOutlet; inletValue uniform 300; value uniform 300; }
    top    { type zeroGradient; }
    fluid_to_solid { type coupledTemperature; value $internalField; }
}
X
    } > "$d/0/fluid/T"
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet  { type fixedValue; value uniform (0.002 0 0); }
    outlet { type pressureInletOutletVelocity; value $internalField; }
    top    { type noSlip; }
    fluid_to_solid { type noSlip; }
}
X
    } > "$d/0/fluid/U"
    { header volScalarField p_rgh; cat <<'X'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    outlet { type fixedValue; value $internalField; }
    ".*"   { type fixedFluxPressure; value $internalField; }
}
X
    } > "$d/0/fluid/p_rgh"
    { header volScalarField p; cat <<'X'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    ".*" { type calculated; value $internalField; }
}
X
    } > "$d/0/fluid/p"
    { header volScalarField T; cat <<'X'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    base       { type fixedValue; value uniform 400; }
    solidSides { type zeroGradient; }
    solid_to_fluid { type coupledTemperature; value $internalField; }
}
X
    } > "$d/0/solid/T"
}

MESHFILES="boundary faces owner neighbour points"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamMultiRun >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for model in default fourier; do
        setup "$WORK/ref-$model" $model
        (cd "$WORK/ref-$model" && blockMesh > log.blockMesh 2>&1 &&
            splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1 &&
            foamMultiRun > log.foamMultiRun 2>&1)
        mkdir -p "$REF/$model/fluid" "$REF/$model/solid"
        for f in T U p_rgh; do gzip -9 -n -c "$WORK/ref-$model/$END/fluid/$f" > "$REF/$model/fluid/$f.gz"; done
        gzip -9 -n -c "$WORK/ref-$model/$END/solid/T" > "$REF/$model/solid/T.gz"
        gzip -9 -n -c "$WORK/ref-$model/postProcessing/solid/solidProbe/0/T" > "$REF/$model/solidProbe.gz"
    done
    for r in fluid solid; do
        mkdir -p "$REF/mesh/$r"
        for f in $MESHFILES; do gzip -9 -n -c "$WORK/ref-default/constant/$r/polyMesh/$f" > "$REF/mesh/$r/$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <dir> <model>
run() {
    setup "$1" "$2"
    for r in fluid solid; do
        mkdir -p "$1/constant/$r/polyMesh"
        for f in $MESHFILES; do gunzip -c "$REF/mesh/$r/$f.gz" > "$1/constant/$r/polyMesh/$f"; done
    done
    (cd "$1" && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) || {
        echo "   vela failed (see $1/log.vela)"
        tail -5 "$1/log.vela" || true
        return 1
    }
}

# compare <reference dir> <run dir>: T (relative to its change from 300 K),
# U and p_rgh (relative to their largest values) within 1e-8.
compare() {
    python3 - "$1" "$2" "$END" <<'PY'
import gzip, re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def internal(text):
    body = text[text.index("internalField"):]
    body = body[: body.index("boundaryField")]
    m = re.search(r"List<\w+>\s*(\d+)\s*\(", body)
    return [float(x) for x in num.findall(body[m.end():])]
ref, run, end = sys.argv[1:4]
ok = True
for region, field in (("solid", "T"), ("fluid", "T"), ("fluid", "U"), ("fluid", "p_rgh")):
    a = internal(gzip.open(f"{ref}/{region}/{field}.gz", "rt").read())
    b = internal(open(f"{run}/{end}/{region}/{field}").read())
    if len(a) != len(b):
        print(f"   {region}/{field}: {len(b)} values, reference {len(a)}"); ok = False; continue
    base = 300.0 if field == "T" else 0.0
    scale = max(abs(x - base) for x in a)
    d = max(abs(x - y) for x, y in zip(a, b)) / scale
    print(f"   {region}/{field}: max |diff| / {scale:.4g} = {d:.3e}")
    ok = ok and d <= 1e-8
try:
    b = open(f"{run}/postProcessing/solid/solidProbe/0/T").read().splitlines()
except OSError:
    b = None
a = gzip.open(f"{ref}/solidProbe.gz", "rt").read().splitlines()
if b is None:
    print("   solidProbe: no postProcessing/solid/solidProbe/0/T"); ok = False
elif [l for l in a if l.startswith("#")] != [l for l in b if l.startswith("#")] or len(a) != len(b):
    print("   solidProbe: header or row count differs"); ok = False
else:
    d = max(abs(float(x) - float(y)) for la, lb in zip(a, b) if not la.startswith("#")
            for x, y in zip(la.split(), lb.split())) / 100.0
    print(f"   solidProbe: {len(b)} lines, max |diff| / 100 = {d:.3e}")
    ok = ok and d <= 1e-8
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
for model in default fourier; do
    echo "-- $model laminar heat flux (3 steady iterations)"
    if run "$WORK/$model" $model && compare "$REF/$model" "$WORK/$model"; then
        echo "   PASS"
    else
        echo "   FAILED"
        FAILED="$FAILED $model"
    fi
done

echo "-- control: the default-model run against the Fourier reference (must FAIL)"
if compare "$REF/fourier" "$WORK/default" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed"
    FAILED="$FAILED control"
else
    echo "   control: FAILED as it must ($(sort -t= -k2 -g "$WORK/control.log" | tail -1 | sed 's/^ *//'))"
fi

if [ -n "$FAILED" ]; then
    echo "== foundation sheared CHT validation: FAILED:$FAILED"
    exit 1
fi
echo "== foundation sheared CHT validation: PASS"
