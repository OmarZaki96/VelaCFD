#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14's case syntax, on a small 2-D channel
# (OpenFOAM 14 incompressibleFluid, kEpsilon, steady, 3 iterations, linear
# and upwind schemes, tight tolerances) written the way OpenFOAM 14's own
# tutorials are:
#   - named dimension sets: [velocity], [kinematicPressure],
#     [turbulentKineticEnergy], [turbulentEpsilon], [turbulentViscosity],
#     and nu in units ([m^2/s])
#   - values with units: an inflow angle of 10 [deg], a mixing length of
#     5 [mm]
#   - #codeBlock ... #endCodeBlock around #codeInclude and #calc lines that
#     use a typed macro ($<scalar>angle) of a value with units
#   - #print in constant/momentumTransport
#   - internalField { type zonal; ... } for k (a box zone)
#   - functionalFixedValue with a zonal value on the U inlet (a box zone
#     filtered by the inlet patch)
#   - the renamed turbulence inlets turbulentKineticEnergy (intensity) and
#     turbulentEpsilon (mixing length)
#   - model coefficients in a dictionary named by the model (kEpsilon {
#     C1 ...; }, not kEpsilonCoeffs), with a non-default C1
#   - #include "file"(name=value): the epsilon inlet from a file that reads
#     the argument $len
#   - int() in #calc (the number of cells along the channel)
# OpenFOAM v1912, which CI installs, is not OpenFOAM 14, so the internal
# fields at the last iteration are compared with the ones OpenFOAM 14
# wrote, stored gzipped in tests/io/data/of14CaseSyntax, to 1e-9 relative.
# Must-fail control: the k zone box moved (y <= 0.004 instead of 0.006)
# must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/io/of14_case_syntax_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of14_case_syntax_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_case_syntax_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14CaseSyntax"
FIELDS="U p k epsilon nut"
LAST=3
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# OpenFOAM 14's banner: Vela reads the release from it.
banner() {
    cat <<'X'
/*--------------------------------*- C++ -*----------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://openfoam.org
    \\  /    A nd           | Version:  14
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/
X
}
header() { banner; printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"; }

# setup <dir> <k zone upper y>
setup() {
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.01;
vertices ( (0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 0.1) (4 0 0.1) (4 1 0.1) (0 1 0.1) );
nx #calc "int(24.7)";
blocks ( hex (0 1 2 3 4 5 6 7) ($nx 10 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict; cat <<X
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $LAST; deltaT 1;
writeControl timeStep; writeInterval $LAST; writeFormat ascii; writePrecision 15;
timeFormat general; timePrecision 6; runTimeModifiable false;
X
    } > "$c/system/controlDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,epsilon) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
X
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    "(U|k|epsilon)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
SIMPLE { nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; consistent no; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; ".*" 0.7; } }
X
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo "viscosityModel constant; nu 1e-05 [m^2/s];"; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; cat <<'X'
simulationType RAS;
RAS
{
    model kEpsilon;
    turbulence on;
    #print
    kEpsilon { C1 1.5; }
}
X
    } > "$c/constant/momentumTransport"
    { header volVectorField U; cat <<'X'
speed 2;
angle 10 [deg];

#codeBlock
#codeInclude "transform.H"
Uinlet #calc "$speed*vector(cos($<scalar>angle), sin($<scalar>angle), 0)";
Uhalf #calc "0.5*$speed*vector(cos($<scalar>angle), sin($<scalar>angle), 0)";
#endCodeBlock

dimensions [velocity];
internalField uniform $Uinlet;
boundaryField
{
    inlet
    {
        type functionalFixedValue;
        value
        {
            type zonal;
            defaultValue $Uhalf;
            zones
            {
                lower
                {
                    type box;
                    zone { type patch; patch inlet; }
                    box (-1 -1 -1) (1 0.005 1);
                    value $Uinlet;
                }
            }
        }
    }
    outlet { type inletOutlet; inletValue uniform (0 0 0); value $internalField; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/U"
    { header volScalarField p; cat <<'X'
dimensions [kinematicPressure];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/p"
    { header volScalarField k; cat <<X
dimensions [turbulentKineticEnergy];
internalField
{
    type zonal;
    defaultValue 0.01;
    zones
    {
        core
        {
            type box;
            box (0.01 0.002 -1) (0.03 $2 1);
            value 0.03;
        }
    }
}
boundaryField
{
    inlet { type turbulentKineticEnergy; intensity 0.05; value uniform 0.01; }
    outlet { type inletOutlet; inletValue uniform 0.01; value uniform 0.01; }
    walls { type kqRWallFunction; value uniform 0.01; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/k"
    { header volScalarField epsilon; cat <<'X'
dimensions [turbulentEpsilon];
internalField uniform 0.05;
boundaryField
{
    #include "../constant/epsilonInlet"(len=5 [mm])
    outlet { type inletOutlet; inletValue uniform 0.05; value uniform 0.05; }
    walls { type epsilonWallFunction; value uniform 0.05; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/epsilon"
    { header dictionary epsilonInlet; cat <<'X'
inlet { type turbulentEpsilon; mixingLength $len; value uniform 0.05; }
X
    } > "$c/constant/epsilonInlet"
    { header volScalarField nut; cat <<'X'
dimensions [turbulentViscosity];
internalField uniform 0;
boundaryField
{
    inlet { type calculated; value uniform 0; }
    outlet { type calculated; value uniform 0; }
    walls { type nutkWallFunction; value uniform 0; }
    frontAndBack { type empty; }
}
X
    } > "$c/0/nut"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamRun >/dev/null || { echo "OpenFOAM 14 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setup "$WORK/ref" 0.006
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
    for f in $FIELDS; do gzip -9 -n -c "$WORK/ref/$LAST/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <dir> <k zone upper y>
run() {
    setup "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) || {
        echo "   vela failed (see $1/log.vela)"; tail -5 "$1/log.vela" || true; return 1
    }
}

# compare <dir>: the internal field of every field against the stored one.
compare() {
    python3 - "$REF" "$1/$LAST" $FIELDS <<'PY'
import gzip, re, sys
ref, out, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def internal(text):
    # "internalField nonuniform List<type> N ( ... )": the N values only
    # (Vela also writes the file's other top-level entries after the list).
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", text)
    if not m:
        raise ValueError("no nonuniform internalField")
    n = int(m.group(2)) * {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9}[m.group(1)]
    return [float(v) for v in num.findall(text[m.end():])[:n]]
ok = True
if not fields:
    print("   no fields to compare"); sys.exit(1)
for f in fields:
    try:
        a = internal(gzip.open(f"{ref}/{f}.gz", "rt").read())
    except OSError:
        print(f"   {f}: no stored reference"); ok = False; continue
    try:
        b = internal(open(f"{out}/{f}").read())
    except (OSError, ValueError) as e:
        print(f"   {f}: no output ({e})"); ok = False; continue
    if len(a) != len(b) or not a:
        print(f"   {f}: {len(b)} values, reference {len(a)}"); ok = False; continue
    scale = max(abs(v) for v in a) or 1
    worst = max(abs(p - q) for p, q in zip(a, b)) / scale
    flag = worst <= 1e-9
    ok &= flag
    print(f"   {f}: {len(b)} values, max difference {worst:.2e} of max |{f}|" + ("" if flag else "  > 1e-9"))
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
echo "-- channel in OpenFOAM 14 syntax ($LAST iterations)"
if run "$WORK/vela" 0.006 && compare "$WORK/vela"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED syntax"; fi
if [ -d "$WORK/vela" ] && ! grep -q "OpenFOAM 14 case: run with OpenFOAM 13 forms" "$WORK/vela/log.vela"; then
    echo "   the log does not name the OpenFOAM 14 case"; FAILED="$FAILED log"
fi

echo "-- control: the k zone box moved to y <= 0.004 (must FAIL)"
if ! run "$WORK/control" 0.004; then
    FAILED="$FAILED control"
elif compare "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with another zone"; FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

if [ -n "$FAILED" ]; then echo "== OpenFOAM 14 case syntax validation: FAILED:$FAILED"; exit 1; fi
echo "== OpenFOAM 14 case syntax validation: PASS"
