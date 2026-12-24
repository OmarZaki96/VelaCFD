#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of fields that coded function objects make and keep
# (OpenFOAM v2412's planeChannel productionRate pattern): the code builds a
# volScalarField with IOobject::AUTO_WRITE and IOobject::REGISTER, hands it
# to the run with regIOobject::store, finds it again on later calls with
# getObjectPtr, and sets it from 2 nu (symm(grad U) && symm(grad U)).
# OpenFOAM writes such a field with the run's other fields
# (runTime.write()), before the function objects execute at that time: the
# file of time t holds the values of the call at the previous time step.
# The code also looks up a volSymmTensorField R (null: no Reynolds-stress
# model) and keeps a second field without AUTO_WRITE, which is not written.
#
# Case: a 2-D channel (4x8 cells, inlet, outlet, walls top and bottom),
# laminar simpleFoam, 3 steps, tight solvers.
# Checked: productionRate of times 2 and 3 against the stored v2412 values
# (relative 1e-8), its dimensions, that time 1 has none (the field did not
# exist when v2412 wrote time 1), and that prodNoWrite is never written.
# Must-fail control: the stored time-2 values against Vela's time 3 (the
# values of the current call, which a write after the code would have
# given), which differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/coded/v2412_stored_field_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_stored_field_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_stored_field_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412StoredField"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

setup() {  # <dir>
    local d=$1
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<'X'
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         3;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
purgeWrite      0;
writeFormat     ascii;
writePrecision  12;
timePrecision   6;
runTimeModifiable false;
functions
{
    productionRate1
    {
        type            coded;
        libs            (utilityFunctionObjects);
        name            productionRate;
        writeControl    writeTime;
        codeExecute
        #{
            volScalarField* prod = mesh().getObjectPtr<volScalarField>("productionRate");
            if (!prod)
            {
                prod = new volScalarField
                (
                    IOobject
                    (
                        "productionRate",
                        mesh().time().timeName(),
                        mesh(),
                        IOobject::NO_READ,
                        IOobject::AUTO_WRITE,
                        IOobject::REGISTER
                    ),
                    mesh(),
                    dimensionedScalar(sqr(dimLength)/pow3(dimTime), Zero)
                );
                regIOobject::store(prod);
            }
            volScalarField* kept = mesh().getObjectPtr<volScalarField>("prodNoWrite");
            if (!kept)
            {
                kept = new volScalarField
                (
                    IOobject
                    (
                        "prodNoWrite",
                        mesh().time().timeName(),
                        mesh(),
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        IOobject::REGISTER
                    ),
                    mesh(),
                    dimensionedScalar(sqr(dimLength)/pow3(dimTime), Zero)
                );
                regIOobject::store(kept);
            }
            const volVectorField& U = mesh().lookupObject<volVectorField>("U");
            const volSymmTensorField* R = mesh().getObjectPtr<volSymmTensorField>("R");
            if (R)
            {
                *prod = 0.5*mag(tr(-twoSymm((*R) & fvc::grad(U))));
            }
            else
            {
                const dimensionedScalar nu("nu", sqr(dimLength)/dimTime, 1e-4);
                *prod = 2*nu*(symm(fvc::grad(U)) && symm(fvc::grad(U)));
            }
            *kept = 2*(*prod);
        #};
    }
}
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 0.1) (2 0 0.1) (2 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (4 8 1) simpleGrading (1 4 1));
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
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 0;
    consistent no;
}
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
X
    } > "$d/system/fvSolution"
    { header dictionary transportProperties; printf 'transportModel Newtonian;\nnu 1e-4;\n'; } \
        > "$d/constant/transportProperties"
    { header dictionary turbulenceProperties; printf 'simulationType laminar;\n'; } \
        > "$d/constant/turbulenceProperties"
    field() {  # <class> <name> <dims> <internal> <inlet> <outlet> <walls>
        { header "$1" "$2"; cat <<X
dimensions $3;
internalField uniform $4;
boundaryField
{
    inlet { $5 }
    outlet { $6 }
    walls { $7 }
    frontAndBack { type empty; }
}
X
        } > "$d/0/$2"
    }
    field volVectorField U "[0 1 -1 0 0 0 0]" "(1 0 0)" "type fixedValue; value uniform (1 0 0);" \
        "type zeroGradient;" "type noSlip;"
    field volScalarField p "[0 2 -2 0 0 0 0]" 0 "type zeroGradient;" "type fixedValue; value uniform 0;" \
        "type zeroGradient;"
}

values() {  # <field file>: dimensions then one cell value per line
    python3 - "$1" <<'PY'
import re, sys
t = open(sys.argv[1]).read()
print(" ".join(re.search(r"dimensions\s+(\[[^]]*\])", t).group(1).split()))
m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", t)
print("\n".join(t[m.end():].split(")")[0].split()[: int(m.group(1))]))
PY
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    setup "$WORK/ref"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1)
    mkdir -p "$REF"
    for t in 2 3; do values "$WORK/ref/$t/productionRate" > "$REF/productionRate.$t"; done
    gzip -nf "$REF"/productionRate.?
    echo "reference written to $REF"
    exit 0
fi

compare() {  # <reference> <vela values>: relative to the largest |value|
    python3 - "$1" "$2" <<'PY'
import gzip, sys
a = gzip.open(sys.argv[1], "rt").read().split("\n")
b = open(sys.argv[2]).read().split("\n")
if a[0] != b[0]:
    print("  dimensions", b[0], "instead of", a[0]); sys.exit(1)
x = [float(v) for v in a[1:] if v]; y = [float(v) for v in b[1:] if v]
if len(x) != len(y):
    print("  %d values instead of %d" % (len(y), len(x))); sys.exit(1)
d = max(abs(p - q) for p, q in zip(x, y)) / max(abs(p) for p in x)
print("  max |diff| / max |value| = %.3g" % d)
sys.exit(0 if d < 1e-8 else 1)
PY
}

fail=0
setup "$WORK/vela"
(cd "$WORK/vela" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { echo "vela failed"; tail -20 "$WORK/vela/log.vela"; exit 1; }
echo "== productionRate (AUTO_WRITE, stored) against OpenFOAM v2412"
if [ -e "$WORK/vela/1/productionRate" ]; then echo "  time 1: written (v2412 writes none)"; fail=1; fi
for t in 2 3; do
    f="$WORK/vela/$t/productionRate"
    [ -f "$f" ] || { echo "  time $t: not written"; fail=1; continue; }
    values "$f" > "$WORK/vela/productionRate.$t"
    echo "  time $t:"
    compare "$REF/productionRate.$t.gz" "$WORK/vela/productionRate.$t" || fail=1
done
echo "== prodNoWrite (NO_WRITE, stored) is not written"
if ls "$WORK"/vela/*/prodNoWrite > /dev/null 2>&1; then echo "  written"; fail=1; else echo "  not written"; fi

echo "== must-fail control: stored time 2 against Vela's time 3 (the current call's values)"
if compare "$REF/productionRate.2.gz" "$WORK/vela/productionRate.3" > /dev/null; then
    echo "  must-fail control: PASSED, so the gate cannot see a write of the current call's values"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== passed"
