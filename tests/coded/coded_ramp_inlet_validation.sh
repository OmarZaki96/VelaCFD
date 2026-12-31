#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of when a codedFixedValue condition runs its code.
# OpenFOAM runs the code in a separate condition of its own: updateCoeffs()
# runs it only when that condition has not been updated since its last
# evaluate(), and evaluate() runs it (if needed) and then clears the flag.
# So the momentum equation of each step after the first is assembled with
# the values the code set at the last evaluation of the step before, not
# with the values for the new time. A time-ramped inlet shows it.
#
# Case: a 2-D channel (24x8 cells), pimpleFoam laminar, Euler, a parabolic
# inlet ramped with min(t/0.1, 1) in a codedFixedValue, 4 steps.
# Checked: U and p in every cell after steps 2 and 4 against stored
# OpenFOAM v2412 results (relative 1e-9). Must-fail control: the same case
# with the ramp over 0.12 s, which must differ.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/coded/coded_ramp_inlet_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "coded_ramp_inlet_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: coded_ramp_inlet_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/codedRampInlet"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

setup() {  # <dir> <ramp time>
    local d=$1 ramp=$2
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<'X'
application     pimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.008;
deltaT          0.002;
writeControl    timeStep;
writeInterval   2;
purgeWrite      0;
writeFormat     ascii;
writePrecision  17;
timePrecision   6;
runTimeModifiable false;
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
vertices ( (0 0 0) (1.2 0 0) (1.2 0.4 0) (0 0.4 0) (0 0 0.05) (1.2 0 0.05) (1.2 0.4 0.05) (0 0.4 0.05) );
blocks ( hex (0 1 2 3 4 5 6 7) (24 8 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    walls { type wall; faces ((3 7 6 2) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$d/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }
    pFinal { $p; }
    "(U|UFinal)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
    } > "$d/system/fvSolution"
    { header dictionary transportProperties; printf 'transportModel Newtonian;\nnu 0.001;\n'; } > "$d/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$d/constant/turbulenceProperties"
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
    { header volVectorField U; cat <<X
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet
    {
        type codedFixedValue;
        value uniform (0 0 0);
        name rampedParabola;
        code
        #{
            const scalar t = this->db().time().value();
            const scalar ramp = min(t/$ramp, 1.0);
            const scalarField y(this->patch().Cf().component(vector::Y));
            operator==(vector(1, 0, 0)*(6.0*ramp*y*(0.4 - y)/0.16));
        #};
    }
    outlet { type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
X
    } > "$d/0/U"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v pimpleFoam >/dev/null || { echo "MAKE_REFERENCE needs OpenFOAM v2412 sourced"; exit 1; }
    setup "$WORK/of" 0.1
    (cd "$WORK/of" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.pimpleFoam 2>&1)
    mkdir -p "$REF"
    for t in 0.004 0.008; do for f in U p; do gzip -9n -c "$WORK/of/$t/$f" > "$REF/$f.$t.gz"; done; done
    echo "reference written: $REF"; ls "$REF"
    exit 0
fi

run() {  # <dir> <ramp>
    setup "$1" "$2"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -solver pimpleFoam > log.pimpleFoam 2>&1) ||
        { echo "  vela failed in $1:"; tail -5 "$1/log.pimpleFoam"; return 1; }
}

compare() {  # <dir>: prints the largest relative difference, exit 1 above 1e-9
    python3 - "$REF" "$1" <<'P'
import gzip, re, sys
def vals(text):
    s = text[text.index('internalField'):]
    s = s[:s.index('boundaryField')]
    return [float(x) for x in re.findall(r'[-+]?\d[\d.eE+-]*', s.split('(', 1)[1])] if 'nonuniform' in s else []
worst = 0.0
for t in ('0.004', '0.008'):
    for f in ('U', 'p'):
        a = vals(gzip.open(f'{sys.argv[1]}/{f}.{t}.gz', 'rt').read())
        b = vals(open(f'{sys.argv[2]}/{t}/{f}').read())
        if len(a) != len(b) or not a:
            print(f'  {t}/{f}: {len(b)} values, reference has {len(a)}'); sys.exit(1)
        scale = max(abs(x) for x in a)
        d = max(abs(x - y) for x, y in zip(a, b)) / scale
        print(f'  {t}/{f}: largest difference {d:.2e} of the largest value')
        worst = max(worst, d)
sys.exit(0 if worst < 1e-9 else 1)
P
}

fail=0
echo "== time-ramped codedFixedValue inlet (must PASS)"
run "$WORK/vela" 0.1
if compare "$WORK/vela"; then echo "  U and p match OpenFOAM v2412"; else echo "  differs from OpenFOAM v2412  FAILED"; fail=1; fi

echo "== the ramp over 0.12 s (must FAIL)"
run "$WORK/control" 0.12
if compare "$WORK/control" > /dev/null; then echo "  control matched the reference: the check is blind  FAILED"; fail=1; else echo "  detected (as required)"; fi

[ $fail = 0 ] && echo "codedRampInlet gate: PASS" || { echo "codedRampInlet gate: FAIL"; exit 1; }
