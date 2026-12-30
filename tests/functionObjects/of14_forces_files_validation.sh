#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM 13/14 forces and forceCoeffs files against
# stored OpenFOAM 14 results: a 2-D laminar channel with a wall step, three
# incompressibleFluid steps, a forces function object with cumulative bins and
# a forceCoeffs one with bins. OpenFOAM 13 and 14 write forces.dat
# ("forces(pressure viscous)" columns, ((p v)) ((p v)) rows), forces_bins.dat,
# forceCoeffs.dat (Cm Cd Cl Cl(f) Cl(r), Cm about pitchAxis) and
# forceCoeffs_bins.dat, each with a row at the start time. The layout must be
# identical (numbers masked) and the numbers equal to VELA_OF14_FORCES_TOL.
# Must-fail control: pitchAxis (0 0 1) -> (0 0.1 1).
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/of14_forces_files_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_forces_files_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_forces_files_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14ForcesFiles"
TOL=${VELA_OF14_FORCES_TOL:-1e-9}
FILES="walls/0/forces.dat walls/0/forces_bins.dat step/0/forceCoeffs.dat step/0/forceCoeffs_bins.dat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '  =========                 |\n'
    printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  14\n'
    printf '     \\\\/     M anipulation  |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}
header() {
    banner
    printf 'FoamFile { format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir pitch-axis
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.3 0 0) (0.3 0.1 0) (0 0.1 0) (1 0.1 0) (1 0.4 0) (0.3 0.4 0) (0 0.4 0)
    (0 0 0.02) (0.3 0 0.02) (0.3 0.1 0.02) (0 0.1 0.02) (1 0.1 0.02) (1 0.4 0.02) (0.3 0.4 0.02) (0 0.4 0.02)
);
blocks
(
    hex (0 1 2 3 8 9 10 11) (9 4 1) simpleGrading (1 1 1)
    hex (3 2 6 7 11 10 14 15) (9 10 1) simpleGrading (1 1.3 1)
    hex (2 4 5 6 10 12 13 14) (18 10 1) simpleGrading (1.2 1.3 1)
);
boundary
(
    inlet { type patch; faces ((0 8 11 3) (3 11 15 7)); }
    outlet { type patch; faces ((4 12 13 5)); }
    step { type wall; faces ((1 2 10 9) (2 4 12 10)); }
    walls { type wall; faces ((0 1 9 8) (7 15 14 6) (6 14 13 5)); }
    frontAndBack { type empty; faces ((0 3 2 1) (3 7 6 2) (2 6 5 4) (8 9 10 11) (11 10 14 15) (10 12 13 14)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.003; deltaT 0.001;
writeControl timeStep; writeInterval 3; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary functions
      cat <<EOF
walls
{
    type forces;
    libs ("libforces.so");
    patches (walls step);
    rho rhoInf;
    rhoInf 1.2;
    CofR (0.4 0.1 0);
    binData { nBin 3; direction (1 0 0); cumulative yes; }
}
step
{
    type forceCoeffs;
    libs ("libforces.so");
    patches (step);
    rho rhoInf;
    rhoInf 1.2;
    CofR (0.3 0.1 0);
    liftDir (0 1 0);
    dragDir (1 0 0);
    pitchAxis $2;
    magUInf 2;
    lRef 0.1;
    Aref 0.002;
    binData { nBin 2; direction (1 0 0); cumulative no; }
}
EOF
    } > "$c/system/functions"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu [0 2 -1 0 0 0 0] 1e-3;\n'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (1 0 0);\nboundaryField\n{\n'
      printf '    inlet { type fixedValue; value uniform (2 0 0); }\n    outlet { type zeroGradient; }\n'
      printf '    step { type noSlip; }\n    walls { type noSlip; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
    { header volScalarField p
      printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n'
      printf '    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n'
      printf '    step { type zeroGradient; }\n    walls { type zeroGradient; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" "(0 0 1)"
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; tail -n 30 "$WORK"/ref/log.*; exit 1; }
    for f in $FILES; do mkdir -p "$REF/$(dirname "$f")"; cp "$WORK/ref/postProcessing/$f" "$REF/$f"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1"/log.*; exit 1; }
}

compare() {  # case-dir
    python3 - "$1/postProcessing" "$REF" "$TOL" $FILES <<'EOF'
import re, sys
run, ref, tol, files = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
num = re.compile(r'[-+]?[0-9.]+e[-+][0-9]+')
ok = True
for f in files:
    try:
        a = open(f'{ref}/{f}').read(); b = open(f'{run}/{f}').read()
    except OSError as e:
        print(f'  {f}: {e}'); ok = False; continue
    if num.sub('N', a) != num.sub('N', b):
        print(f'  {f}: layout differs'); ok = False; continue
    x = [float(v) for v in num.findall(a)]; y = [float(v) for v in num.findall(b)]
    m = max(abs(v) for v in x) or 1.0
    d = max(abs(p - q) for p, q in zip(x, y))
    print(f'  {f}: same layout, max |diff| = {d:.3e} (max |ref| = {m:.3e}, rel {d / m:.2e})')
    ok = ok and d <= tol * m
sys.exit(0 if ok else 1)
EOF
}

fail=0
setUp "$WORK/case" "(0 0 1)"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS forces and forceCoeffs files"; else echo "FAIL forces and forceCoeffs files"; fail=1; fi

setUp "$WORK/control" "(0 0.1 1)"
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see pitchAxis"; fail=1
else
    echo "PASS must-fail control (pitchAxis (0 0 1) -> (0 0.1 1))"
fi

[ "$fail" = 0 ] && echo "== OpenFOAM 14 forces files validation: PASS" ||
    { echo "== OpenFOAM 14 forces files validation: FAIL"; exit 1; }
