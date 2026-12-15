#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's OUForce fvModel (the random forcing of
# the incompressibleFluid/boxTurb16 tutorial) against stored OpenFOAM 13
# results (OpenFOAM v1912, which CI installs, has no OUForce):
#   - the Ornstein-Uhlenbeck process on the wave numbers 7 < |K| < 10, its
#     standard-normal samples (OpenFOAM 13's inverse-error-function sampler
#     on the generator seeded 0, drawn in OpenFOAM 13's order);
#   - the force ReImSum(reverseFFT(K/|K| ^ OU)) with OpenFOAM 13's
#     radix-2 transform (same arithmetic, so the same bits);
#   - graphs/<time>/Ek.xy, the energy spectrum OUForce writes, in OpenFOAM
#     13's raw set-writer layout (compared as text).
# The tutorial's setup (laminar, Gauss cubic, PIMPLE with 2 correctors) on
# an 8^3 periodic unit box, eight steps of 0.025 s with tight solver
# tolerances: U, p and Ek.
# Must-fail control: sigma 0.090295 -> 0.0903.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_ou_force_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_ou_force_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_ou_force_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationOUForce"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OUFORCE_TOL:-1e-9}
END=0.2
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir sigma
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (8 8 8) simpleGrading (1 1 1));
boundary
(
    patch0_half0 { type cyclic; neighbourPatch patch0_half1; faces ((0 3 2 1)); }
    patch0_half1 { type cyclic; neighbourPatch patch0_half0; faces ((4 5 6 7)); }
    patch1_half0 { type cyclic; neighbourPatch patch1_half1; faces ((0 4 7 3)); }
    patch1_half1 { type cyclic; neighbourPatch patch1_half0; faces ((2 6 5 1)); }
    patch2_half0 { type cyclic; neighbourPatch patch2_half1; faces ((3 7 6 2)); }
    patch2_half1 { type cyclic; neighbourPatch patch2_half0; faces ((1 5 4 0)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.025;
writeControl timeStep; writeInterval 8; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
graphFormat raw;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss cubic; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 0.025;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary fvModels
      cat <<EOF
OUForce
{
    type    OUForce;
    libs    ("librandomProcesses.so");
    sigma   $2;
    alpha   0.81532;
    kUpper  10;
    kLower  7;
}
EOF
    } > "$c/constant/fvModels"
    local f
    for f in U p; do
        { if [ "$f" = U ]; then header volVectorField U; else header volScalarField p; fi
          if [ "$f" = U ]; then
              printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\n'
          else
              printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n'
          fi
          printf 'boundaryField\n{\n    ".*" { type cyclic; }\n}\n'
        } > "$c/0/$f"
    done
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.090295
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in U p; do gzip -9 -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    cp "$WORK/ref/postProcessing/graphs/$END/Ek.xy" "$REF/Ek.xy"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in U p; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; exit 1; }
}

# Ek.xy: the same layout, every number within TOL of the reference's
# largest E(k) (k exactly).
compareEk() {  # file
    python3 - "$1" "$REF/Ek.xy" "$TOL" <<'PY'
import sys
a, b, tol = open(sys.argv[1]).read().split("\n"), open(sys.argv[2]).read().split("\n"), float(sys.argv[3])
if len(a) != len(b) or a[0] != b[0] or [len(l) for l in a] != [len(l) for l in b]:
    sys.exit("Ek.xy layout differs:\n%s\n--\n%s" % ("\n".join(a), "\n".join(b)))
ra = [[float(x) for x in l.split()] for l in a[1:] if l]
rb = [[float(x) for x in l.split()] for l in b[1:] if l]
scale = max(abs(r[1]) for r in rb)
dk = max(abs(p[0] - q[0]) for p, q in zip(ra, rb))
de = max(abs(p[1] - q[1]) for p, q in zip(ra, rb)) / scale
print("Ek: k %.3g, E(k) %.3g relative to the largest" % (dk, de))
sys.exit(0 if dk == 0 and de < tol else 1)
PY
}

fail=0
setUp "$WORK/case" 0.090295
runVela "$WORK/case"
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" U p && compareEk "$WORK/case/postProcessing/graphs/$END/Ek.xy"; then
    echo "PASS OUForce"
else
    echo "FAIL OUForce"; fail=1
fi

setUp "$WORK/control" 0.0903
runVela "$WORK/control"
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" U p > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the forcing"; fail=1
else
    echo "PASS must-fail control (sigma 0.090295 -> 0.0903)"
fi

[ "$fail" = 0 ] && echo "== foundation OUForce validation: PASS" || { echo "== foundation OUForce validation: FAIL"; exit 1; }
