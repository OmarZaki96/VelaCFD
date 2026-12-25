#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of cutting planes that lie on a layer of mesh faces, with
# surfaceFieldValue on the stored planes (regionType functionObjectSurface,
# v2412). OpenFOAM classifies an edge cut by its intersection fraction along
# the edge, not by which side of the plane its points are: a point within
# 1e-15 of the plane can still be cut "between", and then the cells on both
# sides of the face layer each give a face (the area counts twice where
# round-off puts the points just off the plane; both versions). The mesh is
# given in mm (convertToMeters 0.001), so blockMesh puts the grid lines at
# x = 0.45 and 0.6 a few 1e-17 off: plane a at x = 0.45, trimmed by bounds,
# and plane b at x = 0.6 (normal -x) lie on them. The
# results are compared with what OpenFOAM v2412 computed for the same case,
# stored in tests/solvers/data/v2412CuttingPlaneFaces (17 digits).
#
# The case: pimpleFoam (laminar, nu 1e-3) in a 2-D 1 x 0.1 m channel (40 x
# 10 cells), 10 steps of 0.002 s. The surfaceFieldValue files (faces, area,
# areaNormalIntegrate(U), areaAverage(p)) within 1e-9 relative.
# Must-fail control: plane a at x = 0.45 + 1e-6 (cut once) must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_cutting_plane_faces_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_cutting_plane_faces_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_cutting_plane_faces_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412CuttingPlaneFaces"
TOL=${VELA_CUT_PLANE_TOL:-1e-9}
FOS="flowA pA flowB"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

header() {
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
\\*---------------------------------------------------------------------------*/
EOF
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <plane a x>
    local c=$1 a=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ((0 0 0) (1000 0 0) (1000 100 0) (0 100 0) (0 0 10) (1000 0 10) (1000 100 10) (0 100 10));
blocks (hex (0 1 2 3 4 5 6 7) (40 10 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.02;
deltaT 0.002; writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    cuts
    {
        type surfaces; libs (sampling); executeControl timeStep; executeInterval 1;
        writeControl none; sampleOnExecute true; surfaceFormat none; fields (p U);
        surfaces
        {
            a { type plane; point ($a 0 0); normal (1 0 0); store true; bounds (-1 0.03 -1) (2 1 1); }
            b { type plane; point (0.6 0 0); normal (-1 0 0); store true; }
        }
    }
    flowA
    {
        type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 1;
        writeFields false; regionType functionObjectSurface; name cuts.a;
        operation areaNormalIntegrate; fields (U);
    }
    pA
    {
        type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 1;
        writeFields false; regionType functionObjectSurface; name cuts.a;
        operation areaAverage; fields (p);
    }
    flowB
    {
        type surfaceFieldValue; libs (fieldFunctionObjects); writeControl timeStep; writeInterval 1;
        writeFields false; regionType functionObjectSurface; name cuts.b;
        operation areaNormalIntegrate; fields (U);
    }
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo "transportModel Newtonian; nu 1e-3;"; } \
        > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } \
        > "$c/constant/turbulenceProperties"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (1 0 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"
    of=$WORK/of
    makeCase "$of" 0.45
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && pimpleFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    for f in $FOS; do mkdir -p "$REF/$f" && cp "$of/postProcessing/$f/0/surfaceFieldValue.dat" "$REF/$f/"; done
    echo "references written to $REF"
    exit 0
fi

# Numbers of the data rows and of the Faces and Area header lines.
compareDat() {  # <case>
    python3 - "$1" "$REF" "$TOL" $FOS <<'PY'
import sys
case, ref, tol, names = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4:]
ok = True
def numbers(path):
    out = []
    for line in open(path):
        if line.startswith("# Faces") or line.startswith("# Area") or not line.startswith("#"):
            for w in line.replace(":", " ").split():
                try:
                    out.append(float(w))
                except ValueError:
                    pass
    return out
for n in names:
    a = numbers(f"{case}/postProcessing/{n}/0/surfaceFieldValue.dat")
    b = numbers(f"{ref}/{n}/surfaceFieldValue.dat")
    if len(a) != len(b):
        print(f"  {n}: {len(a)} numbers vs {len(b)}  FAILED"); ok = False; continue
    worst = max((abs(x - y) / max(abs(y), 1e-300) for x, y in zip(a, b) if y != 0 or x != 0), default=0.0)
    bad = worst > tol
    ok &= not bad
    print(f"  {n}: {len(a)} numbers, max relative difference {worst:.3e}" + ("  FAILED" if bad else ""))
sys.exit(0 if ok else 1)
PY
}

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}
fail=0
c=$WORK/case
makeCase "$c" 0.45
if runCase "$c" -strict; then compareDat "$c" || fail=1; else fail=1; fi
ctl=$WORK/control
makeCase "$ctl" 0.450001
if runCase "$ctl"; then
    if compareDat "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (plane a at x = 0.45 + 1e-6) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (plane a at x = 0.45 + 1e-6): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "cutting planes on mesh faces validation: PASS" ||
    { echo "cutting planes on mesh faces validation: FAIL"; exit 1; }
