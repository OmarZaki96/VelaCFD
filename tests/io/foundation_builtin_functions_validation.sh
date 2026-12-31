#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of Vela's own configurations of OpenFOAM 13 and 14
# #includeFunc functions, run with no OpenFOAM installation (FOAM_ETC and
# WM_PROJECT_DIR unset), against stored OpenFOAM 13 and 14 results:
# CourantNo, PecletNo, vorticity, flowType (OpenFOAM 14: its new definition
# and magSqrDevGradU), grad, ddt, div, magSqr, surfaceInterpolate (a field
# expression there), writeCellCentres (C, Ccx..) and writeCellVolumes (Vc),
# add, subtract, scale, staticPressureIncompressible and
# totalPressureIncompressible (the pressure function object's calcTotal
# switch) and internalProbes. An 8x5x4 channel, incompressibleFluid, 10
# steps; every field written at the end and the probe table, within TOL
# (div(phi), the continuity error, within 1e-10 1/s). ddt(p) needs p's old
# time from the start, which OpenFOAM 13/14 keep (v1912/v2412 do not).
# Lambda2 is run but not compared: the reference OpenFOAM 13/14 builds
# evaluate skew(grad U) & skew(grad U) of two temporaries wrongly, and Vela
# writes the second eigenvalue of S&S + W&W itself.
# Must-fail control: rhoInf 1.2 -> 1.21 in the total pressure.
#
# MAKE_REFERENCE=13 (or 14) with that OpenFOAM sourced rewrites its stored
# reference.
#
# Usage: tests/io/foundation_builtin_functions_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_builtin_functions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_builtin_functions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationBuiltinFunctions"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_BUILTIN_FUNCTIONS_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}
banner() {  # version
    printf '/*---*\\\n  =========                 |\n  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
    printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
    printf '    \\\\  /    A nd           | Version:  %s\n     \\\\/     M anipulation  |\n\\*---*/\n' "$1"
}

setUp() {  # dir version rhoInf
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices ((0 0 0) (3 0 0) (3 1 0) (0 1 0) (0 0 0.1) (3 0 0.1) (3 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (8 5 4) simpleGrading (1 2 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    walls { type wall; faces ((1 5 4 0) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { banner "$2"; header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom latestTime; startTime 0;
stopAt endTime; endTime 0.02; deltaT 0.002;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    #includeFunc CourantNo
    #includeFunc PecletNo
    #includeFunc vorticity
    #includeFunc Lambda2
    #includeFunc flowType
    #includeFunc grad(p)
    #includeFunc grad(U)
    #includeFunc ddt(p)
    #includeFunc div(phi)
    #includeFunc magSqr(U)
    #includeFunc surfaceInterpolate(p)
    #includeFunc writeCellCentres
    #includeFunc writeCellVolumes
    #includeFunc add(fields=(p magSqr(U)))
    #includeFunc subtract(fields=(p magSqr(U)))
    #includeFunc scale(p, scale=2)
    #includeFunc staticPressureIncompressible(rhoInf=1.2)
    #includeFunc totalPressureIncompressible(rhoInf=$3)
    #includeFunc internalProbes(points=((0.005 0.005 0.0005) (0.015 0.003 0.0005)), fields=(p U))
}
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; div(phi) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-05;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0.1 0 0);
boundaryField
{
    inlet { type fixedValue; value uniform (0.1 0.01 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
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
}
EOF
    } > "$c/0/p"
}

PROBES='internalProbes(points=((0.0050.0050.0005)(0.0150.0030.0005)),fields=(pU))'
if [ -n "${MAKE_REFERENCE:-}" ]; then
    v=$MAKE_REFERENCE
    rm -rf "${REF:?}/$v"; mkdir -p "$REF/$v"
    setUp "$WORK/ref$v" "$v" 1.2
    (cd "$WORK/ref$v" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in "$WORK/ref$v/0.02"/*; do
        [ -f "$f" ] && gzip -9 -n -c "$f" > "$REF/$v/$(basename "$f").gz"
    done
    gzip -9 -n -c "$WORK/ref$v/postProcessing/$PROBES/0.02/points.xy" > "$REF/$v/points.xy.gz"
    echo "reference written to $REF/$v (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <dir> <version> <rhoInf>: Vela without any OpenFOAM installation.
run() {
    setUp "$1" "$2" "$3"
    (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR -u FOAM_INST_DIR "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        env -u FOAM_ETC -u WM_PROJECT_DIR -u FOAM_INST_DIR OMP_NUM_THREADS=1 "$BUILD/vela" > log.vela 2>&1) ||
        { echo "Vela failed in $1"; tail -5 "$1/log.vela"; return 1; }
}
# check <dir> <version>: every stored field but Lambda2, and the probes.
check() {
    local c=$1 v=$2 fields=() f
    rm -rf "$WORK/ref$v"; mkdir -p "$WORK/ref$v"
    for f in "$REF/$v"/*.gz; do
        local n; n=$(basename "$f" .gz)
        gunzip -c "$f" > "$WORK/ref$v/$n"
        case $n in Lambda2|points.xy|uniform|"div(phi)") ;; *) fields+=("$n") ;; esac
    done
    # the same files written (OpenFOAM's uniform/ directory aside)
    local a b
    a=$(cd "$c/0.02" && find . -maxdepth 1 -type f | sort | tr '\n' ' ')
    b=$(cd "$WORK/ref$v" && find . -maxdepth 1 -type f ! -name points.xy | sort | tr '\n' ' ')
    [ "$a" = "$b" ] || { echo "OpenFOAM $v: files written differ: Vela [$a] OpenFOAM [$b]"; return 1; }
    python3 "$FIELDS" --abs 1e-13 "$c/0.02" "$WORK/ref$v" "$TOL" "${fields[@]}" || return 1
    # the continuity error per cell: round-off of the converged pressure solution (about 1e-11 1/s)
    python3 "$FIELDS" --abs 1e-10 "$c/0.02" "$WORK/ref$v" "$TOL" "div(phi)" || return 1
    python3 - "$c/postProcessing/$PROBES/0.02/points.xy" "$WORK/ref$v/points.xy" "$TOL" <<'PY' || return 1
import sys
a = [l.split() for l in open(sys.argv[1]) if l.strip()]
b = [l.split() for l in open(sys.argv[2]) if l.strip()]
tol = float(sys.argv[3])
if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
    sys.exit("probe table layout differs")
for x, y in zip(a, b):
    if x[0].startswith("#"):
        if x != y: sys.exit("probe header differs")
        continue
    for p, q in zip(x, y):
        if abs(float(p) - float(q)) > tol * max(1.0, abs(float(q))) + 1e-15:
            sys.exit("probe value %s vs %s" % (p, q))
PY
}

status=0
for v in 13 14; do
    run "$WORK/vela$v" "$v" 1.2
    if check "$WORK/vela$v" "$v"; then echo "OpenFOAM $v built-in functions: PASS"; else echo "OpenFOAM $v: FAIL"; status=1; fi
done
# must-fail control
run "$WORK/control" 13 1.21
if check "$WORK/control" 13 > /dev/null 2>&1; then
    echo "must-fail control: NOT detected"; status=1
else
    echo "must-fail control: detected (as required)"
fi
[ $status = 0 ] && echo "foundation_builtin_functions_validation: PASS"
exit $status
