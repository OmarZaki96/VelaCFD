#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the notices that say which release's rules a case from
# an OpenFOAM release between those Vela follows is run with. One step of a
# 4x4 cavity per case; the controlDict header names the release:
#   OpenFOAM 12 (incompressibleFluid)  approximated: OpenFOAM 13's forms
#   OpenFOAM 10 (icoFoam, openfoam.org) approximated: v1912 equations on
#                                        OpenFOAM 13 library forms
#   OpenFOAM 13                        no notice
#   v2212 (icoFoam)                    approximated: v1912's forms plus the
#                                        rules dated to v2212 or earlier
#   v2406                              approximated: v2412's forms without
#                                        the rules dated to v2412 itself
#   v1912, v2412                       no notice
#   no version                         a log line, no notice
# Must-fail control: none needed, the cases without a notice are controls.
#
# Usage: tests/io/version_notices_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "version_notices_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: version_notices_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

banner() {  # <site> <version>: a header as OpenFOAM writes it ("" = none)
    [ -z "$2" ] && return 0
    printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
    printf '| Website:  %s\n| Version:  %s\n' "$1" "$2"
    printf '\\*---------------------------------------------------------------------------*/\n'
}
header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n' "$1" "$2"
}

# cavity <dir> <site> <version> <foundation module: yes|no>
cavity() {
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    { banner "$2" "$3"; header dictionary controlDict
      if [ "$4" = yes ]; then echo 'solver incompressibleFluid;'; else echo 'application icoFoam;'; fi
      cat <<'X'
startFrom startTime; startTime 0; stopAt endTime; endTime 0.005; deltaT 0.005;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 6;
timeFormat general; timePrecision 6;
X
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (4 4 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ( (3 7 6 2) ); }
    fixedWalls { type wall; faces ( (0 4 7 3) (2 6 5 1) (1 5 4 0) ); }
    frontAndBack { type empty; faces ( (0 3 2 1) (4 5 6 7) ); }
);
X
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
X
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-06; relTol 0.05; }
    pFinal { $p; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
X
    } > "$c/system/fvSolution"
    if [ "$4" = yes ]; then
        { header dictionary physicalProperties; echo 'viscosityModel constant;'; echo 'nu [0 2 -1 0 0 0 0] 0.01;'; } > "$c/constant/physicalProperties"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    else
        { header dictionary transportProperties; echo 'nu 0.01;'; } > "$c/constant/transportProperties"
    fi
    { header volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type fixedValue; value uniform (0 0 0); }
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
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; return 1; }
    (cd "$c" && "$BUILD/vela" > log.vela 2>&1 < /dev/null) || { echo "$c: vela failed:"; tail -n 3 "$c/log.vela"; return 1; }
}

fail=0
# check <name> <site> <version> <module> <expected text or -> [log line]
check() {
    local name=$1 c="$WORK/$1"
    cavity "$c" "$2" "$3" "$4" || { fail=1; return; }
    local got
    got=$(grep -c "is run with" "$c/log.vela" || true)
    if [ "$5" = - ]; then
        if [ "$got" != 0 ]; then echo "$name: FAILED (unexpected version notice)"; grep "is run with" "$c/log.vela"; fail=1; return; fi
    elif ! grep -q -- "$5" "$c/log.vela"; then
        echo "$name: FAILED (no notice '$5')"; grep -i "notice" "$c/log.vela" | head -5; fail=1; return
    fi
    if [ -n "${6:-}" ] && ! grep -q -- "$6" "$c/log.vela"; then echo "$name: FAILED (no log line '$6')"; fail=1; return; fi
    echo "$name: passed"
}
org=https://openfoam.org; com=www.openfoam.com
check of12   "$org" 12    yes "an OpenFOAM 12 case is run with OpenFOAM 13's solver forms"
check of10   "$org" 10    no  "an OpenFOAM 10 case is run with v1912's solver equations on OpenFOAM 13's library forms"
check of13   "$org" 13    yes -
check v2212  "$com" v2212 no  "an OpenFOAM v2212 case is run with v1912's solver forms plus the newer rules dated to v2212 or earlier; results can differ where v2212 changed a solver or a default that is not dated yet"
check v2406  "$com" v2406 no  "an OpenFOAM v2406 case is run with v2412's solver forms"
check v1912  "$com" v1912 no  -
check v2412  "$com" v2412 no  -
check none   ""     ""    no  - "No OpenFOAM version in the controlDict header: run with v1912 forms"
[ "$fail" = 0 ] || { echo "== version notices: FAILED"; exit 1; }
echo "== version notices: PASS"
