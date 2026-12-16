#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 `solver fluid` case against stored
# OpenFOAM 13 results: a laminar 2-D air channel (hePsiThermo, eConst,
# internal energy e) after the pattern of OpenFOAM 13's fluid/blockedChannel
# tutorial, with two volumeBlockage fvModels (a porous region, alpha.volume,
# and a solid one, alpha.solid) and solidThermalEquilibrium (the solid's
# heat capacity in the fluid's energy equation; constant/
# physicalProperties.solid, rhoConst). This checks OpenFOAM 13's own
# compressible discretisation in VelaCFD (its viscous stress form and its
# pressure work div(phi, p/rho)), the compressible volumeBlockage terms
# (momentum, energy, and the continuity and pressure equations) and
# solidThermalEquilibrium. Hot air (400 K) enters at 10 m/s; 20 time steps.
# The mesh points are OpenFOAM 13 blockMesh's (stored).
# Must-fail control: the solid density 900 -> 990.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_blocked_channel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_blocked_channel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_blocked_channel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationBlockedChannel"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_BLOCKED_CHANNEL_TOL:-1e-9}
END=0.001
NAMES="U p T rho phi"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    walls { %s }\n' "$5" "$6" "$7"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

# alpha.<name>: a fraction `peak` ramping up from x0 to x1, flat to x2 and
# down to x3, between heights y0 and y1 (cells of the 60 x 12 blockMesh).
alphaField() {  # file peak y0 y1
    python3 - "$1" "$2" "$3" "$4" <<'EOF'
import sys
path, peak, y0, y1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
nx, ny, L, H = 60, 12, 0.3, 0.06
x0, x1, x2, x3 = 0.005, 0.03, 0.06, 0.1
v = []
for j in range(ny):
    for i in range(nx):
        x, y = (i + 0.5) * L / nx, (j + 0.5) * H / ny
        f = 0.0
        if x0 < x < x1: f = (x - x0) / (x1 - x0)
        elif x1 <= x <= x2: f = 1.0
        elif x2 < x < x3: f = (x3 - x) / (x3 - x2)
        v.append(peak * f if y0 < y < y1 else 0.0)
name = path.rsplit('/', 1)[1]
with open(path, 'w') as o:
    o.write('FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\n' % name)
    o.write('dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> %d\n(\n' % len(v))
    o.write(''.join('%.17g\n' % a for a in v))
    o.write(');\nboundaryField\n{\n    ".*" { type calculated; value uniform 0; }\n')
    o.write('    frontAndBack { type empty; }\n}\n')
EOF
}

setUp() {  # dir solid-rho
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices ( (0 0 0) (0.3 0 0) (0.3 0.06 0) (0 0.06 0) (0 0 0.01) (0.3 0 0.01) (0.3 0.06 0.01) (0 0.06 0.01) );
blocks ( hex (0 1 2 3 4 5 6 7) (60 12 1) simpleGrading (1 1 1) );
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    walls { type wall; faces ((3 7 6 2) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 5e-05;
writeControl timeStep; writeInterval 20; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; limited cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind limited;
    div(phi,e) Gauss linearUpwind limited;
    div(phi,K) Gauss linear;
    div(phi,(p|rho)) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|e).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nNonOrthogonalCorrectors 0; nCorrectors 2; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type hePsiThermo; mixture pureMixture; transport const; thermo eConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cv 712; hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties"
    { header dictionary physicalProperties.solid
      cat <<EOF
thermoType
{
    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 1; }
    equationOfState { rho $2; }
    thermodynamics { hf 0; Cv 1900; }
    transport { kappa 0.5; }
}
EOF
    } > "$c/constant/physicalProperties.solid"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary thermophysicalTransport; echo 'laminar { model Fourier; }'; } \
        > "$c/constant/thermophysicalTransport"
    { header dictionary fvModels
      cat <<'EOF'
volumeBlockage { type volumeBlockage; volumePhase volume; }
solidBlockage { type volumeBlockage; volumePhase solid; }
solidThermalEquilibrium { type solidThermalEquilibrium; solidPhase solid; }
EOF
    } > "$c/constant/fvModels"
    alphaField "$c/constant/alpha.volume" 0.5 0 0.03
    alphaField "$c/constant/alpha.solid" 0.4 0.03 0.06
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (10 0 0)' 'type fixedValue; value uniform (10 0 0);' \
        'type zeroGradient;' 'type noSlip;'
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' 'type fixedValue; value uniform 400;' \
        'type zeroGradient;' 'type zeroGradient;'
    # OpenFOAM 13's solid thermo reads a temperature it does not use here.
    { header volScalarField T.solid
      printf 'dimensions [0 0 0 1 0 0 0];\ninternalField uniform 300;\n'
      printf 'boundaryField\n{\n    ".*" { type calculated; value uniform 300; }\n    frontAndBack { type empty; }\n}\n'
    } > "$c/0/T.solid"
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1e5' 'type zeroGradient;' \
        'type fixedValue; value uniform 1e5;' 'type zeroGradient;'
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 900
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
setUp "$WORK/case" 900
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS fluid channel with volumeBlockage and solidThermalEquilibrium"
else
    echo "FAIL fluid channel with volumeBlockage and solidThermalEquilibrium"; fail=1
fi

setUp "$WORK/control" 990
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the solid density"; fail=1
else
    echo "PASS must-fail control (solid rho 900 -> 990)"
fi

[ "$fail" = 0 ] && echo "== foundation blockedChannel validation: PASS" ||
    { echo "== foundation blockedChannel validation: FAIL"; exit 1; }
