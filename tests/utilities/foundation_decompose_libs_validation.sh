#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's decomposePar on a case whose controlDict loads
# libatmosphericModels (as the fluid/stackPlume tutorial does), against the
# processor files OpenFOAM 13 wrote (stored gzipped in
# tests/utilities/data/foundationDecomposeLibs; CI has no OpenFOAM 13).
# That library links the momentum and thermophysical transport libraries,
# so decomposePar constructs their patch types and writes them in their own
# forms instead of as read:
#  - atmBoundaryLayerInletVelocity/K/Epsilon (z0 ... zGround, value);
#  - nutkAtmRoughWallFunction (Cmu, kappa, E, then z0);
#  - compressible::alphatWallFunction (Prt 0.85 added);
#  - epsilonWallFunction and kqRWallFunction (the cells' values: their
#    constructors apply a zero gradient);
#  - freestreamPressure (supersonic always written);
# and the mesh's cellLevel and pointLevel through the addressing (no
# level0Edge copies), and an OpenFOAM 13 Lagrangian cloud's sources as they
# write themselves (units kept as "[ kg / s]", a constant Function1 as a
# dictionary). Every processor file must equal OpenFOAM 13's after the
# header.
# Must-fail control: without the libs entry the types stay as read, which
# must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_decompose_libs_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_decompose_libs_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_decompose_libs_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationDecomposeLibs"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

header() {  # class location object
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    "%s";\n    object      %s;\n}\n\n' "$1" "$2" "$3"
}

makeCase() {  # dir [nolibs]
    local c=$1
    mkdir -p "$c/system" "$c/constant" "$c/0/Lagrangian/cloud"
    { header dictionary system controlDict
      cat <<'EOF'
solver          fluid;
EOF
      [ "${2:-}" = nolibs ] || echo 'libs            ("libatmosphericModels.so");'
      cat <<'EOF'
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          0.1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  8;
timePrecision   6;
EOF
    } > "$c/system/controlDict"
    { header dictionary system blockMeshDict
      cat <<'EOF'
vertices ((0 0 0) (40 0 0) (40 20 0) (0 20 0) (0 0 20) (40 0 20) (40 20 20) (0 20 20));
blocks (hex (0 1 2 3 4 5 6 7) (8 4 4) simpleGrading (1 1 2));
boundary
(
    inletWind { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5) (4 5 6 7)); }
    ground { type wall; faces ((0 3 2 1)); }
    stack_walls { type wall; faces ((0 1 5 4)); }
    inlet { type patch; faces ((3 7 6 2)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary system decomposeParDict
      printf 'numberOfSubdomains 3;\nmethod simple;\nsimpleCoeffs { n (3 1 1); }\n'
    } > "$c/system/decomposeParDict"
    local abl='        z0              uniform 0.02;
        flowDir         (1 0 0);
        zDir            (0 0 1);
        Uref            4;
        Zref            8;
        zGround         uniform 0;'
    { header volVectorField 0 U
      cat <<EOF
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (4 0 0);
boundaryField
{
    inletWind
    {
        type            atmBoundaryLayerInletVelocity;
$abl
        value           uniform (4 0 0);
    }
    outlet
    {
        type            freestreamVelocity;
        freestreamValue uniform (4 0 0);
        value           uniform (4 0 0);
    }
    ground { type noSlip; }
    stack_walls { type noSlip; }
    inlet
    {
        type            flowRateInletVelocity;
        meanVelocity    15;
        value           uniform (0 -15 0);
    }
}
EOF
    } > "$c/0/U"
    { header volScalarField 0 k
      cat <<EOF
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0.3;
boundaryField
{
    inletWind
    {
        type            atmBoundaryLayerInletK;
$abl
        value           uniform 0.3;
    }
    outlet { type inletOutlet; inletValue uniform 0.3; value uniform 0.3; }
    "(ground|stack_walls)" { type kqRWallFunction; value uniform 0.25; }
    inlet { type turbulentIntensityKineticEnergyInlet; intensity 0.05; value uniform 0.3; }
}
EOF
    } > "$c/0/k"
    { header volScalarField 0 epsilon
      echo "dimensions      [0 2 -3 0 0 0 0];"
      python3 -c "
n = 8 * 4 * 4
print('internalField   nonuniform List<scalar> %d\n(' % n)
for i in range(n): print('%.8g' % (0.01 + 0.001 * i))
print(');')"
      cat <<EOF
boundaryField
{
    inletWind
    {
        type            atmBoundaryLayerInletEpsilon;
$abl
        value           uniform 0.01;
    }
    outlet { type inletOutlet; inletValue uniform 0.01; value uniform 0.01; }
    "(ground|stack_walls)" { type epsilonWallFunction; value uniform 5; }
    inlet
    {
        type            turbulentMixingLengthDissipationRateInlet;
        mixingLength    0.05;
        value           uniform 0.01;
    }
}
EOF
    } > "$c/0/epsilon"
    { header volScalarField 0 nut
      cat <<'EOF'
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    "(inletWind|outlet|inlet)" { type calculated; value uniform 0; }
    ground { type nutkAtmRoughWallFunction; z0 uniform 0.02; value uniform 0; }
    stack_walls { type nutkWallFunction; value uniform 0; }
}
EOF
    } > "$c/0/nut"
    { header volScalarField 0 alphat
      cat <<'EOF'
dimensions      [1 -1 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    "(inletWind|outlet|inlet)" { type calculated; value uniform 0; }
    "(ground|stack_walls)" { type compressible::alphatWallFunction; value uniform 0; }
}
EOF
    } > "$c/0/alphat"
    { header volScalarField 0 p_rgh
      cat <<'EOF'
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 1e5;
boundaryField
{
    outlet { type freestreamPressure; freestreamValue uniform 1e5; value uniform 1e5; }
    "(inletWind|ground|stack_walls|inlet)" { type fixedFluxPressure; value uniform 1e5; }
}
EOF
    } > "$c/0/p_rgh"
    { header LagrangianScalarField 0/Lagrangian/cloud number
      cat <<'EOF'
dimensions      [];
internalField   uniform 0;
boundaryField
{
    ".*" { type calculated; }
}
sources
{
    inlet
    {
        type            flowRateNumber;
        uniformSize     volume;
        massFlowRate    0.02 [kg/s];
    }
}
EOF
    } > "$c/0/Lagrangian/cloud/number"
    { header LagrangianScalarField 0/Lagrangian/cloud d
      cat <<'EOF'
dimensions      [length];
internalField   uniform 0;
boundaryField
{
    ".*" { type calculated; }
}
sources
{
    inlet
    {
        type            distributionDiameter;
        distribution
        {
            type    normal;
            Q       0;
            min     0.5 [um];
            max     8 [um];
            mu      3 [um];
            sigma   1.5 [um];
        }
    }
}
EOF
    } > "$c/0/Lagrangian/cloud/d"
    { header LagrangianScalarField 0/Lagrangian/cloud rho
      cat <<'EOF'
dimensions      [density];
internalField   uniform 1000;
boundaryField
{
    ".*" { type calculated; }
}
sources
{
    inlet
    {
        type            uniformFixedValue;
        uniformValue    constant 1500;
    }
}
EOF
    } > "$c/0/Lagrangian/cloud/rho"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    # hexRef8 levels, as a refining mesher leaves them.
    python3 - "$c/constant/polyMesh" <<'PY'
import sys
d = sys.argv[1]
def write(name, n, f):
    with open(d + "/" + name, "w") as o:
        o.write('FoamFile\n{\n    format      ascii;\n    class       labelList;\n    location    "constant/polyMesh";\n'
                '    object      %s;\n}\n\n\n%d\n(\n' % (name, n))
        o.write("".join("%d\n" % f(i) for i in range(n)) + ")\n")
write("cellLevel", 8 * 4 * 4, lambda i: i % 2)
write("pointLevel", 9 * 5 * 5, lambda i: i % 3)
with open(d + "/level0Edge", "w") as o:
    o.write('FoamFile\n{\n    format      ascii;\n    class       uniformDimensionedScalarField;\n'
            '    location    "constant/polyMesh";\n    object      level0Edge;\n}\n\n'
            'dimensions      [0 1 0 0 0 0 0];\nvalue           5;\n')
PY
    (cd "$c" && "${V[@]}" decomposePar > log.decomposePar 2>&1)
}

# Every processor file after its header, in path order (gzipped as one
# text: "== <path>" then the body).
bundle() {  # case dir, out file
    python3 - "$1" "$2" <<'PY'
import os, sys
case, out = sys.argv[1], sys.argv[2]
parts = []
for root, dirs, files in sorted(os.walk(case)):
    dirs.sort()
    rel = os.path.relpath(root, case)
    if not rel.startswith("processor"):
        continue
    for f in sorted(files):
        s = open(os.path.join(root, f)).read()
        i = s.find("FoamFile")
        if i >= 0:
            s = s[s.index("}", i) + 1:]
        lines = [l for l in s.splitlines() if not l.startswith("// ")]
        parts.append("== " + os.path.join(rel, f) + "\n" + "\n".join(lines).strip() + "\n")
open(out, "w").write("".join(parts))
PY
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    rm -rf "$WORK/case"; makeCase "$WORK/case"
    bundle "$WORK/case" "$WORK/ref.txt"
    gzip -9 -n -c "$WORK/ref.txt" > "$REF/processors.gz"
    echo "reference written to $REF"
    exit 0
fi

fail=0
rm -rf "$WORK/case"; makeCase "$WORK/case" ||
    { echo "vela failed"; tail -n 5 "$WORK"/case/log.*; exit 1; }
bundle "$WORK/case" "$WORK/out.txt"
if cmp -s <(gunzip -c "$REF/processors.gz") "$WORK/out.txt"; then
    echo "PASS decomposePar with libatmosphericModels (patch forms, hexRef8 levels, cloud sources)"
else
    echo "FAIL decomposePar with libatmosphericModels"
    diff <(gunzip -c "$REF/processors.gz") "$WORK/out.txt" | head -20
    fail=1
fi
rm -rf "$WORK/control"; makeCase "$WORK/control" nolibs > /dev/null 2>&1 || true
bundle "$WORK/control" "$WORK/out-control.txt" 2> /dev/null || true
if cmp -s <(gunzip -c "$REF/processors.gz") "$WORK/out-control.txt"; then
    echo "FAIL must-fail control: the case without libs still matched"; fail=1
else
    echo "PASS must-fail control (no libs entry)"
fi
[ $fail = 0 ] && echo "foundationDecomposeLibs: all cases passed" || { echo "foundationDecomposeLibs: FAILED"; exit 1; }
