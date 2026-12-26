#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the propellerInfo function object (OpenFOAM v2412,
# used by the v2412 propeller tutorial). OpenFOAM v1912, which CI
# installs, has no propellerInfo, so the output is compared with what
# OpenFOAM v2412 wrote for the same case, stored in
# tests/functionObjects/data/propellerInfo.
#
# Case: a channel 1 x 1 x 2 (10 x 10 x 20 cells, `vela blockMesh`), inflow
# 1 m/s along z, one side wall named propellerWall whose forces are
# reported, laminar pimpleFoam, 3 steps of 0.01 s, every linear solver
# converged to 1e-14. Two objects:
# - propeller1: URef functionObjectValue of its own UzMean, default cell
#   interpolation, sample disk out past the walls (points outside the mesh: masked
#   out of the mean, "undefined" in axialWake.dat), binary vtk disk.
# - propeller3: a disk from the centre (r1 0: a fan of triangles round the
#   origin) about a tilted axis; propellerPerformance.dat and the vtk disk
#   only, because v2412's wake.dat and axialWake.dat of such a disk take
#   each ring's values from the next ring and read past the last point
#   (Vela writes the rows that exist, and "undefined" past the end).
# - propeller2: constant URef, axis -z, alphaAxis given, interpolationScheme
#   cellPoint, ring from r1 0.1, ascii vtk disk.
# Compared: propellerPerformance.dat, wake.dat and axialWake.dat with the
# text identical once numbers are taken out and every number within 1e-8
# (relative, 1e-8 absolute floor); the disk.vtp of each time with the text
# identical, the integer arrays identical and the Float32 values within
# 1e-6 of the largest.
# Must-fail control: n 10.01 instead of 10 in propeller1 (KT, KQ and J change).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/propeller_info_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "propeller_info_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: propeller_info_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/propellerInfo"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<'EOB'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir n: the case, propeller1 turning at n rev/s.
makeCase() {
    local c=$1 n=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<EOD
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.01;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    propeller1
    {
        type propellerInfo; libs (forces); writeControl writeTime;
        patches (propellerWall);
        URef functionObjectValue; functionObject propeller1; functionObjectResult UzMean;
        rho rhoInf; rhoInf 1.2;
        writePropellerPerformance yes;
        radius 0.2; rotationMode specified; origin (0.53 0.47 1.03); n $n; axis (0 0 1);
        writeWakeFields yes;
        sampleDisk { r1 0.02; r2 0.6; nTheta 12; nRadial 4; surfaceWriter vtk; }
    }
    propeller3
    {
        type propellerInfo; libs (forces); writeControl writeTime;
        patches (propellerWall);
        URef functionObjectValue; functionObject propeller3; functionObjectResult UzMean;
        rho rhoInf; rhoInf 1;
        writePropellerPerformance yes;
        radius 0.2; rotationMode specified; origin (0.47 0.52 1.36); n 12; axis (0.2 0.1 1);
        writeWakeFields yes;
        sampleDisk { r1 0; r2 0.55; nTheta 10; nRadial 3; surfaceWriter vtk; }
    }
    propeller2
    {
        type propellerInfo; libs (forces); writeControl writeTime;
        patches (propellerWall);
        URef constant 1.5;
        rho rhoInf; rhoInf 1;
        writePropellerPerformance yes;
        radius 0.15; rotationMode specified; origin (0.41 0.56 0.77); n -7; axis (0 0 -1);
        alphaAxis (1 1 0.3);
        writeWakeFields yes;
        interpolationScheme cellPoint;
        sampleDisk
        {
            r1 0.1; r2 0.45; nTheta 8; nRadial 3; surfaceWriter vtk;
            writeOptions { vtk { format ascii; } }
        }
    }
}
EOD
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 2) (1 0 2) (1 1 2) (0 1 2));
blocks (hex (0 1 2 3 4 5 6 7) (10 10 20) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 3 2 1)); }
    outlet { type patch; faces ((4 5 6 7)); }
    propellerWall { type wall; faces ((0 4 7 3)); }
    walls { type wall; faces ((1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U);
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 0.01;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { header volVectorField U
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 1);'
      echo 'boundaryField { inlet { type fixedValue; value uniform (0 0 1); } outlet { type zeroGradient; }'
      echo '  "(propellerWall|walls)" { type noSlip; } }'; } > "$c/0/U"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; }'
      echo '  "(propellerWall|walls)" { type zeroGradient; } }'; } > "$c/0/p"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

DATS="propellerPerformance wake axialWake"
TIMES="0.01 0.02 0.03"
OBJS="propeller1 propeller2 propeller3"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" 10
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "${REF:?}"
    for o in $OBJS; do
        mkdir -p "$REF/$o"
        for f in $DATS; do
            [ "$o" = propeller3 ] && [ "$f" != propellerPerformance ] && continue
            cp "$WORK/ref/postProcessing/$o/0/$f.dat" "$REF/$o/"
        done
        for t in $TIMES; do cp "$WORK/ref/postProcessing/$o/surfaces/$t/disk.vtp" "$REF/$o/disk_$t.vtp"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name n: Vela on the case.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name: every stored file.
compare() {
    local ok=0 o f t
    for o in $OBJS; do
        local dats=$DATS
        [ "$o" = propeller3 ] && dats=propellerPerformance
        for f in $dats; do
            python3 - "$WORK/$1/postProcessing/$o/0/$f.dat" "$REF/$o/$f.dat" <<'PY' || ok=1
import re, sys
num = re.compile(r"-?\d+(?:\.\d+)?e[-+]\d+")
a, b = (open(p).read() if __import__("os").path.exists(p) else None for p in sys.argv[1:3])
if a is None:
    print("  %s: missing" % sys.argv[1]); sys.exit(1)
na, nb = [float(x) for x in num.findall(a)], [float(x) for x in num.findall(b)]
good = num.sub("#", a) == num.sub("#", b) and len(na) == len(nb)
worst = max((abs(x - y) / max(abs(y), 1e-8) for x, y in zip(na, nb)), default=0.0) if good else float("inf")
good = good and worst <= 1e-8
print("  %s: %s (worst %.2e)" % ("/".join(sys.argv[1].split("/")[-4:]), "ok" if good else "DIFFERS", worst))
sys.exit(0 if good else 1)
PY
        done
        for t in $TIMES; do
            python3 - "$WORK/$1/postProcessing/$o/surfaces/$t/disk.vtp" "$REF/$o/disk_$t.vtp" <<'PY' || ok=1
import base64, os, re, struct, sys
def parse(path):
    s = open(path).read()
    arrays = []
    for kind, name, fmt, body in re.findall(
            r"<DataArray type='(\w+)' Name='(\w+)'[^>]*format='(\w+)'>\s*(.*?)\s*</DataArray>", s, re.S):
        if fmt == "binary":
            raw = base64.b64decode(body)
            head, data = struct.unpack("<Q", raw[:8])[0], raw[8:]
            vals = struct.unpack("<" + ("f" if kind == "Float32" else "i") * (len(data) // 4), data)
        else:
            head, vals = None, [float(x) if kind == "Float32" else int(x) for x in body.split()]
        arrays.append((name, kind, head, vals))
    text = re.sub(r"(<DataArray[^>]*>)\s*.*?\s*(</DataArray>)", r"\1\2", s, flags=re.S)
    return text, arrays
if not os.path.exists(sys.argv[1]):
    print("  %s: missing" % sys.argv[1]); sys.exit(1)
ta, a = parse(sys.argv[1])
tb, b = parse(sys.argv[2])
ok = ta == tb and len(a) == len(b)
for (na, ka, ha, va), (nb, kb, hb, vb) in zip(a, b):
    good = na == nb and ha == hb and len(va) == len(vb)
    if good and kb == "Float32":
        scale = max(abs(y) for y in vb) or 1.0
        good = max(abs(x - y) for x, y in zip(va, vb)) <= 1e-6 * scale
    elif good:
        good = list(va) == list(vb)
    ok = ok and good
print("  %s: %s" % ("/".join(sys.argv[1].split("/")[-5:]), "ok" if ok else "DIFFERS"))
sys.exit(0 if ok else 1)
PY
        done
    done
    return $ok
}

run vela 10
echo "== propellerInfo against OpenFOAM v2412 (must PASS)"
compare vela || { echo "FAIL: propellerInfo"; exit 1; }
run control 10.01
echo "== n 10.01 instead of 10 (must FAIL)"
if compare control; then
    echo "FAIL: the must-fail control (n 10.01) passed"
    exit 1
fi
echo "PASS: propellerInfo (and its must-fail control failed as it should)"
