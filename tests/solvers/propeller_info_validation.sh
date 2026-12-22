#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 propellerInfo function object (the
# pimpleFoam propeller tutorial uses it). OpenFOAM v1912, which CI installs,
# does not have it, so the output is compared with what OpenFOAM v2412
# wrote for the same case, stored in tests/solvers/data/propellerInfo2412.
#
# Case: a lid-driven unit cube (12^3 cells) with a non-uniform start
# velocity, turning as a solid body (so the cells holding the disk points
# change every step), pimpleFoam laminar, 4 steps of 0.005 s, written every
# 2nd step,
# every linear solver converged to 1e-14. Three propellerInfo objects:
# - prop1: axis (1 1 0.3) with the default angle axis, URef read back from
#   its own UzMean (functionObjectValue), a disk from r1 = 0 (the centre
#   point and its triangle fan) out to r2 = 0.65, partly outside the mesh,
#   the vtk disk surface (its wake tables are not compared: see outputs);
#   sampleDisk interpolationScheme cellPoint, which v2412 never reads.
# - prop2: negative n, axis (0 0 -1), a given alphaAxis, URef from a table
#   in time, an annulus r1 0.1 to r2 0.5 (partly outside the mesh: points
#   left out, "undefined" in axialWake.dat), all walls, no surface, its own
#   writePrecision 9 (the tables; the results keep 16 digits).
# - prop3: no wake fields, URef from prop1's UzMean result.
# propellerPerformance.dat, wake.dat, axialWake.dat, the disk.vtp arrays
# and the results in uniform/functionObjects/functionObjectProperties must
# agree with v2412 (numbers within 1e-8 relative, 1e-10 absolute; vtp
# Float32 arrays within 1e-6; a point that leaves the mesh keeps the cell
# it was last found in for the surface values, and the nanValue of points
# never found is written as -FLT_MAX, both as v2412 does). Must-fail control: prop1 with a fixed URef
# instead of its own UzMean must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/propeller_info_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "propeller_info_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: propeller_info_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/propellerInfo2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir URef1: the case (URef1: prop1's URef entry).
makeCase() {
    local c=$1 uref1=$2
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<EOD
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.02; deltaT 0.005;
writeControl timeStep; writeInterval 2; writeFormat ascii; writePrecision 12;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    prop1
    {
        type propellerInfo; libs (forces); writeControl writeTime;
        patches (walls); rho rhoInf; rhoInf 1.2;
        $uref1
        writePropellerPerformance yes; radius 0.3; rotationMode specified;
        origin (0.503 0.497 0.452); n 25.15; axis (1 1 0.3);
        writeWakeFields yes;
        sampleDisk { r1 0; r2 0.65; nTheta 12; nRadial 5; interpolationScheme cellPoint; surfaceWriter vtk; }
    }
    prop2
    {
        type propellerInfo; libs (forces); writeControl writeTime;
        patches ("(lid|walls)"); rho rhoInf; rhoInf 1; writePrecision 9;
        URef table ((0 -0.3) (0.02 -0.5));
        writePropellerPerformance yes; radius 0.15; rotationMode specified;
        origin (0.41 0.553 0.61); n -12; axis (0 0 -1); alphaAxis (0 1 0.2);
        writeWakeFields yes;
        sampleDisk { r1 0.1; r2 0.5; nTheta 7; nRadial 4; }
    }
    prop3
    {
        type propellerInfo; libs (forces);
        patches (lid); rho rhoInf; rhoInf 1;
        URef functionObjectValue; functionObject prop1; functionObjectResult UzMean;
        writePropellerPerformance yes; radius 0.2; rotationMode specified;
        origin (0.5 0.5 0.5); n 3; axis (0 1 0);
        writeWakeFields no;
    }
}
EOD
    } > "$c/system/controlDict"
    { banner; header dictionary blockMeshDict
      cat <<'EOD'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (12 12 12) simpleGrading (1 1 1));
boundary (
 lid { type wall; faces ((4 5 6 7)); }
 walls { type wall; faces ((0 3 2 1) (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2)); }
);
EOD
    } > "$c/system/blockMeshDict"
    { banner; header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { banner; header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOD
    } > "$c/system/fvSolution"
    { banner; header dictionary transportProperties; echo 'transportModel Newtonian; nu 0.01;'; } > "$c/constant/transportProperties"
    { banner; header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    # The whole mesh turns (solid body), so the disk cells change each step.
    { banner; header dictionary dynamicMeshDict
      cat <<'EOD'
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver solidBody;
solidBodyMotionFunction rotatingMotion;
origin (0.5 0.5 0.5);
axis (0.2 1 0.1);
omega 20;
EOD
    } > "$c/constant/dynamicMeshDict"
    # Non-uniform start velocity by cell index (blockMesh numbers i fastest).
    python3 - "$c/0" <<'PY'
import math, sys
d = sys.argv[1]
n = 12
def head(cls, obj, dims):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n" % (cls, obj, dims)
cells = [(i, j, k) for k in range(n) for j in range(n) for i in range(n)]
def u(i, j, k):
    return "(%r %r %r)" % (0.3 * math.sin(0.41 * i + 0.3 * k + 0.2), 0.25 * math.cos(0.37 * j - 0.21 * i),
                           0.2 * math.sin(0.29 * k + 0.17 * j + 0.5))
with open(d + "/U", "w") as f:
    f.write(head("volVectorField", "U", "[0 1 -1 0 0 0 0]") + "internalField nonuniform List<vector> %d\n(\n%s\n);\n"
            % (len(cells), "\n".join(u(*c) for c in cells))
            + "boundaryField { lid { type movingWallVelocity; value uniform (1 0 0); }\n"
            "  walls { type movingWallVelocity; value uniform (0 0 0); } }\n")
with open(d + "/p", "w") as f:
    f.write(head("volScalarField", "p", "[0 2 -2 0 0 0 0]") + "internalField uniform 0;\n"
            "boundaryField { lid { type zeroGradient; } walls { type zeroGradient; } }\n")
PY
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$c" && blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    fi
}

UREF_SELF="URef functionObjectValue; functionObject prop1; functionObjectResult UzMean;"
WRITE_TIMES="0.01 0.02"

# The output files compared, relative to the case.
outputs() {
    local t p f
    for p in prop1 prop2 prop3; do
        echo "postProcessing/$p/0/propellerPerformance.dat"
    done
    # prop1's wake tables are not compared: with a centre point (r1 0)
    # v2412 reads ring i+1 for ring i, and past the end of its point list
    # for the outer ring (uninitialised values).
    for f in wake axialWake; do echo "postProcessing/prop2/0/$f.dat"; done
    for t in $WRITE_TIMES; do
        echo "postProcessing/prop1/surfaces/$t/disk.vtp"
        echo "$t/uniform/functionObjects/functionObjectProperties"
    done
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" "$UREF_SELF"
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    for f in $(outputs); do
        mkdir -p "$(dirname "$REF/$f")"
        cp "$WORK/ref/$f" "$REF/$f"
    done
    echo "reference written to $REF"
    exit 0
fi

# compare name: every output file of the case against the reference.
compare() {
    python3 - "$WORK/$1" "$REF" $(outputs) <<'PY'
import base64, math, re, struct, sys
case, ref, files = sys.argv[1], sys.argv[2], sys.argv[3:]
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
ok = True

def close(a, b, rel, absol):
    if a == b or (math.isnan(a) and math.isnan(b)):
        return True
    if math.isinf(a) or math.isinf(b) or math.isnan(a) or math.isnan(b):
        return False
    return abs(a - b) <= max(rel * max(abs(a), abs(b)), absol)

def textual(path, a, b):
    global ok
    # Drop the file banners (they name the writing program).
    def body(s):
        i = s.find("FoamFile")
        return s[i:] if i >= 0 else s
    la, lb = body(a).splitlines(), body(b).splitlines()
    if len(la) != len(lb):
        print("FAIL %s: %d lines, reference %d" % (path, len(la), len(lb)))
        ok = False
        return
    worst = 0.0
    for i, (x, y) in enumerate(zip(la, lb)):
        if num.sub("#", x) != num.sub("#", y):
            print("FAIL %s line %d:\n  %s\n  %s" % (path, i + 1, x[:160], y[:160]))
            ok = False
            return
        for u, v in zip(num.findall(x), num.findall(y)):
            u, v = float(u), float(v)
            if not close(u, v, 1e-8, 1e-10):
                print("FAIL %s line %d: %r vs reference %r" % (path, i + 1, u, v))
                ok = False
                return
            if u != v:
                worst = max(worst, abs(u - v) / max(abs(u), abs(v)))
    print("ok   %s (largest relative difference %.2e)" % (path, worst))

def vtp(path, a, b):
    global ok
    def arrays(s):
        out = {}
        for m in re.finditer(r"<DataArray type='(\w+)' Name='(\w+)'[^>]*>\s*(\S+)\s*</DataArray>", s):
            t, name, data = m.groups()
            raw = base64.b64decode(data)
            size = struct.unpack("<Q", raw[:8])[0]
            body = raw[8:]
            out[name] = (size, struct.unpack("<%d%s" % (len(body) // 4, "f" if t == "Float32" else "i"), body))
        return out, re.sub(r">\s*[A-Za-z0-9+/=]+\s*<", "><", s)
    (A, ta), (B, tb) = arrays(a), arrays(b)
    if ta != tb or sorted(A) != sorted(B):
        print("FAIL %s: the XML layout differs" % path)
        ok = False
        return
    for k in A:
        (sa, va), (sb, vb) = A[k], B[k]
        if sa != sb or len(va) != len(vb) or not all(close(x, y, 1e-6, 1e-30) for x, y in zip(va, vb)):
            print("FAIL %s: array %s differs" % (path, k))
            ok = False
            return
    print("ok   %s" % path)

for f in files:
    try:
        a = open(case + "/" + f).read()
    except OSError:
        print("FAIL %s: not written" % f)
        ok = False
        continue
    b = open(ref + "/" + f).read()
    (vtp if f.endswith(".vtp") else textual)(f, a, b)
sys.exit(0 if ok else 1)
PY
}

run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

run prop "$UREF_SELF"
echo "== propellerInfo (must PASS)"
compare prop || { echo "FAIL: propellerInfo2412"; exit 1; }
run fixed "URef -4.9;"
echo "== prop1 with a fixed URef (must FAIL)"
if compare fixed > "$WORK/fixed.compare" 2>&1; then
    cat "$WORK/fixed.compare"
    echo "FAIL: the must-fail control (fixed URef) passed"
    exit 1
fi
echo "PASS: propellerInfo2412 (and its must-fail control failed as it should)"
