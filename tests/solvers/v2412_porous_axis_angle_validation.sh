#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of rhoPorousSimpleFoam (pressure-implicit porosity) in the
# OpenFOAM v2412 dialect, with the v2412 forms of the angledDuct/implicit
# tutorial: the results are compared with what OpenFOAM v2412 computed for
# the same case, stored in tests/solvers/data/v2412PorousAxisAngle. It covers:
#   - a coordinateSystem with the compact rotation form
#     (`rotation axisAngle; axis ..; angle ..;` in the system itself),
#   - fluxSummary mode cellZoneAndDirection (the zone's faces facing the
#     direction, split into connected regions <zone>:faceZone<i>),
#   - surfaces: a surface's own surfaceFormat and formatOptions (merged over
#     the function object's `default` and format entries), the writers'
#     scale and transform, the cuttingPlane `transform`, and the v2412
#     ensight writer (binary by default, its fieldsDict state file).
#
# The case: a 0.15 x 0.05 x 0.02 m duct (24 x 6 x 3 cells) whose middle
# third is the porous cellZone, Darcy coefficients (5e7 1e5 1e5) in axes
# turned 30 degrees about z, 5 m/s inlet, 5 SIMPLE iterations.
# U, p, T and rho within 1e-8 of their largest reference value; the
# fluxSummary rows within 1e-8; surface files: the same layout, points
# within 1e-6 and float32 values within 1e-5 of the largest value.
# Must-fail control: the porosity axes with angle 0 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_porous_axis_angle_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_porous_axis_angle_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_porous_axis_angle_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412PorousAxisAngle"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_POROUS_AXIS_ANGLE_TOL:-1e-8}
END=5
FIELDS_LIST="U p T rho"
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  v2412 |\n\\*---*/\n'
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <porosity angle>
    local c=$1 angle=$2
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    {
        hdr dictionary blockMeshDict
        cat <<'X'
convertToMeters 1;
vertices
(
    (0 0 0) (0.05 0 0) (0.1 0 0) (0.15 0 0) (0 0.05 0) (0.05 0.05 0) (0.1 0.05 0) (0.15 0.05 0)
    (0 0 0.02) (0.05 0 0.02) (0.1 0 0.02) (0.15 0 0.02) (0 0.05 0.02) (0.05 0.05 0.02) (0.1 0.05 0.02) (0.15 0.05 0.02)
);
blocks
(
    hex (0 1 5 4 8 9 13 12) (8 6 3) simpleGrading (1 1 1)
    hex (1 2 6 5 9 10 14 13) porous (8 6 3) simpleGrading (1 1 1)
    hex (2 3 7 6 10 11 15 14) (8 6 3) simpleGrading (1 1 1)
);
boundary
(
    inlet { type patch; faces ((0 8 12 4)); }
    outlet { type patch; faces ((3 7 15 11)); }
    walls
    {
        type wall;
        faces
        (
            (0 1 9 8) (1 2 10 9) (2 3 11 10) (4 12 13 5) (5 13 14 6) (6 14 15 7)
            (0 4 5 1) (1 5 6 2) (2 6 7 3) (8 9 13 12) (9 10 14 13) (10 11 15 14)
        );
    }
);
X
    } > "$c/system/blockMeshDict"
    {
        hdr dictionary controlDict
        cat <<'X'
application rhoPorousSimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 5;
deltaT 1; writeControl timeStep; writeInterval 5; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    flux
    {
        type fluxSummary;
        libs (fieldFunctionObjects);
        mode cellZoneAndDirection;
        cellZoneAndDirection ((porous (1 0 0)));
        scaleFactor 1.5;
        writeControl timeStep;
    }
    cuts
    {
        type surfaces;
        libs (sampling);
        writeControl writeTime;
        fields (p U);
        surfaceFormat vtk;
        formatOptions { default { verbose true; } vtk { scale 3; } }
        surfaces
        {
            across
            {
                type cuttingPlane;
                point (0 0 0.01);
                normal (0 0 1);
                interpolate false;
                surfaceFormat ensight;
                formatOptions
                {
                    ensight
                    {
                        scale 2;
                        transform { origin (0.01 -0.02 0); rotation axisAngle; axis (0 0 1); angle -30; }
                    }
                }
            }
            slices
            {
                type cuttingPlane;
                point (0.04 0 0);
                normal (1 0 0);
                offsets (0 0.03 0.06);
                interpolate true;
                transform { origin (0.01 0 0); rotation axisAngle; axis (0 0 1); angle 20; }
                formatOptions
                {
                    vtk
                    {
                        transform
                        {
                            origin (0 0.01 0);
                            rotationCentre (0.075 0.025 0.01);
                            rotation axisAngle; axis (0 0 1); angle 90;
                        }
                    }
                }
            }
        }
    }
}
X
    } > "$c/system/controlDict"
    {
        hdr dictionary fvSchemes
        cat <<'X'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss upwind;
    div(phi,e) bounded Gauss upwind;
    div(phi,Ekp) bounded Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
    } > "$c/system/fvSchemes"
    {
        hdr dictionary fvSolution
        cat <<'X'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 2000; }
    e { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 2000; }
}
SIMPLE { nUCorrectors 2; nNonOrthogonalCorrectors 0; pMinFactor 0.5; pMaxFactor 2; }
relaxationFactors { fields { p 0.3; rho 1; } equations { U 0.7; e 0.9; } }
X
    } > "$c/system/fvSolution"
    {
        hdr dictionary thermophysicalProperties
        cat <<'X'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 1.8e-05; Pr 0.71; }
}
X
    } > "$c/constant/thermophysicalProperties"
    {
        hdr dictionary turbulenceProperties
        echo "simulationType laminar;"
    } > "$c/constant/turbulenceProperties"
    {
        hdr dictionary porosityProperties
        cat <<X
porosity1
{
    type DarcyForchheimer;
    cellZone porous;
    d (5e7 1e5 1e5);
    f (0 0 0);
    coordinateSystem { origin (0 0 0); rotation axisAngle; axis (0 0 1); angle $angle; }
}
X
    } > "$c/constant/porosityProperties"
    fld() { # name class dims internal inlet outlet walls
        {
            hdr "$2" "$1"
            cat <<X
dimensions $3;
internalField $4;
boundaryField
{
    inlet { $5 }
    outlet { $6 }
    walls { $7 }
}
X
        } > "$c/0/$1"
    }
    fld U volVectorField "[0 1 -1 0 0 0 0]" "uniform (0 0 0)" "type fixedValue; value uniform (5 0 0);" \
        "type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);" "type noSlip;"
    fld p volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type zeroGradient;" "type fixedValue; value uniform 1e5;" \
        "type zeroGradient;"
    fld T volScalarField "[0 0 0 1 0 0 0]" "uniform 293" "type fixedValue; value uniform 300;" \
        "type inletOutlet; inletValue uniform 293; value uniform 293;" "type zeroGradient;"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 30
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && rhoPorousSimpleFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/$END"
    for f in $FIELDS_LIST; do cp "$of/$END/$f" "$REF/$END/"; done
    cp -r "$of/postProcessing" "$REF/"
    echo "references written to $REF"
    exit 0
fi

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

# Function object output: the same files, fluxSummary rows and surface data.
compareOutput() {  # <case postProcessing> <reference postProcessing>
    python3 - "$1" "$2" <<'PY'
import base64, os, re, struct, sys
got, ref = sys.argv[1], sys.argv[2]
bad = []
def files(root):
    return sorted(os.path.relpath(os.path.join(d, f), root) for d, _, fs in os.walk(root) for f in fs)
fg, fr = files(got), files(ref)
if fg != fr:
    bad.append("files differ: only in Vela %s, only in OpenFOAM %s" % (sorted(set(fg) - set(fr)), sorted(set(fr) - set(fg))))
def close(a, b, tol, what):
    scale = max([abs(x) for x in b] + [1e-300])
    d = max([abs(x - y) for x, y in zip(a, b)] + [0])
    if len(a) != len(b) or d > tol * scale:
        bad.append("%s: %d vs %d values, max difference %.3g (scale %.3g)" % (what, len(a), len(b), d, scale))
    return d / scale
for f in sorted(set(fg) & set(fr)):
    g, r = os.path.join(got, f), os.path.join(ref, f)
    if f.endswith(".dat"):
        rows = lambda p: [float(x) for l in open(p) if not l.startswith("#") for x in l.split()]
        hdr = lambda p: [l for l in open(p) if l.startswith("#")]
        if hdr(g) != hdr(r): bad.append(f + ": header differs")
        close(rows(g), rows(r), 1e-8, f)
    elif f.endswith(".vtp"):
        def arrays(p):
            t = open(p).read()
            out = {}
            for m in re.finditer(r"<DataArray type='(\w+)' Name='([^']+)'[^>]*format='binary'>\s*(\S+)\s*</DataArray>", t):
                ty, n, b = m.groups()
                raw = base64.b64decode(b)[8:]
                c = {"Float32": "f", "Int32": "i", "Int64": "q", "UInt8": "B"}[ty]
                out[n] = struct.unpack("<%d%s" % (len(raw) // struct.calcsize(c), c), raw)
            return out, re.search(r"<Piece [^>]*>", t).group(0)
        (a, pa), (b, pb) = arrays(g), arrays(r)
        if pa != pb or sorted(a) != sorted(b): bad.append(f + ": layout differs (%s / %s)" % (pa, pb)); continue
        for n in a:
            if n in ("connectivity", "offsets"):
                if a[n] != b[n]: bad.append(f + ": " + n + " differs")
            else:
                close(a[n], b[n], 1e-6 if n == "Points" else 1e-5, f + " " + n)
    elif "/data/" in f and not f.endswith("/time"):
        # EnSight binary: strings, ints and float32 values.
        norm = lambda p: re.sub(rb"Written by [^\x00]*", lambda m: b"\0" * len(m.group(0)), open(p, "rb").read())
        a, b = norm(g), norm(r)
        if len(a) != len(b): bad.append(f + ": size %d vs %d" % (len(a), len(b))); continue
        fa, fb = [], []
        for k in range(0, len(a) - 3, 4):
            if a[k:k + 4] != b[k:k + 4]:
                fa.append(struct.unpack("<f", a[k:k + 4])[0]); fb.append(struct.unpack("<f", b[k:k + 4])[0])
        allb = [abs(x) for x in struct.unpack("<%df" % (len(b) // 4), b[:len(b) // 4 * 4]) if abs(x) < 1e30]
        scale = max(allb + [1e-300])
        d = max([abs(x - y) for x, y in zip(fa, fb)] + [0])
        if d > 1e-5 * scale: bad.append(f + ": max difference %.3g (scale %.3g)" % (d, scale))
    elif not f.endswith("/time"):
        if open(g).read() != open(r).read(): bad.append(f + ": text differs")
for b in bad: print("  " + b)
print("postProcessing: " + ("FAIL" if bad else "PASS"))
sys.exit(1 if bad else 0)
PY
}

fail=0
c=$WORK/case
makeCase "$c" 30
if runCase "$c" -strict; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
    compareOutput "$c/postProcessing" "$REF/postProcessing" || fail=1
else
    fail=1
fi
ctl=$WORK/control
makeCase "$ctl" 0
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/$END" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (porosity axes not turned): PASSED but should FAIL"
        fail=1
    else
        echo "must-fail control (porosity axes not turned): FAIL as required"
    fi
else
    fail=1
fi
[ $fail -eq 0 ] || { echo "v2412 rhoPorousSimpleFoam axisAngle validation: FAIL"; exit 1; }
echo "v2412 rhoPorousSimpleFoam axisAngle validation: PASS"
