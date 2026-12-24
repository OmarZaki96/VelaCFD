#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of two function-object rules that v2412 tutorials need to
# run to their end time (found by running v2412 tutorials to completion,
# 2026-12-23):
#   - turbulenceFields of a Spalart-Allmaras model: v2412 estimates k,
#     epsilon and omega from nuTilda (SpalartAllmarasBase k(), epsilon(),
#     omega()), so k, epsilon, omega, R, I and a mag of R exist (v2412
#     airFoil2D); v1912 returns zero k and epsilon;
#   - a sampled triSurfaceMesh surface read from constant/triSurface/<name>.gz
#     when <name> is missing (v2412 squareBend ships its surfaces gzipped),
#     and a function object's own writePrecision in its table.
# The case is the v1912 airFoil2D tutorial (copied at run time from
# $FOAM_TUTORIALS) with a v2412 banner, one step, the linear solvers
# converged to 1e-14 and those function objects. OpenFOAM v1912, which CI
# installs, has no v2412, so the turbulence fields are compared with what
# OpenFOAM v2412 wrote for the same case, stored gzipped in
# tests/functionObjects/data/v2412TurbulenceFields (internal fields). They
# must agree within 1e-8 of their largest reference value.
# Must-fail control: with a v1912 banner the estimates are not made.
# The gzipped surface must sample the same values as the plain one.
#
# MAKE_REFERENCE=1 rewrites the stored reference; it needs OF2412_RUN, a
# command that runs an OpenFOAM v2412 application in a case directory:
# "$OF2412_RUN <case dir> <application>".
#
# Usage: tests/functionObjects/v2412_turbulence_fields_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_turbulence_fields_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_turbulence_fields_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412TurbulenceFields"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
OUT="turbulenceProperties:k turbulenceProperties:epsilon turbulenceProperties:omega turbulenceProperties:R turbulenceProperties:I magR"

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/airFoil2D" ]; then
        TUT=$d
        break
    fi
done
if [ -z "$TUT" ]; then
    echo "v2412_turbulence_fields_validation.sh: OpenFOAM v1912 tutorials not found (set FOAM_TUTORIALS)" >&2
    exit 1
fi
if [ "${MAKE_REFERENCE:-0}" = 1 ] && [ -z "${OF2412_RUN:-}" ]; then
    echo "v2412_turbulence_fields_validation.sh: MAKE_REFERENCE=1 needs OF2412_RUN" >&2
    exit 1
fi

# prepare <case> <release> <surface file name>
prepare() {
    python3 - "$1" "$2" "$3" <<'EOF'
import re, sys
case, release, surface = sys.argv[1:4]
p = case + "/system/controlDict"
s = open(p).read()
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
for k, v in [("endTime", "1"), ("stopAt", "endTime"), ("writeControl", "timeStep"), ("writeInterval", "1"),
             ("writeFormat", "ascii"), ("writePrecision", "17"), ("writeCompression", "off"),
             ("startFrom", "startTime"), ("startTime", "0")]:
    s = setk(s, k, v)
s = re.sub(r"\n\s*functions\s*\{.*\Z", "\n", s, flags=re.S)
s = re.sub(r"Version:\s*\S+", "Version:  " + release, s, count=1)
s += """
functions
{
    turbulenceFields1
    {
        type            turbulenceFields;
        libs            (fieldFunctionObjects);
        fields          (k epsilon omega R I);
        executeControl  writeTime;
        writeControl    writeTime;
    }
    mag1
    {
        type            mag;
        libs            (fieldFunctionObjects);
        field           turbulenceProperties:R;
        result          magR;
        executeControl  writeTime;
        writeControl    writeTime;
    }
    plane
    {
        type            surfaces;
        libs            (sampling);
        writeControl    writeTime;
        surfaceFormat   raw;
        fields          (p);
        interpolationScheme cell;
        surfaces
        {
            cut
            {
                type        sampledTriSurfaceMesh;
                surface     %s;
                source      cells;
            }
        }
    }
    minMax
    {
        type            fieldMinMax;
        libs            (fieldFunctionObjects);
        fields          (p);
        writePrecision  10;
        writeControl    timeStep;
    }
}
""" % surface
open(p, "w").write(s)
p = case + "/system/fvSolution"
t = open(p).read()
t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
t = re.sub(r"//[^\n]*", "", t)
def block(m):
    b = m.group(0)
    sm = re.search(r"\bsolver\s+(\w+)\s*;", b)
    if not sm:
        return b
    sym = sm.group(1) in ("GAMG", "PCG")
    b = re.sub(r"^\s*(smoother|preconditioner|nCellsInCoarsestLevel|agglomerator|mergeLevels|cacheAgglomeration|"
               r"nSweeps|maxIter|tolerance|relTol)\b[^;]*;\s*$", "", b, flags=re.M)
    new = "solver PCG; preconditioner DIC;" if sym else "solver PBiCGStab; preconditioner DILU;"
    return re.sub(r"\bsolver\s+\w+\s*;", new + " tolerance 1e-14; relTol 0; maxIter 3000;", b, count=1)
t = re.sub(r"\{[^{}]*\}", block, t)
open(p, "w").write(t)
EOF
    # A plane through the aerofoil's wake, as a two-triangle OBJ surface.
    mkdir -p "$1/constant/triSurface"
    printf 'v 1 -2 -1\nv 1 2 -1\nv 1 2 1\nv 1 -2 1\nf 1 2 3\nf 1 3 4\n' >"$1/constant/triSurface/plane.obj"
    if [ "$3" = "plane.obj.gz" ] || [ "$3" = "planez.obj" ]; then
        gzip -n "$1/constant/triSurface/plane.obj"
        [ "$3" = "planez.obj" ] && mv "$1/constant/triSurface/plane.obj.gz" "$1/constant/triSurface/planez.obj.gz"
    fi
}

internal_only() {
    python3 - "$1" <<'EOF'
import sys
s = open(sys.argv[1]).read()
i = s.index("boundaryField")
sys.stdout.write(s[:i] + "boundaryField\n{\n}\n")
EOF
}

fail=0
base="$WORK/airFoil2D"
rm -rf "$base" "$base".*
cp -r "$TUT/incompressible/simpleFoam/airFoil2D" "$base"
prepare "$base" v2412 plane.obj
cp -r "$TUT/incompressible/simpleFoam/airFoil2D" "$base.gz"
prepare "$base.gz" v2412 planez.obj
cp -r "$TUT/incompressible/simpleFoam/airFoil2D" "$base.v1912"
prepare "$base.v1912" v1912 plane.obj

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    cp -r "$base" "$base.of"
    $OF2412_RUN "$base.of" simpleFoam >"$base.of/log.simpleFoam" 2>&1
    mkdir -p "$REF"
    for f in $OUT; do internal_only "$base.of/1/$f" | gzip -n -9 >"$REF/$f.gz"; done
    echo "  reference written"
fi
mkdir -p "$base.ref/1"
for f in $OUT; do gunzip -c "$REF/$f.gz" >"$base.ref/1/$f"; done

for c in "$base" "$base.gz" "$base.v1912"; do
    (cd "$c" && VELA_SOLVER_SELECTION=exact "$BUILD/vela" -solver simpleFoam -case . >log.vela 2>&1) || {
        echo "  $(basename "$c"): vela failed (log $c/log.vela)"
        exit 1
    }
done

echo "== airFoil2D (simpleFoam, SpalartAllmaras), v2412 banner: turbulenceFields at 1 against OpenFOAM v2412"
# shellcheck disable=SC2086
python3 "$FIELDS" "$base/1" "$base.ref/1" "$TOL" $OUT || fail=1

if python3 "$FIELDS" "$base.v1912/1" "$base.ref/1" "$TOL" turbulenceProperties:k >"$base.v1912.cmp" 2>&1; then
    echo "  v1912 banner: k matches the v2412 estimate, but v1912's is zero (must-fail control)"
    fail=1
else
    echo "  v1912 banner: k differs from the v2412 estimate, as it should"
fi

a="$base/postProcessing/plane/1/p_cut.raw"
b="$base.gz/postProcessing/plane/1/p_cut.raw"
if [ -s "$a" ] && [ -s "$b" ] && cmp -s "$a" "$b"; then
    echo "  gzipped triSurface: samples the same as the plain surface"
else
    echo "  gzipped triSurface: missing or different samples ($a, $b)"
    fail=1
fi

row=$(grep -v '^#' "$base/postProcessing/minMax/0/fieldMinMax.dat" | head -1)
if echo "$row" | grep -Eq '[0-9]\.[0-9]{10}e'; then
    echo "  fieldMinMax writePrecision 10: honoured"
else
    echo "  fieldMinMax writePrecision 10: not honoured ($row)"
    fail=1
fi

if [ "$fail" != 0 ]; then
    echo "v2412 turbulence fields: FAILED"
    exit 1
fi
echo "v2412 turbulence fields: match OpenFOAM v2412"
