#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 scalarTransport function object
# with a phase (interFoam), used for cases whose controlDict banner names
# v2412 (io::v2412Dialect()): interFoam keeps the last unlimited alpha flux
# in alphaPhiUn, which the phase form convects s with (v1912: alphaPhiUn is
# never set, so s does not move), the transported field is written by the
# object after it executes (v1912: with the solver's fields, before), and
# the corrector loop stops once the initial residual is below `tolerance`
# (default 1). The v2412 interFoam waterChannel tutorial uses it.
#
# The case is the interFoam damBreak tutorial with a scalarTransport of s
# in the water phase with a unit specific source (scalarSemiImplicitSource),
# 5 steps. OpenFOAM v1912, which CI installs, has no v2412, so s, U and
# p_rgh are compared with what OpenFOAM v2412 computed for the same case,
# stored gzipped in tests/multiphase/data/v2412ScalarTransport (15 digits),
# every linear solver converged to 1e-12; s to TOL_S 1e-9, U and p_rgh to
# TOL 2e-7 (the default of the v1912 interFoam gates: from the second step
# the MULES limiter carries round-off to about 6e-8 in U, against v1912
# too). Checks: the log names the v2412 forms; the same case decomposed over
# 2 processors matches too; s of the same case with a v1912 banner must FAIL
# against the reference.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored references
# (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs).
#
# Usage: tests/multiphase/v2412_scalar_transport_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_scalar_transport_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_scalar_transport_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412ScalarTransport"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=2e-7
TOL_S=1e-9
CMP="s U p_rgh"
STEPS=5
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

# makeCase <dir> <release>: copies the tutorial, sets the banner, the run
# length, ascii output, converged solvers and the moving mesh, and meshes it
# with the OpenFOAM utilities (also used by the VelaCFD runs).
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    python3 - "$c" "$2" "$STEPS" <<'PY'
import re, sys
c, release, steps = sys.argv[1], sys.argv[2], int(sys.argv[3])
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, count=1, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
def control(s):
    s = re.sub(r"Version:  v[0-9]+", "Version:  " + release, s, count=1)
    for k, v in (("deltaT", "0.002"), ("endTime", repr(0.002 * steps)), ("writeControl", "timeStep"),
                 ("writeInterval", str(steps)), ("adjustTimeStep", "no"), ("writeFormat", "ascii"),
                 ("writePrecision", "15"), ("writeCompression", "off")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
def solution(t):
    t = re.sub(r"(\brelTol\s+)[^;]+;", r"\g<1>0;", t)
    t = re.sub(r"(\btolerance\s+)[^;(]+;", r"\g<1>1e-12;", t)
    return re.sub(r"(\bmaxIter\s+)[^;]+;", r"\g<1>2000;", t)
edit(c + "/system/fvSolution", solution)
def functions(t):
    fo = """
functions
{
    sTransport
    {
        type            scalarTransport;
        libs            (solverFunctionObjects);
        writeControl    writeTime;
        field           s;
        bounded01       false;
        phase           alpha.water;
        nCorr           2;
        fvOptions
        {
            unitySource
            {
                type            scalarSemiImplicitSource;
                selectionMode   all;
                volumeMode      specific;
                sources
                {
                    s           (1 0);
                }
            }
        }
    }
}
"""
    return re.sub(r"\n\s*functions\s*\{.*?\n\}\n", "\n", t, flags=re.S) + fo
edit(c + "/system/controlDict", functions)
edit(c + "/system/fvSchemes", lambda t: re.sub(r"(divSchemes\s*\{)", "\\1\n    div(phi,s)      Gauss linear;", t, count=1))
edit(c + "/system/fvSolution", lambda t: re.sub(r"(solvers\s*\{)", "\\1\n    s\n    {\n        solver          smoothSolver;\n"
                                                "        smoother        symGaussSeidel;\n        tolerance       1e-12;\n"
                                                "        relTol          0;\n    }\n", t, count=1))
open(c + "/0/s", "w").write("""FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      s;
}

dimensions      [0 0 0 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    ".*"
    {
        type            zeroGradient;
    }
    defaultFaces
    {
        type            empty;
    }
}
""")
PY
    grep -q "Version:  $2 " "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && cp 0/alpha.water.orig 0/alpha.water &&
        setFields > log.setFields 2>&1) || { echo "meshing failed in $c"; exit 1; }
}

endTime() {  # <case dir>: the last time directory
    (cd "$1" && ls -d [0-9]* | sort -g | tail -1)
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/damBreak.of"
    makeCase "$c" v2412
    (cd "$c" && interFoam > log.interFoam 2>&1) || { echo "interFoam failed in $c"; exit 1; }
    t=$(endTime "$c")
    mkdir -p "$REF"
    for f in $CMP; do gzip -9 -c "$c/$t/$f" > "$REF/$f.gz"; done
    echo "references written to $REF"
    exit 0
fi

fail=0
ref="$WORK/damBreak.ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
for rel in v2412 v1912; do
    c="$WORK/damBreak.$rel"
    makeCase "$c" $rel
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    t=$(endTime "$c")
    if [ $rel = v2412 ]; then
        echo "== damBreak with a phase scalarTransport, v2412 banner: fields at $t against OpenFOAM v2412"
        grep -q "^OpenFOAM v2412 forms (controlDict header)" "$c/log.vela" ||
            { echo "  log does not name the v2412 forms  FAILED"; fail=1; }
        python3 "$FIELDS" "$c/$t" "$ref" $TOL_S s || fail=1
        python3 "$FIELDS" "$c/$t" "$ref" $TOL U p_rgh || fail=1
    elif python3 "$FIELDS" "$c/$t" "$ref" $TOL_S s > /dev/null; then
        echo "  v1912 banner: the fields match the v2412 reference  FAILED"; fail=1
    else
        echo "  v1912 banner: the fields differ from the v2412 reference, as they should"
    fi
done

# Decomposed over 2 processors (simple 2 1 1), reconstructed: the same
# fields to the same tolerances. (The phase form scales the source matrix
# by alpha cell by cell; a decomposed field also holds its ghost cells,
# which once ran past the matrix and corrupted the heap.)
if command -v mpirun > /dev/null; then
    c="$WORK/damBreak.v2412p"
    makeCase "$c" v2412
    cat > "$c/system/decomposeParDict" <<'DICT'
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}
numberOfSubdomains 2;
method          simple;
coeffs
{
    n           (2 1 1);
}
DICT
    (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        timeout 900 mpirun --allow-run-as-root --oversubscribe -np 2 "$BUILD/vela" -parallel > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { echo "decomposed run failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    t=$(endTime "$c")
    echo "== the same case on 2 processors, reconstructed: fields at $t against OpenFOAM v2412"
    python3 "$FIELDS" "$c/$t" "$ref" $TOL_S s || fail=1
    python3 "$FIELDS" "$c/$t" "$ref" $TOL U p_rgh || fail=1
fi

[ $fail -eq 0 ] && echo "v2412 scalarTransport (phase): matches OpenFOAM v2412" || { echo "v2412 scalarTransport: FAILED"; exit 1; }
