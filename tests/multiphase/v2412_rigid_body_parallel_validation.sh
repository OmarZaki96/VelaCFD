#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a decomposed OpenFOAM v2412 rigidBodyMotion run with
# symmetryPlane patches in pointDisplacement (as the DTCHullMoving
# tutorial's bottom, side and midPlane): the symmetry plane normal averaged
# over all processors, the displacement of the processor-shared points
# synchronised (largest magnitude) before the corner constraints, the
# corner constraints of shared points combined over their copies, and the
# motion weights from OpenFOAM's point-edge distance wave carried across the
# processor patches.
#
# Case: the interFoam floatingObject tutorial (rigidBodyMotion, Py and Ry
# joints) with the floor and the y = 0 wall as symmetryPlane patches, closed
# at the top, Euler ddt, converged solvers, a v2412 banner, 5 steps of 0.005 s,
# decomposed simple (2 2 1) so that both symmetry planes and the body are
# split. Mesh and fields come from vela's utilities. Compared with what
# OpenFOAM v2412's decomposed run computed for the same case (reconstructed),
# stored gzipped in tests/multiphase/data/v2412RigidBodyParallel: U, p_rgh
# and alpha.water to 1e-8 of their largest values, pointDisplacement to 1e-6
# (the serial v2412 runs agree to ~5e-7 there; v2412's own serial run is
# 7e-7 from its decomposed one), and the body state q. Must-fail control:
# innerDistance 0.05 -> 0.06 must FAIL.
# (On the DTCHullMoving tutorial's 848k-cell mesh, 8 processors, the first
# step's pointDisplacement agrees with v2412's decomposed run to 1e-7.)
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the reference (with
# FOAM_TUTORIALS pointing at the v1912 tutorials, the case CI runs).
#
# Usage: tests/multiphase/v2412_rigid_body_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_rigid_body_parallel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_rigid_body_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412RigidBodyParallel"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-8
T_END=0.025
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/RAS/floatingObject" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
V="$BUILD/vela"
fd() { "$V" foamDictionary "$@" > /dev/null; }

makeCase() {  # dir innerDistance
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/RAS/floatingObject" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/0"
    python3 - "$c" "$2" << 'PY'
import re, sys
c, inner = sys.argv[1], sys.argv[2]
p = c + "/system/blockMeshDict"
s = open(p).read()
s = s.replace("            (0 3 2 1)\n            (2 6 5 1)\n            (1 5 4 0)\n", "            (2 6 5 1)\n")
s = s.replace("    atmosphere\n    {", "    floor { type symmetryPlane; faces ( (0 3 2 1) ); }\n"
              "    front { type symmetryPlane; faces ( (1 5 4 0) ); }\n    atmosphere\n    {", 1)
open(p, "w").write(s)
for f in ["U", "alpha.water", "epsilon", "k", "nut", "p_rgh", "pointDisplacement"]:
    p = c + "/0.orig/" + f
    s = open(p).read()
    s = re.sub(r"(boundaryField\s*\{)", r'\1\n    "(floor|front)" { type symmetryPlane; }\n', s, count=1)
    open(p, "w").write(s)
p = c + "/constant/dynamicMeshDict"
s = open(p).read()
s = re.sub(r"mass\s+#eval\{[^}]*\};", "mass 15;", s)
s = re.sub(r"\(\$Lx \$Ly \$Lz\)", "(0.3 0.2 0.5)", s)
s = re.sub(r"^\s*(Lx|Ly|Lz|rhoSolid)\s+[^;]*;\s*$", "", s, flags=re.M)
s = re.sub(r"^\s*rho\s+500;\s*$", "", s, flags=re.M)
s = re.sub(r"innerDistance\s+[^;]*;", "innerDistance %s;" % inner, s)
open(p, "w").write(s)
p = c + "/system/controlDict"
s = open(p).read()
s = s[:s.index("functions")] if "functions" in s else s
open(p, "w").write(s)
PY
    grep -q "innerDistance *$2;" "$c/constant/dynamicMeshDict" || { echo "innerDistance not set"; exit 1; }
    (cd "$c" && "$V" blockMesh > log.blockMesh 2>&1 && "$V" topoSet > log.topoSet 2>&1 &&
        "$V" subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1 && cp -r 0.orig 0 &&
        "$V" setFields > log.setFields 2>&1) || { echo "$c: case generation failed"; tail -n 5 "$c"/log.*; exit 1; }
    fd -entry endTime -set $T_END "$c/system/controlDict"
    fd -entry deltaT -set 0.005 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 5 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
    fd -entry solvers -set '{
    "alpha.water.*" { nAlphaCorr 3; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 5;
        alphaApplyPrevCorr yes; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 2000; }
    "(U|k|epsilon).*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
}' "$c/system/fvSolution"
    fd -entry boundaryField/atmosphere -set '{ type noSlip; }' "$c/0/U"
    fd -entry boundaryField/atmosphere -set '{ type fixedFluxPressure; value uniform 0; }' "$c/0/p_rgh"
    for f in alpha.water k epsilon; do fd -entry boundaryField/atmosphere -set '{ type zeroGradient; }' "$c/0/$f"; done
    fd -entry boundaryField/atmosphere -set '{ type calculated; value uniform 0; }' "$c/0/nut"
    fd -entry PIMPLE/pRefPoint -add '(0.525 0.475 0.95)' "$c/system/fvSolution"
    fd -entry PIMPLE/pRefValue -add 0 "$c/system/fvSolution"
    # (the v2412 banner, after foamDictionary has rewritten the file)
    sed -i '1i /*\n| Version:  v2412 |\n*/' "$c/system/controlDict"
    grep -q "v2412" "$c/system/controlDict" || { echo "banner not set"; exit 1; }
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\ncoeffs { n (2 2 1); }\n' \
        > "$c/system/decomposeParDict"
}

COMPARED="U p_rgh alpha.water"
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interFoam > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/ref"
    makeCase "$c" 0.05
    (cd "$c" && decomposePar > log.decomposePar 2>&1 && $MPIRUN -np 4 interFoam -parallel > log.interFoam 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1) || { tail -20 "$c/log.interFoam"; exit 1; }
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for f in $COMPARED pointDisplacement; do gzip -9n -c "$c/$T_END/$f" > "$REF/$f.gz"; done
    gzip -9n -c "$c/processor0/$T_END/uniform/rigidBodyMotionState" > "$REF/rigidBodyMotionState.gz"
    echo "reference written to $REF"
    exit 0
fi

mkdir -p "$WORK/ref"
for f in $COMPARED pointDisplacement rigidBodyMotionState; do gunzip -c "$REF/$f.gz" > "$WORK/ref/$f"; done
runVela() {  # case dir
    (cd "$1" && "$V" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 "$V" -strict -parallel > log.vela 2>&1 && "$V" reconstructPar > log.reconstructPar 2>&1) ||
        { echo "$1: vela failed"; tail -n 20 "$1/log.vela"; return 1; }
}
qOf() {  # rigidBodyMotionState -> its q values, one per line
    sed -n 's/^ *q  *[0-9]* *( *\([^)]*\));/\1/p' "$1" | tr -s ' ' '\n' | sed '/^$/d'
}
compareAll() {  # case dir -> 0 when everything matches
    local r=0
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$T_END" "$WORK/ref" "$TOL" $COMPARED || r=1
    python3 "$FIELDS" "$1/$T_END" "$WORK/ref" 1e-6 pointDisplacement || r=1
    python3 - "$(qOf "$1/processor0/$T_END/uniform/rigidBodyMotionState")" "$(qOf "$WORK/ref/rigidBodyMotionState")" << 'PY' || r=1
import sys
a = [float(x) for x in sys.argv[1].split()]; b = [float(x) for x in sys.argv[2].split()]
m = max(abs(x) for x in b)
d = max(abs(x - y) for x, y in zip(a, b)) if len(a) == len(b) and a else float("inf")
print("  body q: max |diff| = %.3e (max |ref| = %.3e)" % (d, m))
sys.exit(0 if d <= 1e-8 * m else 1)
PY
    return $r
}

fail=0
echo "== floatingObject with symmetry planes, 4 processors: Vela against v2412's decomposed run"
makeCase "$WORK/case" 0.05
if runVela "$WORK/case"; then compareAll "$WORK/case" || { echo "  FAILED"; fail=1; }; else fail=1; fi

echo "== must-fail control: innerDistance 0.06"
makeCase "$WORK/control" 0.06
if runVela "$WORK/control"; then
    if compareAll "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"; echo "  control matches the reference  FAILED"; fail=1
    else
        echo "  control differs, as it must"
    fi
else
    fail=1
fi

[ $fail = 0 ] && echo "PASS: v2412RigidBodyParallel" || { echo "FAIL: v2412RigidBodyParallel"; exit 1; }
