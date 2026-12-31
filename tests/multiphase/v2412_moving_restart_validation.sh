#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a two-phase restart on a moving mesh without
# correctPhi (OpenFOAM v2412 interFoam, PIMPLE correctPhi no). On a restart
# the mesh flux meshPhi is read, so the mesh is changing from the start and
# interFoam's initial flux correction (initCorrectPhi.H: CorrectPhi with
# rAUf = 1) begins with correctUphiBCs: every patch that fixes U is
# evaluated (a movingWallVelocity wall takes the normal mesh-flux velocity)
# and its flux becomes U & Sf. Without correctPhi nothing recomputes that
# flux before the first alpha solve, so it decides the restarted step.
#
# The case is the pimpleFoam mixerVesselAMI2D tutorial (rotating rotor
# behind a cyclicAMI, movingWallVelocity walls) made two-phase: water in
# the lower half, gravity, interFoam, correctPhi no, 1 ms steps, a v2412
# banner. VelaCFD runs it to 3 ms, then restarts from its own 3 ms fields
# for one step. OpenFOAM v1912, which CI installs, has no v2412, so the 4 ms
# fields are compared with OpenFOAM v2412's restart of the same case,
# stored gzipped in tests/multiphase/data/v2412MovingRestart (15 digits),
# to TOL 1e-7 (VelaCFD agrees to 1e-11; the case's closed-vessel pressure
# solve stops at its iteration limit, so the tolerance leaves room for
# other builds). Must-fail control: the restart without the wall fluxes
# (VELA_RESTART_WALL_FLUX=1) departs (U by about 6e-2).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored
# references (with FOAM_TUTORIALS pointing at the v1912 tutorials, the case
# CI runs).
#
# Usage: tests/multiphase/v2412_moving_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "v2412_moving_restart_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_moving_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412MovingRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-7
CMP="U p_rgh alpha.water"
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/incompressible/pimpleFoam/laminar/mixerVesselAMI2D/system/blockMeshDict.m4" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

# makeCase <dir>: the two-phase mixer, meshed with the OpenFOAM utilities.
makeCase() {
    local c=$1
    rm -rf "${c:?}"
    cp -r "$TUT/incompressible/pimpleFoam/laminar/mixerVesselAMI2D" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.* "$c/constant/polyMesh"
    python3 - "$c" <<'PY'
import os, re, sys
c = sys.argv[1]
def edit(p, f):
    s = open(p).read(); s2 = f(s)
    if s2 == s:
        sys.exit("edit had no effect on " + p)
    open(p, "w").write(s2)
def hdr(cls, obj):
    return "FoamFile { version 2.0; format ascii; class %s; object %s; }\n" % (cls, obj)
def setk(s, k, v):
    if re.search(r"^\s*" + k + r"\s", s, re.M):
        return re.sub(r"^(\s*" + k + r"\s+)[^;]+;", lambda m: m.group(1) + v + ";", s, count=1, flags=re.M)
    return s + "\n" + k + " " + v + ";\n"
def control(s):
    s = re.sub(r"Version:  v[0-9]+", "Version:  v2412", s, count=1)
    for k, v in (("application", "interFoam"), ("deltaT", "0.001"), ("endTime", "0.003"),
                 ("writeControl", "timeStep"), ("writeInterval", "1"), ("adjustTimeStep", "no"),
                 ("maxCo", "0.5"), ("maxAlphaCo", "1"), ("writeFormat", "ascii"), ("writePrecision", "15"),
                 ("writeCompression", "off"), ("startFrom", "startTime")):
        s = setk(s, k, v)
    return s
edit(c + "/system/controlDict", control)
fields = {
    "alpha.water": ("[0 0 0 0 0 0 0]", "zeroGradient", "0"),
    "p_rgh": ("[1 -1 -2 0 0 0 0]", "fixedFluxPressure; value uniform 0", "0"),
}
for name, (dims, wall, v) in fields.items():
    open(c + "/0/" + name, "w").write(hdr("volScalarField", name) + """dimensions %s;
internalField uniform %s;
boundaryField
{
    "(rotor|stator)" { type %s; }
    "(front|back)" { type empty; }
    "AMI.*" { type cyclicAMI; value uniform %s; }
}
""" % (dims, v, wall, v))
for f in ("p", "k", "epsilon", "nut"):
    if os.path.exists(c + "/0/" + f):
        os.remove(c + "/0/" + f)
open(c + "/constant/g", "w").write(hdr("uniformDimensionedVectorField", "g") +
                                   "dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n")
open(c + "/constant/transportProperties", "w").write(hdr("dictionary", "transportProperties") + """phases (water air);
water { transportModel Newtonian; nu 1e-06; rho 1000; }
air { transportModel Newtonian; nu 1.48e-05; rho 1; }
sigma 0.07;
""")
open(c + "/constant/turbulenceProperties", "w").write(hdr("dictionary", "turbulenceProperties") +
                                                      "simulationType laminar;\n")
open(c + "/system/setFieldsDict", "w").write(hdr("dictionary", "setFieldsDict") + """defaultFieldValues ( volScalarFieldValue alpha.water 0 );
regions ( boxToCell { box (-1 -1 -1) (1 0.01 1); fieldValues ( volScalarFieldValue alpha.water 1 ); } );
""")
open(c + "/system/fvSchemes", "w").write(hdr("dictionary", "fvSchemes") + """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
open(c + "/system/fvSolution", "w").write(hdr("dictionary", "fvSolution") + """solvers
{
    "alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 5;
                      solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-11; relTol 0; maxIter 2000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0; maxIter 2000; }
    "U.*" { solver smoothSolver; smoother GaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE
{
    correctPhi no;
    nOuterCorrectors 2;
    nCorrectors 1;
    nNonOrthogonalCorrectors 0;
    momentumPredictor no;
    pRefCell 0;
    pRefValue 0;
}
relaxationFactors { equations { ".*" 1; } }
""")
PY
    grep -q "Version:  v2412" "$c/system/controlDict" || { echo "no banner in $c/system/controlDict"; exit 1; }
    (cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1 &&
        topoSet > log.topoSet 2>&1 && setFields > log.setFields 2>&1) || { echo "meshing failed in $c"; exit 1; }
}

# restartEdit <dir>: one more step from the latest time.
restartEdit() {
    sed -i 's/^\(endTime\s\+\)[^;]*;/\10.004;/; s/^\(startFrom\s\+\)[^;]*;/\1latestTime;/' "$1/system/controlDict"
    grep -qE "^endTime\s+0.004;" "$1/system/controlDict" || { echo "restart edit failed in $1"; exit 1; }
    grep -qE "^startFrom\s+latestTime;" "$1/system/controlDict" || { echo "restart edit failed in $1"; exit 1; }
}

# firstTime <log>: the first time the log reports.
firstTime() {
    grep -m1 -E "^Time = " "$1" | sed -E 's/^Time = ([-+.e0-9]+).*/\1/'
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/mixer.of"
    makeCase "$c"
    (cd "$c" && interFoam > log.interFoam 2>&1) || { echo "interFoam failed in $c"; exit 1; }
    restartEdit "$c"
    (cd "$c" && interFoam > log.restart 2>&1) || { echo "interFoam restart failed in $c"; exit 1; }
    [ "$(firstTime "$c/log.restart")" = 0.004 ] || { echo "the OpenFOAM restart did not start at 3 ms"; exit 1; }
    mkdir -p "$REF"
    for f in $CMP; do gzip -9 -n -c "$c/0.004/$f" > "$REF/$f.gz"; done
    echo "references written to $REF"
    exit 0
fi

fail=0
ref="$WORK/mixer.ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
c="$WORK/mixer.vela"
makeCase "$c"
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
[ -f "$c/0.003/meshPhi" ] || { echo "the run wrote no meshPhi at 3 ms"; exit 1; }
cc="$WORK/mixer.control"
rm -rf "${cc:?}"
cp -r "$c" "$cc"
for d in "$c" "$cc"; do
    restartEdit "$d"
    if [ "$d" = "$c" ]; then
        (cd "$d" && "$BUILD/vela" -strict > log.restart 2>&1) || { echo "vela restart failed"; tail -5 "$d/log.restart"; exit 1; }
    else
        (cd "$d" && VELA_RESTART_WALL_FLUX=1 "$BUILD/vela" -strict > log.restart 2>&1) ||
            { echo "vela control restart failed"; tail -5 "$d/log.restart"; exit 1; }
    fi
    [ "$(firstTime "$d/log.restart")" = 0.004 ] || { echo "the restart in $d did not start at 3 ms"; fail=1; }
done
echo "== two-phase mixer on a moving mesh, correctPhi no, restarted at 3 ms: 4 ms against OpenFOAM v2412's restart"
python3 "$FIELDS" "$c/0.004" "$ref" $TOL $CMP || fail=1
if python3 "$FIELDS" "$cc/0.004" "$ref" $TOL $CMP > "$cc/compare.log" 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the moving walls' start-up flux"; fail=1
else
    echo "must-fail control (restart without the moving walls' start-up flux): FAIL as required"
fi
if [ $fail = 0 ]; then
    echo "v2412 moving-mesh restart without correctPhi: matches OpenFOAM v2412"
else
    echo "v2412 moving-mesh restart without correctPhi: FAILED"
fi
exit $fail
