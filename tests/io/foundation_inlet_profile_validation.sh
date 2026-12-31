#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's flowRateInletVelocity `profile` and
# `meanVelocity` against stored OpenFOAM 13 results (OpenFOAM v1912, which CI
# installs, has neither): the velocity of each inlet face is the flow rate's
# mean velocity times a function of the face's distance from the walls
# (patchPatchDist: the nearest wall edge centre, carried over the patch
# face by face), normalised by its largest value.
#
# A laminar incompressibleFluid duct, 1 x 0.2 x 0.1 m (10 x 8 x 6 cells,
# graded towards y = 0 and z = 0), walls on three sides, a symmetry plane on
# the fourth, two inlets side by side on x = 0:
#   tbl  volumetricFlowRate 0.002 m3/s, profile turbulentBL (y^(1/7));
#   lbl  meanVelocity 0.1 m/s, profile laminarBL (y (2 - y)).
# Compared after three steps (OpenFOAM 13's ddtCorr coupling coefficient is
# zero on every non-coupled patch, the outlet included): the inlet face
# values and the cell velocities and pressures.
# Must-fail control: turbulentBL with exponent 0.15.
# Decomposed: the case without profiles on 4 processors split along x
# (simple 4 1 1), so 3 of them hold no inlet face but still join
# meanVelocity's global area sum (a rank that skipped it hung the run), and
# the case with profiles split 1 2 2 (each inlet on several processors),
# each compared after reconstructPar with the same case run serially.
# Must-fail control: meanVelocity 0.1001. Skipped when mpirun is missing.
# Decomposed profiles: the profiled case on 4 processors split across the
# inlets (simple 1 2 2), so each inlet's faces and the wall edges that seed
# the distance lie on several processors (OpenFOAM's patchPatchDist waves
# across them and gives the undecomposed distance; Vela gathers the patch
# in decomposePar's global numbering; decomposePar writes the inlets'
# profiled values, which OpenFOAM's decomposePar evaluates when the file
# has none), compared with the same case run serially (checked against
# OpenFOAM 13 above). The run was refused before.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_inlet_profile_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_inlet_profile_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_inlet_profile_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationInletProfile"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_INLET_PROFILE_TOL:-1e-10}
END=0.03
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir exponent
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices
(
    (0 0 0) (1 0 0) (1 0.1 0) (0 0.1 0) (0 0 0.1) (1 0 0.1) (1 0.1 0.1) (0 0.1 0.1)
    (1 0.2 0) (0 0.2 0) (1 0.2 0.1) (0 0.2 0.1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (10 4 6) simpleGrading (1 2 3)
    hex (3 2 8 9 7 6 10 11) (10 4 6) simpleGrading (1 0.7 3)
);
boundary
(
    tbl { type patch; faces ((0 4 7 3)); }
    lbl { type patch; faces ((3 7 11 9)); }
    outlet { type patch; faces ((1 2 6 5) (2 8 10 6)); }
    walls { type wall; faces ((0 1 5 4) (9 11 10 8) (0 3 2 1) (3 9 8 2)); }
    top { type symmetryPlane; faces ((4 5 6 7) (7 6 10 11)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.01;
writeControl timeStep; writeInterval 1;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-3;'; } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<EOF
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    tbl { type flowRateInletVelocity; volumetricFlowRate 0.002; profile { type turbulentBL; exponent $2; } }
    lbl { type flowRateInletVelocity; meanVelocity 0.1; profile laminarBL; }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    top { type symmetryPlane; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    "(tbl|lbl|walls)" { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    top { type symmetryPlane; }
}
EOF
    } > "$c/0/p"
}

# The value list of patch $2 in field file $1, one vector per line.
patchValues() {
    python3 - "$1" "$2" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
b = s[s.index("boundaryField"):]
i = re.search(r"\b" + sys.argv[2] + r"\s*\{", b).end()
depth, j = 1, i
while depth:
    depth += {"{": 1, "}": -1}.get(b[j], 0)
    j += 1
p = b[i:j - 1]
m = re.search(r"value\s+(uniform|nonuniform)", p)
rest = p[m.end():]
if m.group(1) == "uniform":
    print(rest[: rest.index(";")].strip().strip("()"))
else:
    body = rest[rest.index("(", rest.index(">")) + 1:]
    for v in re.findall(r"\(([^()]*)\)", body):
        print(v)
PY
}

comparePatch() {  # vela-file ref-file patch
    python3 - "$TOL" <(patchValues "$1" "$3") <(patchValues "$2" "$3") "$3" <<'PY'
import sys
tol = float(sys.argv[1])
a = [[float(x) for x in l.split()] for l in open(sys.argv[2]) if l.strip()]
b = [[float(x) for x in l.split()] for l in open(sys.argv[3]) if l.strip()]
if len(a) != len(b):
    print(f"  {sys.argv[4]}: {len(a)} faces against {len(b)}"); sys.exit(1)
ref = max(abs(x) for v in b for x in v)
d = max(abs(x - y) for u, v in zip(a, b) for x, y in zip(u, v))
ok = d <= tol * ref
print(f"  {sys.argv[4]} face values: max |diff| = {d:.3e} (max |ref| = {ref:.3e}){'' if ok else '  FAILED'}")
sys.exit(0 if ok else 1)
PY
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.14285714285714285
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in U p; do gzip -9 -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in U p; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

check() {  # case-dir
    local ok=0
    comparePatch "$1/$END/U" "$r/U" tbl || ok=1
    comparePatch "$1/$END/U" "$r/U" lbl || ok=1
    python3 "$FIELDS" "$1/$END" "$r" "$TOL" U p || ok=1
    return $ok
}

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
setUp "$WORK/case" 0.14285714285714285
runVela "$WORK/case"
if check "$WORK/case"; then echo "PASS inlet profiles"; else echo "FAIL inlet profiles"; fail=1; fi

setUp "$WORK/control" 0.15
runVela "$WORK/control"
if check "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the profile exponent"; fail=1
else
    echo "PASS must-fail control (exponent 1/7 -> 0.15)"
fi

# foamRun's PIMPLE `flow off` skips the flow; Vela does not for this module,
# so the case must be refused instead of solved.
setUp "$WORK/flowOff" 0.14285714285714285
python3 - "$WORK/flowOff/system/fvSolution" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
m = re.search(r'\n(PIMPLE|SIMPLE)\s*\{', s)
s = s[:m.end()] + '\n    flow off;' + s[m.end():] if m else s + '\nPIMPLE\n{\n    flow off;\n}\n'
open(p, 'w').write(s)
PY
if (cd "$WORK/flowOff" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "FAIL: PIMPLE flow off was not refused"; fail=1
elif grep -q "unsupported \[foundationDialect\].*/flow off in the incompressibleFluid module" "$WORK/flowOff/log.vela"; then
    echo "PASS PIMPLE flow off refused"
else
    tail -5 "$WORK/flowOff/log.vela"; echo "FAIL: no flow-off refusal"; fail=1
fi

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# flatInlets dir [meanVelocity]: the case without profiles, lbl at the
# given mean velocity.
flatInlets() {
    setUp "$1" 0.14285714285714285
    sed -i -e 's/ profile { type turbulentBL; exponent 0.14285714285714285; }/ value uniform (0 0 0);/' \
        -e "s/meanVelocity 0.1; profile laminarBL;/meanVelocity ${2:-0.1}; value uniform (0 0 0);/" "$1/0/U"
    grep -q "meanVelocity ${2:-0.1}; value" "$1/0/U" || { echo "flatInlets: edit failed"; exit 1; }
}
runParallel() {  # dir [simple n]
    { header dictionary decomposeParDict
      echo "numberOfSubdomains 4; method simple; simpleCoeffs { n (${2:-4 1 1}); }"
    } > "$1/system/decomposeParDict"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 timeout 300 $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { echo "decomposed run failed or hung: $1"; tail -5 "$1/log.vela" 2>/dev/null; return 1; }
}
if ! command -v mpirun > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun not found)"
else
    # 4 processors split along x: 3 hold no inlet face but must still join
    # meanVelocity's global area sum (a rank that skipped it hung the run).
    # Compared with the same case run serially.
    flatInlets "$WORK/flat"
    runVela "$WORK/flat"
    flatInlets "$WORK/par4"
    if runParallel "$WORK/par4" && python3 "$FIELDS" "$WORK/par4/$END" "$WORK/flat/$END" "$TOL" U p; then
        echo "PASS decomposed meanVelocity (4 processors, 3 without inlet faces) = serial"
    else
        echo "FAIL decomposed meanVelocity"; fail=1
    fi
    # The profiles with the inlets split over 4 processors (1 2 2): each
    # rank gathers the whole patch and the wall edges, as OpenFOAM's
    # patchPatchDist syncs them. Compared with the serial run.
    setUp "$WORK/prof4" 0.14285714285714285
    # (decomposePar maps the inlet values: they need one)
    sed -i -e 's/ profile { type turbulentBL; exponent 0.14285714285714285; }/& value uniform (0 0 0);/' \
        -e 's/meanVelocity 0.1; profile laminarBL;/& value uniform (0 0 0);/' "$WORK/prof4/0/U"
    [ "$(grep -c 'value uniform (0 0 0)' "$WORK/prof4/0/U")" -ge 2 ] || { echo "prof4: edit failed"; exit 1; }
    # (A given value is what OpenFOAM starts from, so the serial run to
    # compare with gets it too.)
    mkdir -p "$WORK/prof1"
    cp -r "$WORK/prof4/0" "$WORK/prof4/system" "$WORK/prof4/constant" "$WORK/prof1/"
    rm -rf "$WORK/prof1/constant/polyMesh"
    runVela "$WORK/prof1"
    if runParallel "$WORK/prof4" "1 2 2" && python3 "$FIELDS" "$WORK/prof4/$END" "$WORK/prof1/$END" "$TOL" U p; then
        echo "PASS decomposed profiles (inlets split over 4 processors) = serial"
    else
        echo "FAIL decomposed profiles"; fail=1
    fi
    flatInlets "$WORK/par4control" 0.1001
    if runParallel "$WORK/par4control" &&
        ! python3 "$FIELDS" "$WORK/par4control/$END" "$WORK/flat/$END" "$TOL" U p > "$WORK/par4control/compare.log" 2>&1; then
        echo "PASS must-fail control (decomposed, meanVelocity 0.1 -> 0.1001)"
    else
        echo "must-fail control (decomposed) PASSED or did not run"; fail=1
    fi
    # The profiled case as it is (no inlet values: decomposePar writes the
    # profiled values, as OpenFOAM's decomposePar does), against the serial run.
    setUp "$WORK/par4profile" 0.14285714285714285
    if runParallel "$WORK/par4profile" "1 2 2" &&
        python3 "$FIELDS" "$WORK/par4profile/$END" "$WORK/case/$END" "$TOL" U p; then
        echo "PASS decomposed inlet profiles (4 processors across the inlets) = serial"
    else
        echo "FAIL decomposed inlet profiles"; fail=1
    fi
fi

# OpenFOAM 13/14 timeVaryingMappedFixedValue dataDir, sample and fieldTable
# (pitzDailySteadyExperimentalInlet with its U profile moved to
# $FOAM_CASE/myData/0/s1/Uexp; a 0.8-scaled decoy sits in the default
# constant/boundaryData/inlet/0/U), 2 iterations against stored OpenFOAM 13
# results. Must-fail control: without the three entries (the decoy is read).
tvm() {  # name keepEntries
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$REF/tvmPaths/case.tar.gz" -C "$WORK/$1"
    [ "$2" = yes ] || sed -i '/dataDir\|sample s1\|fieldTable Uexp/d' "$WORK/$1/case/0/U"
    (cd "$WORK/$1/case" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        OMP_NUM_THREADS=1 VELA_NATURAL_DIC=1 VELA_SOLVER_SELECTION=exact "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$WORK/$1/case/log.vela"; exit 1; }
}
mkdir -p "$WORK/ref/tvm/2"
for f in U p k epsilon; do gunzip -c "$REF/tvmPaths/$f.gz" > "$WORK/ref/tvm/2/$f"; done
tvm tvmPaths yes
if python3 "$FIELDS" "$WORK/tvmPaths/case/2" "$WORK/ref/tvm/2" 1e-6 U p k epsilon; then
    echo "PASS timeVaryingMappedFixedValue dataDir/sample/fieldTable"
else
    echo "FAIL timeVaryingMappedFixedValue dataDir/sample/fieldTable"; fail=1
fi
tvm tvmDecoy no
if python3 "$FIELDS" "$WORK/tvmDecoy/case/2" "$WORK/ref/tvm/2" 1e-6 U p k epsilon > "$WORK/tvmDecoy/compare.log" 2>&1; then
    echo "must-fail control (no dataDir/sample/fieldTable) PASSED"; fail=1
else
    echo "PASS must-fail control (no dataDir/sample/fieldTable: the decoy profile)"
fi

[ "$fail" = 0 ] && echo "== foundation inlet profile validation: PASS" || { echo "== foundation inlet profile validation: FAIL"; exit 1; }
