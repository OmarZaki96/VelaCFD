#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# valueAverage and continuityError across a restart, OpenFOAM v2412 form,
# against OpenFOAM v2412. v2412 keeps each field's totalTime (and an exact window's stored
# times and values) in uniform/functionObjects/functionObjectProperties
# (avg { <field> { totalTime 0.025; } }) and the means among the results
# (<sha1 of "results"> { avg { scalar { <field>Mean ...; } } }), and a
# restart continues them (v1912 starts every average again). Non-scalar
# results and an exact window's stored values pass through text at
# writePrecision (6 here), as v2412's primitiveEntry keeps them; scalar
# results do not.
#
# Case (written here): a lid-driven box with an outlet, icoFoam, 10x10 cells, deltaT
# 0.005; volFieldValue volAverage of U and p, averaged by
# valueAverage with no window, an approximate window and an exact window.
# The run stops at 0.025 and restarts from there to 0.05. Checks: the
# averages written by both runs and the valueAverage entries of the state
# dictionary at 0.025 and 0.05 equal OpenFOAM v2412's (stored in
# tests/functionObjects/data/v2412ValueAverageRestart): the same text, the
# numbers within 1e-9 (the flow differs in the last bits; the text rounding
# changes the sixth digit). continuityError (written every second step)
# sums the error at its write times only and keeps the sum in the state
# dictionary (cerr { cumulative ...; }); the restart carries it on. The
# right wall is an outlet with a fixed pressure and p is solved to 1e-5,
# so the global error is not round-off. Must-fail controls: the restart
# with resetOnRestart yes must differ; a restart without the state
# dictionary must change the cumulative continuity error and the
# runTimeControl reports.
#
# runTimeControl (v2412's averageCondition on valueAverageBase): rtc1
# holds an exact and an approximate window condition, which share the
# means (results <field>Mean of the control, as v2412 keeps them); rtc2's
# condition sets trigger 1 at its fifth step, resets (totalTime, iter) and
# runs again from the next step (canRestart), recording active 0 and
# canRestart 1. Their reports in the log and their state (each condition's
# fields and iter, the means, triggerIndex after the other entries) must
# equal v2412's in both runs.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the references.
#
# Usage: tests/functionObjects/v2412_value_average_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_value_average_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_value_average_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412ValueAverageRestart"
VELA="$BUILD/vela"
[ -n "$MAKE_REFERENCE" ] || [ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1 VELA_NATURAL_DIC=1
OBJECTS="avg avgw avge"

header() {  # <class> <object>
    cat <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class $1; object $2; }
EOF
}

makeCase() {  # <dir> [resetOnRestart]
    local c=$1
    rm -rf "${c:?}"
    mkdir -p "$c/system" "$c/constant" "$c/0"
    {
        header dictionary controlDict
        cat <<EOF
application icoFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 0.025;
deltaT 0.005;
writeControl timeStep;
writeInterval 5;
purgeWrite 0;
writeFormat ascii;
writePrecision 6;
writeCompression off;
timeFormat general;
timePrecision 6;
runTimeModifiable false;
functions
{
    vfv
    {
        type volFieldValue; libs (fieldFunctionObjects);
        regionType all; operation volAverage; fields (U p); writeFields false;
    }
    avg
    {
        type valueAverage; libs (fieldFunctionObjects); functionObject vfv;
        fields (volAverage(p) volAverage(U));${2:+ resetOnRestart yes;}
    }
    avgw
    {
        type valueAverage; libs (fieldFunctionObjects); functionObject vfv;
        fields (volAverage(p)); window 0.012; windowType approximate;
    }
    avge
    {
        type valueAverage; libs (fieldFunctionObjects); functionObject vfv;
        fields (volAverage(U) volAverage(p)); window 0.012; windowType exact;
    }
    rtc1
    {
        type runTimeControl; libs (utilityFunctionObjects);
        conditions
        {
            exactP { type average; functionObject vfv; fields (volAverage(p) volAverage(U)); tolerance 1e-9; window 0.012; windowType exact; }
            approxP { type average; functionObject vfv; fields (volAverage(p)); tolerance 1e-9; window 0.012; windowType approximate; nIterStartUp 1; }
        }
        satisfiedAction end;
    }
    rtc2
    {
        type runTimeControl; libs (utilityFunctionObjects);
        conditions
        {
            loose { type average; functionObject vfv; fields (volAverage(p)); tolerance 0.2; nIterStartUp 2; }
        }
        satisfiedAction setTrigger;
        trigger 1;
    }
    cerr
    {
        type continuityError; libs (fieldFunctionObjects);
        writeControl timeStep; writeInterval 2;
    }
}
EOF
    } > "$c/system/controlDict"
    {
        header dictionary blockMeshDict
        cat <<'EOF'
scale 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 10 1) simpleGrading (1 1.5 1) );
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (1 5 4 0)); }
    outlet { type patch; faces ((2 6 5 1)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    {
        header dictionary fvSchemes
        cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    {
        header dictionary fvSolution
        cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-5; relTol 0; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    {
        header dictionary transportProperties
        echo "nu 0.01;"
    } > "$c/constant/transportProperties"
    {
        header volVectorField U
        cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    lid { type fixedValue; value uniform (1 0 0); }
    walls { type noSlip; }
    outlet { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    {
        header volScalarField p
        cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    lid { type zeroGradient; }
    walls { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

restartTo() {  # <dir>: endTime 0.05 from the latest time
    sed -i 's/^endTime .*/endTime 0.05;/; s/^startFrom .*/startFrom latestTime;/' "$1/system/controlDict"
}

# The valueAverage entries of a state dictionary: each object's own
# dictionary, then its part of the results.
stateOf() {  # <properties file>
    for o in $OBJECTS cerr rtc1 rtc2; do sed -n "/^$o\$/,/^}/p" "$1"; done
    for o in $OBJECTS cerr rtc1 rtc2; do sed -n "/^    $o\$/,/^    }/p" "$1"; done
    grep '^triggerIndex' "$1"
    # (the order of the top-level entries)
    grep -E '^[A-Za-z0-9]' "$1" | grep -v '^FoamFile' | tr '\n' ' '
    echo
}
# The runTimeControl reports of a log (without VelaCFD's own lines).
controlsOf() {  # <log>
    awk '/^runTimeControl rtc. output/{p=1}
         /^(Time =|volFieldValue|continuityError|Courant|DIC|DILU|time step|ExecutionTime|End|-->|Timing)/{p=0} p' "$1"
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    c=$WORK/of
    makeCase "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && icoFoam > log.icoFoam1 2>&1)
    restartTo "$c"
    (cd "$c" && icoFoam > log.icoFoam 2>&1)
    for o in $OBJECTS; do
        cp "$c/postProcessing/$o/0/regionFunctionObject.dat" "$REF/$o.0.dat"
        cp "$c/postProcessing/$o/0.025/regionFunctionObject.dat" "$REF/$o.0.025.dat"
    done
    cp "$c/postProcessing/cerr/0/continuityError.dat" "$REF/cerr.0.dat"
    controlsOf "$c/log.icoFoam1" > "$REF/controls.0"
    controlsOf "$c/log.icoFoam" > "$REF/controls.0.025"
    cp "$c/postProcessing/cerr/0.025/continuityError.dat" "$REF/cerr.0.025.dat"
    stateOf "$c/0.025/uniform/functionObjects/functionObjectProperties" > "$REF/state.0.025"
    stateOf "$c/0.05/uniform/functionObjects/functionObjectProperties" > "$REF/state.0.05"
    echo "references written to $REF"
    exit 0
fi

run() {  # <dir> [reset|nostate]
    makeCase "$1" "$([ "${2:-}" = reset ] && echo yes)"
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela1 2>&1) ||
        { echo "vela failed ($1, first run)"; tail -20 "$1/log.vela1"; exit 1; }
    [ "${2:-}" != nostate ] || rm "$1/0.025/uniform/functionObjects/functionObjectProperties"
    restartTo "$1"
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { echo "vela failed ($1, restart)"; tail -20 "$1/log.vela"; exit 1; }
}
# same <label> <file> <reference>: the same text with every number within
# TOL relative (an absolute 1e-12 floor: velocity components that are
# round-off). The flow itself differs from OpenFOAM's in the last bits.
close() {  # <file> <reference>
    python3 - "$1" "$2" <<'PY'
import re, sys
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
a, b = (open(f).read() for f in sys.argv[1:3])
if num.sub("#", a) != num.sub("#", b):
    print("  layout differs")
    sys.exit(1)
bad = [(x, y) for x, y in zip(num.findall(a), num.findall(b))
       if abs(float(x) - float(y)) > 1e-9 * max(abs(float(x)), abs(float(y))) + 1e-15]
for x, y in bad[:5]:
    print(f"  {x} vs {y}")
sys.exit(1 if bad else 0)
PY
}
same() {
    if close "$2" "$3"; then
        echo "PASS $1"
    else
        echo "FAIL $1"
        fail=1
    fi
}

fail=0
c=$WORK/vela
run "$c"
for o in $OBJECTS; do
    same "$o averages, first run" "$c/postProcessing/$o/0/regionFunctionObject.dat" "$REF/$o.0.dat"
    same "$o averages, restart" "$c/postProcessing/$o/0.025/regionFunctionObject.dat" "$REF/$o.0.025.dat"
done
same "continuityError, first run" "$c/postProcessing/cerr/0/continuityError.dat" "$REF/cerr.0.dat"
same "continuityError, restart" "$c/postProcessing/cerr/0.025/continuityError.dat" "$REF/cerr.0.025.dat"
controlsOf "$c/log.vela1" > "$c/controls.0"
controlsOf "$c/log.vela" > "$c/controls.0.025"
same "runTimeControl reports, first run" "$c/controls.0" "$REF/controls.0"
same "runTimeControl reports, restart" "$c/controls.0.025" "$REF/controls.0.025"
for t in 0.025 0.05; do
    stateOf "$c/$t/uniform/functionObjects/functionObjectProperties" > "$c/state.$t"
    same "state at $t" "$c/state.$t" "$REF/state.$t"
done

ctl=$WORK/resetOnRestart
run "$ctl" reset
if close "$ctl/postProcessing/avg/0.025/regionFunctionObject.dat" "$REF/avg.0.025.dat" > /dev/null; then
    echo "must-fail control PASSED: resetOnRestart yes matches the continued averages"
    fail=1
else
    echo "PASS must-fail control (resetOnRestart yes)"
fi
ctl=$WORK/noState
run "$ctl" nostate
if close "$ctl/postProcessing/cerr/0.025/continuityError.dat" "$REF/cerr.0.025.dat" > /dev/null; then
    echo "must-fail control PASSED: continuityError without the state matches the continued cumulative error"
    fail=1
else
    echo "PASS must-fail control (continuityError without the state dictionary)"
fi
controlsOf "$ctl/log.vela" > "$ctl/controls.0.025"
if close "$ctl/controls.0.025" "$REF/controls.0.025" > /dev/null; then
    echo "must-fail control PASSED: runTimeControl without the state matches the continued averages"
    fail=1
else
    echo "PASS must-fail control (runTimeControl without the state dictionary)"
fi
[ $fail -eq 0 ] && echo "v2412 valueAverage restart: matches OpenFOAM v2412" || { echo "v2412 valueAverage restart: FAILED"; exit 1; }
