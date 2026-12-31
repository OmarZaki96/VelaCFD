#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's graphFunctionObject (SVG graphs of
# function-object results) and of the runTimePostProcessing no-op: the SVG
# files VelaCFD writes must be byte-identical to those OpenFOAM v2412's
# icoFoam wrote for the same case, stored in
# tests/functionObjects/data/graphV2412. OpenFOAM v1912, which CI
# installs, has no graphFunctionObject.
#
# Case (built here): the lid-driven cavity, 20 x 20 cells, 25 time steps of
# 5 ms (24 steps), tight linear solvers (so both codes give the same results to about
# 1e-11 and the same pixels).
# - residuals: solverInfo initial residuals of Ux, Uy and p, logarithmic y
#   axis, written at the write times (0.06 and 0.12).
# - averages: volFieldValue volAverage(U) (a vector: one curve per
#   component), surfaceFieldValue areaAverage(movingWall,p) and the p
#   iterations, with a title, an rgb colour (clipped to 0..255), dashes,
#   logarithmic x axis from 1e-3 (v2412 stops with a floating-point
#   exception for times below 1 without xMin), y limits, no grid, 640 x 480 and writePrecision 8,
#   written every 10 steps.
# - a runTimePostProcessing entry, which must not stop the run (-strict).
# - allFields: solverInfo with a field pattern (".*"): one column group per
#   solved field, in sorted order; the header and the initial residuals
#   (rounded, as OpenFOAM's solver performance dictionary keeps them, to the
#   writePrecision) must match.
# - report: foamReport on a template of the gate's own, with the built-in
#   mesh and time values, dictionaryValue (a file path and a case object,
#   a scalar, a word and a sub-dictionary), fileRegEx (last match after the
#   last section separator, two groups), environmentVariable, userValue,
#   functionObjectValue and a key nothing provides; the reports written at
#   0.06 and 0.12 must be identical to v2412's.
# Must-fail control: the lid velocity changed by 1% must change the graphs.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/functionObjects/graph_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "graph_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: graph_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/graphV2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    cat <<'B'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
B
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir lid-velocity
    local c=$1
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'B'
scale 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));
boundary (
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
B
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'B'
application icoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.12; deltaT 0.005;
writeControl timeStep; writeInterval 12; writeFormat ascii; writePrecision 6;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    solverInfo1 { type solverInfo; libs (utilityFunctionObjects); fields (U p); }
    volAverage1
    {
        type volFieldValue; libs (fieldFunctionObjects);
        regionType all; operation volAverage; fields (U); writeFields false;
    }
    lid
    {
        type surfaceFieldValue; libs (fieldFunctionObjects);
        regionType patch; name movingWall; operation areaAverage; fields (p); writeFields false;
    }
    residuals
    {
        type graphFunctionObject; libs (utilityFunctionObjects);
        functions
        {
            Ux { object solverInfo1; entry Ux_initial; }
            Uy { object solverInfo1; entry Uy_initial; }
            p { object solverInfo1; entry p_initial; }
        }
        logScaleY yes;
        xlabel "Time";
        ylabel "log10(Initial residual)";
        writeControl writeTime;
    }
    averages
    {
        type graphFunctionObject; libs (utilityFunctionObjects);
        functions
        {
            U { object volAverage1; entry volAverage(U); title "mean U"; colour (10 300 -4); dashes (4 2); }
            lidP { object lid; entry areaAverage(movingWall,p); }
            pIters { object solverInfo1; entry p_iters; }
        }
        logScaleX yes;
        xMin 0.001;
        yMin -0.5;
        yMax 30;
        drawGrid no;
        width 640;
        height 480;
        writePrecision 8;
        writeControl timeStep;
        writeInterval 10;
    }
    allFields { type solverInfo; libs (utilityFunctionObjects); fields (".*"); }
    report
    {
        type foamReport; libs (utilityFunctionObjects);
        writeControl writeTime;
        template "<system>/reportTemplate.txt";
        substitutions
        {
            schemes { type dictionaryValue; object fvSchemes; entries { div divSchemes; lap "laplacianSchemes/default"; } }
            solution
            {
                type dictionaryValue; path "<system>/fvSolution";
                entries { pSolver "solvers/p/solver"; pTol "solvers/p/tolerance"; piso PISO; }
            }
            notes
            {
                type fileRegEx; path "notes.txt";
                entries { pair "value (.*) and (.*)"; first "first (.*)"; }
            }
            env { type environmentVariable; entries { greeting VELA_REPORT_GREETING; } }
            user { type userValue; entries { author "gate author"; } }
            results { type functionObjectValue; functionObject lid; entries { lidP "areaAverage(movingWall,p)"; } }
        }
    }
    pictures
    {
        type runTimePostProcessing; libs (runTimePostProcessing);
        output { name image; width 400; height 300; }
        camera { position (0.05 0.05 0.3); focalPoint (0.05 0.05 0); up (0 1 0); parallelProjection yes; }
        colours { background (1 1 1); text (0 0 0); }
        surfaces { lid { type patches; patches (movingWall); renderMode phong; representation surface; } }
        text { }
    }
}
B
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'B'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
B
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'B'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 2000; }
    pFinal { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 2000; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
B
    } > "$c/system/fvSolution"
    { header dictionary transportProperties
      echo "nu 0.01;"
    } > "$c/constant/transportProperties"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);"
      echo "boundaryField { movingWall { type fixedValue; value uniform ($2 0 0); } fixedWalls { type noSlip; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    { header volScalarField p
      echo "dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { \"(movingWall|fixedWalls)\" { type zeroGradient; } frontAndBack { type empty; } }"
    } > "$c/0/p"
    cat > "$c/system/reportTemplate.txt" <<'B'
Report at {{ of_time }} (step {{OF_TIME_INDEX}}, deltaT {{of_time_deltat}}, {{OF_NTIMES}} times)
Processors {{OF_NPROCS}} [{{OF_PROC_ZERO_DIR}}], regions {{OF_NREGIONS}}, clouds {{OF_NCLOUDS}}
Mesh: {{OF_MESH_NCELLS}} cells, {{OF_MESH_NFACES}} faces ({{OF_MESH_NINTERNALFACES}} internal, {{OF_MESH_NBOUNDARYFACES}} boundary), {{OF_MESH_NEDGES}} edges, {{OF_MESH_NPOINTS}} points, {{OF_MESH_NPATCHES}} patches
Bounds {{OF_MESH_BOUNDS_MIN}} to {{OF_MESH_BOUNDS_MAX}}
p solver {{pSolver}} to {{pTol}}; laplacian {{lap}}
{{div}}
{{piso}}
Notes: {{pair}} / {{first}}
Greeting {{greeting}} from {{author}}; lid pressure {{lidP}}; unknown {{noSuchKey}}
B
    cat > "$c/notes.txt" <<'B'
first one
value 1 and 2
Time = a
first two
value 3 and 4
value 5 and 6
Time = b
first three
B
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
}

GRAPHS="residuals/0.06/residuals.svg residuals/0.12/residuals.svg averages/0.05/averages.svg averages/0.1/averages.svg report/0.06/report.txt report/0.12/report.txt"
export VELA_REPORT_GREETING=hello

# The header lines and the *_initial columns of a solverInfo file.
initialColumns() {
    awk -F'\t' 'NR == 1 { print; next }
        NR == 2 { for (i = 1; i <= NF; i++) { n = $i; gsub(/ /, "", n); if (i == 1 || n ~ /_initial$/) keep[i] = 1 } print; next }
        { s = ""; for (i = 1; i <= NF; i++) if (keep[i]) s = s $i "\t"; print s }' "$1"
}

CASE=$WORK/cavity
rm -rf "${CASE:?}"
makeCase "$CASE" 1

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v icoFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    of="$WORK/cavity_v2412"
    rm -rf "${of:?}"
    cp -r "$CASE" "$of"
    (cd "$of" && icoFoam > log.icoFoam 2>&1)
    rm -rf "${REF:?}"
    for g in $GRAPHS; do mkdir -p "$REF/$(dirname "$g")"; cp "$of/postProcessing/$g" "$REF/$g"; done
    initialColumns "$of/postProcessing/allFields/0/solverInfo.dat" > "$REF/allFields.dat"
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

compare() {  # case-dir
    local bad=0
    if [ ! -f "$1/postProcessing/allFields/0/solverInfo.dat" ]; then echo "  allFields solverInfo: missing"; bad=1
    elif initialColumns "$1/postProcessing/allFields/0/solverInfo.dat" | cmp -s - "$REF/allFields.dat"; then echo "  allFields solverInfo: identical"
    else echo "  allFields solverInfo: differs"; initialColumns "$1/postProcessing/allFields/0/solverInfo.dat" | diff "$REF/allFields.dat" - | head -4 | cut -c1-200; bad=1; fi
    for g in $GRAPHS; do
        if [ ! -f "$1/postProcessing/$g" ]; then echo "  $g: missing"; bad=1
        elif cmp -s "$1/postProcessing/$g" "$REF/$g"; then echo "  $g: identical"
        else echo "  $g: differs"; diff "$REF/$g" "$1/postProcessing/$g" | head -4 | cut -c1-200; bad=1; fi
    done
    return $bad
}

fail=0
if (cd "$CASE" && "$BUILD/vela" -strict > log.vela 2>&1); then
    if compare "$CASE"; then echo "graphs: PASS"; else echo "graphs: FAIL"; fail=1; fi
    if grep -q "runTimePostProcessing is not supported: the case runs" "$CASE/log.vela"; then
        echo "runTimePostProcessing notice: PASS"
    else
        echo "runTimePostProcessing notice: FAIL (missing)"; fail=1
    fi
else
    echo "vela failed"; tail -20 "$CASE/log.vela"; fail=1
fi

ctl=$WORK/control
rm -rf "${ctl:?}"
makeCase "$ctl" 1.01
if (cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1); then
    if compare "$ctl" > "$ctl/compare.log"; then
        cat "$ctl/compare.log"; echo "must-fail control (lid velocity x 1.01) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control (lid velocity x 1.01): FAIL as required"
    fi
else
    echo "control: vela failed"; fail=1
fi

if [ $fail = 0 ]; then echo "graphFunctionObject (v2412) validation: PASS"; else echo "graphFunctionObject (v2412) validation: FAIL"; exit 1; fi
