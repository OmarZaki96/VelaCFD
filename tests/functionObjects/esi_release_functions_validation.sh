#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the function-object rules of the ESI releases between
# v1912 and v2412. A case from such a release gets each v2412 rule from the
# release that introduced it (io::esiSince). The case is the laminar pisoFoam cavity
# (20x20), run for 4 steps with these function objects:
#  - momentum with writeMomentum: the momentum field is written from
#    v2112 (v2006 to v2106 write only momentum.dat).
#  - norm (Lp, and composite with a divisor that changes in time; v2206
#    on): the field takes the name of its expression.
#  - Curle at observer points: v2412's form (observer<i>.dat) from v2006.
#  - fieldAverage with an exact window: its state keeps windowTimes and
#    windowFieldNames in every release (OpenFOAM's restart needs them).
#  - runTimeControl setting a trigger after 0.005 s: v1912's state
#    (active 0) to v2112, v2412's from v2206 (canRestart, the condition
#    counting again); triggerIndex after the entries there when it was set.
#  - ensightWrite (ascii): the geometry file names the release that wrote it.
#  - wallShearStress with writeFields no: the field is written all the
#    same before v2306, which brought writeFields.
#  - forces on movingWall (rho rhoInf): force.dat and moment.dat in the
#    v2412 layout from v2206.
#  - sets (raw, p and U on one line): one file per field before v2206,
#    one combined file from v2206.
# Each run is compared with the postProcessing tree and the written fields
# of that release's OpenFOAM (stored in data/esiReleaseFunctions/<rel>.tar.gz),
# to 1e-9 of each file's largest number. Must-fail controls: the case with
# a v2212 banner against v2106's output, and with a v2106 banner against
# v2212's, must FAIL (v2012 and v2106 write the same here). A v2106 sets entry without
# interpolationScheme must be refused (it is required before v2206).
#
# MAKE_REFERENCE=<rel>: run inside that release's OpenFOAM environment
# (pisoFoam and blockMesh on PATH) and store data/esiReleaseFunctions/<rel>.tar.gz.
#
# Usage: tests/functionObjects/esi_release_functions_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_functions_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: esi_release_functions_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/esiReleaseFunctions"
TOL=1e-9

banner() {  # file release
    printf '/*--------------------------------*- C++ -*----------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Version:  v%s                                 |\n' "$2"
    printf '\\*---------------------------------------------------------------------------*/\n'
}

header() {  # class object
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

setUp() {  # dir release [noInterp]
    local c=$1 r=$2 interp="interpolationScheme cellPoint;"
    [ -n "$3" ] && interp=""
    # norm (from v2206) names its field after its expression.
    local norm=""
    [ "$r" -ge 2206 ] && norm="n1 { type norm; libs (fieldFunctionObjects); field U; norm Lp; p 3; } n2 { type norm; libs (fieldFunctionObjects); field p; norm composite; divisor table ((0 1) (0.01 3)); }"
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner x "$r"; header dictionary blockMeshDict; cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { banner x "$r"; header dictionary controlDict; cat <<EOF
application pisoFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.02; deltaT 0.005;
writeControl timeStep; writeInterval 4; purgeWrite 0;
writeFormat ascii; writePrecision 12; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
functions
{
    mom1 { type momentum; libs (fieldFunctionObjects); writeMomentum yes; writeVelocity yes; }
    f1 { type forces; libs (forces); patches (movingWall); rho rhoInf; rhoInf 1; CofR (0 0 0); }
    wss1 { type wallShearStress; libs (fieldFunctionObjects); patches (movingWall); writeFields no; }
    $norm
    ens1 { type ensightWrite; libs (utilityFunctionObjects); fields (p); format ascii; writeControl writeTime; }
    curle1 { type Curle; libs (fieldFunctionObjects); patches (movingWall); c0 340; input point; output point; observerPositions ((0.05 0.2 0.005) (0.2 0.05 0.005)); }
    rtc1 { type runTimeControl; libs (utilityFunctionObjects); conditions { c1 { type maxDuration; duration 0.005; } } satisfiedAction setTrigger; trigger 1; }
    faW { type fieldAverage; libs (fieldFunctionObjects); writeControl writeTime; fields ( p { mean on; prime2Mean off; base iteration; window 2; windowType exact; allowRestart no; } ); }
    si1 { type surfaceInterpolate; libs (fieldFunctionObjects); fields ((U Uf)); }
    log1 { type log; libs (fieldFunctionObjects); field p; checkDimensions false; scale 0.123456789; offset 2.5; }
    pow1 { type pow; libs (fieldFunctionObjects); field p; n 3; checkDimensions false; scale 1e7; offset -3e-5; }
    surfB { type surfaces; libs (sampling); surfaceFormat boundaryData; fields (p); interpolationScheme cellPoint; surfaces ( wallB { type patch; patches (movingWall); interpolate false; } ); }
    str1 { type streamLine; libs (fieldFunctionObjects); setFormat raw; U U; fields (p U); lifeTime 200; nSubCycle 3; cloud particleTracks; trackForward true; writeControl writeTime; seedSampleSet { type uniform; axis y; start (0.0512 0.0213 0.0051); end (0.0512 0.0813 0.0051); nPoints 3; } }
    surfE { type surfaces; libs (sampling); surfaceFormat ensight; formatOptions { ensight { format ascii; } } fields (p U); interpolationScheme cellPoint; surfaces ( wallE { type patch; patches (movingWall); interpolate false; } ); }
    surfR { type surfaces; libs (sampling); surfaceFormat raw; fields (p U); interpolationScheme cellPoint; surfaces ( zc { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0 0 0.005); normal (0 0 1); } interpolate false; } ); }
    sets1
    {
        type sets; libs (sampling); $interp setFormat raw; fields (p U);
        writeControl writeTime;
        sets ( lineA { type uniform; axis x; start (0.005 0.05 0.005); end (0.095 0.05 0.005); nPoints 7; } );
    }
}
EOF
    } > "$c/system/controlDict"
    { banner x "$r"; header dictionary fvSchemes; cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    { banner x "$r"; header dictionary fvSolution; cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; }
    pFinal { $p; }
    U { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; }
}
PISO { nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { banner x "$r"; header dictionary transportProperties; echo 'transportModel Newtonian; nu 0.01;'; } > "$c/constant/transportProperties"
    { banner x "$r"; header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { banner x "$r"; header volVectorField U; cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    movingWall { type fixedValue; value uniform (1 0 0); }
    fixedWalls { type noSlip; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/U"
    { banner x "$r"; header volScalarField p; cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    movingWall { type zeroGradient; }
    fixedWalls { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

# The compared output: postProcessing and the written time.
keep() {  # case out
    rm -rf "$2"; mkdir -p "$2"
    cp -r "$1/postProcessing" "$2/"
    # The function objects' state (OpenFOAM's restart reads it), without the
    # results dictionary ("results", later the sha1 of it) and the sets' and surfaces'
    # file names, which Vela does not keep.
    python3 - "$1/0.02/uniform/functionObjects/functionObjectProperties" "$2/state" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
s = s[s.index('}', s.index('FoamFile')) + 1:]
s = re.sub(r'\n(results|cdf7e925f5746741c316f5fbcf39ad0dfca90775|sets1|surfR|surfB|surfE|str1)\n\{\n.*?\n\}\n', '\n', s, flags=re.S)
open(sys.argv[2], 'w').write(s)
PY
    # (ensightWrite names its .case file after the case directory)
    for f in "$2"/postProcessing/*/*.case; do if [ -f "$f" ]; then mv "$f" "$(dirname "$f")/case.case"; fi; done
    mkdir -p "$2/0.02"
    for f in "$1"/0.02/*; do if [ -f "$f" ]; then cp "$f" "$2/0.02/"; fi; done
}

# setFlow vortex2D (-postProcess at time 0) on the same mesh with
# zeroGradient U walls: phi from the stream function at the points before
# v2106, U.Sf at the face centres from v2106 (origin z 0.25, so that the
# 2-D field is not ~0 across the thin mesh).
setUpFlow() {  # dir release
    setUp "$1" "$2"
    python3 - "$1/system/controlDict" "$1/0/U" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read(); i = s.index('functions')
s = s[:i] + 'functions\n{\n    sf { type setFlow; libs (fieldFunctionObjects); mode vortex2D; scale 1.5; origin (0.03 0 0.25); refDir (1 0 0); axis (0 0 1); }\n}\n'
open(p, 'w').write(s)
p = sys.argv[2]; s = open(p).read()
s = s.replace('movingWall { type fixedValue; value uniform (1 0 0); }', 'movingWall { type zeroGradient; }')
s = re.sub(r'fixedWalls \{ type [^}]*\}', 'fixedWalls { type zeroGradient; }', s)
open(p, 'w').write(s)
PY
}
if [ "${MAKE_REFERENCE#setFlow}" != "$MAKE_REFERENCE" ]; then
    r=${MAKE_REFERENCE#setFlow}
    setUpFlow "$WORK/refFlow$r" "$r"
    (cd "$WORK/refFlow$r" && blockMesh > log.blockMesh 2>&1 && pisoFoam -postProcess -time 0 > log.postProcess 2>&1) ||
        { tail -n 20 "$WORK/refFlow$r"/log.*; echo "OpenFOAM v$r failed"; exit 1; }
    mkdir -p "$DATA"
    gzip -9 -n -c "$WORK/refFlow$r/0/phi" > "$DATA/setFlow$r.phi.gz"
    echo "stored $DATA/setFlow$r.phi.gz"
    exit 0
fi
if [ -n "$MAKE_REFERENCE" ]; then
    r=$MAKE_REFERENCE
    setUp "$WORK/ref$r" "$r"
    (cd "$WORK/ref$r" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
        { tail -n 20 "$WORK/ref$r"/log.*; echo "OpenFOAM v$r failed"; exit 1; }
    keep "$WORK/ref$r" "$WORK/keep$r"
    mkdir -p "$DATA"
    tar -C "$WORK/keep$r" --sort=name --owner=0 --group=0 --numeric-owner --mtime='2000-01-01' -cf - . |
        gzip -9 -n > "$DATA/$r.tar.gz"
    echo "stored $DATA/$r.tar.gz"
    exit 0
fi

fail=0
# run <name> <release of the banner>: Vela on the case written with that banner
run() {
    local c="$WORK/$1"
    setUp "$c" "$2" "$3"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        OMP_NUM_THREADS=1 "$BUILD/vela" > log.vela 2>&1)
}
# judge <name> <reference release> <expect pass|fail>
judge() {
    local c="$WORK/$1" ref="$WORK/ref$2"
    rm -rf "$ref"; mkdir -p "$ref"; tar -C "$ref" -xzf "$DATA/$2.tar.gz"
    keep "$c" "$c/keep"
    # (OpenFOAM v2012 and v2106 builds share Debian v1912's temporary
    # aliasing defect in wallShearStress's values: its file and field are
    # checked there for presence and shape only.)
    local shape=""
    case "$2" in 2012 | 2106) shape='wallShearStress' ;; esac
    # (The tree compare skips comments: the raw surface headers, whose
    # spacing changed in v2106, are compared as text.)
    local hdr=1 f
    : > "$c/compare.log"
    for f in "$ref"/postProcessing/surfR/*/*.raw; do
        [ -f "$f" ] || continue
        cmp -s <(head -n 2 "$f") <(head -n 2 "$c/keep/postProcessing/surfR/${f#"$ref"/postProcessing/surfR/}") ||
            { echo "  raw header differs: ${f##*/}" >> "$c/compare.log"; hdr=0; }
    done
    # (boundaryData files carry a FoamFile header from v2006.)
    for f in "$ref"/postProcessing/surfB/wallB/points "$ref"/postProcessing/surfB/wallB/*/p; do
        [ -f "$f" ] || continue
        local g="$c/keep/postProcessing/surfB/${f#"$ref"/postProcessing/surfB/}"
        [ "$(grep -c '^FoamFile' "$f")" = "$(grep -c '^FoamFile' "$g" 2>/dev/null)" ] ||
            { echo "  boundaryData header differs: ${f#"$ref"/}" >> "$c/compare.log"; hdr=0; }
    done
    # (Streamline raw files: one <field>_track0.raw per field with a
    # two-line header from v2206; samples at one position kept once from v2212.)
    for f in "$ref"/postProcessing/sets/str1/*/*_track0.raw; do
        [ -f "$f" ] || continue
        cmp -s <(head -n 2 "$f") <(head -n 2 "$c/keep/postProcessing/sets/str1/${f#"$ref"/postProcessing/sets/str1/}" 2>/dev/null) ||
            { echo "  streamline header differs: ${f#"$ref"/}" >> "$c/compare.log"; hdr=0; }
    done
    # (The ensight state file: its comment changed in v2206 and its types are
    # quoted from v2406; the geometry names the release.)
    for f in "$ref"/postProcessing/surfE/wallE/fieldsDict "$ref"/postProcessing/surfE/wallE/data/*/geometry; do
        [ -f "$f" ] || continue
        cmp -s "$f" "$c/keep/postProcessing/surfE/${f#"$ref"/postProcessing/surfE/}" ||
            { echo "  ensight text differs: ${f#"$ref"/}" >> "$c/compare.log"; hdr=0; }
    done
    if [ $hdr = 1 ] && SHAPE_ONLY="$shape" python3 "$HERE/compare_release_tree.py" "$c/keep" "$ref" "$TOL" >> "$c/compare.log" 2>&1; then
        if [ "$3" = pass ]; then echo "PASS $1 = OpenFOAM v$2"; else
            cat "$c/compare.log"; echo "FAIL must-fail control $1 matched OpenFOAM v$2"; fail=1; fi
    else
        if [ "$3" = pass ]; then cat "$c/compare.log"; echo "FAIL $1 against OpenFOAM v$2"; fail=1; else
            echo "PASS must-fail control $1 differs from OpenFOAM v$2 ($(tail -n 1 "$c/compare.log"))"; fi
    fi
}

for r in 2012 2106 2212; do
    run "v$r" "$r" || { tail -n 20 "$WORK/v$r"/log.*; echo "FAIL Vela run v$r"; exit 1; }
    judge "v$r" "$r" pass
done
run control2106 2212 || { tail -n 20 "$WORK/control2106"/log.*; exit 1; }
judge control2106 2106 fail
run control2212 2106 || { tail -n 20 "$WORK/control2212"/log.*; exit 1; }
judge control2212 2212 fail

# v2106 sets without interpolationScheme: OpenFOAM v2106 stops; so must Vela.
if run noInterp2106 2106 noInterp; then
    echo "FAIL v2106 sets without interpolationScheme ran"; fail=1
elif grep -q "interpolationScheme" "$WORK/noInterp2106/log.vela"; then
    echo "PASS v2106 sets without interpolationScheme refused"
else
    tail -n 5 "$WORK/noInterp2106/log.vela"; echo "FAIL v2106 sets without interpolationScheme: unclear stop"; fail=1
fi

# setFlow vortex2D: each banner against both stored releases (v2012: the
# stream-function form, v2106: U.Sf); the other release must differ.
for r in 2012 2106; do
    c="$WORK/flow$r"
    setUpFlow "$c" "$r"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -postProcess -time 0 > log.vela 2>&1) ||
        { tail -n 20 "$c"/log.*; echo "FAIL Vela setFlow v$r"; exit 1; }
    for ref in 2012 2106; do
        mkdir -p "$c/ref$ref"; gunzip -c "$DATA/setFlow$ref.phi.gz" > "$c/ref$ref/phi"
        if python3 "$HERE/../solvers/compare_fields.py" "$c/0" "$c/ref$ref" 1e-10 phi > "$c/cmp$ref.log" 2>&1; then same=1; else same=0; fi
        if [ "$ref" = "$r" ] && [ $same = 1 ]; then echo "PASS setFlow vortex2D v$r = OpenFOAM v$ref"
        elif [ "$ref" != "$r" ] && [ $same = 0 ]; then echo "PASS must-fail control setFlow v$r differs from OpenFOAM v$ref"
        else cat "$c/cmp$ref.log"; echo "FAIL setFlow vortex2D v$r against OpenFOAM v$ref"; fail=1; fi
    done
done

[ "$fail" = 0 ] && echo "== ESI release function-object rules validation: PASS" ||
    { echo "== ESI release function-object rules validation: FAIL"; exit 1; }
