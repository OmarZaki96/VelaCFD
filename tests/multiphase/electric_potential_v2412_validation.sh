#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's electricPotential function object and
# electrostaticDeposition wall condition (electrostatic painting), compared
# with results that OpenFOAM v2412's interFoam computed for the same case,
# stored in tests/multiphase/data/electricPotentialV2412 (17 digits).
# OpenFOAM v1912, which CI installs, has neither.
#
# Case (2-D, 1 x 1 m box, 20 x 20 cells, laminar interFoam, a water layer
# 0.6 m deep under air, fixed time steps of 1 ms, 20 steps): the potential
# electricPotential:V is 100 V on the left wall and electrostaticDeposition
# on the bottom wall, both in the water (the current runs through it), with the phase-weighted conductivity
# (air 1e-10, water 0.14 S/m), relaxation 0.5 and writeDerivedFields. The
# coating thickness h, the film voltage and the wall potential grow every
# step. electricPotential:V, electricPotential:J, electricPotential:rho,
# alpha.water and p_rgh must agree within 1e-8 of their largest reference
# value, and so must every entry the wall writes (h, qCumulative, Vfilm,
# value; the same names in the same order) and electrostaticDeposition:h.
# Must-fail controls: the Coulombic efficiency changed by 1% and the water
# conductivity changed by 1% must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/electric_potential_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "electric_potential_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: electric_potential_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/electricPotentialV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_EPV_TOL:-1e-8}
TEND=0.02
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

makeCase() {
    local c=$1
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'B'
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.05) (1 0 0.05) (1 1 0.05) (0 1 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));
boundary (
    top { type wall; faces ((3 7 6 2)); }
    sheet { type wall; faces ((1 5 4 0)); }
    anode { type wall; faces ((0 4 7 3)); }
    sides { type wall; faces ((2 6 5 1)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
B
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<B
application interFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime $TEND; deltaT 0.001;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
functions
{
    electricPotential
    {
        type electricPotential;
        libs (solverFunctionObjects);
        phases
        {
            alpha.air { epsilonr 1.12940906737; sigma 1e-10; }
            alpha.water { epsilonr 3.38822720212; sigma 0.14; }
        }
        nCorr 1;
        writeDerivedFields true;
    }
}
B
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'B'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(rhoPhi,U) Gauss upwind; div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear; div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; div((electricPotential:epsilonr*-grad(electricPotential:V))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
fluxRequired { default no; p_rgh; pcorr; alpha.water; }
B
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'B'
solvers
{
    "alpha.water.*" { nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 3; solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 3000; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "electricPotential:V" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor no; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { equations { "electricPotential:V" 0.5; } }
B
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'B'
defaultFieldValues (volScalarFieldValue alpha.water 0);
regions (boxToCell { box (0 0 -1) (1 0.6 1); fieldValues (volScalarFieldValue alpha.water 1); });
B
    } > "$c/system/setFieldsDict"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);"
      echo "boundaryField { \"(top|sheet|sides|anode)\" { type noSlip; } frontAndBack { type empty; } }"
    } > "$c/0/U"
    { header volScalarField alpha.water
      echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { \"(top|sheet|sides|anode)\" { type zeroGradient; } frontAndBack { type empty; } }"
    } > "$c/0/alpha.water"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { \"(top|sheet|sides|anode)\" { type fixedFluxPressure; value uniform 0; } frontAndBack { type empty; } }"
    } > "$c/0/p_rgh"
    { header volScalarField electricPotential:V
      cat <<'B'
dimensions [1 2 -3 0 0 -1 0];
internalField uniform 0;
boundaryField
{
    sheet
    {
        type electrostaticDeposition;
        h uniform 0;
        CoulombicEfficiency uniform 2.14e-08;
        resistivity uniform 3.00e+06;
        phases { alpha.air { sigma 1e-10; } alpha.water { sigma 0.14; } }
        jMin 0; qMin 0; Rbody 0.1; Vi 0;
        qCumulative uniform 0;
        value uniform 0;
    }
    anode { type fixedValue; value uniform 100; }
    "(top|sides)" { type zeroGradient; }
    frontAndBack { type empty; }
}
B
    } > "$c/0/electricPotential:V"
    { header dictionary transportProperties
      cat <<'B'
phases (water air);
water { transportModel Newtonian; nu 1e-06; rho 1000; }
air { transportModel Newtonian; nu 1.48e-05; rho 1; }
sigma 0.07;
B
    } > "$c/constant/transportProperties"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary turbulenceProperties
      echo "simulationType laminar;"
    } > "$c/constant/turbulenceProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

FIELDLIST="electricPotential:V electricPotential:J electricPotential:rho alpha.water p_rgh"
# U is left out: the liquid stays at rest (|U| ~ 1e-13 round-off).
CASE=$WORK/deposition
rm -rf "${CASE:?}"
makeCase "$CASE"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v interFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    of="$WORK/deposition_v2412"
    rm -rf "${of:?}"
    cp -r "$CASE" "$of"
    (cd "$of" && interFoam > log.interFoam 2>&1)
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $FIELDLIST electrostaticDeposition:h; do cp "$of/$TEND/$f" "$REF/"; done
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
runVela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
}
compare() {  # label time-dir
    echo "-- $1"
    if python3 "$FIELDS" "$2" "$REF" "$TOL" $FIELDLIST; then echo "$1: PASS"; else echo "$1: FAIL"; return 1; fi
}
# The wall's written state: every entry of the sheet patch in
# electricPotential:V (h, qCumulative, Vfilm, value, ...) and the sheet values
# of electrostaticDeposition:h, entry names and order equal, numbers within
# TOL of the entry's largest reference value.
wallState() {  # time-dir
    python3 - "$REF" "$1" "$TOL" <<'PY'
import re, sys
def entries(path):
    t = open(path).read()
    i = t.index("sheet", t.index("boundaryField"))
    depth, j = 0, t.index("{", i)
    for k in range(j, len(t)):
        depth += {"{": 1, "}": -1}.get(t[k], 0)
        if depth == 0:
            break
    body = t[j + 1:k]
    out = []
    for m in re.finditer(r"(\w+)\s+((?:[^;{}]|\{[^{}]*(?:\{[^{}]*\}[^{}]*)*\})*?);", body):
        nums = [float(x) for x in re.findall(r"[-+]?\d+(?:\.\d*)?(?:[eE][-+]?\d+)?", m.group(2))]
        out.append((m.group(1), nums))
    return out
ok = True
for name in ("electricPotential:V", "electrostaticDeposition:h"):
    a, b = entries(sys.argv[2] + "/" + name), entries(sys.argv[1] + "/" + name)
    if [e[0] for e in a] != [e[0] for e in b]:
        print("  %s sheet entries: vela %s, v2412 %s" % (name, [e[0] for e in a], [e[0] for e in b])); ok = False; continue
    for (key, x), (_, y) in zip(a, b):
        if len(x) != len(y):
            print("  %s sheet %s: %d numbers, v2412 %d" % (name, key, len(x), len(y))); ok = False; continue
        scale = max([abs(v) for v in y] + [1e-300])
        d = max([abs(u - v) for u, v in zip(x, y)] + [0.0])
        bad = d > float(sys.argv[3]) * scale
        print("  %s sheet %s: rel %.2e%s" % (name, key, d / scale, "  FAILED" if bad else ""))
        ok = ok and not bad
sys.exit(0 if ok else 1)
PY
}

if runVela "$CASE"; then
    compare deposition "$CASE/$TEND" || fail=1
    if wallState "$CASE/$TEND"; then echo "written wall state: PASS"; else echo "written wall state: FAIL"; fail=1; fi
else
    fail=1
fi

control() {  # sed-expression file label
    local ctl=$WORK/control
    rm -rf "${ctl:?}"
    mkdir -p "$ctl"
    cp -r "$CASE/constant" "$CASE/system" "$CASE/0" "$ctl/"
    sed -i "$1" "$ctl/$2"
    if cmp -s "$ctl/$2" "$CASE/$2"; then echo "must-fail control ($3): the perturbation did not apply"; fail=1; return; fi
    runVela "$ctl" || { fail=1; return; }
    if compare "control ($3)" "$ctl/$TEND" > "$ctl/compare.log" 2>&1 && wallState "$ctl/$TEND" >> "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control ($3) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control ($3): FAIL as required"
    fi
}
control 's/CoulombicEfficiency uniform 2.14e-08;/CoulombicEfficiency uniform 2.1614e-08;/' "0/electricPotential:V" \
    "Coulombic efficiency x 1.01"
control 's/alpha.water { epsilonr 3.38822720212; sigma 0.14; }/alpha.water { epsilonr 3.38822720212; sigma 0.1414; }/' \
    system/controlDict "water conductivity x 1.01"

if [ $fail = 0 ]; then echo "electricPotential (v2412) validation: PASS"; else echo "electricPotential (v2412) validation: FAIL"; exit 1; fi
