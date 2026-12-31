#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's buoyant transient `solver fluid` (p_rgh,
# heRhoThermo perfect gas, enthalpy h) against stored OpenFOAM 13 results:
# a coarse fluid/hotRoom (closed 10 x 5 x 10 m room, 10 x 5 x 10 cells, a
# 600 K heater block of 4 cells on the floor, fixedFluxPressure walls,
# kEpsilon with wall functions, constant/pRef), 10 steps of 2 s with the
# tutorial's schemes and tight linear solvers. This checks OpenFOAM 13's
# buoyant pressure corrector (interpolate(rho)*flux(HbyA), the stored and
# relaxed net force, no pressure reference for a compressible gas, the p and
# rho update after each corrector), dpdt starting at zero (p's old time is
# created by the first fvc::ddt(p)) and alphat predicted at the start of
# the time step. Vela and OpenFOAM 13 agree to about 1e-11; tolerance 1e-8.
# Must-fail control: kEpsilon C1 1.44 -> 1.45.
#
# Case "external": the same room with OpenFOAM 13's externalTemperature on
# a single-region fluid: the ceiling loses heat through a layer to Ta by a
# relaxed coefficient h, the side walls by a power Q and radiation
# (emissivity) to Ta; the coefficients come from the fluid's kappaEff
# before each energy equation. Must-fail control: ceiling h 5 -> 5.5.
#
# Case "coupled": the ceiling is OpenFOAM 13's externalCoupledTemperature
# with its own file exchange (commsDir, file data, initByExternal) with
# tests/cht/external_slave.py, which answers "T+10 -50 0.5" per face from
# comms/data.out before each energy equation. Must-fail control: the
# external program's first values 300 -> 301.
#
# Case "boussinesq": the room with OpenFOAM 13's Boussinesq equation of
# state (rho0 1.2, beta 3e-4; pRefCell for the incompressible thermo),
# whose enthalpy depends on p (p/rho). OpenFOAM 13's gradientEnergy and
# mixedEnergy walls take the face cells' energy at the cells' own pressure
# (BasicThermo::he(T, cells)), so the zeroGradient side walls add
# deltaCoeffs*(h(pw, Tw) - h(pc, Tw)) to the energy gradient; with the
# wall pressure in both terms Vela was 1.4e-6 off in T. Must-fail control:
# Cp 1000 -> 1010.
#
# Case "relax": the room with 3 PIMPLE outer correctors and field
# relaxation (rho 0.8, p 0.7; equations 0.7). OpenFOAM 13 relaxes rho after
# taking it from the thermo at the start of every corrector, transient too,
# and relaxes the thermodynamic p (not p_rgh) after the correction, against
# the values at the start of the outer iteration; Vela relaxed rho only in
# steady runs and never p (5e-2 off in p_rgh at the second step). Must-fail
# control: the same case without the p factor.
#
# The case also runs wallHeatFlux and a later sets function object that
# samples p and wallHeatFlux on lineFace sets (OpenFOAM 13 stores the
# wallHeatFlux field, so the sample finds it); the .xy files are compared.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_buoyant_fluid_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_buoyant_fluid_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_buoyant_fluid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationBuoyantFluid"
FIELDS="$HERE/../solvers/compare_fields.py"
SLAVE="$HERE/../cht/external_slave.py"
TOL=${VELA_BUOYANT_FLUID_TOL:-1e-8}
END=20
NAMES="U p_rgh p T@300 phi k epsilon nut alphat"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal floor ceiling walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    floor { %s }\n    ceiling { %s }\n    fixedWalls { %s }\n}\n' "$5" "$6" "$7"
    } > "$1"
}

heaterT() {  # 10 x 5 x 10 cells (x fastest), the heater cells at 600 K
    printf 'nonuniform List<scalar> 500\n(\n'
    for k in 0 1 2 3 4 5 6 7 8 9; do
        for j in 0 1 2 3 4; do
            for i in 0 1 2 3 4 5 6 7 8 9; do
                if [ "$j" = 0 ] && { [ "$i" = 4 ] || [ "$i" = 5 ]; } && { [ "$k" = 4 ] || [ "$k" = 5 ]; }; then
                    echo 600
                else
                    echo 300
                fi
            done
        done
    done
    printf ')\n'
}

setUp() {  # dir C1 [external ceiling h | coupled | boussinesq [Cp] | relax "<fields>"]
    local c=$1 hExt=${3:-} cp=1000 eos="equationOfState perfectGas;" eosCoeffs=""
    [ "$hExt" = boussinesq ] && cp=${4:-1000}
    if [ "$hExt" = boussinesq ]; then
        eos="equationOfState Boussinesq;"
        eosCoeffs="equationOfState { rho0 1.2; T0 300; beta 3e-4; }"
    fi
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
vertices ( (0 0 0) (10 0 0) (10 5 0) (0 5 0) (0 0 10) (10 0 10) (10 5 10) (0 5 10) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 5 10) simpleGrading (1 1 1) );
boundary
(
    floor { type wall; faces ((1 5 4 0)); }
    ceiling { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (0 3 2 1) (4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 2;
writeControl timeStep; writeInterval 10; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
functions
{
    wallHeatFlux { type wallHeatFlux; libs ("libfieldFunctionObjects.so"); executeControl writeTime; writeControl writeTime; }
    sample
    {
        type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cellPointFace;
        setFormat raw; fields (p wallHeatFlux);
        sets
        {
            floorLine { type lineFace; axis x; start (0.01 0 5.5); end (9.99 0 5.5); }
            wallLine { type lineFace; axis y; start (0 0.01 5.5); end (10 4.99 5.5); }
        }
    }
}
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss upwind; div(phi,h) Gauss upwind; div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind; div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "rho.*" { solver diagonal; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|h|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF2
    } > "$c/system/fvSolution"
    # Boussinesq is incompressible: OpenFOAM 13 needs a pressure reference.
    [ "$hExt" = boussinesq ] && sed -i 's/nNonOrthogonalCorrectors 0;/& pRefCell 0; pRefValue 1e5;/' "$c/system/fvSolution"
    if [ "$hExt" = relax ]; then
        sed -i 's/nOuterCorrectors 1;/nOuterCorrectors 3;/' "$c/system/fvSolution"
        printf 'relaxationFactors { fields { %s } equations { ".*" 0.7; } }\n' "$4" >> "$c/system/fvSolution"
    fi
    { header dictionary physicalProperties
      cat <<EOF2
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    $eos specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    $eosCoeffs
    thermodynamics { Cp $cp; hf 0; }
    transport { mu 1.8e-05; Pr 0.7; }
}
EOF2
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; printCoeffs off; kEpsilonCoeffs { C1 %s; } }\n' "$2"
    } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    { header uniformDimensionedScalarField pRef; printf 'dimensions [1 -1 -2 0 0 0 0];\nvalue 1e5;\n'; } \
        > "$c/constant/pRef"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type noSlip;' 'type noSlip;' 'type noSlip;'
    if [ "$hExt" = coupled ]; then
        field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' "$(heaterT)" 'type fixedValue; value uniform 300;' \
            'type externalCoupledTemperature; commsDir "${FOAM_CASE}/comms"; file "data"; initByExternal yes; log true; value uniform 300;' \
            'type zeroGradient;'
    elif [ -n "$hExt" ] && [ "$hExt" != boussinesq ] && [ "$hExt" != relax ]; then
        field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' "$(heaterT)" 'type fixedValue; value uniform 300;' \
            "type externalTemperature; Ta constant 280; h uniform $hExt; thicknessLayers (0.1); kappaLayers (0.5); relaxation 0.8; value uniform 300;" \
            'type externalTemperature; Ta constant 290; Q constant -500; emissivity 0.5; value uniform 300;'
    else
        field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' "$(heaterT)" 'type fixedValue; value uniform 300;' \
            'type fixedValue; value uniform 300;' 'type zeroGradient;'
    fi
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1e5' 'type calculated; value uniform 1e5;' \
        'type calculated; value uniform 1e5;' 'type calculated; value uniform 1e5;'
    local ffp='type fixedFluxPressure; value uniform 0;'
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' "$ffp" "$ffp" "$ffp"
    local kw='type kqRWallFunction; value uniform 0.1;' ew='type epsilonWallFunction; value uniform 0.01;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.1' "$kw" "$kw" "$kw"
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.01' "$ew" "$ew" "$ew"
    local nw='type nutkWallFunction; value uniform 0;' aw='type compressible::alphatWallFunction; value uniform 0;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' "$nw" "$nw" "$nw"
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0' "$aw" "$aw" "$aw"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 1.44
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/ref/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    mkdir -p "$REF/external"
    setUp "$WORK/refExt" 1.44 5
    (cd "$WORK/refExt" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/refExt/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/refExt/$END/$f" > "$REF/external/$f.gz"; done
    mkdir -p "$REF/coupled"
    setUp "$WORK/refCpl" 1.44 coupled
    (cd "$WORK/refCpl" && blockMesh > log.blockMesh 2>&1) || { tail -20 "$WORK"/refCpl/log.*; exit 1; }
    python3 "$SLAVE" "$WORK/refCpl" data "" 100:externalCoupledTemperature 300 > "$WORK/refCpl/log.slave" 2>&1 &
    spid=$!
    (cd "$WORK/refCpl" && foamRun > log.foamRun 2>&1) || { tail -20 "$WORK"/refCpl/log.*; exit 1; }
    kill "$spid" 2>/dev/null || true; wait "$spid" 2>/dev/null || true
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/refCpl/$END/$f" > "$REF/coupled/$f.gz"; done
    mkdir -p "$REF/boussinesq"
    setUp "$WORK/refBq" 1.44 boussinesq
    (cd "$WORK/refBq" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/refBq/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/refBq/$END/$f" > "$REF/boussinesq/$f.gz"; done
    mkdir -p "$REF/relax"
    setUp "$WORK/refRx" 1.44 relax "rho 0.8; p 0.7;"
    (cd "$WORK/refRx" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/refRx/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/refRx/$END/$f" > "$REF/relax/$f.gz"; done
    mkdir -p "$REF/boussinesqRestart"
    setUp "$WORK/refBqR" 1.44 boussinesq
    sed -i "s/endTime $END;/endTime $((END / 2));/; s/writeInterval 10;/writeInterval 5;/" "$WORK/refBqR/system/controlDict"
    (cd "$WORK/refBqR" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
        { tail -20 "$WORK"/refBqR/log.*; echo "OpenFOAM failed"; exit 1; }
    sed -i "s/startFrom startTime;/startFrom latestTime;/; s/endTime $((END / 2));/endTime $END;/" "$WORK/refBqR/system/controlDict"
    (cd "$WORK/refBqR" && foamRun > log.foamRun2 2>&1) || { tail -20 "$WORK"/refBqR/log.*; echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do f=${f%@*}; gzip -9 -n -c "$WORK/refBqR/$END/$f" > "$REF/boussinesqRestart/$f.gz"; done
    gzip -9 -n -c "$WORK/ref/constant/polyMesh/points" > "$REF/points.gz"
    mkdir -p "$REF/sample"
    for s in floorLine wallLine; do cp "$WORK/ref/postProcessing/sample/$END/$s.xy" "$REF/sample/"; done
    cp "$WORK/ref/postProcessing/wallHeatFlux/0/wallHeatFlux.dat" "$REF/sample/"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/$f.gz" > "$r/$f"; done
fail=0
setUp "$WORK/case" 1.44
runVela "$WORK/case"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" $NAMES; then
    echo "PASS hot room (buoyant fluid)"
else
    echo "FAIL hot room (buoyant fluid)"; fail=1
fi
for s in floorLine wallLine; do
    if python3 - "$WORK/case/postProcessing/sample/$END/$s.xy" "$REF/sample/$s.xy" "$TOL" <<'EOF2'
import sys
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if l.strip() and not l.startswith('#')]
def head(p):
    return [l for l in open(p) if l.startswith('#')]
a, b, tol = rows(sys.argv[1]), rows(sys.argv[2]), float(sys.argv[3])
assert head(sys.argv[1]) == head(sys.argv[2]), (head(sys.argv[1]), head(sys.argv[2]))
assert len(a) == len(b) and all(len(x) == len(y) for x, y in zip(a, b)), "row layout differs"
d = max(abs(x - y) / max(abs(y), 1.0) for r, q in zip(a, b) for x, y in zip(r, q))
print("  %s: max rel diff %.3e" % (sys.argv[1].split("/")[-1], d))
sys.exit(0 if d < tol else 1)
EOF2
    then
        echo "PASS sample $s (p, wallHeatFlux)"
    else
        echo "FAIL sample $s (p, wallHeatFlux)"; fail=1
    fi
done
# The wallHeatFlux file: OpenFOAM 13's columns (with the patch-mean q),
# the time as a number, and a row at the start time from the alphat as
# read (laminar flux: the wall functions have not run yet).
if python3 - "$WORK/case/postProcessing/wallHeatFlux/0/wallHeatFlux.dat" "$REF/sample/wallHeatFlux.dat" "$TOL" <<'EOF2'
import sys
def split(p):
    h, r = [], []
    for l in open(p):
        (h if l.startswith('#') else r).append(l.rstrip('\n').split('\t'))
    return h, r
(ha, a), (hb, b), tol = split(sys.argv[1]), split(sys.argv[2]), float(sys.argv[3])
assert ha == hb, (ha, hb)
assert [r[:2] for r in a] == [r[:2] for r in b], "time/patch columns differ"
d = max(abs(float(x) - float(y)) / max(abs(float(y)), 1.0) for r, q in zip(a, b) for x, y in zip(r[2:], q[2:]))
print("  wallHeatFlux.dat: %d rows, max rel diff %.3e" % (len(a), d))
sys.exit(0 if d < tol and len(a) == len(b) else 1)
EOF2
then
    echo "PASS wallHeatFlux file (start row, OpenFOAM 13 columns)"
else
    echo "FAIL wallHeatFlux file"; fail=1
fi
setUp "$WORK/control" 1.45
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see C1"; fail=1
else
    echo "PASS must-fail control (kEpsilon C1 1.44 -> 1.45)"
fi
re="$WORK/referenceExt/$END"
rm -rf "$WORK/referenceExt"; mkdir -p "$re"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/external/$f.gz" > "$re/$f"; done
setUp "$WORK/external" 1.44 5
runVela "$WORK/external"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/external/$END" "$re" "$TOL" $NAMES; then
    echo "PASS external (externalTemperature on a single-region fluid)"
else
    echo "FAIL external (externalTemperature on a single-region fluid)"; fail=1
fi
setUp "$WORK/controlExt" 1.44 5.5
runVela "$WORK/controlExt"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/controlExt/$END" "$re" "$TOL" $NAMES > "$WORK/controlExt/compare.log" 2>&1; then
    cat "$WORK/controlExt/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the ceiling h"; fail=1
else
    echo "PASS must-fail control (ceiling h 5 -> 5.5)"
fi
runCoupled() {  # dir first-value
    python3 "$SLAVE" "$1" data "" 100:externalCoupledTemperature "$2" > "$1/log.slave" 2>&1 &
    local spid=$!
    runVela "$1"
    kill "$spid" 2>/dev/null || true; wait "$spid" 2>/dev/null || true
}
rc="$WORK/referenceCpl/$END"
rm -rf "$WORK/referenceCpl"; mkdir -p "$rc"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/coupled/$f.gz" > "$rc/$f"; done
setUp "$WORK/coupled" 1.44 coupled
runCoupled "$WORK/coupled" 300
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/coupled/$END" "$rc" "$TOL" $NAMES; then
    echo "PASS coupled (externalCoupledTemperature exchanging its own files)"
else
    echo "FAIL coupled (externalCoupledTemperature exchanging its own files)"; fail=1
fi
setUp "$WORK/controlCpl" 1.44 coupled
runCoupled "$WORK/controlCpl" 301
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/controlCpl/$END" "$rc" "$TOL" $NAMES > "$WORK/controlCpl/compare.log" 2>&1; then
    cat "$WORK/controlCpl/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the external values"; fail=1
else
    echo "PASS must-fail control (first external values 300 -> 301)"
fi
rb="$WORK/referenceBq/$END"
rm -rf "$WORK/referenceBq"; mkdir -p "$rb"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/boussinesq/$f.gz" > "$rb/$f"; done
setUp "$WORK/boussinesq" 1.44 boussinesq
runVela "$WORK/boussinesq"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/boussinesq/$END" "$rb" "$TOL" $NAMES; then
    echo "PASS boussinesq (energy gradient at the face cells' pressure)"
else
    echo "FAIL boussinesq (energy gradient at the face cells' pressure)"; fail=1
fi
setUp "$WORK/controlBq" 1.44 boussinesq 1010
runVela "$WORK/controlBq"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/controlBq/$END" "$rb" "$TOL" $NAMES > "$WORK/controlBq/compare.log" 2>&1; then
    cat "$WORK/controlBq/compare.log"
    echo "must-fail control PASSED: the comparison cannot see Cp"; fail=1
else
    echo "PASS must-fail control (Boussinesq Cp 1000 -> 1010)"
fi
# Case "boussinesqRestart": the Boussinesq room restarted from Vela's own
# time 10 must give OpenFOAM 13's run restarted from its time 10 (stored;
# OpenFOAM's restart is 1% off its straight run in U, Vela's restart gives
# the same). OpenFOAM 13 never
# moves p to the reference level at the start, so a restart keeps the
# file's p (Vela shifted it by pRefValue - p[pRefCell], which a restarted
# p_rgh-referenced run is not at: the pressure work in the energy equation
# changed). The control applies that shift by hand to the restart's p.
rbr="$WORK/referenceBqR/$END"
rm -rf "$WORK/referenceBqR"; mkdir -p "$rbr"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/boussinesqRestart/$f.gz" > "$rbr/$f"; done
half=$((END / 2))
setUp "$WORK/boussinesqHalf" 1.44 boussinesq
sed -i "s/endTime $END;/endTime $half;/; s/writeInterval 10;/writeInterval 5;/" "$WORK/boussinesqHalf/system/controlDict"
runVela "$WORK/boussinesqHalf"
restartBq() {  # dir
    rm -rf "$1"; cp -a "$WORK/boussinesqHalf" "$1"; rm -f "$1"/log.vela
    sed -i "s/startFrom startTime;/startFrom latestTime;/; s/endTime $half;/endTime $END;/" "$1/system/controlDict"
    [ -f "$1/$half/p" ] || { echo "missing $1/$half/p"; exit 1; }
}
restartBq "$WORK/boussinesqRestart"
(cd "$WORK/boussinesqRestart" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$WORK"/boussinesqRestart/log.vela; exit 1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/boussinesqRestart/$END" "$rbr" "$TOL" $NAMES; then
    echo "PASS boussinesq restart (p kept as written)"
else
    echo "FAIL boussinesq restart (p kept as written)"; fail=1
fi
restartBq "$WORK/controlBqRestart"
python3 - "$WORK/controlBqRestart/$half/p" <<'EOF2'
import sys
p = sys.argv[1]; s = open(p).read()
i = s.index('internalField'); j = s.index('(', i); k = s.index(')', j)
v = [float(x) for x in s[j + 1:k].split()]
d = 1e5 - v[0]
open(p, 'w').write(s[:j + 1] + '\n' + '\n'.join(repr(x + d) for x in v) + '\n' + s[k:])
EOF2
(cd "$WORK/controlBqRestart" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$WORK"/controlBqRestart/log.vela; exit 1; }
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/controlBqRestart/$END" "$rbr" "$TOL" $NAMES > "$WORK/controlBqRestart/compare.log" 2>&1; then
    cat "$WORK/controlBqRestart/compare.log"
    echo "must-fail control PASSED: the comparison cannot see p's level at the restart"; fail=1
else
    echo "PASS must-fail control (restart p moved to the reference level)"
fi
rx="$WORK/referenceRx/$END"
rm -rf "$WORK/referenceRx"; mkdir -p "$rx"
for f in $NAMES; do f=${f%@*}; gunzip -c "$REF/relax/$f.gz" > "$rx/$f"; done
setUp "$WORK/relax" 1.44 relax "rho 0.8; p 0.7;"
runVela "$WORK/relax"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/relax/$END" "$rx" "$TOL" $NAMES; then
    echo "PASS relax (rho and p field relaxation in the transient corrector)"
else
    echo "FAIL relax (rho and p field relaxation in the transient corrector)"; fail=1
fi
setUp "$WORK/controlRx" 1.44 relax "rho 0.8;"
runVela "$WORK/controlRx"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/controlRx/$END" "$rx" "$TOL" $NAMES > "$WORK/controlRx/compare.log" 2>&1; then
    cat "$WORK/controlRx/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the p factor"; fail=1
else
    echo "PASS must-fail control (no p field relaxation)"
fi
[ "$fail" = 0 ] && echo "== foundation buoyant fluid validation: PASS" ||
    { echo "== foundation buoyant fluid validation: FAIL"; exit 1; }
