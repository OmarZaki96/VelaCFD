#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's specieTransfer conditions (the
# multicomponentFluid membrane tutorial) against stored OpenFOAM 13 results:
# semiPermeableBaffleMassFraction (the specie flux through a mapped baffle
# pair, limited by the diffusion on both sides), specieTransferVelocity
# (the normal velocity that carries the summed flux; fixed gradient in
# convection where the flux leaves) and specieTransferTemperature (the
# energy's mixed coefficients from the specie enthalpy fluxes and
# nonUnityLewisEddyDiffusivity's heat flux, with the stored Cp). Also the
# OpenFOAM 13 evaluation of the conditions of the species it does not solve
# (the inert N2, every step).
# The case: a 2-D channel of 40x16 cells split lengthwise by a baffle pair
# (createZones and createBaffles), methane and nitrogen at 330 K in the
# lower half, air at 293 K in the upper half, kEpsilon; CH4 crosses with
# c 0.1 and O2 with c 0.05. 20 steps of 2e-4 s with linear convection
# (upwind for the species and energy): limited schemes react to round-off.
# Must-fail control: c 0.08 for CH4 in the VelaCFD copy.
# The same channel as an OpenFOAM 14 case (banner 14, the conditions'
# leftover neighbourPatch entries) against stored OpenFOAM 14 results, with
# OpenFOAM 14's heatFlux and specieFlux function objects (fluxes through each
# face) and patchFlux sums of them on the membrane, which OpenFOAM 13/14 also
# write once at the start.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference;
# MAKE_REFERENCE=14 with OpenFOAM 14 sourced rewrites the OpenFOAM 14 one.
#
# Usage: tests/io/foundation_membrane_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_membrane_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_membrane_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMembrane"
FIELDS="$HERE/../solvers/compare_fields.py"
REF14="$REF/of14"
TOL=${VELA_MEMBRANE13_TOL:-1e-9}
END=0.004
NAMES="U p T CH4 O2 N2 k epsilon nut alphat"
NAMES14="$NAMES heatFlux specieFlux(O2) specieFlux(CH4)"
FLUXES=postProcessing/pipeFluxes/0/surfaceFieldValue.dat
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# dir name dimensions internal inlet outlet wall pipe sleeve
field() {
    { header "$1" "$3"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$4" "$5"
      printf '    inlet { %s }\n    outlet { %s }\n    wall { %s }\n' "$6" "$7" "$8"
      printf '    membranePipe { %s }\n    membraneSleeve { %s }\n    frontAndBack { type empty; }\n}\n' "$9" "${10}"
    } > "$2/0/$3"
}

# dir name pipe-value sleeve-value c
specie() {
    local inl="type fixedValue; value uniform $3;" ins="type fixedValue; value uniform $4;"
    local c=""
    [ -n "$5" ] && c="c $5;"
    { header volScalarField "$2"
      printf 'dimensions [0 0 0 0 0 0 0];\ninternalField uniform %s;\nboundaryField\n{\n' "$4"
      printf '    inletPipe { %s }\n    inletSleeve { %s }\n' "$inl" "$ins"
      printf '    outletPipe { type inletOutlet; inletValue uniform %s; value uniform %s; }\n' "$3" "$3"
      printf '    outletSleeve { type inletOutlet; inletValue uniform %s; value uniform %s; }\n' "$4" "$4"
      printf '    wall { type zeroGradient; }\n'
      printf '    membranePipe { type semiPermeableBaffleMassFraction; %s property massFraction; value uniform %s; }\n' "$c" "$3"
      printf '    membraneSleeve { type semiPermeableBaffleMassFraction; %s property massFraction; value uniform %s; }\n' "$c" "$4"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1/0/$2"
}

thermoSpecie() {  # name W Thigh high low
    printf '%s\n{\n    specie { molWeight %s; }\n' "$1" "$2"
    printf '    thermodynamics { Tlow 200; Thigh %s; Tcommon 1000;\n        highCpCoeffs (%s);\n        lowCpCoeffs (%s); }\n' "$3" "$4" "$5"
    printf '    transport { As 1.67212e-06; Ts 170.672; }\n}\n'
}

setUp() {  # dir cCH4
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (0 0 0) (0.2 0 0) (0.2 0.02 0) (0 0.02 0)
    (0 0 0.01) (0.2 0 0.01) (0.2 0.02 0.01) (0 0.02 0.01)
    (0.2 0.04 0) (0 0.04 0) (0.2 0.04 0.01) (0 0.04 0.01)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (40 8 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) (40 8 1) simpleGrading (1 1 1)
);
boundary
(
    inletPipe { type patch; inGroups (inlet); faces ((0 4 7 3)); }
    inletSleeve { type patch; inGroups (inlet); faces ((3 7 11 9)); }
    outletPipe { type patch; inGroups (outlet); faces ((1 2 6 5)); }
    outletSleeve { type patch; inGroups (outlet); faces ((2 8 10 6)); }
    wall { type wall; faces ((0 1 5 4) (9 11 10 8)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary createZonesDict
      echo 'membrane { type plane; point (0 0.02 0); normal (0 1 0); include all; }'
    } > "$c/system/createZonesDict"
    { header dictionary createBafflesDict
      cat <<'EOF'
internalFacesOnly true;
baffles
{
    membrane
    {
        type faceZone;
        zoneName membrane;
        owner { name membranePipe; type mappedWall; neighbourPatch membraneSleeve; }
        neighbour { name membraneSleeve; type mappedWall; neighbourPatch membranePipe; }
    }
}
EOF
    } > "$c/system/createBafflesDict"
    { header dictionary controlDict
      printf 'solver multicomponentFluid;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime %s;\n' "$END"
      printf 'deltaT 2e-4;\nwriteControl timeStep;\nwriteInterval 20;\nwriteFormat ascii;\nwritePrecision 17;\n'
      printf 'timeFormat general;\ntimePrecision 6;\nadjustTimeStep no;\nlibs ("libspecieTransfer.so");\n'
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,Yi_h) Gauss upwind;
    div(phi,K) Gauss linear;
    div(phi,epsilon) Gauss linear;
    div(phi,k) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|h|k|epsilon|Yi).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultValues {}
zones
{
    pipe
    {
        type box;
        zoneType cell;
        min (-1 -1 -1);
        max (1 0.02 1);
        values { CH4 0.5; O2 0; N2 0.5; T 330; }
    }
}
EOF
    } > "$c/system/setFieldsDict"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type hePsiThermo;
    mixture multicomponentMixture;
    transport sutherland;
    thermo janaf;
    energy sensibleEnthalpy;
    equationOfState perfectGas;
    specie specie;
}
defaultSpecie N2;
species (O2 CH4 N2);
EOF
      thermoSpecie O2 31.9988 5000 \
          "3.69758 0.00061352 -1.25884e-07 1.77528e-11 -1.13644e-15 -1233.93 3.18917" \
          "3.21294 0.00112749 -5.75615e-07 1.31388e-09 -8.76855e-13 -1005.25 6.03474"
      thermoSpecie CH4 16.0428 6000 \
          "1.63543 0.0100844 -3.36924e-06 5.34973e-10 -3.15528e-14 -10005.6 9.9937" \
          "5.14988 -0.013671 4.91801e-05 -4.84744e-08 1.66694e-11 -10246.6 -4.64132"
      thermoSpecie N2 28.0134 5000 \
          "2.92664 0.00148798 -5.68476e-07 1.0097e-10 -6.75335e-15 -922.798 5.98053" \
          "3.29868 0.00140824 -3.96322e-06 5.64152e-09 -2.44486e-12 -1020.9 3.95037"
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model kEpsilon; turbulence on; }\n'
    } > "$c/constant/momentumTransport"
    { header dictionary thermophysicalTransport
      printf 'RAS { model nonUnityLewisEddyDiffusivity; Prt 0.85; Sct 0.7; }\n'
    } > "$c/constant/thermophysicalTransport"

    local wf="value uniform 0;"
    field volVectorField "$c" U "[0 1 -1 0 0 0 0]" "(0 0 0)" "type fixedValue; value uniform (1 0 0);" \
        "type pressureInletOutletVelocity; value uniform (0 0 0);" "type noSlip;" \
        "type specieTransferVelocity; value uniform (0 0 0);" "type specieTransferVelocity; value uniform (0 0 0);"
    field volScalarField "$c" p "[1 -1 -2 0 0 0 0]" 1e5 "type fixedFluxPressure;" \
        "type totalPressure; p0 uniform 1e5;" "type fixedFluxPressure;" "type fixedFluxPressure;" \
        "type fixedFluxPressure;"
    field volScalarField "$c" T "[0 0 0 1 0 0 0]" 293 "type fixedValue; value \$internalField;" \
        "type inletOutlet; inletValue \$internalField; value \$internalField;" "type zeroGradient;" \
        "type specieTransferTemperature; value uniform 330;" "type specieTransferTemperature; value uniform 293;"
    field volScalarField "$c" k "[0 2 -2 0 0 0 0]" 0.00375 \
        "type turbulentIntensityKineticEnergyInlet; intensity 0.05; value \$internalField;" \
        "type inletOutlet; inletValue \$internalField; value \$internalField;" \
        "type kqRWallFunction; value \$internalField;" "type kqRWallFunction; value \$internalField;" \
        "type kqRWallFunction; value \$internalField;"
    field volScalarField "$c" epsilon "[0 2 -3 0 0 0 0]" 0.012 \
        "type turbulentMixingLengthDissipationRateInlet; mixingLength 0.1; value \$internalField;" \
        "type inletOutlet; inletValue \$internalField; value \$internalField;" \
        "type epsilonWallFunction; value \$internalField;" "type epsilonWallFunction; value \$internalField;" \
        "type epsilonWallFunction; value \$internalField;"
    field volScalarField "$c" nut "[0 2 -1 0 0 0 0]" 0 "type calculated; $wf" "type calculated; $wf" \
        "type nutkWallFunction; $wf" "type nutkWallFunction; $wf" "type nutkWallFunction; $wf"
    field volScalarField "$c" alphat "[1 -1 -1 0 0 0 0]" 0 "type fixedValue; $wf" "type zeroGradient;" \
        "type compressible::alphatWallFunction; Prt 0.85; $wf" \
        "type compressible::alphatWallFunction; Prt 0.85; $wf" \
        "type compressible::alphatWallFunction; Prt 0.85; $wf"
    specie "$c" CH4 0.5 0 "$2"
    specie "$c" O2 0 0.23 0.05
    specie "$c" N2 0.5 0.77 ""
    # The pipe inlet is hotter.
    sed -i 's/    inlet { type fixedValue; value \$internalField; }/    inletPipe { type fixedValue; value uniform 330; }\n    inletSleeve { type fixedValue; value uniform 293; }/' "$c/0/T"
}

# The channel as an OpenFOAM 14 case.
of14Case() {  # dir
    local c=$1
    sed -i '1i // Website: https://openfoam.org  Version: 14' "$c/system/controlDict"
    # (system/functions, as OpenFOAM 14's tutorials have them.)
    { header dictionary functions
      echo '#includeFunc heatFlux(executeControl=timeStep)'
      echo '#includeFunc specieFlux(O2, schemesField=Yi_h, executeControl=timeStep)'
      echo '#includeFunc specieFlux(CH4, schemesField=Yi_h, executeControl=timeStep)'
      echo '#includeFunc patchFlux(name=pipeFluxes, patch=membranePipe, heatFlux, specieFlux(O2), specieFlux(CH4))'
    } > "$c/system/functions"
    sed -i 's/    membranePipe { type semiPermeableBaffleMassFraction;/    membranePipe { type semiPermeableBaffleMassFraction; neighbourPatch membraneSleeve;/;
            s/    membraneSleeve { type semiPermeableBaffleMassFraction;/    membraneSleeve { type semiPermeableBaffleMassFraction; neighbourPatch membranePipe;/' \
        "$c/0/CH4" "$c/0/O2" "$c/0/N2"
}

if [ "${MAKE_REFERENCE:-}" = 14 ]; then
    rm -rf "${REF14:?}"; mkdir -p "$REF14"
    setUp "$WORK/ref14" 0.1
    of14Case "$WORK/ref14"
    (cd "$WORK/ref14" && blockMesh > log.blockMesh 2>&1 && createZones > log.createZones 2>&1 &&
        createBaffles -overwrite > log.createBaffles 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES14; do gzip -9 -n -c "$WORK/ref14/$END/$f" > "$REF14/$f.gz"; done
    cp "$WORK/ref14/$FLUXES" "$REF14/pipeFluxes.dat"
    echo "reference written to $REF14 (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setUp "$WORK/ref" 0.1
    (cd "$WORK/ref" && blockMesh > log.blockMesh 2>&1 && createZones > log.createZones 2>&1 &&
        createBaffles -overwrite > log.createBaffles 2>&1 && setFields > log.setFields 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed"; exit 1; }
    for f in $NAMES; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" createZones > log.createZones 2>&1 &&
        "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1 &&
        "$BUILD/vela" setFields > log.setFields 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in $NAMES; do gunzip -c "$REF/$f.gz" > "$r/$f"; done

fail=0
setUp "$WORK/membrane" 0.1
runVela "$WORK/membrane"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/membrane/$END" "$r" "$TOL" $NAMES; then
    echo "PASS membrane channel"
else
    echo "FAIL membrane channel"; fail=1
fi

setUp "$WORK/control" 0.08
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the membrane coefficient"; fail=1
else
    echo "PASS must-fail control (c 0.08)"
fi

r14="$WORK/reference14/$END"
rm -rf "$WORK/reference14"; mkdir -p "$r14"
for f in $NAMES14; do gunzip -c "$REF14/$f.gz" > "$r14/$f"; done
setUp "$WORK/membrane14" 0.1
of14Case "$WORK/membrane14"
runVela "$WORK/membrane14"
# heatFlux is round-off sized here (the channel's walls are adiabatic):
# compare it to an absolute floor.
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/membrane14/$END" "$r14" "$TOL" $NAMES &&
    python3 "$FIELDS" "$WORK/membrane14/$END" "$r14" "$TOL" "specieFlux(O2)" "specieFlux(CH4)" &&
    python3 - "$WORK/membrane14/$FLUXES" "$REF14/pipeFluxes.dat" "$WORK/membrane14/$END/heatFlux" "$r14/heatFlux" <<'PY'
import re, sys
def rows(p):
    return [l.split() for l in open(p) if l.strip() and not l.startswith('#')]
a, b = rows(sys.argv[1]), rows(sys.argv[2])
assert [r[0] for r in a] == [r[0] for r in b], ('times', [r[0] for r in a], [r[0] for r in b])
assert len(b) >= 2 and b[0][0] == '0', 'the reference has no start row'
worst = 0.0
for ra, rb in zip(a, b):
    for x, y in zip(ra[1:], rb[1:]):
        x, y = float(x), float(y)
        worst = max(worst, abs(x - y) / max(abs(y), 1e-12))
print(f'  pipeFluxes: {len(b)} rows, worst rel {worst:.3e}')
assert worst < 1e-8, 'pipeFluxes differ'
def vals(p):
    t = open(p).read()
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\((.*?)\)', t, re.S)
    return [float(v) for v in m.group(2).split()]
qa, qb = vals(sys.argv[3]), vals(sys.argv[4])
assert len(qa) == len(qb)
d = max(abs(x - y) for x, y in zip(qa, qb))
ref = max(abs(y) for y in qb)
print(f'  heatFlux: max |diff| = {d:.3e} (max |ref| = {ref:.3e})')
assert ref > 0 and d < 1e-9 * max(ref, 1e-3), 'heatFlux differs'
PY
then
    echo "PASS membrane channel, OpenFOAM 14 case and flux function objects"
else
    echo "FAIL membrane channel, OpenFOAM 14 case and flux function objects"; fail=1
fi

[ "$fail" = 0 ] && echo "== foundation membrane (specieTransfer) validation: PASS" ||
    { echo "== foundation membrane (specieTransfer) validation: FAIL"; exit 1; }
