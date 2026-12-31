#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of compressibleInterIsoFoam (OpenFOAM v2412:
# compressibleInterFoam with isoAdvector phase-fraction advection). OpenFOAM
# v1912, which CI installs, has no such application, so the cases are
# compared with results that OpenFOAM v2412's compressibleInterIsoFoam
# computed for the same cases, stored in tests/multiphase/data/
# compressibleInterIso/<case> (17 digits).
#
# Case: a coarse depth charge (the v2412 depthCharge2D/3D tutorials): water
# below y = 1 m in a closed 1 x 2 m box, a gas bubble of radius 0.1 m at
# (0.5 0.5) at 10 bar and 578 K, perfectFluid water and perfectGas air,
# surface tension 0.07; fixed time steps of 1e-5 s; tight linear solvers.
#   iso2D       20 x 40 cells, reconstructionScheme isoAlpha, 2 alpha
#               sub-cycles, no momentum predictor, 25 steps (at step 27
#               v2412's bounding of a nearly full cell flips with round-off:
#               a 1e-15 change of its own p_rgh tolerance moves alpha 2e-8)
#   plic2D      20 x 40 cells, gradAlpha (PLIC), 2 outer correctors (alpha
#               reset to the old time on the second), 30 steps
#   restart2D   iso2D restarted at 1.5e-4 s from VelaCFD's own output,
#               against v2412 restarted from its own output (a restart is
#               not the continuous run in v2412 either: dgdt starts again
#               from alpha1 div(phi))
#   iso3D       8 x 16 x 8 cells (box 1 x 2 x 1 m, bubble radius 0.25 m),
#               isoAlpha,
#               10 steps
#   iso3DPar    iso3D decomposed (simple 2 2 1, 4 processors) and run in
#               parallel, against v2412's own decomposed run, reconstructed;
#               its "Phase-1 volume fraction" lines (v2412 prints
#               "Max(alpha) - 1") must match v2412's within 1e-12
# alpha, U, p_rgh (and T in 2-D) must agree within 1e-8 of their largest
# reference value (p_rgh relative to its deviation from 1e5 Pa, T from 300 K);
# they agree to about 1e-11.
# Must-fail control: iso2D with the water viscosity changed by 1% must
# FAIL against the iso2D reference.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/multiphase/compressible_inter_iso_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "compressible_inter_iso_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: compressible_inter_iso_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/compressibleInterIso"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CII_TOL:-1e-8}
MPIRUN=${MPIRUN:-mpirun --allow-run-as-root --oversubscribe}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir dim(2|3) reconstructionScheme nAlphaSubCycles nOuter nCorr momentumPredictor endTime
makeCase() {
    local c=$1 dim=$2
    mkdir -p "$c/0" "$c/constant" "$c/system"
    local cells="(20 40 1)" z0=-0.1 z1=0.1 fb="empty frontAndBack ((0 3 2 1) (4 5 6 7))" side=""
    if [ "$dim" = 3 ]; then
        cells="(8 16 8)" z0=0 z1=1 fb="" side="(0 3 2 1) (4 5 6 7)"
    fi
    { header dictionary blockMeshDict
      cat <<EOF
vertices ((0 0 $z0) (1 0 $z0) (1 2 $z0) (0 2 $z0) (0 0 $z1) (1 0 $z1) (1 2 $z1) (0 2 $z1));
blocks (hex (0 1 2 3 4 5 6 7) $cells simpleGrading (1 1 1));
patches (
    wall walls ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0) $side)
    $fb
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
application compressibleInterIsoFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime $8; deltaT 1e-05;
writeControl timeStep; writeInterval 5; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no; maxCo 1; maxAlphaCo 1;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss upwind;
    div(rhoPhi,T) Gauss upwind;
    div(rhoPhi,K) Gauss upwind;
    div(phi,p) Gauss upwind;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "alpha.water.*"
    {
        nAlphaSubCycles $4;
        cAlpha 1;
        reconstructionScheme $3;
        isoFaceTol 1e-8;
        surfCellTol 1e-6;
        nAlphaBounds 3;
        snapTol 1e-12;
        clip true;
    }
    ".*(rho|rhoFinal)" { solver diagonal; }
    "p_rgh.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor $7;
    transonic no;
    nOuterCorrectors $5;
    nCorrectors $6;
    nNonOrthogonalCorrectors 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues
(
    volScalarFieldValue alpha.water 0
    volScalarFieldValue p_rgh 1e5
    volScalarFieldValue p 1e5
    volScalarFieldValue T 300
);
regions
(
    boxToCell { box (-1 -1 -1) (2 1 2); fieldValues ( volScalarFieldValue alpha.water 1 ); }
    sphereToCell
    {
        origin (0.5 0.5 0.5);
        radius 0.1;
        fieldValues
        (
            volScalarFieldValue alpha.water 0
            volScalarFieldValue p_rgh 1e6
            volScalarFieldValue p 1e6
            volScalarFieldValue T 578
        );
    }
);
EOF
    } > "$c/system/setFieldsDict"
    if [ "$dim" = 2 ]; then
        sed -i 's/origin (0.5 0.5 0.5);/origin (0.5 0.5 0);/' "$c/system/setFieldsDict"
    else
        sed -i 's/radius 0.1;/radius 0.25;/' "$c/system/setFieldsDict"
    fi
    local emptyBc=""
    [ "$dim" = 2 ] && emptyBc="frontAndBack { type empty; }"
    { header volVectorField U
      echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);"
      echo "boundaryField { walls { type noSlip; } $emptyBc }"
    } > "$c/0/U"
    { header volScalarField T
      echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300;"
      echo "boundaryField { walls { type zeroGradient; } $emptyBc }"
    } > "$c/0/T"
    { header volScalarField alpha.water
      echo "dimensions [0 0 0 0 0 0 0]; internalField uniform 0;"
      echo "boundaryField { walls { type zeroGradient; } $emptyBc }"
    } > "$c/0/alpha.water"
    { header volScalarField p
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      echo "boundaryField { walls { type calculated; value uniform 1e5; } $emptyBc }"
    } > "$c/0/p"
    { header volScalarField p_rgh
      echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      echo "boundaryField { walls { type fixedFluxPressure; value uniform 1e5; } $emptyBc }"
    } > "$c/0/p_rgh"
    { header dictionary thermophysicalProperties
      echo "phases (water air); pMin 10000; sigma 0.07;"
    } > "$c/constant/thermophysicalProperties"
    { header dictionary thermophysicalProperties.water
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectFluid; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18.0; }
    equationOfState { R 3000; rho0 1027; }
    thermodynamics { Cp 4195; Hf 0; }
    transport { mu 3.645e-4; Pr 2.289; }
}
EOF
    } > "$c/constant/thermophysicalProperties.water"
    { header dictionary thermophysicalProperties.air
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1007; Hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF
    } > "$c/constant/thermophysicalProperties.air"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header dictionary turbulenceProperties
      echo "simulationType laminar;"
    } > "$c/constant/turbulenceProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}

# name dim scheme subCycles nOuter nCorr momentumPredictor endTime
cases=(
    "iso2D 2 isoAlpha 2 1 2 no 0.00025"
    "plic2D 2 gradAlpha 1 2 3 yes 0.0003"
    "iso3D 3 isoAlpha 1 1 3 yes 0.0001"
)
for entry in "${cases[@]}"; do
    read -r name dim scheme sub outer corr mom tEnd <<<"$entry"
    rm -rf "${WORK:?}/$name"
    makeCase "$WORK/$name" "$dim" "$scheme" "$sub" "$outer" "$corr" "$mom" "$tEnd"
done

# iso3DPar: iso3D decomposed into 2 x 2 x 1.
par=$WORK/iso3DPar
rm -rf "${par:?}"; cp -r "$WORK/iso3D" "$par"
{ header dictionary decomposeParDict
  echo "numberOfSubdomains 4; method simple; coeffs { n (2 2 1); } simpleCoeffs { n (2 2 1); delta 0.001; }"
} > "$par/system/decomposeParDict"
# The phase-fraction lines of a log, one per line.
fractionLines() { grep "^Phase-1 volume fraction = " "$1"; }

fieldsOf() {  # dim
    if [ "$1" = 3 ]; then echo "alpha.water U p_rgh@1e5"; else echo "alpha.water U p_rgh@1e5 T@300"; fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v compressibleInterIsoFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    rm -rf "${REF:?}"
    for entry in "${cases[@]}"; do
        read -r name dim scheme sub outer corr mom tEnd <<<"$entry"
        of="$WORK/${name}_v2412"
        rm -rf "${of:?}"; cp -r "$WORK/$name" "$of"
        (cd "$of" && compressibleInterIsoFoam > log.compressibleInterIsoFoam 2>&1)
        mkdir -p "$REF/$name"
        for f in $(fieldsOf "$dim"); do cp "$of/$tEnd/${f%@*}" "$REF/$name/"; done
        if [ "$name" = iso2D ]; then
            # v2412 restarted from its own 1.5e-4 s output.
            rs="$WORK/restart2D_v2412"
            rm -rf "${rs:?}"; mkdir -p "$rs"
            cp -r "$of/constant" "$of/system" "$of/0.00015" "$rs/"
            (cd "$rs" && compressibleInterIsoFoam > log.compressibleInterIsoFoam 2>&1)
            mkdir -p "$REF/restart2D"
            for f in $(fieldsOf 2); do cp "$rs/$tEnd/${f%@*}" "$REF/restart2D/"; done
        fi
    done
    of="$WORK/iso3DPar_v2412"
    rm -rf "${of:?}"; cp -r "$par" "$of"
    (cd "$of" && decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 4 compressibleInterIsoFoam -parallel > log.compressibleInterIsoFoam 2>&1 &&
        reconstructPar > log.reconstructPar 2>&1)
    mkdir -p "$REF/iso3DPar"
    for f in $(fieldsOf 3); do cp "$of/0.0001/${f%@*}" "$REF/iso3DPar/"; done
    fractionLines "$of/log.compressibleInterIsoFoam" > "$REF/iso3DPar/fractions"
    echo "reference written to $REF ($WM_PROJECT_VERSION)"
    exit 0
fi

fail=0
vela() {  # case-dir
    (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    grep -q "^VelaCFD .* vela (compressibleInterIsoFoam)" "$1/log.vela" ||
        { echo "$1: vela did not run compressibleInterIsoFoam"; return 1; }
}
compare() {  # name time-dir ref-dir dim
    echo "-- $1"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$2" "$3" "$TOL" $(fieldsOf "$4"); then
        echo "$1: PASS"
    else
        echo "$1: FAIL"; return 1
    fi
}

for entry in "${cases[@]}"; do
    read -r name dim scheme sub outer corr mom tEnd <<<"$entry"
    vela "$WORK/$name" || { fail=1; continue; }
    compare "$name" "$WORK/$name/$tEnd" "$REF/$name" "$dim" || fail=1
done

# Decomposed run.
cmpFractions() {  # vela-lines ref-lines
    python3 - "$1" "$2" <<'PYEND'
import re, sys
a, b = (open(f).read().splitlines() for f in sys.argv[1:3])
num = re.compile(r"[-+]?\d[\d.eE+-]*")
ok = len(a) == len(b) and len(a) > 0
for x, y in zip(a, b):
    if num.sub("#", x) != num.sub("#", y):
        ok = False
        print("  text differs:\n   ", x, "\n   ", y)
        break
    for u, v in zip(num.findall(x), num.findall(y)):
        if abs(float(u) - float(v)) > 1e-12 * max(1.0, abs(float(v))):
            ok = False
            print("  value differs:", u, v)
print("  phase-fraction lines:", len(a), "vs", len(b), "OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
PYEND
}
if (cd "$par" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 4 "$BUILD/vela" -strict -parallel > log.vela 2>&1 &&
    "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1); then
    compare iso3DPar "$par/0.0001" "$REF/iso3DPar" 3 || fail=1
    fractionLines "$par/log.vela" > "$par/fractions" || true
    cmpFractions "$par/fractions" "$REF/iso3DPar/fractions" || { echo "iso3DPar: log FAIL"; fail=1; }
    # Must-fail control of the log comparison: the last line's fraction
    # moved by 1e-9.
    awk 'NR == n { $5 = sprintf("%.17g", $5 + 1e-9) } { print }' n="$(wc -l < "$par/fractions")" \
        "$par/fractions" > "$par/fractions.control"
    if cmpFractions "$par/fractions.control" "$REF/iso3DPar/fractions" > "$par/control.log" 2>&1; then
        cat "$par/control.log"; echo "must-fail control PASSED: the log comparison cannot see a 1e-9 change"; fail=1
    else
        echo "must-fail control (log): FAIL as required"
    fi
else
    echo "$par: decomposed run failed"; tail -20 "$par/log.vela" 2>/dev/null; fail=1
fi
# iso2D and plic2D on 2 processors, reconstructed, against the same serial
# reference, within the same tolerance. The interface crosses the processor
# boundary, so the isoAdvector bounding sync and the gradAlpha point
# stencil across processors are both used. Skipped where mpirun is missing.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    for entry in "${cases[@]}"; do
        read -r name dim scheme sub outer corr mom tEnd <<<"$entry"
        [ "$dim" = 2 ] || continue
        c="$WORK/${name}_np2"
        rm -rf "${c:?}"; makeCase "$c" "$dim" "$scheme" "$sub" "$outer" "$corr" "$mom" "$tEnd"
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); delta 0.001; }' > "$c/system/decomposeParDict"
        if (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1); then
            compare "$name on 2 processors" "$c/$tEnd" "$REF/$name" "$dim" || fail=1
        else
            echo "$name on 2 processors: vela failed"; tail -20 "$c"/log.*; fail=1
        fi
    done
fi

rst=$WORK/restart2D
rm -rf "${rst:?}"; mkdir -p "$rst"
cp -r "$WORK/iso2D/constant" "$WORK/iso2D/system" "$WORK/iso2D/0.00015" "$rst/"
if vela "$rst"; then
    compare restart2D "$rst/0.00025" "$REF/restart2D" 2 || fail=1
else
    fail=1
fi

ctl=$WORK/iso2D_control
rm -rf "${ctl:?}"; mkdir -p "$ctl"
cp -r "$WORK/iso2D/constant" "$WORK/iso2D/system" "$WORK/iso2D/0" "$ctl/"
sed -i 's/mu 3.645e-4;/mu 3.68145e-4;/' "$ctl/constant/thermophysicalProperties.water"
if ! grep -q "mu 3.68145e-4;" "$ctl/constant/thermophysicalProperties.water"; then
    echo "must-fail control: the perturbation did not apply"; fail=1
elif ! vela "$ctl"; then
    fail=1
elif compare "control (water mu x 1.01)" "$ctl/0.00025" "$REF/iso2D" 2 > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"; echo "must-fail control PASSED: the comparison cannot see a 1% viscosity change"; fail=1
else
    echo "must-fail control: FAIL as required"
fi

[ $fail = 0 ] && echo "compressibleInterIsoFoam validation: PASS" || { echo "compressibleInterIsoFoam validation: FAIL"; exit 1; }
