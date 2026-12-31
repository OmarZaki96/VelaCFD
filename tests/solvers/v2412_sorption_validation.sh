#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's sorption conditions, which OpenFOAM
# v1912 (CI's) does not have: speciesSorption on a mass fraction (Langmuir
# equilibrium, PseudoFirstOrder kinetics, the adsorbed mass integrated at
# every update of the condition), enthalpySorption on the temperature (from
# an enthalpy table of the adsorbed mass, plus the specie's Hs) and the
# patchCellsSource fvOptions that put their sources on the face cells, in
# rhoReactingFoam. The results are compared with what OpenFOAM v2412
# computed for the same case, stored in tests/solvers/data/v2412Sorption
# (17 digits).
#
# The case: a 2-D 0.1 x 0.05 m box (20 x 10 cells) of CH4 (0.3) and N2 at
# rest, the ground adsorbing the CH4, laminar, 20 steps of 1 ms. CH4, N2, T,
# U, p and phi within 1e-7 of their largest reference value (U and phi are
# ~1e-6 m/s flows driven by the adsorption, 1e-8 apart in the two codes),
# and absorbedMassCH4, the adsorbed mass on the ground that v2412 writes,
# within 1e-12 relative.
# Must-fail control: kabs 1 -> 1.2 must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/v2412_sorption_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_sorption_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_sorption_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412Sorption"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_SORPTION_TOL:-1e-7}
END=0.02
FIELDS_LIST="CH4 N2 T U p phi"
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact

# The v2412 banner makes Vela read the case in the v2412 dialect.
hdr() {
    printf '/*---*\\\n| Version:  %s |\n\\*---*/\n' "${VER:-v2412}"
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # <dir> <kabs> [more speciesSorption entries]
local c=$1 k=$2 more=${3:-}
rm -rf "$c"; mkdir -p "$c/system" "$c/constant" "$c/0"
{ hdr dictionary blockMeshDict; cat <<'X'
convertToMeters 1;
vertices ((0 0 0) (0.1 0 0) (0.1 0.05 0) (0 0.05 0) (0 0 0.01) (0.1 0 0.01) (0.1 0.05 0.01) (0 0.05 0.01));
blocks (hex (0 1 2 3 4 5 6 7) (20 10 1) simpleGrading (1 1 1));
boundary
(
    base { type wall; faces ((0 1 5 4)); }
    top { type patch; faces ((3 7 6 2)); }
    sides { type wall; faces ((0 4 7 3) (1 2 6 5)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
X
} > $c/system/blockMeshDict
{ hdr dictionary controlDict; cat <<'X'
application rhoReactingFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.02;
deltaT 0.001; writeControl timeStep; writeInterval 20; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
X
} > $c/system/controlDict
{ hdr dictionary fvSchemes; cat <<'X'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,Yi_h) Gauss limitedLinear 1;
    div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
X
} > $c/system/fvSchemes
{ hdr dictionary fvSolution; cat <<'X'
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(U|h|Yi).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 2000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
X
} > $c/system/fvSolution
{ hdr dictionary thermophysicalProperties; cat <<'X'
thermoType
{
    type heRhoThermo; mixture multiComponentMixture; transport const; thermo hConst;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
species (CH4 N2);
inertSpecie N2;
CH4 { specie { molWeight 16.04; } thermodynamics { Cp 2220; Hf 0; } transport { mu 1.1e-5; Pr 0.7; } }
N2 { specie { molWeight 28.01; } thermodynamics { Cp 1040; Hf 0; } transport { mu 1.8e-5; Pr 0.7; } }
X
} > $c/constant/thermophysicalProperties
{ hdr dictionary chemistryProperties; echo "chemistryType { solver noChemistrySolver; } chemistry off; initialChemicalTimeStep 1e-7;"; } > $c/constant/chemistryProperties
{ hdr dictionary combustionProperties; echo "combustionModel none;"; } > $c/constant/combustionProperties
{ hdr dictionary turbulenceProperties; echo "simulationType laminar;"; } > $c/constant/turbulenceProperties
fld() { # name class dims internal base top
  { hdr $2 $1; cat <<X
dimensions $3;
internalField $4;
boundaryField
{
    base { $5 }
    top { $6 }
    sides { type zeroGradient; }
    frontAndBack { type empty; }
}
X
  } > $c/0/$1; }
fld p volScalarField "[1 -1 -2 0 0 0 0]" "uniform 1e5" "type zeroGradient;" "type fixedValue; value uniform 1e5;"
fld N2 volScalarField "[0 0 0 0 0 0 0]" "uniform 0.7" "type zeroGradient;" "type zeroGradient;"
fld CH4 volScalarField "[0 0 0 0 0 0 0]" "uniform 0.3" "type speciesSorption; equilibriumModel Langmuir; kinematicModel PseudoFirstOrder; kabs $k; kl 0.01; max 0.1; thickness uniform 1e-3; rhoS 2000; $more value uniform 0.3;" "type zeroGradient;"
fld T volScalarField "[0 0 0 1 0 0 0]" "uniform 300" "type enthalpySorption; enthalpyModel calculated; enthalpyTable { type table; values ((0 0) (1e-2 1e4) (4e-2 2e4)); } species CH4; includeHs true; Hvap 1e6; value uniform 300;" "type zeroGradient;"
{ hdr volVectorField U; cat <<'X'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    base { type noSlip; }
    top { type zeroGradient; }
    sides { type noSlip; }
    frontAndBack { type empty; }
}
X
} > $c/0/U
{ hdr dictionary fvOptions; cat <<'X'
massSource { type patchCellsSource; species CH4; }
heatSource { type patchCellsSource; he h; }
X
} > $c/constant/fvOptions
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    of=$WORK/of
    makeCase "$of" 1
    (cd "$of" && blockMesh > log.blockMesh 2>&1 && rhoReactingFoam > log.run 2>&1) ||
        { echo "OpenFOAM v2412 failed (see $of)"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF/$END"
    for f in $FIELDS_LIST absorbedMassCH4; do cp "$of/$END/$f" "$REF/$END/"; done
    echo "references written to $REF"
    exit 0
fi

# The adsorbed mass lives on the ground patch (cells are zero).
compareMass() {  # <vela time dir> <reference time dir>
    python3 - "$1/absorbedMassCH4" "$2/absorbedMassCH4" <<'PY'
import re, sys
def base(path):
    s = open(path).read()
    b = s[s.index("boundaryField"):]
    b = b[re.search(r"\bbase\s*\{", b).end():]
    m = re.search(r"value\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(([^)]*)\)", b[: b.index("}")])
    return [float(x) for x in m.group(2).split()]
a, r = base(sys.argv[1]), base(sys.argv[2])
d = max(abs(x - y) for x, y in zip(a, r)) / max(abs(y) for y in r)
ok = len(a) == len(r) and d < 1e-12
print(f"  absorbedMassCH4 on base: {len(a)} faces, rel {d:.2e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
}

runCase() {
    local c=$1
    shift
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -case . "$@" > log.run 2>&1) ||
        { echo "vela failed in $c"; tail -20 "$c/log.run"; return 1; }
}

fail=0
c=$WORK/case
makeCase "$c" 1
if runCase "$c" -strict; then
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
    compareMass "$c/$END" "$REF/$END" || fail=1
else
    fail=1
fi
# The same on 2 processors, each with part of the sorbing wall:
# patchCellsSource must put each face's source on its own face cell in the
# processor meshes too (reconstructed, same reference). Skipped where mpirun
# is missing.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    cp=$WORK/parallel
    makeCase "$cp" 1
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method simple;' 'coeffs { n (2 1 1); delta 0.001; }' > "$cp/system/decomposeParDict"
    if (cd "$cp" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.run 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1); then
        echo "== 2 processors, reconstructed"
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$cp/$END" "$REF/$END" "$TOL" $FIELDS_LIST || fail=1
    else
        echo "decomposed vela failed"; tail -20 "$cp"/log.*; fail=1
    fi
fi
ctl=$WORK/control
makeCase "$ctl" 1.2
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$ctl/$END" "$REF/$END" "$TOL" $FIELDS_LIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control (kabs 1 -> 1.2) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "must-fail control (kabs 1 -> 1.2): FAIL as required"
    fi
else
    fail=1
fi
# OpenFOAM v2606 allowDesorption false: the ground starts above its
# equilibrium (mass 0.5), so it would desorb; v2606 keeps the rate at zero.
# Against stored v2606 results (CH4, N2, T and p: the flow is then only
# round-off, ~1e-10 m/s); must-fail control: allowDesorption true.
REF26="$HERE/data/v2412Sorption/v2606NoDesorption"
c26=$WORK/v2606
VER=v2606 makeCase "$c26" 1 "mass uniform 0.5; allowDesorption false;"
if runCase "$c26" -strict; then
    echo "== v2606 allowDesorption false"
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c26/$END" "$REF26/$END" "$TOL" CH4 N2 T p || fail=1
else
    fail=1
fi
c26c=$WORK/v2606control
VER=v2606 makeCase "$c26c" 1 "mass uniform 0.5; allowDesorption true;"
if runCase "$c26c" && ! python3 "$FIELDS" "$c26c/$END" "$REF26/$END" "$TOL" CH4 N2 T p > "$c26c/compare.log" 2>&1; then
    echo "must-fail control (allowDesorption true): FAIL as required"
else
    echo "must-fail control (allowDesorption true) PASSED or did not run"; fail=1
fi
if [ $fail = 0 ]; then
    echo "v2412 sorption validation: PASS"
else
    echo "v2412 sorption validation: FAIL"
    exit 1
fi
