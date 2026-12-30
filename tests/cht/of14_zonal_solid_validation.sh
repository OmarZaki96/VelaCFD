#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 14 zonalMixture solids (foamMultiRun, one solid
# region) against stored OpenFOAM 14 results. A 2-D bar of steel and copper
# (two cellZones from blockMesh; the copper block skewed and graded, so the
# mesh is non-orthogonal), 400 K on the left, an externalTemperature wall
# (h 2000, Ta 280) on the right, 20 steps of 0.1 s with one non-orthogonal
# corrector.
#   zonal  heSolidThermo zonalMixture (zones steel, copper): each zone its
#          own rho, Cv and kappa; the energy equation is
#          -fvc::laplacian(kappa, T) - fvm::laplacianCorrection(kappa/Cv, e);
#   pure   the same bar as one pureMixture steel: the solid module corrects
#          the thermo after each non-orthogonal corrector.
# Vela and OpenFOAM 14 agree to 1e-15 here, tolerance 1e-10. Must-fail
# control: steel kappa 80.4 -> 81.
#   zonal_par  the zonal bar on 2 processors (simple 2 1 1, so the steel and
#          copper boundary lies on the processor boundary): vela decomposePar
#          -allRegions, mpirun -np 2 vela -parallel, vela reconstructPar,
#          against OpenFOAM 14's own 2-processor run of the same split
#          (reference zonal_par). That run differs from the serial one by
#          0.06 K next to the processor boundary, because OpenFOAM 14 takes a
#          processor face's material from its own side (patchFaceComposition
#          = the face owner's zone): kappa and Cv there are the own zone's,
#          the face e before the first solution is the own zone's e(T), and
#          after it the face T is the own zone's T of the neighbour's e.
#          Skipped without mpirun or an MPI build.
#
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the stored reference.
#
# Usage: tests/cht/of14_zonal_solid_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of14_zonal_solid_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_zonal_solid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14ZonalSolid"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ZONAL_TOL:-1e-10}
CASES=${VELA_ZONAL_CASES:-zonal pure}
END=2
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

material() {  # name rho Cv kappa
    printf '%s\n{\n    specie { molWeight 1; }\n    equationOfState { rho %s; }\n' "$1" "$2"
    printf '    thermodynamics { hf 0; Cv %s; }\n    transport { kappa %s; }\n}\n' "$3" "$4"
}

setUp() {  # dir case [steel kappa]
    local c=$1 k=$2 ks=${3:-80.4}
    rm -rf "$c"; mkdir -p "$c/0/solid" "$c/constant/solid" "$c/system/solid"
    { printf '/* OpenFOAM: https://openfoam.org  Version:  14 */\n'
      header dictionary controlDict
      cat <<EOF2
regionSolvers { solid solid; }
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.1;
writeControl timeStep; writeInterval 20; writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false;
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSolution; echo 'PIMPLE { nOuterCorrectors 1; }'; } > "$c/system/fvSolution"
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 0.01;
vertices
(
    (0 0 0) (5 0 0) (10 0 0) (0 5 0) (6 5 0) (10 5 0)
    (0 0 1) (5 0 1) (10 0 1) (0 5 1) (6 5 1) (10 5 1)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) steel (8 6 1) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) copper (6 6 1) simpleGrading (2 1 1)
);
boundary
(
    hot { type wall; faces ((0 6 9 3)); }
    cooled { type wall; faces ((2 5 11 8)); }
    sides { type wall; faces ((0 1 7 6) (1 2 8 7) (3 9 10 4) (4 10 11 5)); }
    frontAndBack { type empty; faces ((0 3 4 1) (1 4 5 2) (6 7 10 9) (7 8 11 10)); }
);
EOF2
    } > "$c/system/solid/blockMeshDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/solid/fvSchemes"
    { header dictionary fvSolution
      echo 'solvers { "e.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; } }'
      echo 'PIMPLE { nNonOrthogonalCorrectors 1; }'
    } > "$c/system/solid/fvSolution"
    { header dictionary physicalProperties
      if [ "$k" = zonal ]; then
          printf 'thermoType\n{\n    type heSolidThermo; mixture zonalMixture; transport constIsoSolid; thermo eConst;\n'
          printf '    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;\n}\n'
          echo 'zones (steel copper);'
          material steel 7874 449.458 "$ks"
          material copper 8935 384.603 401
      else
          printf 'thermoType\n{\n    type heSolidThermo; mixture pureMixture; transport constIsoSolid; thermo eConst;\n'
          printf '    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;\n}\n'
          material mixture 7874 449.458 "$ks"
      fi
    } > "$c/constant/solid/physicalProperties"
    { header volScalarField T
      cat <<'EOF2'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    hot { type fixedValue; value uniform 400; }
    cooled { type externalTemperature; h uniform 2000; Ta uniform 280; value uniform 300; }
    sides { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF2
    } > "$c/0/solid/T"
    { header volScalarField p
      cat <<'EOF2'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 1e5;
boundaryField { ".*" { type calculated; value uniform 1e5; } frontAndBack { type empty; } }
EOF2
    } > "$c/0/solid/p"
}

decomposeDict() {  # dir
    { header dictionary decomposeParDict
      echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }'
    } > "$1/system/decomposeParDict"
    cp "$1/system/decomposeParDict" "$1/system/solid/"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        rm -rf "${REF:?}/$k"; mkdir -p "$REF/$k"
        setUp "$WORK/ref-$k" "$k"
        (cd "$WORK/ref-$k" && blockMesh -region solid > log.blockMesh 2>&1 && foamMultiRun > log.foamMultiRun 2>&1) ||
            { tail -20 "$WORK/ref-$k"/log.*; echo "OpenFOAM failed ($k)"; exit 1; }
        gzip -9 -n -c "$WORK/ref-$k/$END/solid/T" > "$REF/$k/T.gz"
        gzip -9 -n -c "$WORK/ref-$k/constant/solid/polyMesh/points" > "$REF/$k/points.gz"
    done
    # zonal_par: OpenFOAM 14 on the zonal case's 2-processor split.
    c="$WORK/ref-zonal_par"
    rm -rf "${REF:?}/zonal_par"; mkdir -p "$REF/zonal_par"
    setUp "$c" zonal
    decomposeDict "$c"
    (cd "$c" && blockMesh -region solid > log.blockMesh 2>&1 && decomposePar -allRegions > log.decomposePar 2>&1 &&
        mpirun --oversubscribe -np 2 foamMultiRun -parallel > log.foamMultiRun 2>&1 &&
        reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) ||
        { tail -20 "$c"/log.*; echo "OpenFOAM failed (zonal_par)"; exit 1; }
    gzip -9 -n -c "$c/$END/solid/T" > "$REF/zonal_par/T.gz"
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

runVela() {  # dir case
    (cd "$1" && "$BUILD/vela" blockMesh -region solid > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$2/points.gz" > constant/solid/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for k in $CASES; do
    r="$WORK/reference-$k/$END"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    gunzip -c "$REF/$k/T.gz" > "$r/T"
    setUp "$WORK/case-$k" "$k"
    runVela "$WORK/case-$k" "$k"
    if python3 "$FIELDS" "$WORK/case-$k/$END/solid" "$r" "$TOL" T; then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    setUp "$WORK/control-$k" "$k" 81
    runVela "$WORK/control-$k" "$k"
    if python3 "$FIELDS" "$WORK/control-$k/$END/solid" "$r" "$TOL" T > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED ($k): the comparison cannot see the change"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done
if [[ " $CASES " == *" zonal "* ]]; then
    if [ -z "${MPIRUN:-}" ]; then
        MPIRUN="mpirun --oversubscribe"
        [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    fi
    mkdir -p "$WORK/none"
    if ! command -v mpirun > /dev/null; then
        echo "== zonal_par: SKIPPED (mpirun not found)"
    elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
        echo "== zonal_par: SKIPPED (VelaCFD built without MPI)"
    else
        r="$WORK/reference-zonal_par/$END"
        rm -rf "$WORK/reference-zonal_par"; mkdir -p "$r"
        gunzip -c "$REF/zonal_par/T.gz" > "$r/T"
        for k in par control_par; do
            c="$WORK/case-zonal_$k"
            if [ "$k" = par ]; then setUp "$c" zonal; else setUp "$c" zonal 81; fi
            decomposeDict "$c"
            (cd "$c" && "$BUILD/vela" blockMesh -region solid > log.blockMesh 2>&1 &&
                gunzip -c "$REF/zonal/points.gz" > constant/solid/polyMesh/points &&
                "$BUILD/vela" decomposePar -allRegions > log.decomposePar 2>&1 &&
                $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
                "$BUILD/vela" reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) ||
                { tail -n 20 "$c"/log.*; echo "FAIL zonal_$k (run)"; fail=1; continue; }
        done
        if python3 "$FIELDS" "$WORK/case-zonal_par/$END/solid" "$r" "$TOL" T; then
            echo "PASS zonal_par"
        else
            echo "FAIL zonal_par"; fail=1
        fi
        if python3 "$FIELDS" "$WORK/case-zonal_control_par/$END/solid" "$r" "$TOL" T > "$WORK/control_par.log" 2>&1; then
            cat "$WORK/control_par.log"; echo "must-fail control PASSED (zonal_par)"; fail=1
        else
            echo "PASS must-fail control (zonal_par)"
        fi
    fi
fi
[ "$fail" = 0 ] && echo "== OpenFOAM 14 zonalMixture solid validation: PASS" ||
    { echo "== OpenFOAM 14 zonalMixture solid validation: FAIL"; exit 1; }
