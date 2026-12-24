#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412 chtMultiRegionFoam's coupled energy
# solve: compressible::turbulentTemperatureRadCoupledMixed with useImplicit
# true puts every region's energy equation into one matrix (each pair of
# coupled faces becomes a face between the two regions' cells), solved once
# per outer corrector. OpenFOAM v1912, which CI installs, has no such
# option, so the runs are compared with temperatures that OpenFOAM v2412
# computed for the same case, stored in tests/cht/data/implicitCouplingV2412
# (both regions' T at 100 s and 200 s, 17 digits).
#
# Case (tests/cht/make_implicit_coupling_v2412_case.py): a solid and a
# constant-density gas side by side, each region's mesh from its own
# blockMesh, the gas split by a cyclic baffle pair; walls at 350 K and
# 330 K, 10 s steps so the heat crosses the interface within a few steps.
#
# Cases:
#   implicit   useImplicit true vs the v2412 reference
#   explicit   useImplicit false (the region-by-region solve, with the cyclic
#              baffle in the gas region) vs its own v2412 reference
#   decomposed implicit  the implicit case on 2 processors vs the same
#              reference (skipped without mpirun or OpenFOAM's decomposePar)
# Must-fail control: the explicit run against the implicit reference must
# FAIL (the two couplings differ by about 4% of the temperature rise); the
# same for the decomposed explicit run.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/cht/implicit_coupling_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "implicit_coupling_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: implicit_coupling_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/implicitCouplingV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
MAKE="$HERE/make_implicit_coupling_v2412_case.py"
TOL=${VELA_IC_TOL:-1e-9}
TIMES="100 200"
REGIONS="leftSolid rightFluid"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

makeCase() {  # dir implicit|explicit
    rm -rf "${1:?}"
    python3 "$MAKE" "$1" "$2"
}

meshCase() {  # dir mesher
    for r in $REGIONS; do
        (cd "$1" && $2 -region "$r" > "log.blockMesh.$r" 2>&1)
    done
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v chtMultiRegionFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    for m in implicit explicit; do
        of="$WORK/v2412-$m"
        makeCase "$of" "$m"
        meshCase "$of" blockMesh
        (cd "$of" && chtMultiRegionFoam > log.chtMultiRegionFoam 2>&1)
        for t in $TIMES; do
            for r in $REGIONS; do
                mkdir -p "$REF/$m/$t/$r"
                cp "$of/$t/$r/T" "$REF/$m/$t/$r/"
            done
        done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "$WM_PROJECT_VERSION"))"
    exit 0
fi

echo "== work dir: $WORK"
fail=0
compare() {  # name run-dir reference-name
    local ok=0
    echo "-- $1"
    for t in $TIMES; do
        for r in $REGIONS; do
            python3 "$FIELDS" "$2/$t/$r" "$REF/$3/$t/$r" "$TOL" T@300 || ok=1
        done
    done
    return $ok
}

for m in implicit explicit; do
    run="$WORK/$m"
    makeCase "$run" "$m"
    meshCase "$run" "$BUILD/vela blockMesh"
    (cd "$run" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed ($m)"; tail -20 "$run/log.vela"; exit 1; }
    if [ "$m" = implicit ] && ! grep -q "Solving energy coupled regions" "$run/log.vela"; then
        echo "implicit: no coupled energy solve in the log"; fail=1
    fi
    if compare "$m" "$run" "$m"; then echo "$m: PASS"; else echo "$m: FAIL"; fail=1; fi
done

# Decomposed runs (2 processors, split along the interface so that both
# sides of every coupled face stay on one processor, as v2412 requires):
# each processor assembles its regions' energies into one matrix, with the
# processor faces as interfaces. OpenFOAM's decomposePar/reconstructPar
# split and merge the regions; skipped without them or without MPI.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
decomposed() {  # implicit|explicit -> run dir
    local run="$WORK/decomposed-$1"
    makeCase "$run" "$1"
    meshCase "$run" "$BUILD/vela blockMesh"
    for d in system $(for r in $REGIONS; do echo "system/$r"; done); do
        mkdir -p "$run/$d"
        cat > "$run/$d/decomposeParDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (1 2 1); delta 0.001; }
EOF
    done
    (cd "$run" && decomposePar -allRegions > log.decomposePar 2>&1) || { echo "decomposePar failed ($1)"; return 1; }
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$run" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
        { echo "vela decomposed run failed ($1)"; tail -20 "$run/log.vela"; return 1; }
    (cd "$run" && reconstructPar -allRegions > log.reconstructPar 2>&1) || { echo "reconstructPar failed ($1)"; return 1; }
}
if ! command -v mpirun > /dev/null || ! command -v decomposePar > /dev/null; then
    echo "-- decomposed: SKIPPED (mpirun or decomposePar not found)"
else
    for m in implicit explicit; do
        decomposed "$m" || fail=1
    done
    if [ -d "$WORK/decomposed-implicit/200" ]; then
        if ! grep -q "Solving energy coupled regions" "$WORK/decomposed-implicit/log.vela"; then
            echo "decomposed implicit: no coupled energy solve in the log"; fail=1
        fi
        if compare "decomposed implicit (2 processors)" "$WORK/decomposed-implicit" implicit; then
            echo "decomposed implicit: PASS"
        else
            echo "decomposed implicit: FAIL"; fail=1
        fi
        echo "-- control: decomposed explicit run against the implicit reference (must FAIL)"
        if compare control "$WORK/decomposed-explicit" implicit > "$WORK/control-decomposed.log" 2>&1; then
            echo "control: PASSED but must FAIL"; fail=1
        else
            echo "control: FAILED as it must"
        fi
    fi
fi

echo "-- control: explicit run against the implicit reference (must FAIL)"
if compare control "$WORK/explicit" implicit > "$WORK/control.log" 2>&1; then
    echo "control: PASSED but must FAIL"; fail=1
else
    echo "control: FAILED as it must"
fi

[ $fail = 0 ] && echo "implicitCouplingV2412: ALL PASS" || { echo "implicitCouplingV2412: FAILURES"; exit 1; }
