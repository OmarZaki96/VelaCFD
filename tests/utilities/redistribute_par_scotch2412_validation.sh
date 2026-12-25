#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's `redistributePar -decompose -parallel` with method scotch
# (as the mesh/parallel/cavity tutorial runs it): the split is v2412's
# single-threaded scotch, and the processor files are written in v2412
# form (procAddressing as a mapDistributePolyMesh with every sub-list on one
# line and the communicator after the flips). The files of every processor
# (from the FoamFile line on) must be identical to the ones v2412 wrote for
# the same synthetic case ("cyclic" from make_decompose_par2412_cases.py,
# meshed by `vela blockMesh`, numberOfSubdomains 2 and 3), stored gzipped in
# tests/utilities/data/redistributeParScotch2412 (CI has no v2412; make the
# reference with SCOTCH_PTHREAD_NUMBER=1, as v2412 scotch is repeatable only
# on one thread). Step "thermo" gives T two libthermoTools conditions
# (generic in v2412's redistributePar) and reconstructs 0/T back from the
# processors. Must-fail control: the case with one vertex moved by 0.01.
# MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/redistribute_par_scotch2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "redistribute_par_scotch2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: redistribute_par_scotch2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/redistributeParScotch2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

REDIST=("$BUILD/vela" redistributePar)
[ "${MAKE_REFERENCE:-}" = 1 ] && REDIST=(redistributePar)
export SCOTCH_PTHREAD_NUMBER=1
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
STEPS="np2 np3 thermo"

run() {  # generated cases dir, out dir
    local g=$1 o=$2 s c n
    mkdir -p "$o"
    for s in $STEPS; do
        n=${s#np}
        [ "$s" = thermo ] && n=2
        c=$o/$s.case
        rm -rf "$c" && cp -r "$g/cyclic" "$c"
        # (v2412's redistributePar does not link libthermoTools: these are
        # generic there, their entries as read and the value last.)
        [ "$s" = thermo ] && python3 - "$c/0/T" << 'EOP'
import sys
p = sys.argv[1]
s = open(p).read()
s = s.replace("bottom { type fixedValue; value uniform 310; }",
              "bottom { type compressible::turbulentTemperatureRadCoupledMixed; value uniform 310; "
              "Tnbr T; kappaMethod solidThermo; thicknessLayers (0.001 0.002); kappaLayers (0.0005 2); }")
s = s.replace("front { type zeroGradient; }",
              "front { type lumpedMassWallTemperature; kappaMethod fluidThermo; Cp 100; mass 10; "
              "value uniform 305; }")
open(p, "w").write(s)
EOP
        rm -rf "$c/0/finite-area" "$c/system/finite-area"
        # (redistributePar v2412 reads system/fvSchemes in full.)
        cat >> "$c/system/fvSchemes" << 'EOS'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOS
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            "numberOfSubdomains $n;" 'method scotch;' > "$c/system/decomposeParDict"
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || return 1
        rm -f "$c/args" "$c/blockArgs" "$c/faMesh" "$c/post.py"
        (cd "$c" && $MPIRUN -np "$n" "${REDIST[@]}" -decompose -parallel -fileHandler uncollated \
            > log.redistributePar 2>&1) || return 1
        if [ "$s" = thermo ]; then
            # Then back to one case: 0/T rebuilt from the processors.
            mv "$c/0" "$c/0.orig_keep"
            (cd "$c" && $MPIRUN -np "$n" "${REDIST[@]}" -reconstruct -withZero -parallel \
                -fileHandler uncollated > log.reconstruct 2>&1) || return 1
        fi
        (cd "$c" && find processor* 0/T -type f 2> /dev/null | LC_ALL=C sort | while read -r f; do
            echo "== $f"
            sed -n '/^FoamFile/,$p' "$f"
        done) < /dev/null > "$o/$s"
    done
}

rm -rf "$WORK/cases" "$WORK/control"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/control" 2.51 > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v redistributePar > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out"
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if [ -f "$1/$s" ] && cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from v2412's"; r=1
        fi
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" || { echo "vela failed"; tail -n 5 "$WORK"/out/*.case/log.redistributePar; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (one vertex of \"cyclic\" moved by 0.01)"
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== redistributeParScotch2412 validation: PASS"; else echo "== redistributeParScotch2412 validation: FAIL"; exit 1; fi
