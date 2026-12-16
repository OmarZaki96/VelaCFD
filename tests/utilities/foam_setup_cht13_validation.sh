#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela foamSetupCHT` (OpenFOAM 13's foamSetupCHT) against the output
# OpenFOAM 13 wrote for the same synthetic case, stored gzipped in
# tests/utilities/data/foamSetupCHT13 (CI has no OpenFOAM 13). The case
# (made here) has five regions in constant/materialProperties: fluid,
# solid, solid, isothermalFluid (no system template) and solid, so the
# -nonConformalCouples template has fluid-solid and solid-solid couples and
# stops at the first pair of two non-solid regions; a region file that
# already exists is overwritten by its template.
#
# Both runs (plain, then -nonConformalCouples on a fresh copy) must give
# the log from "Create time" on, system/regionSolvers, the couples
# dictionary from its FoamFile line on and the list of every file under
# 0, constant and system with its checksum, all identical. Must-fail
# control: one region's solver changed must FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foam_setup_cht13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foam_setup_cht13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foam_setup_cht13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foamSetupCHT13"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # class location object
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    location    "%s";\n    object      %s;\n}\n\n' "$1" "$2" "$3"
}
make() {  # case dir
    local c=$1 r n s m f
    rm -rf "$c"
    mkdir -p "$c/system" "$c/constant"
    { header dictionary system controlDict
      printf 'startFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\n'
      printf 'writeControl timeStep;\nwriteInterval 1;\nwriteFormat ascii;\nwritePrecision 6;\n'
      printf 'writeCompression off;\ntimeFormat general;\ntimePrecision 6;\n'; } > "$c/system/controlDict"
    { header dictionary constant materialProperties
      for r in air:fluid:air heater:solid:copper plate:solid:aluminium water:isothermalFluid:water wall:solid:copper; do
          IFS=: read -r n s m <<< "$r"
          printf '%s\n{\n    solver          %s;\n    material        %s;\n}\n\n' "$n" "$s" "$m"
      done; } > "$c/constant/materialProperties"
    for r in air heater plate water wall; do mkdir -p "$c/constant/$r/polyMesh"; echo "(points of $r)" > "$c/constant/$r/polyMesh/points"; done
    echo "old g" > "$c/constant/air/g"
    for f in 0/fluid/U 0/fluid/T 0/fluid/p 0/solid/T 0/isothermalFluid/U constant/fluid/g constant/isothermalFluid/g \
             system/fluid/fvSchemes system/fluid/fvSolution system/solid/fvSchemes system/solid/fvSolution \
             materials/air/physicalProperties materials/air/momentumTransport materials/copper/physicalProperties \
             materials/aluminium/physicalProperties materials/water/physicalProperties materials/water/momentumTransport; do
        mkdir -p "$c/templates/$(dirname "$f")"
        printf '// template %s\nvalue %s;\n' "$f" "${#f}" > "$c/templates/$f"
    done
    mkdir -p "$c/templates/constant/solid"
}
body() { sed -n '/^FoamFile/,$p'; }
logBody() { sed -n '/^Create time/,$p'; }
tree() {  # case dir -> every directory, and every file with its checksum
    (cd "$1" && find 0 constant system | LC_ALL=C sort | while IFS= read -r f; do
        if [ -d "$f" ]; then echo "directory  $f"; else md5sum "$f"; fi
    done)
}

CMD=("$BUILD/vela" foamSetupCHT)
[ "${MAKE_REFERENCE:-}" = 1 ] && CMD=(foamSetupCHT)
run() {  # case dir, name, options
    local c=$1 n=$2; shift 2
    (cd "$c" && "${CMD[@]}" "$@" > "log.$n" 2>&1)
}
outputs() {  # case dir, name -> the compared texts, one file per kind, in $1/out.<name>
    local c=$1 n=$2
    logBody < "$c/log.$n" > "$c/out.$n.log"
    cat "$c/system/regionSolvers" > "$c/out.$n.regionSolvers"
    if [ -f "$c/system/createNonConformalCouplesDict" ]; then body < "$c/system/createNonConformalCouplesDict"; fi > "$c/out.$n.couples"
    tree "$c" | grep -v ' system/createNonConformalCouplesDict$' > "$c/out.$n.tree"
}
KINDS="log regionSolvers couples tree"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamSetupCHT >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for n in plain couples; do
        make "$WORK/$n"
        opts=(); [ $n = couples ] && opts=(-nonConformalCouples)
        run "$WORK/$n" $n "${opts[@]}" || { echo "OpenFOAM failed ($n)"; exit 1; }
        outputs "$WORK/$n" $n
        for k in $KINDS; do gzip -9n < "$WORK/$n/out.$n.$k" > "$REF/$n.$k.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # case dir, name -> 0 when every output matches
    local r=0 k
    for k in $KINDS; do
        if ! cmp -s <(gunzip -c "$REF/$2.$k.gz") "$1/out.$2.$k"; then
            echo "  $2 $k differs:"; diff <(gunzip -c "$REF/$2.$k.gz") "$1/out.$2.$k" | head -6 || true; r=1
        fi
    done
    return $r
}

fail=0
for n in plain couples; do
    make "$WORK/$n"
    opts=(); [ $n = couples ] && opts=(-nonConformalCouples)
    if run "$WORK/$n" $n "${opts[@]}" && outputs "$WORK/$n" $n && compare "$WORK/$n" $n; then
        echo "PASS $n"
    else
        echo "FAIL $n"; tail -5 "$WORK/$n/log.$n"; fail=1
    fi
done

# Must-fail control: the plate region's solver changed.
ctl="$WORK/control"
make "$ctl"
sed -i '/^plate/,/^}/s/solver          solid;/solver          fluid;/' "$ctl/constant/materialProperties"
if run "$ctl" couples -nonConformalCouples && outputs "$ctl" couples && compare "$ctl" couples > /dev/null; then
    echo "control (plate solver fluid) unexpectedly PASSED"; fail=1
else
    echo "control (plate solver fluid) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "foamSetupCHT13 validation PASSED"; else echo "foamSetupCHT13 validation FAILED"; exit 1; fi
