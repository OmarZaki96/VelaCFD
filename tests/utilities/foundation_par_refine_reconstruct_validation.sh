#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 13's reconstructPar on a decomposed run with the refiner: the
# processor meshes changed topology at 0.05 and 0.07 (0.06 uses 0.05's), so
# reconstructPar rebuilds the complete mesh at each of those times and
# writes its hexRef8 data: cellLevel and pointLevel through the addressing,
# the processors' refinementHistory files merged (split entries offset by
# the processors before, compacted as written); no level0Edge (OpenFOAM
# 13's decomposed solver writes that in the case itself). The processor
# patches were
# re-read with polyMesh::readUpdate, so the complete patches have no groups
# but a constraint type's own. Input: OpenFOAM 13's own 2-processor run of a
# box with the refiner (stored in tests/utilities/data/foundationParRefine,
# the time directories' processor addressing removed as its solver leaves
# them). The case's files (from their FoamFile line on) and the log from
# "Create time" on must be identical to OpenFOAM 13's. Before this, Vela
# refused to reconstruct a mesh with a refinementHistory.
#
# Must-fail control: one cell level changed on processor 1 at 0.05.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation_par_refine_reconstruct_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_par_refine_reconstruct_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_par_refine_reconstruct_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationParRefine"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

run() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" reconstructPar > log.reconstructPar 2>&1) || { tail -n 5 "$c/log.reconstructPar"; return 1; }
    # (the complete times and the processor addressing written back)
    local p t extra=()
    for p in 0 1; do
        for t in 0.05 0.07; do
            for f in cell face point; do extra+=("processor$p/$t/polyMesh/${f}ProcAddressing"); done
        done
    done
    python3 "$HERE/case_bundle.py" "$c" "$o/files" 0.05 0.06 0.07 "${extra[@]}"
    sed -n '/^Create time/,$p' "$c/log.reconstructPar" > "$o/log"
}
fresh() {  # dir
    rm -rf "${1:?}"; mkdir -p "$1"; tar -xzf "$DATA/input.tar.gz" -C "$1"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v reconstructPar >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    fresh "$WORK/ref"
    run "$WORK/ref" "$WORK/ref-out"
    gzip -9n -c "$WORK/ref-out/files" > "$DATA/files.gz"
    gzip -9n -c "$WORK/ref-out/log" > "$DATA/log.gz"
    echo "reference written to $DATA"
    exit 0
fi

compare() {  # out dir -> 0 when the files and the log match
    local r=0 s
    for s in files log; do
        if cmp -s <(gunzip -c "$DATA/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differ from OpenFOAM 13's"; r=1
        fi
    done
    return $r
}

fail=0
fresh "$WORK/case"
run "$WORK/case" "$WORK/out" || { echo "FAIL: vela reconstructPar failed"; exit 1; }
if compare "$WORK/out"; then echo "PASS reconstructed refining run"; else echo "FAIL reconstructed refining run"; fail=1; fi

echo "== must-fail control (one cell level changed on processor 1 at 0.05)"
fresh "$WORK/control"
python3 - "$WORK/control/processor1/0.05/polyMesh/cellLevel" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
i = s.index("\n(\n", s.index("FoamFile"))
m = re.compile(r"\n(\d+)\n").search(s, i)
s = s[:m.start(1)] + str(int(m.group(1)) + 1) + s[m.end(1):]
open(p, "w").write(s)
PY
run "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log" 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the cell levels"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundationParRefine validation: PASS"; else echo "== foundationParRefine validation: FAIL"; exit 1; fi
