#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# surfaceFieldValue on a cyclic patch, against OpenFOAM v2412 (serial and on
# 2 processors). Case: an own interFoam sloshing tank in a 60-degree sector
# whose sides are a rotational cyclic pair (10 steps of 2 ms).
#   side:  sum of the fluxes alphaPhi0.water and phi over side0. A coupled
#          patch's flux lives on its coupled internal faces; Vela 0.12 read
#          the patch's inactive boundary copies and wrote 0, and could not
#          find interFoam's alphaPhi0.water at all.
#   sideA: areaAverage of alpha.water, p_rgh and U (volume fields) there.
# Tolerance: 1e-8 of each column's largest reference value. Every column
# of the references is checked to be non-zero, so a zero result fails.
#
# Usage: tests/functionObjects/coupled_patch_surface_value_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "coupled_patch_surface_value_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: coupled_patch_surface_value_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/coupledPatchSurfaceValue"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
MPIRUN=${MPIRUN:-mpirun}
MPIFLAGS=${MPIFLAGS:---oversubscribe}

cmp_dat() {
    python3 - "$1" "$2" <<'PY'
import os, re, sys
ref, got = sys.argv[1], sys.argv[2]
num = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?')
bad = []
for f in ('side', 'sideA'):
    p = os.path.join(ref, f, 'surfaceFieldValue.dat')
    q = os.path.join(got, f, '0', 'surfaceFieldValue.dat')
    if not os.path.isfile(q):
        bad.append('missing ' + q)
        continue
    hp = [l for l in open(p) if l.startswith('# Time')]
    hq = [l for l in open(q) if l.startswith('# Time')]
    if [h.split() for h in hp] != [h.split() for h in hq]:
        bad.append(f'{f}: header {hq} vs {hp}')
    A = [num.findall(l) for l in open(p) if l.strip() and not l.startswith('#')]
    B = [num.findall(l) for l in open(q) if l.strip() and not l.startswith('#')]
    if len(A) != len(B) or any(len(x) != len(y) for x, y in zip(A, B)):
        bad.append(f'{f}: layout {len(B)} rows vs {len(A)}')
        continue
    for c in range(1, len(A[0])):
        scale = max(abs(float(r[c])) for r in A)
        if scale == 0:
            bad.append(f'{f}: reference column {c} is zero')
            continue
        worst = max(abs(float(x[c]) - float(y[c])) for x, y in zip(A, B)) / scale
        print(f'  {f} column {c}: worst {worst:.2e} of {scale:.3e}')
        if worst > 1e-8:
            bad.append(f'{f}: column {c} off by {worst:.2e}')
for b in bad:
    print('  FAIL ' + b)
sys.exit(1 if bad else 0)
PY
}

setup() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1"
    (cd "$1/case" && cp 0/alpha.water.orig 0/alpha.water && "$VELA" blockMesh > log.blockMesh 2>&1 &&
        "$VELA" setFields > log.setFields 2>&1) || { echo "mesh/setFields failed ($1)"; exit 1; }
}

echo "== serial"
setup "$WORK/serial"
(cd "$WORK/serial/case" && "$VELA" > log.vela 2>&1) || { tail -20 "$WORK/serial/case/log.vela"; exit 1; }
cmp_dat "$REF/ref/serial" "$WORK/serial/case/postProcessing"

echo "== 2 processors"
setup "$WORK/np2"
(cd "$WORK/np2/case" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN $MPIFLAGS -np 2 "$VELA" -parallel > log.vela 2>&1) || { tail -20 "$WORK/np2/case/log.vela"; exit 1; }
cmp_dat "$REF/ref/np2" "$WORK/np2/case/postProcessing"
echo "PASS coupled_patch_surface_value_validation.sh"
