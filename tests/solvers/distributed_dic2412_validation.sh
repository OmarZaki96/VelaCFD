#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's distributedDIC and distributedDILU
# preconditioners, the parProfiling wrapper solver and the parProfiling
# function object (the v2412 tutorial IO/cavity_parProfiling uses all
# three). VelaCFD runs distributedDIC/DILU as its DIC/DILU (factorised
# within each processor, so iteration counts differ from v2412's, with a
# notice) and parProfiling as its baseSolver without MPI timings. With
# tight linear tolerances the answers must agree with what OpenFOAM v2412
# computed (stored in tests/solvers/data/distributedDIC2412.tar.gz).
#
#   cavity  v1912's icoFoam cavity with a v2412 banner, decomposed by
#           VelaCFD's decomposePar over 4 processors (simple 2 2 1);
#           p: parProfiling with baseSolver PCG and distributedDIC,
#           U: PBiCGStab with distributedDILU, both to 1e-13 (relTol 0);
#           parProfiling function object; 10 steps with icoFoam -parallel
#
# Compared: U and p of each processor at the last time within 1e-9 of their
# largest value, and the solver names in the log (distributedDICPCG,
# distributedDILUPBiCGStab, as v2412 prints them). Must-fail controls: an
# unknown preconditioner name is refused, and the same case solved to
# relTol 0.5 differs from the reference.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/distributed_dic2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "distributed_dic2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: distributed_dic2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v foamDictionary >/dev/null || { echo "OpenFOAM is not sourced (foamDictionary not found)"; exit 1; }
COMPARE="$HERE/compare_fields.py"
REF="$HERE/data/distributedDIC2412.tar.gz"
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
export VELA_SOLVER_SELECTION=exact
FIELDS="U p"
T=0.05

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity/cavity/0" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set VELA_V1912_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

banner() {
    python3 - "$1/system/controlDict" "$2" <<'PY'
import sys
p, ver = sys.argv[1], sys.argv[2]
s = open(p).read()
banner = ("/*--------------------------------*- C++ -*----------------------------------*\\\n"
          "| Version:  v%s |\n"
          "\\*---------------------------------------------------------------------------*/\n" % ver)
open(p, "w").write(banner + s[s.index("FoamFile"):])
PY
}

# prepare <dir> <p preconditioner> <relTol>
prepare() {
    local c=$1 pre=$2 rel=$3
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity/0" "$TUT/incompressible/icoFoam/cavity/cavity/constant" \
        "$TUT/incompressible/icoFoam/cavity/cavity/system" "$c/"
    chmod -R u+w "$c"
    local p="{ solver parProfiling; baseSolver PCG; preconditioner { preconditioner $pre; coupled true; } tolerance 1e-13; relTol $rel; maxIter 5000; }"
    fd -entry solvers/p -set "$p" "$c/system/fvSolution"
    fd -entry solvers/pFinal -set "$p" "$c/system/fvSolution"
    fd -entry solvers/U -set "{ solver PBiCGStab; preconditioner distributedDILU; tolerance 1e-13; relTol $rel; maxIter 5000; }" "$c/system/fvSolution"
    fd -entry endTime -set $T "$c/system/controlDict"
    fd -entry writeInterval -set 10 "$c/system/controlDict"
    fd -entry writePrecision -set 16 "$c/system/controlDict"
    fd -entry functions -set "{ profiling { type parProfiling; libs (utilityFunctionObjects); executeControl onEnd; writeControl none; } }" "$c/system/controlDict"
    banner "$c" 2412
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (2 2 1); delta 0.001; }\n' \
        > "$c/system/decomposeParDict"
    (cd "$c" && "$BUILD/vela" blockMesh -case . > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar -case . > log.decomposePar 2>&1) ||
        { echo "mesh or decomposition failed in $c"; tail -20 "$c"/log.*; exit 1; }
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v icoFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/of"
    prepare "$c" distributedDIC 0
    (cd "$c" && $MPIRUN -np 4 icoFoam -parallel > log.icoFoam 2>&1) ||
        { echo "icoFoam failed"; tail -20 "$c/log.icoFoam"; exit 1; }
    grep -q "distributedDICPCG" "$c/log.icoFoam" && grep -q "distributedDILUPBiCGStab" "$c/log.icoFoam" ||
        { echo "unexpected v2412 solver names"; exit 1; }
    (cd "$c" && tar czf "$REF" $(for p in 0 1 2 3; do for f in $FIELDS; do echo "processor$p/$T/$f"; done; done))
    echo "== reference written: $REF"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
tar xzf "$REF" -C "$ref"

check() {
    local c=$1 p ok=0
    for p in 0 1 2 3; do
        echo "  processor$p"
        python3 "$COMPARE" "$c/processor$p/$T" "$ref/processor$p/$T" 1e-9 $FIELDS || ok=1
    done
    return $ok
}

runVela() {
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel > log.vela 2>&1)
}

fail=0
echo "== cavity (v2412 banner)"
c="$WORK/cavity"
prepare "$c" distributedDIC 0
runVela "$c" || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
check "$c" || fail=1
for n in "distributedDICPCG:  Solving for p" "distributedDILUPBiCGStab:  Solving for Ux" \
    "distributedDIC runs as DIC" "parProfiling runs its baseSolver PCG" "parProfiling (communication timing) is not reported"; do
    grep -q "$n" "$c/log.vela" || { echo "log lacks: $n"; fail=1; }
done

echo "== must-fail control: an unknown preconditioner"
c="$WORK/control_name"
prepare "$c" distributedDICX 0
if runVela "$c"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

echo "== must-fail control: relTol 0.5"
c="$WORK/control_reltol"
prepare "$c" distributedDIC 0.5
runVela "$c" || { echo "vela failed"; tail -20 "$c/log.vela"; exit 1; }
if check "$c"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "distributed_dic2412_validation: PASS" || { echo "distributed_dic2412_validation: FAIL"; exit 1; }
