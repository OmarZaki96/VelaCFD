#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of v2412's kEpsilon in decomposed runs: v2412 evaluates
# epsilon's coupled patches (evaluateCoupled<coupledFvPatch>) after the
# wall functions have set the wall cells, so the epsilon equation sees the
# new values across processor boundaries; v1912 keeps the old ones until
# the solve. VelaCFD against what OpenFOAM v2412 computed (stored in
# tests/solvers/data/v2412CoupledEpsilon.tar.gz).
#
#   pitzDaily  v1912's simpleFoam pitzDaily (kEpsilon, epsilonWallFunction)
#              with a v2412 banner, its blocks at half resolution, linear
#              solvers to 1e-14 (relTol 0), decomposed by VelaCFD's
#              decomposePar over 4 processors (simple 2 2 1, so processor
#              boundaries meet the walls), 3 iterations with
#              simpleFoam -parallel
#
# Compared: U, p, k, epsilon and nut of each processor at the last time,
# within 1e-9 of their largest value. Must-fail control: the same case
# (decomposed the same way) run with a v1912 banner, where VelaCFD follows
# v1912 and keeps the old processor values (1e-5 off).
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/v2412_coupled_epsilon_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_coupled_epsilon_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_coupled_epsilon_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v foamDictionary >/dev/null || { echo "OpenFOAM is not sourced (foamDictionary not found)"; exit 1; }
COMPARE="$HERE/compare_fields.py"
REF="$HERE/data/v2412CoupledEpsilon.tar.gz"
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
export VELA_SOLVER_SELECTION=exact
FIELDS="U p k epsilon nut"

TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    # v1912's copy (a 0 directory, not 0.orig)
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily/0" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set VELA_V1912_TUTORIALS)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

# banner <dir> <version>: foamDictionary writes the banner with its own (or
# no) version; the case's dialect comes from this one.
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

# prepare <dir>: the case, meshed and decomposed (as v2412 decomposes it)
prepare() {
    local c=$1 k
    rm -rf "${c:?}"
    mkdir -p "$c"
    cp -r "$TUT/incompressible/simpleFoam/pitzDaily/0" "$TUT/incompressible/simpleFoam/pitzDaily/constant" \
        "$TUT/incompressible/simpleFoam/pitzDaily/system" "$c/"
    chmod -R u+w "$c"
    python3 - "$c/system/blockMeshDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s2 = re.sub(r'\((\d+) (\d+) 1\)', lambda m: '(%d %d 1)' % (max(int(m.group(1)) // 2, 1), max(int(m.group(2)) // 2, 1)), s)
assert s2 != s
open(p, 'w').write(s2)
PY
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        if [ "$k" = p ]; then
            fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
        else
            fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }" "$c/system/fvSolution"
        fi
    done
    fd -entry endTime -set 3 "$c/system/controlDict"
    fd -entry writeInterval -set 3 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 16 "$c/system/controlDict"
    fd -entry writeCompression -set off "$c/system/controlDict"
    fd -entry functions -set "{}" "$c/system/controlDict"  # streamlines: not compared
    banner "$c" 2412
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (2 2 1); delta 0.001; }\n' \
        > "$c/system/decomposeParDict"
    (cd "$c" && "$BUILD/vela" blockMesh -case . > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar -case . > log.decomposePar 2>&1) ||
        { echo "mesh or decomposition failed in $c"; tail -20 "$c"/log.*; exit 1; }
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    command -v simpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    c="$WORK/of"
    prepare "$c"
    (cd "$c" && $MPIRUN -np 4 simpleFoam -parallel > log.simpleFoam 2>&1) ||
        { echo "simpleFoam failed"; tail -20 "$c/log.simpleFoam"; exit 1; }
    (cd "$c" && tar czf "$REF" $(for p in 0 1 2 3; do for f in $FIELDS; do echo "processor$p/3/$f"; done; done))
    echo "== reference written: $REF"
    exit 0
fi

ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
tar xzf "$REF" -C "$ref"

# check <case dir>: every processor's fields against the reference
check() {
    local c=$1 p ok=0
    for p in 0 1 2 3; do
        echo "  processor$p"
        python3 "$COMPARE" "$c/processor$p/3" "$ref/processor$p/3" 1e-9 $FIELDS || ok=1
    done
    return $ok
}

runVela() {
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
        { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}

fail=0
echo "== pitzDaily (v2412 banner)"
c="$WORK/pitzDaily"
prepare "$c"
runVela "$c"
check "$c" || fail=1

echo "== must-fail control: a v1912 banner (old processor values in the epsilon equation)"
c="$WORK/control_v1912"
prepare "$c"
banner "$c" 1912
runVela "$c"
if check "$c"; then echo "control PASSED (must FAIL)"; fail=1; else echo "control FAILS as required"; fi

[ $fail = 0 ] && echo "v2412_coupled_epsilon_validation: PASS" || { echo "v2412_coupled_epsilon_validation: FAIL"; exit 1; }
