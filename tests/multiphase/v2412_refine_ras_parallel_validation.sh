#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of a decomposed OpenFOAM v2412 interFoam run with
# dynamicRefineFvMesh and kOmegaSST: the v1912 tutorial damBreakWithObstacle
# (meshed with Vela's blockMesh, topoSet, subsetMesh and setFields) on a
# 20^3 block, relabelled v2412, RAS kOmegaSST, converged solvers, 2 fixed
# steps of 1e-3 s (both refine the cells around the interface), 2
# processors (simple 2 1 1, the cut through the refined cells), then
# reconstructParMesh and reconstructPar.
#
# The v2306+ rule it holds: a topology change leaves the processor patches
# with their mapped values, and from ESI v2306 every RAS model pushes omega
# (epsilon) to the coupled neighbours right after its wall update
# (evaluateCoupled), so the omega equation's gradients see the cells across,
# not the mapped values (Vela kept them: omega 1e-6, nut 1e-5 off v2412's
# own decomposed run after the first refinement; v2412 decomposed = serial
# 1e-11).
#
# Compared with OpenFOAM v2412's decomposed run, reconstructed, stored in
# tests/multiphase/data/v2412RefineRasParallel (cells matched by centre):
# U, k, omega, nut and alpha.water to TOL 1e-8 of their largest value
# (Vela 5e-10; v2412 decomposed vs serial 4e-10).
# Must-fail controls: the banner v2212 (mapped omega kept until solved;
# omega/nut 1e-7 off) and VELA_RAS_MAPPED_PROCESSOR=1 with the banner v2412.
#
# MAKE_REFERENCE=1 OF2412=<v2412 install> rewrites the reference.
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/multiphase/v2412_refine_ras_parallel_validation.sh <build-dir> [work-dir]
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_refine_ras_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412RefineRasParallel"
CMP="$HERE/../solvers/compare_refined.py"
TOL=${VELA_RRP_TOL:-1e-8}
FIELDLIST="U k omega nut alpha.water"
TEND=${VELA_RRP_TEND:-0.001}
N=${VELA_RRP_N:-14}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=${TUTORIALS:-${FOAM_TUTORIALS:-/usr/share/doc/openfoam-examples/examples}}
SRC="$TUT/multiphase/interFoam/laminar/damBreakWithObstacle"
[ -d "$SRC" ] || { echo "OpenFOAM v1912 tutorial $SRC not found"; exit 1; }
echo "== tutorial: $SRC, work dir: $WORK"
MPI=(mpirun -np 2)
[ "$(id -u)" = 0 ] && MPI=(mpirun --allow-run-as-root --oversubscribe -np 2)

makeCase() {  # dst banner
    local c=$1
    rm -rf "${c:?}"; cp -r "$SRC" "$c"
    sed -i "s/Version:  v1912/Version:  $2/" "$c/system/controlDict"
    grep -q "Version:  $2" "$c/system/controlDict" || { echo "$c: banner $2 not set"; exit 1; }
    sed -i -e "s/^endTime .*/endTime         $TEND;/" -e 's/^writeControl .*/writeControl    timeStep;/' \
        -e 's/^writeInterval .*/writeInterval   1;/' -e 's/^writePrecision .*/writePrecision  17;/' \
        -e 's/^deltaT .*/deltaT          0.001;/' -e 's/^adjustTimeStep .*/adjustTimeStep  no;/' "$c/system/controlDict"
    sed -i "s/(32 32 32)/($N $N $N)/" "$c/system/blockMeshDict"
    grep -q "($N $N $N)" "$c/system/blockMeshDict" || { echo "$c: block size not set"; exit 1; }
    sed -i 's/^simulationType .*/simulationType  RAS;/' "$c/constant/turbulenceProperties"
    cat >> "$c/constant/turbulenceProperties" <<'EOF'
RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
EOF
    python3 - "$c/system/fvSolution" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
s = re.sub(r'solver\s+GAMG;', 'solver PCG; preconditioner DIC; maxIter 5000;', s)
s = re.sub(r'solver\s+smoothSolver;', 'solver PBiCGStab; preconditioner DILU; maxIter 5000;', s)
s = re.sub(r'\n(\s*)smoother\s+\w+;', '', s)
s = re.sub(r'\n(\s*)cacheAgglomeration\s+\w+;', '', s)
s = re.sub(r'tolerance\s+[0-9.e+-]+;', 'tolerance 1e-14;', s)
s = re.sub(r'relTol\s+[0-9.e+-]+;', 'relTol 0;', s)
open(p, 'w').write(s)
PY
    cat > "$c/system/decomposeParDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
coeffs { n (2 1 1); }
simpleCoeffs { n (2 1 1); }
EOF
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" topoSet > log.topoSet 2>&1 &&
        "$BUILD/vela" subsetMesh -overwrite c0 -patch walls > log.subsetMesh 2>&1 &&
        rm -rf 0 && cp -r 0.orig 0 && "$BUILD/vela" setFields > log.setFields 2>&1 &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { echo "$c: case generation failed"; exit 1; }
}

case22="$WORK/v2412"
makeCase "$case22" v2412

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    [ -f "${OF2412:?set OF2412 to an OpenFOAM v2412 install}/etc/bashrc" ] || { echo "no $OF2412/etc/bashrc"; exit 1; }
    of="$WORK/of"; rm -rf "${of:?}"; cp -r "$case22" "$of"
    (set +u; source "$OF2412/etc/bashrc" > /dev/null 2>&1; cd "$of" && "${MPI[@]}" interFoam -parallel > log.interFoam 2>&1 &&
        reconstructParMesh > log.reconstructParMesh 2>&1 && reconstructPar > log.reconstructPar 2>&1) ||
        { echo "v2412 run failed"; exit 1; }
    [ "$(grep -c "^Refined from" "$of/log.interFoam")" -ge 1 ] || { echo "v2412 did not refine"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    (cd "$of" && tar -cJf "$REF/reference.tar.xz" $(for f in $FIELDLIST; do echo "$TEND/$f"; done) $(for f in points faces owner neighbour boundary; do echo "$TEND/polyMesh/$f"; done))
    echo "reference written to $REF"; exit 0
fi

ref="$WORK/ref"; rm -rf "${ref:?}"; mkdir -p "$ref"
tar -xJf "$REF/reference.tar.xz" -C "$ref"
fail=0
runCase() {  # case-dir [VAR=value]
    local d=$1; shift
    [ $# -gt 0 ] && { export "$@"; MPI+=(-x "${1%%=*}"); }
    set -- "$d"
    # (Reconstructed as v2412 does: v2212's reconstructPar has no
    # changed-topology path, so the control is relabelled first.)
    (cd "$1" && OMP_NUM_THREADS=1 "${MPI[@]}" "$BUILD/vela" -parallel > log.vela 2>&1 &&
        sed -i 's/Version:  v2212/Version:  v2412/' system/controlDict &&
        "$BUILD/vela" reconstructParMesh > log.reconstructParMesh 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) || { echo "$1: vela failed"; tail -20 "$1/log.vela"; return 1; }
    [ "$(grep -c 'Refined from' "$1/log.vela")" -ge 1 ] || { echo "$1: no refinement"; return 1; }
}
if runCase "$case22"; then
    echo "-- decomposed kOmegaSST with refinement (v2412)"
    # shellcheck disable=SC2086
    if python3 "$CMP" "$ref" "$TEND" "$case22" "$TEND" "$TOL" $FIELDLIST; then echo "v2412: PASS"; else echo "v2412: FAIL"; fail=1; fi
else
    fail=1
fi
ctl="$WORK/v2212"
makeCase "$ctl" v2212
if runCase "$ctl"; then
    # shellcheck disable=SC2086
    if python3 "$CMP" "$ref" "$TEND" "$ctl" "$TEND" "$TOL" $FIELDLIST > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"; echo "must-fail control (banner v2212) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control (banner v2212): FAIL as required"
    fi
else
    fail=1
fi
ctl2="$WORK/mapped"
rm -rf "${ctl2:?}"; cp -r "$case22" "$ctl2"; rm -rf "${ctl2:?}/$TEND" "${ctl2:?}/processor0/$TEND" "${ctl2:?}/processor1/$TEND"
if (runCase "$ctl2" VELA_RAS_MAPPED_PROCESSOR=1); then
    # shellcheck disable=SC2086
    if python3 "$CMP" "$ref" "$TEND" "$ctl2" "$TEND" "$TOL" $FIELDLIST > "$ctl2/compare.log" 2>&1; then
        cat "$ctl2/compare.log"; echo "must-fail control (VELA_RAS_MAPPED_PROCESSOR=1) PASSED: the comparison cannot see it"; fail=1
    else
        echo "must-fail control (VELA_RAS_MAPPED_PROCESSOR=1, omega's mapped processor values kept): FAIL as required"
    fi
else
    fail=1
fi
[ $fail = 0 ] && echo "decomposed interFoam refinement with kOmegaSST (v2412) validation: PASS" ||
    { echo "decomposed interFoam refinement with kOmegaSST (v2412) validation: FAIL"; exit 1; }
