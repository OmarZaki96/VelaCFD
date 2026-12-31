#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of decomposed finite-area runs in OpenFOAM v2606 cases
# (the steps of v2606's finiteArea Allrun-parallel scripts):
#   decomposePar -no-finite-area -fileHandler collated
#   mpirun makeFaMesh -parallel -fileHandler collated
#   mpirun <solver> -parallel -fileHandler collated
# makeFaMesh -parallel: its log, the serial area mesh it writes (ASCII), and
# the processor area meshes and addressing (faMeshReconstructor's: patch
# edges in processor edge order, processor patch edges in the lower
# processor's order, edgeProcAddressing with v2606's flip encoding,
# faceProcAddressing written with the edge addressing as v2606 does) and the
# decomposed start-time area fields, block by block. The solvers: every
# processor's area fields (internal and patch values, processor patches
# included) after the run.
#
# The cases are v1912's planeTransport (surfactantFoam, PBiCG: transposed
# products across processor edges; inletOutlet with v2606's default flux
# name phis) and sphereTransport (sphereSurfactantFoam on a curved closed
# surface: v2412+ processor edge weights, delta coefficients and
# correction vectors, and the processor values of Us) moved into the v2606
# layout. OpenFOAM v1912, which CI installs, cannot run them, so the
# results are compared with what OpenFOAM v2606 wrote for the same steps,
# stored in tests/finiteArea/data/finiteAreaParallel2606.
# Must-fail control: planeTransport with Ds 1% larger.
#
# MAKE_REFERENCE=1 with OpenFOAM v2606 sourced rewrites the stored
# reference (FOAM_TUTORIALS_V1912 must name v1912's tutorials then).
#
# Usage: tests/finiteArea/finite_area_parallel2606_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "finite_area_parallel2606_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: finite_area_parallel2606_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/finiteAreaParallel2606"
V="$BUILD/vela"
[ -x "$V" ] || { echo "missing $V"; exit 1; }
MPIRUN="mpirun"
if [ "$(id -u)" = 0 ]; then MPIRUN="mpirun --allow-run-as-root"; fi
MPIRUN="$MPIRUN --oversubscribe"
NP=4

if [ -z "${MAKE_REFERENCE:-}" ]; then
    if ! command -v mpirun > /dev/null; then
        echo "finite_area_parallel2606_validation.sh: SKIPPED (mpirun not found)"
        exit 0
    fi
    if "$V" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
        echo "finite_area_parallel2606_validation.sh: SKIPPED (VelaCFD built without MPI)"
        exit 0
    fi
fi

TUT=""
for d in "${FOAM_TUTORIALS_V1912:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples \
    /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/finiteArea/liquidFilmFoam/cylinder/constant/faMesh/faMeshDefinition" ]; then
        TUT=$d/finiteArea
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set FOAM_TUTORIALS_V1912)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

setEntry() {  # entry file value: a top-level `entry value;` line (added when missing)
    if grep -q "^$1 " "$2"; then
        sed -i "s|^$1 .*|$1 $3;|" "$2"
    else
        printf '%s %s;\n' "$1" "$3" >> "$2"
    fi
}

# v1912 tutorial -> the v2606 layout and banners.
v2606Case() {  # dst tutorial
    local c=$1 f
    rm -rf "$c"
    cp -r "$TUT/$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/Allrun* "$c"/Allclean "$c"/log.*
    grep -rl 'Version:  v1912' "$c" | xargs sed -i 's/Version:  v1912/Version:  2606 /'
    mkdir -p "$c/system/finite-area" "$c/0/finite-area"
    mv "$c/system/faSchemes" "$c/system/faSolution" "$c/system/finite-area/"
    mv "$c/constant/faMesh/faMeshDefinition" "$c/system/finite-area/"
    rmdir "$c/constant/faMesh"
    for f in "$c"/0/*; do
        [ -f "$f" ] && grep -q 'class *area' "$f" && mv "$f" "$c/0/finite-area/"
    done
    sed -i '/^PISO/,/^}/d; /^SIMPLE/,/^}/d' "$c/system/finite-area/faSolution"
    sed -i '/grad(p)/d' "$c/system/finite-area/faSchemes"
    setEntry writeFormat "$c/system/controlDict" ascii
    setEntry writePrecision "$c/system/controlDict" 17
    setEntry runTimeModifiable "$c/system/controlDict" false
    sed -i '/#include "areaWrite"/d' "$c/system/controlDict"
    sed -i '/^functions/,/^}/d' "$c/system/controlDict"
    cat > "$c/system/decomposeParDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $NP;
method hierarchical;
hierarchicalCoeffs { n ($3); order xyz; }
EOF
}

# The Cs solver: tight, so that the solutions do not depend on round-off.
csSolver() {  # case solver
    python3 - "$1/system/finite-area/faSolution" "$2" <<'PY'
import re, sys
p, solver = sys.argv[1], sys.argv[2]
s = open(p).read()
i = s.index("solvers")
j = s.index("{", i)
body = "\n    Cs\n    {\n        solver %s; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 1000;\n    }\n" % solver
s = re.sub(r"\n    Cs\n    \{.*?\n    \}\n", "\n", s, flags=re.S)
s = s[: j + 1] + body + s[j + 1 :]
open(p, "w").write(s)
PY
}

prepare() {
    local c
    c="$WORK/planeTransport"
    v2606Case "$c" surfactantFoam/planeTransport "$NP 1 1"
    setEntry endTime "$c/system/controlDict" 1
    setEntry writeInterval "$c/system/controlDict" 0.5
    csSolver "$c" PBiCG
    c="$WORK/sphereTransport"
    v2606Case "$c" sphereSurfactantFoam/sphereTransport "2 2 1"
    setEntry endTime "$c/system/controlDict" 0.3
    setEntry writeInterval "$c/system/controlDict" 0.3
    csSolver "$c" PBiCGStab
}

# OpenFOAM v2606 (MAKE_REFERENCE) or vela.
tool() {  # case parallel? app args...
    local c=$1 par=$2 a=$3
    shift 3
    local pre=()
    [ "$par" = 1 ] && pre=($MPIRUN -np $NP)
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$c" && "${pre[@]}" "$a" "$@" > "log.$a" 2>&1 < /dev/null)
    elif [ "$par" = 1 ]; then
        (cd "$c" && OMP_NUM_THREADS=1 "${pre[@]}" "$V" "$a" "$@" > "log.$a" 2>&1 < /dev/null)
    else
        (cd "$c" && "$V" "$a" "$@" > "log.$a" 2>&1 < /dev/null)
    fi
}
solve() {  # case solver
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$1" && $MPIRUN -np $NP "$2" -parallel -fileHandler collated > "log.$2" 2>&1 < /dev/null)
    else
        (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np $NP "$V" -parallel -fileHandler collated > "log.$2" 2>&1 < /dev/null)
    fi
}

steps() {  # case solver
    local c=$1
    [ -f "$c/system/blockMeshDict" ] && tool "$c" 0 blockMesh
    tool "$c" 0 decomposePar -no-finite-area -fileHandler collated
    tool "$c" 1 makeFaMesh -parallel -fileHandler collated
    solve "$c" "$2"
}

FA_FILES="constant/finite-area/faMesh/faceLabels constant/finite-area/faMesh/faBoundary
constant/finite-area/faMesh/faceProcAddressing constant/finite-area/faMesh/edgeProcAddressing
constant/finite-area/faMesh/pointProcAddressing constant/finite-area/faMesh/boundaryProcAddressing"
declare -A FIELDS=([planeTransport]="Cs Us" [sphereTransport]="Cs")
declare -A END=([planeTransport]=1 [sphereTransport]=0.3)
declare -A SOLVER=([planeTransport]=surfactantFoam [sphereTransport]=sphereSurfactantFoam)

prepare
for c in planeTransport sphereTransport; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $c =~ $VELA_CASES ]]; then continue; fi
    steps "$WORK/$c" "${SOLVER[$c]}"
done

if [ -n "${MAKE_REFERENCE:-}" ]; then
    rm -rf "$REF"
    for c in planeTransport sphereTransport; do
        w="$WORK/$c"
        r="$REF/$c"
        mkdir -p "$r"
        sed -n '/^Create time/,/^End/p' "$w/log.makeFaMesh" > "$r/makeFaMesh.log"
        mkdir -p "$r/serial"
        cp "$w/constant/finite-area/faMesh/faceLabels" "$w/constant/finite-area/faMesh/faBoundary" "$r/serial/"
        for f in $FA_FILES; do
            mkdir -p "$r/processors$NP/$(dirname "$f")"
            cp "$w/processors$NP/$f" "$r/processors$NP/$f"
        done
        for t in 0 "${END[$c]}"; do
            mkdir -p "$r/processors$NP/$t"
            cp -r "$w/processors$NP/$t/finite-area" "$r/processors$NP/$t/"
        done
    done
    echo "reference written to $REF"
    exit 0
fi

fail=0
check() {  # message command...
    local m=$1
    shift
    if "$@"; then echo "PASS: $m"; else echo "FAIL: $m"; fail=1; fi
}
sameText() {  # a b: the same from the FoamFile header on (banners differ)
    cmp -s <(sed -n '/^FoamFile/,$p' "$1") <(sed -n '/^FoamFile/,$p' "$2")
}
sameBlocks() {  # rel: every processor block of rel, as text
    local rel=$1 p
    rm -rf "$S/ref" "$S/vela"
    python3 "$HERE/split_collated.py" "$R/processors$NP" "$S/ref" "$rel"
    python3 "$HERE/split_collated.py" "$W/processors$NP" "$S/vela" "$rel"
    for ((p = 0; p < NP; p++)); do
        cmp -s "$S/ref/processor$p/$rel" "$S/vela/processor$p/$rel" || return 1
    done
}
fieldsMatch() {  # time rtol fields...
    local t=$1 tol=$2 f rels=()
    shift 2
    for f in "$@"; do rels+=("$t/finite-area/$f"); done
    rm -rf "$S/ref" "$S/vela"
    python3 "$HERE/split_collated.py" "$R/processors$NP" "$S/ref" "${rels[@]}"
    python3 "$HERE/split_collated.py" "$W/processors$NP" "$S/vela" "${rels[@]}"
    local names=()
    for f in "$@"; do names+=("finite-area/$f"); done
    python3 "$HERE/compare_decomposed.py" "$S/vela" "$S/ref" "$t" "$tol" "${names[@]}"
}

for c in planeTransport sphereTransport; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $c =~ $VELA_CASES ]]; then continue; fi
    W="$WORK/$c"
    R="$REF/$c"
    S="$WORK/split-$c"
    mkdir -p "$S"
    echo "== $c"
    check "$c makeFaMesh -parallel log" \
        cmp -s <(sed -n '/^Create time/,/^End/p' "$W/log.makeFaMesh") "$R/makeFaMesh.log"
    check "$c serial area mesh (ASCII faceLabels, faBoundary)" \
        eval 'sameText "$W/constant/finite-area/faMesh/faceLabels" "$R/serial/faceLabels" &&
              sameText "$W/constant/finite-area/faMesh/faBoundary" "$R/serial/faBoundary" &&
              grep -q "format *ascii;" "$W/constant/finite-area/faMesh/faceLabels"'
    for f in $FA_FILES; do
        check "$c processor $(basename "$f")" sameBlocks "$f"
    done
    for f in ${FIELDS[$c]}; do
        check "$c decomposed start-time $f" sameBlocks "0/finite-area/$f"
    done
    # shellcheck disable=SC2086
    check "$c ${SOLVER[$c]} -parallel area fields at t = ${END[$c]}" fieldsMatch "${END[$c]}" 1e-10 ${FIELDS[$c]%% *}
done

# Must-fail control: Ds 1% larger in planeTransport.
if [ -z "${VELA_CASES:-}" ] || [[ planeTransport =~ $VELA_CASES ]]; then
    W="$WORK/planeTransport"
    R="$REF/planeTransport"
    S="$WORK/split-control"
    mkdir -p "$S"
    rm -rf "$W"/processors$NP/[1-9]* "$W"/processors$NP/0.[1-9]*
    python3 - "$W/constant/transportProperties" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"(?m)^(Ds\b[^;]*?)([0-9.eE+-]+);", lambda m: m.group(1) + repr(float(m.group(2)) * 1.01) + ";", s)
open(p, "w").write(s)
PY
    solve "$W" surfactantFoam
    if fieldsMatch 1 1e-10 Cs > /dev/null 2>&1; then
        echo "FAIL: must-fail control (Ds 1% larger) still matches"
        fail=1
    else
        echo "PASS: must-fail control (Ds 1% larger) detected"
    fi
fi

if [ "$fail" != 0 ]; then
    echo "finite_area_parallel2606_validation.sh: FAILED"
    exit 1
fi
echo "finite_area_parallel2606_validation.sh: all checks passed"
