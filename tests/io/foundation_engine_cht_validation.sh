#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 multiRegion/CHT/engine2Valve2D: a fluid
# region whose mesh comes from its meshToMesh topology changer
# (constant/meshes/0/fluid, swapped in at the start) and moves with the
# multiValveEngine mover, its valve couples (nonConformalCyclic between
# parts of the fluid) and its couples to the moving solid regions
# (nonConformalMappedWall) stitched again at every move, against stored
# OpenFOAM 13 results.
# The fluid's swap meshes move with constant/fluid/dynamicMeshDict: the
# valve couples are restitched as moving couples, which carry the face
# fields across the new stitch and, with the meshToMesh changer running,
# re-interpolate rho*U onto the couple faces (fvMeshStitcher
# postUnconformVolFields: isothermalFluid keeps a rhoU field when the mesh
# topo-changes). Before this, the valve couples were stitched as static ones
# and the second step's U differed by 7.5e-5 of the flow (OpenFOAM 13's own
# round-off spread: 7.5e-9).
# The case is the tutorial after its Allmesh (OpenFOAM 13), only the first
# swap mesh kept (constant/fluid/meshTimes 0), solvers to 1e-15 with no
# relTol, ascii output; 2 steps of 0.05 CAD. Tolerance 1e-7 (U relative
# to the largest velocity; the fluid p and T to their change from the
# start), 1e-12 for the solid temperatures (relative to their values).
# Must-fail control: 60 -> 66 rpm.
#
# Also decomposePar -allRegions of the case (hierarchical (2 2 1) on 4
# processors), the processor meshes, poly faces and initial fields against
# OpenFOAM 13's: the mapped walls' faces go on each processor in blocks by the
# processor of the neighbour region's cell (procOffsets), their field values
# per finite volume face, and the inlet's csv table and the outlet's table
# with units in OpenFOAM 13's written forms. Must-fail control: (1 4 1).
#
# And reconstructPar -allRegions of a step that OpenFOAM 13 ran in parallel
# on those processors (stored): the fluid's processor meshes changed topology
# (the meshToMesh swap), so the complete mesh is rebuilt from them; meshes,
# poly faces and fields against OpenFOAM 13's reconstruction. Must-fail
# control: without the processors' new meshes.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (from the stored case).
#
# Usage: tests/io/foundation_engine_cht_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_engine_cht_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_engine_cht_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationEngineCht"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_ENGINE_CHT_TOL:-1e-7}
TOL_SOLID=${VELA_ENGINE_CHT_SOLID_TOL:-1e-12}
END=0.1
FLUID_NAMES="U p@100000 T@473.15"
SOLIDS="piston liner cylinderHead intakeValve exhaustValve"
unset VELA_V1912_FORMS
# OpenFOAM's natural-order DILU/DIC (Vela's default multicolour one takes
# other iteration counts).
export VELA_NATURAL_DIC=1
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}

REGIONS="fluid $SOLIDS"
# The files compared after decomposePar, per processor.
decomposedFiles() {
    for i in 0 1 2 3; do
        for r in $REGIONS; do
            for f in fvMesh/polyFaces polyMesh/boundary polyMesh/cellProcAddressing polyMesh/faceProcAddressing; do
                echo "processor$i/constant/$r/$f"
            done
            echo "processor$i/0/$r/T"
        done
        echo "processor$i/0/fluid/U"
        echo "processor$i/0/fluid/p"
    done
}

# The parallel step: the processor files kept, and the reconstruction compared.
parallelRunFiles() {
    for i in 0 1 2 3; do
        echo "processor$i/0.05/uniform"
        echo "processor$i/0.05/fluid/polyMesh"
        echo "processor$i/0.05/fluid/U"
        echo "processor$i/0.05/fluid/p"
        for r in $REGIONS; do
            echo "processor$i/0.05/$r/T"
            echo "processor$i/0.05/$r/fvMesh"
        done
        for r in piston intakeValve exhaustValve; do echo "processor$i/0.05/$r/polyMesh"; done
    done
}
parallelReconstructedFiles() {
    for r in $REGIONS; do
        echo "0.05/$r/T"
        echo "0.05/$r/fvMesh/polyFaces"
    done
    for f in U p polyMesh/boundary polyMesh/faces polyMesh/owner polyMesh/cellProc; do echo "0.05/fluid/$f"; done
}

reconstructedFiles() {
    for r in $REGIONS; do echo "reconstructed/0/$r/T"; done
    echo "reconstructed/0/fluid/U"
    echo "reconstructed/0/fluid/p"
}

setUpDecomposed() {  # dir n
    setUp "$1"
    cat > "$1/system/decomposeParDict" << EOF
FoamFile
{
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}
numberOfSubdomains 4;
decomposer      hierarchical;
distributor     none;
hierarchicalCoeffs { n $2; order xyz; }
EOF
    # The fluid's temperature on each mapped wall: a value per finite volume
    # face (the face's index), so that the faces' order shows.
    python3 - "$1" << 'PYEOF'
import re, sys
case = sys.argv[1]
pf = open(case + '/constant/fluid/fvMesh/polyFaces').read()
sizes = re.findall(r'\n    (\w+)\n    \{\n        type            nonConformalMappedPolyFaces;\n        size            (\d+);', pf)
t = open(case + '/0/fluid/T').read()
entries = ''.join('    %s\n    {\n        type            coupledTemperature;\n'
                  '        value           nonuniform List<scalar> %s(%s);\n    }\n'
                  % (name, n, ' '.join('%d' % (400 + k) for k in range(int(n)))) for name, n in sizes)
assert sizes and 'boundaryField\n{\n' in t
open(case + '/0/fluid/T', 'w').write(t.replace('boundaryField\n{\n', 'boundaryField\n{\n' + entries, 1))
PYEOF
}

setUp() {  # dir [rpm]
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$DATA/case.tar.gz" -C "$1"
    if [ -n "${2:-}" ]; then
        sed -i "s/omega           60 \[rpm\];/omega           $2 [rpm];/" "$1/system/controlDict"
        grep -q "omega           $2 \[rpm\];" "$1/system/controlDict" || { echo "setUp: no omega"; exit 1; }
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${DATA:?}/fluid" "$DATA"/piston "$DATA"/liner "$DATA"/cylinderHead "$DATA"/intakeValve "$DATA"/exhaustValve
    setUp "$WORK/ref"
    (cd "$WORK/ref" && foamMultiRun > log.foamMultiRun 2>&1) ||
        { tail -n 20 "$WORK/ref/log.foamMultiRun"; echo "OpenFOAM failed"; exit 1; }
    mkdir -p "$DATA/fluid"
    for f in U p T; do gzip -9 -n -c "$WORK/ref/$END/fluid/$f" > "$DATA/fluid/$f.gz"; done
    for r in $SOLIDS; do mkdir -p "$DATA/$r" && gzip -9 -n -c "$WORK/ref/$END/$r/T" > "$DATA/$r/T.gz"; done
    setUpDecomposed "$WORK/refd" "(2 2 1)"
    (cd "$WORK/refd" && decomposePar -allRegions > log.decomposePar 2>&1) ||
        { tail -n 20 "$WORK/refd/log.decomposePar"; echo "OpenFOAM decomposePar failed"; exit 1; }
    # The start time reconstructed again (reconstructPar -withZero).
    mkdir -p "$WORK/refd/reconstructed"
    cp -r "$WORK/refd/processor"* "$WORK/refd/constant" "$WORK/refd/system" "$WORK/refd/reconstructed/"
    (cd "$WORK/refd/reconstructed" && reconstructPar -allRegions -withZero > log.reconstructPar 2>&1) ||
        { tail -n 20 "$WORK/refd/reconstructed/log.reconstructPar"; echo "OpenFOAM reconstructPar failed"; exit 1; }
    # shellcheck disable=SC2046
    (cd "$WORK/refd" && tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - $(decomposedFiles) $(reconstructedFiles)) | gzip -9 -n > "$DATA/decomposed.tar.gz"
    # One step run in parallel, then reconstructed.
    setUpDecomposed "$WORK/refp" "(2 2 1)"
    sed -i -e 's/^endTime .*/endTime         0.05;/' -e 's/^writeInterval .*/writeInterval   1;/' \
        "$WORK/refp/system/controlDict"
    (cd "$WORK/refp" && decomposePar -allRegions > log.decomposePar 2>&1 &&
        decomposePar -mesh 0 -region fluid > log.decomposePar.mesh 2>&1 &&
        mpirun -np 4 foamMultiRun -parallel > log.foamMultiRun 2>&1) ||
        { tail -n 20 "$WORK/refp/log.foamMultiRun"; echo "OpenFOAM parallel run failed"; exit 1; }
    # shellcheck disable=SC2046
    (cd "$WORK/refp" && tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - $(parallelRunFiles)) | gzip -9 -n > "$DATA/parallelRun.tar.gz"
    (cd "$WORK/refp" && reconstructPar -allRegions > log.reconstructPar 2>&1) ||
        { tail -n 20 "$WORK/refp/log.reconstructPar"; echo "OpenFOAM reconstructPar failed"; exit 1; }
    # shellcheck disable=SC2046
    (cd "$WORK/refp" && tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - $(parallelReconstructedFiles)) | gzip -9 -n > "$DATA/parallelReconstructed.tar.gz"
    echo "reference written to $DATA (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
rm -rf "$WORK/reference"
mkdir -p "$WORK/reference/fluid"
for f in U p T; do gunzip -c "$DATA/fluid/$f.gz" > "$WORK/reference/fluid/$f"; done
for r in $SOLIDS; do mkdir -p "$WORK/reference/$r" && gunzip -c "$DATA/$r/T.gz" > "$WORK/reference/$r/T"; done

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -n 20 "$1/log.vela"; exit 1; }
    if grep -q "unsupported \[" "$1/log.vela"; then grep "unsupported \[" "$1/log.vela"; exit 1; fi
}

compare() {  # dir
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$1/$END/fluid" "$WORK/reference/fluid" "$TOL" $FLUID_NAMES || return 1
    for r in $SOLIDS; do python3 "$FIELDS" "$1/$END/$r" "$WORK/reference/$r" "$TOL_SOLID" T || return 1; done
}

# A file's text after its header (the banners differ).
body() { sed -n '/^\/\/ \* \* \*/,$p' "$1" | sed 1d | grep -v '^$'; }

decomposeVela() {  # dir
    (cd "$1" && "$BUILD/vela" decomposePar -allRegions > log.decomposePar 2>&1) ||
        { tail -n 20 "$1/log.decomposePar"; exit 1; }
}

compareDecomposed() {  # dir: quiet; the first differing file on stdout
    local f
    for f in $(decomposedFiles); do
        [ -f "$1/$f" ] || { echo "missing $f"; return 1; }
        cmp -s <(body "$1/$f") <(body "$WORK/refd/$f") || { echo "differs: $f"; return 1; }
    done
}

fail=0
rm -rf "$WORK/refd"
mkdir -p "$WORK/refd"
gunzip -c "$DATA/decomposed.tar.gz" | tar -xf - -C "$WORK/refd"
setUpDecomposed "$WORK/dec" "(2 2 1)"
decomposeVela "$WORK/dec"
if compareDecomposed "$WORK/dec"; then echo "PASS decomposePar -allRegions (mapped walls)"; else
    echo "FAIL decomposePar -allRegions (mapped walls)"; fail=1; fi
# reconstructPar -allRegions -withZero of Vela's decomposition: the mapped
# walls' faces in OpenFOAM 13's order. Must-fail control: every mapped wall
# of the fluid taken as the other side (owner flipped), which orders its faces
# by the neighbour region's faces instead.
reconstructVela() {  # dir
    rm -rf "$1/0"
    (cd "$1" && "$BUILD/vela" reconstructPar -allRegions -withZero > log.reconstructPar 2>&1) ||
        { tail -n 20 "$1/log.reconstructPar"; exit 1; }
}
compareReconstructed() {  # dir
    local f
    for f in $(reconstructedFiles); do
        [ -f "$1/${f#reconstructed/}" ] || { echo "missing $f"; return 1; }
        cmp -s <(body "$1/${f#reconstructed/}") <(body "$WORK/refd/$f") || { echo "differs: $f"; return 1; }
    done
}
cp -r "$WORK/dec" "$WORK/rec"
reconstructVela "$WORK/rec"
if compareReconstructed "$WORK/rec"; then echo "PASS reconstructPar -allRegions (mapped walls)"; else
    echo "FAIL reconstructPar -allRegions (mapped walls)"; fail=1; fi
cp -r "$WORK/dec" "$WORK/recControl"
python3 - "$WORK/recControl/constant/fluid/polyMesh/boundary" << 'PYEOF'
import re, sys
f = sys.argv[1]
s = open(f).read()
def flip(m):
    b = m.group(0)
    if 'nonConformalMappedWall' not in b:
        return b
    if re.search(r'owner +true;', b):
        return re.sub(r'owner +true;', 'owner           false;', b)
    if re.search(r'owner +false;', b):
        return re.sub(r'owner +false;', 'owner           true;', b)
    nbr = re.search(r'neighbourRegion +(\w+);', b).group(1)
    return b.replace('{\n', '{\n        owner           %s;\n' % ('false' if 'fluid' < nbr else 'true'), 1)
s2 = re.sub(r'\n    \w+\n    \{\n.*?\n    \}', flip, s, flags=re.S)
assert s2 != s
open(f, 'w').write(s2)
PYEOF
reconstructVela "$WORK/recControl"
if compareReconstructed "$WORK/recControl" > /dev/null; then
    echo "must-fail control PASSED: the reconstruction comparison cannot see the order"; fail=1
else
    echo "PASS must-fail control (mapped walls owner flipped)"
fi
# The parallel step reconstructed (on Vela's decomposition of the case).
rm -rf "$WORK/refp"
mkdir -p "$WORK/refp"
gunzip -c "$DATA/parallelReconstructed.tar.gz" | tar -xf - -C "$WORK/refp"
parallelCase() {  # dir [drop the fluid's new processor meshes]
    cp -r "$WORK/dec" "$1"
    rm -rf "$1/0"
    gunzip -c "$DATA/parallelRun.tar.gz" | tar -xf - -C "$1"
    if [ -n "${2:-}" ]; then for i in 0 1 2 3; do rm -rf "$1/processor$i/0.05/fluid/polyMesh"; done; fi
    (cd "$1" && "$BUILD/vela" reconstructPar -allRegions > log.reconstructPar 2>&1)
}
compareParallel() {  # dir
    local f
    for f in $(parallelReconstructedFiles); do
        [ -f "$1/$f" ] || { echo "missing $f"; return 1; }
        cmp -s <(body "$1/$f") <(body "$WORK/refp/$f") || { echo "differs: $f"; return 1; }
    done
}
if parallelCase "$WORK/par" && compareParallel "$WORK/par"; then
    echo "PASS reconstructPar -allRegions of a parallel step (meshToMesh)"
else
    tail -n 5 "$WORK/par/log.reconstructPar"
    echo "FAIL reconstructPar -allRegions of a parallel step (meshToMesh)"; fail=1
fi
if parallelCase "$WORK/parControl" drop > /dev/null 2>&1 && compareParallel "$WORK/parControl" > /dev/null; then
    echo "must-fail control PASSED: the parallel step comparison cannot see the processors' meshes"; fail=1
else
    echo "PASS must-fail control (without the processors' new meshes)"
fi
setUpDecomposed "$WORK/decControl" "(1 4 1)"
decomposeVela "$WORK/decControl"
if compareDecomposed "$WORK/decControl" > /dev/null; then
    echo "must-fail control PASSED: the decomposition comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (decomposition (1 4 1))"
fi
setUp "$WORK/case"
runVela "$WORK/case"
if compare "$WORK/case"; then echo "PASS engine2Valve2D moving valve couples"; else
    echo "FAIL engine2Valve2D moving valve couples"; fail=1; fi
setUp "$WORK/control" 66
runVela "$WORK/control"
if compare "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the change"; fail=1
else
    echo "PASS must-fail control (60 -> 66 rpm)"
fi
[ "$fail" = 0 ] && echo "== foundation engine CHT validation: PASS" ||
    { echo "== foundation engine CHT validation: FAIL"; exit 1; }
