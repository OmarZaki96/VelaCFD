#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# semiPermeableBaffleMassFraction and semiPermeableBaffleVelocity against
# OpenFOAM v1912 reactingFoam: the membrane tutorial's set-up (methane
# and nitrogen in the pipe, air in the sleeve, kEpsilon, chemistry off) on
# a 2-D channel of 40x16 cells split lengthwise by a baffle pair made with
# topoSet and createBaffles (the tutorial's snappyHexMesh geometry is not
# packaged). 20 steps of 2e-4 s.
#
#   membrane     c 0.1 on CH4 and O2, as the tutorial (N2, H2O, CO2: c 0)
#   membraneAll  c 0.1 on N2 (the inert specie) too, and 0.3 on CH4
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest deviation of the reference from its offset.
# Must-fail control: c 0 for CH4 on membranePipe in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/semi_permeable_baffle_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: semi_permeable_baffle_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/reactingFoam/RAS/membrane" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v reactingFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# Every solver to 1e-14 (PBiCGStab/DILU for transport, PCG/DIC for p).
tight() {
    for k in $(foamDictionary -entry solvers -keywords "$1/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$1/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$1/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$1/system/fvSolution"
    done
}

base="$WORK/base"
rm -rf "${base:?}"
cp -r "$TUT/combustion/reactingFoam/RAS/membrane" "$base"
chmod -R u+w "$base"
rm -rf "$base"/log.* "$base/constant/triSurface" "$base/system/snappyHexMeshDict" "$base/system/meshQualityDict"
cat > "$base/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices
(
    (0 0 0) (0.2 0 0) (0.2 0.02 0) (0 0.02 0)
    (0 0 0.01) (0.2 0 0.01) (0.2 0.02 0.01) (0 0.02 0.01)
    (0.2 0.04 0) (0 0.04 0) (0.2 0.04 0.01) (0 0.04 0.01)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (40 8 1) simpleGrading (1 1 1)
    hex (3 2 8 9 7 6 10 11) (40 8 1) simpleGrading (1 1 1)
);
edges ();
boundary
(
    inletPipe { type patch; inGroups (inlet); faces ((0 4 7 3)); }
    inletSleeve { type patch; inGroups (inlet); faces ((3 7 11 9)); }
    outletPipe { type patch; inGroups (outlet); faces ((1 2 6 5)); }
    outletSleeve { type patch; inGroups (outlet); faces ((2 8 10 6)); }
    wall { type wall; faces ((0 1 5 4) (9 11 10 8)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (3 9 8 2) (7 6 10 11)); }
);
mergePatchPairs ();
EOF
cat > "$base/system/topoSetDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name membraneFaces; type faceSet; action new; source boxToFace; box (-1 0.0199 -1) (1 0.0201 1); }
    { name membrane; type faceZoneSet; action new; source setToFaceZone; faceSet membraneFaces; }
);
EOF
cat > "$base/system/setFieldsDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( volScalarFieldValue CH4 0 volScalarFieldValue O2 0.21 volScalarFieldValue N2 0.79 );
regions
(
    boxToCell { box (-1 -1 -1) (1 0.02 1); fieldValues ( volScalarFieldValue CH4 0.5 volScalarFieldValue O2 0 volScalarFieldValue N2 0.5 ); }
);
EOF
c=$base
foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
fd -entry deltaT -set 2e-4 "$c/system/controlDict"
fd -entry endTime -set 0.004 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
# limitedLinear flips on round-off in uniform initial fields: upwind.
sed -i -E 's/Gauss limitedLinearV? 1;/Gauss upwind;/' "$c/system/fvSchemes"
tight "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    createBaffles -overwrite > log.createBaffles 2>&1 && rm -rf 0 && cp -r 0.orig 0 &&
    setFields > log.setFields 2>&1) || { echo "base: mesh preparation failed"; exit 1; }
fd -entry boundaryField.inletPipe.value -set "uniform (1 0 0)" "$c/0/U"

cases=()
declare -A controlOf=()
mk() {
    local c="$WORK/$1"
    rm -rf "${c:?}"
    cp -r "$base" "$c"
    cases+=("$1")
}
mk membrane
controlOf[membrane]="0/CH4 boundaryField.membranePipe.c 0"
mk membraneAll
for p in membranePipe membraneSleeve; do
    o=membraneSleeve
    [ "$p" = membraneSleeve ] && o=membranePipe
    fd -entry "boundaryField.$p.c" -set 0.1 "$WORK/membraneAll/0/N2"
    fd -entry "boundaryField.$p.samplePatch" -set "$o" "$WORK/membraneAll/0/N2"
    fd -entry "boundaryField.$p.c" -set 0.3 "$WORK/membraneAll/0/CH4"
done
controlOf[membraneAll]="0/CH4 boundaryField.membranePipe.c 0"

t=0.004
fields="p@1e5 U T CH4 O2 N2 k epsilon"
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "${v:?}" "${v:?}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && reactingFoam > log.reactingFoam 2>&1) || { echo "$name: reactingFoam failed"; tail "$c/log.reactingFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name (reactingFoam, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields || fail=1
    read -r file key val <<<"${controlOf[$name]}"
    fd -entry "$key" -set "$val" "${v}_control/$file"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 $fields > "${v}_control/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the perturbation"
        cat "${v}_control/compare.txt"
        fail=1
    elif grep -q FAILED "${v}_control/compare.txt"; then
        echo "  must-fail control: detected (as required)"
    else
        echo "  must-fail control: the comparison did not run"
        cat "${v}_control/compare.txt"
        fail=1
    fi
done
if [ "$fail" = 0 ]; then echo "== selected cases passed"; else echo "== FAILED"; exit 1; fi
