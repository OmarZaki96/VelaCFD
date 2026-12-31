#!/usr/bin/env bash
# OpenFOAM 13/14 fvConstraints and Function1 forms in a multi-region case,
# against stored OpenFOAM 14 foamMultiRun results (the of14ContactH case:
# fluid channel over a heated solid, 10 steps).
#   refFixT: the solid held at 350 K by a fixedTemperatureConstraint (the
#            earlier name OpenFOAM 13/14 still accept for fixedTemperature)
#            in system/solid/fvConstraints. The solid solves e in OpenFOAM
#            (VelaCFD: h with Cp = Cv); the constraint was dropped before.
#   refH:    the same constraint in constant/solid/fvConstraints, which
#            OpenFOAM never reads (fvConstraints come from system/ only).
#   refTab:  the fluid inlet T a uniformFixedValue with a table in dictionary
#            form, the form OpenFOAM 13/14 write and decomposePar copies;
#            run after vela decomposePar and reconstructPar.
# Must-fail control: temperature 351.
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_fv_constraints_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
DATA="$HERE/data/of14ContactH"
COMPARE="$HERE/../solvers/compare_fields.py"
TOL=1e-10

fresh() {  # name
    rm -rf "${WORK:?}/$1"
    cp -r "$DATA/case" "$WORK/$1"
}
run() {  # name
    (cd "$WORK/$1" && "$BUILD/vela" > log.vela 2>&1) || { tail -20 "$WORK/$1/log.vela"; exit 1; }
}
compare() {  # name ref -> 0 when both regions match
    local ok=0
    for r in fluid solid; do
        python3 "$COMPARE" "$DATA/$2/$r" "$WORK/$1/0.1/$r" "$TOL" T@300 || ok=1
    done
    return $ok
}
fixT() {  # name directory type temperature
    cat > "$WORK/$1/$2/solid/fvConstraints" << EOF
FoamFile { format ascii; class dictionary; object fvConstraints; }
fixT { type $3; cellZone all; mode uniform; temperature $4; }
EOF
}

echo "== fixedTemperatureConstraint (earlier name) in system/solid/fvConstraints"
fresh fix
fixT fix system fixedTemperatureConstraint 350
run fix
compare fix refFixT

echo "== fixedTemperature (current name)"
fresh fix2
fixT fix2 system fixedTemperature 350
run fix2
compare fix2 refFixT

echo "== must-fail control: temperature 351"
fresh c1
fixT c1 system fixedTemperature 351
run c1
if compare c1 refFixT > /dev/null; then echo "control passed: the gate cannot see the constraint"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== fvConstraints in constant/ (OpenFOAM never reads it)"
fresh misplaced
fixT misplaced constant fixedTemperature 350
run misplaced
grep -q "reads fvConstraints from system/ only" "$WORK/misplaced/log.vela" || { echo "missing ignored notice"; exit 1; }
compare misplaced refH

echo "== uniformFixedValue table in dictionary form through decomposePar and reconstructPar"
fresh tab
sed -i 's/inlet { type fixedValue; value uniform 300; }/inlet { type uniformFixedValue; uniformValue { type table; values 2((0 300)(0.1 340)); } value uniform 300; }/' \
    "$WORK/tab/0/fluid/T"
grep -q uniformFixedValue "$WORK/tab/0/fluid/T"
cat > "$WORK/tab/system/decomposeParDict" << 'EOF'
FoamFile { format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2;
method simple;
simpleCoeffs { n (2 1 1); }
EOF
(cd "$WORK/tab" && "$BUILD/vela" decomposePar -allRegions > log.decompose 2>&1) || { tail -5 "$WORK/tab/log.decompose"; exit 1; }
grep -q "type *table;" "$WORK/tab/processor0/0/fluid/T" || { echo "table not written in dictionary form"; exit 1; }
rm -rf "${WORK:?}/tab/0"
(cd "$WORK/tab" && "$BUILD/vela" reconstructPar -allRegions -withZero > log.reconstruct 2>&1) || { tail -5 "$WORK/tab/log.reconstruct"; exit 1; }
rm -rf "${WORK:?}/tab/processor0" "${WORK:?}/tab/processor1"
run tab
compare tab refTab

echo "== deterministic"
fresh fix3
fixT fix3 system fixedTemperatureConstraint 350
run fix3
for r in fluid solid; do cmp -s "$WORK/fix/0.1/$r/T" "$WORK/fix3/0.1/$r/T" || { echo "non-deterministic $r"; exit 1; }; done

echo "OpenFOAM 13/14 fvConstraints gate passed"
