#!/usr/bin/env bash
# OpenFOAM 14 coupledTemperature contact conductance `h` against stored
# OpenFOAM 14 foamMultiRun results (fluid channel over a heated solid, 10
# steps). OpenFOAM 14 moved wall layers into h (a uniform value or
# wallLayersHeatTransferCoefficient); each side's h lowers the neighbour's
# kappa*deltaCoeffs, KD -> KD h/(h + KD). It no longer reads bare
# thicknessLayers/kappaLayers, which OpenFOAM 13 applied.
#   refH:    solid side h uniform 800, fluid side wallLayers (0.001/0.3 + 0.002/1)
#   refNone: no h (and the same as bare thicknessLayers, which 14 ignores)
# externalTemperature in OpenFOAM 14 the same way: layers only through h
# (externalWallLayersHeatTransferCoefficient: 1/(1/h + sum t/k), the
# radiative part added after), bare layers ignored.
#   refE4:   external h with layers and emissivity 0.5
#   refE2:   external h uniform 10 with bare layers (ignored)
# Must-fail controls: h uniform 801; bare layers under an OpenFOAM 13 banner
# (coupled and external); external kappaLayers 0.051.
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_contact_h_validation.sh <build-dir> [work-dir]}" && pwd)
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
noH() {  # name: drop both h entries
    sed -i 's/ h uniform 800;//' "$WORK/$1/0/solid/T"
    sed -i 's/ h { type wallLayersHeatTransferCoefficient; thicknessLayers 2(0.001 0.002); kappaLayers 2(0.3 1); }//' \
        "$WORK/$1/0/fluid/T"
}

echo "== h on both sides"
fresh h
run h
compare h refH

echo "== bare thicknessLayers (ignored by OpenFOAM 14)"
fresh bare
noH bare
sed -i 's/type coupledTemperature;/type coupledTemperature; thicknessLayers (0.002 0.001); kappaLayers (0.5 0.2);/' \
    "$WORK/bare/0/solid/T"
run bare
grep -q "does not read thicknessLayers" "$WORK/bare/log.vela" || { echo "missing ignored notice"; exit 1; }
compare bare refNone

plate() {  # name condition: the solid's outer wall
    sed -i "s|plate { type zeroGradient; }|plate { $2 }|" "$WORK/$1/0/solid/T"
}
E4="type externalTemperature; h { type externalWallLayersHeatTransferCoefficient; h 10; thicknessLayers (0.002); kappaLayers (0.05); } emissivity 0.5; Ta constant 350; value uniform 400;"
E2="type externalTemperature; h uniform 10; thicknessLayers (0.002); kappaLayers (0.05); Ta constant 350; value uniform 400;"

echo "== externalTemperature: h externalWallLayersHeatTransferCoefficient with emissivity"
fresh e4
noH e4
plate e4 "$E4"
run e4
compare e4 refE4

echo "== externalTemperature: bare thicknessLayers (ignored by OpenFOAM 14)"
fresh e2
noH e2
plate e2 "$E2"
run e2
grep -q "externalTemperature does not read thicknessLayers" "$WORK/e2/log.vela" || { echo "missing ignored notice"; exit 1; }
compare e2 refE2

echo "== must-fail control: external wall layers kappa 0.051"
fresh c3
noH c3
plate c3 "${E4/kappaLayers (0.05)/kappaLayers (0.051)}"
run c3
if compare c3 refE4 > /dev/null; then echo "control passed: the gate cannot see the external layers"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== must-fail control: bare external layers under an OpenFOAM 13 banner (applied)"
fresh c4
noH c4
plate c4 "$E2"
sed -i 's/Version:  14/Version:  13/' "$WORK/c4/system/controlDict"
run c4
if compare c4 refE2 > /dev/null; then echo "control passed: the gate cannot see the external layers"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== must-fail control: h uniform 801"
fresh c1
sed -i 's/h uniform 800;/h uniform 801;/' "$WORK/c1/0/solid/T"
run c1
if compare c1 refH > /dev/null; then echo "control passed: the gate cannot see h"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== must-fail control: bare layers under an OpenFOAM 13 banner (applied)"
fresh c2
noH c2
sed -i 's/type coupledTemperature;/type coupledTemperature; thicknessLayers (0.002 0.001); kappaLayers (0.5 0.2);/' \
    "$WORK/c2/0/solid/T"
sed -i 's/Version:  14/Version:  13/' "$WORK/c2/system/controlDict"
run c2
if compare c2 refNone > /dev/null; then echo "control passed: the gate cannot see the layers"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== deterministic"
fresh h2
run h2
for r in fluid solid; do cmp -s "$WORK/h/0.1/$r/T" "$WORK/h2/0.1/$r/T" || { echo "non-deterministic $r"; exit 1; }; done

echo "OpenFOAM 14 contact h gate passed"
