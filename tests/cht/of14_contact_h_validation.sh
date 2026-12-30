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
#   refPrt:  eddyDiffusivity Prt 0.5 in an OpenFOAM 14 `eddyDiffusivity`
#            sub-dictionary (14 reads <model>, then <model>Coeffs, then RAS)
#   refM1:   kOmegaSST { betaStar 0.12; } (OpenFOAM 14 <model> sub-dictionary)
#   refM3:   betaStar 0.12 in the RAS dictionary itself (optionalSubDict)
#   refBwdRestart:  backward fluid restarted from OpenFOAM 14's 0.05 files
#            (U_0, phi_0, ... are the first step's old-old levels)
#   refSteady:      every region steady (PIMPLE in SIMPLE mode)
#   refSteadyFluid: steady fluid, Euler solid (the solid keeps its ddt)
# Must-fail controls: restart without the _0 files; solid steady against
# refSteadyFluid; betaStar 0.121; the <model> sub-dictionary under a 13 banner; h uniform 801; bare layers under an OpenFOAM 13 banner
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

prt() {  # name body: the fluid's eddyDiffusivity coefficients
    python3 - "$WORK/$1/constant/fluid/thermophysicalTransport" "$2" << 'PY'
import sys
p, body = sys.argv[1], sys.argv[2]
s = open(p).read()
old = "    model eddyDiffusivity;\n    Prt 0.85;\n"
assert old in s
open(p, "w").write(s.replace(old, "    model eddyDiffusivity;\n" + body + "\n"))
PY
}

echo "== eddyDiffusivity Prt from an OpenFOAM 14 <model> sub-dictionary"
fresh prt1
noH prt1
prt prt1 "    Prt 0.85; eddyDiffusivity { Prt 0.5; }"
run prt1
compare prt1 refPrt

echo "== eddyDiffusivity Prt from <model>Coeffs"
fresh prt2
noH prt2
prt prt2 "    eddyDiffusivityCoeffs { Prt 0.5; }"
run prt2
compare prt2 refPrt

echo "== must-fail control: the <model> sub-dictionary under an OpenFOAM 13 banner (not read)"
fresh c5
noH c5
prt c5 "    Prt 0.85; eddyDiffusivity { Prt 0.5; }"
sed -i 's/Version:  14/Version:  13/' "$WORK/c5/system/controlDict"
run c5
if compare c5 refPrt > /dev/null; then echo "control passed: the gate cannot see Prt"; exit 1; fi
echo "  must-fail control: detected (as required)"

compareK() {  # name ref: T and k
    compare "$1" "$2" || return 1
    python3 "$COMPARE" "$DATA/$2/fluid" "$WORK/$1/0.1/fluid" "$TOL" k
}
turb() {  # name line: added to the fluid's RAS dictionary
    sed -i "s/    turbulence on;/    turbulence on;\n$2/" "$WORK/$1/constant/fluid/momentumTransport"
}

echo "== kOmegaSST coefficients from an OpenFOAM 14 <model> sub-dictionary"
fresh m1
noH m1
turb m1 "    kOmegaSST { betaStar 0.12; }"
run m1
compareK m1 refM1

echo "== kOmegaSST coefficients in the RAS dictionary itself (every version reads them)"
fresh m3
noH m3
turb m3 "    betaStar 0.12;"
run m3
compareK m3 refM3

echo "== must-fail control: kOmegaSST { betaStar 0.121; }"
fresh c6
noH c6
turb c6 "    kOmegaSST { betaStar 0.121; }"
run c6
if compareK c6 refM1 > /dev/null; then echo "control passed: the gate cannot see the coefficients"; exit 1; fi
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

qsWall() {  # name side entry: added to that side's coupledTemperature
    local f="$WORK/$1/0/solid/T" k="solid_to_fluid"
    [ "$2" = fluid ] && { f="$WORK/$1/0/fluid/T"; k="fluid_to_solid"; }
    sed -i "s/$k { type coupledTemperature;/$k { type coupledTemperature; $3/" "$f"
}
radiation() {  # name: P1 radiation in the fluid, qr on both sides of the wall
    cp "$DATA/radiation/radiationProperties" "$DATA/radiation/fvModels" "$WORK/$1/constant/fluid/"
    cp "$DATA/radiation/G" "$WORK/$1/0/fluid/G"
    python3 - "$WORK/$1/system/fluid/fvSolution" << 'PY'
import sys
p = sys.argv[1]
s = open(p).read()
j = s.index("{", s.index("solvers"))
open(p, "w").write(s[:j + 1] + '\n    "G.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; }\n' + s[j + 1:])
PY
}

echo "== Qs on the solid's coupled wall (OpenFOAM 14: added after qr)"
fresh qs14
noH qs14
qsWall qs14 solid "Qs 50;"
run qs14
compare qs14 refQs

echo "== qs on the fluid's coupled wall under an OpenFOAM 13 banner (added before qr)"
fresh qs13
noH qs13
qsWall qs13 fluid "qs uniform 400;"
sed -i 's/Version:  14/Version:  13/' "$WORK/qs13/system/controlDict"
run qs13
compare qs13 refQs13

echo "== must-fail control: Qs 51"
fresh c7
noH c7
qsWall c7 solid "Qs 51;"
run c7
if compare c7 refQs > /dev/null; then echo "control passed: the gate cannot see Qs"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== P1 radiation, qr and qrNbr relaxed (qrRelaxation 0.5)"
fresh qrr
noH qrr
radiation qrr
qsWall qrr solid "qrNbr qr; qrRelaxation 0.5;"
qsWall qrr fluid "qr qr; qrRelaxation 0.5;"
run qrr
compare qrr refQrRelax
grep -q "qrPrevious      nonuniform List<scalar>" "$WORK/qrr/0.1/fluid/T" || { echo "qrPrevious not written"; exit 1; }

echo "== must-fail control: qrRelaxation 0.51"
fresh c8
noH c8
radiation c8
qsWall c8 solid "qrNbr qr; qrRelaxation 0.5;"
qsWall c8 fluid "qr qr; qrRelaxation 0.51;"
run c8
if compare c8 refQrRelax > /dev/null; then echo "control passed: the gate cannot see qrRelaxation"; exit 1; fi
echo "  must-fail control: detected (as required)"

restart() {  # name: the relaxed radiation case from OpenFOAM 14's 0.05 files
    fresh "$1"
    noH "$1"
    radiation "$1"
    rm -rf "${WORK:?}/$1/0"
    tar xzf "$DATA/radiation/start0.05.tgz" -C "$WORK/$1"
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$WORK/$1/system/controlDict"
}
echo "== restart from OpenFOAM 14's written time (qrPrevious and P1's qr read)"
restart rst
run rst
compare rst refQrRestart

echo "== must-fail control: restart without qrPrevious"
restart c9
python3 - "$WORK/c9/0.05/fluid/T" << 'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, n = re.subn(r"\n\s*qrPrevious\s+nonuniform List<scalar>\s*\n\d+\n\(\n[^)]*\)\n;", "", s)
assert n == 1
open(p, "w").write(s)
PY
run c9
if compare c9 refQrRestart > /dev/null; then echo "control passed: the gate cannot see qrPrevious"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== must-fail control: restart without P1's qr file"
restart c10
rm "$WORK/c10/0.05/fluid/qr"
run c10
if compare c10 refQrRestart > /dev/null; then echo "control passed: the gate cannot see qr"; exit 1; fi
echo "  must-fail control: detected (as required)"

ddt() {  # name region scheme
    sed -i "s/ddtSchemes { default [A-Za-z]*; }/ddtSchemes { default $3; }/" "$WORK/$1/system/$2/fvSchemes"
}
steady() {  # name: steady fluid with relaxed equations (PIMPLE in SIMPLE mode)
    ddt "$1" fluid steadyState
    sed -i 's/relaxationFactors { equations { ".\*" 1; } }/relaxationFactors { equations { ".*" 0.7; } fields { p_rgh 0.3; } }/' \
        "$WORK/$1/system/fluid/fvSolution"
    printf '\nrelaxationFactors { equations { ".*" 0.9; } }\n' >> "$WORK/$1/system/solid/fvSolution"
}
bwdRestart() {  # name: backward fluid from OpenFOAM 14's 0.05 files of a backward run (U_0, phi_0, ...)
    fresh "$1"
    ddt "$1" fluid backward
    rm -rf "${WORK:?}/$1/0"
    tar xzf "$DATA/backward/start0.05.tgz" -C "$WORK/$1"
    sed -i 's/^startFrom .*/startFrom latestTime;/' "$WORK/$1/system/controlDict"
}
echo "== restart with a backward fluid (the restart's U_0, phi_0, ... are the old levels)"
bwdRestart bwd
run bwd
compare bwd refBwdRestart

echo "== must-fail control: the restart without its _0 files"
bwdRestart c11
rm "$WORK/c11/0.05/fluid/"*_0
run c11
if compare c11 refBwdRestart > /dev/null; then echo "control passed: the gate cannot see U_0"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== steady regions with intersection-mapped walls (VelaCFD stopped at start-up)"
fresh st
steady st
ddt st solid steadyState
run st
compare st refSteady

echo "== steady fluid, transient (Euler) solid: each module takes its own ddtSchemes"
fresh stE
steady stE
run stE
compare stE refSteadyFluid

echo "== must-fail control: the solid steady too"
if compare st refSteadyFluid > /dev/null; then echo "control passed: the gate cannot see the solid's ddt"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== deterministic"
fresh h2
run h2
for r in fluid solid; do cmp -s "$WORK/h/0.1/$r/T" "$WORK/h2/0.1/$r/T" || { echo "non-deterministic $r"; exit 1; }; done

echo "OpenFOAM 14 contact h gate passed"
