#!/usr/bin/env bash
# OpenFOAM 14 radiationProperties: model coefficients in sub-dictionaries
# named after the model ("constant { absorptivity ...; }", "fvDOM { }"),
# which OpenFOAM 14 reads before <model>Coeffs. Coarse hotRadiationRoom
# (P1, 2 steps) against stored OpenFOAM 14 results.
# Must-fail controls: absorptivity 0.51; the same file under an OpenFOAM
# 13 banner (OpenFOAM 13 reads only constantCoeffs: the run must stop).
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_radiation_properties_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
DATA="$HERE/data/of14RadiationProperties"
COMPARE="$HERE/../solvers/compare_fields.py"

fresh() { rm -rf "${WORK:?}/$1"; cp -r "$DATA/case" "$WORK/$1"; }
run() { (cd "$WORK/$1" && "$BUILD/vela" > log.vela 2>&1); }

echo "== P1 with constant { } coefficients"
fresh p1
run p1 || { tail -20 "$WORK/p1/log.vela"; exit 1; }
# G and T only: the closed room's pressure level (and with it U at 1e-6)
# moves with round-off (thread count) in OpenFOAM's mass correction.
python3 "$COMPARE" "$DATA/ref" "$WORK/p1/2" 1e-10 G T@300

echo "== must-fail control: absorptivity 0.51"
fresh c1
sed -i 's/absorptivity    0.5;/absorptivity    0.51;/' "$WORK/c1/constant/radiationProperties"
run c1 || { tail -20 "$WORK/c1/log.vela"; exit 1; }
if python3 "$COMPARE" "$DATA/ref" "$WORK/c1/2" 1e-10 G > /dev/null; then
    echo "control passed: the gate cannot see the coefficients"; exit 1
fi
echo "  must-fail control: detected (as required)"

echo "== must-fail control: OpenFOAM 13 banner (constant { } not read)"
fresh c2
sed -i 's/Version:  14/Version:  13/' "$WORK/c2/system/controlDict"
if run c2; then echo "control ran: an OpenFOAM 13 case read OpenFOAM 14 coefficients"; exit 1; fi
echo "  must-fail control: detected (as required)"

# fvDOM (fvDOM { } coefficients) with grey walls of emissivity 0.8. The
# Foundation's greyDiffusiveRadiation sums each ray's qin as that ray's
# condition last stored it (v1912: the rays' current wall values), which
# moved G by 3% here.
dom() {  # name
    fresh "$1"
    cp -r "$DATA/fvDOM/." "$WORK/$1/"
    rm -f "$WORK/$1/0/G"
}
echo "== fvDOM with fvDOM { } coefficients, emissivity 0.8"
dom d1
run d1 || { tail -20 "$WORK/d1/log.vela"; exit 1; }
python3 "$COMPARE" "$DATA/refFvDOM" "$WORK/d1/2" 1e-10 G T@300

echo "== must-fail control: fvDOM wall emissivity 0.81"
dom c3
sed -i 's/emissivity      uniform 0.8;/emissivity      uniform 0.81;/' "$WORK/c3/0/IDefault"
run c3 || { tail -20 "$WORK/c3/log.vela"; exit 1; }
if python3 "$COMPARE" "$DATA/refFvDOM" "$WORK/c3/2" 1e-10 G > /dev/null; then
    echo "control passed: the gate cannot see the wall reflection"; exit 1
fi
echo "  must-fail control: detected (as required)"

# A single-region externalTemperature wall taking qr from the radiation
# model (relaxed by qrRelaxation, qrPrevious written for a restart).
ext() {  # name relaxation
    fresh "$1"
    python3 - "$WORK/$1/0/T" "$2" <<'PY'
import re, sys
p, r = sys.argv[1], sys.argv[2]
s = open(p).read()
s = re.sub(r'(\n\s*fixedWalls\s*\{)[^}]*\}', r'\1 type externalTemperature; h uniform 5; Ta constant 290; qr qr; qrRelaxation ' + r + '; relaxation 0.8; value uniform 300; }', s, count=1)
open(p, 'w').write(s)
PY
}
echo "== externalTemperature with qr from P1"
ext e1 0.5
run e1 || { tail -20 "$WORK/e1/log.vela"; exit 1; }
python3 "$COMPARE" "$DATA/refExtQr" "$WORK/e1/2" 1e-10 G T@300
grep -q qrPrevious "$WORK/e1/2/T" || { echo "qrPrevious not written"; exit 1; }

echo "== must-fail control: qrRelaxation 0.6"
ext c4 0.6
run c4 || { tail -20 "$WORK/c4/log.vela"; exit 1; }
if python3 "$COMPARE" "$DATA/refExtQr" "$WORK/c4/2" 1e-10 T@300 > /dev/null; then
    echo "control passed: the gate cannot see qr"; exit 1
fi
echo "  must-fail control: detected (as required)"

echo "OpenFOAM 14 radiationProperties gate passed"
