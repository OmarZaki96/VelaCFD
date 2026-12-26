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

echo "OpenFOAM 14 radiationProperties gate passed"
