#!/usr/bin/env bash
# OpenFOAM 13/14 anisotropic solids (constAnisoSolidThermo, thermophysical
# transport model anisotropic) against stored foamMultiRun results (the
# of14ContactH case: fluid channel over a heated solid, 10 steps). Kappa
# (380 40 380) turned 45 degrees about z, so it is aligned with no wall:
#   - the solid's energy: -fvc::laplacian(Kappa, T), explicit and seeing the
#     walls before their update, - fvm::laplacianCorrection(Kappa/Cv, e);
#   - each wall's kappa is n & Kappa & n;
#   - the coupled wall takes both sides' tangential flux correction
#     qCorr = -((n & Kappa) - n (n & Kappa & n)) & grad(T).
#   refAniso:   OpenFOAM 14
#   refAniso13: OpenFOAM 13 (the same case under a 13 banner)
# Must-fail controls: Kappa (380 41 380); the rotation left out.
set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_anisotropic_solid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
DATA="$HERE/data/of14ContactH"
COMPARE="$HERE/../solvers/compare_fields.py"
TOL=1e-10

aniso() {  # name kappa e1
    rm -rf "${WORK:?}/$1"
    cp -r "$DATA/case" "$WORK/$1"
    sed -i "s/^thermoType constSolidThermo;/thermoType constAnisoSolidThermo;/; s/^kappa { type uniform; value 380; }/Kappa { type uniform; value $2; }/" \
        "$WORK/$1/constant/solid/physicalProperties"
    grep -q "^Kappa" "$WORK/$1/constant/solid/physicalProperties"
    cat > "$WORK/$1/constant/solid/thermophysicalTransport" << EOF
FoamFile { format ascii; class dictionary; object thermophysicalTransport; }
model anisotropic;
coordinateSystem
{
    type        cartesian;
    origin      (0 0 0);
    coordinateRotation { type axesRotation; e1 $3; e3 (0 0 1); }
}
EOF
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

echo "== anisotropic solid, OpenFOAM 14"
aniso a14 "(380 40 380)" "(1 1 0)"
run a14
grep -q "Kappa is not aligned with patch solid_to_fluid" "$WORK/a14/log.vela" || { echo "missing alignment message"; exit 1; }
compare a14 refAniso

echo "== anisotropic solid, OpenFOAM 13"
aniso a13 "(380 40 380)" "(1 1 0)"
sed -i 's/Version:  14/Version:  13/' "$WORK/a13/system/controlDict"
run a13
compare a13 refAniso13

echo "== must-fail control: Kappa (380 41 380)"
aniso c1 "(380 41 380)" "(1 1 0)"
run c1
if compare c1 refAniso > /dev/null; then echo "control passed: the gate cannot see Kappa"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== must-fail control: no rotation"
aniso c2 "(380 40 380)" "(1 0 0)"
run c2
if compare c2 refAniso > /dev/null; then echo "control passed: the gate cannot see the coordinate system"; exit 1; fi
echo "  must-fail control: detected (as required)"

echo "== deterministic"
aniso a14b "(380 40 380)" "(1 1 0)"
run a14b
for r in fluid solid; do cmp -s "$WORK/a14/0.1/$r/T" "$WORK/a14b/0.1/$r/T" || { echo "non-deterministic $r"; exit 1; }; done

echo "OpenFOAM 13/14 anisotropic solid gate passed"
