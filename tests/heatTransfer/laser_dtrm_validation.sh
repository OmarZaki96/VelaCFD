#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# laserDTRM radiation (a laser beam as discrete transfer rays) validated
# against OpenFOAM v1912: buoyantPimpleFoam hotRoom (coarsened to 10x5x10
# cells, laminar, the ceiling's lumpedMassWallTemperature a fixed 300 K)
# with libs (laserDTRM) and a slanted beam entering under the ceiling, run
# by both codes with tight solvers. U, p_rgh, p, T, phi and the absorbed
# power Q are compared, and the DTRMCloud files (the rays seeded after the
# last calculation: positions, coordinates, origId) must be identical.
#
#   laserGaussian  Gaussian beam (sigma 0.5), 3 rings x 8 sectors, one ray
#                  seeded outside the mesh, constantAbsorptionEmission
#                  a = 0.1, e = 0.05, solverFreq 1
#   laserMoving    uniform beam whose focal point moves and whose power
#                  rises (tables): the rays of a calculation are those
#                  seeded at the previous one; emission E = 50, solverFreq 2
#   laserPeak      GaussianPeak (I0, sigma 0.4), 4 rings x 12 sectors,
#                  steep beam, a = 1 (rays drop below 1% inside the room)
#   laserPool      two phases (alpha.liquid, alpha.gas read by a readFields
#                  function object, as v1912 looks them up by name): a
#                  liquid pool under the beam, localDensityAbsorptionEmission
#                  and FresnelLaser reflection at the pool surface (the
#                  reflected rays join the cloud and move in the same pass)
#   laserDrop      a liquid ball (staircase surface: varied interface
#                  normals, interpolated to the points and onto the faces
#                  the rays hit) with Fresnel reflection (nk1, nk2)
#
# Must-fail control: the absorptivity x 1.001 in the VelaCFD copy (the
# liquid's aCoeff in the two-phase cases).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/heatTransfer/laser_dtrm_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: laser_dtrm_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v buoyantPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (buoyantPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantPimpleFoam/hotRoom" ]; then
        TUT=$d/heatTransfer/buoyantPimpleFoam/hotRoom
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v buoyantPimpleFoam), tutorial: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() when a case loads
# libs, so OpenFOAM runs with a small LD_PRELOAD shim, as in
# tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }

base() {  # dir
    local c=$1
    rm -rf "$c" && cp -r "$TUT" "$c" && chmod -R u+w "$c"
    rm -rf "$c/0" && cp -r "$c/0.orig" "$c/0" && rm -f "$c"/0/{k,epsilon,nut,alphat}
    sed -i 's/(20 10 20)/(10 5 10)/' "$c/system/blockMeshDict"
    sed -i 's/^simulationType.*/simulationType laminar;/' "$c/constant/turbulenceProperties"
    fd -entry boundaryField/ceiling -set '{ type fixedValue; value uniform 300; }' "$c/0/T"
    for kv in "endTime 10" "deltaT 2" "writeInterval 5" "writePrecision 15"; do
        set -- $kv; fd -entry "$1" -set "$2" "$c/system/controlDict"
    done
    fd -entry libs -add '("liblaserDTRM.so")' "$c/system/controlDict"
    for k in p_rgh p_rghFinal; do
        fd -entry "solvers/$k" -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }' "$c/system/fvSolution"
    done
    for k in '"(U|h|e|k|epsilon|R)"' '"(U|h|e|k|epsilon|R)Final"'; do
        fd -entry "solvers/$k" -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }' "$c/system/fvSolution"
    done
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && setFields > log.setFields 2>&1) ||
        { echo "$c: case generation failed"; exit 1; }
}
radiation() {  # dir body
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object radiationProperties; }\nradiation on;\nradiationModel laserDTRM;\n%s\nscatterModel none;\nsootModel none;\n' \
        "$2" > "$1/constant/radiationProperties"
}
phases() {  # dir setFields-source source-settings
    local c=$1 ph v
    for ph in liquid gas; do
        v=0; [ $ph = gas ] && v=1
        printf 'FoamFile { version 2.0; format ascii; class volScalarField; object alpha.%s; }\ndimensions [0 0 0 0 0 0 0];\ninternalField uniform %s;\nboundaryField { ".*" { type zeroGradient; } }\n' \
            "$ph" "$v" > "$c/0/alpha.$ph"
    done
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }\ndefaultFieldValues ( volScalarFieldValue alpha.liquid 0 volScalarFieldValue alpha.gas 1 );\nregions ( %s { %s fieldValues ( volScalarFieldValue alpha.liquid 1 volScalarFieldValue alpha.gas 0 ); } );\n' \
        "$2" "$3" > "$c/system/setFieldsDict"
    (cd "$c" && setFields > log.setFieldsPhases 2>&1) || { echo "$c: setFields failed"; exit 1; }
    fd -entry functions -set '{ readAlpha { type readFields; libs ("libfieldFunctionObjects.so"); fields (alpha.liquid alpha.gas); } }' \
        "$c/system/controlDict"
    # v1912's laserDTRM reads phase pairs with the multiphase systems library.
    fd -entry libs -set '("libIncompressibleMultiphaseSystems.so" "liblaserDTRM.so")' "$c/system/controlDict"
}
localDensity='absorptionEmissionModel localDensityAbsorptionEmission;
localDensityAbsorptionEmissionCoeffs
{
    alphaNames (alpha.liquid alpha.gas);
    aCoeff (0.5 0.02);
    eCoeff (0 0.01);
    ECoeff (0 5);
}'
absorption() {  # a e E
    printf 'absorptionEmissionModel constantAbsorptionEmission;\nconstantAbsorptionEmissionCoeffs\n{\n    absorptivity absorptivity [0 -1 0 0 0 0 0] %s;\n    emissivity emissivity [0 -1 0 0 0 0 0] %s;\n    E E [1 -1 -3 0 0 0 0] %s;\n}\n' "$1" "$2" "$3"
}

cases=()
c="$WORK/laserGaussian"
base "$c"
radiation "$c" "solverFreq 1;
mode Gaussian;
sigma 0.5;
nTheta 8;
nr 3;
focalLaserPosition constant (5.1 4.9 4.9);
laserDirection constant (0.1 -1 0.05);
focalLaserRadius 1.2;
laserPower constant 1e5;
$(absorption 0.1 0.05 0)"
cases+=(laserGaussian)

c="$WORK/laserMoving"
base "$c"
radiation "$c" "solverFreq 2;
mode uniform;
nTheta 6;
nr 2;
focalLaserPosition table ((0 (5.1 4.9 4.9)) (10 (6.3 4.8 4.1)));
laserDirection constant (-0.2 -1 0.1);
focalLaserRadius 0.8;
laserPower table ((0 5e4) (10 2e5));
$(absorption 0.1 0.05 50)"
cases+=(laserMoving)

c="$WORK/laserPeak"
base "$c"
radiation "$c" "solverFreq 1;
mode GaussianPeak;
I0 2e5;
sigma 0.4;
nTheta 12;
nr 4;
focalLaserPosition constant (4.7 4.95 5.2);
laserDirection constant (0.02 -1 -0.03);
focalLaserRadius 1;
laserPower constant 1e5;
$(absorption 1.0 0 0)"
cases+=(laserPeak)

c="$WORK/laserPool"
base "$c"
phases "$c" boxToCell "box (-1 -1 -1) (11 1.6 11);"
radiation "$c" "solverFreq 1;
mode Gaussian;
sigma 0.5;
nTheta 8;
nr 3;
focalLaserPosition constant (5.1 4.9 4.9);
laserDirection constant (0.3 -1 0.2);
focalLaserRadius 1.2;
laserPower constant 1e5;
reflectionModel
(
    (gas to liquid) { type FresnelLaser; epsilon 2; }
);
$localDensity"
cases+=(laserPool)

c="$WORK/laserDrop"
base "$c"
phases "$c" sphereToCell "centre (5.3 0.6 5.4); radius 2.3;"
radiation "$c" "solverFreq 1;
mode uniform;
nTheta 10;
nr 3;
focalLaserPosition constant (5.2 4.9 4.8);
laserDirection constant (0.05 -1 0.08);
focalLaserRadius 1.8;
laserPower constant 2e5;
alphaCut 0.4;
reflectionModel
(
    (gas and liquid) { type Fresnel; FresnelCoeffs { nk1 (1 0); nk2 (2.5 3.2); } }
);
$localDensity"
cases+=(laserDrop)

body() { sed -n '/^\/\/ \* \*/,$p' "$1" | grep -v '^// \*' | sed '/^$/d'; }
fail=0
for name in "${cases[@]}"; do
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
    (cd "$c" && of buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1) ||
        { echo "$name: buoyantPimpleFoam failed"; tail "$c/log.buoyantPimpleFoam"; exit 1; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name (t = 10)"
    python3 "$COMPARE" "$v/10" "$c/10" 1e-7 U p_rgh p T phi Q || fail=1
    for f in lagrangian/DTRMCloud/positions lagrangian/DTRMCloud/coordinates lagrangian/DTRMCloud/origId \
        lagrangian/DTRMCloud/origProcId uniform/lagrangian/DTRMCloud/cloudProperties; do
        if [ -f "$v/10/$f" ] && cmp -s <(body "$v/10/$f") <(body "$c/10/$f"); then
            echo "  $f: identical"
        else
            echo "  $f: DIFFERS"; fail=1
        fi
    done
    a=$(grep -E "^Move particles|^Seeding missed" "$v/log.vela" || true)
    b=$(grep -E "^Move particles|^Seeding missed" "$c/log.buoyantPimpleFoam" || true)
    if [ "$a" = "$b" ]; then echo "  rays moved and seeds missed: identical"; else echo "  rays moved/missed: DIFFER"; fail=1; fi
    # Must-fail control: absorptivity x 1.001.
    python3 - "${v}_control/constant/radiationProperties" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"(absorptivity absorptivity \[0 -1 0 0 0 0 0\]) ([0-9.e+-]+);",
           lambda m: f"{m.group(1)} {float(m.group(2)) * 1.001!r};", s)
s = s.replace("aCoeff (0.5 0.02);", "aCoeff (0.5005 0.02);")
open(p, "w").write(s)
PY
    "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 ||
        { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/10" "$c/10" 1e-7 U p_rgh p T phi Q > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see absorptivity x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all laserDTRM validation gates passed"
