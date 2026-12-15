#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Stress-analysis solvers against OpenFOAM v1912: solidDisplacementFoam on
# the plateHole tutorial (a plate with a hole under tension: symmetry
# planes, tractionDisplacement patches, leastSquares gradients) and
# variants, run by OpenFOAM and by `vela -strict` with converged linear
# solves (PCG/DIC to 1e-14); D, sigma and sigmaEq (and T) must agree to
# 1e-9 of the largest reference value.
#
#   plateHole           the tutorial, 100 iterations (steadyState d2dt2)
#   plateHoleStrain     planeStress no (plane strain)
#   plateHolePressure   a pressure on the hole, 3 correctors with a D
#                       tolerance that stops them early
#   plateHoleThermal    thermalStress yes, the hole at 400 K (T solved first,
#                       grad(3K alpha T) in the D equation, sigma - 3K alpha T)
#   plateHoleDynamic    d2dt2 Euler (elastic waves), 20 small time steps
#   plateHoleNonCompact compactNormalStress no (div of the matrix flux)
#   plateHoleRestart    continued from OpenFOAM's iteration 50
#   plateHoleCubic      Gauss cubic gradients and stress divergence, 20 iterations
#   plateHoleNonCompactCubic  the same with compactNormalStress no
#
# and solidEquilibriumDisplacementFoam on the beamEndLoad tutorial (a
# cantilever with an end load; corrections Dcorr accelerated by
# accelerationFactor):
#   beamEndLoad         the tutorial's Gauss cubic schemes, nu 0,
#                       accelerationFactor 2, 500 iterations
#   beamEndLoadNu       Gauss linear, nu 0.3, accelerationFactor 0.1 (plane
#                       strain diverges in v1912 too)
#
# Must-fail controls: each comparison is repeated with E changed by 0.1% in
# the VelaCFD copy and must FAIL. The Gauss cubic cases also repeat it with
# Gauss linear in place of Gauss cubic, which must FAIL too. A determinism gate runs plateHole twice
# with binary output and requires identical bytes; its control changes E
# by one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/stressAnalysis/openfoam_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v solidEquilibriumDisplacementFoam >/dev/null || { echo "OpenFOAM is not sourced (solidDisplacementFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/stressAnalysis/solidDisplacementFoam/plateHole" ]; then TUT=$d/stressAnalysis; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v solidDisplacementFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# Scales the E value of constant/mechanicalProperties (factor, or "ulp").
scaleE() {  # case how
    python3 - "$1/constant/mechanicalProperties" "$2" <<'EOF'
import math, re, sys
path, how = sys.argv[1:3]
text = open(path).read()
m = re.search(r"(\bE\s*\{[^}]*?\bvalue\s+)([-+0-9.eE]+)(\s*;)", text)
if not m:
    sys.exit(f"{path}: no E value")
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(path, "w").write(text[: m.start(2)] + repr(new) + text[m.end(2):])
print(f"  control: E {old!r} -> {new!r}")
EOF
}

base="$WORK/plateHoleBase"
rm -rf "$base" && cp -r "$TUT/solidDisplacementFoam/plateHole" "$base" && chmod -R u+w "$base" && rm -rf "$base"/log.*
(cd "$base" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
fd -entry 'solvers/"(D|T)"' -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' \
    "$base/system/fvSolution"
fd -entry writePrecision -set 17 "$base/system/controlDict"
newCase() { rm -rf "$2" && cp -r "$1" "$2" && rm -rf "$2"/log.*; }

cases=()
c="$WORK/plateHole"
newCase "$base" "$c"
cases+=("plateHole 100 solidDisplacementFoam")

c="$WORK/plateHoleStrain"
newCase "$base" "$c"
sed -i 's/^planeStress .*/planeStress     no;/' "$c/constant/mechanicalProperties"
fd -entry endTime -set 20 "$c/system/controlDict"
cases+=("plateHoleStrain 20 solidDisplacementFoam")

c="$WORK/plateHolePressure"
newCase "$base" "$c"
fd -entry boundaryField/hole/pressure -set "uniform 5000" "$c/0/D"
fd -entry stressAnalysis/nCorrectors -set 3 "$c/system/fvSolution"
fd -entry stressAnalysis/D -set 1e-3 "$c/system/fvSolution"
fd -entry endTime -set 20 "$c/system/controlDict"
cases+=("plateHolePressure 20 solidDisplacementFoam")

c="$WORK/plateHoleThermal"
newCase "$base" "$c"
sed -i 's/^thermalStress .*/thermalStress   yes;/' "$c/constant/thermalProperties"
fd -entry boundaryField/hole -set "{ type fixedValue; value uniform 400; }" "$c/0/T"
fd -entry deltaT -set 2 "$c/system/controlDict"
fd -entry endTime -set 40 "$c/system/controlDict"
cases+=("plateHoleThermal 40 solidDisplacementFoam")

c="$WORK/plateHoleDynamic"
newCase "$base" "$c"
fd -entry d2dt2Schemes/default -set Euler "$c/system/fvSchemes"
fd -entry deltaT -set 1e-6 "$c/system/controlDict"
fd -entry endTime -set 2e-05 "$c/system/controlDict"
cases+=("plateHoleDynamic 2e-05 solidDisplacementFoam")

c="$WORK/plateHoleNonCompact"
newCase "$base" "$c"
fd -entry stressAnalysis/compactNormalStress -set no "$c/system/fvSolution"
fd -entry endTime -set 20 "$c/system/controlDict"
cases+=("plateHoleNonCompact 20 solidDisplacementFoam")

c="$WORK/plateHoleRestart"
newCase "$base" "$c"
fd -entry endTime -set 50 "$c/system/controlDict"
fd -entry writeInterval -set 50 "$c/system/controlDict"
(cd "$c" && solidDisplacementFoam > log.warm 2>&1) || { echo "plateHoleRestart: warm start failed"; exit 1; }
fd -entry startFrom -set latestTime "$c/system/controlDict"
fd -entry endTime -set 60 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
cases+=("plateHoleRestart 60 solidDisplacementFoam")

for v in Cubic NonCompactCubic; do
    c="$WORK/plateHole$v"
    newCase "$base" "$c"
    for e in gradSchemes/default 'gradSchemes/grad(D)' 'gradSchemes/grad(T)' divSchemes/default 'divSchemes/div(sigmaD)'; do
        fd -entry "$e" -set "Gauss cubic" "$c/system/fvSchemes"
    done
    fd -entry endTime -set 20 "$c/system/controlDict"
    fd -entry writeInterval -set 20 "$c/system/controlDict"
    cases+=("plateHole$v 20 solidDisplacementFoam cubic")
done
fd -entry stressAnalysis/compactNormalStress -set no "$WORK/plateHoleNonCompactCubic/system/fvSolution"

beam="$WORK/beamEndLoad"
newCase "$TUT/solidEquilibriumDisplacementFoam/beamEndLoad" "$beam"
chmod -R u+w "$beam"
(cd "$beam" && blockMesh > log.blockMesh 2>&1) || { echo "beamEndLoad: blockMesh failed"; exit 1; }
fd -entry 'solvers/"(D|Dcorr)"' -set '{ solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }' \
    "$beam/system/fvSolution"
fd -entry writePrecision -add 17 "$beam/system/controlDict"
fd -entry endTime -set 500 "$beam/system/controlDict"
fd -entry writeInterval -set 250 "$beam/system/controlDict"
cases+=("beamEndLoad 500 solidEquilibriumDisplacementFoam cubic")
c="$WORK/beamEndLoadNu"
newCase "$beam" "$c"
fd -entry gradSchemes/default -set "Gauss linear" "$c/system/fvSchemes"
fd -entry divSchemes/default -set "Gauss linear" "$c/system/fvSchemes"
fd -entry interpolationSchemes/default -set linear "$c/system/fvSchemes"
python3 - "$c/constant/mechanicalProperties" <<'EOF'
import re, sys
p = sys.argv[1]
t = open(p).read()
t = re.sub(r"(\bnu\s*\{[^}]*?\bvalue\s+)[-+0-9.eE]+", r"\g<1>0.3", t)
open(p, "w").write(t)
EOF
fd -entry stressAnalysis/accelerationFactor -set 0.1 "$c/system/fvSolution"
fd -entry endTime -set 200 "$c/system/controlDict"
fd -entry writeInterval -set 200 "$c/system/controlDict"
cases+=("beamEndLoadNu 200 solidEquilibriumDisplacementFoam")

fail=0
vela() { "$BUILD/vela" -strict -case "$1" > "$2" 2>&1; }
for entry in "${cases[@]}"; do
    read -r name t app scheme <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $app > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    fields="D sigma sigmaEq"
    [ -f "$c/$t/T" ] && fields="$fields T"
    echo "== $name ($app, t = $t)"
    # shellcheck disable=SC2086
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-9 $fields || fail=1
    scaleE "${v}_control" 1.001
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-9 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see E x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    if [ "$scheme" = cubic ]; then
        # The same with Gauss linear: the gate must see the cubic correction.
        rm -rf "${v}_linear" && cp -r "$c" "${v}_linear"
        rm -rf "${v}_linear/$t" "${v}_linear"/log.*
        sed -i 's/Gauss cubic/Gauss linear/' "${v}_linear/system/fvSchemes"
        vela "${v}_linear" "${v}_linear/log.vela" || { echo "$name: linear control failed"; fail=1; continue; }
        # shellcheck disable=SC2086
        if python3 "$COMPARE" "${v}_linear/$t" "$c/$t" 1e-9 $fields > "${v}_linear/compare.txt"; then
            echo "  Gauss linear control: PASSED the comparison, so the gate cannot see Gauss cubic"
            cat "${v}_linear/compare.txt"; fail=1
        else
            echo "  Gauss linear control: detected (as required)"
        fi
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism: the same run twice gives identical bytes (binary output);
# one ULP in E gives different bytes.
d="$WORK/determinism"
for k in 1 2 ulp; do
    newCase "$base" "$d$k"
    fd -entry endTime -set 20 "$d$k/system/controlDict"
    fd -entry writeInterval -set 20 "$d$k/system/controlDict"
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
scaleE "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; dfail=1; }; done
echo "== determinism (plateHole, 20 iterations, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/20" && cat D sigma sigmaEq) <(cd "${d}2/20" && cat D sigma sigmaEq); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/20" && cat D sigma sigmaEq) <(cd "${d}ulp/20" && cat D sigma sigmaEq); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all stress-analysis validation gates passed"
