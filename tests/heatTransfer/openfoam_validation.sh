#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Buoyant heat-transfer solvers against OpenFOAM v1912: the tutorials of
# buoyantBoussinesqSimpleFoam, buoyantBoussinesqPimpleFoam, buoyantSimpleFoam
# and buoyantPimpleFoam are run by OpenFOAM and by `vela -strict` with tight
# linear-solver tolerances, and U, p_rgh, p, T, phi (and alphat and the
# turbulence fields where the case has them) are compared: the largest
# difference must be below the case's tolerance times the largest reference
# value. The Boussinesq solvers agree to about 1e-10 (tolerance 1e-7). The
# compressible ones solve for p_rgh around 1e5 Pa, so a converged pressure
# solve is only defined to about 1e-9 Pa, which moves U by ~1e-8 per step:
# their tolerance is 1e-6, over a few steps.
#
#   hotRoomSimple        buoyantBoussinesqSimpleFoam hotRoom (kEpsilon,
#                        alphatJayatillekeWallFunction, p_rgh relaxation)
#   hotRoomPimple        buoyantBoussinesqPimpleFoam hotRoom (PISO, 2 correctors)
#   hotRoomPimpleOuter   the same with the momentum predictor and 2 outer
#                        correctors (relaxed)
#   BenardCells          buoyantBoussinesqPimpleFoam BenardCells (laminar)
#   buoyantCavity        buoyantSimpleFoam buoyantCavity (kOmegaSST, closed
#                        volume, compressible::alphatWallFunction), coarsened,
#                        continued for 5 iterations from OpenFOAM's
#                        iteration 20 (from rest, the first fluxes are
#                        round-off and h ~ 3e5 J/kg amplifies them). The
#                        frontAndBack nutUWallFunction is nutkWallFunction
#                        (nutUWallFunction is not implemented).
#   hotRoomCompressible  buoyantPimpleFoam hotRoom (kEpsilon, p_rgh with
#                        no fixed level, so p from the initial mass),
#                        coarsened; the ceiling's lumpedMassWallTemperature
#                        (not implemented) is a fixed 300 K
#   hotRoomCompressibleOuter  the same with 2 outer correctors and
#                        relaxation
#   hotRoomBuoyantKEpsilon  hotRoomCompressible with buoyantKEpsilon
#
# Must-fail controls: each comparison is repeated with nu (mu for the
# compressible solvers) changed by 0.1% in the VelaCFD copy, and that
# comparison must FAIL. Determinism gates run hotRoomSimple and
# hotRoomCompressible twice with binary output and require identical bytes;
# their controls change nu (mu) by one unit in the last place and require
# different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/heatTransfer/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v buoyantBoussinesqSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (buoyantBoussinesqSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
PERTURB="$HERE/../solvers/perturb_nu.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantBoussinesqSimpleFoam/hotRoom" ]; then TUT=$d/heatTransfer; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v buoyantBoussinesqSimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
# tutorial dst endTime writeInterval (time steps) [blockMesh cells]
tutorialCase() {
    local c=$2
    rm -rf "$c"
    cp -r "$TUT/$1" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/log.*
    if [ -n "${5:-}" ]; then
        sed -i -E "s/hex \(([0-9 ]+)\) \([0-9 ]+\)/hex (\1) ($5)/" "$c/system/blockMeshDict"
    fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$c: blockMesh failed"; exit 1; }
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    if [ -f "$c/system/setFieldsDict" ] && { [ -f "$c/0/T.orig" ] || [ -d "$c/0.orig" ]; }; then
        [ -f "$c/0/T.orig" ] && cp "$c/0/T.orig" "$c/0/T"
        (cd "$c" && setFields > log.setFields 2>&1) || { echo "$c: setFields failed"; exit 1; }
    fi
    # Function objects need the digest shim of Ubuntu's v1912 package and
    # are validated elsewhere.
    foamDictionary -entry functions -remove "$c/system/controlDict" > /dev/null 2>&1 || true
    fd -entry endTime -set "$3" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$4" "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry purgeWrite -set 0 "$c/system/controlDict"
    for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A fieldList=() app=() tol=() warm=() perturb=()
turbFields="U p_rgh p T phi alphat nut k epsilon"

c="$WORK/hotRoomSimple"
tutorialCase buoyantBoussinesqSimpleFoam/hotRoom "$c" 20 20
cases+=("hotRoomSimple 20")
app[hotRoomSimple]=buoyantBoussinesqSimpleFoam
fieldList[hotRoomSimple]=$turbFields

c="$WORK/hotRoomPimple"
tutorialCase buoyantBoussinesqPimpleFoam/hotRoom "$c" 40 20
# Every solve of this PISO case is a final one: the non-final relTol
# (set to 0 above) is never read, by OpenFOAM either.
fd -entry 'solvers/"(U|T|k|epsilon|R)"/relTol' -remove "$c/system/fvSolution"
cases+=("hotRoomPimple 40")
app[hotRoomPimple]=buoyantBoussinesqPimpleFoam
fieldList[hotRoomPimple]=$turbFields

c="$WORK/hotRoomPimpleOuter"
tutorialCase buoyantBoussinesqPimpleFoam/hotRoom "$c" 20 10
fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry relaxationFactors -set '{ fields { p_rgh 0.7; p_rghFinal 1; } equations { "(U|T|k|epsilon)" 0.7; ".*Final" 1; } }' \
    "$c/system/fvSolution"
cases+=("hotRoomPimpleOuter 20")
app[hotRoomPimpleOuter]=buoyantBoussinesqPimpleFoam
fieldList[hotRoomPimpleOuter]=$turbFields

c="$WORK/BenardCells"
tutorialCase buoyantBoussinesqPimpleFoam/BenardCells "$c" 40 40
cases+=("BenardCells 40")
app[BenardCells]=buoyantBoussinesqPimpleFoam
fieldList[BenardCells]="U p_rgh p T phi"

c="$WORK/buoyantCavity"
tutorialCase buoyantSimpleFoam/buoyantCavity "$c" 25 1 "10 40 4"
sed -i 's/nutUWallFunction/nutkWallFunction/' "$c/0/nut"
cases+=("buoyantCavity 25")
app[buoyantCavity]=buoyantSimpleFoam
fieldList[buoyantCavity]="U p_rgh p T phi alphat nut k omega"
warm[buoyantCavity]=20

c="$WORK/hotRoomCompressible"
tutorialCase buoyantPimpleFoam/hotRoom "$c" 20 5 "10 5 10"
fd -entry boundaryField/ceiling -set "{ type fixedValue; value uniform 300; }" "$c/0/T"
cases+=("hotRoomCompressible 20")
app[hotRoomCompressible]=buoyantPimpleFoam
fieldList[hotRoomCompressible]="U p_rgh p T phi alphat nut k epsilon"

c="$WORK/hotRoomCompressibleOuter"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry relaxationFactors -set \
    '{ fields { p_rgh 0.7; p_rghFinal 1; } equations { "(U|h|k|epsilon)" 0.7; ".*Final" 1; } }' \
    "$c/system/fvSolution"
cases+=("hotRoomCompressibleOuter 20")
app[hotRoomCompressibleOuter]=buoyantPimpleFoam
fieldList[hotRoomCompressibleOuter]=${fieldList[hotRoomCompressible]}

# buoyantKEpsilon (compressible library): the same hotRoom with the buoyancy
# sources of k and epsilon from g & grad(rho).
c="$WORK/hotRoomBuoyantKEpsilon"
cp -r "$WORK/hotRoomCompressible" "$c"
fd -entry RAS/RASModel -set buoyantKEpsilon "$c/constant/turbulenceProperties"
cases+=("hotRoomBuoyantKEpsilon 20")
app[hotRoomBuoyantKEpsilon]=buoyantPimpleFoam
fieldList[hotRoomBuoyantKEpsilon]=${fieldList[hotRoomCompressible]}

for n in buoyantCavity hotRoomCompressible hotRoomCompressibleOuter hotRoomBuoyantKEpsilon; do
    tol[$n]=1e-6
    perturb[$n]="$HERE/../compressible/perturb_mu.py"
done

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    a=${app[$name]}
    fields=${fieldList[$name]}
    tl=${tol[$name]:-1e-7}
    pt=${perturb[$name]:-$PERTURB}
    rm -rf "$v" "${v}_control"
    # Warm start: OpenFOAM runs to warm[name], and both codes continue
    # from there.
    if [ -n "${warm[$name]:-}" ]; then
        w=${warm[$name]}
        rm -rf "$c"/[1-9]*
        fd -entry endTime -set "$w" "$c/system/controlDict"
        fd -entry writeInterval -set "$w" "$c/system/controlDict"
        (cd "$c" && $a > "log.warm" 2>&1) || { echo "$name: $a (warm start) failed"; tail "$c/log.warm"; exit 1; }
        fd -entry startFrom -set latestTime "$c/system/controlDict"
        fd -entry endTime -set "$t" "$c/system/controlDict"
        fd -entry writeInterval -set 1 "$c/system/controlDict"
    fi
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $a > "log.$a" 2>&1) || { echo "$name: $a failed"; tail "$c/log.$a"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    echo "== $name ($a, t = $t)"
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tl" $fields || fail=1
    # Must-fail control: nu (mu) x 1.001.
    python3 "$pt" "${v}_control" 1.001 > /dev/null
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tl" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see nu x 1.001"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gates: the same run twice gives identical bytes (binary
# output); one ULP in nu (mu) gives different bytes.
# determinism <case> <end time> <perturb script> <label>
determinism() {
    local src=$1 end=$2 pt=$3 label=$4 d="$WORK/${1}_determinism" k dfail=0
    for k in 1 2 ulp; do
        rm -rf "$d$k" && cp -r "$WORK/$src" "$d$k"
        rm -rf "$d$k"/[1-9]* "$d$k"/log.buoyant*
        fd -entry startFrom -set startTime "$d$k/system/controlDict"
        fd -entry endTime -set "$end" "$d$k/system/controlDict"
        fd -entry writeControl -set runTime "$d$k/system/controlDict"
        fd -entry writeInterval -set "$end" "$d$k/system/controlDict"
        fd -entry writeFormat -set binary "$d$k/system/controlDict"
    done
    python3 "$pt" "${d}ulp" ulp > /dev/null
    for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
    echo "== determinism ($label, binary output)"
    if [ "$dfail" -ne 0 ]; then fail=1; return; fi
    local files=${fieldList[$src]}
    if cmp -s <(cd "${d}1/$end" && cat $files) <(cd "${d}2/$end" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/$end" && cat $files) <(cd "${d}ulp/$end" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
}
determinism hotRoomSimple 10 "$PERTURB" "hotRoomSimple, 10 iterations"
determinism hotRoomCompressible 20 "$HERE/../compressible/perturb_mu.py" "hotRoomCompressible, 10 steps"

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all buoyant heat-transfer validation gates passed"
