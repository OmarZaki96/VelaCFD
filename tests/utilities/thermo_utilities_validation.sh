#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Thermophysical utilities against OpenFOAM v1912: `vela <utility>` and the
# OpenFOAM utility run on the same control file and OpenFOAM's
# etc/thermoData/thermoData, and their standard output must be identical
# line for line (tests/utilities/compare_thermo_logs.py drops OpenFOAM's
# banner and its reader warnings about specie names with unbalanced ')').
#
#   adiabaticFlameT         CH4 (n 1, m 4) at 1 bar, 293 K and C3H8 (n 3,
#                           m 8) at 2 bar, 500 K: 300 equivalence ratios,
#                           every printed mixture and Tad
#   equilibriumFlameT       C3H8 at 1 bar and CH4 at 5 bar (16 x 28 table)
#   mixtureAdiabaticFlameT  a methane-air and a hydrogen-air mixture
#   equilibriumCO           Kc of the four dissociation reactions from a
#                           case's constant/thermoData
#
# Must-fail control: adiabaticFlameT with T0 294 for VelaCFD only must
# FAIL. Determinism: two VelaCFD runs write identical bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/thermo_utilities_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: thermo_utilities_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v adiabaticFlameT >/dev/null || { echo "OpenFOAM is not sourced (adiabaticFlameT not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
DATA=""
for d in "${FOAM_ETC:-}" "${WM_PROJECT_DIR:+$WM_PROJECT_DIR/etc}"; do
    if [ -n "$d" ] && [ -f "$d/thermoData/thermoData" ]; then DATA=$d/thermoData/thermoData; break; fi
done
[ -n "$DATA" ] || { echo "OpenFOAM's etc/thermoData/thermoData not found"; exit 1; }
echo "== OpenFOAM: $(command -v adiabaticFlameT), thermoData: $DATA, work dir: $WORK"

fail=0
selected() {
    { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ $VELA_CASES ]]; } &&
        { [ -z "${VELA_SKIP_CASES:-}" ] || ! [[ "$1" =~ $VELA_SKIP_CASES ]]; }
}

header='FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }'
control() {  # name lines...
    local f=$WORK/$1
    shift
    { echo "$header"; printf '%s\n' "$@"; } >"$f"
}

# run_pair name expect utility args... ; VELA_CONTROL replaces the control
# file for VelaCFD only.
run_pair() {
    local name=$1 expect=$2 util=$3
    shift 3
    selected "$name" || return 0
    (cd "$WORK" && "$util" "$@" >"$name.of" 2>"$name.of.err") || { echo "FAIL $name: OpenFOAM failed"; fail=1; return; }
    local vargs=("$@")
    if [ -n "${VELA_CONTROL:-}" ]; then vargs[0]=$VELA_CONTROL; fi
    (cd "$WORK" && "$BUILD/vela" "$util" "${vargs[@]}" >"$name.vela" 2>"$name.vela.err") || {
        echo "FAIL $name: vela failed"; tail -3 "$WORK/$name.vela.err"; fail=1; return; }
    if python3 "$HERE/compare_thermo_logs.py" "$WORK/$name.vela" "$WORK/$name.of" >"$WORK/$name.cmp"; then
        if [ "$expect" = pass ]; then echo "ok   $name ($(tr -d '\n' <"$WORK/$name.cmp" | sed 's/^ *//'))"
        else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "FAIL $name:"; cat "$WORK/$name.cmp"; fail=1; fi
    fi
}

control aft_ch4 'P 1e5;' 'T0 293;' 'fuel CH4___ANHARMONIC;' 'n 1;' 'm 4;'
control aft_c3h8 'P 2e5;' 'T0 500;' 'fuel C3H8;' 'n 3;' 'm 8;'
control aft_ch4_294 'P 1e5;' 'T0 294;' 'fuel CH4___ANHARMONIC;' 'n 1;' 'm 4;'
control eft_c3h8 'P 1e5;' 'fuel C3H8;' 'n 3;' 'm 8;'
control eft_ch4 'P 5e5;' 'fuel CH4___ANHARMONIC;' 'n 1;' 'm 4;'
control mix_methane 'P 1e5;' 'T0 293;' 'reactants ( CH4___ANHARMONIC 0.0950 O2 0.1900 N2 0.7150 ) Methane;' \
    'products ( CO2 0.0950 H2O 0.1900 N2 0.7150 ) MethaneP;'
control mix_hydrogen 'P 1e5;' 'T0 400;' 'reactants ( H2 0.2958 O2 0.1479 N2 0.5563 ) Hydrogen;' \
    'products ( H2O 0.2958 N2 0.5563 O2 0.1479 ) HydrogenP;'

run_pair adiabaticFlameT_CH4 pass adiabaticFlameT aft_ch4
run_pair adiabaticFlameT_C3H8 pass adiabaticFlameT aft_c3h8
VELA_CONTROL=aft_ch4_294 run_pair adiabaticFlameT_control fail adiabaticFlameT aft_ch4
run_pair equilibriumFlameT_C3H8 pass equilibriumFlameT eft_c3h8
run_pair equilibriumFlameT_CH4 pass equilibriumFlameT eft_ch4
run_pair mixtureAdiabaticFlameT_methane pass mixtureAdiabaticFlameT mix_methane
run_pair mixtureAdiabaticFlameT_hydrogen pass mixtureAdiabaticFlameT mix_hydrogen

if selected equilibriumCO; then
    E=$WORK/eqco
    rm -rf "${E:?}" && mkdir -p "$E/system" "$E/constant"
    cat >"$E/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application equilibriumCO;
startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1;
EOF
    { echo 'FoamFile { version 2.0; format ascii; class dictionary; object thermoData; }'; cat "$DATA"; } >"$E/constant/thermoData"
    (cd "$E" && equilibriumCO >../equilibriumCO.of 2>/dev/null) || { echo "FAIL equilibriumCO: OpenFOAM failed"; fail=1; }
    (cd "$E" && "$BUILD/vela" equilibriumCO >../equilibriumCO.vela 2>../equilibriumCO.vela.err) || {
        echo "FAIL equilibriumCO: vela failed"; fail=1; }
    if python3 "$HERE/compare_thermo_logs.py" "$WORK/equilibriumCO.vela" "$WORK/equilibriumCO.of"; then
        echo "ok   equilibriumCO"
    else
        echo "FAIL equilibriumCO"; fail=1
    fi
fi

if selected determinism; then
    (cd "$WORK" && "$BUILD/vela" equilibriumFlameT eft_ch4 >det1 2>&1 && "$BUILD/vela" equilibriumFlameT eft_ch4 >det2 2>&1) &&
        cmp -s "$WORK/det1" "$WORK/det2" && echo "ok   determinism" || { echo "FAIL determinism"; fail=1; }
fi

if [ $fail = 0 ]; then echo "== all thermophysical utility checks passed"; else echo "== thermophysical utility checks FAILED"; fi
exit $fail
