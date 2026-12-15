#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the single-cell chemistry solver: VelaCFD (the `vela`
# command, as chemFoam) against a real OpenFOAM installation, on the chemFoam
# tutorials. The tutorials read CHEMKIN files; VelaCFD reads OpenFOAM's own
# format, so each case is converted with chemkinToFoam first and both codes
# run the converted case (chemistryReader foamChemistryReader), except
# h2Chemkin, which both run with the tutorial's chemkinReader:
#   - h2: hydrogen/air (10 species, 27 reactions) at constant pressure,
#     seulex, adjustTimeStep, to 1 ms;
#   - h2Chemkin: the same reading the CHEMKIN files (chemkinReader);
#   - h2Volume: the same at constant volume (p = rho0 R T);
#   - h2Rosenbrock: the same with Rosenbrock34 and mass fractions;
#   - h2Rates: h2 with ten reactions rewritten to the rate types no
#     tutorial mechanism uses (SRI fall-off, chemically activated Lindemann,
#     Troe and SRI, LandauTeller, Janev, powerSeries, non-equilibrium
#     reversible Arrhenius and LandauTeller; rewrite_rates.py);
#   - h2LH: h2 with CO, C3H6 and NO added as inert inhibitors and two
#     reactions rewritten as (ir)reversible LangmuirHinshelwood reactions
#     (add_langmuir_hinshelwood.py);
#   - h2EulerImplicit: the same with EulerImplicit (cTauChem 1), a fixed
#     time step and T0 = 1100 K (from the tutorial's 1000 K, the janaf
#     Tcommon of these species, T steps back and forth across Tcommon and
#     the branch each code takes depends on the last bit, which differs
#     by ~1e-7 at ignition). Even so EulerImplicit amplifies round-off
#     more than the ODE solvers (the first step's Qdot, a difference of
#     concentrations, already differs by 2e-9), so this case is compared at
#     1e-7;
#   - nc7h16: n-heptane with CHEMKIN REV reactions (see below);
#   - ic8h18_TDAC: iso-octane with TDAC and DAC reduction (see below);
#   - gri: GRI-Mech 3.0 methane/air (53 species, 325 reactions), the
#     tutorial's 70 ms through ignition, at 1e-7 (the time history differs
#     by up to 7e-9 at ignition, the fields by about 1e-13), with the
#     tutorial's psiReactionsSensitivityAnalysis at each write time and a
#     second one every 50 steps, both up to 59 ms (before ignition); their
#     four tables are compared by compare_sensitivity.py at 1e-6.
# The runs agree to round-off; the species, T, p, rho and Rspecific of the
# listed times are compared at 1e-9 relative to each field's largest value,
# and so is the time history chemFoam.out. A specie whose mass fraction
# is below 1e-12 in the OpenFOAM run at a compared time is not compared there: it is below the
# ODE absolute tolerance (1e-12 kmol/m^3), so its value is integration
# noise in both codes. VelaCFD runs with
# -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the initial
# temperature raised by 0.01 K in the VelaCFD copy, and that comparison must
# FAIL. A determinism gate runs h2 twice with binary output and requires
# identical bytes; its control changes the initial temperature by one unit
# in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/chem_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: chem_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v chemFoam >/dev/null || { echo "OpenFOAM is not sourced (chemFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/chemFoam/h2" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/chemFoam"
echo "== OpenFOAM: $(command -v chemFoam), tutorials: $TUT, work dir: $WORK"

# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream; see
# tests/functionObjects/openfoam_validation.sh): a small LD_PRELOAD library
# returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # dst tutorial endTime writeInterval
    rm -rf "$1"
    cp -r "$TUT/$2" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/[1-9]* "$1"/0* "$1"/log.* "$1"/chemFoam.out "$1"/validation
    if [ "${5:-}" != chemkin ]; then
        (cd "$1" && chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
            constant/reactions constant/thermo > log.chemkinToFoam 2>&1) || { echo "$1: chemkinToFoam failed"; exit 1; }
        local T="$1/constant/thermophysicalProperties"
        for k in CHEMKINFile CHEMKINThermoFile CHEMKINTransportFile; do fd -entry $k -remove "$T"; done
        fd -entry chemistryReader -add foamChemistryReader "$T"
        fd -entry foamChemistryFile -add '"<constant>/reactions"' "$T"
        fd -entry foamChemistryThermoFile -add '"<constant>/thermo"' "$T"
    fi
    local C="$1/system/controlDict"
    # (gri adds its function objects back below)
    fd -entry functions -remove "$C"
    for e in "writeFormat ascii" "writePrecision 17" "endTime $3" "writeInterval $4" "runTimeModifiable false"; do
        fd -entry "${e% *}" -set "${e#* }" "$C"
    done
    fd -entry solvers/Yi -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }' \
        "$1/system/fvSolution"
}
perturbT() {  # case delta|ulp
    python3 - "$1/constant/initialConditions" "$2" <<'PY'
import math, re, sys
p, how = sys.argv[1], sys.argv[2]
s = open(p).read()
m = re.compile(r"^(T\s+)([-+0-9.eE]+)", re.M).search(s)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old + float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: initial T {old!r} -> {new!r}")
PY
}

# --- cases -------------------------------------------------------------------
cases=()

c="$WORK/h2"
newCase "$c" h2 0.001 2e-4
cases+=("h2 1e-9 0.0002 0.0006 0.001")

c="$WORK/h2Volume"
newCase "$c" h2 0.001 2e-4
fd -entry constantProperty -set volume "$c/constant/initialConditions"
cases+=("h2Volume 1e-9 0.0002 0.0006 0.001")

c="$WORK/h2Rosenbrock"
newCase "$c" h2 0.001 2e-4
fd -entry odeCoeffs/solver -set Rosenbrock34 "$c/constant/chemistryProperties"
fd -entry odeCoeffs/relTol -set 1e-4 "$c/constant/chemistryProperties"
fd -entry fractionBasis -set mass "$c/constant/initialConditions"
fd -entry fractions -set '{ H2 0.0283; O2 0.2264; N2 0.7453; }' "$c/constant/initialConditions"
cases+=("h2Rosenbrock 1e-9 0.0002 0.0006 0.001")

c="$WORK/h2EulerImplicit"
newCase "$c" h2 0.0005 1e-4
fd -entry chemistryType/solver -set EulerImplicit "$c/constant/chemistryProperties"
fd -entry adjustTimeStep -set off "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry deltaT -set 1e-6 "$c/system/controlDict"
fd -entry writeInterval -set 100 "$c/system/controlDict"
fd -entry T -set 1100 "$c/constant/initialConditions"
cases+=("h2EulerImplicit 1e-7 0.0001 0.0003 0.0005")

# The tutorial as it is: chemkinReader reads the CHEMKIN files itself (its
# in-memory values, not chemkinToFoam's 10 digits).
c="$WORK/h2Chemkin"
newCase "$c" h2 0.001 2e-4 chemkin
cases+=("h2Chemkin 1e-9 0.0002 0.0006 0.001")

# Every reaction-rate type the tutorial mechanisms do not use: ten of the
# h2 reactions rewritten as SRI fall-off, chemically activated (Lindemann,
# Troe, SRI), LandauTeller, Janev, powerSeries and non-equilibrium
# reversible Arrhenius / LandauTeller reactions (rewrite_rates.py).
c="$WORK/h2Rates"
newCase "$c" h2 0.003 5e-4
python3 "$HERE/rewrite_rates.py" "$c/constant/reactions"
cases+=("h2Rates 1e-9 0.001 0.002 0.003")

# LangmuirHinshelwood (the rate reads the CO, C3H6 and NO concentrations):
# the h2 case with those species added and two reactions rewritten.
c="$WORK/h2LH"
newCase "$c" h2 0.003 5e-4
python3 "$HERE/add_langmuir_hinshelwood.py" chemkin "$c" "$TUT"
(cd "$c" && chemkinToFoam chemkin/chem.inp chemkin/therm.dat chemkin/transportProperties \
    constant/reactions constant/thermo > log.chemkinToFoam 2>&1) || { echo "$c: chemkinToFoam failed"; exit 1; }
python3 "$HERE/add_langmuir_hinshelwood.py" reactions "$c/constant/reactions"
cases+=("h2LH 1e-9 0.001 0.002 0.003")

# nc7h16: n-heptane/air (544 species, 2446 reactions) with CHEMKIN REV
# reactions, among them third-body ones
# (nonEquilibriumReversiblethirdBodyArrheniusReaction: forward and reverse
# with their own efficiencies), shortened to the start of the run. Compared
# at 1e-8: CO and C3H6 have just passed 1e-12 there and differ by 1e-20
# (round-off, 2e-9 of their size); every other field agrees to 4e-12.
c="$WORK/nc7h16"
newCase "$c" nc7h16 2e-5 1e-5
cases+=("nc7h16 1e-8 1e-05 2e-05")

# ic8h18_TDAC: the ic8h18 mechanism (874 species, 3796 reactions) with
# v1912's TDAC chemistry model and DAC mechanism reduction (initial set CO,
# IC8H18, HO2, tolerance 1e-4), shortened to the start of the run (26 steps,
# over 200 species used). Compared at 1e-7: a few species still near
# 1e-10 (CH2O, NEOC5KET; 1e-12 kmol/m^3, the ODE's absTol) differ by 1e-8
# of their size, round-off far below the solver tolerance; T, p and the
# main species agree to 1e-12. v1912 writes only the species the reduction
# has used, and TabulationResults (2 without tabulation): VelaCFD too.
c="$WORK/ic8h18_TDAC"
newCase "$c" ic8h18_TDAC 2e-4 1e-4
cases+=("ic8h18_TDAC 1e-7 0.0001 0.0002")

c="$WORK/gri"
newCase "$c" gri 0.07 0.01
# (timeEnd: after ignition, near equilibrium, a net rate is a small
# difference of large forward and reverse rates, which turns the 1e-12
# differences of the state into 1e-3 in the rates)
fd -entry functions -set "{ sensitivityAnalysis { libs (fieldFunctionObjects); type psiReactionsSensitivityAnalysis;
    writeControl writeTime; timeEnd 0.059; } sensitivitySteps { type psiReactionsSensitivityAnalysis;
    writeControl timeStep; writeInterval 50; timeEnd 0.059; } }" "$c/system/controlDict"
cases+=("gri 1e-7 0.03 0.05 0.07")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
compareTimes() {  # vela-dir openfoam-dir tolerance times...
    local v=$1 o=$2 tol=$3 rc=0 t fields
    shift 3
    for t in "$@"; do
        fields="$(python3 - "$o/$t" <<'PY'
import os, re, sys
d = sys.argv[1]
keep = []
for f in sorted(os.listdir(d)):
    if f in ("uniform", "phi"):
        continue
    s = open(os.path.join(d, f)).read()
    m = re.search(r"internalField\s+(?:uniform\s+([^;]+)|nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\))", s)
    big = max(abs(float(x)) for x in (m.group(1) or m.group(2)).split())
    if f in ("T", "p", "rho", "Rspecific") or big >= 1e-12:
        keep.append(f)
print(" ".join(keep))
PY
)"
        # shellcheck disable=SC2086
        python3 "$COMPARE" "$v/$t" "$o/$t" "$tol" $fields || rc=1
    done
    return $rc
}
for entry in "${cases[@]}"; do
    read -r name tol times <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && LD_PRELOAD="$PRELOAD" chemFoam > log.chemFoam 2>&1) || { echo "$name: chemFoam failed"; tail "$c/log.chemFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (chemFoam)" "$v/log.vela" || { echo "$name: vela did not run chemFoam"; fail=1; }
    echo "== $name (t = $times)"
    python3 "$COMPARE" "$v/0" "$c/0" 1e-12 p T || fail=1
    for d in "$c"/postProcessing/*/0; do
        [ -d "$d" ] || continue
        echo "  ${d#"$c"/}:"
        python3 "$HERE/compare_sensitivity.py" "$v/${d#"$c"/}" "$d" 1e-6 || fail=1
    done
    # shellcheck disable=SC2086
    compareTimes "$v" "$c" "$tol" $times || fail=1
    # The time history (chemFoam.out) has the same rows.
    python3 - "$v/chemFoam.out" "$c/chemFoam.out" "$tol" <<'PY' || fail=1
import sys
a = [l.split() for l in open(sys.argv[1]) if not l.startswith("#")]
b = [l.split() for l in open(sys.argv[2]) if not l.startswith("#")]
if len(a) != len(b):
    sys.exit(f"  chemFoam.out: {len(a)} rows, OpenFOAM {len(b)}")
err = max(abs(float(x) - float(y)) / max(abs(float(y)), 1e-300) for ra, rb in zip(a, b) for x, y in zip(ra, rb))
print(f"  chemFoam.out: {len(a)} rows, max rel diff {err:.2e}")
sys.exit(1 if err > float(sys.argv[3]) else 0)
PY
    perturbT "${v}_control" 0.01
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if compareTimes "${v}_control" "$c" "$tol" $times > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the initial temperature gives different bytes.
d="$WORK/h2_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/h2" "$d$k"
    rm -rf "$d$k"/0.* "$d$k"/log.chemFoam "$d$k"/chemFoam.out
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
perturbT "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (h2, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.001" "${d}2/0.001" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.001" "${d}ulp/0.001" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all chemFoam validation gates passed"
