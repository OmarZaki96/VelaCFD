#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for icoReactingMultiphaseInterFoam: VelaCFD (`vela`)
# against a real OpenFOAM v1912 icoReactingMultiphaseInterFoam (N
# incompressible phases with a shared temperature, species, Lee mass
# transfer and melting solids).
#   inert           the inertMultiphaseMultiComponent tutorial (4 phases,
#                   gas and liquid with species, surface tension), to 0.02 s
#   inertPredictor  the same with the momentum predictor, to 0.005 s
#   inertLES        the same with Smagorinsky LES, to 0.005 s
#   inertClosed     the same with the top closed (wall, fixedFluxPressure:
#                   no fixed pressure level, pRefCell 0 / pRefValue 1e5),
#                   to 0.005 s
#   evaporation     the evaporationMultiComponent tutorial (Lee liquid to
#                   vapour.gas, kEpsilon), to 1.2 ms: the top patch is
#                   zeroGradient for U, k, epsilon and T with p_rgh fixed,
#                   and the two liquid cell rows under the surface start at
#                   367 K, above Tactivate, so evaporation acts from step 1
#   solidMelting    the solidMelting2D tutorial (static solid, Boussinesq
#                   liquid, VollerPrakash porosity, Lee solid to liquid),
#                   to 2 s
# The evaporation tutorial as written starts from rest: its step-1 flux on
# the open top is round-off, and its sign flips pressureInletOutletVelocity
# and the inletOutlet k and epsilon patches; OpenFOAM's own result moves by
# 1e-3 at step 2 when the pressure tolerance changes (hence the variant). The
# melt convection of solidMelting2D grows OpenFOAM's own round-off 10x per
# second (5e-7 at 2.5 s), so that case stops at 2 s and is compared to 1e-6;
# the others to 1e-8 (evaporation 1e-7) of the largest reference value.
# Every linear solver is converged to round-off (diagonal preconditioners).
# VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with one input changed by
# 0.1% in the VelaCFD copy (inert: the density of oil; evaporation and
# solidMelting: the Lee coefficient C) and must FAIL. A determinism gate runs
# inert to 0.005 s twice with binary output and requires identical bytes; its
# control changes the density of oil by one unit in the last place and
# requires different bytes.
# Decomposed runs: inert to 0.005 s on 4 processors and solidMelting to
# 0.5 s on 2, against OpenFOAM's decomposed runs (reconstructed), with the
# same controls.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/ico_reacting_multiphase_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ico_reacting_multiphase_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
APP=icoReactingMultiphaseInterFoam
command -v $APP >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/icoReactingMultiPhaseInterFoam/solidMelting2D" ]; then
        TUT=$d/multiphase/icoReactingMultiPhaseInterFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v $APP), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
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

# tutorialCase name dst endTime: a tutorial's start (blockMesh, setFields),
# written at endTime only, every linear solver converged to round-off.
tutorialCase() {
    rm -rf "$2"
    cp -r "$TUT/$1" "$2"
    chmod -R u+w "$2"
    (
        cd "$2" && gunzip -f -r . 2>/dev/null
        if [ -d 0.orig ]; then rm -rf 0 && cp -r 0.orig 0; fi
        fd -entry writeCompression -set off system/controlDict
        fd -entry writePrecision -set 17 system/controlDict
        fd -entry writeFormat -set ascii system/controlDict
        fd -entry writeControl -set adjustable system/controlDict
        fd -entry endTime -set "$3" system/controlDict
        fd -entry writeInterval -set "$3" system/controlDict
        fd -entry functions -remove system/controlDict 2>/dev/null || true
        of blockMesh > log.blockMesh 2>&1
        if [ -f system/setFieldsDict ]; then of setFields > log.setFields 2>&1; fi
        local pcg='solver PCG; preconditioner diagonal; tolerance 1e-15; relTol 0; maxIter 5000;'
        for k in $(foamDictionary -keywords -entry solvers system/fvSolution); do
            k=${k//\"/}
            case "$k" in
                *rho*) continue ;;
                *p_rgh*)
                    fd -entry "solvers/$k" -remove system/fvSolution 2>/dev/null ||
                        fd -entry "solvers/\"$k\"" -remove system/fvSolution
                    ;;
                *)
                    fd -entry "solvers/\"$k\"/solver" -set PBiCGStab system/fvSolution
                    fd -entry "solvers/\"$k\"/preconditioner" -set diagonal system/fvSolution
                    fd -entry "solvers/\"$k\"/tolerance" -set 1e-15 system/fvSolution
                    fd -entry "solvers/\"$k\"/relTol" -set 0 system/fvSolution
                    fd -entry "solvers/\"$k\"/maxIter" -set 1000 system/fvSolution
                    fd -entry "solvers/\"$k\"/smoother" -remove system/fvSolution 2>/dev/null || true
                    # read by neither code
                    fd -entry "solvers/\"$k\"/residualAlpha" -remove system/fvSolution 2>/dev/null || true
                    ;;
            esac
        done
        fd -entry 'solvers/"p_rgh.*"' -set "{ $pcg }" system/fvSolution
        fd -entry 'solvers/pcorr' -set "{ $pcg }" system/fvSolution 2>/dev/null || true
    ) || { echo "$1: case setup failed"; tail "$2"/log.* || true; exit 1; }
}

inertCase() {
    tutorialCase inertMultiphaseMultiComponent "$1" "$2"
}

# Smagorinsky LES on the inert tutorial (nut read, calculated patches).
inertLESCase() {
    inertCase "$1" "$2"
    cat > "$1/constant/turbulenceProperties" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; location "constant"; object turbulenceProperties; }
simulationType LES;
LES
{
    LESModel        Smagorinsky;
    turbulence      on;
    printCoeffs     on;
    delta           cubeRootVol;
    cubeRootVolCoeffs { deltaCoeff 1; }
}
EOF
    cat > "$1/0/nut" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; location "0"; object nut; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    "(bottom|top|left|right)" { type calculated; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
}

evaporationCase() {
    tutorialCase evaporationMultiComponent "$1" "$2"
    (
        cd "$1"
        fd -entry deltaT -set 1e-4 system/controlDict
        for f in U k epsilon T; do fd -entry boundaryField/top -set "{ type zeroGradient; }" 0/$f; done
        fd -entry boundaryField/top -set "{ type fixedValue; value uniform 100000; }" 0/p_rgh
        cat > system/setFieldsDict.T <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; location "system"; object setFieldsDict; }
defaultFieldValues ();
regions
(
    boxToCell
    {
        box (0 0.0488 0) (1 0.05 1);
        fieldValues ( volScalarFieldValue T 367 );
    }
);
EOF
        of setFields -dict system/setFieldsDict.T > log.setFieldsT 2>&1
    ) || { echo "evaporation: case setup failed"; exit 1; }
}

# The inert tutorial in a closed box: every top patch a wall.
inertClosedCase() {
    inertCase "$1" "$2"
    python3 - "$1/0" <<'PY2'
import os, re, sys
d = sys.argv[1]
for f in os.listdir(d):
    p = os.path.join(d, f)
    s = open(p).read()
    m = re.search(r'\n    top\s*\{[^}]*\}', s)
    if not m:
        continue
    t = {'U': 'fixedValue; value uniform (0 0 0)', 'p_rgh': 'fixedFluxPressure; value $internalField',
         'p': 'calculated; value $internalField', 'alphat': 'calculated; value $internalField'}.get(f, 'zeroGradient')
    open(p, 'w').write(s[:m.start()] + '\n    top { type %s; }' % t + s[m.end():])
PY2
    fd -entry PIMPLE/pRefCell -add 0 "$1/system/fvSolution"
    fd -entry PIMPLE/pRefValue -add 1e5 "$1/system/fvSolution"
    grep -q pressureInletOutletVelocity "$1/0/U" && { echo "inertClosed: top not closed"; exit 1; }
    return 0
}

meltingCase() {
    tutorialCase solidMelting2D "$1" "$2"
}

cases=(
    "inert 0.02 inert 1e-8"
    "inertPredictor 0.005 inert 1e-8"
    "inertLES 0.005 inert 1e-8"
    "inertClosed 0.005 inert 1e-8"
    "evaporation 0.0012 evaporation 1e-7"
    "solidMelting 2 melting 1e-6"
)

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd kind tol <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    case "$name" in
        inert) inertCase "$c" "$tEnd" ;;
        inertPredictor)
            inertCase "$c" "$tEnd"
            fd -entry PIMPLE/momentumPredictor -set yes "$c/system/fvSolution"
            ;;
        inertLES) inertLESCase "$c" "$tEnd" ;;
        inertClosed) inertClosedCase "$c" "$tEnd" ;;
        evaporation) evaporationCase "$c" "$tEnd" ;;
        solidMelting) meltingCase "$c" "$tEnd" ;;
    esac
    case "$kind" in
        inert) fields="U p_rgh p T rho phi alpha.mercury alpha.gas alpha.liquid alpha.oil vapour.gas CO2.gas O2.liquid" ;;
        evaporation) fields="U p_rgh p T rho phi alpha.gas alpha.liquid vapour.gas dmdt.liquidToGas k epsilon nut" ;;
        melting) fields="U p_rgh p T rho phi alpha.solid alpha.liquid dmdt.solidToLiquid" ;;
    esac
    [ "$name" = inertLES ] && fields="$fields nut"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    mkdir -p "$v"
    cp -r "$c/0" "$c/constant" "$c/system" "$v/"
    cp -r "$v" "${v}_control"
    (cd "$c" && of $APP > log.$APP 2>&1) || { echo "$name: $APP failed"; tail "$c/log.$APP"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($APP)" "$v/log.vela" || { echo "$name: vela did not run $APP"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $tol)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$tol" $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$APP" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical ($(grep -c "^Time =" "$c/log.$APP"))"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: one input x 1.001.
    case "$kind" in
        inert) fd -entry mixture/equationOfState/rho -set 501.5 "${v}_control/constant/thermophysicalProperties.oil" ;;
        evaporation | melting)
            # massTransferModel is a list: edit C in place.
            sed -i -E 's/^( *C +)(100|40);/\1\2.1;/' "${v}_control/constant/phaseProperties"
            sed -i -E 's/^( *C +)40\.1;/\140.04;/' "${v}_control/constant/phaseProperties"
            grep -qE '^ *C +(100\.1|40\.04);' "${v}_control/constant/phaseProperties" ||
                { echo "$name: the control change did not apply"; exit 1; }
            ;;
    esac
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the 0.1% change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# --- decomposed runs -------------------------------------------------------------
# decomposePar (simple), OpenFOAM and VelaCFD each with mpirun -np N
# -parallel, reconstructPar, compared with OpenFOAM's decomposed run; the
# control as for the serial case. Skipped without mpirun or an MPI build.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
parCases=("inert 0.005 4 2_2_1 1e-8" "solidMelting 0.5 2 2_1_1 1e-6")
if ! command -v mpirun > /dev/null || ! command -v decomposePar > /dev/null; then
    echo "== decomposed runs: SKIPPED (mpirun or decomposePar not found)"
elif "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "== decomposed runs: SKIPPED (VelaCFD built without MPI)"
else
    for entry in "${parCases[@]}"; do
        read -r name tEnd n split tol <<<"$entry"
        if [ -n "${VELA_CASES:-}" ] && ! [[ parallel_$name =~ $VELA_CASES ]]; then continue; fi
        o="$WORK/${name}_par"
        case "$name" in
            inert)
                inertCase "$o" "$tEnd"
                fields="U p_rgh p T rho phi alpha.mercury alpha.gas alpha.liquid alpha.oil vapour.gas CO2.gas O2.liquid"
                ;;
            solidMelting)
                meltingCase "$o" "$tEnd"
                fields="U p_rgh p T rho phi alpha.solid alpha.liquid dmdt.solidToLiquid"
                ;;
        esac
        cat > "$o/system/decomposeParDict" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $n;
method simple;
simpleCoeffs { n (${split//_/ }); delta 0.001; }
EOF
        for k in _vela _control; do rm -rf "${o:?}$k" && cp -r "$o" "$o$k"; done
        case "$name" in
            inert) fd -entry mixture/equationOfState/rho -set 501.5 "${o}_control/constant/thermophysicalProperties.oil" ;;
            solidMelting) sed -i -E 's/^( *C +)40;/\140.04;/' "${o}_control/constant/phaseProperties" ;;
        esac
        for k in "" _vela _control; do
            (cd "$o$k" && of decomposePar > log.decomposePar 2>&1) || { echo "${name}_par: decomposePar failed"; fail=1; continue 2; }
        done
        (cd "$o" && $MPIRUN -np "$n" -x LD_PRELOAD="$PRELOAD" $APP -parallel > log.$APP 2>&1 < /dev/null &&
            reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { echo "${name}_par: OpenFOAM decomposed run failed"; tail "$o/log.$APP"; fail=1; continue; }
        echo "== ${name}_par ($n processors, t = $tEnd, tolerance $tol)"
        for k in _vela _control; do
            (cd "$o$k" && OMP_NUM_THREADS=1 $MPIRUN -np "$n" "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
                reconstructPar -latestTime > log.reconstructPar 2>&1) ||
                { echo "${name}_par: vela decomposed run ($k) failed"; tail -3 "$o$k/log.vela"; fail=1; continue 2; }
        done
        # shellcheck disable=SC2086
        python3 "$COMPARE" "${o}_vela/$tEnd" "$o/$tEnd" "$tol" $fields || fail=1
        # shellcheck disable=SC2086
        if python3 "$COMPARE" "${o}_control/$tEnd" "$o/$tEnd" "$tol" $fields > "${o}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison"; cat "${o}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    done
fi

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in the density of oil gives different bytes.
d="$WORK/inert_determinism"
for k in 1 2 ulp; do
    inertCase "$d$k" 0.005
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
sed -i 's/^\( *rho *\)500;/\1500.00000000000006;/' "${d}ulp/constant/thermophysicalProperties.oil"
grep -q "500.00000000000006" "${d}ulp/constant/thermophysicalProperties.oil" || { echo "determinism: the ULP change did not apply"; exit 1; }
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (inert to 0.005 s, binary output)"
files="U p_rgh p T phi alpha.mercury alpha.gas alpha.liquid alpha.oil vapour.gas"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.005" && cat $files) <(cd "${d}2/0.005" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.005" && cat $files) <(cd "${d}ulp/0.005" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all $APP validation gates passed"
