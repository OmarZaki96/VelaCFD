#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the multi-species solver: VelaCFD (the `vela` command,
# as reactingFoam) against a real OpenFOAM installation, on the reactingFoam
# tutorial counterFlowFlame2D (species transport, janaf/sutherland mixture
# properties, the multivariate convection scheme, the inert specie), with
# the chemistry switched off except in counterFlowFlame2DChemistry:
#   - counterFlowFlame2D: the tutorial's limitedLinear multivariate scheme
#     div(phi,Yi_h), 50 steps of 1e-6 s;
#   - counterFlowFlame2DUpwind: div(phi,Yi_h) Gauss upwind with the
#     tutorial's adjustTimeStep (maxCo 0.4) and DILU solvers, to 2 ms,
#     compared tightly;
#   - counterFlowFlame2DChemistry: the same with the tutorial's chemistry
#     (irreversible Arrhenius, EulerImplicit), to 0.1 s;
#   - counterFlowFlame2DDiffusionMulticomponent: the chemistry case with the
#     diffusionMulticomponent combustion model, to 10 ms;
#   - counterFlowFlame2D_GRI_<ODE solver> (seulex, Rosenbrock12, 23 and 34,
#     rodas23, rodas34): the GRI-Mech 3.0
#     tutorial counterFlowFlame2D_GRI (reversible, third-body and fall-off
#     reactions) with the ODE chemistry solvers;
#   - counterFlowFlame2D_GRI_TDAC: TDAC with DAC mechanism reduction
#     (inactive species neither solved nor written, TabulationResults),
#     tabulation off, CH4 and O2 in the whole domain from the start, and
#     _DRG0.1 / _DRG0.4: the same with DRG reduction; _PFA0.1 / _EFA0.05:
#     with PFA and EFA; _DAC0.1: DAC with automaticSIS (DRGEP is wrong in v1912, see docs/combustion.md);
#   - counterFlowFlame2DRhoReacting: the chemistry case as rhoReactingFoam
#     (heRhoThermo), to 0.1 s, and counterFlowFlame2DRhoReactingBuoyant, the
#     same as rhoReactingBuoyantFoam with gravity (p_rgh);
#   - counterFlowFlame2DTransonic / Consistent / TransonicConsistent and
#     RhoReactingTransonicConsistent: those PIMPLE switches, to 10 ms;
#   - counterFlowFlame2DPaSR / EDCv2005 / EDCv2016: the kEpsilon case with
#     the chemistry and a turbulent combustion model, to 20 ms;
#   - counterFlowFlame2DKEpsilon: the upwind case with RAS kEpsilon (muEff = mu +
#     rho*nut in the species, alphat in the energy), to 1 ms;
#   - counterFlowFlame2DLTS*: local time stepping (localEuler) as reactingFoam,
#     rhoReactingFoam, rhoReactingBuoyantFoam and reactingParcelFoam, 40
#     iterations with upwind species (rDeltaT and the logged time scales too).
#   - counterFlowFlame2DLTS_GRI_TDAC (two iterations) and DLR_A_LTS (RAS,
#     EDC, five iterations, upwind convection): TDAC with local time
#     stepping, tabulation off;
#   - SandiaD: the RAS tutorial SandiaD_LTS (GRI-Mech species, EDC with the
#     tutorial's test setting chemistry off, the radiation fvOption with P1
#     and greyMeanAbsorptionEmission) with Euler time steps of 1e-6 s
#     instead of localEuler, five steps;
#   - chokedNozzle: the RAS tutorial (EDC inactive, zero kappa), five steps.
# The chemistry cases also run the mole-fraction function objects
# (psi/rhoReactionThermoMoleFractions; X_<specie> fields compared) and the
# specie reaction rates tables (psi/rhoSpecieReactionRates, all cells and a
# cellZone made by topoSet; the GRI-Mech cases too), compared with
# tests/functionObjects/compare_postprocessing.py.
# The limitedLinear case solves Yi, U and h without a preconditioner and
# is compared at 1e-5: OpenFOAM's multivariate limiter takes the smallest
# limiter over all species and the energy, and a specie that is zero in
# most of the domain holds values such as 1e-199 there, left by the linear
# solver. Their ratios set the limiter. With DILU they depend on the cell
# order of the preconditioner (VelaCFD's DILU is multicoloured); without a
# preconditioner both codes produce nearly the same values, but the
# limiter still amplifies round-off to about 1e-6. The upwind cases have
# no limiter and agree to round-off. All runs solve to 1e-13 or tighter. VelaCFD runs with -strict, so every
# setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the molecular weight
# of CH4 changed by 0.1% in the VelaCFD copy, and that comparison must FAIL.
# A determinism gate runs counterFlowFlame2D twice with binary output and
# requires identical bytes; its control changes the CH4 molecular weight by
# one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/reacting_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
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

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/reactingFoam/laminar/counterFlowFlame2D" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/reactingFoam/laminar/counterFlowFlame2D"
echo "== OpenFOAM: $(command -v reactingFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
    fd -entry writePrecision -set 17 "$2/system/controlDict"
    fd -entry writeFormat -set ascii "$2/system/controlDict"
}
endTime() {  # case time
    fd -entry endTime -set "$2" "$1/system/controlDict"
    fd -entry writeInterval -set "$2" "$1/system/controlDict"
}
solver() {  # case key preconditioner tolerance
    fd -entry "solvers/$2" -set "{ solver PBiCGStab; preconditioner $3; tolerance $4; relTol 0; maxIter 1000; }" \
        "$1/system/fvSolution"
}
# CH4 (or the given specie's) molecular weight *= factor, or the next
# double above it (ulp).
perturbW() {  # case factor|ulp [specie (CH4)]
    local f="$1/constant/thermo.compressibleGas"
    [ -e "${f}GRI" ] && f="${f}GRI"
    python3 - "$f" "$2" "${3:-CH4}" <<'PY'
import math, re, sys
p, how, sp = sys.argv[1], sys.argv[2], sys.argv[3]
s = open(p).read()
i = re.search(r"^" + sp + r"\s*\{", s, re.M).end()
m = re.compile(r"(molWeight\s+)([-+0-9.eE]+)").search(s, i)
old = float(m.group(2))
new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
open(p, "w").write(s[: m.start(2)] + repr(new) + s[m.end(2):])
print(f"  control: {sp} molWeight {old!r} -> {new!r}")
PY
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A tolerance=()
declare -A controlSpecie=()  # the must-fail control's specie (default CH4)
declare -A sameFiles=()      # the written field files must be the same
FIELDS="U p T phi CH4 O2 N2 H2O CO2 Qdot"

c="$WORK/counterFlowFlame2D"
newCase "$TUT" "$c"
fd -entry chemistry -set off "$c/constant/chemistryProperties"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
endTime "$c" 5e-05
solver "$c" Yi none 1e-13
solver "$c" '"(U|h|k|epsilon)"' none 1e-13
solver "$c" '"(U|h|k|epsilon)Final"' none 1e-13
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
cases+=("counterFlowFlame2D 5e-05 $FIELDS")
tolerance[counterFlowFlame2D]=1e-5

c="$WORK/counterFlowFlame2DUpwind"
newCase "$TUT" "$c"
fd -entry chemistry -set off "$c/constant/chemistryProperties"
endTime "$c" 0.002
fd -entry 'divSchemes/div(phi,Yi_h)' -set "Gauss upwind" "$c/system/fvSchemes"
solver "$c" Yi DILU 1e-14
solver "$c" '"(U|h|k|epsilon)"' DILU 1e-14
solver "$c" '"(U|h|k|epsilon)Final"' DILU 1e-14
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
cases+=("counterFlowFlame2DUpwind 0.002 $FIELDS")
tolerance[counterFlowFlame2DUpwind]=1e-8

# The tutorial's chemistry (CH4 + 2O2 = CO2 + 2H2O, irreversible Arrhenius,
# EulerImplicit), to 0.1 s: the reaction starts in the mixing layer and the
# heat release reaches about 1e8 W/m^3.
c="$WORK/counterFlowFlame2DChemistry"
newCase "$WORK/counterFlowFlame2DUpwind" "$c"
fd -entry chemistry -set on "$c/constant/chemistryProperties"
endTime "$c" 0.1
# The mole fractions function object (X_<specie> = W Y_k / W_k; written with
# the solver's fields, so from the fields of the previous time step).
# The specie reaction rates function object (volume averages of
# omega_r W_k) at the end time, compared with OpenFOAM's table.
fd -entry functions -set "{ moleFractions { type psiReactionThermoMoleFractions; libs (fieldFunctionObjects); }
    rates { type psiSpecieReactionRates; libs (fieldFunctionObjects); writeControl writeTime; } }" \
    "$c/system/controlDict"
XFIELDS="X_CH4 X_O2 X_N2 X_H2O X_CO2"
cases+=("counterFlowFlame2DChemistry 0.1 $FIELDS $XFIELDS")
tolerance[counterFlowFlame2DChemistry]=1e-7

# diffusionMulticomponent: the fuel rate of each reaction from the
# gradients of fuel and oxidant around the stoichiometric mixture fraction
# (Gaussian filter, sigma 0.02), the species rates and Qdot through the
# chemistry model, to 10 ms.
c="$WORK/counterFlowFlame2DDiffusionMulticomponent"
newCase "$WORK/counterFlowFlame2DUpwind" "$c"
fd -entry chemistry -set on "$c/constant/chemistryProperties"
endTime "$c" 0.01
fd -entry combustionModel -set diffusionMulticomponent "$c/constant/combustionProperties"
fd -entry diffusionMulticomponentCoeffs -add '{ Ci (200); fuels (CH4); oxidants (O2); YoxStream (0.23);
    YfStream (1.0); sigma (0.02); oxidantRes (0.025); ftCorr (0.001); alpha 0.9; laminarIgn false; }' \
    "$c/constant/combustionProperties"
cases+=("counterFlowFlame2DDiffusionMulticomponent 0.01 $FIELDS")
tolerance[counterFlowFlame2DDiffusionMulticomponent]=1e-8

# The GRI-Mech 3.0 tutorial counterFlowFlame2D_GRI (53 species, 325
# reversible, third-body and Troe / Lindemann fall-off reactions) with its
# seulex ODE chemistry solver, 20 steps of 1e-6 s, and the same with
# Rosenbrock34, Rosenbrock12, Rosenbrock23, rodas23 and rodas34 (relTol 1e-4),
# 10 steps (the last four 5), and SIBS, EulerSI, Euler, Trapezoid, RKCK45, RKF45
# and RKDP45, 2 steps (the two Euler methods with absTol and relTol 1e-2: their
# error estimate is the whole increment; the explicit ones one step of 5e-7 s
# from a premixed state:
# at their stability limit they amplify round-off, and over 2e-6 s OpenFOAM's H
# moves by 1e-4 when T moves by 1e-12. Much shorter steps would not do: the
# outlet fluxes are then round-off, whose sign picks inflow or outflow). Species transport is upwind, as
# above. Species that stay below about 1e-20 (OH, HO2, ...) are left out:
# the ODE solvers' absolute tolerance is 1e-12 kmol/m^3.
GRI_FIELDS="U p T phi CH4 O2 N2 H2O CO2 CO H2 H O Qdot"
for ode in seulex Rosenbrock34 Rosenbrock12 Rosenbrock23 rodas23 rodas34 SIBS EulerSI Euler Trapezoid RKCK45 RKF45 RKDP45; do
    c="$WORK/counterFlowFlame2D_GRI_$ode"
    newCase "$TUT/../counterFlowFlame2D_GRI" "$c"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry 'divSchemes/div(phi,Yi_h)' -set "Gauss upwind" "$c/system/fvSchemes"
    solver "$c" Yi DILU 1e-14
    solver "$c" '"(U|h|k|epsilon)"' DILU 1e-14
    solver "$c" '"(U|h|k|epsilon)Final"' DILU 1e-14
    for k in p pFinal; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
            "$c/system/fvSolution"
    done
    if [ $ode = seulex ]; then
        t=2e-05
    else
        t=5e-06
        case $ode in
        Rosenbrock34) t=1e-05 ;;
        SIBS|EulerSI) t=2e-06 ;;
        Euler|Trapezoid|RK*)
            t=5e-07
            fd -entry deltaT -set 5e-07 "$c/system/controlDict"
            # premixed: one step from the tutorial's air would not react
            fd -entry internalField -set "uniform 0.01" "$c/0/CH4"
            fd -entry internalField -set "uniform 0.05" "$c/0/O2"
            fd -entry internalField -set "uniform 0.94" "$c/0/N2" ;;
        esac
        fd -entry odeCoeffs/solver -set $ode "$c/constant/chemistryProperties"
        fd -entry odeCoeffs/relTol -set 1e-4 "$c/constant/chemistryProperties"
        if [[ $ode = Euler* ]]; then
            fd -entry odeCoeffs/relTol -set 1e-2 "$c/constant/chemistryProperties"
            fd -entry odeCoeffs/absTol -set 1e-2 "$c/constant/chemistryProperties"
        fi
    fi
    endTime "$c" $t
    # the reaction rates of the 325 reactions at the end time
    fd -entry functions -set "{ rates { type psiSpecieReactionRates; libs (fieldFunctionObjects); writeControl writeTime; } }" \
        "$c/system/controlDict"
    # (Rosenbrock12 leaves less than 1e-30 of CO: round-off)
    fields=$GRI_FIELDS
    [ $ode = Rosenbrock12 ] && fields=${GRI_FIELDS/ CO / }
    cases+=("counterFlowFlame2D_GRI_$ode $t $fields")
    tolerance[counterFlowFlame2D_GRI_$ode]=1e-9
done

# The GRI-Mech tutorial counterFlowFlame2D_GRI_TDAC: TDAC with DAC mechanism
# reduction (initialSet CO CH4 HO2, tolerance 1e-4), tabulation off, 20
# steps. Each cell integrates only the species its reduction keeps, and a
# specie stays inactive (neither transported nor written) until some
# cell's reduction first uses it; the written field files must be the same
# in both codes. The domain starts with some CH4 and O2 everywhere: from
# the tutorial's empty domain the reduction would switch species on in
# every cell from the round-off values (1e-200) the linear solvers leave
# ahead of the fronts, which differ between any two codes.
c="$WORK/counterFlowFlame2D_GRI_TDAC"
newCase "$TUT/../counterFlowFlame2D_GRI_TDAC" "$c"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,Yi_h)' -set "Gauss upwind" "$c/system/fvSchemes"
solver "$c" Yi DILU 1e-14
solver "$c" '"(U|h|k|epsilon)"' DILU 1e-14
solver "$c" '"(U|h|k|epsilon)Final"' DILU 1e-14
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
fd -entry tabulation/active -set off "$c/constant/chemistryProperties"
fd -entry tabulation/log -set off "$c/constant/chemistryProperties"
fd -entry reduction/log -set off "$c/constant/chemistryProperties"
fd -entry internalField -set "uniform 0.01" "$c/0/CH4"
fd -entry internalField -set "uniform 0.05" "$c/0/O2"
fd -entry internalField -set "uniform 0.94" "$c/0/N2"
endTime "$c" 2e-05
cases+=("counterFlowFlame2D_GRI_TDAC 2e-05 $GRI_FIELDS OH HO2 CH3 CH2O C2H6 NO N2O TabulationResults")
tolerance[counterFlowFlame2D_GRI_TDAC]=1e-9
sameFiles[counterFlowFlame2D_GRI_TDAC]=1

# The same with the directed relation graph (method DRG, Lu & Law 2005) at
# its usual tolerance, 0.1, and at 0.4, and with PFA and EFA;
# DAC0.1: DAC with automaticSIS, its starting set chosen per cell from the
# progress equivalence ratio and the temperature (NO above NOxThreshold).
for m in DRG0.1 DRG0.4 PFA0.1 EFA0.05 DAC0.1; do
    method=${m:0:3} tol=${m:3}
    d="$WORK/counterFlowFlame2D_GRI_$m"
    newCase "$c" "$d"
    fd -entry reduction/method -set $method "$d/constant/chemistryProperties"
    fd -entry reduction/tolerance -set $tol "$d/constant/chemistryProperties"
    if [ $method = DAC ]; then
        for e in "automaticSIS on" "phiTol 1" "NOxThreshold 1000" "forceFuelInclusion on" "fuelSpecies { CH4 1; }"; do
            fd -entry "reduction/${e%% *}" -set "${e#* }" "$d/constant/chemistryProperties"
        done
    fi
    endTime "$d" 1e-05
    fields="$GRI_FIELDS OH HO2 CH3 CH2O TabulationResults"
    [ $method = EFA ] && fields=${fields/ CO / }  # not kept, so not written
    cases+=("counterFlowFlame2D_GRI_$m 1e-05 $fields")
    tolerance[counterFlowFlame2D_GRI_$m]=1e-9
    sameFiles[counterFlowFlame2D_GRI_$m]=1
done

# rhoReactingFoam: the chemistry case with heRhoThermo, so rhoPimpleFoam's
# pressure corrector and the density of the thermo (correctRho).
c="$WORK/counterFlowFlame2DRhoReacting"
newCase "$WORK/counterFlowFlame2DChemistry" "$c"
fd -entry thermoType/type -set heRhoThermo "$c/constant/thermophysicalProperties"
fd -entry application -set rhoReactingFoam "$c/system/controlDict"
fd -entry functions/moleFractions/type -set rhoReactionThermoMoleFractions "$c/system/controlDict"
fd -entry functions/rates/type -set rhoSpecieReactionRates "$c/system/controlDict"
# and the rates over a cellZone (the middle of the domain, made by topoSet)
fd -entry functions/ratesZone -set "{ type rhoSpecieReactionRates; libs (fieldFunctionObjects); writeControl writeTime;
    regionType cellZone; name middle; }" "$c/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions ( { name middle; type cellZoneSet; action new; source boxToCell; sourceInfo { box (0.005 -0.01 -0.01) (0.015 0.01 0.01); } } );\n' \
    > "$c/system/topoSetDict"
cases+=("counterFlowFlame2DRhoReacting 0.1 $FIELDS $XFIELDS")
tolerance[counterFlowFlame2DRhoReacting]=1e-7

# PIMPLE transonic and consistent in reactingFoam (its own pEqn.H and
# pcEqn.H) and rhoReactingFoam (rhoPimpleFoam's), with the chemistry, two
# outer and two pressure correctors, to 10 ms.
for v in Transonic Consistent TransonicConsistent RhoReactingTransonicConsistent; do
    c="$WORK/counterFlowFlame2D$v"
    case $v in
        Rho*) newCase "$WORK/counterFlowFlame2DRhoReacting" "$c"; rm -f "$c/system/topoSetDict" ;;
        *) newCase "$WORK/counterFlowFlame2DChemistry" "$c" ;;
    esac
    fd -entry functions -remove "$c/system/controlDict"
    endTime "$c" 0.01
    fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
    fd -entry PIMPLE/nCorrectors -set 2 "$c/system/fvSolution"
    case $v in *Transonic*)
        fd -entry PIMPLE/transonic -set yes "$c/system/fvSolution"
        fd -entry 'divSchemes/div(phid,p)' -set "Gauss upwind" "$c/system/fvSchemes"
        solver "$c" p DILU 1e-14
        solver "$c" pFinal DILU 1e-14 ;;
    esac
    case $v in *Consistent) fd -entry PIMPLE/consistent -set yes "$c/system/fvSolution" ;; esac
    cases+=("counterFlowFlame2D$v 0.01 $FIELDS")
    tolerance[counterFlowFlame2D$v]=1e-7
done

# rhoReactingBuoyantFoam: the rhoReactingFoam case with gravity along the
# outlets (-y) and the p_rgh form: buoyancy in the momentum and pressure
# equations (ghf snGrad(rho)), p = p_rgh + rho gh, fixedFluxPressure at the
# inlets and prghTotalPressure at the outlets.
c="$WORK/counterFlowFlame2DRhoReactingBuoyant"
newCase "$WORK/counterFlowFlame2DRhoReacting" "$c"
fd -entry application -set rhoReactingBuoyantFoam "$c/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }\ndimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n' \
    > "$c/constant/g"
cp "$c/0/p" "$c/0/p_rgh"
fd -entry boundaryField/fuel -set "{ type fixedFluxPressure; value uniform 1e5; }" "$c/0/p_rgh"
fd -entry boundaryField/air -set "{ type fixedFluxPressure; value uniform 1e5; }" "$c/0/p_rgh"
fd -entry boundaryField/outlet -set "{ type prghTotalPressure; p0 uniform 1e5; value uniform 1e5; }" "$c/0/p_rgh"
for b in fuel air outlet; do fd -entry boundaryField/$b -set "{ type calculated; value uniform 1e5; }" "$c/0/p"; done
for k in p_rgh p_rghFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
# (v1912 rhoReactingBuoyantFoam marks p, not p_rgh, as flux-required)
fd -entry fluxRequired -set "{ default no; p_rgh; }" "$c/system/fvSchemes"
cases+=("counterFlowFlame2DRhoReactingBuoyant 0.1 $FIELDS $XFIELDS p_rgh")
tolerance[counterFlowFlame2DRhoReactingBuoyant]=1e-7

# RAS kEpsilon: k and epsilon fixed at the inlets, inletOutlet at the
# outlet; nut and alphat calculated.
c="$WORK/counterFlowFlame2DKEpsilon"
newCase "$WORK/counterFlowFlame2DUpwind" "$c"
endTime "$c" 0.001
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType RAS;\nRAS { RASModel kEpsilon; turbulence on; printCoeffs on; }\n' \
    > "$c/constant/turbulenceProperties"
turbField() {  # name dimensions value
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\ndimensions %s;\ninternalField uniform %s;\nboundaryField { fuel { type fixedValue; value uniform %s; } air { type fixedValue; value uniform %s; } outlet { type inletOutlet; inletValue uniform %s; value uniform %s; } frontAndBack { type empty; } }\n' \
        "$1" "$2" "$3" "$3" "$3" "$3" "$3" > "$c/0/$1"
}
turbField k "[0 2 -2 0 0 0 0]" 1e-4
turbField epsilon "[0 2 -3 0 0 0 0]" 1e-3
printf 'FoamFile { version 2.0; format ascii; class volScalarField; object nut; }\ndimensions [0 2 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField { fuel { type calculated; value uniform 0; } air { type calculated; value uniform 0; } outlet { type calculated; value uniform 0; } frontAndBack { type empty; } }\n' \
    > "$c/0/nut"
fd -entry boundaryField/outlet -set "{ type calculated; value uniform 0; }" "$c/0/alphat"
fd -entry boundaryField/fuel -set "{ type calculated; value uniform 0; }" "$c/0/alphat"
fd -entry boundaryField/air -set "{ type calculated; value uniform 0; }" "$c/0/alphat"
cases+=("counterFlowFlame2DKEpsilon 0.001 $FIELDS k epsilon nut alphat")
tolerance[counterFlowFlame2DKEpsilon]=1e-8

# Turbulent combustion models on the kEpsilon case with the chemistry on,
# to 20 ms (ignition in the mixing layer): PaSR (Cmix 1), EDC v2005 and
# EDC v2016 (which also uses the chemical time scale tc). The reacting
# fraction kappa is compared too.
for m in PaSR EDCv2005 EDCv2016; do
    c="$WORK/counterFlowFlame2D$m"
    newCase "$WORK/counterFlowFlame2DKEpsilon" "$c"
    fd -entry chemistry -set on "$c/constant/chemistryProperties"
    endTime "$c" 0.02
    model=${m%v20*}
    if [ "$model" = PaSR ]; then coeffs="{ Cmix 1; }"; else coeffs="{ version ${m#EDC}; }"; fi
    fd -entry combustionModel -set "$model" "$c/constant/combustionProperties"
    fd -entry "${model}Coeffs" -set "$coeffs" "$c/constant/combustionProperties"
    cases+=("counterFlowFlame2D$m 0.02 $FIELDS k epsilon $model<psiReactionThermo>:kappa")
    tolerance[counterFlowFlame2D$m]=1e-7
done

# Local time stepping (ddtSchemes default localEuler, setRDeltaT.H): the
# LTS tutorials counterFlowFlame2DLTS of reactingFoam and reactingParcelFoam
# (its cloud is inactive), 40 iterations, with the upwind species scheme
# (see above) and tight solvers. The per-cell time scale rDeltaT is
# compared too, and the "Time scales" lines of the log (flow and overall,
# below). Variants: rhoReactingFoam (heRhoThermo) and
# rhoReactingBuoyantFoam (as above, p_rgh); reactingFoam with the
# composition time scale (alphaY 0.5, Yref), smoothing and damping of the
# time scale and laminarCoeffs maxIntegrationTime capping the chemistry's
# per-cell integration time.
ltsCase() {  # name source pressure-solver-names...
    local c="$WORK/$1" src=$2
    shift 2
    newCase "$src" "$c"
    endTime "$c" 40
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry 'divSchemes/div(phi,Yi_h)' -set "Gauss upwind" "$c/system/fvSchemes"
    solver "$c" Yi DILU 1e-14
    solver "$c" '"(U|h|k|epsilon)"' DILU 1e-14
    solver "$c" '"(U|h|k|epsilon)Final"' DILU 1e-14
    for k in "$@"; do
        fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
            "$c/system/fvSolution"
    done
}
ltsCase counterFlowFlame2DLTS "$TUT/../counterFlowFlame2DLTS" p pFinal
cases+=("counterFlowFlame2DLTS 40 $FIELDS rDeltaT")
tolerance[counterFlowFlame2DLTS]=1e-6

c="$WORK/counterFlowFlame2DLTSRhoReacting"
newCase "$WORK/counterFlowFlame2DLTS" "$c"
fd -entry thermoType/type -set heRhoThermo "$c/constant/thermophysicalProperties"
fd -entry application -set rhoReactingFoam "$c/system/controlDict"
cases+=("counterFlowFlame2DLTSRhoReacting 40 $FIELDS rDeltaT")
tolerance[counterFlowFlame2DLTSRhoReacting]=1e-6

c="$WORK/counterFlowFlame2DLTSAlphaY"
newCase "$WORK/counterFlowFlame2DLTS" "$c"
fd -entry PIMPLE/alphaY -set 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/Yref -set "{ O2 0.1; CH4 0.1; }" "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTSmoothingCoeff -set 0.1 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTDampingCoeff -set 0.5 "$c/system/fvSolution"
fd -entry laminarCoeffs -set "{ maxIntegrationTime 0.004; }" "$c/constant/combustionProperties"
cases+=("counterFlowFlame2DLTSAlphaY 40 $FIELDS rDeltaT")
tolerance[counterFlowFlame2DLTSAlphaY]=1e-6

c="$WORK/counterFlowFlame2DLTSRhoReactingBuoyant"
newCase "$WORK/counterFlowFlame2DLTSRhoReacting" "$c"
fd -entry application -set rhoReactingBuoyantFoam "$c/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class uniformDimensionedVectorField; object g; }\ndimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n' \
    > "$c/constant/g"
cp "$c/0/p" "$c/0/p_rgh"
fd -entry boundaryField/fuel -set "{ type fixedFluxPressure; value uniform 1e5; }" "$c/0/p_rgh"
fd -entry boundaryField/air -set "{ type fixedFluxPressure; value uniform 1e5; }" "$c/0/p_rgh"
fd -entry boundaryField/outlet -set "{ type prghTotalPressure; p0 uniform 1e5; value uniform 1e5; }" "$c/0/p_rgh"
for b in fuel air outlet; do fd -entry boundaryField/$b -set "{ type calculated; value uniform 1e5; }" "$c/0/p"; done
for k in p_rgh p_rghFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
fd -entry fluxRequired -set "{ default no; p_rgh; }" "$c/system/fvSchemes"
cases+=("counterFlowFlame2DLTSRhoReactingBuoyant 40 $FIELDS p_rgh rDeltaT")
tolerance[counterFlowFlame2DLTSRhoReactingBuoyant]=1e-6

ltsCase counterFlowFlame2DLTSParcel "$TUT/../../../../lagrangian/reactingParcelFoam/counterFlowFlame2DLTS" \
    p_rgh p_rghFinal
cases+=("counterFlowFlame2DLTSParcel 40 $FIELDS p_rgh rho rDeltaT")
tolerance[counterFlowFlame2DLTSParcel]=1e-6

# TDAC (DAC reduction, tabulation off) with local time stepping, from the
# GRI-Mech tutorial counterFlowFlame2DLTS_GRI_TDAC, seeded as the
# counterFlowFlame2D_GRI_TDAC case. Two iterations only: from the third
# the tutorial's seulex relTol 0.1 lets mirror-symmetric cells of the
# igniting front swap their values between any two codes (1e-4), and a
# tight ODE tolerance makes each further iteration cost minutes.
ltsCase counterFlowFlame2DLTS_GRI_TDAC "$TUT/../counterFlowFlame2DLTS_GRI_TDAC" p pFinal
c="$WORK/counterFlowFlame2DLTS_GRI_TDAC"
endTime "$c" 2
for k in tabulation/active tabulation/log reduction/log; do
    fd -entry "$k" -set off "$c/constant/chemistryProperties"
done
fd -entry internalField -set "uniform 0.01" "$c/0/CH4"
fd -entry internalField -set "uniform 0.05" "$c/0/O2"
fd -entry internalField -set "uniform 0.94" "$c/0/N2"
cases+=("counterFlowFlame2DLTS_GRI_TDAC 2 $GRI_FIELDS OH HO2 CH3 CH2O rDeltaT TabulationResults")
tolerance[counterFlowFlame2DLTS_GRI_TDAC]=1e-9
sameFiles[counterFlowFlame2DLTS_GRI_TDAC]=1

# DLR_A_LTS, the RAS tutorial (kEpsilon, EDC v2005, GRI-Mech with TDAC:
# DAC reduction on, tabulation off), serial, five iterations. Every
# convection term is upwind: the tutorial's limitedLinear schemes take
# their branch from round-off on the uniform regions setFields leaves
# (adjacent cells 1e-5 apart in opposite directions from the second
# iteration, with or without chemistry).
c="$WORK/DLR_A_LTS"
newCase "${TUT%/laminar/counterFlowFlame2D}/RAS/DLR_A_LTS" "$c"
(cd "$c" && cp 0/T.orig 0/T && chemkinToFoam chemkin/grimech30.dat chemkin/thermo30.dat \
    chemkin/transportProperties constant/reactionsGRI constant/thermo.compressibleGasGRI > log.chemkinToFoam 2>&1)
endTime "$c" 5
sed -i 's/Gauss limitedLinear\(V\|01\)\? 1;/Gauss upwind;/' "$c/system/fvSchemes"
for k in tabulation/active tabulation/log reduction/log; do
    fd -entry "$k" -set off "$c/constant/chemistryProperties"
done
solver "$c" Yi DILU 1e-14
solver "$c" '"(U|h|k|epsilon)"' DILU 1e-14
solver "$c" '"(U|h|k|epsilon)Final"' DILU 1e-14
for k in p pFinal; do
    fd -entry "solvers/$k" -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 1000; }" \
        "$c/system/fvSolution"
done
cases+=("DLR_A_LTS 5 U p T phi CH4 H2 O2 H2O N2 OH H HO2 k epsilon nut alphat Qdot rDeltaT EDC<psiReactionThermo>:kappa")
tolerance[DLR_A_LTS]=1e-8
sameFiles[DLR_A_LTS]=1

# SandiaD_LTS as the tutorial's test run (chemistry off), with Euler time
# steps: the radiation fvOption, P1 with grey-mean absorption from the
# species and EDC's reacting fraction with no chemistry.
SANDIA="${TUT%/laminar/counterFlowFlame2D}/RAS/SandiaD_LTS"
c="$WORK/SandiaD"
newCase "$SANDIA" "$c"
(cd "$c" && rm -rf 0 && cp -r 0.orig 0 && chemkinToFoam chemkin/grimech30.dat chemkin/thermo30.dat \
    chemkin/transportProperties constant/reactionsGRI constant/thermo.compressibleGasGRI > log.chemkinToFoam 2>&1)
fd -entry chemistry -set off "$c/constant/chemistryProperties"
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
fd -entry deltaT -set 1e-06 "$c/system/controlDict"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
endTime "$c" 5e-06
# The local time-step settings are not read with Euler time steps.
for k in maxDeltaT maxCo alphaTemp alphaY Yref rDeltaTSmoothingCoeff rDeltaTDampingCoeff; do
    fd -entry "PIMPLE/$k" -remove "$c/system/fvSolution"
done
for k in '"rho.*"' p pFinal G GFinal '"(U|h|k|epsilon)"' '"(U|h|k|epsilon)Final"' Yi; do
    fd -entry "solvers/$k" -remove "$c/system/fvSolution"
done
fd -entry solvers/'"(rho|rhoFinal)"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 3000; }" \
    "$c/system/fvSolution"
fd -entry solvers/'"(p|pFinal|G|GFinal)"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 3000; }" \
    "$c/system/fvSolution"
fd -entry solvers/'"(U|h|k|epsilon|Yi)(|Final)"' -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 3000; }" \
    "$c/system/fvSolution"
cases+=("SandiaD 5e-06 U p T CH4 O2 H2O CO2 k epsilon G a qr EDC<psiReactionThermo>:kappa")
tolerance[SandiaD]=1e-7

# chokedNozzle, the RAS tutorial: N2/O2 through a choked nozzle (kEpsilon,
# a CSV table inlet, EDC with `active false`: no reaction, and the model's
# kappa written as zero), five fixed time steps.
c="$WORK/chokedNozzle"
newCase "${TUT%/laminar/counterFlowFlame2D}/RAS/chokedNozzle" "$c"
fd -entry adjustTimeStep -set no "$c/system/controlDict"
endTime "$c" 5e-05
for k in '"rho.*"' p pFinal '"(U|h|k|epsilon)"' '"(U|h|k|epsilon)Final"' Yi; do
    fd -entry "solvers/$k" -remove "$c/system/fvSolution"
done
fd -entry solvers/'"(rho|rhoFinal)"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 3000; }" \
    "$c/system/fvSolution"
fd -entry solvers/'"(p|pFinal)"' -set "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 3000; }" \
    "$c/system/fvSolution"
fd -entry solvers/'"(U|h|k|epsilon|Yi)(|Final)"' -set "{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 3000; }" \
    "$c/system/fvSolution"
cases+=("chokedNozzle 5e-05 U p T phi N2 O2 k epsilon nut alphat Qdot EDC<psiReactionThermo>:kappa")
controlSpecie[chokedNozzle]=N2

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; exit 1; }
    if [ -e "$c/system/topoSetDict" ]; then
        (cd "$c" && topoSet > log.topoSet 2>&1) || { echo "$name: topoSet failed"; exit 1; }
    fi
    if [ -e "$c/system/setFieldsDict" ]; then
        (cd "$c" && setFields > log.setFields 2>&1) || { echo "$name: setFields failed"; exit 1; }
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    app=$(foamDictionary -entry application -value "$c/system/controlDict")
    (cd "$c" && LD_PRELOAD="$PRELOAD" "$app" > log.reactingFoam 2>&1) || { echo "$name: $app failed"; tail "$c/log.reactingFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name (vela as $app, t = $t)"
    tol=${tolerance[$name]:-1e-6}
    python3 "$COMPARE" "$v/$t" "$c/$t" "$tol" $fields || fail=1
    if [ -n "${sameFiles[$name]:-}" ]; then
        if [ "$(ls "$v/$t")" = "$(ls "$c/$t")" ]; then
            echo "  written fields: identical ($(ls "$c/$t" | wc -l) entries)"
        else
            echo "  written fields: DIFFER"; diff <(ls "$v/$t") <(ls "$c/$t") || true; fail=1
        fi
    fi
    if [ -d "$c/postProcessing" ]; then
        python3 "$HERE/../functionObjects/compare_postprocessing.py" "$v" "$c" "$tol" || fail=1
    fi
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.reactingFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    if [ "$app" != reactingParcelFoam ] && [ -e "$v/$t/rho" ]; then
        echo "  vela wrote rho ($app does not)"; fail=1
    fi
    if grep -q "^Time scales" "$c/log.reactingFoam"; then
        # LTS: the flow and overall time scales of every iteration (the
        # temperature scale's extremes come from heat releases near zero).
        python3 - "$v/log.vela" "$c/log.reactingFoam" <<'PY' || fail=1
import re, sys
def scales(p):
    return [[float(x) for x in m.groups()] for m in re.finditer(r"^    (?:Flow|Overall) += (\S+), (\S+)$", open(p).read(), re.M)]
a, b = scales(sys.argv[1]), scales(sys.argv[2])
d = max((abs(x - y) / abs(y) for u, w in zip(a, b) for x, y in zip(u, w)), default=0.0)
ok = len(a) == len(b) and len(b) > 0 and d < 1e-6
print(f"  time scales: {len(a)} lines, max rel diff {d:.2e}" + ("" if ok else "  FAILED"))
sys.exit(0 if ok else 1)
PY
    fi
    perturbW "${v}_control" 1.001 "${controlSpecie[$name]:-CH4}"
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$tol" $fields > "${v}_control/compare.txt"; then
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
# output); one ULP in the CH4 molecular weight gives different bytes.
d="$WORK/counterFlowFlame2DUpwind_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/counterFlowFlame2DUpwind_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
perturbW "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (counterFlowFlame2DUpwind, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.002" "${d}2/0.002" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.002" "${d}ulp/0.002" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all reactingFoam validation gates passed"
