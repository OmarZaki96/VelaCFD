#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates of the compressible solvers: VelaCFD (the `vela` command,
# as rhoSimpleFoam and rhoPimpleFoam) against a real OpenFOAM installation,
# on laminar cases generated from the compressible tutorials:
#   - rhoPimpleFoam/RAS/cavity made laminar: hePsiThermo, const transport,
#     hConst, sensible enthalpy, PISO with pMin/pMax;
#   - the same cavity with eConst and sensible internal energy,
#     three outer correctors and the consistent
#     (SIMPLEC) pressure corrector;
#   - rhoPimpleFoam/laminar/sineWaveDamping (backward time scheme, Sutherland
#     transport, rhoMax, a sine inlet pressure) without its fvOptions source
#     and with a fixed outlet pressure, and a transonic variant of it;
#   - the full sineWaveDamping tutorial: waveTransmissive outlet,
#     acousticDampingSource relaxing U towards the fieldAverage mean UMean;
#   - rhoSimpleFoam/squareBend coarsened and made laminar (heRhoThermo,
#     Sutherland, sensible internal energy, transonic, consistent,
#     pMinFactor/pMaxFactor) with a fixed inlet velocity, and a variant with
#     hePsiThermo, sensible enthalpy, the non-transonic SIMPLE corrector and
#     field relaxation of p and rho;
#   - turbulent flow: squareBend with its k-epsilon model and the compressible
#     cavity tutorial with k-omega SST (wall functions, alphat), also with
#     heated walls and compressible::alphatJayatillekeWallFunction;
#   - Crank-Nicolson time derivatives on the cavities, and local time
#     stepping (localEuler) on the angledDuctLTS tutorial;
#   - the aerofoilNACA0012 tutorials of rhoSimpleFoam and rhoPimpleFoam
#     (kOmegaSST, limitTemperature, extruded mesh), a few iterations.
#   - moving meshes: the cavity with a receding wall (displacementLaplacian;
#     enthalpy, internal energy, mesh moved at every outer corrector, no
#     correctPhi, k-omega SST) and rotating as a solid body; fast walls
#     (10 m/s): the cavity, and a box with symmetry planes on 1 mm cells
#     (also restarted from a written time, which reads dpdt); adaptive
#     refinement and unrefinement (dynamicRefineFvMesh) of the cavity on a
#     hot blob, also restarted from the refined mesh.
# Linear-solver tolerances are tightened (1e-12, relTol 0) so that the
# comparison checks the discretisation and the algorithm. VelaCFD runs with
# -strict, so every setting of these cases must be honoured.
#
# Must-fail controls: each comparison is repeated with the viscosity (mu or
# Sutherland's As) changed by 0.1% in the VelaCFD copy, and that comparison
# must FAIL (the default threshold is 1e-6 of the largest value; tighter
# where viscosity has little effect). A determinism gate runs one case twice with binary output and
# requires identical bytes; its control changes As by one unit in the last
# place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/openfoam_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips the
# determinism gate).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
for b in vela velaRhoSimple velaRhoPimple; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/RAS/cavity" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v rhoPimpleFoam), tutorials: $TUT, work dir: $WORK"

# OpenFOAM v1912 as packaged by Ubuntu 24.04 aborts reading function
# objects (dictionary::digest() fails on its SHA1 stream; see
# tests/functionObjects/openfoam_validation.sh): a small LD_PRELOAD library
# returns a fixed digest for the cases with function objects.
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
tight() {  # case, solver dictionary keys...
    local c=$1; shift
    for k in "$@"; do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    fd -entry writeFormat -set ascii "$c/system/controlDict"
}
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/constant/polyMesh
}
laminar() {  # case: laminar, no turbulence fields or function objects
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
        > "$1/constant/turbulenceProperties"
    rm -f "$1"/0/k "$1"/0/epsilon "$1"/0/omega "$1"/0/nut "$1"/0/alphat "$1"/0/V
    fd -entry functions -remove "$1/system/controlDict" || true
    rm -f "$1/system/fvOptions" "$1/constant/fvOptions"
}
thermo() {  # case entry value
    fd -entry "$2" -set "$3" "$1/constant/thermophysicalProperties"
}

# --- cases -------------------------------------------------------------------
cases=()
declare -A tolerance=()
declare -A restartFrom=()
# Cases on refined meshes: compared cell by cell and face by face with
# compare_refined.py (each run's newest <time>/polyMesh).
declare -A refined=()
# Cases meshed by their own command instead of blockMesh.
declare -A meshCmd=()
# Cases whose must-fail control is another change than the viscosity (a
# command run in the control copy's directory).
declare -A controlCmd=()

# Laminar compressible cavity (rhoPimpleFoam, PISO: 1 outer, 2 correctors).
c="$WORK/cavity"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/cavity" "$c"
laminar "$c"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
tight "$c" p pFinal '"rho.*"' '"(U|h|R|k|epsilon|omega)"' '"(U|h|R|k|epsilon|omega)Final"'
cases+=("cavity rhoPimpleFoam 0.1 U p T rho phi")

# Same cavity with eConst and the internal energy (v1912 builds eConst
# only with hePsiThermo); PIMPLE with three outer correctors, pressure
# limits, SIMPLEC corrector.
c="$WORK/cavityE"
newCase "$WORK/cavity" "$c"
thermo "$c" thermoType/thermo eConst
thermo "$c" thermoType/energy sensibleInternalEnergy
fd -entry mixture/thermodynamics/Cp -remove "$c/constant/thermophysicalProperties"
thermo "$c" mixture/thermodynamics/Cv 720
fd -entry 'divSchemes/div(phi,h)' -remove "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,e)' -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phiv,p)' -add "Gauss linear" "$c/system/fvSchemes"
fd -entry PIMPLE -set "{ momentumPredictor yes; nOuterCorrectors 3; nCorrectors 1; nNonOrthogonalCorrectors 0;
    consistent yes; pMin 0.9e5; pMax 1.1e5; }" "$c/system/fvSolution"
fd -entry relaxationFactors -add "{ equations { \".*\" 1; } }" "$c/system/fvSolution"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
sed -i 's/(U|h|R|k|epsilon|omega)/(U|e|R|k|epsilon|omega)/' "$c/system/fvSolution"
cases+=("cavityE rhoPimpleFoam 0.05 U p T rho phi")

# Same cavity with janaf thermo (N2) and Sutherland transport in a pure
# mixture: the janaf enthalpy (minus the enthalpy of formation) and the
# temperature iteration on janaf Cp.
c="$WORK/cavityJanaf"
newCase "$WORK/cavity" "$c"
thermo "$c" thermoType/transport sutherland
thermo "$c" thermoType/thermo janaf
thermo "$c" mixture/specie/molWeight 28.0134
thermo "$c" mixture/thermodynamics "{ Tlow 200; Thigh 5000; Tcommon 1000;
    highCpCoeffs ( 2.92664 0.00148798 -5.68476e-07 1.0097e-10 -6.75335e-15 -922.798 5.98053 );
    lowCpCoeffs ( 3.29868 0.00140824 -3.96322e-06 5.64152e-09 -2.44486e-12 -1020.9 3.95037 ); }"
thermo "$c" mixture/transport "{ As 1.67212e-06; Ts 170.672; }"
cases+=("cavityJanaf rhoPimpleFoam 0.1 U p T rho phi")

# A laminar channel whose inlet velocity is mapped (sampleMode
# nearestPatchFace) from the outlet patch, which comes later in the patch
# order: the inlet samples the outlet values U = HbyA - rAU*grad(p) assigns
# before correctBoundaryConditions (inletOutlet keeps its inflow value).
c="$WORK/channelMappedPatchFace"
newCase "$WORK/cavity" "$c"
cat > "$c/system/blockMeshDict" <<'MESH'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.01;
vertices ( (0 0 0) (20 0 0) (20 2 0) (0 2 0) (0 0 1) (20 0 1) (20 2 1) (0 2 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (40 10 1) simpleGrading (1 ((0.5 0.5 2) (0.5 0.5 0.5)) 1) );
boundary
(
    inlet { type mappedPatch; sampleMode nearestPatchFace; sampleRegion region0; samplePatch outlet;
            offset (0.2 0.0013 0); faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
MESH
for f in U p T; do
    fd -entry boundaryField -set "{ frontAndBack { type empty; } }" "$c/0/$f"
done
fd -entry boundaryField/inlet -add "{ type mapped; value uniform (5 0 0); interpolationScheme cell; setAverage true; average (5 0 0); }" "$c/0/U"
fd -entry boundaryField/outlet -add "{ type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0); }" "$c/0/U"
fd -entry boundaryField/walls -add "{ type noSlip; }" "$c/0/U"
fd -entry boundaryField/inlet -add "{ type zeroGradient; }" "$c/0/p"
fd -entry boundaryField/outlet -add "{ type fixedValue; value uniform 1e5; }" "$c/0/p"
fd -entry boundaryField/walls -add "{ type zeroGradient; }" "$c/0/p"
fd -entry boundaryField/inlet -add "{ type fixedValue; value uniform 300; }" "$c/0/T"
fd -entry boundaryField/outlet -add "{ type inletOutlet; inletValue uniform 300; value uniform 300; }" "$c/0/T"
fd -entry boundaryField/walls -add "{ type fixedValue; value uniform 320; }" "$c/0/T"
fd -entry internalField -set "uniform (5 0 0)" "$c/0/U"
fd -entry deltaT -set 0.0002 "$c/system/controlDict"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
cases+=("channelMappedPatchFace rhoPimpleFoam 0.01 U p T rho phi")
tolerance[channelMappedPatchFace]=1e-7

# One-dimensional pressure wave (sineWaveDamping without its acoustic
# damping source): backward, Sutherland, rhoMax, sine inlet pressure.
c="$WORK/sineWave"
newCase "$TUT/compressible/rhoPimpleFoam/laminar/sineWaveDamping" "$c"
laminar "$c"
fd -entry boundaryField/outlet -set "{ type fixedValue; value uniform 101325; }" "$c/0/p"
fd -entry endTime -set 2e-4 "$c/system/controlDict"
fd -entry writeInterval -set 1e-4 "$c/system/controlDict"
fd -entry PIMPLE/nOuterCorrectors -set 3 "$c/system/fvSolution"
fd -entry 'solvers/"(U|h)"' -set "{ solver PBiCGStab; preconditioner DILU; }" "$c/system/fvSolution"
tight "$c" p pFinal '"rho.*"' '"(U|h)"' '"(U|h)Final"'
cases+=("sineWave rhoPimpleFoam 0.0002 U p T rho phi")
# Viscosity barely changes an acoustic wave over 100 steps (mu x 1.001
# moves U by 2e-8), so the comparison is tighter than the default.
tolerance[sineWave]=1e-9

# The full sineWaveDamping tutorial to t = 0.01, after the wave has reached
# the outlet: waveTransmissive outlet pressure (backward, lInf relaxation
# towards fieldInf), the acousticDampingSource from t = 0.004 relaxing U
# towards the fieldAverage mean UMean, which is compared too.
c="$WORK/sineWaveDamping"
newCase "$TUT/compressible/rhoPimpleFoam/laminar/sineWaveDamping" "$c"
rm -f "$c/0/V"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
fd -entry 'solvers/"(U|h)"' -set "{ solver PBiCGStab; preconditioner DILU; }" "$c/system/fvSolution"
tight "$c" p pFinal '"rho.*"' '"(U|h)"' '"(U|h)Final"'
cases+=("sineWaveDamping rhoPimpleFoam 0.01 U p T rho phi UMean pMean")
# The means are small (UMean ~1e-3): 1e-7 of the largest value passes them
# (1.7e-8) and still catches the viscosity control (U 1.8e-7, UMean 4.9e-7).
tolerance[sineWaveDamping]=1e-7

# The same wave with the transonic pressure equation (heRhoThermo, Euler).
c="$WORK/sineWaveTransonic"
newCase "$WORK/sineWave" "$c"
thermo "$c" thermoType/type heRhoThermo
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phid,p)' -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
fd -entry PIMPLE/transonic -add yes "$c/system/fvSolution"
for k in p pFinal; do fd -entry "solvers/$k" -set "{ solver PBiCGStab; preconditioner DILU; }" "$c/system/fvSolution"; done
tight "$c" p pFinal
cases+=("sineWaveTransonic rhoPimpleFoam 0.0002 U p T rho phi")
tolerance[sineWaveTransonic]=1e-9

# squareBend, coarsened and laminar (rhoSimpleFoam: transonic, consistent).
c="$WORK/squareBend"
newCase "$TUT/compressible/rhoSimpleFoam/squareBend" "$c"
laminar "$c"
sed -i 's/( 20 20 20)/(5 5 5)/; s/(200 20 20)/(40 5 5)/; s/( 30 20 20)/(8 5 5)/g' "$c/system/blockMeshDict"
fd -entry boundaryField/inlet -set "{ type fixedValue; value uniform (20 0 0); }" "$c/0/U"
fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
tight "$c" p '"(U|e|k|epsilon)"'
cases+=("squareBend rhoSimpleFoam 20 U p T rho phi")

# Equations of state without compressibility (heRhoThermo): squareBend with
# water at constant density (rhoConst, const transport) at 1 m/s,
# and with incompressiblePerfectGas.
c="$WORK/squareBendRhoConst"
newCase "$WORK/squareBend" "$c"
thermo "$c" thermoType/equationOfState rhoConst
thermo "$c" thermoType/transport const
thermo "$c" mixture/specie/molWeight 18
thermo "$c" mixture/equationOfState "{ rho 1000; }"
thermo "$c" mixture/thermodynamics "{ Cp 4195; Hf 0; }"
thermo "$c" mixture/transport "{ mu 1e-3; Pr 7; }"
fd -entry boundaryField/inlet -set "{ type fixedValue; value uniform (1 0 0); }" "$c/0/U"
cases+=("squareBendRhoConst rhoSimpleFoam 20 U p T rho phi")
c="$WORK/squareBendIncompressiblePerfectGas"
newCase "$WORK/squareBend" "$c"
thermo "$c" thermoType/equationOfState incompressiblePerfectGas
thermo "$c" mixture/equationOfState "{ pRef 1.1e5; }"
thermo "$c" mixture/thermodynamics "{ Cp 1005; Hf 0; }"
cases+=("squareBendIncompressiblePerfectGas rhoSimpleFoam 20 U p T rho phi")
# WLF viscosity (mu = mu0 exp(-C1 (T - Tr)/(C2 + T - Tr)); v1912 builds it
# only as WLF/eConst/rhoConst with internal energy) on the water case, and
# a water-like adiabaticPerfectFluid (rho = rho0 ((p + B)/(p0 + B))^(1/gamma)).
c="$WORK/squareBendWLF"
newCase "$WORK/squareBendRhoConst" "$c"
thermo "$c" thermoType/transport WLF
thermo "$c" thermoType/thermo eConst
thermo "$c" mixture/thermodynamics "{ Cv 4195; Hf 0; }"
thermo "$c" mixture/transport "{ mu0 1e-3; Tr 290; C1 2; C2 50; Pr 7; }"
sed -i 's/zeroGradient;/fixedValue; value uniform 330;/' "$c/0/T"  # heated walls
cases+=("squareBendWLF rhoSimpleFoam 20 U p T rho phi")
c="$WORK/squareBendAdiabaticFluid"
newCase "$WORK/squareBendRhoConst" "$c"
thermo "$c" thermoType/equationOfState adiabaticPerfectFluid
thermo "$c" thermoType/thermo eConst
thermo "$c" mixture/equationOfState "{ rho0 1000; p0 1e5; gamma 7.15; B 3e8; }"
thermo "$c" mixture/thermodynamics "{ Cv 4195; Hf 0; }"
cases+=("squareBendAdiabaticFluid rhoSimpleFoam 20 U p T rho phi")

# squareBend driven by a total-pressure inlet: the density form
# (p0 - 0.5 rho |U|^2) and the compressible psi form with gamma 1.4.
for v in Rho:"" Psi:"psi thermo:psi; gamma 1.4;"; do
    c="$WORK/squareBendTotalPressure${v%%:*}"
    newCase "$WORK/squareBend" "$c"
    fd -entry boundaryField/inlet -set "{ type pressureInletOutletVelocity; value uniform (0 0 0); }" "$c/0/U"
    fd -entry boundaryField/inlet -set "{ type totalPressure; p0 uniform 110100; ${v#*:} value uniform 110000; }" "$c/0/p"
    cases+=("squareBendTotalPressure${v%%:*} rhoSimpleFoam 20 U p T rho phi")
done

# uniformTotalPressure: p0 a Function1 of time (a ramp from the outlet
# level), with the psi form.
c="$WORK/squareBendUniformTotalPressure"
newCase "$WORK/squareBend" "$c"
fd -entry boundaryField/inlet -set "{ type pressureInletOutletVelocity; value uniform (0 0 0); }" "$c/0/U"
fd -entry boundaryField/inlet -set "{ type uniformTotalPressure; p0 table ((0 110000) (10 110100)); psi thermo:psi; gamma 1.4; value uniform 110000; }" "$c/0/p"
cases+=("squareBendUniformTotalPressure rhoSimpleFoam 20 U p T rho phi")

# squareBend with the tutorial's mass flow rate inlet (the density field,
# not the rhoInlet guess), uniform and with the extrapolated profile.
for v in "":"" Extrapolated:"extrapolateProfile yes;"; do
    c="$WORK/squareBendMassFlowRate${v%%:*}"
    newCase "$WORK/squareBend" "$c"
    fd -entry boundaryField/inlet -set "{ type flowRateInletVelocity; massFlowRate constant 0.02; rhoInlet 0.5; ${v#*:} }" "$c/0/U"
    cases+=("squareBendMassFlowRate${v%%:*} rhoSimpleFoam 20 U p T rho phi")
done

# squareBend with hePsiThermo, const transport, the enthalpy and the
# non-transonic SIMPLE corrector with p and rho relaxation.
c="$WORK/squareBendH"
newCase "$WORK/squareBend" "$c"
thermo "$c" thermoType/type hePsiThermo
thermo "$c" thermoType/transport const
thermo "$c" thermoType/energy sensibleEnthalpy
thermo "$c" mixture/transport "{ mu 1.8e-05; Pr 0.7; }"
sed -i 's/div(phi,e)/div(phi,h)/; s/(U|e|k|epsilon)/(U|h|k|epsilon)/' "$c/system/fvSchemes" "$c/system/fvSolution"
fd -entry 'divSchemes/div(phi,K)' -add "bounded Gauss upwind" "$c/system/fvSchemes"
fd -entry relaxationFactors/equations/e -remove "$c/system/fvSolution"
fd -entry relaxationFactors/equations/h -add 0.7 "$c/system/fvSolution"
fd -entry relaxationFactors/equations/U -set 0.7 "$c/system/fvSolution"
fd -entry relaxationFactors/fields -set "{ p 0.3; rho 0.05; }" "$c/system/fvSolution"
fd -entry SIMPLE -set "{ nNonOrthogonalCorrectors 0; pMinFactor 0.1; pMaxFactor 2; }" "$c/system/fvSolution"
cases+=("squareBendH rhoSimpleFoam 20 U p T rho phi")

# PengRobinsonGas (cubic Z, departure functions in H, Cp and Cp - Cv): CO2
# in squareBend with hePsiThermo, sutherland/janaf and internal energy, and
# squareBendH (enthalpy) with sutherland/hConst. Tcommon is moved off the
# inlet temperature of 1000 K: with the coefficients switching there, cells
# a round-off away on either side take different polynomials.
c="$WORK/squareBendPengRobinson"
newCase "$WORK/squareBend" "$c"
thermo "$c" thermoType/type hePsiThermo
thermo "$c" thermoType/thermo janaf
thermo "$c" thermoType/equationOfState PengRobinsonGas
thermo "$c" mixture/specie/molWeight 44.01
thermo "$c" mixture/equationOfState "{ Tc 304.13; Vc 0.0941; Pc 7.3773e6; omega 0.2239; }"
thermo "$c" mixture/thermodynamics "{ Tlow 200; Thigh 5000; Tcommon 1600;
    highCpCoeffs (4.45362 0.00314017 -1.27841e-06 2.394e-10 -1.66903e-14 -48967 -0.955396);
    lowCpCoeffs (2.27572 0.00992207 -1.04091e-05 6.86669e-09 -2.11728e-12 -48373.1 10.1885); }"
cases+=("squareBendPengRobinson rhoSimpleFoam 20 U p T rho phi")
c="$WORK/squareBendHPengRobinson"
newCase "$WORK/squareBendH" "$c"
thermo "$c" thermoType/transport sutherland
thermo "$c" thermoType/equationOfState PengRobinsonGas
thermo "$c" mixture/specie/molWeight 44.01
thermo "$c" mixture/equationOfState "{ Tc 304.13; Vc 0.0941; Pc 7.3773e6; omega 0.2239; }"
thermo "$c" mixture/thermodynamics "{ Cp 846; Hf 0; }"
thermo "$c" mixture/transport "{ As 1.5039e-06; Ts 222; }"
cases+=("squareBendHPengRobinson rhoSimpleFoam 20 U p T rho phi")

# squareBend with its RAS model (k-epsilon, nutkWallFunction,
# epsilonWallFunction, compressible::alphatWallFunction), coarsened.
c="$WORK/squareBendKEpsilon"
newCase "$TUT/compressible/rhoSimpleFoam/squareBend" "$c"
fd -entry functions -remove "$c/system/controlDict"
sed -i 's/( 20 20 20)/(5 5 5)/; s/(200 20 20)/(40 5 5)/; s/( 30 20 20)/(8 5 5)/g' "$c/system/blockMeshDict"
fd -entry boundaryField/inlet -set "{ type fixedValue; value uniform (20 0 0); }" "$c/0/U"
fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
tight "$c" p '"(U|e|k|epsilon)"'
cases+=("squareBendKEpsilon rhoSimpleFoam 20 U p T rho phi k epsilon nut alphat")

# The same with RAS `turbulence off`: nut keeps the value validate() gave
# it, and so does alphat (rho nut/Prt of the start; OpenFOAM's correct()
# returns before correctNut), while rho changes.
c="$WORK/squareBendTurbulenceOff"
rm -rf "$c"
cp -r "$WORK/squareBendKEpsilon" "$c"
fd -entry RAS/turbulence -set off "$c/constant/turbulenceProperties"
cases+=("squareBendTurbulenceOff rhoSimpleFoam 20 U p T rho phi nut alphat")

# Water from v1912's liquidProperties (heRhoThermo, pureMixture,
# `properties liquid`, `mixture { H2O; }`: NSRDS rho, Cp, h, mu and kappa of
# T, psi 0, e = h - p/rho): rhoSimpleFoam/squareBendLiq (k-epsilon,
# flowRateInletVelocity) coarsened, and rhoPimpleFoam/RAS/squareBendLiq
# for a few time steps. The liquid has no viscosity entry to perturb: the
# controls start 0.1% warmer (300.3 K), which moves rho, mu and kappa.
c="$WORK/squareBendLiq"
newCase "$TUT/compressible/rhoSimpleFoam/squareBendLiq" "$c"
fd -entry functions -remove "$c/system/controlDict" || true
sed -i 's/( 20 20 20)/(5 5 5)/; s/(200 20 20)/(40 5 5)/; s/( 30 20 20)/(8 5 5)/g' "$c/system/blockMeshDict"
fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
tight "$c" p '"(U|e|k|epsilon)"'
cases+=("squareBendLiq rhoSimpleFoam 20 U p T rho phi k epsilon nut alphat")
tolerance[squareBendLiq]=1e-9
controlCmd[squareBendLiq]="sed -i 's/^internalField   uniform 300;/internalField   uniform 300.3;/' 0/T"
c="$WORK/squareBendLiqPimple"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/squareBendLiq" "$c"
fd -entry functions -remove "$c/system/controlDict" || true
sed -i 's/( 20 20 20)/(5 5 5)/; s/(200 20 20)/(40 5 5)/; s/( 30 20 20)/(8 5 5)/g' "$c/system/blockMeshDict"
fd -entry PIMPLE/residualControl -remove "$c/system/fvSolution" || true
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
tight "$c" '"p.*"' '"(U|e|k|epsilon).*"'
cases+=("squareBendLiqPimple rhoPimpleFoam 0.01 U p T rho phi k epsilon nut alphat")
tolerance[squareBendLiqPimple]=1e-9
controlCmd[squareBendLiqPimple]=${controlCmd[squareBendLiq]}

# The compressible cavity tutorial with its RAS model (k-omega SST,
# omegaWallFunction), with the tutorial's limitedLinear for k and omega.
c="$WORK/cavityKOmegaSST"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/cavity" "$c"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
tight "$c" p pFinal '"rho.*"' '"(U|h|R|k|epsilon|omega)"' '"(U|h|R|k|epsilon|omega)Final"'
cases+=("cavityKOmegaSST rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat")

# The other RAS models with compressible flow: the epsilon models on the
# k-epsilon squareBend, the omega models and Spalart-Allmaras on the
# k-omega SST cavity.
for m in RNGkEpsilon realizableKE LaunderSharmaKE; do
    c="$WORK/squareBend$m"
    newCase "$WORK/squareBendKEpsilon" "$c"
    fd -entry RAS/RASModel -set "$m" "$c/constant/turbulenceProperties"
    cases+=("squareBend$m rhoSimpleFoam 20 U p T rho phi k epsilon nut alphat")
done
# v2f and k-epsilon-phit-f start from 20 OpenFOAM k-epsilon iterations on
# squareBend (a uniform start does not suit their elliptic relaxation).
st="$WORK/squareBendKEpsilonStart"
newCase "$WORK/squareBendKEpsilon" "$st"
(cd "$st" && blockMesh > log.blockMesh 2>&1 && rhoSimpleFoam > log.rhoSimpleFoam 2>&1) ||
    { echo "squareBendKEpsilonStart: rhoSimpleFoam failed"; tail "$st/log.rhoSimpleFoam"; exit 1; }
startFrom() {  # new-case: case with the start case's last fields as 0/
    newCase "$WORK/squareBendKEpsilon" "$1"
    rm -rf "$1/0" && cp -r "$st/20" "$1/0" && rm -rf "$1/0/uniform" "$1/0/phi"
}
wallField() {  # case field object dimensions internal inlet wall
    cat >"$1/0/$2" <<FIELD
FoamFile { version 2.0; format ascii; class volScalarField; object $2; }
dimensions $3;
internalField uniform $4;
boundaryField
{
    inlet { $5 }
    outlet { type zeroGradient; }
    "(?i).*walls" { $6 }
}
FIELD
}
c="$WORK/squareBendV2f"
startFrom "$c"
fd -entry RAS/RASModel -set v2f "$c/constant/turbulenceProperties"
sed 's/object *k;/object      v2;/; s/kqRWallFunction/v2WallFunction/' "$c/0/k" >"$c/0/v2"
wallField "$c" f "[0 0 -1 0 0 0 0]" 0 "type zeroGradient;" "type fWallFunction; value uniform 0;"
fd -entry 'divSchemes/div(phi,v2)' -add "bounded Gauss upwind" "$c/system/fvSchemes"
sed -i 's/(U|e|k|epsilon)/(U|e|k|epsilon|v2|f)/' "$c/system/fvSolution"
cases+=("squareBendV2f rhoSimpleFoam 20 U p T rho phi k epsilon v2 f nut alphat")
c="$WORK/squareBendKEpsilonPhitF"
startFrom "$c"
fd -entry RAS/RASModel -set kEpsilonPhitF "$c/constant/turbulenceProperties"
wallField "$c" phit "[0 0 0 0 0 0 0]" 0.66 "type fixedValue; value uniform 0.66;" "type fixedValue; value uniform 1e-10;"
wallField "$c" f "[0 0 -1 0 0 0 0]" 1 "type zeroGradient;" "type fWallFunction; value uniform 0;"
fd -entry 'divSchemes/div(phi,phit)' -add "bounded Gauss upwind" "$c/system/fvSchemes"
sed -i 's/(U|e|k|epsilon)/(U|e|k|epsilon|phit|f)/' "$c/system/fvSolution"
cases+=("squareBendKEpsilonPhitF rhoSimpleFoam 20 U p T rho phi k epsilon phit f nut alphat")
c="$WORK/cavityKOmegaSSTLM"
newCase "$WORK/cavityKOmegaSST" "$c"
fd -entry RAS/RASModel -set kOmegaSSTLM "$c/constant/turbulenceProperties"
for q in ReThetat:160 gammaInt:1; do
    sed "s/object *k;/object      ${q%%:*};/" "$c/0/k" >"$c/0/${q%%:*}"
    fd -entry dimensions -set "[0 0 0 0 0 0 0]" "$c/0/${q%%:*}"
    fd -entry internalField -set "uniform ${q##*:}" "$c/0/${q%%:*}"
    for w in movingWall fixedWalls; do fd -entry "boundaryField/$w" -set "{ type zeroGradient; }" "$c/0/${q%%:*}"; done
    fd -entry "divSchemes/div(phi,${q%%:*})" -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
done
sed -i 's/(U|h|R|k|epsilon|omega)/(U|h|R|k|epsilon|omega|ReThetat|gammaInt)/g' "$c/system/fvSolution"
cases+=("cavityKOmegaSSTLM rhoPimpleFoam 0.1 U p T rho phi k omega ReThetat gammaInt nut alphat")
c="$WORK/cavityKOmega"
newCase "$WORK/cavityKOmegaSST" "$c"
fd -entry RAS/RASModel -set kOmega "$c/constant/turbulenceProperties"
cases+=("cavityKOmega rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat")
c="$WORK/cavityKOmegaSSTSAS"
newCase "$WORK/cavityKOmegaSST" "$c"
fd -entry RAS/RASModel -set kOmegaSSTSAS "$c/constant/turbulenceProperties"
fd -entry RAS/kOmegaSSTSASCoeffs -set "{ delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }" \
    "$c/constant/turbulenceProperties"
cases+=("cavityKOmegaSSTSAS rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat")
c="$WORK/cavitySpalartAllmaras"
newCase "$WORK/cavityKOmegaSST" "$c"
fd -entry RAS/RASModel -set SpalartAllmaras "$c/constant/turbulenceProperties"
sed 's/object *nut;/object      nuTilda;/' "$c/0/nut" >"$c/0/nuTilda"
fd -entry internalField -set "uniform 1e-5" "$c/0/nuTilda"
fd -entry boundaryField/movingWall -set "{ type fixedValue; value uniform 0; }" "$c/0/nuTilda"
fd -entry boundaryField/fixedWalls -set "{ type fixedValue; value uniform 0; }" "$c/0/nuTilda"
for w in movingWall fixedWalls; do
    fd -entry "boundaryField/$w" -set "{ type nutUSpaldingWallFunction; value uniform 0; }" "$c/0/nut"
done
fd -entry 'divSchemes/div(phi,nuTilda)' -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
sed -i 's/(U|h|R|k|epsilon|omega)/(U|h|R|k|epsilon|omega|nuTilda)/g' "$c/system/fvSolution"
cases+=("cavitySpalartAllmaras rhoPimpleFoam 0.1 U p T rho phi nuTilda nut alphat")

# compressible::alphatJayatillekeWallFunction: the k-omega SST cavity with
# a 30 m/s lid (wall y+ 4..15), side walls at 350 K and the lid at 250 K,
# so that heat flows through walls on both sides of the thermal sublayer
# edge; nutkWallFunction on the side walls, nutUSpaldingWallFunction on
# the lid (y+ from its iterated u_tau).
c="$WORK/cavityJayatilleke"
newCase "$WORK/cavityKOmegaSST" "$c"
fd -entry boundaryField/movingWall/value -set 'uniform (30 0 0)' "$c/0/U"
fd -entry boundaryField/fixedWalls -set '{ type fixedValue; value uniform 350; }' "$c/0/T"
fd -entry boundaryField/movingWall -set '{ type fixedValue; value uniform 250; }' "$c/0/T"
fd -entry boundaryField/movingWall -set '{ type nutUSpaldingWallFunction; value uniform 0; }' "$c/0/nut"
for w in movingWall fixedWalls; do
    fd -entry "boundaryField/$w" -set '{ type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0; }' \
        "$c/0/alphat"
done
fd -entry deltaT -set 0.0001 "$c/system/controlDict"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 0.02 "$c/system/controlDict"
cases+=("cavityJayatilleke rhoPimpleFoam 0.02 U p T rho phi k omega nut alphat")

# Crank-Nicolson time derivatives (CrankNicolson 0.9 for every term) on
# the k-omega SST cavity, and CrankNicolson 0.7 on the internal-energy
# cavity with three outer correctors and the consistent corrector.
c="$WORK/cavityCrankNicolson"
newCase "$WORK/cavityKOmegaSST" "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.9" "$c/system/fvSchemes"
cases+=("cavityCrankNicolson rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat")
c="$WORK/cavityECrankNicolson"
newCase "$WORK/cavityE" "$c"
fd -entry ddtSchemes/default -set "CrankNicolson 0.7" "$c/system/fvSchemes"
cases+=("cavityECrankNicolson rhoPimpleFoam 0.05 U p T rho phi")

# Local time stepping (ddt localEuler, rDeltaT from maxCo with smoothing and
# damping): the angledDuctLTS tutorial (k-epsilon, explicit porosity), 20
# iterations, with its fluxCorrectedVelocity outlet replaced by inletOutlet
# (its stored value, which OpenFOAM keeps until the first update, set to the
# value VelaCFD starts from), and a transonic variant with rDeltaT damping
# and maxDeltaT active.
c="$WORK/ductLTS"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/angledDuctLTS" "$c"
m4 "$c/system/blockMeshDict.m4" > "$c/system/blockMeshDict"
fd -entry boundaryField/outlet -set '{ type inletOutlet; inletValue uniform (0 0 0); value uniform (47.8 0 0); }' "$c/0/U"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
tight "$c" p pFinal '"(rho|U|h|k|epsilon|omega)"' '"(rho|U|h|k|epsilon|omega)Final"'
for k in '"(rho|U|h|k|epsilon|omega)"' '"(rho|U|h|k|epsilon|omega)Final"'; do
    fd -entry "solvers/$k/solver" -set PBiCGStab "$c/system/fvSolution"
    fd -entry "solvers/$k/preconditioner" -set DILU "$c/system/fvSolution"
    fd -entry "solvers/$k/smoother" -remove "$c/system/fvSolution" || true
done
cases+=("ductLTS rhoPimpleFoam 20 U p T rho phi k epsilon nut alphat rDeltaT")
c="$WORK/ductLTSTransonic"
newCase "$WORK/ductLTS" "$c"
for k in p pFinal; do
    fd -entry "solvers/$k/solver" -set PBiCGStab "$c/system/fvSolution"
    fd -entry "solvers/$k/preconditioner" -set DILU "$c/system/fvSolution"
done
fd -entry PIMPLE/rDeltaTDampingCoeff -set 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -set 5e-05 "$c/system/fvSolution"
fd -entry PIMPLE/transonic -add yes "$c/system/fvSolution"
cases+=("ductLTSTransonic rhoPimpleFoam 20 U p T rho phi k epsilon nut alphat rDeltaT")
# The tutorial's own fluxCorrectedVelocity outlet: with a mass flux the
# normal component is phi/(rho |Sf|) (OpenFOAM v1912 divides by the patch
# density).
c="$WORK/ductLTSFluxCorrected"
newCase "$WORK/ductLTS" "$c"
fd -entry boundaryField/outlet -set '{ type fluxCorrectedVelocity; value uniform (0 0 0); inletValue uniform (0 0 0); }' "$c/0/U"
cases+=("ductLTSFluxCorrected rhoPimpleFoam 20 U p T rho phi k epsilon nut alphat rDeltaT")
# Local time stepping across a cyclicAMI: the laminar cavity in two blocks
# with different cell sizes (12x20 and 9x17 cells) joined by a
# non-conformal cyclicAMI pair; rDeltaT smoothing crosses it (v1912's
# FaceCellWave AMI transfer).
c="$WORK/cavityAMILTS"
newCase "$WORK/cavity" "$c"
cat > "$c/system/blockMeshDict" <<'DICT'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.1;
vertices ( (0 0 0) (0.5 0 0) (0.5 1 0) (0 1 0) (0 0 0.1) (0.5 0 0.1) (0.5 1 0.1) (0 1 0.1)
           (0.5 0 0) (1 0 0) (1 1 0) (0.5 1 0) (0.5 0 0.1) (1 0 0.1) (1 1 0.1) (0.5 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (12 20 1) simpleGrading (1 1 1)
         hex (8 9 10 11 12 13 14 15) (9 17 1) simpleGrading (1 1 1) );
edges ();
boundary
(
    movingWall { type wall; faces ((3 7 6 2) (11 15 14 10)); }
    fixedWalls { type wall; faces ((0 4 7 3) (9 10 14 13) (0 1 5 4) (8 12 13 9)); }
    amiA { type cyclicAMI; neighbourPatch amiB; transform noOrdering; faces ((1 2 6 5)); }
    amiB { type cyclicAMI; neighbourPatch amiA; transform noOrdering; faces ((8 11 15 12)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7) (8 11 10 9) (12 13 14 15)); }
);
DICT
for f in U p T; do
    for a in amiA amiB; do fd -entry "boundaryField/$a" -add "{ type cyclicAMI; }" "$c/0/$f"; done
done
fd -entry ddtSchemes/default -set localEuler "$c/system/fvSchemes"
fd -entry PIMPLE/maxCo -add 0.5 "$c/system/fvSolution"
fd -entry PIMPLE/maxDeltaT -add 0.1 "$c/system/fvSolution"
fd -entry PIMPLE/rDeltaTSmoothingCoeff -add 0.05 "$c/system/fvSolution"
fd -entry deltaT -set 1 "$c/system/controlDict"
fd -entry endTime -set 20 "$c/system/controlDict"
fd -entry writeInterval -set 20 "$c/system/controlDict"
cases+=("cavityAMILTS rhoPimpleFoam 20 U p T rho phi rDeltaT")

# The same local time stepping through cyclicACMI (oscillatingInletACMI2D
# mesh, made static) and rotational cyclicPeriodicAMI patches
# (oscillatingInletPeriodicAMI2D mesh moved to t = 0.1, then static), as a
# laminar air channel. The smoothing waves do not cross AMI faces at the
# start (v1912 cyclicAMI coupled() is false), uncovered ACMI faces never
# receive a value. U and h are linear: limitedLinear on the nearly uniform
# h of this flow flips on round-off gradients.
rhoAmiMesh() {  # tutorial; run in the case (meshing step)
    local c=$PWD
    blockMesh || return 1
    if [ -f system/createBafflesDict ]; then
        rm -rf "${c:?}/0"
        topoSet -constant && createBaffles -overwrite && cp -r 0.orig 0 || return 1
    fi
    if [ "$1" = oscillatingInletPeriodicAMI2D ]; then
        fd -entry endTime -set 0.1 system/controlDict
        fd -entry writeInterval -set 0.1 system/controlDict
        LD_PRELOAD="$PRELOAD" moveDynamicMesh || return 1
        cp 0.1/polyMesh/points constant/polyMesh/points
        rm -rf "${c:?}"/0.[0-9]*
    fi
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }\ndynamicFvMesh staticFvMesh;\n' \
        > constant/dynamicMeshDict
    python3 "$HERE/rho_channel_variant.py" . "$WORK/cavityAMILTS" || return 1
    fd -entry 'divSchemes/div(phi,U)' -set "Gauss linear" system/fvSchemes
    fd -entry 'divSchemes/div(phi,h)' -set "Gauss linear" system/fvSchemes
    for k in '"(U|h|R|k|epsilon|omega)"' '"(U|h|R|k|epsilon|omega)Final"'; do
        fd -entry "solvers/$k/solver" -set PBiCGStab system/fvSolution
        fd -entry "solvers/$k/preconditioner" -set DILU system/fvSolution
        fd -entry "solvers/$k/smoother" -remove system/fvSolution || true
    done
    fd -entry application -set rhoPimpleFoam system/controlDict
    fd -entry startFrom -set startTime system/controlDict
    fd -entry startTime -set 0 system/controlDict
    fd -entry deltaT -set 1 system/controlDict
    fd -entry endTime -set 20 system/controlDict
    fd -entry writeControl -set timeStep system/controlDict
    fd -entry writeInterval -set 20 system/controlDict
    fd -entry adjustTimeStep -set no system/controlDict
    fd -entry writePrecision -set 12 system/controlDict
    fd -entry functions -remove system/controlDict || true
}
rhoAmiChannel() {  # name tutorial
    newCase "$TUT/incompressible/pimpleFoam/RAS/$2" "$WORK/$1"
    meshCmd[$1]="rhoAmiMesh $2"
    cases+=("$1 rhoPimpleFoam 20 U p T rho phi rDeltaT")
}
rhoAmiChannel channelACMILTS oscillatingInletACMI2D
rhoAmiChannel channelPeriodicAMILTS oscillatingInletPeriodicAMI2D

# outletMachNumberPressure on the compressible T-junction (k-epsilon,
# uniformTotalPressure inlet, adjustable time step): outlet2 choked at
# M = 0.05 with relax 0.1, outlet1 from the nozzle relation with
# A1/(c1 |outlet1|) = 1 (A1 = 4e-4 m2, c1 = 1) and pBack 0.99e5 Pa (about
# M = 0.12). The condition reads the old-time boundary p and U. The inlet T
# is a fixed 293 K (the tutorial's outletMappedUniformInletHeatAddition is
# gated elsewhere). linearUpwind for U and upwind for k, epsilon and h
# (limited schemes follow round-off on the uniform start), every equation
# to 1e-13, and v1912 fvOptions read "active", not the tutorial's "enabled".
c="$WORK/TJunctionMachNumber"
newCase "$TUT/compressible/rhoPimpleFoam/RAS/TJunction" "$c"
sed -i '/^functions/,/^}/d' "$c/system/controlDict"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
fd -entry writePrecision -set 12 "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,U)' -set 'Gauss linearUpwind grad(U)' "$c/system/fvSchemes"
for f in k epsilon h; do fd -entry "divSchemes/div(phi,$f)" -set "Gauss upwind" "$c/system/fvSchemes"; done
fd -entry viscousDissipation/enabled -remove "$c/constant/fvOptions"
fd -entry solvers -set '{ "p|pFinal" { solver GAMG; smoother GaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; } "(rho|U|k|epsilon|h)(|Final)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; } }' "$c/system/fvSolution"
fd -entry boundaryField/inlet -set '{ type fixedValue; value uniform 293; }' "$c/0/T"
fd -entry boundaryField/outlet1 -set '{ type outletMachNumberPressure; pBack 99000; choked false; A1 4e-4; c1 1; value uniform 100000; }' "$c/0/p"
fd -entry boundaryField/outlet2 -set '{ type outletMachNumberPressure; pBack 101325; choked true; M 0.05; relax 0.1; value uniform 100000; }' "$c/0/p"
cases+=("TJunctionMachNumber rhoPimpleFoam 0.05 U p T rho phi k epsilon nut alphat")
tolerance[TJunctionMachNumber]=1e-8

# Reynolds-stress models on the cavity: LRR (with wall reflection) and SSG
# from R = 2/3 k I of the tutorial's k (kqRWallFunction walls). They bring their own rho-weighted momentum
# stress (div((rho*R)), OpenFOAM's divDevRhoReff).
rStart() {  # case wall-type
    printf 'FoamFile { version 2.0; format ascii; class volSymmTensorField; object R; }\n' > "$1/0/R"
    printf 'dimensions [0 2 -2 0 0 0 0];\ninternalField uniform (0.00216666666667 0 0 0.00216666666667 0 0.00216666666667);\n' >> "$1/0/R"
    printf 'boundaryField { ".*Wall.*" { type %s; value uniform (0 0 0 0 0 0); } frontAndBack { type empty; } }\n' "$2" >> "$1/0/R"
    fd -entry "divSchemes/div(((rho*(thermo:mu|rho))*dev2(T(grad(U)))))" -add "Gauss linear" "$1/system/fvSchemes"
}
for m in LRR SSG; do
    c="$WORK/cavity$m"
    newCase "$WORK/cavityKOmegaSST" "$c"
    rm -f "$c/0/omega"
    fd -entry RAS/RASModel -set "$m" "$c/constant/turbulenceProperties"
    fd -entry wallDist -add "{ method meshWave; }" "$c/system/fvSchemes"
    rStart "$c" kqRWallFunction
    cases+=("cavity$m rhoPimpleFoam 0.1 U p T rho phi R epsilon nut alphat")
done

# LES and DES models on the cavity (cube-root-volume delta).
lesCase() {  # source-case name model
    c="$WORK/$2"
    newCase "$WORK/$1" "$c"
    fd -entry simulationType -set LES "$c/constant/turbulenceProperties"
    fd -entry RAS -remove "$c/constant/turbulenceProperties"
    fd -entry LES -set "{ LESModel $3; turbulence on; printCoeffs on; delta cubeRootVol; cubeRootVolCoeffs { deltaCoeff 1; } }" \
        "$c/constant/turbulenceProperties"
    if [[ $3 == *IDDES ]]; then  # IDDESDelta needs the wall-normal directions
        fd -entry LES/delta -set IDDESDelta "$c/constant/turbulenceProperties"
        fd -entry LES/IDDESDeltaCoeffs -add "{ Cw 0.15; }" "$c/constant/turbulenceProperties"
        fd -entry wallDist/nRequired -add yes "$c/system/fvSchemes"
    fi
}
for m in Smagorinsky WALE kEqn; do
    lesCase cavityKOmegaSST "cavity$m" "$m"
    rm -f "$c/0/omega"
    [ "$m" = kEqn ] && f="k nut alphat" || f="nut alphat"
    cases+=("cavity$m rhoPimpleFoam 0.1 U p T rho phi $f")
done
# Dynamic LES models (simple test filter): dynamicKEqn, and dynamicLagrangian
# with flm and fmm starting uniform.
lesCase cavityKOmegaSST cavitydynamicKEqn dynamicKEqn
rm -f "$c/0/omega"
fd -entry LES/dynamicKEqnCoeffs -add "{ filter simple; }" "$c/constant/turbulenceProperties"
cases+=("cavitydynamicKEqn rhoPimpleFoam 0.1 U p T rho phi k nut alphat")
lesCase cavityKOmegaSST cavitydynamicLagrangian dynamicLagrangian
rm -f "$c/0/omega" "$c/0/k"
fd -entry LES/dynamicLagrangianCoeffs -add "{ filter simple; theta 1.5; }" "$c/constant/turbulenceProperties"
for f in flm:1e-6 fmm:1e-4; do
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\n' "${f%%:*}" > "$c/0/${f%%:*}"
    printf 'dimensions [0 4 -4 0 0 0 0];\ninternalField uniform %s;\n' "${f##*:}" >> "$c/0/${f%%:*}"
    printf 'boundaryField { ".*" { type zeroGradient; } frontAndBack { type empty; } }\n' >> "$c/0/${f%%:*}"
    fd -entry "divSchemes/div(phi,${f%%:*})" -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
done
fd -entry 'solvers/"(flm|fmm).*"' -add "{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }" \
    "$c/system/fvSolution"
cases+=("cavitydynamicLagrangian rhoPimpleFoam 0.1 U p T rho phi nut alphat flm fmm")
for m in kOmegaSSTDES kOmegaSSTDDES kOmegaSSTIDDES; do
    lesCase cavityKOmegaSST "cavity$m" "$m"
    cases+=("cavity$m rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat")
done
for m in SpalartAllmarasDES SpalartAllmarasDDES SpalartAllmarasIDDES; do
    lesCase cavitySpalartAllmaras "cavity$m" "$m"
    cases+=("cavity$m rhoPimpleFoam 0.1 U p T rho phi nuTilda nut alphat")
done

# Moving meshes (rhoPimpleFoam with a dynamicMotionSolverFvMesh). The
# cavities are re-meshed with one patch per wall; the right wall moves out
# (displacementLaplacian, 10% of the width in 0.1 s), the lid and bottom
# slide (slip), so the closed gas expands; the walls take the mesh
# velocity (movingWallVelocity). Fields also compared: the mesh flux and
# the face momentum rhoUf.
stretched() {  # src dst
    newCase "$1" "$2"
    cat > "$2/system/blockMeshDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
convertToMeters 0.1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));
boundary (
    movingWall { type wall; faces ((3 7 6 2)); }
    leftWall { type wall; faces ((0 4 7 3)); }
    rightWall { type wall; faces ((2 6 5 1)); }
    bottomWall { type wall; faces ((1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
B
    sed -i 's/^\(\s*\)fixedWalls/\1"(left|right|bottom)Wall"/' "$2"/0/*
    fd -entry 'boundaryField/"(left|right|bottom)Wall"' -set '{ type movingWallVelocity; value uniform (0 0 0); }' "$2/0/U"
    cat > "$2/0/pointDisplacement" <<'B'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    leftWall { type fixedValue; value uniform (0 0 0); }
    rightWall { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (1 (0.1 0 0))); value uniform (0 0 0); }
    movingWall { type slip; }
    bottomWall { type slip; }
    frontAndBack { type empty; }
}
B
    cat > "$2/constant/dynamicMeshDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
motionSolver displacementLaplacian;
displacementLaplacianCoeffs { diffusivity uniform; }
B
    fd -entry 'solvers/"cellDisplacement.*"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
        "$2/system/fvSolution"
    fd -entry 'solvers/"pcorr.*"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
        "$2/system/fvSolution"
    fd -entry 'divSchemes/div(meshPhi,p)' -add 'Gauss linear' "$2/system/fvSchemes"
}
c="$WORK/cavityStretched"
stretched "$WORK/cavity" "$c"
cases+=("cavityStretched rhoPimpleFoam 0.1 U p T rho phi meshPhi rhoUf cellDisplacement")
# Internal energy (div(phiv,p) of the absolute flux), three outer
# correctors, SIMPLEC; then the same moving at every outer corrector.
c="$WORK/cavityEStretched"
stretched "$WORK/cavityE" "$c"
cases+=("cavityEStretched rhoPimpleFoam 0.05 U p T rho phi meshPhi rhoUf cellDisplacement")
c="$WORK/cavityEStretchedOuter"
newCase "$WORK/cavityEStretched" "$c"
fd -entry PIMPLE/moveMeshOuterCorrectors -add yes "$c/system/fvSolution"
# Moving at every outer corrector amplifies round-off: a 1e-10 relative
# change of mu alone moves phi by ~1e-6 of its largest value at t = 0.05.
tolerance[cavityEStretchedOuter]=1e-5
cases+=("cavityEStretchedOuter rhoPimpleFoam 0.05 U p T rho phi meshPhi rhoUf cellDisplacement")
# Without correctPhi (phi is not re-made from rhoUf after the move).
c="$WORK/cavityStretchedNoCorrectPhi"
newCase "$WORK/cavityStretched" "$c"
fd -entry PIMPLE/correctPhi -add no "$c/system/fvSolution"
cases+=("cavityStretchedNoCorrectPhi rhoPimpleFoam 0.1 U p T rho phi meshPhi rhoUf cellDisplacement")
# correctPhi's last non-orthogonal pass solves with pcorrFinal (CorrectPhi:
# pcorr.select(finalNonOrthogonalIter())): a loose pcorr next to the tight
# "pcorr.*" (which pcorrFinal matches) must not change the result.
c="$WORK/cavityStretchedPcorrFinal"
newCase "$WORK/cavityStretched" "$c"
fd -entry solvers/pcorr -add '{ solver PCG; preconditioner DIC; tolerance 1e-3; relTol 0.5; }' "$c/system/fvSolution"
cases+=("cavityStretchedPcorrFinal rhoPimpleFoam 0.1 U p T rho phi meshPhi rhoUf cellDisplacement")
# Crank-Nicolson (ocCoeff 0.9) on the deforming mesh: every ddt term, the
# mesh flux (fvc::meshPhi, advanced at each use), the movingWallVelocity
# walls and the face-momentum flux correction; in enthalpy and in internal
# energy.
for n in cavityStretched cavityEStretched; do
    c="$WORK/${n}CN"
    newCase "$WORK/$n" "$c"
    fd -entry ddtSchemes/default -set 'CrankNicolson 0.9' "$c/system/fvSchemes"
    # An accelerating wall (a constant mesh flux is its own average).
    fd -entry boundaryField/rightWall/uniformValue \
        -set 'table ((0 (0 0 0)) (0.02 (0.0005 0 0)) (0.04 (0.002 0 0)) (0.06 (0.0045 0 0)) (0.08 (0.008 0 0)) (0.1 (0.0125 0 0)))' \
        "$c/0/pointDisplacement"
done
cases+=("cavityStretchedCN rhoPimpleFoam 0.1 U p T rho phi meshPhi rhoUf cellDisplacement")
cases+=("cavityEStretchedCN rhoPimpleFoam 0.05 U p T rho phi meshPhi rhoUf cellDisplacement")
# cavityStretchedMRF: the stretched cavity with an MRF zone (20 rad/s)
# over its middle cells.
c="$WORK/cavityStretchedMRF"
newCase "$WORK/cavityStretched" "$c"
cat > "$c/system/topoSetDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions (
 { name rotor; type cellSet; action new; source boxToCell; sourceInfo { box (0.3 0.3 -1) (0.7 0.7 1); } }
 { name rotor; type cellZoneSet; action new; source setToCellZone; sourceInfo { set rotor; } }
);
B
cat > "$c/constant/MRFProperties" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object MRFProperties; }
MRF1 { cellZone rotor; active yes; nonRotatingPatches (); origin (0.5 0.5 0); axis (0 0 1); omega 20; }
B
meshCmd[cavityStretchedMRF]="blockMesh && topoSet"
cases+=("cavityStretchedMRF rhoPimpleFoam 0.1 U p T rho phi meshPhi rhoUf cellDisplacement")
# k-omega SST (wall distance recomputed after each move).
# The turbulence fields start uniform: on the deforming cells their
# gradients are round-off (not zero), whose sign switches a TVD limiter
# between upwind and linear, differently in each code. Upwind convection.
c="$WORK/cavityKOmegaSSTStretched"
stretched "$WORK/cavityKOmegaSST" "$c"
fd -entry 'divSchemes/div(phi,k)' -set 'Gauss upwind' "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,omega)' -set 'Gauss upwind' "$c/system/fvSchemes"
cases+=("cavityKOmegaSSTStretched rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat meshPhi rhoUf")
# The same with Crank-Nicolson and the accelerating wall (the model's divU
# takes the off-centred mesh flux).
c="$WORK/cavityKOmegaSSTStretchedCN"
newCase "$WORK/cavityKOmegaSSTStretched" "$c"
fd -entry ddtSchemes/default -set 'CrankNicolson 0.9' "$c/system/fvSchemes"
fd -entry boundaryField/rightWall/uniformValue \
    -set 'table ((0 (0 0 0)) (0.02 (0.0005 0 0)) (0.04 (0.002 0 0)) (0.06 (0.0045 0 0)) (0.08 (0.008 0 0)) (0.1 (0.0125 0 0)))' \
    "$c/0/pointDisplacement"
cases+=("cavityKOmegaSSTStretchedCN rhoPimpleFoam 0.1 U p T rho phi k omega nut alphat meshPhi rhoUf")
# Solid-body rotation of the whole cavity about its centre.
c="$WORK/cavityRotating"
stretched "$WORK/cavity" "$c"
rm "$c/0/pointDisplacement"
cat > "$c/constant/dynamicMeshDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
solidBodyMotionFunction rotatingMotion;
origin (0.05 0.05 0);
axis (0 0 1);
omega 2;
B
fd -entry 'solvers/"cellDisplacement.*"' -remove "$c/system/fvSolution"
# The rotating cavity's enthalpy matrix (limitedLinear, little diffusion)
# is far from diagonally dominant: OpenFOAM's sequential symGaussSeidel
# still converges, VelaCFD's multicolour one does not. Both use PBiCGStab.
fd -entry 'solvers/"(U|h|R|k|epsilon|omega)(|Final)"' -add \
    '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
cases+=("cavityRotating rhoPimpleFoam 0.1 U p T rho phi meshPhi rhoUf")

# Fast walls (10 m/s). The cavity's right wall recedes at 10 m/s (dt
# 2.5e-5, correctPhi). The enthalpy is uniform to round-off after the first
# step (dpdt starts at zero), so a TVD scheme on h picks its limiter by
# round-off differently in the two codes: h is convected linearly here.
c="$WORK/cavityFastWall"
newCase "$WORK/cavityStretched" "$c"
fd -entry 'boundaryField/rightWall/uniformValue' -set 'table ((0 (0 0 0)) (0.002 (0.02 0 0)))' "$c/0/pointDisplacement"
fd -entry deltaT -set 2.5e-5 "$c/system/controlDict"
fd -entry endTime -set 1e-4 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 4 "$c/system/controlDict"
fd -entry 'divSchemes/div(phi,h)' -set 'Gauss linear' "$c/system/fvSchemes"
tolerance[cavityFastWall]=1e-9
cases+=("cavityFastWall rhoPimpleFoam 0.0001 U p T rho phi meshPhi rhoUf dpdt")
# A 70 x 35 mm box of 1 mm cells, symmetry planes on three sides, the
# fourth a wall receding at 10 m/s; two outer correctors with one pressure
# corrector each, upwind convection (dt 5e-6, 60 steps).
c="$WORK/boxFastWall"
newCase "$WORK/cavity" "$c"
cat > "$c/system/blockMeshDict" <<'B'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.001;
vertices ((0 0 0) (0 35 0) (70 0 0) (70 35 0) (0 0 1) (0 35 1) (70 0 1) (70 35 1));
blocks (hex (0 2 3 1 4 6 7 5) (70 35 1) simpleGrading (1 1 1));
boundary (
    left { type symmetryPlane; faces ((0 4 5 1)); }
    right { type wall; faces ((2 3 7 6)); }
    top { type symmetryPlane; faces ((1 5 7 3)); }
    bottom { type symmetryPlane; faces ((0 2 6 4)); }
    frontAndBack { type empty; faces ((0 1 3 2) (4 6 7 5)); }
);
B
for f in U p T; do
    fd -entry boundaryField -set '{ "(left|top|bottom)" { type symmetryPlane; } right { type zeroGradient; } frontAndBack { type empty; } }' "$c/0/$f"
done
fd -entry boundaryField/right -set '{ type movingWallVelocity; value uniform (0 0 0); }' "$c/0/U"
cat > "$c/0/pointDisplacement" <<'B'
FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    "(left|top|bottom)" { type symmetryPlane; }
    right { type uniformFixedValue; uniformValue table ((0 (0 0 0)) (0.001 (0.01 0 0))); value uniform (0 0 0); }
    frontAndBack { type empty; }
}
B
cp "$WORK/cavityStretched/constant/dynamicMeshDict" "$c/constant/"
fd -entry 'solvers/"cellDisplacement.*"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
fd -entry 'solvers/"pcorr.*"' -add '{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
fd -entry 'divSchemes/div(meshPhi,p)' -add 'Gauss linear' "$c/system/fvSchemes"
for k in 'div(phi,U)' 'div(phi,K)' 'div(phi,h)'; do fd -entry "divSchemes/$k" -set 'Gauss upwind' "$c/system/fvSchemes"; done
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
fd -entry PIMPLE/nCorrectors -set 1 "$c/system/fvSolution"
fd -entry deltaT -set 5e-6 "$c/system/controlDict"
fd -entry endTime -set 3e-4 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 30 "$c/system/controlDict"
tolerance[boxFastWall]=1e-9
cases+=("boxFastWall rhoPimpleFoam 0.0003 U p T rho phi meshPhi rhoUf dpdt")
# The same with Crank-Nicolson, the wall accelerating (dpdt includes the
# off-centred mesh flux).
c="$WORK/boxFastWallCN"
newCase "$WORK/boxFastWall" "$c"
fd -entry ddtSchemes/default -set 'CrankNicolson 0.9' "$c/system/fvSchemes"
fd -entry boundaryField/right/uniformValue \
    -set 'table ((0 (0 0 0)) (0.0001 (0.0005 0 0)) (0.0002 (0.0015 0 0)) (0.0003 (0.003 0 0)))' "$c/0/pointDisplacement"
tolerance[boxFastWallCN]=1e-8
cases+=("boxFastWallCN rhoPimpleFoam 0.0003 U p T rho phi meshPhi rhoUf dpdt")
# The same restarted from 1.5e-4 (the state written there, dpdt included).
c="$WORK/boxFastWallRestart"
newCase "$WORK/boxFastWall" "$c"
restartFrom[boxFastWallRestart]=0.00015
tolerance[boxFastWallRestart]=1e-9
cases+=("boxFastWallRestart rhoPimpleFoam 0.0003 U p T rho phi meshPhi rhoUf dpdt")

# Adaptive mesh refinement (dynamicRefineFvMesh) on the temperature: the
# laminar cavity in 3-D (12 x 12 x 3, walls front and back) with a hot
# Gaussian blob on a smooth background (amr_initial_T.py) carried by an
# initial 10 m/s flow; cells refine to level 2 above 330 K and unrefine
# below 325 K, so the 20 steps refine at every step and unrefine twice.
# correctPhi (on by default) rebuilds phi from the mapped rhoUf and divrhoU
# after each change. The energy uses linearUpwind: children start with
# their parent's value, and a TVD limiter between such equal values is
# decided by round-off. cavityRefineRhoRestart restarts both codes from
# OpenFOAM's refined mesh at the middle time.
c="$WORK/cavityRefineRho"
newCase "$WORK/cavity" "$c"
sed -i 's/ 0.1)$/ 0.25)/; s/(20 20 1)/(12 12 3)/' "$c/system/blockMeshDict"
sed -i "s/type empty;/type wall;/" "$c/system/blockMeshDict"
fd -entry boundaryField/frontAndBack -set "{ type noSlip; }" "$c/0/U"
fd -entry internalField -set "uniform (10 0 0)" "$c/0/U"
for q in p T; do fd -entry boundaryField/frontAndBack -set "{ type zeroGradient; }" "$c/0/$q"; done
fd -entry 'divSchemes/div(phi,h)' -set "Gauss linearUpwind grad(h)" "$c/system/fvSchemes"
fd -entry 'solvers/"pcorr.*"' -add "{ solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }" "$c/system/fvSolution"
fd -entry PIMPLE/correctPhi -add yes "$c/system/fvSolution"
fd -entry endTime -set 0.0004 "$c/system/controlDict"
fd -entry deltaT -set 2e-05 "$c/system/controlDict"
fd -entry writeControl -set timeStep "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
fd -entry writePrecision -set 16 "$c/system/controlDict"
cat > "$c/constant/dynamicMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicRefineFvMesh;
refineInterval 1; field T; lowerRefineLevel 330; upperRefineLevel 1000; unrefineLevel 325;
nBufferLayers 1; maxRefinement 2; maxCells 200000; correctFluxes ((phi none)); dumpLevel true;
EOF2
meshCmd[cavityRefineRho]="blockMesh && python3 '$HERE/amr_initial_T.py' ."
tolerance[cavityRefineRho]=1e-9
refined[cavityRefineRho]=1
cases+=("cavityRefineRho rhoPimpleFoam 0.0004 U p T rho phi rhoUf dpdt cellLevel")
c="$WORK/cavityRefineRhoRestart"
newCase "$WORK/cavityRefineRho" "$c"
meshCmd[cavityRefineRhoRestart]="blockMesh && python3 '$HERE/amr_initial_T.py' ."
restartFrom[cavityRefineRhoRestart]=0.0002
tolerance[cavityRefineRhoRestart]=1e-9
refined[cavityRefineRhoRestart]=1
cases+=("cavityRefineRhoRestart rhoPimpleFoam 0.0004 U p T rho phi rhoUf dpdt cellLevel")

# The same refinement with the tutorial's k-omega SST model and wall
# functions (also on the front and back walls), and with k-epsilon on a
# larger starting epsilon (the tutorial's lets epsilon collapse, which
# makes nut, and so the run, sensitive to round-off). k, omega and epsilon
# are convected with linearUpwind for the reason given above.
rhoRefineTurb() {  # name model
    local c=$WORK/$1 q e
    newCase "$WORK/cavityRefineRho" "$c"
    cp "$TUT/compressible/rhoPimpleFoam/RAS/cavity/constant/turbulenceProperties" "$c/constant/"
    fd -entry RAS/RASModel -set "$2" "$c/constant/turbulenceProperties"
    for q in k epsilon omega nut alphat; do
        cp "$TUT/compressible/rhoPimpleFoam/RAS/cavity/0/$q" "$c/0/"
        e=$(foamDictionary -entry boundaryField/fixedWalls -value "$c/0/$q")
        fd -entry boundaryField/frontAndBack -set "$e" "$c/0/$q"
    done
    sed -i 's/uniform 0.000765/uniform 0.1/g' "$c/0/epsilon"
    for q in k epsilon omega; do fd -entry "divSchemes/div(phi,$q)" -set "Gauss linearUpwind grad($q)" "$c/system/fvSchemes"; done
    tight "$c" '"(U|h|R|k|epsilon|omega)"' '"(U|h|R|k|epsilon|omega)Final"'
    fd -entry writePrecision -set 16 "$c/system/controlDict"
    meshCmd[$1]="blockMesh && python3 '$HERE/amr_initial_T.py' ."
    tolerance[$1]=1e-9
    refined[$1]=1
    cases+=("$1 rhoPimpleFoam 0.0004 U p T rho phi k nut alphat cellLevel")
}
rhoRefineTurb cavityRefineRho_kOmegaSST kOmegaSST
rhoRefineTurb cavityRefineRho_kEpsilon kEpsilon

# Rigid bodies moved by the flow (sixDoFRigidBodyMotion, rigidBodyMotion)
# in air: the floatingObject tutorial's mesh with a light body, p in Pa
# and the compressible viscous stress on its patch.
bodyCaseRho() {  # name "dynamicMeshDict entries"
    local c=$WORK/$1
    rm -rf "$c" && mkdir -p "$c/constant" "$c/system" "$c/0"
    cp "$TUT/multiphase/interFoam/RAS/floatingObject/system/"{blockMeshDict,topoSetDict} "$c/system/"
    cp "$WORK/cavityStretched/system/"{fvSchemes,fvSolution} "$c/system/"
    cp "$WORK/cavityStretched/constant/"{thermophysicalProperties,turbulenceProperties} "$c/constant/"
    # Uniform starting fields: linear schemes (a TVD limiter on a field
    # uniform to round-off decides by round-off).
    sed -i 's/limitedLinearV 1/linear/; s/limitedLinear 1/linear/g' "$c/system/fvSchemes"
    cat > "$c/system/controlDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application rhoPimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.05; deltaT 0.005;
writeControl timeStep; writeInterval 5; writeFormat ascii; writePrecision 16; timeFormat general; timePrecision 6;
EOF2
    printf 'FoamFile { version 2.0; format ascii; class volVectorField; object U; }\ndimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { stationaryWalls { type noSlip; } atmosphere { type noSlip; } floatingObject { type movingWallVelocity; value uniform (0 0 0); } }\n' \
        > "$c/0/U"
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object p; }\ndimensions [1 -1 -2 0 0 0 0]; internalField uniform 100000;\nboundaryField { ".*" { type zeroGradient; } }\n' \
        > "$c/0/p"
    printf 'FoamFile { version 2.0; format ascii; class volScalarField; object T; }\ndimensions [0 0 0 1 0 0 0]; internalField uniform 300;\nboundaryField { ".*" { type zeroGradient; } }\n' \
        > "$c/0/T"
    printf 'FoamFile { version 2.0; format ascii; class pointVectorField; object pointDisplacement; }\ndimensions [0 1 0 0 0 0 0]; internalField uniform (0 0 0);\nboundaryField { stationaryWalls { type fixedValue; value uniform (0 0 0); } atmosphere { type fixedValue; value uniform (0 0 0); } floatingObject { type calculated; value uniform (0 0 0); } }\n' \
        > "$c/0/pointDisplacement"
    cat > "$c/constant/dynamicMeshDict" <<EOF2
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
$2
EOF2
    meshCmd[$1]="blockMesh && topoSet && subsetMesh -overwrite c0 -patch floatingObject"
    cases+=("$1 rhoPimpleFoam 0.05 U p T rho phi pointDisplacement")
    tolerance[$1]=1e-9
}
bodyCaseRho sixDoFRho "motionSolverLibs (sixDoFRigidBodyMotion);
motionSolver sixDoFRigidBodyMotion;
sixDoFRigidBodyMotionCoeffs
{
    patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
    centreOfMass (0.5 0.45 0.35); mass 0.5; momentOfInertia (0.36 0.425 0.1625);
    velocity (0.1 0 0); angularMomentum (0.01 0.02 0.03); g (0 0 -9.81);
    rho rho; report on;
    solver { type Newmark; } accelerationRelaxation 0.7; accelerationDamping 0.9;
    constraints { fixedLine { sixDoFRigidBodyMotionConstraint line; centreOfRotation (0.5 0.45 0.1); direction (0 0.6 0.8); }
                  fixedAxis { sixDoFRigidBodyMotionConstraint axis; axis (0 0.6 0.8); } }
    restraints { spring { sixDoFRigidBodyMotionRestraint linearSpring; anchor (0.5 0.45 0.9); refAttachmentPt (0.5 0.45 0.6); stiffness 500; damping 3; restLength 0.2; } }
}"
bodyCaseRho rigidBodyRho "motionSolverLibs (rigidBodyMeshMotion);
motionSolver rigidBodyMotion;
rigidBodyMotionCoeffs
{
    report on; rho rho; g (1 -3 -9.81);
    solver { type symplectic; } accelerationRelaxation 0.8;
    restraints { spring { type linearSpring; body floatingObject; anchor (0.6 0.45 0.9); refAttachmentPt (0.05 0 0.5); stiffness 500; damping 3; restLength 0.2; } }
    bodies
    {
        floatingObject
        {
            type rigidBody; mass 0.5; centreOfMass (0.02 -0.01 0.25); inertia (0.36 0.01 -0.02 0.425 0.015 0.1625); parent root;
            transform (0.936 0.352 0 -0.352 0.936 0 0 0 1) (0.5 0.45 0.1);
            joint { type composite; joints ( { type Pa; axis (0.6 0 0.8); } { type Ra; axis (0 0.8 0.6); } { type Rz; } ); }
            patches (floatingObject); innerDistance 0.05; outerDistance 0.35;
        }
    }
}"

# aerofoilNACA0012, the rhoSimpleFoam and rhoPimpleFoam tutorials: a NACA
# 0012 aerofoil at Mach 0.72 (kOmegaSST, Sutherland transport, the
# limitTemperature fvOption, freestream far field) on the tutorials' own
# extruded mesh (blockMesh, transformPoints, extrudeMesh): 20 SIMPLE
# iterations and 10 time steps. Their Gauss-Seidel smoothed solves are
# PBiCGStab here (VelaCFD's Gauss-Seidel is multicoloured).
aerofoil() {  # name solver tutorial end-time
    local c="$WORK/$1" k
    newCase "$TUT/compressible/$3" "$c"
    fd -entry functions -remove "$c/system/controlDict" || true
    fd -entry endTime -set "$4" "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set "$5" "$c/system/controlDict"
    for k in "${@:6}"; do
        fd -entry "solvers/$k/solver" -set PBiCGStab "$c/system/fvSolution"
        fd -entry "solvers/$k/preconditioner" -set DILU "$c/system/fvSolution"
        fd -entry "solvers/$k/smoother" -remove "$c/system/fvSolution" || true
    done
    tight "$c" p "${@:6}"
    meshCmd[$1]="blockMesh && transformPoints -scale '(1 0 1)' && extrudeMesh"
    cases+=("$1 $2 $4 U p T phi k omega nut alphat")
}
aerofoil aerofoilSimple rhoSimpleFoam rhoSimpleFoam/aerofoilNACA0012 20 20 '"(U|k|omega|e)"'
aerofoil aerofoilPimple rhoPimpleFoam rhoPimpleFoam/RAS/aerofoilNACA0012 0.0002 10 \
    '"(rho|U|k|omega|e)"' '"(rho|U|k|omega|e)Final"'
tight "$WORK/aerofoilPimple" pFinal

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name ofSolver t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    # VELA_SKIP_CASES=<regex>: skip the matching cases (CI runs them on
    # another runner with VELA_CASES set to the same regex).
    if [ -n "${VELA_SKIP_CASES:-}" ] && [[ $name =~ $VELA_SKIP_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && eval "${meshCmd[$name]:-blockMesh}" > log.blockMesh 2>&1) || { echo "$name: meshing failed"; exit 1; }
    if [ -n "${restartFrom[$name]:-}" ]; then
        # OpenFOAM runs to the restart time; both codes continue from there.
        fd -entry endTime -set "${restartFrom[$name]}" "$c/system/controlDict"
        (cd "$c" && $ofSolver > log.start 2>&1) || { echo "$name: start run failed"; tail "$c/log.start"; exit 1; }
        rm -rf "$c/0"
        fd -entry endTime -set "$t" "$c/system/controlDict"
        fd -entry startFrom -set latestTime "$c/system/controlDict"
    fi
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && LD_PRELOAD="$PRELOAD" $ofSolver > log.$ofSolver 2>&1) || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($ofSolver)" "$v/log.vela" || { echo "$name: vela did not run $ofSolver"; fail=1; }
    echo "== $name (vela as $ofSolver, t = $t)"
    tol=${tolerance[$name]:-1e-6}
    compare() {  # vela-case: compare with OpenFOAM's results at t
        if [ -n "${refined[$name]:-}" ]; then
            python3 "$HERE/../solvers/compare_refined.py" "$1" "$t" "$c" "$t" "$tol" $fields
        else
            python3 "$COMPARE" "$1/$t" "$c/$t" "$tol" $fields
        fi
    }
    compare "$v" || fail=1
    if [ -f "$c/$t/uniform/sixDoFRigidBodyMotionState" ] || [ -f "$c/$t/uniform/rigidBodyMotionState" ]; then
        python3 "$HERE/../solvers/compare_body_state.py" "$v/$t" "$c/$t" "$tol" || fail=1
    fi
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$ofSolver" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    if [ -n "${controlCmd[$name]:-}" ]; then
        (cd "${v}_control" && eval "${controlCmd[$name]}")
        echo "  control: ${controlCmd[$name]}"
    else
        python3 "$HERE/perturb_mu.py" "${v}_control" 1.001
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if compare "${v}_control" > "${v}_control/compare.txt"; then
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
# output); one ULP in As gives different bytes.
d="$WORK/sineWave_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k" && cp -r "$WORK/sineWave_vela" "$d$k"
    rm -rf "$d$k"/[1-9]* "$d$k"/0.[0-9]* "$d$k"/log.*
    fd -entry writeFormat -set binary "$d$k/system/controlDict"
done
python3 "$HERE/perturb_mu.py" "${d}ulp" ulp
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (sineWave, binary output)"
if [ "$dfail" -ne 0 ]; then
    fail=1
elif diff -r "${d}1/0.0002" "${d}2/0.0002" > /dev/null; then
    echo "  repeated run: identical bytes"
else
    echo "  repeated run: DIFFERENT bytes"; fail=1
fi
if diff -r -q "${d}1/0.0002" "${d}ulp/0.0002" > /dev/null; then
    echo "  1-ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
else
    echo "  1-ULP control: different bytes (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all compressible validation gates passed"
