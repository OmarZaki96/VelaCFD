#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's chemistry (chemistryModel) against stored
# OpenFOAM 13 results. OpenFOAM 13 integrates the mass fractions, the
# temperature and the pressure of each cell with an analytic jacobian, and
# evaluates the rates at the temperature clipped to each reaction's
# [Tlow, Thigh]; v1912 integrates concentrations.
# The case: a 2-D box, 30 x 10 cells, hydrogen and nitrogen entering from the
# left and air from the right into a hot premixed hydrogen-air mixture that
# ignites. The mechanism (data/foundationChemistry13/reactions) is the
# hydrogen and carbon monoxide part of GRI-Mech 3.0 with one reaction made
# irreversible, a reaction-level Thigh that clips, and two added rates
# (an SRI fall-off and a Troe chemically activated reaction), so it holds
# every rate form of the tutorials: Arrhenius, third-body, Lindemann and Troe
# fall-off, SRI, chemically activated, reversible and irreversible.
# Runs:
#   EulerImplicit: jacobian exact, 3 steps, to 1e-9. EulerImplicit's step is
#     set by the fastest-consumed specie, often one at 1e-16, so round-off of
#     such species changes the step after a few steps (Vela against itself
#     with the temperature perturbed by 1e-14 differs by 1e-7 after 5 steps).
#   seulex: solver ode, 20 steps, to 1e-4. Round-off flips seulex's order
#     and step choices after about 8 steps, which moves the radicals by
#     about the ODE tolerance (1e-5 here; again the same against a
#     perturbed Vela run). The rates and the jacobian are the ones the
#     EulerImplicit run checks to round-off.
#   dac, tdac: the seulex run with DAC mechanism reduction, and with DAC and
#     the ISAT table (whose decisions foundation_isat_validation.sh checks
#     cell by cell).
#   edc: EDC v2005 over k-epsilon, EulerImplicit, 3 steps, to 1e-9: kappa from
#     nu = mu/rho of the thermo, the chemistry over tauStar from the old time.
#   edcouter: the edc run with EDC v2016 (whose limits are the coefficients
#     Ctau and Cgamma in OpenFOAM 13, fixed numbers in v1912 to v2606), its
#     coefficients written without EDCCoeffs, 3 outer correctors (each
#     integrates the chemistry again from the old T and Y) and the internal
#     energy (species diffusivity kappa/Cp, div(phi,(p|rho)) with the
#     species' scheme, Cp/Cv of the last thermo correction), to 1e-9.
#   radiation: the EulerImplicit run with P1 radiation from OpenFOAM 13's
#     radiation fvModel, 3 steps, to 1e-9 (G compared too).
#   greymean14: the of14 run with P1 radiation and the gas absorption of
#     OpenFOAM 14's greyMean, which ignores EhrrCoeff, to 1e-6 (reading
#     EhrrCoeff moves G by 1e-4).
#   greymeanreaction14: that run with OpenFOAM 14's greyMeanReaction
#     (OpenFOAM 13's greyMeanCombustion: greyMean plus EhrrCoeff times the
#     reaction's heat release in the emission), EhrrCoeff 1, to 1e-6.
#   dachalf: the dac run with only the left half of the box hot at the
#     start. On 2 processors too (vela decomposePar, method simple (2 1 1);
#     mpirun, MPIRUN overrides the launcher), against the serial reference,
#     to the ODE tolerance: a specie the reduction makes active on one
#     processor is active on both, as over the whole mesh in the serial run
#     (each processor's own set left them solving different species
#     equations, and the run hung). Skipped without mpirun or an MPI build.
#   of14: the seulex run as an OpenFOAM 14 case (banner Version 14,
#     chemistryProperties without chemistryType and with an `ode`
#     dictionary, reactionProperties for combustionProperties), 3 steps,
#     against stored OpenFOAM 14 results, to 1e-4. OpenFOAM 14 integrates
#     the chemistry as 13's chemistryModel with the ode solver. seulex at
#     absTol 1e-16, relTol 1e-10: at the seulex run's tolerances OpenFOAM 14
#     and 13 themselves differ by 1e-3 in OH after 3 steps (14 changed seulex's
#     step tests, see of14seulex); converged, Vela and OpenFOAM 14 agree to 4e-7.
#   of14seulex: the of14 run at the seulex run's tolerances (absTol 1e-12,
#     relTol 1e-6), to 1e-9. OpenFOAM 14's seulex tests convergence against
#     max(1, |dy|) and keeps max(4 err, 1) for the next order, as in the
#     original paper (OpenFOAM 13: min(1, |dy| + small), min(4 err, 1)), and
#     its reversible reactions divide by Kc unclamped; with OpenFOAM 13's
#     forms OH is 1e-3 off after 3 steps.
#   ros12, sibs: the seulex run with Rosenbrock12 and SIBS.
#   drg: the seulex run with DRG mechanism reduction at tolerance 0.3.
#   drgep, pfa, efa: the same with these methods at tolerances 0.1, 0.3, 0.05.
#   autosis: DAC whose starting set is chosen per cell (automaticSIS, on by
#     default) from the progress equivalence ratio: CO and HO2 where it
#     reaches phiTol, CO2 and H2O elsewhere.
#   ltsdac: the DAC run with local time stepping (localEuler, smoothed
#     rDeltaT), decomposed on 2 processes, 3 steps, against OpenFOAM 13's
#     decomposed run (reconstructed), to 5e-4 (the radicals move with
#     seulex's step choices, as in the seulex run): every process solves the
#     species active on any process (OpenFOAM's syncSpeciesActive) and the
#     time scale is smoothed across the processor patch.
#   diverge: a chemistry integration that diverges must stop the run with an
#     error, as it does in OpenFOAM.
# Must-fail control: the seulex run without the reaction-level Thigh.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference
# (ONLY=<run> rewrites one run: of14, greymean14 and greymeanreaction14 with OpenFOAM 14
# sourced).
#
# Usage: tests/io/foundation_chemistry13_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_chemistry13_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_chemistry13_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationChemistry13"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CHEMISTRY13_TOL:-1e-9}
ODE_TOL=${VELA_CHEMISTRY13_ODE_TOL:-1e-4}
NAMES="U p T H2 O2 H O OH HO2 H2O H2O2"
namesOf() {
    case $1 in
    radiation|grey*) echo "$NAMES G" ;;
    drg*|pfa|efa) echo "${NAMES% H2O2}" ;;  # these reductions never keep H2O2
    *) echo "$NAMES" ;;
    esac
}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

scalarField() {  # dir name internal left right outlet dimensions
    { header volScalarField "$2"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$7" "$3"
      printf '    left { %s }\n    right { %s }\n    outlet { %s }\n    frontAndBack { type empty; }\n}\n' "$4" "$5" "$6"
    } > "$1/0/$2"
}

species() {  # dir name internal left right
    local io='type inletOutlet; inletValue uniform'
    scalarField "$1" "$2" "$3" "type fixedValue; value uniform $4;" "type fixedValue; value uniform $5;" \
        "$io $3; value uniform $3;" '[0 0 0 0 0 0 0]'
}

setUp() {  # dir solver end steps [noThigh]
    local c=$1 solver=$2 end=$3 steps=$4
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.001;
vertices ( (0 0 -0.5) (15 0 -0.5) (15 5 -0.5) (0 5 -0.5) (0 0 0.5) (15 0 0.5) (15 5 0.5) (0 5 0.5) );
blocks ( hex (0 1 2 3 4 5 6 7) (30 10 1) simpleGrading (1 1 1) );
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((1 2 6 5)); }
    outlet { type patch; faces ((0 1 5 4) (7 6 2 3)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver multicomponentFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT 1e-06;
writeControl timeStep; writeInterval $steps; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    if [[ "${6:-}" = of14* ]]; then
        # The banner OpenFOAM 14 writes: Vela reads the case as OpenFOAM 14's.
        { printf '/*---------------------------------------------------------------------------*\\\n'
          printf '  =========                 |\n'
          printf '  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox\n'
          printf '   \\\\    /   O peration     | Website:  https://openfoam.org\n'
          printf '    \\\\  /    A nd           | Version:  14\n'
          printf '     \\\\/     M anipulation  |\n'
          printf '\\*---------------------------------------------------------------------------*/\n'
          cat "$c/system/controlDict"; } > "$c/system/controlDict.tmp"
        mv "$c/system/controlDict.tmp" "$c/system/controlDict"
    elif [ "${6:-}" = lts ]; then
        sed -i 's/deltaT 1e-06;/deltaT 1;/' "$c/system/controlDict"
        { header dictionary decomposeParDict
          printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n'
        } > "$c/system/decomposeParDict"
    fi
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,Yi_h) Gauss upwind;
    div(phi,K) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
EOF
    } > "$c/system/fvSchemes"
    [ "${6:-}" = lts ] && sed -i 's/^ddtSchemes { default Euler; }/ddtSchemes { default localEuler; }/' "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "rho.*" { solver diagonal; }
    "p(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|h|Yi)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    [ "${6:-}" = lts ] && sed -i 's/nNonOrthogonalCorrectors 0; }/nNonOrthogonalCorrectors 0;\n    maxCo 0.005; maxDeltaT 1e-5; rDeltaTSmoothingCoeff 0.02; rDeltaTDampingCoeff 0.5;\n    alphaTemp 0.05; alphaY 0.05; Yref { O2 0.1; H2 0.1; } }/' "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture multicomponentMixture; transport sutherland; thermo janaf;
    energy sensibleEnthalpy; equationOfState perfectGas; specie specie;
}
species (H2 O2 H O OH HO2 H2O H2O2 CO CO2 N2 AR);
defaultSpecie N2;
#include "thermo"
EOF
    } > "$c/constant/physicalProperties"
    cp "$DATA/thermo" "$c/constant/thermo"
    if [ -n "${5:-}" ]; then
        grep -v 'Thigh           1000;' "$DATA/reactions" > "$c/constant/reactions"
    else
        cp "$DATA/reactions" "$c/constant/reactions"
    fi
    { header dictionary chemistryProperties
      if [ "$solver" = ode14 ]; then
          # OpenFOAM 14: no chemistryType, the ODE solver in `ode`.
          printf 'initialChemicalTimeStep 1e-08;\node { solver seulex; absTol 1e-16; relTol 1e-10; }\n'
      elif [ "$solver" = ode14s ]; then
          printf 'initialChemicalTimeStep 1e-08;\node { solver seulex; absTol 1e-12; relTol 1e-6; }\n'
      elif [ "${solver#ode}" != "$solver" ]; then
          printf 'chemistryType { solver ode; }\nchemistry on;\ninitialChemicalTimeStep 1e-08;\n'
          local method=seulex
          [ "$solver" = ode-ros12 ] && method=Rosenbrock12
          [ "$solver" = ode-sibs ] && method=SIBS
          local relTol=1e-6
          [ "$solver" = ode-diverge ] && { method=Rosenbrock34; relTol=1e-2; }
          printf 'odeCoeffs { solver %s; absTol 1e-12; relTol %s; }\n' "$method" "$relTol"
          case $solver in
          ode-drg)
              printf 'reduction { method DRG; tolerance 0.3; initialSet (H2 O2); }\n' ;;
          ode-drgep)
              printf 'reduction { method DRGEP; tolerance 0.1; initialSet (H2 O2); }\n' ;;
          ode-pfa)
              printf 'reduction { method PFA; tolerance 0.3; initialSet (H2 O2); }\n' ;;
          ode-efa)
              printf 'reduction { method EFA; tolerance 0.05; initialSet (H2 O2); }\n' ;;
          ode-autosis)
              printf 'reduction { method DAC; tolerance 1e-2; initialSet (); fuelSpecies ((CO 1)); phiTol 0.3; }\n' ;;
          ode-dac|ode-tdac)
              printf 'reduction { method DAC; tolerance 1e-4; initialSet (H2 O2); automaticSIS off; }\n' ;;
          esac
          if [ "$solver" = ode-tdac ]; then
              printf 'tabulation\n{\n    method ISAT; tolerance %s; maxNLeafs 2000; chPMaxLifeTime 100; maxGrowth 10;\n' \
                  "${ISAT_TOL:-1e-3}"
              printf '    checkEntireTreeInterval 5; maxDepthFactor 2; minBalanceThreshold 30; growPoints true;\n'
              printf '    scaleFactor { otherSpecies 1; Temperature 10000; Pressure 1e15; deltaT 1; }\n}\n'
          fi
      else
          printf 'chemistryType { solver EulerImplicit; }\nchemistry on;\ninitialChemicalTimeStep 1e-08;\n'
          printf 'jacobian exact;\nEulerImplicitCoeffs { cTauChem 1; }\n'
          # OpenFOAM 13's cpuLoad only feeds the load balancer (nothing is
          # written, the results are the same): accepted under -strict.
          printf 'cpuLoad true;\n'
      fi
      echo '#include "reactions"'
    } > "$c/constant/chemistryProperties"
    if [[ "${6:-}" = edc* ]]; then
        # EDC (v2005) over k-epsilon: kappa from nu = mu/rho of the thermo
        # and the chemistry integrated over tauStar from the old-time state.
        { header dictionary combustionProperties
          echo 'combustionModel EDC;'
          echo 'EDCCoeffs { version v2005; }'
        } > "$c/constant/combustionProperties"
        if [ "${6:-}" = edcouter ]; then
            { header dictionary combustionProperties
              echo 'combustionModel EDC;'
              echo 'version v2016; Cgamma 2;'
            } > "$c/constant/combustionProperties"
            sed -i 's/sensibleEnthalpy/sensibleInternalEnergy/' "$c/constant/physicalProperties"
            sed -i 's/nOuterCorrectors 1/nOuterCorrectors 3/; s/"(U|h|Yi)/"(U|h|e|Yi)/' "$c/system/fvSolution"
        fi
        { header dictionary momentumTransport
          echo 'simulationType RAS;'
          echo 'RAS { model kEpsilon; turbulence on; printCoeffs off; }'
        } > "$c/constant/momentumTransport"
        local io='type inletOutlet; inletValue uniform'
        scalarField "$c" k 0.05 'type fixedValue; value uniform 0.01;' 'type fixedValue; value uniform 0.01;' \
            "$io 0.05; value uniform 0.05;" '[0 2 -2 0 0 0 0]'
        scalarField "$c" epsilon 20 'type fixedValue; value uniform 5;' 'type fixedValue; value uniform 5;' \
            "$io 20; value uniform 20;" '[0 2 -3 0 0 0 0]'
        scalarField "$c" nut 0 'type calculated; value uniform 0;' 'type calculated; value uniform 0;' \
            'type calculated; value uniform 0;' '[0 2 -1 0 0 0 0]'
        scalarField "$c" alphat 0 'type calculated; value uniform 0;' 'type calculated; value uniform 0;' \
            'type calculated; value uniform 0;' '[1 -1 -1 0 0 0 0]'
        sed -i 's/^    div(phi,K) Gauss linear;/&\n    div(phi,k) Gauss upwind;\n    div(phi,epsilon) Gauss upwind;/' \
            "$c/system/fvSchemes"
        sed -i 's/"(U|h|\(e|\)\?Yi)(Final)?"/"(U|h|e|Yi|k|epsilon)(Final)?"/' "$c/system/fvSolution"
    elif [[ "${6:-}" = of14* ]]; then
        { header dictionary reactionProperties; echo 'reactionModel laminar;'; } > "$c/constant/reactionProperties"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    else
        { header dictionary combustionProperties; echo 'combustionModel laminar;'; } > "$c/constant/combustionProperties"
        { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    fi
    if [[ "${6:-}" = radiation || "${6:-}" = of14greymean* ]]; then
        # P1 radiation through OpenFOAM 13's radiation fvModel (a case
        # without the fvModel does not radiate, whatever radiationProperties
        # says).
        { header dictionary fvModels; echo 'radiation { type radiation; libs ("libradiationModels.so"); }'
        } > "$c/constant/fvModels"
        { header dictionary radiationProperties
          echo 'radiationModel P1;'
          echo 'solverFreq 1;'
          echo 'absorptionEmissionModel constant;'
          echo 'constantCoeffs { absorptivity 0.5; emissivity 0.5; E 0; }'
          echo 'scatterModel none;'
          echo 'sootModel none;'
        } > "$c/constant/radiationProperties"
        if [[ "${6:-}" = of14greymean* ]]; then
            local absorber='Tcommon 1000; invTemp true; Tlow 200; Thigh 2500;'
            local model=greyMean ehrr=1
            [ "${6:-}" = of14greymeanreaction ] && model=greyMeanReaction ehrr=1
            { header dictionary radiationProperties
              echo "radiationModel P1; solverFreq 1; absorptionEmissionModel $model;"
              echo $model
              echo '{'
              echo "    lookUpTableFileName none; EhrrCoeff $ehrr;"
              echo "    H2O { $absorber loTcoeffs (0.3 10 0 0 0 0); hiTcoeffs (-0.23093 -1.1239e3 9.4153e6 -2.99885e9 0.51382e12 -1.868e10); }"
              echo "    H2 { $absorber loTcoeffs (0.2 0 0 0 0 0); hiTcoeffs (0.4 100 0 0 0 0); }"
              echo '}'
              echo 'scatterModel none; sootModel none;'
            } > "$c/constant/radiationProperties"
        fi
        local g='type MarshakRadiation; T T; emissivityMode lookup; emissivity uniform 1; value uniform 0;'
        scalarField "$c" G 0 "$g" "$g" "$g" '[1 0 -3 0 0 0 0]'
        sed -i 's/^    "p(Final)?".*/&\n    "G(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }/' \
            "$c/system/fvSolution"
    fi
    species "$c" H2 0.02 0.1 0
    species "$c" O2 0.22 0 0.23
    species "$c" N2 0.76 0.9 0.77
    species "$c" Ydefault 0 0 0
    scalarField "$c" T 1200 'type fixedValue; value uniform 300;' 'type fixedValue; value uniform 300;' \
        'type inletOutlet; inletValue uniform 300; value uniform 300;' '[0 0 0 1 0 0 0]'
    if [ "${6:-}" = half ]; then
        # Only the left half (cells i < 15 of the 30 x 10) starts hot, so the
        # reduction activates species there only at first.
        local list
        list=$(awk 'BEGIN { for (c = 0; c < 300; ++c) print (c % 30 < 15 ? 1200 : 300) }')
        awk -v l="$list" '/^internalField/ { n = split(l, v, "\n"); printf "internalField nonuniform List<scalar> %d\n(\n", n;
            for (i = 1; i <= n; ++i) print v[i]; print ");"; next } { print }' "$c/0/T" > "$c/0/T.half"
        mv "$c/0/T.half" "$c/0/T"
    fi
    scalarField "$c" p 1e5 'type zeroGradient;' 'type zeroGradient;' \
        'type totalPressure; p0 uniform 1e5;' '[1 -1 -2 0 0 0 0]'
    { header volVectorField U
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n'
      printf '    left { type fixedValue; value uniform (0.5 0 0); }\n'
      printf '    right { type fixedValue; value uniform (-0.5 0 0); }\n'
      printf '    outlet { type pressureInletOutletVelocity; value uniform (0 0 0); }\n'
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$c/0/U"
}

RUNS="euler:EulerImplicit:3e-06:3 seulex:ode:2e-05:20 dac:ode-dac:2e-05:20 tdac:ode-tdac:2e-05:20 edc:EulerImplicit:3e-06:3:edc edcouter:EulerImplicit:3e-06:3:edcouter radiation:EulerImplicit:3e-06:3:radiation dachalf:ode-dac:2e-05:20:half of14:ode14:3e-06:3:of14 of14seulex:ode14s:3e-06:3:of14 greymean14:ode14:3e-06:3:of14greymean greymeanreaction14:ode14:3e-06:3:of14greymeanreaction ltsdac:ode-dac:3:3:lts ros12:ode-ros12:2e-05:20 drg:ode-drg:2e-05:20 drgep:ode-drgep:2e-05:20 pfa:ode-pfa:2e-05:20 efa:ode-efa:2e-05:20 sibs:ode-sibs:2e-05:20 autosis:ode-autosis:2e-05:20"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for run in $RUNS; do
        IFS=: read -r name solver end steps mode <<< "$run"
        # MAKE_ONLY=<name>: rewrite that run's reference only.
        [ -n "${MAKE_ONLY:-}" ] && [ "$MAKE_ONLY" != "$name" ] && continue
        [ -n "${ONLY:-}" ] && [ "$ONLY" != "$name" ] && continue
        rm -rf "${DATA:?}/$name"; mkdir -p "$DATA/$name"
        setUp "$WORK/ref-$name" "$solver" "$end" "$steps" "" "$mode"
        if [ "$mode" = lts ]; then
            (cd "$WORK/ref-$name" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
                mpirun -np 2 foamRun -parallel > log.foamRun 2>&1 && reconstructPar > log.reconstructPar 2>&1) ||
                { echo "OpenFOAM failed"; exit 1; }
        else
            (cd "$WORK/ref-$name" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
                { echo "OpenFOAM failed"; exit 1; }
        fi
        for f in $(namesOf "$name"); do gzip -9 -n -c "$WORK/ref-$name/$end/$f" > "$DATA/$name/$f.gz"; done
    done
    echo "reference written to $DATA ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
runVela() {  # dir [lts]
    if [ "${2:-}" = lts ]; then
        (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -strict -parallel > log.vela 2>&1 &&
            "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
            { tail -n 20 "$1"/log.*; exit 1; }
        return
    fi
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

reference() {  # name end -> dir
    local r="$WORK/reference/$1/$2"
    rm -rf "$WORK/reference/$1"; mkdir -p "$r"
    for f in $(namesOf "$1"); do gunzip -c "$DATA/$1/$f.gz" > "$r/$f"; done
    echo "$r"
}

fail=0
for run in $RUNS; do
    IFS=: read -r name solver end steps mode <<< "$run"
    r=$(reference "$name" "$end")
    setUp "$WORK/$name" "$solver" "$end" "$steps" "" "$mode"
    runVela "$WORK/$name" "$mode"
    if [[ "$name" = drg* || "$name" = pfa || "$name" = efa ]] && [ -e "$WORK/$name/$end/H2O2" ]; then
        echo "FAIL $name: wrote H2O2, which OpenFOAM's reduction leaves out"; fail=1
    fi
    tol=$TOL; [ "${solver#ode}" != "$solver" ] && tol=$ODE_TOL
    [ "${name#greymean}" != "$name" ] && tol=1e-6
    [ "$name" = of14seulex ] && tol=$TOL
    # (seulex's order and step choices: OH moves by 1.2e-4 of its peak)
    [ "$name" = ltsdac ] && tol=${VELA_CHEMISTRY13_LTS_TOL:-5e-4}
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/$name/$end" "$r" "$tol" $(namesOf "$name"); then
        echo "PASS $name"
    else
        echo "FAIL $name"; fail=1
    fi
done

mkdir -p "$WORK/none"
if ! command -v "${MPIRUN%% *}" > /dev/null 2>&1 ||
    "$BUILD/vela" -parallel -case "$WORK/none" 2>&1 | grep -q "unsupported \[parallel\]"; then
    echo "SKIP dachalf on 2 processors (no mpirun or no MPI build)"
else
    c="$WORK/dachalf-parallel"
    r=$(reference dachalf 2e-05)
    setUp "$c" ode-dac 2e-05 20 "" half
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n' \
        > "$c/system/decomposeParDict"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 timeout 600 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { tail -n 20 "$c"/log.*; echo "FAIL dachalf on 2 processors"; exit 1; }
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$c/2e-05" "$r" "$ODE_TOL" $NAMES; then
        echo "PASS dachalf on 2 processors"
    else
        echo "FAIL dachalf on 2 processors"; fail=1
    fi
fi

# A diverging integration: three reactions that run away at hot radicals over
# steps of 1e-4 s at relTol 1e-2. OpenFOAM 13 stops with a floating point
# exception, and so must VelaCFD stop rather than run on with what is left.
c="$WORK/diverge"
setUp "$c" ode-diverge 5e-04 5
sed -i 's/deltaT 1e-06;/deltaT 1e-04;/' "$c/system/controlDict"
sed -i 's/^internalField.*/internalField uniform 1900;/' "$c/0/T"
for f in H O OH HO2 H2O; do sed 's/^internalField.*/internalField uniform 0.002;/' "$c/0/Ydefault" > "$c/0/$f"; done
cat > "$c/constant/reactions" <<'EOF'
reactions
{
    chain { type irreversibleArrhenius; reaction "O + H2 = H + OH"; A 38.7; beta 2.7; Ta 3150; }
    series { type reversiblePowerSeries; reaction "OH + H2 = H + H2O"; A 216000; beta 1.51; Ta 1726; coeffs (10 -100 0 0); }
    radical
    {
        type nonEquilibriumReversibleArrhenius; reaction "OH + HO2 = O2 + H2O";
        forward { A 1.45e10; beta 0; Ta -252; }
        reverse { A 4.35e9; beta 0; Ta 648; }
    }
}
EOF
if (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" -strict > log.vela 2>&1); then
    echo "FAIL diverge: the run did not stop"; fail=1
elif grep -q "chemistry: the ODE solver Rosenbrock34 failed" "$c/log.vela"; then
    echo "PASS diverge (stops with an error)"
else
    tail -n 5 "$c/log.vela"; echo "FAIL diverge: stopped for another reason"; fail=1
fi

r=$(reference seulex 2e-05)
setUp "$WORK/control" ode 2e-05 20 noThigh
runVela "$WORK/control"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/control/2e-05" "$r" "$ODE_TOL" $NAMES > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the reaction temperature limits"; fail=1
else
    echo "PASS must-fail control (no reaction-level Thigh)"
fi

[ "$fail" = 0 ] && echo "== foundation chemistry (OpenFOAM 13 chemistryModel) validation: PASS" ||
    { echo "== foundation chemistry (OpenFOAM 13 chemistryModel) validation: FAIL"; exit 1; }
