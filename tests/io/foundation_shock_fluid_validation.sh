#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's shockFluid module (`solver shockFluid;`,
# run by VelaCFD as rhoCentralFoam with OpenFOAM 13's forms) against stored
# OpenFOAM 13 results:
#   oblique  inviscid oblique shock in a 2-D channel (supersonic inflow at
#            the inlet and through the top wall), `PIMPLE { nOuterCorrectors
#            2; }`, adjustTimeStep (OpenFOAM 13's deltaTFactor rule and the
#            Courant number of the previous step's fluxes), 6 steps;
#   viscous  a laminar Sutherland gas over a no-slip wall (OpenFOAM 13's
#            viscous stress and heat flux forms), 4 steps;
#   lts      the viscous channel with local time stepping (localEuler, the
#            PIMPLE maxCo/maxDeltaT/rDeltaTSmoothingCoeff controls) and a
#            rarefied-gas wall (maxwellSlipU with thermal creep and
#            curvature, smoluchowskiJumpT), 4 iterations;
#   albada   the viscous case with vanAlbada reconstruction (OpenFOAM 13
#            clips r at 0 first) and system/functions: wallShearStress and a
#            coded function object (codeInclude constants.H for
#            Foam::constant::thermodynamic::RR, $variables of its
#            dictionary in the code, lookupObject of wallShearStress)
#            writing Cf, 4 steps.
#   loose    the viscous case with two outer correctors and unconverged
#            smoothSolver solves (maxIter 4; relTol 0.1, <field>Final
#            relTol 0): OpenFOAM 13 selects the Final controls on the last
#            corrector and solves its one U and e equations from the fields
#            at the start of the corrector, 4 steps.
#   moving   a laminar gas in an axisymmetric wedge pushed by a piston wall
#            (velocityComponentLaplacian mover; OpenFOAM 13 keeps a moving
#            wall's values on a move, relaxes UEqn and EEqn at factor 1 and
#            sizes the time step from the fluxes before the move), with the
#            meshToMesh topology changer swapping to a finer mesh
#            (constant/meshes/1e-07) after 12 steps, 25 steps.
#   movingStep the same with writes every 7e-8 s to 2.1e-7 s, so the time
#            step changes at the swap (the rebuilt solver keeps the step's
#            time step).
#   movingStep on 2 processors (both meshes decomposed, as OpenFOAM 13's
#            distributed meshToMesh needs), reconstructed and compared cell by
#            cell (the reconstructed mesh orders the cells by processor) with
#            the serial run above (OpenFOAM 13's own 2-processor run equals
#            its serial one to 1e-12 here): the processor patches of the
#            mapped density hold their own cells' values only until the
#            density is solved (VELA_RHO_CENTRAL_HELD_RHO=1, the control,
#            keeps them: U 6e-2 off after the swap). Skipped without mpirun.
# All start with fields that change at the first step, where OpenFOAM 13
# creates the old time of K lazily (K_0 = the new K).
# Must-fail controls: top T 1.25853 -> 1.26 (oblique), As 1.458e-6 ->
# 1.5e-6 (viscous, lts, albada, loose), piston speed 100 -> 101 (moving, movingStep).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_shock_fluid_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_shock_fluid_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_shock_fluid_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationShockFluid"
FIELDS="$HERE/../solvers/compare_fields.py"
REFINED="$HERE/../solvers/compare_refined.py"
TOL=${VELA_SHOCK_FLUID_TOL:-1e-9}
# moving: the piston's compression waves grow round-off (1e-13 at step 3)
# through the limiters to 3e-9 by the end.
TOL_MOVING=${VELA_SHOCK_FLUID_TOL_MOVING:-1e-8}
CASES=${VELA_SHOCK_FLUID_CASES:-oblique viscous lts albada loose moving movingStep facelim}
NAMES="U p T rho"
names() { if [ "$1" = albada ]; then echo "$NAMES Cf"; else echo "$NAMES"; fi; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal boundary...
    local f=$1 cls=$2 dims=$3 internal=$4
    shift 4
    { header "$cls" "$(basename "$f")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$dims" "$internal"
      for b in "$@"; do printf '    %s\n' "$b"; done
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$f"
}

wedgeMesh() {  # file x0 nx: a 5 degree wedge, y 1e-4..6e-4, x x0..1e-3
    local f=$1 x0=$2 nx=$3
    { header dictionary blockMeshDict
      cat <<EOF2
convertToMeters 1;
c 0.99904822158185780;
s 0.04361938736533600;
vertices
(
    ($x0 #calc "1e-4*\$c" #calc "-1e-4*\$s") (1e-3 #calc "1e-4*\$c" #calc "-1e-4*\$s")
    (1e-3 #calc "6e-4*\$c" #calc "-6e-4*\$s") ($x0 #calc "6e-4*\$c" #calc "-6e-4*\$s")
    ($x0 #calc "1e-4*\$c" #calc "1e-4*\$s") (1e-3 #calc "1e-4*\$c" #calc "1e-4*\$s")
    (1e-3 #calc "6e-4*\$c" #calc "6e-4*\$s") ($x0 #calc "6e-4*\$c" #calc "6e-4*\$s")
);
blocks ( hex (0 1 2 3 4 5 6 7) ($nx 10 1) simpleGrading (1 1 1) );
boundary
(
    piston { type wall; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    top { type wall; faces ((3 7 6 2)); }
    bottom { type wall; faces ((1 5 4 0)); }
    front { type wedge; faces ((4 5 6 7)); }
    back { type wedge; faces ((0 3 2 1)); }
);
EOF2
    } > "$f"
}

mfield() {  # file class dims internal piston outlet top bottom
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    piston { %s }\n    outlet { %s }\n    top { %s }\n    bottom { %s }\n' "$5" "$6" "$7" "$8"
      printf '    front { type wedge; }\n    back { type wedge; }\n}\n'
    } > "$1"
}

setUpMoving() {  # dir piston-speed [end write-interval]
    local c=$1 up=$2 end=${3:-2e-07} wi=${4:-2e-07}
    wedgeMesh "$c/system/blockMeshDict" 0 20
    mkdir -p "$c/system/meshes/1e-07"
    wedgeMesh "$c/system/meshes/1e-07/blockMeshDict" 1e-05 24
    { header dictionary controlDict
      cat <<EOF2
solver shockFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT 1e-08;
writeControl adjustableRunTime; writeInterval $wi; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false; adjustTimeStep yes; maxCo 0.2;
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF2'
fluxScheme Kurganov;
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; reconstruct(rho) vanLeer; reconstruct(U) vanLeerV; reconstruct(T) vanLeer; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "(rho|rhoU|rhoE).*" { solver diagonal; }
    "U.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "cellMotionUx.*" { solver PCG; preconditioner DIC; tolerance 1e-16; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; }
relaxationFactors { equations { ".*" 1; } }
EOF2
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<'EOF2'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver velocityComponentLaplacian;
    component x;
    diffusivity directional (1 200 0);
}
topoChanger
{
    type meshToMesh;
    libs ("libmeshToMeshTopoChanger.so");
    times (1e-7);
    timeDelta 1e-9;
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header dictionary physicalProperties
      printf 'thermoType\n{\n    type hePsiThermo;\n    mixture pureMixture;\n'
      printf '    transport const;\n    thermo hConst;\n    equationOfState perfectGas;\n    specie specie;\n'
      printf '    energy sensibleInternalEnergy;\n}\nmixture\n{\n    specie { molWeight 28.9; }\n'
      printf '    thermodynamics { Cp 1007; hf 0; }\n    transport { mu 1e-3; Pr 0.7; }\n}\n'
    } > "$c/constant/physicalProperties"
    mfield "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type movingWallVelocity; value uniform (0 0 0);' \
        'type zeroGradient;' 'type noSlip;' 'type noSlip;'
    mfield "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000' 'type zeroGradient;' \
        'type fixedValue; value uniform 100000;' 'type zeroGradient;' 'type zeroGradient;'
    mfield "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' 'type zeroGradient;' \
        'type fixedValue; value uniform 300;' 'type zeroGradient;' 'type fixedValue; value uniform 320;'
    { header pointScalarField pointMotionUx
      printf 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n'
      printf '    piston { type uniformFixedValue; uniformValue constant %s; }\n' "$up"
      printf '    outlet { type uniformFixedValue; uniformValue constant 0; }\n'
      printf '    top { type slip; }\n    bottom { type slip; }\n'
      printf '    front { type wedge; }\n    back { type wedge; }\n}\n'
    } > "$c/0/pointMotionUx"
}

codedFunctions() {  # dir: system/functions with wallShearStress and a coded Cf
    { header dictionary functions
      cat <<'EOF2'
wallShearStress { type wallShearStress; libs ("libfieldFunctionObjects.so"); patches (bottom); writeControl writeTime; }
Cf
{
    type coded;
    libs ("libutilityFunctionObjects.so");
    name Cf;
    M 28.96;
    pInf 100000.0;
    TInf 300.0;
    magU 600.0;
    codeInclude
    #{
        #include "constants.H"
        using namespace Foam::constant::thermodynamic;
    #};
    codeWrite
    #{
        const scalar rhoInf = $pInf / (RR / $M * $TInf);
        const volVectorField& tau = mesh().lookupObject<volVectorField>("wallShearStress");
        volScalarField Cf
        (
            "Cf",
            (tau & vector(-1, 0, 0))/dimensionedScalar(tau.dimensions(), 0.5*rhoInf*sqr($magU))
        );
        Cf.write();
    #};
}
EOF2
    } > "$1/system/functions"
}

solverControls() {  # case
    if [ "$1" = loose ]; then
        printf '    "(U|e)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-300; relTol 0.1; maxIter 4; }\n'
        printf '    "(U|e)Final" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-300; relTol 0; maxIter 4; }\n'
    else
        printf '    "U.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }\n'
        printf '    "e.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }\n'
    fi
}

setUp() {  # dir case control
    local c=$1 k=$2 ctl=$3
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    local L H nx ny dt end adjust nOuter bottom ddt=Euler pimple="" rec=vanLeer grad="default Gauss linear;"
    if [ "$k" = moving ]; then
        setUpMoving "$c" "${ctl:-100}"
        return
    fi
    if [ "$k" = movingStep ]; then
        setUpMoving "$c" "${ctl:-100}" 2.1e-07 7e-08
        return
    fi
    if [ "$k" = oblique ]; then
        L=4.1; H=1; nx=30; ny=15; dt=0.0025; end=0.02; adjust="adjustTimeStep yes; maxCo 0.1;"; nOuter=2
        bottom="symmetryPlane"
    elif [ "$k" = lts ]; then
        L=1e-3; H=5e-4; nx=30; ny=15; dt=1; end=4; adjust="adjustTimeStep no;"; nOuter=1
        bottom="wall"; ddt=localEuler; pimple="maxCo 0.4; maxDeltaT 1e-6; rDeltaTSmoothingCoeff 0.05;"
    else
        L=1e-3; H=5e-4; nx=30; ny=15; dt=1e-9; end=4e-9; adjust="adjustTimeStep no;"; nOuter=1
        bottom="wall"
        [ "$k" != loose ] || nOuter=2
        [ "$k" != albada ] || { rec=vanAlbada; codedFunctions "$c"; }
        [ "$k" != facelim ] || grad="default Gauss linear; grad(rho) faceLimited Gauss linear 1;"
    fi
    { header dictionary blockMeshDict
      cat <<EOF2
convertToMeters 1;
vertices ( (0 0 0) ($L 0 0) ($L $H 0) (0 $H 0) (0 0 0.1) ($L 0 0.1) ($L $H 0.1) (0 $H 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) ($nx $ny 1) simpleGrading (1 1 1) );
boundary
(
    top { type wall; faces ((3 7 6 2)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((2 6 5 1)); }
    bottom { type $bottom; faces ((1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
solver shockFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT $dt;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false; $adjust
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF2
fluxScheme Kurganov;
ddtSchemes { default $ddt; }
gradSchemes { $grad }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; reconstruct(rho) $rec; reconstruct(U) ${rec}V; reconstruct(T) $rec; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF2
solvers
{
    "(rho|rhoU|rhoE).*" { solver diagonal; }
$(solverControls "$k")
}
PIMPLE { nOuterCorrectors $nOuter; $pimple }
EOF2
    } > "$c/system/fvSolution"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header dictionary physicalProperties
      printf 'thermoType\n{\n    type hePsiThermo;\n    mixture pureMixture;\n'
      if [ "$k" = oblique ]; then
          printf '    transport const;\n    thermo hConst;\n    equationOfState perfectGas;\n    specie specie;\n'
          printf '    energy sensibleInternalEnergy;\n}\nmixture\n{\n    specie { molWeight 11640.3; }\n'
          printf '    thermodynamics { Cp 2.5; hf 0; }\n    transport { mu 0; Pr 1; }\n}\n'
      else
          printf '    transport sutherland;\n    thermo hConst;\n    equationOfState perfectGas;\n    specie specie;\n'
          printf '    energy sensibleInternalEnergy;\n}\nmixture\n{\n    specie { molWeight 28.96; }\n'
          printf '    thermodynamics { Cp 1004.5; hf 0; }\n    transport { As %s; Ts 110.4; Pr 0.72; }\n}\n' \
              "${ctl:-1.458e-06}"
      fi
    } > "$c/constant/physicalProperties"
    if [ "$k" = oblique ]; then
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (2.9 0 0)' \
            'top { type fixedValue; value uniform (2.61933 -0.50632 0); }' \
            'inlet { type fixedValue; value uniform (2.9 0 0); }' 'outlet { type zeroGradient; }' \
            'bottom { type symmetryPlane; }'
        field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1' 'top { type zeroGradient; }' \
            'inlet { type fixedValue; value uniform 1; }' 'outlet { type zeroGradient; }' 'bottom { type symmetryPlane; }'
        field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 1' \
            "top { type fixedValue; value uniform ${ctl:-1.25853}; }" \
            'inlet { type fixedValue; value uniform 1; }' 'outlet { type zeroGradient; }' 'bottom { type symmetryPlane; }'
    else
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (600 0 0)' \
            'top { type fixedValue; value uniform (560 -40 0); }' \
            'inlet { type fixedValue; value uniform (600 0 0); }' 'outlet { type zeroGradient; }' \
            "$(if [ "$k" = lts ]; then
                echo 'bottom { type maxwellSlipU; accommodationCoeff 0.85; Uwall uniform (0 0 0);' \
                    'thermalCreep on; curvature on; value uniform (600 0 0); }'
            else echo 'bottom { type noSlip; }'; fi)"
        field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 100000' 'top { type zeroGradient; }' \
            'inlet { type fixedValue; value uniform 100000; }' 'outlet { type zeroGradient; }' \
            'bottom { type zeroGradient; }'
        field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' 'top { type fixedValue; value uniform 330; }' \
            'inlet { type fixedValue; value uniform 300; }' 'outlet { type zeroGradient; }' \
            "$(if [ "$k" = lts ]; then
                echo 'bottom { type smoluchowskiJumpT; accommodationCoeff 0.85; Twall uniform 350;' \
                    'gamma 1.4; value uniform 300; }'
            else echo 'bottom { type fixedValue; value uniform 350; }'; fi)"
    fi
}

meshes() {  # blockMesh command: the meshToMesh meshes of system/meshes/<time>
    local t d
    [ -d system/meshes ] || return 0
    for t in $(ls system/meshes); do
        if [ "$1" = blockMesh ]; then
            blockMesh -mesh "$t" > "log.blockMesh.$t" 2>&1 || return 1
        else  # VelaCFD: in a case of its own
            d=meshes-$t
            rm -rf "$d"; mkdir -p "$d/system" constant/meshes/"$t"
            cp "system/meshes/$t/blockMeshDict" system/controlDict "$d/system/"
            "$@" -case "$d" > "log.blockMesh.$t" 2>&1 && mv "$d/constant/polyMesh" "constant/meshes/$t/" || return 1
        fi
    done
}

lastTime() { (cd "$1" && ls -d [0-9]* | sort -g | tail -1); }

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        rm -rf "${REF:?}/$k"; mkdir -p "$REF/$k"
        setUp "$WORK/ref-$k" "$k"
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && meshes blockMesh &&
            foamRun > log.foamRun 2>&1) ||
            { tail -20 "$WORK/ref-$k/log.foamRun"; echo "OpenFOAM failed ($k)"; exit 1; }
        e=$(lastTime "$WORK/ref-$k")
        echo "$e" > "$REF/$k/time"
        for f in $(names "$k"); do gzip -9 -n -c "$WORK/ref-$k/$e/$f" > "$REF/$k/$f.gz"; done
        gzip -9 -n -c "$WORK/ref-$k/constant/polyMesh/points" > "$REF/$k/points.gz"
        [ "${k#moving}" = "$k" ] || gzip -9 -n -c "$WORK/ref-$k/constant/meshes/1e-07/polyMesh/points" > "$REF/$k/points-1e-07.gz"
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir case
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$2/points.gz" > constant/polyMesh/points && meshes "$BUILD/vela" blockMesh &&
        { [ "${2#moving}" = "$2" ] || gunzip -c "$REF/$2/points-1e-07.gz" > constant/meshes/1e-07/polyMesh/points; } &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for k in $CASES; do
    e=$(cat "$REF/$k/time")
    r="$WORK/reference-$k/$e"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $(names "$k"); do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$k" "$k"
    runVela "$WORK/case-$k" "$k"
    [ "$(lastTime "$WORK/case-$k")" = "$e" ] || { echo "FAIL $k: last time $(lastTime "$WORK/case-$k"), OpenFOAM 13 $e"; fail=1; continue; }
    # shellcheck disable=SC2086
    tol=$TOL
    [ "${k#moving}" = "$k" ] || tol=$TOL_MOVING
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/case-$k/$e" "$r" "$tol" $(names "$k"); then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    case $k in oblique) ctl=1.26 ;; viscous | albada | loose | facelim) ctl=1.5e-06 ;; *) ctl=101 ;; esac
    setUp "$WORK/control-$k" "$k" "$ctl"
    runVela "$WORK/control-$k" "$k"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/control-$k/$e" "$r" "$tol" $(names "$k") > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED ($k): the comparison cannot see the change"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done
# movingStep on 2 processors, against the serial reference.
runParallel() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/movingStep/points.gz" > constant/polyMesh/points && meshes "$BUILD/vela" blockMesh &&
        gunzip -c "$REF/movingStep/points-1e-07.gz" > constant/meshes/1e-07/polyMesh/points &&
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n' > system/decomposeParDict &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        "$BUILD/vela" decomposePar -mesh 1e-07 > log.decomposePar.1e-07 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}
if [[ " $CASES " == *" movingStep "* ]] && command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    e=$(cat "$REF/movingStep/time")
    s="$WORK/case-movingStep"
    setUp "$WORK/parallel-movingStep" movingStep
    runParallel "$WORK/parallel-movingStep"
    # shellcheck disable=SC2086
    if python3 "$REFINED" "$WORK/parallel-movingStep" "$e" "$s" "$e" "$TOL_MOVING" $NAMES; then
        echo "PASS movingStep on 2 processors"
    else
        echo "FAIL movingStep on 2 processors"; fail=1
    fi
    setUp "$WORK/parallel-control-movingStep" movingStep
    VELA_RHO_CENTRAL_HELD_RHO=1 runParallel "$WORK/parallel-control-movingStep"
    # shellcheck disable=SC2086
    if python3 "$REFINED" "$WORK/parallel-control-movingStep" "$e" "$s" "$e" "$TOL_MOVING" $NAMES \
        > "$WORK/parallel-control-movingStep/compare.log" 2>&1; then
        cat "$WORK/parallel-control-movingStep/compare.log"
        echo "must-fail control PASSED (movingStep on 2 processors): the comparison cannot see the held density"; fail=1
    else
        echo "PASS must-fail control (movingStep on 2 processors)"
    fi
elif [[ " $CASES " == *" movingStep "* ]]; then
    echo "SKIP movingStep on 2 processors: no mpirun"
fi
[ "$fail" = 0 ] && echo "== foundation shockFluid validation: PASS" ||
    { echo "== foundation shockFluid validation: FAIL"; exit 1; }
