#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's RAS turbulence in a compressible
# `solver fluid` case against stored OpenFOAM 13 results: a 2-D lid-driven
# air cavity (hePsiThermo, hConst, enthalpy h) with a hot lid (310 K), after
# OpenFOAM 13's fluid/cavity tutorial, 3 time steps, with
#   - kEpsilon and no thermophysicalTransport file (OpenFOAM 13's default
#     unityLewisEddyDiffusivity, Prt 1), and
#   - kOmegaSST with eddyDiffusivity Prt 0.85,
#   - LaunderSharmaKE (low-Re walls, k = epsilon = 1e-10) started from an
#     epsilon below OpenFOAM 13's bound Cmu k^2/(nutMaxCoeff nu), which it
#     applies at construction and after each epsilon solve. Its cavity
#     flow turns violent (k grows from 3 to 4e3 between steps 1 and 3,
#     which amplifies round-off to 1e-6), so it is compared after step 1,
#   - kEpsilon run steady ("steady": steadyState ddt, relaxed fields and
#     equations, 5 iterations), which OpenFOAM 13 runs through its PIMPLE
#     loop: the corrector starts from the relaxed thermodynamic density,
#     the energy equation reads the stored K (set after the momentum
#     predictor and the corrector) and a compressible thermo sets no
#     pressure reference (the lid holds the level here), and
#   - LRR (OpenFOAM 13's Reynolds-stress flux with the rho weight, nu =
#     mu/rho of the current thermo in each outer iteration),
#   - kOmegaSSTSteady: the kOmegaSST case steady (steadyState ddt, relaxed,
#     3 iterations) as a channel (the side walls an inlet and an outlet),
#     where the energy equation takes fvc::div(phi, K) of the K that the
#     momentum predictor has just set,
# all with wall functions (nutk, kqR, epsilon/omega, alphat). This checks
# OpenFOAM 13's compressible RAS forms, its alphat (set from nut at the
# start of each PIMPLE iteration) and the stress and pressure forms of the
# foundationBlockedChannel gate with turbulence. The mesh points are
# OpenFOAM 13 blockMesh's (stored). The pressure is 1e5 Pa with a dynamic
# part of 0.05 Pa, so the converged pressure solutions themselves agree to
# about 1e-9 of the flow only, and a limited scheme turns that into 1e-6
# within 3 steps (limiter switches): the gate uses linear schemes and a
# 1e-7 tolerance.
# Must-fail controls: kEpsilon C1 1.44 -> 1.45; steady rho factor 0.9 -> 0.91.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_fluid_ras_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_fluid_ras_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_fluid_ras_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFluidRAS"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FLUID_RAS_TOL:-1e-7}
END=0.03
MODELS=${VELA_FLUID_RAS_MODELS:-"kEpsilon kOmegaSST LaunderSharmaKE steady kOmegaSSTSteady LRR"}
SEND=5
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

endOf() {  # model: the time compared
    case $1 in LaunderSharmaKE) echo 0.01 ;; steady) echo "$SEND" ;; *Steady) echo 3 ;; *) echo $END ;; esac
}

names() {  # model
    case "${1%Steady}" in
        kOmegaSST) echo "U p T rho phi k omega nut alphat" ;;
        LRR) echo "U p T rho phi R epsilon nut alphat" ;;
        *) echo "U p T rho phi k epsilon nut alphat" ;;
    esac
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal lid walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    movingWall { %s }\n    fixedWalls { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

openChannel() {  # dir: the cavity's left and right walls as inlet and outlet
    local c=$1
    sed -i 's|fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }|fixedWalls { type wall; faces ((1 5 4 0)); }\
    inlet { type patch; faces ((0 4 7 3)); }\
    outlet { type patch; faces ((2 6 5 1)); }|' "$c/system/blockMeshDict"
    python3 - "$c" <<'EOF2'
import os, re, sys
c = sys.argv[1]
bc = {  # field: (inlet, outlet)
    "U": ("type fixedValue; value uniform (0.5 0 0);", "type zeroGradient;"),
    "T": ("type fixedValue; value uniform 300;", "type zeroGradient;"),
    "p": ("type zeroGradient;", "type fixedValue; value uniform 1e5;"),
    "k": ("type fixedValue; value uniform 0.00325;", "type zeroGradient;"),
    "omega": ("type fixedValue; value uniform 2.6;", "type zeroGradient;"),
    "epsilon": ("type fixedValue; value uniform 0.000765;", "type zeroGradient;"),
    "nut": ("type calculated; value uniform 0;", "type calculated; value uniform 0;"),
    "alphat": ("type calculated; value uniform 0;", "type calculated; value uniform 0;"),
}
for f, (i, o) in bc.items():
    p = os.path.join(c, "0", f)
    if not os.path.exists(p):
        continue
    s = open(p).read()
    s = s.replace("    frontAndBack {", "    inlet { %s }\n    outlet { %s }\n    frontAndBack {" % (i, o), 1)
    open(p, "w").write(s)
EOF2
}

setUp() {  # dir model|steady C1 [rho factor]
    local c=$1 steady=0 rf=${4:-0.9} end=$END ddt=Euler dt=0.01 relax=""
    if [ "$2" = steady ]; then
        steady=1; end=$SEND; ddt=steadyState; dt=1
        set -- "$1" kEpsilon "$3"
    fi
    local model=${2%Steady}
    if [ "$model" != "$2" ]; then
        ddt=steadyState end=3 dt=1
        relax='relaxationFactors { fields { p 0.3; rho 1; } equations { U 0.7; h 0.7; "(k|omega)" 0.7; } }'
    fi
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF2
solver fluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $end; deltaT $dt;
writeControl timeStep; writeInterval 1; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false; adjustTimeStep no;
EOF2
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      echo "ddtSchemes { default $ddt; }"
      cat <<'EOF2'
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linear;
    div(phi,K) Gauss linear;
    div(phi,h) Gauss linear;
    div(phi,k) Gauss linear;
    div(phi,epsilon) Gauss linear;
    div(phi,omega) Gauss linear;
    div(phi,R) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear orthogonal; }
interpolationSchemes { default linear; }
snGradSchemes { default orthogonal; }
wallDist { method meshWave; }
EOF2
    } > "$c/system/fvSchemes"
    # (steady: bounded upwind convection; linear convection makes the steady
    # iterates oscillate and amplify round-off)
    [ "$steady" = 1 ] && sed -i 's/^\(    div(phi,[A-Za-z]*)\) Gauss linear;/\1 bounded Gauss upwind;/' "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "rho.*" { solver diagonal; }
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|h|k|epsilon|omega|R).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
EOF2
      if [ "$steady" = 1 ]; then
          echo 'PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 1; nNonOrthogonalCorrectors 0; }'
          echo "relaxationFactors { fields { p 0.3; rho $rf; } equations { U 0.7; h 0.7; k 0.7; epsilon 0.7; } }"
      else
          echo 'PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }'
          echo "$relax"
      fi
    } > "$c/system/fvSolution"
    # Steady: one pressure corrector (Vela's steady runs correct once).
    [ -n "$relax" ] && sed -i 's/nCorrectors 2;/nCorrectors 1;/' "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<'EOF2'
thermoType
{
    type hePsiThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1007; hf 0; }
    transport { mu 1.84e-05; Pr 0.7; }
}
EOF2
    } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model %s; turbulence on; printCoeffs off; kEpsilonCoeffs { C1 %s; } }\n' "$model" "$3"
    } > "$c/constant/momentumTransport"
    if [ "$model" = kOmegaSST ]; then
        { header dictionary thermophysicalTransport; echo 'RAS { model eddyDiffusivity; Prt 0.85; }'; } \
            > "$c/constant/thermophysicalTransport"
    fi
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type fixedValue; value uniform (1 0 0);' \
        'type noSlip;'
    field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 'uniform 300' 'type fixedValue; value uniform 310;' \
        'type zeroGradient;'
    # (steady: the lid holds the pressure level; a closed steady cavity
    # leaves OpenFOAM 13's pressure equation singular, its level drifting
    # with the linear solver)
    local pLid='type zeroGradient;'
    [ "$steady" = 1 ] && pLid='type fixedValue; value uniform 1e5;'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 1e5' "$pLid" 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.00325' 'type kqRWallFunction; value uniform 0.00325;' \
        'type kqRWallFunction; value uniform 0.00325;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 0.000765' \
        'type epsilonWallFunction; value uniform 0.000765;' 'type epsilonWallFunction; value uniform 0.000765;'
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 2.6' 'type omegaWallFunction; value uniform 2.6;' \
        'type omegaWallFunction; value uniform 2.6;'
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type nutkWallFunction; value uniform 0;' \
        'type nutkWallFunction; value uniform 0;'
    field "$c/0/alphat" volScalarField '[1 -1 -1 0 0 0 0]' 'uniform 0' \
        'type compressible::alphatWallFunction; value uniform 0;' 'type compressible::alphatWallFunction; value uniform 0;'
    if [ "$2" = LaunderSharmaKE ]; then
        field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.01' 'type fixedValue; value uniform 1e-10;' \
            'type fixedValue; value uniform 1e-10;'
        field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 1e-6' \
            'type fixedValue; value uniform 1e-10;' 'type fixedValue; value uniform 1e-10;'
        field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
            'type calculated; value uniform 0;'
    fi
    # Steady: a channel (inlet left, outlet right, the hot lid on top), since
    # a steady compressible pressure equation in a closed cavity is singular.
    [ -n "$relax" ] && openChannel "$c"
    if [ "$model" = LRR ]; then
        field "$c/0/R" volSymmTensorField '[0 2 -2 0 0 0 0]' 'uniform (0.00217 0 0 0.00217 0 0.00217)' \
            'type kqRWallFunction; value uniform (0.00217 0 0 0.00217 0 0.00217);' \
            'type kqRWallFunction; value uniform (0.00217 0 0 0.00217 0 0.00217);'
    fi
    [ "$model" = kOmegaSST ] && rm "$c/0/epsilon" || rm "$c/0/omega"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    mkdir -p "$REF"
    for m in $MODELS; do
        mkdir -p "$REF/$m"
        setUp "$WORK/ref-$m" "$m" 1.44
        (cd "$WORK/ref-$m" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed ($m)"; exit 1; }
        for f in $(names "$m"); do gzip -9 -n -c "$WORK/ref-$m/$(endOf "$m")/$f" > "$REF/$m/$f.gz"; done
    done
    if [ -d "$WORK/ref-kEpsilon" ]; then gzip -9 -n -c "$WORK/ref-kEpsilon/constant/polyMesh/points" > "$REF/points.gz"; fi
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for m in $MODELS; do
    r="$WORK/reference-$m/$(endOf "$m")"
    rm -rf "$WORK/reference-$m"; mkdir -p "$r"
    for f in $(names "$m"); do gunzip -c "$REF/$m/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$m" "$m" 1.44
    runVela "$WORK/case-$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$m/$(endOf "$m")" "$r" "$TOL" $(names "$m"); then
        echo "PASS $m hot-lid cavity (fluid)"
    else
        echo "FAIL $m hot-lid cavity (fluid)"; fail=1
    fi
done

m=kEpsilon
setUp "$WORK/control" "$m" 1.45
runVela "$WORK/control"
# shellcheck disable=SC2046
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference-$m/$END" "$TOL" $(names "$m") \
    > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see C1"; fail=1
else
    echo "PASS must-fail control (kEpsilon C1 1.44 -> 1.45)"
fi

setUp "$WORK/control-steady" steady 1.44 0.91
runVela "$WORK/control-steady"
# shellcheck disable=SC2046
if python3 "$FIELDS" "$WORK/control-steady/$SEND" "$WORK/reference-steady/$SEND" "$TOL" $(names steady) \
    > "$WORK/control-steady/compare.log" 2>&1; then
    cat "$WORK/control-steady/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the steady rho factor"; fail=1
else
    echo "PASS must-fail control (steady rho factor 0.9 -> 0.91)"
fi

[ "$fail" = 0 ] && echo "== foundation fluid RAS validation: PASS" ||
    { echo "== foundation fluid RAS validation: FAIL"; exit 1; }
