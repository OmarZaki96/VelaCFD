#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the relaxation factor OpenFOAM 13 takes when "<name>",
# "<name>Final", a pattern and "default" name different ones, against stored
# OpenFOAM 13 results. A 2-D lid-driven cavity, 16 x 16 cells:
#   steady: incompressibleFluid, kEpsilon, steadyState. Every iteration is
#     the final one of OpenFOAM 13's loop, so the equations take
#     "<name>Final", which a pattern or "default" matches, before "<name>"
#     (U: 0.6 of ".*", not its own 0.9), and p takes "default".
#   pimple: incompressibleFluid, laminar, 2 outer correctors of 3 pressure
#     correctors: "pFinal" in the last pressure corrector of EVERY outer
#     corrector, "p" in the others.
#   fluid: the same with the fluid module (p and rho relaxed).
#   buoyant: the same with gravity (p_rgh, p and rho).
#   vof: incompressibleVoF, a water column (p_rgh).
# Must-fail controls: the same cases with the factors VelaCFD took before
# (steady: those of "<name>"), or, for the others, one factor for all
# pressure correctors.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_relaxation_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_relaxation_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_relaxation_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationRelaxation"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_RELAXATION_TOL:-1e-8}
RUNS="steady pimple fluid buoyant vof"

header() { printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"; }

field() {  # file class dimensions internal lid walls
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    lid { %s }\n    walls { %s }\n    frontAndBack { type empty; }\n}\n' "$5" "$6"
    } > "$1"
}

names() { case $1 in steady) echo "U p k epsilon" ;; pimple) echo "U p" ;; fluid) echo "U p T rho" ;;
    buoyant) echo "U p p_rgh T rho" ;; vof) echo "U p_rgh alpha.water" ;; esac; }
endOf() { [ "$1" = steady ] && echo 6 || echo 0.02; }

setUp() {  # dir run [control]
    local c=$1 run=$2 control=${3:-} solver=incompressibleFluid ddt=Euler dt=0.005 algo factors lid=1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (16 16 1) simpleGrading (1 1 1) );
boundary
(
    lid { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    algo='PIMPLE { nOuterCorrectors 2; nCorrectors 3; nNonOrthogonalCorrectors 1; pRefCell 0; pRefValue 0; }'
    factors='fields { p 0.4; p_rgh 0.5; rho 0.7; "(p|p_rgh|rho)Final" 0.9; } equations { U 0.8; UFinal 1; }'
    [ -n "$control" ] && factors='fields { "(p|p_rgh|rho).*" 0.9; } equations { U 0.8; UFinal 1; }'
    case $run in
    steady)
        ddt=steadyState; dt=1
        algo='SIMPLE { nNonOrthogonalCorrectors 0; consistent no; pRefCell 0; pRefValue 0; }'
        factors='fields { default 0.5; p 0.3; } equations { default 0.5; U 0.9; ".*" 0.6; }'
        [ -n "$control" ] && factors='fields { p 0.3; } equations { "U.*" 0.9; "(k|epsilon).*" 0.6; }' ;;
    fluid | buoyant) solver=fluid ;;
    vof) solver=incompressibleVoF; dt=0.001 ;;
    esac
    { header dictionary controlDict
      echo "solver $solver; startFrom startTime; startTime 0; stopAt endTime; endTime $(endOf "$run"); deltaT $dt;"
      echo 'writeControl timeStep; writeInterval 1000; purgeWrite 0; writeFormat ascii; writePrecision 16;'
      echo 'writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable no; adjustTimeStep no;'
      [ "$run" = vof ] && echo 'maxCo 1; maxAlphaCo 1;'
    } > "$c/system/controlDict"
    sed -i "s/writeInterval 1000/writeInterval $(awk "BEGIN { printf \"%d\", $(endOf "$run") / $dt + 0.5 }")/" \
        "$c/system/controlDict"
    { header dictionary fvSchemes
      echo "ddtSchemes { default $ddt; }"
      echo 'gradSchemes { default Gauss linear; }'
      echo 'divSchemes { default Gauss linear; div(phi,U) Gauss upwind; "div\(phi,(k|epsilon|h)\)" Gauss upwind;'
      echo '    div(rhoPhi,U) Gauss upwind; div(phi,alpha) Gauss interfaceCompression vanLeer 1; }'
      echo 'laplacianSchemes { default Gauss linear corrected; } interpolationSchemes { default linear; }'
      echo 'snGradSchemes { default corrected; } wallDist { method meshWave; }'
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      echo 'solvers {'
      echo '"alpha.water.*" { nCorrectors 1; nSubCycles 1; MULES { nIter 2; } }'
      echo '"rho.*" { solver diagonal; }'
      echo '"(p|p_rgh|pcorr).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }'
      echo '"(U|h|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; } }'
      echo "$algo"
      echo "relaxationFactors { $factors }"
    } > "$c/system/fvSolution"
    if [ "$run" = steady ]; then
        { header dictionary momentumTransport; echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; }'; }
    else
        { header dictionary momentumTransport; echo 'simulationType laminar;'; }
    fi > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' '(0 0 0)' "type fixedValue; value uniform ($lid 0 0);" 'type noSlip;'
    local zg='type zeroGradient;' calc='type calculated; value uniform'
    case $run in
    steady | pimple)
        { header dictionary physicalProperties; echo 'viscosityModel constant; nu 1e-4;'; } > "$c/constant/physicalProperties"
        field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 0 "$zg" "$zg" ;;
    esac
    if [ "$run" = steady ]; then
        local k='type kqRWallFunction; value uniform 0.01;' e='type epsilonWallFunction; value uniform 0.05;'
        field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 0.01 "$k" "$k"
        field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 0.05 "$e" "$e"
        field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 0 'type nutkWallFunction; value uniform 0;' \
            'type nutkWallFunction; value uniform 0;'
    fi
    if [ "$run" = fluid ] || [ "$run" = buoyant ]; then
        { header dictionary physicalProperties
          cat <<'EOF'
thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas;
    specie specie; energy sensibleEnthalpy; }
mixture { specie { molWeight 28.9; } thermodynamics { Cp 1007; hf 0; } transport { mu 1.8e-4; Pr 0.7; } }
EOF
        } > "$c/constant/physicalProperties"
        field "$c/0/T" volScalarField '[0 0 0 1 0 0 0]' 300 'type fixedValue; value uniform 400;' "$zg"
        if [ "$run" = fluid ]; then
            field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 1e5 "$zg" "$zg"
        else
            field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 1e5 "$calc 1e5;" "$calc 1e5;"
            field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 1e5 'type fixedFluxPressure; value uniform 1e5;' \
                'type fixedFluxPressure; value uniform 1e5;'
        fi
    fi
    if [ "$run" = buoyant ] || [ "$run" = vof ]; then
        { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);'; } > "$c/constant/g"
    fi
    if [ "$run" = vof ]; then
        { header dictionary phaseProperties; echo 'phases (water air); sigma 0.07;'; } > "$c/constant/phaseProperties"
        { header dictionary physicalProperties; echo 'viscosityModel constant; nu 1e-4; rho 1000;'; } \
            > "$c/constant/physicalProperties.water"
        { header dictionary physicalProperties; echo 'viscosityModel constant; nu 1.5e-4; rho 1;'; } \
            > "$c/constant/physicalProperties.air"
        field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' 0 "$zg" "$zg"
        # Water in the left 6 columns, 8 cells high.
        awk '/^internalField/ { print "internalField nonuniform List<scalar> 256\n("; for (j = 0; j < 16; ++j)
            for (i = 0; i < 16; ++i) print (i < 6 && j < 8 ? 1 : 0); print ");"; next } { print }' \
            "$c/0/alpha.water" > "$c/0/tmp" && mv "$c/0/tmp" "$c/0/alpha.water"
        field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 0 'type fixedFluxPressure; value uniform 0;' \
            'type fixedFluxPressure; value uniform 0;'
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for run in $RUNS; do
        setUp "$WORK/ref-$run" "$run"
        (cd "$WORK/ref-$run" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { tail -20 "$WORK/ref-$run/log.foamRun"; echo "OpenFOAM failed ($run)"; exit 1; }
        rm -rf "${DATA:?}/$run"; mkdir -p "$DATA/$run"
        for f in $(names "$run"); do gzip -9 -n -c "$WORK/ref-$run/$(endOf "$run")/$f" > "$DATA/$run/$f.gz"; done
    done
    echo "reference written to $DATA"
    exit 0
fi

[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
fail=0
for run in $RUNS; do
    end=$(endOf "$run"); r="$WORK/reference/$run/$end"
    rm -rf "$r"; mkdir -p "$r"
    for f in $(names "$run"); do gunzip -c "$DATA/$run/$f.gz" > "$r/$f"; done
    for d in "$run" "$run-control"; do
        [ "$d" = "$run" ] && setUp "$WORK/$d" "$run" || setUp "$WORK/$d" "$run" control
        (cd "$WORK/$d" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" > log.vela 2>&1) ||
            { tail -20 "$WORK/$d/log.vela"; exit 1; }
    done
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/$run/$end" "$r" "$TOL" $(names "$run"); then
        echo "PASS $run"
    else
        echo "FAIL $run"; fail=1
    fi
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/$run-control/$end" "$r" "$TOL" $(names "$run") > "$WORK/$run-control/compare.log" 2>&1; then
        echo "must-fail control $run PASSED: the comparison cannot see the factors"; fail=1
    else
        echo "PASS must-fail control $run"
    fi
done
[ "$fail" = 0 ] && echo "== foundation relaxation factors validation: PASS" ||
    { echo "== foundation relaxation factors validation: FAIL"; exit 1; }
