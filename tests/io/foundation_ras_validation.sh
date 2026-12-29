#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's RAS turbulence in Foundation cases
# (incompressibleFluid) against stored OpenFOAM 13 results (OpenFOAM v1912,
# which CI installs, computes these differently):
#   - the viscous stress div(interpolate(nuEff) (Sf & interpolate(dev2(T(grad
#     U))))) (v1912 interpolates the product);
#   - kEpsilon's epsilon source C1 G epsilon/k with the wall-function G, and
#     its bound epsilon >= Cmu k^2/(nutMaxCoeff nu); that G cached through
#     controlDict cacheTemporaryObjects and written by writeObjects as
#     tmp<kEpsilon:G> (layout identical, values within the tolerance,
#     compare_internal_field.py);
#   - epsilonWallFunction: log-law or laminar values by yPlus, averaged over
#     a cell's wall faces by area;
#   - kOmegaSST: omega >= k/(nutMaxCoeff nu) after the omega and the k
#     solves, nut from the F23 of before the solves, omegaWallFunction
#     switching (not blending) by yPlus with the log-law G, area-averaged;
#   - the meshWave wall distance corrected by a two-layer wall-face wave,
#     zeroGradient on the non-wall patches (F1 and F23 there);
#   - OpenFOAM 13's face centres (round-off, but it decides the limitedLinear
#     limiters on the uniform initial k and epsilon). For the same reason the
#     mesh points are OpenFOAM 13 blockMesh's (stored): its graded points
#     differ from VelaCFD's blockMesh in the last digit at a few points.
# A backward-facing step (2-D, 1040 cells graded towards the lower wall) as
# pitzDailySteady: SIMPLE, bounded limitedLinear, uniform initial fields,
# five iterations with tight solver tolerances, with kEpsilon (U, p, k,
# epsilon, nut) and with kOmegaSST (U, p, k, omega, nut).
# The *Bounded variants set nutMaxCoeff 10, so the bound holds everywhere at
# the start: OpenFOAM 13's `omega = max(omega, ...)` (and epsilon's) also
# assigns the patch values of the conditions that take an assignment (the
# outlet's inletOutlet here, which blends), and nut there follows them.
# kOmega: production gamma G omega/k (G from the nut before the step) and
# omega >= k/(nutMaxCoeff nu) in place of bound(omega, omegaMin), after
# both solves and at construction. v2f: epsilon >= CmuKEps k^2/(nutMaxCoeff
# nu) in place of bound(epsilon, epsilonMin), and before each nut update
# (both shown by their *Bounded variants, where the bounds act everywhere).
# SpalartAllmaras: nut = nuTilda fv1(chi) with the fv1 of the nuTilda
# before the solve (v1912 and v2412 take the new nuTilda's).
# Decomposed kEpsilon (kEpsilon3DPar): the step made 3-D (4 cells deep,
# front and back walls) on 2 processes (simple 2 1 1, so wall cells line
# the processor patch), against OpenFOAM 13's decomposePar, foamRun
# -parallel and reconstructPar. OpenFOAM 13 keeps epsilon's processor
# values from before epsilonWallFunction sets the wall cells, so the
# epsilon equation's limiter and gradients see the old wall-cell values
# across the processor patch. Must-fail control: VELA_PROCESSOR_V1912=0
# (the new values across), 1e-2 off.
# kOmegaSSTPoisson: kOmegaSST with wallDist { method Poisson; }; its control
# uses meshWave.
# Must-fail controls: kEpsilon C1 1.44 -> 1.4401, kOmegaSST beta1 0.075 ->
# 0.0751, kOmega beta 0.072 -> 0.0721, v2f Ceps2 1.9 -> 1.9001,
# SpalartAllmaras Cb1 0.1355 -> 0.1356, realizableKE A0 4 -> 4.0001.
# The *Parallel variants run kEpsilon and kOmegaSST on two processors
# (simple 2 1 1) on a mesh sheared downstream of the step, five PIMPLE
# time steps of 1e-4 s, against OpenFOAM 13's decomposed run,
# reconstructed: there OpenFOAM keeps epsilon's and omega's processor values
# from their last solve while the wall functions change the wall cells (the
# equations' explicit parts see the old ones), and y's processor values are
# the neighbour cells' distances (y.correctBoundaryConditions()), which F1
# takes on the processor faces. Without them nut there is 1e-6 off. Their
# controls run without those processor values (VELA_PROCESSOR_V1912=0;
# kOmegaSST also VELA_SST_PROCESSOR_V1912=0).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_ras_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_ras_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_ras_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationRAS"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_RAS_TOL:-1e-9}
END=5
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

field() {  # file class dims internal inlet outlet wall
    { header "$2" "$(basename "$1")"
      printf 'dimensions %s;\ninternalField %s;\nboundaryField\n{\n' "$3" "$4"
      printf '    inlet { %s }\n    outlet { %s }\n    "(upperWall|lowerWall)" { %s }\n' "$5" "$6" "$7"
      printf '    frontAndBack { type empty; }\n}\n'
    } > "$1"
}

model() {  # variant
    local m=${1%Parallel}
    m=${m%Poisson}
    echo "${m%Bounded}"
}

parallelVariant() {  # variant
    [ "$1" != "${1%Parallel}" ]
}

# The parallel variants step in time (PIMPLE, Euler): the stale processor
# values show there, where five SIMPLE iterations hardly see them.
endOf() {  # variant
    if parallelVariant "$1"; then echo 0.0005; else echo "$END"; fi
}
pointsOf() {  # variant
    if parallelVariant "$1"; then echo parallelPoints.gz; else echo points.gz; fi
}
deltaOf() {  # variant
    if parallelVariant "$1"; then echo 0.0001; else echo 1; fi
}

names() {  # variant
    case "$(model "$1")" in
        kEpsilon | realizableKE) echo "U p k epsilon nut" ;;
        v2f) echo "U p k epsilon v2 f nut" ;;
        SpalartAllmaras) echo "U p nuTilda nut" ;;
        LamBremhorstKE | LienCubicKE) echo "U p k epsilon nut" ;;
        LRR | SSG) echo "U p R epsilon nut" ;;
        kkLOmega) echo "U p kt kl omega nut" ;;
        *) echo "U p k omega nut" ;;
    esac
}

# The bounded variants keep nut near its 1e-4 cap, so round-off of 1e-13
# is already 1e-9 of the field; nut there is compared at NUT_TOL (still
# 4e4 times below what the must-fail control changes).
NUT_TOL=${VELA_RAS_NUT_TOL:-1e-8}
caseNames() {  # variant
    if [ "${1%Parallel}" = "$(model "$1")" ]; then names "$1"; else names "$1" | sed 's/ nut$//'; fi
}

refDir() {  # model
    if [ "$1" = kEpsilon ]; then echo "$REF"; else echo "$REF/$1"; fi
}

setUp() {  # dir variant coefficient-entry
    local c=$1 m extra="" tconv="limitedLinear 1"
    m=$(model "$2")
    # The models added later carry their transported fields with upwind: on
    # the uniform initial fields limitedLinear decides its limiter on
    # round-off (OpenFOAM against itself differs there too).
    case "$m" in LamBremhorstKE | LienCubicKE | LRR | SSG | kkLOmega | kOmega2006) tconv=upwind ;; esac
    [[ $2 == *Bounded* ]] && extra="nutMaxCoeff 10; "
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 1;
vertices
(
    (-0.02 0 0) (0 0 0) (0 0.02 0) (-0.02 0.02 0) (0 -0.01 0) (0.1 -0.01 0) (0.1 0 0) (0.1 0.02 0)
    (-0.02 0 0.001) (0 0 0.001) (0 0.02 0.001) (-0.02 0.02 0.001) (0 -0.01 0.001) (0.1 -0.01 0.001)
    (0.1 0 0.001) (0.1 0.02 0.001)
);
blocks
(
    hex (0 1 2 3 8 9 10 11) (8 8 1) simpleGrading (1 1 1)
    hex (4 5 6 1 12 13 14 9) (40 6 1) simpleGrading (2 0.2 1)
    hex (1 6 7 2 9 14 15 10) (40 8 1) simpleGrading (2 1 1)
);
boundary
(
    inlet { type patch; faces ((0 8 11 3)); }
    outlet { type patch; faces ((5 6 14 13) (6 7 15 14)); }
    upperWall { type wall; faces ((3 11 10 2) (2 10 15 7)); }
    lowerWall { type wall; faces ((0 1 9 8) (1 4 12 9) (4 5 13 12)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 1 6 5) (1 2 7 6) (8 9 10 11) (12 13 14 9) (9 14 15 10)); }
);
EOF
    } > "$c/system/blockMeshDict"
    # The parallel variants shear the step's downstream blocks: the stale
    # wall-cell values reach the next layer through the non-orthogonal
    # correction (an orthogonal mesh confines them to the constrained wall
    # cells).
    if parallelVariant "$2"; then
        sed -i 's/(0.1 -0.01 \(0\|0.001\))/(0.12 -0.01 \1)/g; s/(0.1 0.02 \(0\|0.001\))/(0.08 0.02 \1)/g' \
            "$c/system/blockMeshDict"
    fi
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $(endOf "$2"); deltaT $(deltaOf "$2");
writeControl timeStep; writeInterval $END; purgeWrite 0;
writeFormat ascii; writePrecision 15; writeCompression off;
timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
      # kEpsilon's G after the wall functions, cached and written as
      # tmp<kEpsilon:G> (a volScalarField::Internal).
      if [ "$m" = kEpsilon ]; then
          echo 'cacheTemporaryObjects (kEpsilon:G);'
          echo 'functions { writeG { type writeObjects; libs ("libutilityFunctionObjects.so"); objects (kEpsilon:G); } }'
      fi
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      if parallelVariant "$2"; then echo 'ddtSchemes { default Euler; }'; else echo 'ddtSchemes { default steadyState; }'; fi
      cat <<EOF
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss $tconv;
    div(phi,epsilon) bounded Gauss $tconv;
    div(phi,omega) bounded Gauss $tconv;
    div(phi,nuTilda) bounded Gauss $tconv;
    div(phi,v2) bounded Gauss $tconv;
    div(phi,R) bounded Gauss $tconv;
    div(phi,kt) bounded Gauss $tconv;
    div(phi,kl) bounded Gauss $tconv;
    div(nonlinearStress) Gauss linear;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }
EOF
    } > "$c/system/fvSchemes"
    if [[ $2 == *Poisson ]]; then sed -i 's/method meshWave;/method Poisson;/' "$c/system/fvSchemes"; fi
    # (kOmegaSSTParallel: upwind turbulence convection. With limitedLinear
    # the uniform start makes the limiter decide on ties beside the cut:
    # OpenFOAM 13 moves omega by 2e-3 itself under a 1e-13 m nudge.
    # kEpsilonParallel keeps limitedLinear: the gradient's face sums in
    # OpenFOAM's order, processor faces after the wall faces, decide those
    # ties as OpenFOAM does)
    if [ "$2" = kOmegaSSTParallel ]; then
        sed -i 's/^\(    div(phi,\(k\|epsilon\|omega\))\) bounded Gauss limitedLinear 1;/\1 bounded Gauss upwind;/' \
            "$c/system/fvSchemes"
    fi
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon|omega|nuTilda|v2|R|kt|kl)(Final)?" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(f|yPsi)" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
}
relaxationFactors { equations { U 0.9; ".*" 0.9; } }
EOF
      if parallelVariant "$2"; then
          echo 'PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }'
      else
          echo 'SIMPLE { nNonOrthogonalCorrectors 0; consistent yes; }'
      fi
    } > "$c/system/fvSolution"
    if parallelVariant "$2"; then
        { header dictionary decomposeParDict
          echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); }'
        } > "$c/system/decomposeParDict"
    fi
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-5;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport
      printf 'simulationType RAS;\nRAS { model %s; turbulence on; %s%sCoeffs { %s } }\n' "$m" "$extra" "$m" "$3"
    } > "$c/constant/momentumTransport"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'type fixedValue; value uniform (10 0 0);' \
        'type zeroGradient;' 'type noSlip;'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'type zeroGradient;' \
        'type fixedValue; value uniform 0;' 'type zeroGradient;'
    field "$c/0/k" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.375' 'type fixedValue; value uniform 0.375;' \
        'type inletOutlet; inletValue uniform 0.375; value uniform 0.375;' 'type kqRWallFunction; value uniform 0.375;'
    field "$c/0/epsilon" volScalarField '[0 2 -3 0 0 0 0]' 'uniform 14.855' \
        'type fixedValue; value uniform 14.855;' 'type inletOutlet; inletValue uniform 14.855; value uniform 14.855;' \
        'type epsilonWallFunction; value uniform 14.855;'
    local nutWall=nutkWallFunction omegaWall=omegaWallFunction
    [ "$m" = SpalartAllmaras ] && nutWall=nutUSpaldingWallFunction
    [ "$m" = kkLOmega ] && { nutWall=calculated; omegaWall=zeroGradient; }
    field "$c/0/omega" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 440.15' \
        'type fixedValue; value uniform 440.15;' 'type inletOutlet; inletValue uniform 440.15; value uniform 440.15;' \
        "type $omegaWall; value uniform 440.15;"
    field "$c/0/nut" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 0' 'type calculated; value uniform 0;' \
        'type calculated; value uniform 0;' "type $nutWall; value uniform 0;"
    field "$c/0/nuTilda" volScalarField '[0 2 -1 0 0 0 0]' 'uniform 1e-4' 'type fixedValue; value uniform 1e-4;' \
        'type inletOutlet; inletValue uniform 1e-4; value uniform 1e-4;' 'type fixedValue; value uniform 0;'
    field "$c/0/v2" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.25' 'type fixedValue; value uniform 0.25;' \
        'type inletOutlet; inletValue uniform 0.25; value uniform 0.25;' 'type fixedValue; value uniform 0.25;'
    field "$c/0/R" volSymmTensorField '[0 2 -2 0 0 0 0]' 'uniform (0.25 0 0 0.25 0 0.25)' \
        'type fixedValue; value uniform (0.25 0 0 0.25 0 0.25);' \
        'type inletOutlet; inletValue uniform (0.25 0 0 0.25 0 0.25); value uniform (0.25 0 0 0.25 0 0.25);' \
        'type kqRWallFunction; value uniform (0.25 0 0 0.25 0 0.25);'
    field "$c/0/kt" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.375' 'type fixedValue; value uniform 0.375;' \
        'type inletOutlet; inletValue uniform 0.375; value uniform 0.375;' 'type fixedValue; value uniform 0;'
    field "$c/0/kl" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0.01' 'type fixedValue; value uniform 0.01;' \
        'type inletOutlet; inletValue uniform 0.01; value uniform 0.01;' 'type fixedValue; value uniform 0;'
    field "$c/0/f" volScalarField '[0 0 -1 0 0 0 0]' 'uniform 1e-5' 'type fixedValue; value uniform 1e-5;' \
        'type zeroGradient;' 'type fixedValue; value uniform 1e-5;'
}

MODELS=${VELA_RAS_MODELS:-"kEpsilon kOmegaSST kEpsilonBounded kOmegaSSTBounded kOmega kOmegaBounded v2fBounded SpalartAllmaras LamBremhorstKE LienCubicKE LRR SSG kkLOmega kOmega2006 realizableKE kOmegaSSTPoisson"}
if [ -z "${VELA_RAS_MODELS:-}" ]; then
    if command -v mpirun > /dev/null; then
        MODELS="$MODELS kEpsilonParallel kOmegaSSTParallel"
    else
        echo "mpirun not found: the parallel variants are skipped"
    fi
fi
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
# The parallel variants' control: without OpenFOAM 13's processor values.
controlEnv() {  # variant
    case "$1" in
        kEpsilonParallel) echo "VELA_PROCESSOR_V1912=0" ;;
        kOmegaSSTParallel) echo "VELA_PROCESSOR_V1912=0 VELA_SST_PROCESSOR_V1912=0" ;;
    esac
}
coeffs() {  # variant control
    if parallelVariant "$1" && [ "$2" = 1 ]; then set -- "$1" 0; fi
    case "$(model "$1"):$2" in
        kEpsilon:0) echo "C1 1.44;" ;;
        kEpsilon:1) echo "C1 1.4401;" ;;
        kOmegaSST:0) echo "beta1 0.075;" ;;
        kOmegaSST:1) echo "beta1 0.0751;" ;;
        kOmega:0) echo "beta 0.072;" ;;
        kOmega:1) echo "beta 0.0721;" ;;
        v2f:0) echo "Ceps2 1.9;" ;;
        v2f:1) echo "Ceps2 1.9001;" ;;
        SpalartAllmaras:0) echo "Cb1 0.1355;" ;;
        SpalartAllmaras:1) echo "Cb1 0.1356;" ;;
        LamBremhorstKE:0) echo "Ceps1 1.44;" ;;
        LamBremhorstKE:1) echo "Ceps1 1.4401;" ;;
        LienCubicKE:0) echo "Ceps1 1.44;" ;;
        LienCubicKE:1) echo "Ceps1 1.4401;" ;;
        LRR:0) echo "C1 1.8;" ;;
        LRR:1) echo "C1 1.8001;" ;;
        SSG:0) echo "C1 3.4;" ;;
        SSG:1) echo "C1 3.4001;" ;;
        kkLOmega:0) echo "A0 4.04;" ;;
        kkLOmega:1) echo "A0 4.0401;" ;;
        kOmega2006:0) echo "beta0 0.0708;" ;;
        kOmega2006:1) echo "beta0 0.0709;" ;;
        realizableKE:0) echo "A0 4;" ;;
        realizableKE:1) echo "A0 4.0001;" ;;
    esac
}

# The kEpsilon case made 3-D with front and back walls, decomposed in two
# along x.
threeD() {  # dir
    sed -i 's/(8 8 1)/(8 8 4)/; s/(40 6 1)/(40 6 4)/; s/(40 8 1)/(40 8 4)/; s/0.001)/0.004)/g;
        s/frontAndBack { type empty;/frontAndBack { type wall;/' "$1/system/blockMeshDict"
    for f in "$1"/0/*; do
        sed -i 's/"(upperWall|lowerWall)"/"(upperWall|lowerWall|frontAndBack)"/; /frontAndBack { type empty; }/d' "$f"
    done
    { header dictionary decomposeParDict
      printf 'numberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); }\n'
    } > "$1/system/decomposeParDict"
}
# Models also run decomposed, and their stored references.
PAR_MODELS="kEpsilon kOmegaSST"
ref3D() { echo "$REF/$1""3DPar"; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    mkdir -p "$REF"
    for m in $PAR_MODELS; do
        case " $MODELS " in *" $m "*) ;; *) continue ;; esac
        d3=$(ref3D "$m"); mkdir -p "$d3"
        setUp "$WORK/ref-3DPar-$m" "$m" "$(coeffs "$m" 0)"
        threeD "$WORK/ref-3DPar-$m"
        (cd "$WORK/ref-3DPar-$m" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
            $MPIRUN -np 2 foamRun -parallel > log.foamRun 2>&1 &&
            reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "OpenFOAM failed (3DPar $m)"; exit 1; }
        for f in $(names "$m"); do gzip -9n -c "$WORK/ref-3DPar-$m/$END/$f" > "$d3/$f.gz"; done
        gzip -9n -c "$WORK/ref-3DPar-$m/constant/polyMesh/points" > "$d3/points.gz"
    done
    for m in $MODELS; do
        d=$(refDir "$m"); mkdir -p "$d"
        setUp "$WORK/ref-$m" "$m" "$(coeffs "$m" 0)"
        if parallelVariant "$m"; then
            (cd "$WORK/ref-$m" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
                mpirun --oversubscribe -np 2 foamRun -parallel > log.foamRun 2>&1 &&
                reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "OpenFOAM failed ($m)"; exit 1; }
        else
            (cd "$WORK/ref-$m" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
                { echo "OpenFOAM failed ($m)"; exit 1; }
        fi
        for f in $(names "$m"); do gzip -9 -c "$WORK/ref-$m/$(endOf "$m")/$f" > "$d/$f.gz"; done
        if [ "$(model "$m")" = kEpsilon ] && ! parallelVariant "$m"; then
            gzip -9 -c "$WORK/ref-$m/$END/tmp<kEpsilon:G>" > "$d/G.gz"
        fi
    done
    if [ -d "$WORK/ref-kEpsilonParallel" ]; then
        gzip -9 -c "$WORK/ref-kEpsilonParallel/constant/polyMesh/points" > "$REF/parallelPoints.gz"
    fi
    if [ -d "$WORK/ref-kEpsilon" ]; then gzip -9 -c "$WORK/ref-kEpsilon/constant/polyMesh/points" > "$REF/points.gz"; fi
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir variant [env]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$(pointsOf "$2")" > constant/polyMesh/points) || { tail -20 "$1/log.blockMesh"; exit 1; }
    if parallelVariant "$2"; then
        # shellcheck disable=SC2086
        (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            env ${3:-} OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) || { tail -20 "$1/log.vela"; exit 1; }
    else
        (cd "$1" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; exit 1; }
    fi
}

fail=0
for m in $MODELS; do
    e=$(endOf "$m")
    r="$WORK/reference-$m/$e"
    rm -rf "$WORK/reference-$m"; mkdir -p "$r"
    for f in $(names "$m"); do gunzip -c "$(refDir "$m")/$f.gz" > "$r/$f"; done

    setUp "$WORK/case-$m" "$m" "$(coeffs "$m" 0)"
    runVela "$WORK/case-$m" "$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$m/$e" "$r" "$TOL" $(caseNames "$m") &&
        { [ "${m%Parallel}" = "$(model "$m")" ] || python3 "$FIELDS" "$WORK/case-$m/$e" "$r" "$NUT_TOL" nut; } &&
        { [ ! -f "$(refDir "$m")/G.gz" ] ||
            python3 "$HERE/compare_internal_field.py" "$WORK/case-$m/$e/tmp<kEpsilon:G>" "$(refDir "$m")/G.gz" "$TOL"; }; then
        echo "PASS $m backward-facing step"
    else
        echo "FAIL $m backward-facing step"; fail=1
    fi

    setUp "$WORK/control-$m" "$m" "$(coeffs "$m" 1)"
    if [[ $m == *Poisson ]]; then
        setUp "$WORK/control-$m" "${m%Poisson}" "$(coeffs "$m" 0)"
    fi
    runVela "$WORK/control-$m" "$m" "$(controlEnv "$m")"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control-$m/$e" "$r" "$TOL" $(names "$m") > "$WORK/control-$m/compare.log" 2>&1; then
        cat "$WORK/control-$m/compare.log"
        echo "must-fail control PASSED: the comparison cannot see $(coeffs "$m" 1)$(controlEnv "$m")"; fail=1
    else
        if [[ $m == *Poisson ]]; then echo "PASS must-fail control ($m: meshWave)"; else
            echo "PASS must-fail control ($m $(coeffs "$m" 1)$(controlEnv "$m"))"; fi
    fi
done

runPar3D() {  # dir model
    setUp "$1" "$2" "$(coeffs "$2" 0)"
    threeD "$1"
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$(ref3D "$2")/points.gz" > constant/polyMesh/points &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 &&
        "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { tail -20 "$1"/log.*; exit 1; }
}
parControl() {  # model name what env...
    local m=$1 n=$2 what=$3; shift 3
    ( export "$@"; runPar3D "$WORK/control-3DPar-$m-$n" "$m" )
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control-3DPar-$m-$n/$END" "$r" "$TOL" $(names "$m") > "$WORK/control-3DPar-$m-$n/compare.log" 2>&1; then
        cat "$WORK/control-3DPar-$m-$n/compare.log"
        echo "must-fail control PASSED: the comparison cannot see $what"; fail=1
    else
        echo "PASS must-fail control ($m: $what)"
    fi
}
for m in $PAR_MODELS; do
    case " $MODELS " in *" $m "*) ;; *) continue ;; esac
    r="$WORK/reference-3DPar-$m/$END"
    rm -rf "$WORK/reference-3DPar-$m"; mkdir -p "$r"
    for f in $(names "$m"); do gunzip -c "$(ref3D "$m")/$f.gz" > "$r/$f"; done
    runPar3D "$WORK/case-3DPar-$m" "$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-3DPar-$m/$END" "$r" "$TOL" $(names "$m"); then
        echo "PASS $m 3-D step on 2 processes"
    else
        echo "FAIL $m 3-D step on 2 processes"; fail=1
    fi
    parControl "$m" wall "the wall function's new values across the processor patch" VELA_PROCESSOR_V1912=0
    if [ "$m" = kOmegaSST ]; then
        parControl "$m" y "v1912's face wall distance in F1 on the processor patch" VELA_SST_PROCESSOR_V1912=1
    fi
done
[ "$fail" = 0 ] && echo "== foundation RAS validation: PASS" || { echo "== foundation RAS validation: FAIL"; exit 1; }
