#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of faceLimited, faceMDLimited and pointLinear gradients on coupled
# patches (cyclic and processor) against stored OpenFOAM 13 results. On a
# coupled face OpenFOAM limits only the owner side, against the
# neighbour's value across the couple (the vector bounds widened as on a
# boundary face); Vela's coupled faces are internal faces with a ghost
# neighbour, limited from this side only, in OpenFOAM's face order. These
# gradients were refused on any coupled or decomposed mesh before.
#
# A laminar incompressibleFluid box, 1 x 0.5 m (16 x 8 cells, graded in y),
# periodic in x (cyclic left/right), walls top and bottom (the top one
# moving), 2-D. The velocity starts from a smooth periodic field with
# sharp features (sin/cos with a step), so the limiters act on most faces,
# the cyclic ones included. Three cases, five steps each:
#   fl  faceLimited Gauss linear 1 (all gradients)
#   md  faceMDLimited Gauss linear 0.5
#   pl  Gauss pointLinear (OpenFOAM 13 sums the point values of patch
#       points across cyclics too; its coupled-face fan point uses the
#       patch value of mesh.C(): the face centre on a cyclic, the
#       neighbouring cell's centre on a processor patch)
# All are compared serially with OpenFOAM 13, then on 2 processors,
# reconstructed, with the same stored results: fl and md on scotch (the
# processor patches cut the cyclic ones), pl split across the walls
# (simple 1 2 1; pointLinear across processorCyclic patches is refused).
# Must-fail control: md with coefficient 0.6.
# Fourth case (plw, when mpirun is found): pointLinear on 2 processors
# across a skewed mesh, where the coupled-face fan point matters: the box
# turned into a trapezoid (top edge 1.4 m), 15 x 8 cells graded 3 in x,
# walls all round, split simple 2 1 1, against OpenFOAM 13's own 2-processor
# run (its pointLinear places internal fan points with the weight of the
# face numbered like the owner cell, so its decomposed run differs from its
# serial one). The interpolated centre in place of the neighbour's centre
# moves U by 2.5e-2.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/fv/foundation_face_limited_coupled_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_face_limited_coupled_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_face_limited_coupled_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationFaceLimitedCoupled"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_FACE_LIMITED_COUPLED_TOL:-1e-9}
END=0.05
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir grad-scheme
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
vertices ((0 0 0) (1 0 0) (1 0.5 0) (0 0.5 0) (0 0 0.05) (1 0 0.05) (1 0.5 0.05) (0 0.5 0.05));
blocks (hex (0 1 2 3 4 5 6 7) (16 8 1) simpleGrading (1 2 1));
boundary
(
    left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top { type wall; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 0.01;
writeControl timeStep; writeInterval 5;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default Euler; }
gradSchemes { default $2; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; momentumPredictor yes; pRefCell 0; pRefValue 0; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-3;'; } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header dictionary decomposeParDict; echo 'numberOfSubdomains 2; method scotch;'; } > "$c/system/decomposeParDict"
    # Cell centres of the graded block, then a periodic field with a step.
    python3 - "$c/0/U" "${NX:-16}" <<'PY'
import math, sys
nx, ny, g = int(sys.argv[2]), 8, 2.0
r = g ** (1.0 / (ny - 1))
w = [r ** j for j in range(ny)]
s = sum(w)
ys, y = [], 0.0
for wj in w:
    h = 0.5 * wj / s
    ys.append(y + 0.5 * h)
    y += h
vals = []
for j in range(ny):
    for i in range(nx):
        x = (i + 0.5) / nx
        step = 1.0 if 0.3 < x < 0.55 else 0.0
        ux = math.sin(2 * math.pi * x) + 0.8 * step
        uy = 0.5 * math.cos(2 * math.pi * x) * math.sin(math.pi * ys[j] / 0.5) - 0.4 * step
        vals.append(f"({ux:.17g} {uy:.17g} 0)")
with open(sys.argv[1], "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n")
    f.write("dimensions [0 1 -1 0 0 0 0];\n")
    f.write(f"internalField nonuniform List<vector> {len(vals)}\n(\n" + "\n".join(vals) + "\n);\n")
    f.write("boundaryField\n{\n    left { type cyclic; }\n    right { type cyclic; }\n")
    f.write("    bottom { type noSlip; }\n    top { type fixedValue; value uniform (1 0 0); }\n")
    f.write("    frontAndBack { type empty; }\n}\n")
PY
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    left { type cyclic; }
    right { type cyclic; }
    "(bottom|top)" { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/p"
}

setUpTrapezoid() {  # dir: the skewed, walled box for the plw case
    local c=$1
    NX=15 setUp "$c" "Gauss pointLinear"
    sed -i -e 's/(1 0.5 0) (0 0.5 0)/(1.4 0.5 0) (0 0.5 0)/; s/(1 0.5 0.05) (0 0.5 0.05)/(1.4 0.5 0.05) (0 0.5 0.05)/' \
        -e 's/(16 8 1) simpleGrading (1 2 1)/(15 8 1) simpleGrading (3 2 1)/' \
        -e 's/left { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }/left { type wall; faces ((0 4 7 3)); }/' \
        -e 's/right { type cyclic; neighbourPatch left; faces ((1 2 6 5)); }/right { type wall; faces ((1 2 6 5)); }/' \
        "$c/system/blockMeshDict"
    sed -i 's/left { type cyclic; }/left { type noSlip; }/; s/right { type cyclic; }/right { type noSlip; }/' "$c/0/U"
    sed -i 's/left { type cyclic; }/left { type zeroGradient; }/; s/right { type cyclic; }/right { type zeroGradient; }/' "$c/0/p"
    { header dictionary decomposeParDict; echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); }'; } > "$c/system/decomposeParDict"
    grep -q '1.4 0.5 0)' "$c/system/blockMeshDict" && grep -q 'left { type wall' "$c/system/blockMeshDict" &&
        grep -q 'noSlip; }' "$c/0/U" || { echo "trapezoid set-up failed"; exit 1; }
}

declare -A SCHEME=([fl]="faceLimited Gauss linear 1" [md]="faceMDLimited Gauss linear 0.5" [pl]="Gauss pointLinear")

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in fl md pl; do
        setUp "$WORK/ref_$k" "${SCHEME[$k]}"
        (cd "$WORK/ref_$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; exit 1; }
        mkdir -p "$REF/$k"
        for f in U p; do gzip -9 -n -c "$WORK/ref_$k/$END/$f" > "$REF/$k/$f.gz"; done
    done
    setUpTrapezoid "$WORK/ref_plw"
    (cd "$WORK/ref_plw" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        mpirun -np 2 foamRun -parallel > log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "OpenFOAM failed (plw)"; exit 1; }
    mkdir -p "$REF/plw"
    for f in U p; do gzip -9 -n -c "$WORK/ref_plw/$END/$f" > "$REF/plw/$f.gz"; done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

MPIRUN=$(command -v mpirun || true)
if [ -n "$MPIRUN" ] && [ "$(id -u)" = 0 ]; then
    export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1
fi
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} VELA_SOLVER_SELECTION=exact

run() {  # case-dir parallel(0|1)
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $1"; return 1; }
    if [ "$2" = 1 ]; then
        (cd "$1" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            "$MPIRUN" -np 2 "$BUILD/vela" -parallel > log.vela 2>&1 &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) || { echo "decomposed run failed in $1"; tail -5 "$1/log.vela"; return 1; }
    else
        (cd "$1" && "$BUILD/vela" > log.vela 2>&1) || { echo "run failed in $1"; tail -5 "$1/log.vela"; return 1; }
    fi
}

status=0
for k in fl md pl; do
    r="$WORK/reference_$k/$END"
    rm -rf "$WORK/reference_$k"; mkdir -p "$r"
    for f in U p; do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    echo "== $k (${SCHEME[$k]}), serial"
    setUp "$WORK/$k" "${SCHEME[$k]}"
    run "$WORK/$k" 0
    python3 "$FIELDS" "$WORK/$k/$END" "$r" "$TOL" U || status=1
    if [ -n "$MPIRUN" ]; then
        echo "== $k (${SCHEME[$k]}), 2 processors"
        setUp "$WORK/${k}_par" "${SCHEME[$k]}"
        # pointLinear across processorCyclic patches is refused: split
        # across the walls instead, so the cyclics stay whole.
        [ "$k" = pl ] && { header dictionary decomposeParDict; echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (1 2 1); }'; } > "$WORK/${k}_par/system/decomposeParDict"
        run "$WORK/${k}_par" 1
        python3 "$FIELDS" "$WORK/${k}_par/$END" "$r" "$TOL" U || status=1
    else
        echo "mpirun not found: decomposed run skipped"
    fi
done

if [ -n "$MPIRUN" ]; then
    echo "== plw (Gauss pointLinear, skewed walled box), 2 processors"
    r="$WORK/reference_plw/$END"
    rm -rf "$WORK/reference_plw"; mkdir -p "$r"
    for f in U p; do gunzip -c "$REF/plw/$f.gz" > "$r/$f"; done
    setUpTrapezoid "$WORK/plw"
    run "$WORK/plw" 1
    python3 "$FIELDS" "$WORK/plw/$END" "$r" "$TOL" U p || status=1
fi

echo "== must-fail control: md with coefficient 0.6"
setUp "$WORK/control" "faceMDLimited Gauss linear 0.6"
run "$WORK/control" 0
gunzip -c "$REF/md/U.gz" > "$WORK/reference_md/$END/U"
if python3 "$FIELDS" "$WORK/control/$END" "$WORK/reference_md/$END" "$TOL" U > "$WORK/control.log" 2>&1; then
    echo "must-fail control matched the reference: the gate cannot tell the limiters apart"; status=1
else
    echo "  control differs, as it must"
fi

[ $status = 0 ] && echo "foundation_face_limited_coupled_validation: PASS" || echo "foundation_face_limited_coupled_validation: FAILED"
exit $status
