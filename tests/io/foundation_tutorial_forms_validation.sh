#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 case forms found by the OpenFOAM 13
# tutorial sweep, against stored OpenFOAM 13 results:
#   tank  incompressibleVoF in a 2-D closed tank moved by dynamicMeshDict
#         `mover { type motionSolver; motionSolver solidBody; cellZone all;
#         solidBodyMotionFunction SDA; lambda ...; }`, with `contactAngle`
#         walls (theta0, limit gradient), 2 steps;
#   tank6dof the tank moved by `solidBodyMotionFunction sixDoFMotion` with
#         translation and rotation tables read from one tuple file through
#         `columns (0 1)` and `(0 2)`, 2 steps;
#   basin the same tank at rest with `nSubCycles polynomial (1 40)` (alpha
#         sub-cycles from the interface Courant number), 6 steps;
#   mrf   incompressibleFluid in a 2-D annulus with an MRF zone from
#         constant/zonesGenerator (cylinder) and an `MRFnoSlip` rotor, 4 steps;
#   srf   the annulus with `cellZone all` and an `MRFFreestreamVelocity` /
#         `freestreamPressure` outer boundary (rotor2DSRF form), 4 steps;
#   mrfSteady the mrf annulus steady (steadyState ddt) with the PIMPLE loop
#         of 2 outer and 2 pressure correctors (OpenFOAM 13 runs PIMPLE, not
#         SIMPLE, simpleRushtonMRF form) and fixedFluxExtrapolatedPressure
#         walls: HbyA keeps its extrapolated value on the MRFnoSlip rotor, so
#         the relative flux there (phiHbyA - Omega x r . Sf, which OpenFOAM
#         13 does not zero) sets the pressure gradient, 3 iterations.
# Laminar, tight linear solvers, stored OpenFOAM 13 blockMesh points.
# Must-fail controls: theta0 60 -> 61 (tank, basin), heave 1 mm -> 2 mm
# (tank6dof), omega 20 -> 20.2 (mrf, srf, mrfSteady).
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/io/foundation_tutorial_forms_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_tutorial_forms_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_tutorial_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationTutorialForms"
FIELDS="$HERE/../solvers/compare_fields.py"
# The basin's air next to the interface amplifies round-off over 6 steps
# (7e-9 in U; the theta0 control moves U by 5e-4).
tol() { if [ "$1" = basin ]; then echo "${VELA_TUTORIAL_FORMS_TOL:-1e-7}"; else echo "${VELA_TUTORIAL_FORMS_TOL:-1e-9}"; fi; }
CASES=${VELA_TUTORIAL_FORMS_CASES:-tank tank6dof basin mrf srf mrfSteady}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

endTime() { case $1 in mrf|srf) echo 0.004 ;; mrfSteady) echo 3 ;; tank|tank6dof) echo 0.0001 ;; *) echo 0.0003 ;; esac; }
isMrf() { [ "$1" = mrf ] || [ "$1" = srf ] || [ "$1" = mrfSteady ]; }
names() { isMrf "$1" && echo "U p phi" || echo "U p_rgh p alpha.water phi"; }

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

controlDict() {  # dir solver dt end
    { header dictionary controlDict
      cat <<EOF2
solver $2;
startFrom startTime; startTime 0; stopAt endTime; endTime $4; deltaT $3;
writeControl runTime; writeInterval $4; purgeWrite 0;
writeFormat ascii; writePrecision 17; writeCompression off;
timeFormat general; timePrecision 8; runTimeModifiable false; adjustTimeStep no;
EOF2
    } > "$1/system/controlDict"
}

setUpTank() {  # dir theta0 tank|basin
    local c=$1
    # Tank in the y-z plane (x empty): SDA sways in y and heaves in z. Roll
    # stays off: on a rotating mesh OpenFOAM 13 differs from v1912 (and Vela)
    # by about 1e-5 in the air next to the contact line, for reasons not
    # yet found.
    { header dictionary blockMeshDict
      cat <<'EOF2'
convertToMeters 1;
vertices ( (0 0 0) (0 0.1 0) (0 0.1 0.1) (0 0 0.1) (0.01 0 0) (0.01 0.1 0) (0.01 0.1 0.1) (0.01 0 0.1) );
blocks ( hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1) );
boundary
(
    walls { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF2
    } > "$c/system/blockMeshDict"
    controlDict "$c" incompressibleVoF 5e-5 "$(endTime "$3")"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss upwind;
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    alpha.water { nCorrectors 1; nSubCycles SUBCYCLES; MULESCorr no; }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 3; nNonOrthogonalCorrectors 0;
    correctPhi no; pRefPoint (0.005 0.0512 0.0913); pRefValue 0;
}
EOF2
    } > "$c/system/fvSolution"
    # With interface compression on a moving mesh, OpenFOAM 13's alpha
    # differs from v1912 (and Vela) by about 1e-8 from the second step with
    # a non-zero flux, for reasons not yet found: the moving tank keeps one
    # sub-cycle and runs 2 steps.
    if [ "$3" = basin ]; then sub="polynomial (1 40)"; else sub=1; fi
    sed -i "s/SUBCYCLES/$sub/" "$c/system/fvSolution"
    { header dictionary phaseProperties; printf 'phases (water air);\nsigma 0.07;\n'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; printf 'viscosityModel constant;\nnu 1e-06;\nrho 1000;\n'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; printf 'viscosityModel constant;\nnu 1.48e-05;\nrho 1;\n'; } \
        > "$c/constant/physicalProperties.air"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 -9.81);\n'; } \
        > "$c/constant/g"
    local theta=$2
    if [ "$3" = tank6dof ]; then
        # The control changes the heave, not the contact angle. Rotation
        # stays 0 (see the roll note above); its column is still read.
        theta=60
        { header dictionary dynamicMeshDict
          cat <<'EOF2'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction sixDoFMotion;
    CofG (0.005 0.05 0.05);
    translation { type table; file "$FOAM_CASE/constant/6DoF.dat"; columns (0 1); }
    rotation { type table; file "$FOAM_CASE/constant/6DoF.dat"; columns (0 2); }
}
EOF2
        } > "$c/constant/dynamicMeshDict"
        printf '3\n(\n(0 (0 0 0) (0 0 0))\n(4e-5 (0 0.0004 %s) (0 0 0))\n(0.001 (0 0.003 0.002) (0 0 0))\n)\n' \
            "$(python3 -c "print(1e-3 * ($2 - 59))")" > "$c/constant/6DoF.dat"
    else
    { header dictionary dynamicMeshDict
      cat <<'EOF2'
mover
{
    type motionSolver;
    libs ("libfvMotionSolvers.so");
    motionSolver solidBody;
    cellZone all;
    solidBodyMotionFunction SDA;
    CofG (0.005 0.05 0.05);
    lambda 2;
    rollAmax 0;
    rollAmin 0;
    heaveA 0.002;
    swayA 0.002;
    Q 2;
    Tp 0.05;
    Tpn 0.04;
    dTi 0.059;
    dTp -0.001;
}
EOF2
    } > "$c/constant/dynamicMeshDict"
    fi
    # Water below a tilted surface z = 0.04 + 0.2 y, smeared over a cell (cells
    # numbered y fastest), so that the interface Courant number sets the sub-cycles.
    local alpha
    alpha=$(python3 -c '
n = 20; h = 0.1 / n
v = ["%.6g" % min(1, max(0, 0.5 + (0.04 + 0.2 * (i + 0.5) * h - (j + 0.5) * h) / h)) for j in range(n) for i in range(n)]
print("nonuniform List<scalar> %d (%s)" % (len(v), " ".join(v)))')
    field "$c/0/alpha.water" volScalarField '[0 0 0 0 0 0 0]' "$alpha" \
        "walls { type contactAngle; theta0 $theta; limit gradient; value uniform 0; }"
    if [ "$3" = basin ]; then
        rm "$c/constant/dynamicMeshDict"
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'walls { type noSlip; }'
    else
        field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'walls { type movingWallVelocity; value uniform (0 0 0); }'
    fi
    field "$c/0/p_rgh" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'walls { type fixedFluxPressure; value uniform 0; }'
    field "$c/0/p" volScalarField '[1 -1 -2 0 0 0 0]' 'uniform 0' 'walls { type calculated; value uniform 0; }'
}

setUpMrf() {  # dir omega
    local c=$1
    # 2-D annulus (rotor r = 0.02, stator r = 0.1) in four quarter blocks.
    { header dictionary blockMeshDict
      python3 -c '
import math
ri, ro, h = 0.02, 0.1, 0.01
def pt(r, a, z): return "(%.17g %.17g %g)" % (r * math.cos(a), r * math.sin(a), z)
q = [0.5 * math.pi * k for k in range(4)]
v = [pt(ri, a, 0) for a in q] + [pt(ro, a, 0) for a in q]
v += [pt(ri, a, h) for a in q] + [pt(ro, a, h) for a in q]
print("convertToMeters 1;\nvertices (\n" + "\n".join(v) + "\n);")
blocks, edges, rotor, stator, fb = [], [], [], [], []
for k in range(4):
    i0, i1, o0, o1 = k, (k + 1) % 4, 4 + k, 4 + (k + 1) % 4
    blocks.append("hex (%d %d %d %d %d %d %d %d) (10 10 1) simpleGrading (1 1 1)"
                  % (i0, o0, o1, i1, i0 + 8, o0 + 8, o1 + 8, i1 + 8))
    m = 0.5 * math.pi * (k + 0.5)
    for z, s in ((0, 0), (h, 8)):
        edges.append("arc %d %d %s" % (i0 + s, i1 + s, pt(ri, m, z)))
        edges.append("arc %d %d %s" % (o0 + s, o1 + s, pt(ro, m, z)))
    rotor.append("(%d %d %d %d)" % (i0, i0 + 8, i1 + 8, i1))
    stator.append("(%d %d %d %d)" % (o0, o1, o1 + 8, o0 + 8))
    fb.append("(%d %d %d %d)" % (i0, i1, o1, o0))
    fb.append("(%d %d %d %d)" % (i0 + 8, o0 + 8, o1 + 8, i1 + 8))
print("blocks (\n" + "\n".join(blocks) + "\n);")
print("edges (\n" + "\n".join(edges) + "\n);")
print("boundary\n(\n    rotor { type wall; faces (%s); }\n    stator { type wall; faces (%s); }\n"
      "    frontAndBack { type empty; faces (%s); }\n);" % (" ".join(rotor), " ".join(stator), " ".join(fb)))'
    } > "$c/system/blockMeshDict"
    controlDict "$c" incompressibleFluid 1e-3 "$(endTime mrf)"
    { header dictionary fvSchemes
      cat <<'EOF2'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linear; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF2
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; printf 'viscosityModel constant;\nnu 1e-04;\n'; } > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; printf 'simulationType laminar;\n'; } > "$c/constant/momentumTransport"
    { header dictionary zonesGenerator
      printf 'rotor\n{\n    type cylinder;\n    zoneType cell;\n    point1 (0 0 -1);\n    point2 (0 0 1);\n    radius 0.05;\n}\n'
    } > "$c/constant/zonesGenerator"
    { header dictionary MRFProperties
      printf 'MRF\n{\n    cellZone rotor;\n    origin (0 0 0);\n    axis (0 0 1);\n    omega %s;\n}\n' "$2"
    } > "$c/constant/MRFProperties"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (0 0 0)' 'rotor { type MRFnoSlip; }' 'stator { type noSlip; }'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' '"(rotor|stator)" { type zeroGradient; }'
}

setUpSrf() {  # dir omega
    local c=$1
    # The mrf annulus as in incompressibleFluid/rotor2DSRF: every cell
    # rotates (`cellZone all`), the stator is a freestream whose velocity
    # turns with the frame (MRFFreestreamVelocity), so its faces take the
    # relative flux.
    setUpMrf "$c" "$2"
    { header dictionary MRFProperties
      printf 'MRF\n{\n    cellZone all;\n    origin (0 0 0);\n    axis (0 0 1);\n    omega %s;\n}\n' "$2"
    } > "$c/constant/MRFProperties"
    rm -f "$c/constant/zonesGenerator"
    sed -i 's/div(phi,U) Gauss linear/div(phi,U) Gauss linearUpwind grad(U)/' "$c/system/fvSchemes"
    field "$c/0/U" volVectorField '[0 1 -1 0 0 0 0]' 'uniform (1 0 0)' 'rotor { type MRFnoSlip; }' \
        'stator { type MRFFreestreamVelocity; freestreamValue0 (1 0 0); freestreamValue uniform (1 0 0); }'
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'rotor { type zeroGradient; }' \
        'stator { type freestreamPressure; freestreamValue uniform 0; }'
}

setUpMrfSteady() {  # dir omega
    local c=$1
    setUpMrf "$c" "$2"
    controlDict "$c" incompressibleFluid 1 "$(endTime mrfSteady)"
    sed -i 's/default Euler;/default steadyState;/' "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF2'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
EOF2
    } > "$c/system/fvSolution"
    # (A fixed stator pressure: the rotor's extrapolated HbyA leaves a net
    # boundary flux that adjustPhi cannot remove from a closed domain.)
    field "$c/0/p" volScalarField '[0 2 -2 0 0 0 0]' 'uniform 0' 'rotor { type fixedFluxExtrapolatedPressure; }' \
        'stator { type fixedValue; value uniform 0; }'
}

setUp() {  # dir case control
    rm -rf "$1"; mkdir -p "$1/0" "$1/constant" "$1/system"
    if [ "$2" = mrf ]; then setUpMrf "$1" "${3:-20}"
    elif [ "$2" = mrfSteady ]; then setUpMrfSteady "$1" "${3:-20}"
    elif [ "$2" = srf ]; then setUpSrf "$1" "${3:-20}"; else setUpTank "$1" "${3:-60}" "$2"; fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        rm -rf "${REF:?}/$k"; mkdir -p "$REF/$k"
        setUp "$WORK/ref-$k" "$k"
        (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1) ||
            { tail -20 "$WORK/ref-$k/log.foamRun"; echo "OpenFOAM failed ($k)"; exit 1; }
        for f in $(names "$k"); do gzip -9 -n -c "$WORK/ref-$k/$(endTime "$k")/$f" > "$REF/$k/$f.gz"; done
        gzip -9 -n -c "$WORK/ref-$k/constant/polyMesh/points" > "$REF/$k/points.gz"
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runVela() {  # dir case
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        gunzip -c "$REF/$2/points.gz" > constant/polyMesh/points && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

fail=0
for k in $CASES; do
    e=$(endTime "$k")
    r="$WORK/reference-$k/$e"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in $(names "$k"); do gunzip -c "$REF/$k/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$k" "$k"
    runVela "$WORK/case-$k" "$k"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/case-$k/$e" "$r" "$(tol "$k")" $(names "$k"); then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    if isMrf "$k"; then ctl=20.2; else ctl=61; fi  # tank6dof: heave 2 mm
    setUp "$WORK/control-$k" "$k" "$ctl"
    runVela "$WORK/control-$k" "$k"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/control-$k/$e" "$r" "$(tol "$k")" $(names "$k") > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED ($k): the comparison cannot see the change"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done
# mrf restarted decomposed: the run written at half time, decomposed on 2
# processors and restarted with -parallel, must give the uninterrupted run.
# The restart reads the MRF zone's patch types from each processor's start
# time (VelaCFD read the case root's and stopped: "cannot find file 0.002/U")
# and the face velocity Uf. Control: omega 20 -> 20.2 for the restarted
# half (after the decomposition) must FAIL.
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
if [[ " $CASES " == *" mrf "* ]]; then
    e=$(endTime mrf); h=0.002
    for v in par par-control; do
        c="$WORK/$v-mrf"
        setUp "$c" mrf
        sed -i "s/writeInterval $e;/writeInterval $h;/" "$c/system/controlDict"
        runVela "$c" mrf
        cp -r "$c/$e" "$c/straight-$e"; rm -rf "${c:?}/$e"
        sed -i "s/startFrom startTime;/startFrom latestTime;/" "$c/system/controlDict"
        { header dictionary decomposeParDict
          echo "numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); }"
        } > "$c/system/decomposeParDict"
        (cd "$c" && "$BUILD/vela" decomposePar -latestTime > log.decomposePar 2>&1) ||
            { tail -n 20 "$c/log.decomposePar"; exit 1; }
        rm -rf "${c:?}/$h"  # only the processors hold the start time, as after a decomposed run
        [ "$v" = par-control ] && sed -i "s/omega 20;/omega 20.2;/" "$c/constant/MRFProperties"
        (cd "$c" && $MPIRUN -np 2 "$BUILD/vela" -strict -parallel > log.parallel 2>&1 &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 20 "$c"/log.parallel "$c"/log.reconstructPar; exit 1; }
        # shellcheck disable=SC2046
        if python3 "$FIELDS" "$c/$e" "$c/straight-$e" 1e-9 $(names mrf) > "$c/compare.log" 2>&1; then
            [ "$v" = par ] && echo "PASS mrf decomposed restart" ||
                { cat "$c/compare.log"; echo "must-fail control PASSED (mrf decomposed restart, omega 20.2)"; fail=1; }
        else
            [ "$v" = par ] && { cat "$c/compare.log"; echo "FAIL mrf decomposed restart"; fail=1; } ||
                echo "PASS must-fail control (mrf decomposed restart, omega 20.2)"
        fi
    done
fi
[ "$fail" = 0 ] && echo "== foundation tutorial forms validation: PASS" ||
    { echo "== foundation tutorial forms validation: FAIL"; exit 1; }
