#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412 icoReactingMultiphaseInterFoam on a
# moving mesh (v1912's application has a static mesh), as the v2412
# tutorial mixerVesselAMI2D runs it:
# - the alpha solve before mesh.update(), on the previous step's relative
#   flux; then per outer corrector Y, T, U and p on the moved mesh, with gh
#   and ghf of the moved mesh;
# - the Euler ddt terms of the moving mesh (old volumes in the sources,
#   fvc::ddt(rhoCp) = (rhoCp - rhoCp0 V0/V)/dt in the T equation);
# - the pressure equation's ddtCorr(U, phi) without the face velocity Uf:
#   the old relative flux against the old U on the current faces;
# - nOuterCorrectors 2 (v2412 repeats Y, T, U and p, not the alpha solve).
#
# The case is a closed 10 mm box (20 x 20 cells) turning as a solid body at
# 5 rad/s about its centre: liquid in the lower half, vapour above, gravity,
# T rising from 373 K at the bottom to 374 K at the top, Lee evaporation
# (C 100, Tactivate 373.25 K), PIMPLE without correctPhi, 5 steps of 1e-4 s,
# every linear solver converged. OpenFOAM v1912, which CI installs, has no
# v2412, so the fields are compared with what OpenFOAM v2412 computed for
# the same case, stored gzipped in tests/multiphase/data/icoReactingMovingV2412
# (17 digits), within 1e-8 of the largest reference value (they agree to
# ~1e-11). Must-fail control: omega 5.05 rad/s must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 rewrites the stored references;
# OFRUN="<runner>" runs each OpenFOAM command as `<runner> <case dir> <cmd>`.
#
# Usage: tests/multiphase/ico_reacting_moving_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "ico_reacting_moving_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ico_reacting_moving_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/icoReactingMovingV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_IRM_TOL:-1e-8}
CMP="T p_rgh U alpha.liquid alpha.gas phi"
END=0.0005
[ -n "$MAKE_REFERENCE" ] || [ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

ofrun() {  # <case dir> <command...>
    local c=$1
    shift
    if [ -n "$OFRUN" ]; then $OFRUN "$c" "$@"; else (cd "$c" && "$@"); fi
}

header() {  # <class> <object>
    printf 'FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n' "$1" "$2"
}

banner() {
    printf '/*---------------------------------------------------------------------------*\\\n'
    printf '| =========                 |                                                 |\n'
    printf '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
    printf '|  \\\\    /   O peration     | Version:  v2412                                 |\n'
    printf '\\*---------------------------------------------------------------------------*/\n'
}

# makeCase <dir> <omega>
makeCase() {
    local c=$1 omega=$2
    rm -rf "${c:?}"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict; cat <<EOT
application icoReactingMultiphaseInterFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1e-4;
writeControl timeStep; writeInterval 5; purgeWrite 0; writeFormat ascii;
writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
runTimeModifiable no; adjustTimeStep no; maxCo 1; maxAlphaCo 1; maxAlphaDdt 1;
EOT
    } > "$c/system/controlDict"
    { header dictionary blockMeshDict; cat <<'EOT'
scale 0.001;
vertices ((-5 -5 0) (5 -5 0) (5 5 0) (-5 5 0) (-5 -5 1) (5 -5 1) (5 5 1) (-5 5 1));
blocks (hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1));
patches (
    wall walls ((3 7 6 2) (0 4 7 3) (2 6 5 1) (1 5 4 0))
    empty frontAndBack ((0 3 2 1) (4 5 6 7))
);
EOT
    } > "$c/system/blockMeshDict"
    { header dictionary dynamicMeshDict; cat <<EOT
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolver solidBody;
solidBodyMotionFunction rotatingMotion;
origin (0 0 0);
axis (0 0 1);
omega $omega;
EOT
    } > "$c/constant/dynamicMeshDict"
    { header dictionary fvSchemes; cat <<'EOT'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    "div\(phi,alpha.*\)" Gauss vanLeer;
    "div\(phir,alpha.*\)" Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    div(phi,T) Gauss upwind;
}
laplacianSchemes { default Gauss linear uncorrected; }
interpolationSchemes { default linear; }
snGradSchemes { default uncorrected; }
fluxRequired { default no; p_rgh; "alpha.*"; }
EOT
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution; cat <<'EOT'
solvers
{
    "alpha.*" { nAlphaCorr 1; nAlphaSubCycles 1; cAlphas ((liquid and gas) 1);
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(p_rgh|pcorr).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { correctPhi false; momentumPredictor yes; nCorrectors 2; nOuterCorrectors 2; nNonOrthogonalCorrectors 0;
    pRefCell 0; pRefValue 0; }
relaxationFactors { equations { ".*" 1; } }
EOT
    } > "$c/system/fvSolution"
    { header dictionary phaseProperties; cat <<'EOT'
type massTransferMultiphaseSystem;
phases (liquid gas);
liquid { type pureMovingPhaseModel; }
gas { type pureMovingPhaseModel; }
surfaceTension ( (gas and liquid) { type constant; sigma 0.005; } );
massTransferModel ( (liquid to gas) { type Lee; C 100; Tactivate 373.25; } );
EOT
    } > "$c/constant/phaseProperties"
    thermo() {  # <rho> <Cp> <Hf> <mu> <Pr>
        header dictionary thermophysicalProperties
        cat <<EOT
thermoType { type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleEnthalpy; }
mixture { specie { nMoles 1; molWeight 18.9; } equationOfState { rho $1; }
    thermodynamics { Cp $2; Hf $3; } transport { mu $4; Pr $5; } }
EOT
    }
    thermo 958.4 4216 2.26e6 959e-6 6.62 > "$c/constant/thermophysicalProperties.liquid"
    thermo 0.581 2030 0 1.26e-05 0.7 > "$c/constant/thermophysicalProperties.gas"
    { header uniformDimensionedVectorField g; echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"; } > "$c/constant/g"
    { header dictionary turbulenceProperties; echo "simulationType laminar;"; } > "$c/constant/turbulenceProperties"
    # Cell (i, j) of the 20 x 20 has its centre at ((i + 1/2) 0.5 - 5, (j + 1/2) 0.5 - 5) mm.
    python3 - "$c" <<'PY'
import sys
c = sys.argv[1]
ys = [(j + 0.5) * 5e-4 - 5e-3 for j in range(20) for i in range(20)]
def field(cls, obj, dims, internal, bcs):
    s = "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class %s;\n    object %s;\n}\n" % (cls, obj)
    s += "dimensions %s;\ninternalField %s;\nboundaryField\n{\n" % (dims, internal)
    for name, bc in bcs:
        s += "    %s { %s }\n" % (name, bc)
    return s + "    frontAndBack { type empty; }\n}\n"
def nonuniform(vals):
    return "nonuniform List<scalar> %d\n(\n%s\n)" % (len(vals), "\n".join(repr(v) for v in vals))
zg = [("walls", "type zeroGradient;")]
liquid = [1.0 if y < 0 else 0.0 for y in ys]
open(c + "/0/alpha.liquid", "w").write(field("volScalarField", "alpha.liquid", "[0 0 0 0 0 0 0]", nonuniform(liquid), zg))
open(c + "/0/alpha.gas", "w").write(field("volScalarField", "alpha.gas", "[0 0 0 0 0 0 0]",
    nonuniform([1 - a for a in liquid]), zg))
open(c + "/0/T", "w").write(field("volScalarField", "T", "[0 0 0 1 0 0 0]", nonuniform([373.5 + 100 * y for y in ys]), zg))
open(c + "/0/U", "w").write(field("volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
    [("walls", "type movingWallVelocity; value uniform (0 0 0);")]))
open(c + "/0/p_rgh", "w").write(field("volScalarField", "p_rgh", "[1 -1 -2 0 0 0 0]", "uniform 0",
    [("walls", "type fixedFluxPressure;")]))
open(c + "/0/p", "w").write(field("volScalarField", "p", "[1 -1 -2 0 0 0 0]", "uniform 0",
    [("walls", "type calculated; value uniform 0;")]))
PY
    # A runner under another user writes into the case.
    [ -z "$OFRUN" ] || chmod -R a+rwX "$c"
    if [ -n "$MAKE_REFERENCE" ]; then
        ofrun "$c" blockMesh > "$c/log.blockMesh" 2>&1 || { echo "blockMesh failed in $c"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $c"; exit 1; }
    fi
}

if [ -n "$MAKE_REFERENCE" ]; then
    rm -rf "${REF:?}"
    c="$WORK/cavity.of"
    makeCase "$c" 5
    ofrun "$c" icoReactingMultiphaseInterFoam > "$c/log.run" 2>&1 || { echo "OpenFOAM failed in $c"; exit 1; }
    mkdir -p "$REF"
    for f in $CMP; do gzip -9 -n -c "$c/$END/$f" > "$REF/$f.gz"; done
    echo "references written to $REF"
    exit 0
fi

fail=0
ref="$WORK/ref"
rm -rf "${ref:?}"
mkdir -p "$ref"
for f in $CMP; do gunzip -c "$REF/$f.gz" > "$ref/$f"; done
c="$WORK/cavity"
makeCase "$c" 5
(cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
echo "== turning box, Lee evaporation: fields at $END against OpenFOAM v2412"
python3 "$FIELDS" "$c/$END" "$ref" "$TOL" $CMP || fail=1

control() {  # <label> <omega>
    local c="$WORK/control"
    makeCase "$c" "$2"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $c"; tail -5 "$c/log.vela"; exit 1; }
    if python3 "$FIELDS" "$c/$END" "$ref" "$TOL" $CMP > /dev/null; then
        echo "  $1: the fields match the reference  FAILED"; fail=1
    else
        echo "  $1: the fields differ from the reference, as they should"
    fi
}
control "omega 5.05 rad/s" 5.05

[ $fail -eq 0 ] && echo "v2412 icoReactingMultiphaseInterFoam on a moving mesh: matches OpenFOAM v2412" ||
    { echo "v2412 icoReactingMultiphaseInterFoam on a moving mesh: FAILED"; exit 1; }
