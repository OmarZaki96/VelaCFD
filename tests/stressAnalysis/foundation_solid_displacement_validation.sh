#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's solidDisplacement solver module
# (controlDict `solver solidDisplacement;`, the form of the
# solidDisplacement/plateHole and beamEndLoad tutorials):
#   - constant/physicalProperties (rho, E, nu, Cv, kappa, alphav,
#     planeStress, thermalStress) and the PIMPLE controls
#     (compactNormalStress, accelerationFactor);
#   - one D solve per step (the module's corrector loop runs once);
#   - the steady over-relaxation D += (accelerationFactor - 1)(D - D.oldTime())
#     from the second step of a run (D.oldTime() is made by that expression);
#   - thermal stress from the solid energy equation (solver controls "e");
#   - <field>Final solver controls when the schemes are not steady.
# OpenFOAM v1912, which CI installs, has no such module, so the cases are
# compared with results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/stressAnalysis/data/foundationSolidDisplacement.
#
# Cases, on a graded 2-D plate of 24 x 12 cells fixed on the left, pulled
# and pressed on the right, with a symmetry plane below:
#   thermal  steady, plane strain, heated from the left (thermal stress),
#            compactNormalStress no, accelerationFactor 1.6; 8 steps
#   dynamic  d2dt2 Euler, plane stress, compactNormalStress yes; 8 steps
#   ramp     dynamic with the loaded pressure a Function1 of time (OpenFOAM
#            13 reads it so, uniform over the patch, and writes it back as a
#            dictionary); also restarted from its own step 4 against
#            OpenFOAM 13 restarted the same way (ref ramp-restart; OpenFOAM's
#            restart is 1e-2 off its straight run, as d2dt2 Euler starts
#            again without D_0_0). The 0.11 build refused the table and
#            stopped on the written dictionary.
# Must-fail control: the thermal case with E 1% higher must not match.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced (blockMesh, foamRun) rewrites
# the stored reference.
#
# Usage: tests/stressAnalysis/foundation_solid_displacement_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_solid_displacement_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_solid_displacement_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationSolidDisplacement"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_SOLID_DISPLACEMENT_TOL:-1e-10}
CASES="thermal dynamic ramp"

header() {  # class object
    echo "FoamFile { format ascii; class $1; object $2; }"
}

endTime() {  # case
    case $1 in
        thermal) echo 160 ;;
        dynamic|ramp) echo 1.6e-05 ;;
    esac
}

fieldsOf() {  # case
    case $1 in
        thermal) echo "D T sigma sigmaEq" ;;
        dynamic|ramp) echo "D sigma sigmaEq" ;;
    esac
}

makeCase() {  # dir case
    local c=$1 k=$2 dt steady thermal plane compact acc
    case $k in
        thermal) dt=20; steady=steadyState; thermal=yes; plane=no; compact=no; acc=1.6 ;;
        dynamic|ramp) dt=2e-06; steady=Euler; thermal=no; plane=yes; compact=yes; acc=1 ;;
    esac
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.01;
vertices
(
    (0 0 -0.5) (10 0 -0.5) (10 4 -0.5) (0 4 -0.5)
    (0 0 0.5) (10 0 0.5) (10 4 0.5) (0 4 0.5)
);
blocks ( hex (0 1 2 3 4 5 6 7) (24 12 1) simpleGrading (0.5 2 1) );
boundary
(
    fixed { type patch; faces ((0 4 7 3)); }
    loaded { type patch; faces ((1 2 6 5)); }
    top { type patch; faces ((3 7 6 2)); }
    bottom { type symmetryPlane; faces ((0 1 5 4)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver solidDisplacement;
startFrom startTime; startTime 0; stopAt endTime; endTime $(endTime "$k"); deltaT $dt;
writeControl timeStep; writeInterval $([ "$k" = ramp ] && echo 4 || echo 8);
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 10;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<EOF
ddtSchemes { default Euler; }
d2dt2Schemes { default $steady; }
gradSchemes { default leastSquares; }
divSchemes { default none; div(sigmaD) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default none; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<EOF
solvers
{
    "(D|e)(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { compactNormalStress $compact; accelerationFactor $acc; }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties
      cat <<EOF
rho { type uniform; value 7854; }
nu { type uniform; value 0.3; }
E { type uniform; value 2e+11; }
Cv { type uniform; value 434; }
kappa { type uniform; value 60.5; }
alphav { type uniform; value 1.1e-05; }
planeStress $plane;
thermalStress $thermal;
EOF
    } > "$c/constant/physicalProperties"
    { header volVectorField D
      cat <<'EOF'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    fixed { type fixedValue; value uniform (0 0 0); }
    loaded { type tractionDisplacement; traction uniform (2e+07 -5e+06 0); pressure uniform 1e+06; value uniform (0 0 0); }
    top { type tractionDisplacement; traction uniform (0 0 0); pressure uniform 0; value uniform (0 0 0); }
    bottom { type symmetryPlane; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/D"
    [ "$k" = ramp ] && sed -i 's/pressure uniform 1e+06;/pressure table ((0 0) (1.6e-05 3e+06));/' "$c/0/D"
    { header volScalarField T
      cat <<'EOF'
dimensions [0 0 0 1 0 0 0];
internalField uniform 300;
boundaryField
{
    fixed { type fixedValue; value uniform 400; }
    loaded { type fixedValue; value uniform 300; }
    top { type zeroGradient; }
    bottom { type symmetryPlane; }
    frontAndBack { type empty; }
}
EOF
    } > "$c/0/T"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for k in $CASES; do
        g=$WORK/gen-$k
        rm -rf "${g:?}"; makeCase "$g" "$k"
        (cd "$g" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
        mkdir -p "$REF/$k"
        for f in $(fieldsOf "$k"); do gzip -9 -n -c "$g/$(endTime "$k")/$f" > "$REF/$k/$f.gz"; done
    done
    g=$WORK/gen-ramp
    sed -i 's/^startFrom startTime;/startFrom latestTime;/' "$g/system/controlDict"
    rm -rf "${g:?}/1.6e-05"
    (cd "$g" && foamRun > log.restart 2>&1)
    mkdir -p "$REF/ramp-restart"
    for f in $(fieldsOf ramp); do gzip -9 -n -c "$g/1.6e-05/$f" > "$REF/ramp-restart/$f.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # dir case [reference dir name]
    local c=$1 k=$2 rn=${3:-$2} r=$WORK/ref-${3:-$2} f
    rm -rf "${r:?}"; mkdir -p "$r"
    for f in $(fieldsOf "$k"); do gunzip -c "$REF/$rn/$f.gz" > "$r/$f"; done
    # shellcheck disable=SC2046
    python3 "$FIELDS" "$r" "$c/$(endTime "$k")" "$TOL" $(fieldsOf "$k")
}

fail=0
for k in $CASES; do
    c=$WORK/$k
    rm -rf "${c:?}"; makeCase "$c" "$k"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $k (see $c/log.vela)"; exit 1; }
    if compare "$c" "$k"; then echo "PASS $k"; else echo "FAIL $k"; fail=1; fi
done

# Restart: ramp from its own time 8e-06 (written pressure dictionary).
c=$WORK/ramp
sed -i 's/^startFrom startTime;/startFrom latestTime;/' "$c/system/controlDict"
rm -rf "${c:?}/1.6e-05" "${c:?}/1.2e-05"
(cd "$c" && "$BUILD/vela" -strict > log.restart 2>&1) || { echo "vela restart failed for ramp (see $c/log.restart)"; exit 1; }
if compare "$c" ramp ramp-restart; then echo "PASS ramp restarted at 8e-06"; else echo "FAIL ramp restarted at 8e-06"; fail=1; fi

# Must-fail control: the thermal case with E 1% higher.
ctl=$WORK/control
rm -rf "${ctl:?}"; makeCase "$ctl" thermal
sed -i 's/E { type uniform; value 2e+11; }/E { type uniform; value 2.02e+11; }/' "$ctl/constant/physicalProperties"
(cd "$ctl" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { echo "vela failed for control"; exit 1; }
if compare "$ctl" thermal > "$ctl/compare.log" 2>&1; then
    echo "FAIL control: E 1% higher matched"; fail=1
else
    echo "PASS control (differs as required)"
fi

[ $fail = 0 ] && echo "foundationSolidDisplacement: all cases passed" || { echo "foundationSolidDisplacement: FAILED"; exit 1; }
