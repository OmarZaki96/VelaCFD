#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of kinematicParcelFoam (OpenFOAM v2412: pimpleFoam with a
# two-way coupled kinematic cloud). OpenFOAM v1912, which CI installs, has no
# such application, so the coupled cases are compared with a reference that
# OpenFOAM v2412's kinematicParcelFoam computed for the same case, stored in
# tests/lagrangian/data/kinematicParcel (carrier U, p, phi and the parcels'
# positions and velocities at the end time, 17 digits).
#
# Case: a 0.4 x 0.1 x 0.1 m duct (12 x 4 x 3 cells), laminar air (nu 1e-5,
# rhoInf 1.2) entering at 0.5 m/s; 32 parcels of 2000 water-density 1 mm
# particles injected at t = 0 with (0.3 0.2 0) m/s, sphere drag and gravity,
# rebounding walls, momentum coupling semi-implicit; 50 steps of 4 ms.
#
# Cases:
#   coupled   fresh run to 0.2 s vs the v2412 reference
#   restart   restarted at 0.1 s from VelaCFD's own output vs the reference
#   carrier   cloud inactive: kinematicParcelFoam must equal v1912's
#             pimpleFoam on the same case (run live)
#   forms     the coupled run's written forms at 0.2 against v2412's
#             (forms.gz): the file lists, phi's header ("oriented"), the
#             cloud's kinematicCloud:rhokTrans and UCorrect, and the
#             uniform and positions list layouts
# Must-fail control: `coupled no` (one-way) against the reference must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/lagrangian/kinematic_parcel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "kinematic_parcel_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: kinematic_parcel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/kinematicParcel"
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/compare_cloud.py"
TOL=${VELA_KP_TOL:-1e-10}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

makeCase() {  # dir
    local c=$1
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<'EOF'
convertToMeters 0.1;
vertices ((0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 1) (4 0 1) (4 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) (12 4 3) simpleGrading (1 1 1));
boundary (
 inlet { type patch; faces ((0 4 7 3)); }
 outlet { type patch; faces ((1 2 6 5)); }
 walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<'EOF'
application kinematicParcelFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.2; deltaT 0.004;
writeControl timeStep; writeInterval 25; writeFormat ascii; writePrecision 17;
timeFormat general; timePrecision 8; adjustTimeStep no;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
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
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    } > "$c/system/fvSolution"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField { inlet { type fixedValue; value uniform (0.5 0 0); } outlet { type zeroGradient; } walls { type noSlip; } }
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField { inlet { type zeroGradient; } outlet { type fixedValue; value uniform 0; } walls { type zeroGradient; } }
EOF
    } > "$c/0/p"
    { header dictionary transportProperties
      echo "transportModel Newtonian; nu 1e-05; rhoInf 1.2;"
    } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties
      echo "simulationType laminar;"
    } > "$c/constant/turbulenceProperties"
    { header uniformDimensionedVectorField g
      echo "dimensions [0 1 -2 0 0 0 0]; value (0 -9.81 0);"
    } > "$c/constant/g"
    { header vectorField kinematicCloudPositions
      python3 - <<'PY'
print("(")
for i in range(4):
    for j in range(4):
        for k in range(2):
            print("(%.4f %.4f %.4f)" % (0.0213 + 0.0123 * i, 0.0217 + 0.0187 * j, 0.0313 + 0.0371 * k))
print(")")
PY
    } > "$c/constant/kinematicCloudPositions"
    { header dictionary kinematicCloudProperties
      cat <<'EOF'
solution
{
    active          true;
    coupled         yes;
    transient       yes;
    cellValueSourceCorrection off;
    maxCo           0.3;
    sourceTerms { schemes { U semiImplicit 1; } }
    interpolationSchemes { rho cell; U cellPoint; muc cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 1000; }
subModels
{
    particleForces { sphereDrag; gravity; }
    injectionModels
    {
        model1
        {
            type            manualInjection;
            massTotal       0;
            parcelBasisType fixed;
            nParticle       2000;
            SOI             0;
            positionsFile   "kinematicCloudPositions";
            U0              (0.3 0.2 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value 1e-3; } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; }
    stochasticCollisionModel none;
    surfaceFilmModel none;
}
cloudFunctions {}
EOF
    } > "$c/constant/kinematicCloudProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
}

# Puts v2412's banner in front of a case file.
v2412Banner() {
    { printf '%s\n' '/*--------------------------------*- C++ -*----------------------------------*\' \
        '| =========                 |                                                 |' \
        '| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |' \
        '|  \\    /   O peration     | Version:  v2412                                 |' \
        '|   \\  /    A nd           | Website:  www.openfoam.com                      |' \
        '|    \\/     M anipulation  |                                                 |' \
        '\*---------------------------------------------------------------------------*/'
      cat "$1"; } > "$1.new" && mv "$1.new" "$1"
}

# The written forms of a time directory (from FoamFile on): the listings,
# phi up to its internalField, and whole small files.
forms() {
    (cd "$1" && {
        echo "== listing"; find . -type f | grep -v '/uniform/' | sort
        echo "== phi"; sed -n '/^FoamFile/,/^internalField/p' phi
        for f in kinematicCloud:rhokTrans lagrangian/kinematicCloud/UCorrect lagrangian/kinematicCloud/active; do
            echo "== $f"; sed -n '/^FoamFile/,$p' "$f"
        done
        echo "== positions"; sed -n '/^FoamFile/,/^(/p' lagrangian/kinematicCloud/positions
    })
}

base="$WORK/base"
rm -rf "${base:?}"
makeCase "$base"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v kinematicParcelFoam >/dev/null || { echo "source OpenFOAM v2412 first"; exit 1; }
    of="$WORK/v2412"
    rm -rf "${of:?}"; cp -r "$base" "$of"
    (cd "$of" && kinematicParcelFoam > log.kinematicParcelFoam 2>&1)
    rm -rf "${REF:?}"; mkdir -p "$REF/lagrangian/kinematicCloud"
    cp "$of/0.2/U" "$of/0.2/p" "$of/0.2/phi" "$REF/"
    for f in U positions origId d age; do cp "$of/0.2/lagrangian/kinematicCloud/$f" "$REF/lagrangian/kinematicCloud/"; done
    forms "$of/0.2" | gzip -9n > "$REF/forms.gz"
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "$WM_PROJECT_VERSION"))"
    exit 0
fi

command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), work dir: $WORK"

fail=0
compare() {  # name time-dir
    echo "-- $1"
    if python3 "$FIELDS" "$2" "$REF" "$TOL" U p phi &&
       python3 "$CLOUD" "$REF/lagrangian/kinematicCloud" "$2/lagrangian/kinematicCloud" "$TOL" positions,U,d,age; then
        echo "$1: PASS"
    else
        echo "$1: FAIL"; return 1
    fi
}

run=$WORK/coupled
rm -rf "${run:?}"; cp -r "$base" "$run"
(cd "$run" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed"; tail -20 "$run/log.vela"; exit 1; }
compare coupled "$run/0.2" || fail=1
# (forms: the case marked as a v2412 case, by its controlDict banner, so
# that VelaCFD writes v2412's forms.)
fm=$WORK/forms
rm -rf "${fm:?}"; cp -r "$base" "$fm"
v2412Banner "$fm/system/controlDict"
(cd "$fm" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela forms run failed"; tail -20 "$fm/log.vela"; exit 1; }
if cmp -s <(forms "$fm/0.2") <(zcat "$REF/forms.gz"); then
    echo "forms: PASS"
else
    diff <(forms "$fm/0.2") <(zcat "$REF/forms.gz") | head -20; echo "forms: FAIL"; fail=1
fi

rst=$WORK/restart
rm -rf "${rst:?}"; cp -r "$base" "$rst"
cp -r "$run/0.1" "$rst/"
sed -i 's/startTime 0;/startTime 0.1;/' "$rst/system/controlDict"
(cd "$rst" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela restart failed"; tail -20 "$rst/log.vela"; exit 1; }
compare restart "$rst/0.2" || fail=1

ctl=$WORK/oneWay
rm -rf "${ctl:?}"; cp -r "$base" "$ctl"
sed -i 's/coupled         yes;/coupled         no;/' "$ctl/constant/kinematicCloudProperties"
(cd "$ctl" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela control failed"; exit 1; }
if compare "control (coupled no)" "$ctl/0.2" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"; echo "must-fail control PASSED: the comparison cannot see the coupling"; fail=1
else
    echo "must-fail control: FAIL as required"
fi

car=$WORK/carrier
rm -rf "${car:?}"; cp -r "$base" "$car"
sed -i 's/active          true;/active          false;/' "$car/constant/kinematicCloudProperties"
ofc=$WORK/carrierOpenFOAM
rm -rf "${ofc:?}"; cp -r "$car" "$ofc"
rm -f "$ofc/constant/kinematicCloudProperties" "$ofc/constant/kinematicCloudPositions"
sed -i 's/application kinematicParcelFoam;/application pimpleFoam;/' "$ofc/system/controlDict"
(cd "$ofc" && pimpleFoam > log.pimpleFoam 2>&1) || { echo "pimpleFoam failed"; tail -20 "$ofc/log.pimpleFoam"; exit 1; }
(cd "$car" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela carrier failed"; tail -20 "$car/log.vela"; exit 1; }
echo "-- carrier (cloud inactive) vs v1912 pimpleFoam"
if python3 "$FIELDS" "$car/0.2" "$ofc/0.2" "$TOL" U p phi; then echo "carrier: PASS"; else echo "carrier: FAIL"; fail=1; fi

[ $fail = 0 ] && echo "kinematicParcelFoam validation: PASS" || { echo "kinematicParcelFoam validation: FAIL"; exit 1; }
