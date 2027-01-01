#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for MRF zones in the interFoam family: VelaCFD (`vela`)
# against real OpenFOAM v1912 solvers. Each box case is the physics of a
# v1912 tutorial on a 32x32 Cartesian box (1 x 1 m, 2-D) whose lower-left
# quarter is an MRF zone (omega 4 rad/s about its centre): the bottom wall
# ("rotor") rotates with the zone where it bounds it, the other walls
# ("stator") are nonRotatingPatches, and the liquid's free surface crosses
# the zone boundary.
#   interFoamBox           interFoam mixerVessel2D physics, 0.2 s
#   interIsoBox            the same with interIsoFoam (isoAdvector), 0.2 s
#   multiphaseInterBox     multiphaseInterFoam mixerVessel2D (4 layered
#                          phases, closed box: pRefCell), 0.1 s
#   multiphaseInterEnergyBox  the same with the tutorial's energyTransport
#                          function object and viscousDissipation fvOption
#                          (T compared as T - 300; its control also switches
#                          the dissipation off)
#   driftFluxBox           driftFluxFoam RAS mixerVessel2D (sludge, kEpsilon)
#   interMixingBox         interMixingFoam damBreak physics (three phases,
#                          no surface tension), 0.1 s
#   compressibleInterBox   compressibleInterFoam depthCharge2D physics
#                          (no MRF.correctBoundaryVelocity in v1912), 0.05 s
#   mixerVessel2D          the interFoam tutorial itself, two steps of 1e-4 s
#   multiphaseInterMovingBox  multiphaseInterBox without the MRF zone on a
#                          moving mesh (solid-body oscillatingLinearMotion,
#                          movingWallVelocity walls; v1912's
#                          multiphaseInterFoam reads dynamicMeshDict), 0.05 s
#   multiphaseInterDeformingBox  the same box on a deforming mesh (bottom
#                          wall points sliding, displacementLaplacian;
#                          controls: old fractions unscaled, full-step
#                          sub-cycle volumes), 0.02 s
# The v1912 tutorials on the curved mixerVessel2D mesh do not run in the
# Debian v1912 build: its tensor & vector product (fvc::reconstruct) writes
# into its own input in odd cells, and the velocities blow up within the
# first steps. The mixerVessel2D case therefore runs VelaCFD with
# VELA_EMULATE_V1912_ALIASING=1 (validation only) for the two steps that
# OpenFOAM completes; on the Cartesian boxes the product is exact in both.
# Fixed time steps; linear solvers converged to round-off (tolerance 1e-15,
# relTol 0). U, p_rgh, p, phi and the phase fractions (plus the model fields)
# are compared to 1e-9 of their largest reference values (compressible: 1e-8).
# VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with omega raised by 0.1%
# in the VelaCFD copy and must FAIL. A determinism gate runs interFoamBox to
# 0.05 s twice with binary output and requires identical bytes; its control
# changes omega by one unit in the last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/inter_mrf_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_mrf_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interFoam >/dev/null || { echo "OpenFOAM is not sourced (interFoam not found)"; exit 1; }
command -v m4 >/dev/null || { echo "m4 is needed for the mixerVessel2D mesh"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/mixerVessel2D" ]; then TUT=$d/multiphase; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v interFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }

hdr() { printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"; }

# copyTutorial src dst: the tutorial's files (0.orig -> 0, *.orig fields
# restored, uncompressed), without its mesh scripts.
copyTutorial() {
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    (cd "$2" && gunzip -f -r . 2>/dev/null || true)
    if [ -d "$2/0.orig" ]; then rm -rf "$2/0" && mv "$2/0.orig" "$2/0"; fi
    for f in "$2"/0/*.orig; do [ -e "$f" ] && mv "$f" "${f%.orig}"; done
    rm -rf "$2/constant/polyMesh" "$2/Allrun" "$2/Allclean" "$2/makeMesh"
}

# controls dir dt endTime writeInterval: fixed time steps, ASCII output at
# full precision, linear solvers to round-off.
controls() {
    local cd="$1/system/controlDict"
    sed -i -e "s/^deltaT .*/deltaT $2;/" -e "s/^endTime .*/endTime $3;/" \
        -e "s/^adjustTimeStep .*/adjustTimeStep no;/" -e "s/^writeControl .*/writeControl timeStep;/" \
        -e "s/^writeInterval .*/writeInterval $4;/" -e "s/^writePrecision .*/writePrecision 17;/" \
        -e "s/^writeFormat .*/writeFormat ascii;/" -e "s/^writeCompression .*/writeCompression off;/" \
        -e "s/^runTimeModifiable .*/runTimeModifiable false;/" "$cd"
    python3 - "$1/system/fvSolution" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r'tolerance\s+[0-9.e+-]+;', 'tolerance 1e-15;', s)
s = re.sub(r'relTol\s+[0-9.e+-]+;', 'relTol 0;', s)
s = re.sub(r'(preconditioner\s+DIC;)', r'\1 maxIter 5000;', s)
open(p, 'w').write(s)
EOF
}

# boxMesh dir setFieldsBody: the Cartesian box with the MRF zone, the MRF
# zone settings, and the phase fractions.
boxMesh() {
    local d=$1
    { hdr dictionary blockMeshDict; cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 0.1) (1 0 0.1) (1 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (32 32 1) simpleGrading (1 1 1));
boundary
(
    rotor { type wall; faces ((1 5 4 0)); }
    stator { type wall; faces ((3 7 6 2) (0 4 7 3) (2 6 5 1)); }
    front { type empty; faces ((0 3 2 1)); }
    back { type empty; faces ((4 5 6 7)); }
);
EOF
    } > "$d/system/blockMeshDict"
    { hdr dictionary topoSetDict
      echo 'actions ( { name rotor; type cellZoneSet; action new; source boxToCell; box (-1 -1 -1) (0.5 0.5 1); } );'
    } > "$d/system/topoSetDict"
    { hdr dictionary setFieldsDict; echo "$2"; } > "$d/system/setFieldsDict"
    { hdr dictionary MRFProperties; cat <<'EOF'
MRF1
{
    cellZone    rotor;
    active      yes;
    nonRotatingPatches (stator);
    origin      (0.25 0.25 0);
    axis        (0 0 1);
    omega       constant 4;
}
EOF
    } > "$d/constant/MRFProperties"
    (cd "$d" && of blockMesh > log.blockMesh 2>&1 && of topoSet > log.topoSet 2>&1 &&
        of setFields > log.setFields 2>&1) || { echo "$d: mesh set-up failed"; tail "$d"/log.*; exit 1; }
    rm -f "$d"/log.*
}

# boxBoundaries dir: wall conditions of the box for every field file in 0/
# (U noSlip, p_rgh fixedFluxPressure, everything else zeroGradient).
boxBoundaries() {
    python3 - "$1/0" <<'EOF'
import os, sys
d = sys.argv[1]
for f in os.listdir(d):
    p = os.path.join(d, f)
    s = open(p).read()
    i = s.index('boundaryField')
    t = 'noSlip' if f == 'U' else 'fixedFluxPressure' if f == 'p_rgh' else 'calculated' if f in ('p', 'nut') else 'zeroGradient'
    extra = ' value $internalField;' if t == 'calculated' else ''
    s = s[:i] + 'boundaryField { "(rotor|stator)" { type %s;%s } "(front|back)" { type empty; } }\n' % (t, extra)
    open(p, 'w').write(s)
EOF
}

cases=()
water='defaultFieldValues ( volScalarFieldValue alpha.water 0 ); regions ( boxToCell { box (-1 -1 -1) (2 0.4 1); fieldValues ( volScalarFieldValue alpha.water 1 ); } );'

c="$WORK/interFoamBox"
copyTutorial "$TUT/interFoam/laminar/mixerVessel2D" "$c"
boxBoundaries "$c"
boxMesh "$c" "$water"
controls "$c" 0.001 0.2 200
cases+=("interFoamBox interFoam 0.2 1e-9 U p_rgh p phi alpha.water")

c="$WORK/interIsoBox"
cp -r "$WORK/interFoamBox" "$c"
cp "$TUT/interIsoFoam/damBreak/system/fvSchemes" "$c/system/fvSchemes"
chmod u+w "$c/system/fvSchemes"
sed -i 's/^application .*/application interIsoFoam;/' "$c/system/controlDict"
python3 - "$c/system/fvSolution" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r'alpha\.water\s*\{[^}]*\}', '"alpha.water.*" { isoFaceTol 1e-6; surfCellTol 1e-6; nAlphaBounds 3; '
           'snapTol 1e-12; clip true; nAlphaSubCycles 1; cAlpha 1; }', s, count=1)
open(p, 'w').write(s)
EOF
cases+=("interIsoBox interIsoFoam 0.2 1e-9 U p_rgh p phi alpha.water")

c="$WORK/multiphaseInterBox"
copyTutorial "$TUT/multiphaseInterFoam/laminar/mixerVessel2D" "$c"
boxBoundaries "$c"
boxMesh "$c" 'defaultFieldValues ( volScalarFieldValue alpha.air 1 volScalarFieldValue alpha.water 0
    volScalarFieldValue alpha.oil 0 volScalarFieldValue alpha.mercury 0 );
regions (
    boxToCell { box (-1 0.5 -1) (2 0.75 1); fieldValues ( volScalarFieldValue alpha.water 1 volScalarFieldValue alpha.air 0 ); }
    boxToCell { box (-1 0.2 -1) (2 0.5 1); fieldValues ( volScalarFieldValue alpha.oil 1 volScalarFieldValue alpha.air 0 ); }
    boxToCell { box (-1 -1 -1) (2 0.2 1); fieldValues ( volScalarFieldValue alpha.mercury 1 volScalarFieldValue alpha.air 0 ); }
);'
cp "$c/system/controlDict" "$WORK/multiphaseInterTutorialControlDict"
# The tutorial's energyTransport function object and the nAlphaCorr entry
# (unread in v1912's multiphaseMixture too) are left out.
python3 - "$c/system/controlDict" <<'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.find('functions')
if i > 0:
    open(p, 'w').write(s[:i] + '\n')
EOF
sed -i '/nAlphaCorr/d' "$c/system/fvSolution"
controls "$c" 0.001 0.1 100
cases+=("multiphaseInterBox multiphaseInterFoam 0.1 1e-9 U p_rgh p phi alpha.air alpha.water alpha.oil alpha.mercury")

# The same box with the tutorial's energyTransport function object (T from
# phase-weighted Cp and kappa, transported with rhoPhi) and its
# viscousDissipation fvOption. Every phase gets nu 0.05 so that viscous
# heating is the main source of T - 300 (0.065 K at 0.1 s, 15 times what
# conduction alone gives). "write true;" and the option's "enabled" are unread
# in v1912 (fv::option reads "active"; -strict flags them) and are left out.
e="$WORK/multiphaseInterEnergyBox"
rm -rf "$e"
cp -r "$WORK/multiphaseInterBox" "$e"
python3 - "$WORK/multiphaseInterTutorialControlDict" "$e/system/controlDict" <<'PY'
import sys
s = open(sys.argv[1]).read()
f = s[s.find('functions'):]
head, opts = f.split('fvOptions', 1)
head = '\n'.join(l for l in head.split('\n') if not l.strip().startswith('write '))
opts = '\n'.join(l for l in opts.split('\n') if not l.strip().startswith('enabled '))
f = head + 'fvOptions' + opts
open(sys.argv[2], 'a').write(f)
PY
sed -i -E 's/^(\s+nu\s+)[0-9.e-]+;/\10.05;/' "$e/constant/transportProperties"
cases+=("multiphaseInterEnergyBox multiphaseInterFoam 0.1 1e-9 T@300 U p_rgh p phi alpha.air alpha.water alpha.oil alpha.mercury")

c="$WORK/driftFluxBox"
copyTutorial "$TUT/driftFluxFoam/RAS/mixerVessel2D" "$c"  # its own rotor/stator conditions
boxMesh "$c" 'defaultFieldValues ( volScalarFieldValue alpha.sludge 0.001 ); regions ( boxToCell { box (-1 -1 -1) (2 0.4 1); fieldValues ( volScalarFieldValue alpha.sludge 0.05 ); } );'
# p_rgh: PCG (a GAMG hierarchy differs between the codes); the non-final
# (U|k|epsilon) relTol is unread with one outer corrector, in v1912 too.
python3 - "$c/system/fvSolution" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r'(p_rgh\s*\{\s*solver\s+)GAMG;', r'\1PCG; preconditioner DIC;', s)
s = re.sub(r'smoother\s+GaussSeidel;\s*nCellsInCoarsestLevel\s+\d+;', '', s)
s = re.sub(r'("\(U\|k\|epsilon\)"\s*\{[^}]*?)relTol\s+[0-9.e+-]+;', r'\1', s)
open(p, 'w').write(s)
EOF
controls "$c" 0.001 0.1 100
cases+=("driftFluxBox driftFluxFoam 0.1 1e-9 U p_rgh p phi alpha.sludge Udm k epsilon nut")

c="$WORK/interMixingBox"
copyTutorial "$TUT/interMixingFoam/laminar/damBreak" "$c"
boxBoundaries "$c"
sed -i 's/^internalField .*/internalField uniform 0;/' "$c/0/p_rgh"
boxMesh "$c" 'defaultFieldValues ( volScalarFieldValue alpha.air 1 volScalarFieldValue alpha.water 0 volScalarFieldValue alpha.other 0 );
regions (
    boxToCell { box (-1 -1 -1) (2 0.4 1); fieldValues ( volScalarFieldValue alpha.water 1 volScalarFieldValue alpha.air 0 ); }
    boxToCell { box (-1 -1 -1) (0.6 0.25 1); fieldValues ( volScalarFieldValue alpha.other 1 volScalarFieldValue alpha.water 0 volScalarFieldValue alpha.air 0 ); }
);'
# Without surface tension: its v1912 sigma blend follows the round-off of
# alpha3 next to the interface (see inter_mixing_openfoam_validation.sh).
sed -i -e 's/^sigma12 .*/sigma12 0;/' -e 's/^sigma13 .*/sigma13 0;/' "$c/constant/transportProperties"
sed -i -e 's/^\( *smoother *GaussSeidel;\)/\1 maxIter 30;/' \
    -e 's/^\( *nNonOrthogonalCorrectors .*\)/\1\n    pRefCell 0;\n    pRefValue 0;/' "$c/system/fvSolution"
controls "$c" 0.001 0.1 100
cases+=("interMixingBox interMixingFoam 0.1 1e-9 U p_rgh p phi alpha.air alpha.water alpha.other")

c="$WORK/compressibleInterBox"
copyTutorial "$TUT/compressibleInterFoam/laminar/depthCharge2D" "$c"
boxBoundaries "$c"
boxMesh "$c" "$water"
python3 - "$c/system/fvSolution" <<'EOF'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index('solvers')
j = s.index('PIMPLE')
s = s[:i] + '''solvers
{
    "alpha.water.*" { nAlphaCorr 1; nAlphaSubCycles 2; cAlpha 1; MULESCorr no; nLimiterIter 5;
                      solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
    ".*(rho|rhoFinal)" { solver diagonal; }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; }
    "(U|T).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-8; relTol 0; }
}

''' + s[j:]
open(p, 'w').write(s)
EOF
controls "$c" 0.0001 0.05 500
# T moves by only 0.03 K: OpenFOAM's own response to one ULP of the initial
# p_rgh is 7e-7 of that change (6e-10 of U) at 0.05 s, so T is compared
# to its full value.
cases+=("compressibleInterBox compressibleInterFoam 0.05 1e-8 U p_rgh@1e5 p@1e5 phi alpha.water rho T")

# multiphaseInterFoam on a moving mesh: the same box translating as a solid
# body (amplitude (0.1 0.05) m, omega 10 rad/s), no MRF zone. v1912's
# multiphaseInterFoam is the DyM-capable solver (correctPhi with pcorr,
# moveMeshOuterCorrectors).
m="$WORK/multiphaseInterMovingBox"
rm -rf "$m"
cp -r "$WORK/multiphaseInterBox" "$m"
rm -f "$m/constant/MRFProperties"
sed -i 's/type noSlip;/type movingWallVelocity; value uniform (0 0 0);/' "$m/0/U"
grep -q movingWallVelocity "$m/0/U" || { echo "multiphaseInterMovingBox: U walls not set"; exit 1; }
{ hdr dictionary dynamicMeshDict; cat <<'EOF'
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver    solidBody;
solidBodyMotionFunction oscillatingLinearMotion;
amplitude (0.1 0.05 0);
omega 10;
EOF
} > "$m/constant/dynamicMeshDict"
sed -i -e "s/^endTime .*/endTime 0.05;/" -e "s/^writeInterval .*/writeInterval 50;/" "$m/system/controlDict"
cases+=("multiphaseInterMovingBox multiphaseInterFoam 0.05 1e-9 U p_rgh p phi alpha.air alpha.water alpha.oil alpha.mercury")

# multiphaseInterFoam on a deforming mesh: the same box, its bottom wall's
# points sliding sideways (oscillatingDisplacement, the corners held) and
# the interior following by displacementLaplacian, so that the cells change
# their volumes while the box keeps its own. MULES::explicitSolve scales the
# old fractions by Vsc0/Vsc, the sub-cycles' volumes lying between V0 and V.
d="$WORK/multiphaseInterDeformingBox"
rm -rf "$d"
cp -r "$WORK/multiphaseInterBox" "$d"
rm -f "$d/constant/MRFProperties"
{ hdr dictionary dynamicMeshDict; cat <<'EOF'
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver    displacementLaplacian;
displacementLaplacianCoeffs { diffusivity uniform; }
EOF
} > "$d/constant/dynamicMeshDict"
{ hdr pointVectorField pointDisplacement; cat <<'EOF'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    rotor { type oscillatingDisplacement; amplitude (0.01 0 0); omega 40; value uniform (0 0 0); }
    stator { type fixedValue; value uniform (0 0 0); }
    front { type empty; }
    back { type empty; }
}
EOF
} > "$d/0/pointDisplacement"
python3 - "$d/system/fvSolution" <<'EOF'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, n = re.subn(r'solvers\s*\{', 'solvers\n{\n    "cellDisplacement.*" { solver PCG; preconditioner DIC; '
               'tolerance 1e-15; relTol 0; maxIter 5000; }', s, count=1)
assert n == 1
open(p, 'w').write(s)
EOF
grep -q "nAlphaSubCycles *[2-9]" "$d/system/fvSolution" || { echo "multiphaseInterDeformingBox: expected alpha sub-cycles"; exit 1; }
sed -i -e "s/^endTime .*/endTime 0.02;/" -e "s/^writeInterval .*/writeInterval 20;/" "$d/system/controlDict"
# (The fluid stays nearly at rest, U and p_rgh at round-off level: the flux
# relative to the moving cells and the fractions are compared.)
cases+=("multiphaseInterDeformingBox multiphaseInterFoam 0.02 1e-9 phi alpha.air alpha.water alpha.oil alpha.mercury")

# The interFoam tutorial on its own mesh (m4 blockMesh, topoSet,
# setsToZones -noFlipMap, alpha.water.orig, setFields).
c="$WORK/mixerVessel2D"
copyTutorial "$TUT/interFoam/laminar/mixerVessel2D" "$c"
(cd "$c" && m4 system/blockMeshDict.m4 > system/blockMeshDict && of blockMesh > log.blockMesh 2>&1 &&
    of topoSet > log.topoSet 2>&1 && of setsToZones -noFlipMap > log.setsToZones 2>&1 &&
    of setFields > log.setFields 2>&1) || { echo "mixerVessel2D: mesh set-up failed"; tail "$c"/log.*; exit 1; }
rm -f "$c"/log.*
controls "$c" 0.0001 0.0002 2
cases+=("mixerVessel2D interFoam 0.0002 1e-9 U p_rgh p phi alpha.water")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    local e=()
    [ "$(basename "$1")" = mixerVessel2D_vela ] || [ "$(basename "$1")" = mixerVessel2D_vela_control ] &&
        e=(VELA_EMULATE_V1912_ALIASING=1)
    env "${e[@]}" "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name app tEnd t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of "$app" > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($app)" "$v/log.vela" || { echo "$name: vela did not run $app"; fail=1; }
    echo "== $name ($app, t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" $fields || fail=1
    # Must-fail control: omega x 1.001 (MRF zone, or mesh motion); on the
    # deforming mesh the old fractions unscaled by Vsc0/Vsc, and full-step
    # volumes in every alpha sub-cycle.
    if [ "$name" = multiphaseInterDeformingBox ]; then
        for ce in VELA_MULES_EXPLICIT_STATIC_OLD=1 VELA_MULTIPHASE_SUBCYCLE_FULL_VOLUMES=1; do
            env "$ce" "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 ||
                { echo "$name: control run failed"; fail=1; continue; }
            if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" $fields > "${v}_control/compare.txt"; then
                echo "  must-fail control ($ce): PASSED the comparison"; cat "${v}_control/compare.txt"; fail=1
            else
                echo "  must-fail control ($ce): detected (as required)"
            fi
        done
        continue
    fi
    if [ -f "${v}_control/constant/MRFProperties" ]; then
        sed -i -e 's/omega       constant 4;/omega       constant 4.004;/' \
            -e 's/omega     constant 6.2831853;/omega     constant 6.2894684853;/' "${v}_control/constant/MRFProperties"
        grep -q "4.004\|6.2894684853" "${v}_control/constant/MRFProperties" || { echo "$name: control did not apply"; fail=1; continue; }
    else
        sed -i 's/^omega 10;/omega 10.01;/' "${v}_control/constant/dynamicMeshDict"
        grep -q "^omega 10.01;" "${v}_control/constant/dynamicMeshDict" || { echo "$name: control did not apply"; fail=1; continue; }
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change of omega"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    if [ "$name" = multiphaseInterEnergyBox ]; then
        # Second control: viscous heating off ("active false") must change T.
        rm -rf "${v}_control" && cp -r "$c" "${v}_control"
        rm -rf "${v}_control"/0.[0-9]* "${v}_control"/log.*
        sed -i 's/type            viscousDissipation;/type viscousDissipation; active false;/' "${v}_control/system/controlDict"
        grep -q "active false" "${v}_control/system/controlDict" || { echo "$name: dissipation control did not apply"; fail=1; continue; }
        vela "${v}_control" "${v}_control/log.vela" || { echo "$name: dissipation control run failed"; fail=1; continue; }
        if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" T@300 > "${v}_control/compare.txt"; then
            echo "  must-fail control (no viscous dissipation): PASSED the comparison"; fail=1
        else
            echo "  must-fail control (no viscous dissipation): detected (as required)"
        fi
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in omega gives different bytes.
d="$WORK/interFoamBox_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k"
    cp -r "$WORK/interFoamBox" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.*
    sed -i -e 's/^endTime .*/endTime 0.05;/' -e 's/^writeInterval .*/writeInterval 50;/' \
        -e 's/^writeFormat .*/writeFormat binary;/' "$d$k/system/controlDict"
done
sed -i 's/omega       constant 4;/omega       constant 4.0000000000000009;/' "${d}ulp/constant/MRFProperties"
grep -q "4.0000000000000009" "${d}ulp/constant/MRFProperties" || { echo "determinism: the ULP change did not apply"; exit 1; }
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (interFoamBox to 0.05 s, binary output)"
files="U p_rgh p phi alpha.water"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.05" && cat $files) <(cd "${d}2/0.05" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.05" && cat $files) <(cd "${d}ulp/0.05" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all interFoam-family MRF validation gates passed"
