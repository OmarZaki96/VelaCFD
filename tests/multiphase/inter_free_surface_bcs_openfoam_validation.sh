#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for the free-surface inlet and outlet conditions of the
# v1912 interFoam tutorials weirOverflow and DTCHull: VelaCFD (`vela`)
# against real OpenFOAM v1912 interFoam.
#   variableHeightFlowRateInletVelocity  inlet flow rate carried by the
#                                        wetted part of the patch
#   variableHeightFlowRate               phase fraction fixed (clipped to
#                                        its bounds) where the flux enters
#   outletPhaseMeanVelocity              outlet velocity scaled to a phase
#                                        mean normal velocity
# Cases:
#   weirOverflow   the RAS tutorial itself (kEpsilon), 300 steps of 1e-3 s.
#                  Its curved mesh meets the Debian v1912 tensor & vector
#                  aliasing defect in fvc::reconstruct, so VelaCFD runs with
#                  VELA_EMULATE_V1912_ALIASING=1 (validation only).
#   channel        2-D channel (4 x 1 m, water below 0.5 m at 1 m/s): inlet
#                  variableHeightFlowRateInletVelocity (0.06 m^3/s) and
#                  variableHeightFlowRate (upperBound 0.9, so the clipping
#                  acts), outlet outletPhaseMeanVelocity (Umean 1.2: the
#                  zero-gradient mean is below it) and variableHeightFlowRate,
#                  open top; 250 steps of 2e-3 s.
#   channelSlow    the same with Umean 0.8 (the mean is above it), 50 steps.
#   DTCHull        the RAS tutorial (kOmegaSST, LTS, cached grad(U)) on a
#                  coarse snappyHexMesh mesh, 2 iterations; its must-fail
#                  control drops fvSolution's cache dictionary.
#   DTCHullMoving  the same mesh with sixDoF hull motion, 3 steps of 1e-4 s;
#                  control: inflow speed x 1.001.
# Fixed time steps; linear solvers converged to round-off (tolerance 1e-15,
# relTol 0). Fields are compared to the given fraction of their largest
# reference values. VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the flow rate (weir)
# or Umean (channels) changed by 0.1% in the VelaCFD copy and must FAIL. A
# determinism gate runs channel to 0.1 s twice with binary output and
# requires identical bytes; its control changes Umean by one unit in the
# last place and requires different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/inter_free_surface_bcs_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: inter_free_surface_bcs_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v interFoam >/dev/null || { echo "OpenFOAM is not sourced (interFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/RAS/weirOverflow" ]; then TUT=$d/multiphase/interFoam; break; fi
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

# controls dir dt endTime writeInterval: fixed time steps, ASCII output at
# full precision, linear solvers to round-off (the tutorial's smoothSolver
# for U, k and epsilon becomes PBiCGStab: both codes then converge fully).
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
# "(U|k|epsilon)": only read through the Final dictionary's $U (one outer
# corrector), so it holds no relTol of its own.
s = re.sub(r'("\(U\|k\|epsilon\)"\s*\{)[^{}]*\}',
           r'\1 solver PBiCGStab; preconditioner DILU; tolerance 1e-15; maxIter 1000; }', s)
open(p, 'w').write(s)
EOF
}

cases=()

c="$WORK/weirOverflow"
rm -rf "$c"
cp -r "$TUT/RAS/weirOverflow" "$c"
chmod -R u+w "$c"
rm -rf "$c/0" && mv "$c/0.orig" "$c/0" && mv "$c/0/alpha.water.orig" "$c/0/alpha.water"
rm -f "$c/Allrun" "$c/Allclean"
(cd "$c" && of blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
    { echo "weirOverflow: mesh set-up failed"; tail "$c"/log.*; exit 1; }
rm -f "$c"/log.*
controls "$c" 0.001 0.3 300
cases+=("weirOverflow 0.3 1e-9 U p_rgh p phi alpha.water k epsilon nut")

# DTCHull: the RAS tutorial (kOmegaSST, LTS) on a coarse mesh: blockMesh at
# half resolution, no topoSet/refineMesh passes, then the tutorial's
# snappyHexMesh around the hull; 2 LTS iterations. Its fvSolution caches
# grad(U), and the atmosphere's pressureInletOutletVelocity re-evaluates
# its values in the momentum matrix's coefficient update, which keeps
# U's event number: v1912 reuses the gradient cached by the turbulence
# model's validate() (file boundary values). The must-fail control drops
# the cache dictionary from the VelaCFD copy.
GEOM=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/resources/geometry/DTC-scaled.stl.gz" ]; then GEOM=$d/resources/geometry/DTC-scaled.stl.gz; break; fi
done
[ -n "$GEOM" ] || { echo "DTCHull: DTC-scaled.stl.gz not found"; exit 1; }
# dtc <tutorial>: the tutorial on the coarse snappyHexMesh mesh.
dtc() {
    local c="$WORK/$1"
    rm -rf "$c"
    cp -r "$TUT/RAS/$1" "$c"
    chmod -R u+w "$c"
    rm -f "$c/Allrun" "$c/Allclean"
    cp "$GEOM" "$c/constant/triSurface/"
    sed -i 's/(42 19 \([0-9]*\))/(21 10 \1)/' "$c/system/blockMeshDict"
    grep -q "(21 10 50)" "$c/system/blockMeshDict" || { echo "$1: blockMesh coarsening did not apply"; exit 1; }
    (cd "$c" && of surfaceFeatureExtract > log.sfe 2>&1 && of blockMesh > log.blockMesh 2>&1 &&
        of snappyHexMesh -overwrite > log.snappy 2>&1 && rm -rf 0 && cp -r 0.orig 0 &&
        of setFields > log.setFields 2>&1) || { echo "$1: mesh set-up failed"; tail "$c"/log.*; exit 1; }
    rm -f "$c"/log.*
}
dtc DTCHull
controls "$WORK/DTCHull" 1 2 1
cases+=("DTCHull 2 1e-9 U p_rgh phi alpha.water k omega nut")
# DTCHullMoving: the same mesh with the hull's sixDoF heave and pitch,
# 3 steps of 1e-4 s (the moving mesh recomputes every gradient, in v1912
# too). Its must-fail control changes the inflow speed by 0.1%.
dtc DTCHullMoving
controls "$WORK/DTCHullMoving" 0.0001 0.0003 1
cases+=("DTCHullMoving 0.0003 1e-8 U p_rgh phi Uf meshPhi alpha.water k omega nut")

# channel dir Umean
channel() {
    local d=$1
    rm -rf "$d"
    mkdir -p "$d/0"
    cp -r "$TUT/laminar/damBreak/damBreak/system" "$TUT/laminar/damBreak/damBreak/constant" "$d/"
    chmod -R u+w "$d"
    rm -f "$d/system/sampling" "$d/system/decomposeParDict"
    { hdr dictionary blockMeshDict; cat <<'EOF'
convertToMeters 1;
vertices ((0 0 0) (4 0 0) (4 1 0) (0 1 0) (0 0 0.1) (4 0 0.1) (4 1 0.1) (0 1 0.1));
blocks (hex (0 1 2 3 4 5 6 7) (48 16 1) simpleGrading (1 1 1));
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    atmosphere { type patch; faces ((3 7 6 2)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
    } > "$d/system/blockMeshDict"
    { hdr dictionary setFieldsDict; cat <<'EOF'
defaultFieldValues ( volScalarFieldValue alpha.water 0 volVectorFieldValue U (0.5 0.05 0) );
regions ( boxToCell { box (-1 -1 -1) (5 0.5 1);
    fieldValues ( volScalarFieldValue alpha.water 1 volVectorFieldValue U (1 0 0) ); } );
EOF
    } > "$d/system/setFieldsDict"
    { hdr volVectorField U; cat <<EOF
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type variableHeightFlowRateInletVelocity; flowRate constant 0.06; alpha alpha.water; value uniform (0 0 0); }
    outlet { type outletPhaseMeanVelocity; alpha alpha.water; Umean $2; value uniform (0 0 0); }
    bottom { type noSlip; }
    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }
    frontAndBack { type empty; }
}
EOF
    } > "$d/0/U"
    { hdr volScalarField alpha.water; cat <<'EOF'
dimensions [0 0 0 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type variableHeightFlowRate; lowerBound 0; upperBound 0.9; value uniform 0; }
    outlet { type variableHeightFlowRate; lowerBound 0; upperBound 0.9; value uniform 0; }
    bottom { type zeroGradient; }
    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }
    frontAndBack { type empty; }
}
EOF
    } > "$d/0/alpha.water"
    { hdr volScalarField p_rgh; cat <<'EOF'
dimensions [1 -1 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet { type fixedFluxPressure; value uniform 0; }
    outlet { type zeroGradient; }
    bottom { type fixedFluxPressure; value uniform 0; }
    atmosphere { type totalPressure; p0 uniform 0; }
    frontAndBack { type empty; }
}
EOF
    } > "$d/0/p_rgh"
    (cd "$d" && of blockMesh > log.blockMesh 2>&1 && of setFields > log.setFields 2>&1) ||
        { echo "$d: mesh set-up failed"; tail "$d"/log.*; exit 1; }
    rm -f "$d"/log.*
}

channel "$WORK/channel" 1.2
controls "$WORK/channel" 0.002 0.5 250
cases+=("channel 0.5 1e-9 U p_rgh p phi alpha.water")

channel "$WORK/channelSlow" 0.8
controls "$WORK/channelSlow" 0.002 0.1 50
cases+=("channelSlow 0.1 1e-7 U p_rgh p phi alpha.water")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    local e=()
    case "$(basename "$1")" in
        weirOverflow_vela*) e=(VELA_EMULATE_V1912_ALIASING=1) ;;
        DTCHull_vela* | DTCHullMoving_vela*) e=(VELA_EMULATE_V1912_ALIASING=3d) ;;
    esac
    env "${e[@]}" "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd t fields <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && of interFoam > log.interFoam 2>&1) || { echo "$name: interFoam failed"; tail "$c/log.interFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (interFoam)" "$v/log.vela" || { echo "$name: vela did not run interFoam"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $t)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$t" $fields || fail=1
    # Must-fail control: flow rate or Umean x 1.001.
    sed -i 's/^inletFlowRate .*/inletFlowRate        75.075;/' "${v}_control/0/include/initialConditions" 2>/dev/null || true
    sed -i -e 's/Umean  *1.2;/Umean 1.2012;/' -e 's/Umean  *0.8;/Umean 0.8008;/' "${v}_control/0/U"
    [ "$name" != DTCHullMoving ] || sed -i 's/^mUmean  *-1.668;/mUmean -1.669668;/' "${v}_control/0/U"
    if [ "$name" = DTCHull ]; then
        python3 -c 'import re,sys; p=sys.argv[1]; s=open(p).read(); open(p,"w").write(re.sub(r"\ncache\s*\{[^}]*\}", "\n", s))' \
            "${v}_control/system/fvSolution"
        ! grep -q "^cache" "${v}_control/system/fvSolution" || { echo "$name: control did not apply"; fail=1; continue; }
    else
        grep -q "75.075\|1.2012\|0.8008\|-1.669668" "${v}_control/0/U" "${v}_control/0/include/initialConditions" 2>/dev/null ||
            { echo "$name: control did not apply"; fail=1; continue; }
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$t" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -n "${VELA_CASES:-}" ]; then
    if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
    echo "== selected cases passed"; exit 0
fi

# Determinism gate: the same run twice gives identical bytes (binary
# output); one ULP in Umean gives different bytes.
d="$WORK/channel_determinism"
for k in 1 2 ulp; do
    rm -rf "$d$k"
    cp -r "$WORK/channel" "$d$k"
    rm -rf "$d$k"/0.[0-9]* "$d$k"/log.*
    sed -i -e 's/^endTime .*/endTime 0.1;/' -e 's/^writeInterval .*/writeInterval 50;/' \
        -e 's/^writeFormat .*/writeFormat binary;/' "$d$k/system/controlDict"
done
sed -i 's/Umean  *1.2;/Umean 1.2000000000000002;/' "${d}ulp/0/U"
grep -q "1.2000000000000002" "${d}ulp/0/U" || { echo "determinism: the ULP change did not apply"; exit 1; }
dfail=0
for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
echo "== determinism (channel to 0.1 s, binary output)"
files="U p_rgh p phi alpha.water"
if [ "$dfail" -ne 0 ]; then
    fail=1
else
    if cmp -s <(cd "${d}1/0.1" && cat $files) <(cd "${d}2/0.1" && cat $files); then
        echo "  repeat run: identical bytes"
    else
        echo "  repeat run: DIFFERENT bytes"; fail=1
    fi
    if cmp -s <(cd "${d}1/0.1" && cat $files) <(cd "${d}ulp/0.1" && cat $files); then
        echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
    else
        echo "  ULP control: different bytes (as required)"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all free-surface inlet/outlet condition validation gates passed"
