#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the solarLoad sun tracking of OpenFOAM v2412 in a run
# that starts on the second day (t = 86400 s), against stored v2412 results.
#
# The case (data/v2412SolarTracking/case) is the simpleCarSolarPanel
# tutorial's block mesh without the car: opaque walls, a transparent roof,
# buoyantPimpleFoam, two steps of 1 s, sunDirTracking with an update every
# second, the sun's clock starting at 10 h. It checks two rules:
# - v2412's solar calculator wraps the elapsed time into one day (local time
#   startTime + fmod(t/3600, 24)). v1912 adds the elapsed hours as they
#   are, so at t = 86400 s its clock reads 34 h, the hour angle is positive
#   and the sun stands on the afternoon side.
# - OpenFOAM places the sun when the model is built, at the start time, and
#   moves it at every update past a multiple of the interval, the first
#   step included. Vela placed it at t = 0 for the first step.
# The walls' qr and direct sunlight (qprimaryRad_0/1) at both steps must
# agree within 1e-9 of their largest magnitude, T and U within 1e-7.
# Must-fail controls: the sun's clock at 34 h (the v1912 rule), an update
# interval of 86402 s (the sun stays where it was built for the first step),
# and band 1 absorptivity 0.71 instead of 0.7.
# Determinism: a second run writes identical bytes.
#
# Shading faceZone (data/v2412SolarTracking/refZone): v2412 lets a faceZone
# with an entry of its own in boundaryRadiationProperties shade the direct
# beam (faceShading with faceZoneIds). The stage adds an opaque internal
# plate (faceZone shade, half of the plane z = 2.1667 m) and compares with
# v2412 the same way; VelaCFD ignored the entry before (the floor took the
# sun under the plate). Must-fail control: the plate transparent.
#
# Stage fixed: the same case with sunDirConstant and the given sunDirection.
# The fair-weather irradiance takes the calendar at time 0 (v2412's
# calculateBetaTheta reads the time only when tracking; Vela took the start
# time, a day later), and v2412 sets the solar calculator's gridUp only
# where it computes the sun direction, so with a given direction it stays
# zero and the sky and ground terms treat every face as a vertical wall.
# Must-fail control: C 0.0592 instead of 0.0581.
#
# Stage restart: the floor (ZMin) becomes an externalWallHeatFluxTemperature
# wall (mode flux, q 200, qr qr). The run restarts from v2412's own t = 86401
# s files (data/v2412SolarTracking/restart/86401) and is compared at 86402 s
# with v2412's restart (restart/ref). solarLoad reads qr from the start time
# when the file is there (READ_IF_PRESENT in every version), so the wall's
# first update after a restart sees the written flux. Vela started qr at 0:
# T 0.13 K off at the first step. Must-fail control: the start without its
# qr file.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored results
# (RESTART_ONLY=1: only the restart stage's).
#
# Usage: tests/heatTransfer/v2412_solar_tracking_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_solar_tracking_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_solar_tracking_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412SolarTracking"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../solvers/compare_patches.py"
TIMES="86401 86402"
END=86402
QFIELDS="qr qprimaryRad_0 qprimaryRad_1"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
}

# The shading plate: topoSet's faceZone and its boundaryRadiationProperties
# entry. $2: the plate's type.
shadeCase() {  # dir [type]
    cat > "$1/system/topoSetDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name shadeFaces; type faceSet; action new; source boxToFace; box (-1.9 -0.2 2.10) (0.2 2.5 2.23); }
    { name shade; type faceZoneSet; action new; source setToFaceZone; faceSet shadeFaces; }
);
EOF2
    cat >> "$1/constant/boundaryRadiationProperties" <<EOF2
shade
{
    type    ${2:-opaqueDiffusive};
    wallAbsorptionEmissionModel { type multiBandAbsorption; absorptivity (0.3 0.7); emissivity (0.3 0.7); }
}
EOF2
}

# The restart stage's floor: an external wall that takes qr.
externalFloor() {  # dir (its 86400 or 86401 T)
    python3 - "$1" <<'PYEOF'
import re, sys
p = sys.argv[1] + '/T'
s = open(p).read()
s = s.replace('"(solarpanel.*|ref_wall|ZMin)"', '"(solarpanel.*|ref_wall)"', 1)
s = s.replace('boundaryField\n{', 'boundaryField\n{\n    ZMin\n    {\n        type            externalWallHeatFluxTemperature;\n'
              '        mode            flux;\n        kappaMethod     fluidThermo;\n        q               constant 200;\n'
              '        qr              qr;\n        value           $internalField;\n    }\n', 1)
open(p, 'w').write(s)
PYEOF
    grep -q externalWallHeatFluxTemperature "$1/T"
}
RFIELDS="T U p p_rgh phi qr qprimaryRad_0 qprimaryRad_1"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference-restart"
    fresh "$c"
    externalFloor "$c/86400"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && foamDictionary -entry endTime -set 86401 system/controlDict > /dev/null &&
        buoyantPimpleFoam > log.first 2>&1 &&
        foamDictionary -entry endTime -set 86402 system/controlDict > /dev/null &&
        foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null &&
        buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/restart"
    mkdir -p "$DATA/restart/86401/uniform" "$DATA/restart/ref"
    for f in $RFIELDS; do gzip -9c "$c/86401/$f" > "$DATA/restart/86401/$f.gz"; done
    cp "$c/86401/uniform/time" "$DATA/restart/86401/uniform/time"
    for f in T U p_rgh qr; do gzip -9c "$c/86402/$f" > "$DATA/restart/ref/$f.gz"; done
    if [ "${RESTART_ONLY:-}" = 1 ]; then echo "reference written to $DATA/restart"; exit 0; fi
    z="$WORK/referenceZone"
    fresh "$z"
    shadeCase "$z"
    (cd "$z" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 && buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/refZone"
    for t in $TIMES; do
        mkdir -p "$DATA/refZone/$t"
        for f in $QFIELDS; do gzip -9c "$z/$t/$f" > "$DATA/refZone/$t/$f.gz"; done
    done
    for f in T U p_rgh; do gzip -9c "$z/$END/$f" > "$DATA/refZone/$END/$f.gz"; done
    if [ "${ZONE_ONLY:-}" = 1 ]; then echo "reference written to $DATA/refZone"; exit 0; fi
    c="$WORK/reference"
    fresh "$c"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref"
    for t in $TIMES; do
        mkdir -p "$DATA/ref/$t"
        for f in $QFIELDS; do gzip -9c "$c/$t/$f" > "$DATA/ref/$t/$f.gz"; done
    done
    for f in T U p_rgh; do gzip -9c "$c/$END/$f" > "$DATA/ref/$END/$f.gz"; done
    c="$WORK/reference-fixed"
    fresh "$c"
    sed -i 's/sunDirectionModel       sunDirTracking;/sunDirectionModel       sunDirConstant;/' \
        "$c/constant/radiationProperties"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && buoyantPimpleFoam > log.run 2>&1)
    rm -rf "${DATA:?}/ref-fixed"
    for t in $TIMES; do
        mkdir -p "$DATA/ref-fixed/$t"
        for f in $QFIELDS; do gzip -9c "$c/$t/$f" > "$DATA/ref-fixed/$t/$f.gz"; done
    done
    for f in T U p_rgh; do gzip -9c "$c/$END/$f" > "$DATA/ref-fixed/$END/$f.gz"; done
    echo "reference written to $DATA/ref"
    exit 0
fi

for r in ref refZone; do
    rm -rf "${WORK:?}/$r"
    for t in $TIMES; do
        mkdir -p "$WORK/$r/$t"
        for f in $QFIELDS; do gunzip -c "$DATA/$r/$t/$f.gz" > "$WORK/$r/$t/$f"; done
    done
    for f in T U p_rgh; do gunzip -c "$DATA/$r/$END/$f.gz" > "$WORK/$r/$END/$f"; done
done

run() {
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

compare() {  # dir [reference]
    local ok=0 t r=${2:-ref}
    for t in $TIMES; do
        echo "  t = $t"
        python3 "$PATCHES" "$1/$t" "$WORK/$r/$t" 1e-9 $QFIELDS || ok=1
    done
    python3 "$FIELDS" "$1/$END" "$WORK/$r/$END" 1e-7 T@300 U || ok=1
    return $ok
}

fail=0
echo "== v2412 solarLoad sun tracking from t = 86400 s, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
run "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== v2412 solarLoad with a shading faceZone, against stored OpenFOAM v2412 results"
runZone() {  # dir [type]
    fresh "$1"
    shadeCase "$1" "${2:-}"
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" topoSet > log.topoSet 2>&1 &&
        "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}
zc="$WORK/zone"
if runZone "$zc"; then compare "$zc" refZone || { echo "FAILED"; fail=1; }; else echo "FAILED (run)"; fail=1; fi
zt="$WORK/zoneTransparent"
if runZone "$zt" transparent; then
    if compare "$zt" refZone > "$zt/compare.log" 2>&1; then
        cat "$zt/compare.log"; echo "must-fail control (transparent plate) PASSED: the comparison cannot see it"; fail=1
    else
        echo "  must-fail control (transparent plate): fails as required"
    fi
else
    echo "must-fail control (transparent plate): the run failed"; fail=1
fi

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
run "$d"
same=1
for t in $TIMES; do for f in $QFIELDS; do cmp -s "$c/$t/$f" "$d/$t/$f" || same=0; done; done
for f in T U p_rgh; do cmp -s "$c/$END/$f" "$d/$END/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression file
control() {
    local ctl="$WORK/control"
    fresh "$ctl"
    cp "$ctl/$3" "$WORK/control.before"
    sed -i "$2" "$ctl/$3"
    if cmp -s "$ctl/$3" "$WORK/control.before"; then
        echo "must-fail control ($1): the edit changed nothing in $3"
        fail=1
        return
    fi
    run "$ctl" || { echo "must-fail control ($1): the run failed"; fail=1; return; }
    if compare "$ctl" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($1) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($1): fails as required"
    fi
}
echo "== must-fail controls"
control "sun clock at 34 h" 's/startTime               10;/startTime               34;/' constant/radiationProperties
control "no update at the first step" 's/sunTrackingUpdateInterval 1;/sunTrackingUpdateInterval 86402;/' constant/radiationProperties
control "absorptivity 0.71" '/".\*"/,/}/ s/absorptivity (0.3 0.7)/absorptivity (0.3 0.71)/' constant/boundaryRadiationProperties

echo "== fixed: sunDirConstant with a given sunDirection, against stored OpenFOAM v2412 results"
rm -rf "${WORK:?}/ref-fixed"
for t in $TIMES; do
    mkdir -p "$WORK/ref-fixed/$t"
    for f in $QFIELDS; do gunzip -c "$DATA/ref-fixed/$t/$f.gz" > "$WORK/ref-fixed/$t/$f"; done
done
for f in T U p_rgh; do gunzip -c "$DATA/ref-fixed/$END/$f.gz" > "$WORK/ref-fixed/$END/$f"; done
fixedCase() {
    fresh "$1"
    sed -i 's/sunDirectionModel       sunDirTracking;/sunDirectionModel       sunDirConstant;/' \
        "$1/constant/radiationProperties"
    grep -q sunDirConstant "$1/constant/radiationProperties" || { echo "fixed: the edit changed nothing"; return 1; }
}
compareFixed() {
    local ok=0 t
    for t in $TIMES; do
        echo "  t = $t"
        python3 "$PATCHES" "$1/$t" "$WORK/ref-fixed/$t" 1e-9 $QFIELDS || ok=1
    done
    python3 "$FIELDS" "$1/$END" "$WORK/ref-fixed/$END" 1e-7 T@300 U || ok=1
    return $ok
}
fx="$WORK/fixed"
fixedCase "$fx" || fail=1
run "$fx"
compareFixed "$fx" || { echo "FAILED"; fail=1; }
fxc="$WORK/fixed-control"
fixedCase "$fxc" || fail=1
sed -i 's/C       0.058064516129;/C       0.0592;/' "$fxc/constant/radiationProperties"
grep -q "C       0.0592;" "$fxc/constant/radiationProperties" || { echo "fixed control: the edit changed nothing"; fail=1; }
run "$fxc" || { echo "fixed control: the run failed"; fail=1; }
if compareFixed "$fxc" > "$fxc/compare.log" 2>&1; then
    cat "$fxc/compare.log"
    echo "must-fail control (fixed, C 0.0592) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (fixed, C 0.0592): fails as required"
fi

echo "== restart: an external wall with qr, from v2412's t = 86401 s files, against v2412's restart"
rm -rf "${WORK:?}/ref-restart"
mkdir -p "$WORK/ref-restart"
for f in T U p_rgh qr; do gunzip -c "$DATA/restart/ref/$f.gz" > "$WORK/ref-restart/$f"; done
restartCase() {  # dir [field to leave out]
    fresh "$1"
    externalFloor "$1/86400"
    mkdir -p "$1/86401/uniform"
    for f in $RFIELDS; do [ "$f" = "${2:-}" ] || gunzip -c "$DATA/restart/86401/$f.gz" > "$1/86401/$f"; done
    cp "$DATA/restart/86401/uniform/time" "$1/86401/uniform/time"
    sed -i 's/^startFrom .*/startFrom       latestTime;/' "$1/system/controlDict"
    (cd "$1" && "$VELA" blockMesh > log.blockMesh 2>&1 && "$VELA" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}
compareRestart() {
    local ok=0
    python3 "$PATCHES" "$1/86402" "$WORK/ref-restart" 1e-9 qr || ok=1
    python3 "$FIELDS" "$1/86402" "$WORK/ref-restart" 1e-9 T@300 p_rgh@1e5 || ok=1
    python3 "$FIELDS" "$1/86402" "$WORK/ref-restart" 1e-7 U || ok=1
    return $ok
}
rs="$WORK/restart"
if restartCase "$rs"; then compareRestart "$rs" || { echo "FAILED"; fail=1; }; else echo "FAILED (run)"; fail=1; fi
rsc="$WORK/restart-control"
if restartCase "$rsc" qr; then
    if compareRestart "$rsc" > "$rsc/compare.log" 2>&1; then
        cat "$rsc/compare.log"; echo "must-fail control (restart without qr) PASSED: the comparison cannot see it"; fail=1
    else
        echo "  must-fail control (restart without its qr file): fails as required"
    fi
else
    echo "must-fail control (restart without qr): the run failed"; fail=1
fi

if [ $fail = 0 ]; then
    echo "== v2412 solarLoad sun tracking validation: PASS"
else
    echo "== v2412 solarLoad sun tracking validation: FAIL"
    exit 1
fi
