#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the direct simulation Monte Carlo solver: VelaCFD (the
# `vela` command, as dsmcFoam and dsmcInitialise) against a real OpenFOAM
# installation, on the four dsmcFoam tutorials. DSMC is
# stochastic, but both codes draw the same random numbers in the same order,
# so every comparison is exact: the cloud files (parcel order, barycentric
# coordinates, U, Ei, typeId, origId) and the written fields must be
# identical at 17 significant digits.
#
# Cases:
#   init      dsmcInitialise on each tutorial, against OpenFOAM's
#   stream    freeSpaceStream (FreeStream inflow, VHS, open patches), 100 steps
#   corner    supersonicCorner (MaxwellianThermal walls, symmetryPlane), 20 steps
#   wedge     wedge15Ma5 (2-D: empty patches, Larsen-Borgnakke VHS), 40 steps
#   periodic  freeSpacePeriodic (parcels crossing cyclic patches), 20 steps
#   sector    a 90 degree annulus sector with rotational cyclic sides
#             (dsmc_sector_case.py; parcel velocities turn), 20 steps
#   restart   wedge15Ma5 restarted at step 20 by both codes from OpenFOAM's
#             output (the random generator is reseeded on restart), and
#             freeSpacePeriodic restarted at step 10 the same way
# The dsmcFoam runs start from OpenFOAM's own initial state and keep the
# tutorials' function objects: fieldAverage of the cloud fields, dsmcFields
# (UMean, translationalT, internalT, overallT, p) and, on wedge15Ma5, forces
# with directForceDensity; their fields and tables must agree too.
#
# Must-fail control: the wedge comparison is repeated with the N2 mass
# changed by 1e-6 relative in the VelaCFD copy, and it must FAIL, for the
# cloud and for the dsmcFields fields.
# Determinism: the wedge run is repeated and must give the same files.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/dsmc_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: dsmc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v dsmcFoam >/dev/null || { echo "OpenFOAM is not sourced (dsmcFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
CLOUD="python3 $HERE/compare_dsmc.py"
FIELDS="python3 $HERE/../solvers/compare_fields.py"
FIELD_LIST="rhoN rhoM dsmcRhoN linearKE internalE iDof momentum q fD boundaryT boundaryU dsmcSigmaTcRMax"
FO_LIST="rhoNMean rhoMMean dsmcRhoNMean momentumMean linearKEMean internalEMean iDofMean qMean fDMean UMean translationalT internalT overallT p"

# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream; see
# tests/functionObjects/openfoam_validation.sh): a small LD_PRELOAD library
# returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/discreteMethods/dsmcFoam/wedge15Ma5" ]; then
        TUT=$d/discreteMethods/dsmcFoam
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v dsmcFoam), tutorials: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

# prepare <tutorial> <dir> <endTime> <writeInterval>: copies a tutorial,
# writes at 17 digits and meshes it.
prepare() {
    rm -rf "$2"
    cp -r "$TUT/$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/log.* "$2/constant/polyMesh"
    python3 - "$2/system/controlDict" "$3" "$4" <<'PY'
import re, sys
p, end, interval = sys.argv[1:4]
s = open(p).read()
for key, val in (("endTime", end), ("writeInterval", interval), ("writePrecision", "17"),
                 ("writeControl", "runTime")):
    s = re.sub(r"\n" + key + r"\s+[^;]*;", "\n" + key + " " + val + ";", s)
open(p, "w").write(s)
PY
    (cd "$2" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $2"; exit 1; }
}

fail=0
nFo=0
check() {  # <label> <reference time dir> <vela time dir> <cloud name>
    echo "-- $1"
    $CLOUD "$2/lagrangian/$4" "$3/lagrangian/$4" || fail=1
    $FIELDS "$2" "$3" 0 $FIELD_LIST || fail=1
    # Function-object fields: written by both codes or by neither.
    local fo=()
    for f in $FO_LIST; do
        if [ -f "$2/$f" ]; then
            fo+=("$f")
        elif [ -f "$3/$f" ]; then
            echo "  $f written by VelaCFD only  FAILED"
            fail=1
        fi
    done
    if [ ${#fo[@]} -gt 0 ]; then
        nFo=$((nFo + 1))
        $FIELDS "$2" "$3" 0 "${fo[@]}" || fail=1
    fi
}

runOF() {  # <dir> <app>
    (cd "$1" && LD_PRELOAD="$PRELOAD" "$2" > "log.$2" 2>&1) || { echo "$2 failed in $1"; tail -20 "$1/log.$2"; exit 1; }
}
runVela() {  # <dir> [vela arguments]
    local d=$1
    shift
    "$BUILD/vela" "$@" -strict -case "$d" > "$d/log.vela" 2>&1 || { echo "vela failed in $d"; tail -20 "$d/log.vela"; exit 1; }
}

# -- dsmcInitialise and the runs ------------------------------------------
declare -A endTime=([freeSpaceStream]=1e-4 [supersonicCorner]=2e-5 [wedge15Ma5]=8e-5 [freeSpacePeriodic]=2e-5)
declare -A writeInterval=([freeSpaceStream]=5e-5 [supersonicCorner]=1e-5 [wedge15Ma5]=4e-5 [freeSpacePeriodic]=1e-5)
for t in freeSpaceStream supersonicCorner wedge15Ma5 freeSpacePeriodic; do
    of="$WORK/$t.of"
    prepare "$t" "$of" "${endTime[$t]}" "${writeInterval[$t]}"
    init="$WORK/$t.init"
    rm -rf "$init"
    cp -r "$of" "$init"
    runOF "$of" dsmcInitialise
    runVela "$init" dsmcInitialise
    echo "-- init: $t"
    $CLOUD "$of/0/lagrangian/dsmc" "$init/0/lagrangian/dsmc" || fail=1
    $FIELDS "$of/0" "$init/0" 0 dsmcSigmaTcRMax rhoN || fail=1
    vela="$WORK/$t.vela"
    rm -rf "$vela"
    cp -r "$of" "$vela"
    runOF "$of" dsmcFoam
    runVela "$vela"
    for w in $(cd "$of" && ls -d [0-9]* | grep -v '^0$'); do
        check "$t at $w" "$of/$w" "$vela/$w" dsmc
    done
    if [ -d "$of/postProcessing" ]; then
        python3 "$HERE/../functionObjects/compare_postprocessing.py" "$vela" "$of" 1e-12 || fail=1
    fi
done
# -- rotational cyclic patches --------------------------------------------
sec="$WORK/sector.of"
python3 "$HERE/dsmc_sector_case.py" "$TUT/freeSpacePeriodic" "$TUT/supersonicCorner" "$sec"
edit "$sec/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 2e-5;', s)"
edit "$sec/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 1e-5;', s)"
edit "$sec/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 17;', s)"
(cd "$sec" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $sec"; exit 1; }
rm -rf "$WORK/sector.init" "$WORK/sector.vela"
cp -r "$sec" "$WORK/sector.init"
runOF "$sec" dsmcInitialise
runVela "$WORK/sector.init" dsmcInitialise
echo "-- init: sector"
$CLOUD "$sec/0/lagrangian/dsmc" "$WORK/sector.init/0/lagrangian/dsmc" || fail=1
cp -r "$sec" "$WORK/sector.vela"
runOF "$sec" dsmcFoam
runVela "$WORK/sector.vela"
for w in 1e-05 2e-05; do
    check "sector at $w" "$sec/$w" "$WORK/sector.vela/$w" dsmc
done

if [ "$nFo" -eq 0 ]; then
    echo "  no function-object fields were compared  FAILED"
    fail=1
fi

# -- restart ---------------------------------------------------------------
for c in of vela; do
    d="$WORK/restart.$c"
    rm -rf "$d"
    mkdir -p "$d"
    cp -r "$WORK/wedge15Ma5.of/constant" "$WORK/wedge15Ma5.of/system" "$WORK/wedge15Ma5.of/4e-05" "$d/"
    edit "$d/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
    # Without the function objects: VelaCFD's fieldAverage does not continue
    # averages stored by an earlier run.
    edit "$d/system/controlDict" "s[:s.index(chr(10) + 'functions')] + chr(10)"
done
runOF "$WORK/restart.of" dsmcFoam
runVela "$WORK/restart.vela"
check "restart at 8e-05" "$WORK/restart.of/8e-05" "$WORK/restart.vela/8e-05" dsmc
for c in of vela; do
    d="$WORK/restartPeriodic.$c"
    rm -rf "$d"
    mkdir -p "$d"
    cp -r "$WORK/freeSpacePeriodic.of/constant" "$WORK/freeSpacePeriodic.of/system" "$WORK/freeSpacePeriodic.of/1e-05" "$d/"
    edit "$d/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
    edit "$d/system/controlDict" "s[:s.index(chr(10) + 'functions')] + chr(10)"
done
runOF "$WORK/restartPeriodic.of" dsmcFoam
runVela "$WORK/restartPeriodic.vela"
check "freeSpacePeriodic restart at 2e-05" "$WORK/restartPeriodic.of/2e-05" "$WORK/restartPeriodic.vela/2e-05" dsmc

# -- determinism -------------------------------------------------------------
again="$WORK/wedge15Ma5.again"
rm -rf "$again"
mkdir -p "$again"
cp -r "$WORK/wedge15Ma5.of/constant" "$WORK/wedge15Ma5.of/system" "$WORK/wedge15Ma5.of/0" "$again/"
runVela "$again"
echo "-- determinism"
for f in lagrangian/dsmc/coordinates lagrangian/dsmc/U lagrangian/dsmc/Ei rhoN q; do
    cmp -s "$WORK/wedge15Ma5.vela/8e-05/$f" "$again/8e-05/$f" || { echo "  $f differs between two runs  FAILED"; fail=1; }
done

# -- must-fail control -------------------------------------------------------
ctl="$WORK/wedge15Ma5.control"
rm -rf "$ctl"
mkdir -p "$ctl"
cp -r "$WORK/wedge15Ma5.of/constant" "$WORK/wedge15Ma5.of/system" "$WORK/wedge15Ma5.of/0" "$ctl/"
edit "$ctl/constant/dsmcProperties" "s.replace('46.5e-27', '46.500047e-27', 1)"
runVela "$ctl"
echo "-- must-fail control (N2 mass changed by 1e-6)"
if $CLOUD "$WORK/wedge15Ma5.of/8e-05/lagrangian/dsmc" "$ctl/8e-05/lagrangian/dsmc" > "$ctl/compare.log"; then
    echo "  the control matched OpenFOAM: the comparison cannot detect a change  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

echo "-- must-fail control: dsmcFields output of the same run"
if $FIELDS "$WORK/wedge15Ma5.of/8e-05" "$ctl/8e-05" 0 translationalT overallT p > "$ctl/compare_fo.log"; then
    echo "  the control matched OpenFOAM: the comparison cannot detect a change  FAILED"
    fail=1
else
    echo "  differs as expected"
fi

if [ "$fail" -ne 0 ]; then
    echo "DSMC VALIDATION FAILED"
    exit 1
fi
echo "DSMC VALIDATION PASSED"
