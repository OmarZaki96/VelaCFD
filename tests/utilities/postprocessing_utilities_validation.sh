#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Post-processing and miscellaneous utilities against OpenFOAM v1912:
# `vela <utility>` and the OpenFOAM utility run on copies of the same case,
# and their standard output and the files they write must be identical
# (tests/utilities/compare_foam_outputs.py; FoamFile banners and the arch
# header entry are not compared).
#
#   profilingSummary  icoFoam cavity run with profiling on 2 and 3
#                     processors; all times, -latestTime, -time ranges,
#                     -withZero (no files at 0), a missing processor file,
#                     triggers and numbers missing on one processor,
#                     writePrecision 10; no processor directories.
#
# Must-fail controls: each section has one (named "*_control") that
# changes the input for VelaCFD only and must FAIL. Determinism: two
# VelaCFD runs write identical bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/postprocessing_utilities_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching sections.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: postprocessing_utilities_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v profilingSummary >/dev/null || { echo "OpenFOAM is not sourced (profilingSummary not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/incompressible/icoFoam/cavity/cavity/system/controlDict" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
CMP="python3 $HERE/compare_foam_outputs.py"
MPIRUN=(mpirun -np)
if [ "$(id -u)" = 0 ]; then MPIRUN=(mpirun --allow-run-as-root --oversubscribe -np); else MPIRUN=(mpirun --oversubscribe -np); fi
echo "== OpenFOAM: $(command -v profilingSummary), tutorials: $TUT, work dir: $WORK"

fail=0
selected() {
    { [ -z "${VELA_CASES:-}" ] || [[ "$1" =~ $VELA_CASES ]]; } &&
        { [ -z "${VELA_SKIP_CASES:-}" ] || ! [[ "$1" =~ $VELA_SKIP_CASES ]]; }
}
result() {  # name expect(pass|fail) status message
    local name=$1 expect=$2 st=$3 msg=$4
    if [ "$st" = 0 ]; then
        if [ "$expect" = pass ]; then echo "ok   $name ($msg)"; else echo "FAIL $name: must-fail control passed"; fail=1; fi
    else
        if [ "$expect" = fail ]; then echo "ok   $name (must-fail control failed as it should)"
        else echo "FAIL $name: $msg"; fail=1; fi
    fi
}

# ---------------------------------------------------------------- profilingSummary
# ps_case name n  : a cavity run on n processors with profiling on.
ps_case() {
    local dir=$WORK/ps_src$2
    [ -d "$dir" ] && return 0
    cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$dir"
    (
        cd "$dir"
        foamDictionary -entry profiling -set '{ active true; cpuInfo true; memInfo true; sysInfo true; }' \
            system/controlDict >/dev/null
        cat >system/decomposeParDict <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $2;
method simple;
coeffs { n ($2 1 1); }
EOF
        blockMesh >log.blockMesh 2>&1
        decomposePar >log.decomposePar 2>&1
        "${MPIRUN[@]}" "$2" icoFoam -parallel >log.icoFoam 2>&1
    )
}
# ps_pair name expect src args... ; PS_EDIT runs in the VelaCFD copy only.
ps_pair() {
    local name=$1 expect=$2 src=$3
    shift 3
    selected "$name" || return 0
    rm -rf "$WORK/$name.of" "$WORK/$name.vela"
    cp -r "$src" "$WORK/$name.of"
    [ -n "${PS_PREP:-}" ] && (cd "$WORK/$name.of" && eval "$PS_PREP")
    cp -r "$WORK/$name.of" "$WORK/$name.vela"
    [ -n "${PS_EDIT:-}" ] && (cd "$WORK/$name.vela" && eval "$PS_EDIT")
    local st=0 msg
    (cd "$WORK/$name.of" && profilingSummary "$@" >log.ps 2>&1) || true
    (cd "$WORK/$name.vela" && "$BUILD/vela" profilingSummary "$@" >log.ps 2>&1) || true
    msg=$($CMP log "$WORK/$name.vela/log.ps" "$WORK/$name.of/log.ps") || st=1
    if [ $st = 0 ] && [ -d "$WORK/$name.of/postProcessing" ]; then
        # location is the absolute output directory: compare it relative to the case
        sed -i "s#$WORK/$name.vela/#$WORK/$name.of/#" $(find "$WORK/$name.vela/postProcessing" -type f)
        msg="$msg, $($CMP tree "$WORK/$name.vela/postProcessing" "$WORK/$name.of/postProcessing")" || st=1
    elif [ $st = 0 ] && [ -d "$WORK/$name.vela/postProcessing" ]; then
        msg="vela wrote postProcessing/, OpenFOAM did not"; st=1
    fi
    result "$name" "$expect" $st "$msg"
}

if selected profilingSummary; then
    ps_case ps 2
    ps_case ps 3
    P2=$WORK/ps_src2 P3=$WORK/ps_src3
    PS_PREP='' ps_pair profilingSummary_all pass "$P2"
    PS_PREP='' ps_pair profilingSummary_3procs pass "$P3"
    PS_PREP='' ps_pair profilingSummary_latest pass "$P3" -latestTime
    PS_PREP='' ps_pair profilingSummary_ranges pass "$P2" -time '0.2:0.3,0.44'
    PS_PREP='' ps_pair profilingSummary_withZero pass "$P2" -withZero -time 0:0.1
    PS_PREP='rm processor1/0.3/uniform/profiling' ps_pair profilingSummary_missingFile pass "$P3"
    PS_PREP='rm processor0/0.3/uniform/profiling processor1/0.3/uniform/profiling' \
        ps_pair profilingSummary_missingTwo pass "$P3" -time 0.3
    # trigger5 missing on processor 1, maxMem missing on processor 2, calls
    # differing, and a description without the processor suffix.
    PS_PREP="foamDictionary -entry profiling/trigger5 -remove processor1/0.5/uniform/profiling >/dev/null;
             foamDictionary -entry profiling/trigger3/maxMem -remove processor2/0.5/uniform/profiling >/dev/null;
             foamDictionary -entry profiling/trigger4/calls -set 7 processor2/0.5/uniform/profiling >/dev/null;
             foamDictionary -entry memInfo/free -set 12345 processor1/0.5/uniform/profiling >/dev/null" \
        ps_pair profilingSummary_edited pass "$P3" -latestTime
    PS_PREP='foamDictionary -entry writePrecision -set 10 system/controlDict >/dev/null' \
        ps_pair profilingSummary_precision pass "$P2" -latestTime
    PS_PREP='rm -rf processor*' ps_pair profilingSummary_noProcessors pass "$P2"
    PS_PREP='' PS_EDIT='foamDictionary -entry profiling/trigger4/calls -set 7 processor1/0.5/uniform/profiling >/dev/null' \
        ps_pair profilingSummary_control fail "$P2" -latestTime
    PS_EDIT=''
    # Determinism: a second VelaCFD run writes the same bytes.
    if [ -d "$WORK/profilingSummary_all.vela/postProcessing" ]; then
        rm -rf "$WORK/ps_det1" && cp -r "$WORK/profilingSummary_all.vela/postProcessing" "$WORK/ps_det1"
        (cd "$WORK/profilingSummary_all.vela" && rm -rf postProcessing && "$BUILD/vela" profilingSummary >/dev/null 2>&1)
        sed -i "s#$WORK/profilingSummary_all.vela/#$WORK/profilingSummary_all.of/#" \
            $(find "$WORK/profilingSummary_all.vela/postProcessing" -type f)
        if diff -r "$WORK/ps_det1" "$WORK/profilingSummary_all.vela/postProcessing" >/dev/null; then
            echo "ok   profilingSummary_determinism (identical bytes)"
        else echo "FAIL profilingSummary_determinism"; fail=1; fi
    fi
fi

if [ $fail = 0 ]; then echo "== all post-processing utility checks passed"; else echo "== FAILED"; fi
exit $fail
