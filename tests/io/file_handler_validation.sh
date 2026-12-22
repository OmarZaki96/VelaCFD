#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM's file handlers on the v1912 tutorial
# IO/fileHandler: VelaCFD (vela decomposePar, reconstructPar,
# foamFormatConvert -parallel and the icoUncoupledKinematicParcelFoam solver
# run with mpirun -np 4 vela -parallel) against a real OpenFOAM installation
# running the tutorial's Allrun step by step (each solver run is one time step:
# stopAt writeNow):
#   1. decomposePar -fileHandler collated            processors4/
#   2. solver -fileHandler collated; reconstructPar  5e-05 (with the cloud)
#   3. decomposePar -force (uncollated); solver      processor<N>/1e-04
#   4. solver -fileHandler masterUncollated -ioRanks '(0 2)' with -roots: the
#      processor directories split between machineA/ and machineB/
#   5. solver -fileHandler collated (reading processor<N>/); reconstructPar
#   6. foamFormatConvert -parallel -fileHandler uncollated (collated ->
#      processor<N>/; v1912 resets the clouds' origId and origProcId)
#   7. solver collated -ioRanks '(0 2)' (processors4_0-1/, processors4_2-3/);
#      reconstructPar -ioRanks '(0 2)' from those
#   8. foamFormatConvert again; solver uncollated
#   9. decomposePar collated -force -copyUniform; solver collated -ioRanks
#      '(0 2)' -roots: processors4_0-1/ under machineA/, processors4_2-3/
#      under machineB/
# After each stage the files it wrote (fields, DimensionedFields, every cloud
# file; the collated files split per processor) are compared with
# OpenFOAM's: 1e-10 of each file's largest value, labels exactly (the
# tutorial writes binary).
#
# Must-fail control: the particle density rho0 x1.001 in a VelaCFD copy run
# through stages 1-2.
#
# Usage: source <OpenFOAM>/etc/bashrc;
#        tests/io/file_handler_validation.sh <build-dir> [work-dir]
# MPIRUN overrides the launcher (default: mpirun --oversubscribe, plus
# --allow-run-as-root when running as root).
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ "${1:-}" = --chain ]; then
    shift
    CHAIN=("$@")
    set -- "$VELA_FH_BUILD" "$VELA_FH_WORK"
fi
BUILD=$(cd "${1:?usage: file_handler_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
LISTS="$HERE/foam_lists.py"
APP=icoUncoupledKinematicParcelFoam
command -v "$APP" >/dev/null || { echo "OpenFOAM is not sourced ($APP not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/IO/fileHandler" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/IO/fileHandler"
[ -n "${CHAIN:-}" ] || echo "== OpenFOAM: $(command -v $APP), tutorial: $TUT, launcher: $MPIRUN, work dir: $WORK"

# The commands of one code: run <code> <tool> args... (tool: decomposePar,
# reconstructPar, foamFormatConvert, solve; the last two in parallel).
run() {
    local code=$1 tool=$2
    shift 2
    if [ "$code" = of ]; then
        case $tool in
            solve) $MPIRUN -np 4 "$APP" -parallel "$@" ;;
            foamFormatConvert) $MPIRUN -np 4 foamFormatConvert -parallel "$@" ;;
            *) "$tool" "$@" ;;
        esac
    else
        case $tool in
            solve) $MPIRUN -np 4 "$BUILD/vela" -strict -parallel "$@" ;;
            foamFormatConvert) $MPIRUN -np 4 "$BUILD/vela" foamFormatConvert -parallel "$@" ;;
            *) "$BUILD/vela" "$tool" "$@" ;;
        esac
    fi
}

# snap <case> <stage> <paths...>: keeps a copy of what a stage wrote.
snap() {
    local c=$1 s=$2
    shift 2
    mkdir -p "$c.snap/$s"
    local p
    for p in "$@"; do
        mkdir -p "$c.snap/$s/$(dirname "$p")"
        cp -r "$c/$p" "$c.snap/$s/$p"
    done
}

# The tutorial's Allrun, one stage at a time: chain <code> <case dir>
# [last stage]. The stages run in a new shell (this script with --chain),
# where set -e stops them at the first failing command.
chain() {
    local log="$2/log.chain"
    "$BASH" "$HERE/file_handler_validation.sh" --chain "$@" || {
        echo "$1: the chain failed (see $log)"
        tail -20 "$log"
        return 1
    }
}
stages() {
    local code=$1 c=$2 stopAfter=${3:-9}
    local log="$c/log.chain"
    (
        cd "$c"
        d=$PWD
        blockMesh > log.blockMesh 2>&1
        echo "-- 1" >> "$log"
        run "$code" decomposePar -fileHandler collated >> "$log" 2>&1
        snap "$d" 1 processors4
        echo "-- 2" >> "$log"
        run "$code" solve -fileHandler collated >> "$log" 2>&1
        run "$code" reconstructPar -latestTime -fileHandler collated >> "$log" 2>&1
        snap "$d" 2 5e-05
        [ "$stopAfter" -gt 2 ] || exit 0
        echo "-- 3" >> "$log"
        run "$code" decomposePar -fileHandler uncollated -force >> "$log" 2>&1
        run "$code" solve -fileHandler uncollated >> "$log" 2>&1
        snap "$d" 3 processor0/0.0001 processor1/0.0001 processor2/0.0001 processor3/0.0001
        echo "-- 4" >> "$log"
        rm -rf machineA/fileHandler machineB/fileHandler
        mkdir -p machineA/fileHandler machineB/fileHandler
        cp -r processor0 processor1 system machineA/fileHandler/
        mkdir -p machineA/fileHandler/constant
        cp constant/* machineA/fileHandler/constant/ 2>/dev/null || true
        cp -r processor2 processor3 machineB/fileHandler/
        (cd machineA/fileHandler && run "$code" solve -fileHandler masterUncollated -ioRanks '(0 2)' \
            -roots "(\"$d/machineA\" \"$d/machineB\" \"$d/machineB\")") >> "$log" 2>&1
        snap "$d" 4 machineA/fileHandler/processor0/0.00015 machineA/fileHandler/processor1/0.00015 \
            machineB/fileHandler/processor2/0.00015 machineB/fileHandler/processor3/0.00015
        echo "-- 5" >> "$log"
        run "$code" solve -fileHandler collated >> "$log" 2>&1
        run "$code" reconstructPar -latestTime -fileHandler collated >> "$log" 2>&1
        snap "$d" 5 0.00015 processors4
        echo "-- 6" >> "$log"
        run "$code" foamFormatConvert -fileHandler uncollated >> "$log" 2>&1
        snap "$d" 6 processor0/0.00015 processor1/0.00015 processor2/0.00015 processor3/0.00015
        echo "-- 7" >> "$log"
        run "$code" solve -fileHandler collated -ioRanks '(0 2)' >> "$log" 2>&1
        rm -rf processors4
        run "$code" reconstructPar -latestTime -fileHandler collated -ioRanks '(0 2)' >> "$log" 2>&1
        snap "$d" 7 0.0002 processors4_0-1 processors4_2-3
        echo "-- 8" >> "$log"
        run "$code" foamFormatConvert -fileHandler uncollated >> "$log" 2>&1
        run "$code" solve -fileHandler uncollated >> "$log" 2>&1
        snap "$d" 8 processor0/0.00025 processor1/0.00025 processor2/0.00025 processor3/0.00025
        echo "-- 9" >> "$log"
        run "$code" decomposePar -fileHandler collated -force -copyUniform >> "$log" 2>&1
        rm -rf machineA/fileHandler machineB/fileHandler
        mkdir -p machineA/fileHandler machineB/fileHandler
        cp -r processors4 system machineA/fileHandler/
        mkdir -p machineA/fileHandler/constant
        cp constant/* machineA/fileHandler/constant/ 2>/dev/null || true
        (cd machineA/fileHandler && run "$code" solve -fileHandler collated -ioRanks '(0 2)' \
            -roots "(\"$d/machineA\" \"$d/machineB\" \"$d/machineB\")") >> "$log" 2>&1
        snap "$d" 9 machineA/fileHandler/processors4_0-1 machineB/fileHandler/processors4_2-3
    )
}

if [ -n "${CHAIN:-}" ]; then
    stages "${CHAIN[@]}"
    exit
fi
export VELA_FH_BUILD="$BUILD" VELA_FH_WORK="$WORK" MPIRUN

newCase() {
    rm -rf "$1" "$1.snap"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/processor* "$1"/machine* "$1"/log.*
}

# Compares stage directories; collated directories processor by processor.
cmpStage() {  # stage
    local s=$1 a="$WORK/vela.snap/$1" b="$WORK/of.snap/$1" rc=0
    echo "== stage $s"
    local p
    while IFS= read -r p; do
        local rel=${p#"$b/"}
        if [[ $(basename "$rel") == processors4* ]]; then
            local n first=0 last=3
            n=$(basename "$rel")
            if [[ $n == *_* ]]; then first=${n#*_}; last=${first#*-}; first=${first%-*}; fi
            local i
            for ((i = 0; i <= last - first; i++)); do
                rm -rf "$WORK/x" && mkdir -p "$WORK/x/a" "$WORK/x/b"
                python3 "$LISTS" explode "$a/$rel" "$i" "$WORK/x/a"
                python3 "$LISTS" explode "$b/$rel" "$i" "$WORK/x/b"
                echo "  $rel, processor $((first + i)):"
                python3 "$LISTS" compare "$WORK/x/a" "$WORK/x/b" 1e-10 || rc=1
            done
        else
            echo "  $rel:"
            python3 "$LISTS" compare "$a/$rel" "$b/$rel" 1e-10 || rc=1
        fi
    done < <(find "$b" -mindepth 1 -maxdepth 4 -type d -not -path '*/processor*/*/*' -not -path '*/processors4*/*' \
        \( -name 'processors4*' -o -regex '.*/[0-9.e-]+' \) | sort)
    return $rc
}

fail=0
newCase "$WORK/of"
newCase "$WORK/vela"
chain of "$WORK/of"
chain vela "$WORK/vela" || fail=1
if [ "$fail" -eq 0 ]; then
    for s in 1 2 3 4 5 6 7 8 9; do cmpStage "$s" || fail=1; done
fi

# Must-fail control: the particle density, stages 1-2.
newCase "$WORK/control"
sed -i -E 's/^(\s*rho0\s+)([0-9.eE+-]+);/echo "\1$(python3 -c "print(\2*1.001)");"/e' \
    "$WORK/control/constant/kinematicCloudProperties"
grep -q "rho0" "$WORK/control/constant/kinematicCloudProperties"
if chain vela "$WORK/control" 2; then
    if python3 "$LISTS" compare "$WORK/control.snap/2/5e-05" "$WORK/of.snap/2/5e-05" 1e-10 > "$WORK/control.txt"; then
        echo "== must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "$WORK/control.txt"
        fail=1
    else
        echo "== must-fail control: detected (as required)"
    fi
else
    echo "== must-fail control: run failed"
    fail=1
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== file handler validation passed"
