#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13/14 external heat-flux walls on a
# single-region compressible fluid (solver fluid, pitzDaily, kEpsilon, five
# steps of 1e-5 s) against stored OpenFOAM 13 and 14 results:
#   of13Flux: externalTemperature with q and no mode (the entries select
#     it);
#   of13Coefficient: the alias externalWallHeatFluxTemperature, mode
#     coefficient with thicknessLayers/kappaLayers (OpenFOAM 13 reads them);
#   of13Mixed / of14Mixed: h and Ta together with q (13) or Q (14); OpenFOAM
#     adds Q/area and q to the flux and keeps h, VelaCFD 0.11 took the q or
#     Q mode alone and dropped h (T 10-20% off in longer runs);
#   of13MixedRestart / of14MixedRestart: the same walls restarted at 3e-5 s
#     from OpenFOAM's written fields, against OpenFOAM's own restart.
#     OpenFOAM 13/14 write q (and OpenFOAM 13's h) as Function1
#     dictionaries {type uniform; value ...;}; VelaCFD 0.11 stopped on them;
#   of13Radiative / of14Radiative: h, Ta, emissivity 0.8 and relaxation 0.7
#     (OpenFOAM 14 with layered h: the radiation is added after the
#     layers); VelaCFD 0.11 refused emissivity and relaxation here;
#   of14Layers: OpenFOAM 14's h {type externalWallLayersHeatTransferCoefficient;
#     h; thicknessLayers; kappaLayers}, plus bare layers that OpenFOAM 14
#     ignores.
# All three need the Foundation rule that these walls fix their value
# (fixesValue true: the thermo keeps the wall temperature of the last
# evaluation and takes the wall energy from it). ESI's
# externalWallHeatFluxTemperature does not (the wall temperature comes back
# from the energy after each solve); VelaCFD used ESI's rule for both, T and
# U were 1e-3 off after one step.
# Must-fail control: kEpsilon C1 1.44 -> 1.4401.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 or 14 sourced rewrites that release's
# stored results.
#
# Usage: tests/heatTransfer/foundation_external_wall_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_external_wall_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_external_wall_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/foundationExternalWall"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_EXTWALL_TOL:-1e-9}
END=5e-05
CASES=${VELA_EXTWALL_CASES:-"of13Flux of13Coefficient of14Layers of13Mixed of14Mixed of13MixedRestart of14MixedRestart of13Radiative of14Radiative"}
MID=3e-05
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

release() { case "$1" in of14*) echo 14 ;; *) echo 13 ;; esac; }

setWalls() {  # T-file body
    python3 - "$1" "$2" <<'PY'
import re, sys
p, body = sys.argv[1], sys.argv[2]
s = open(p).read()
for w in ('upperWall', 'lowerWall'):
    m = re.compile(r'(\n\s*' + w + r'\s*\{)[^}]*\}').search(s, s.index('boundaryField'))
    s = s[:m.start()] + m.group(1) + ' ' + body + ' }' + s[m.end():]
open(p, 'w').write(s)
PY
}

restartOf() { case "$1" in *Restart) echo "${1%Restart}" ;; esac; }

setUp() {  # dir case control(0|1)
    local c=$1
    rm -rf "$c"; cp -r "$DATA/case" "$c"
    if [ -n "$(restartOf "$2")" ]; then
        setUp "$c" "$(restartOf "$2")" "$3"
        # Restart from OpenFOAM's written fields at $MID.
        sed -i 's/^startFrom .*/startFrom latestTime;/; s/^writeInterval .*/writeInterval 1;/' "$c/system/controlDict"
        if [ -d "$DATA/$2/mid" ]; then
            mkdir -p "$c/$MID"
            for f in "$DATA/$2"/mid/*.gz; do gunzip -c "$f" > "$c/$MID/$(basename "$f" .gz)"; done
            cp -r "$DATA/$2/mid/uniform" "$c/$MID/"
        fi
        return 0
    fi
    if [ "$(release "$2")" = 14 ]; then
        sed -i 's/Version:  13/Version:  14/' "$c"/system/* "$c"/constant/* "$c"/0/*
    fi
    case "$2" in
        of13Flux) setWalls "$c/0/T" 'type externalTemperature; q uniform 5e4; value uniform 300;' ;;
        of13Coefficient)
            setWalls "$c/0/T" 'type externalWallHeatFluxTemperature; mode coefficient; h uniform 50; Ta constant 400; thicknessLayers (0.01); kappaLayers (2); value uniform 300;' ;;
        of13Mixed) setWalls "$c/0/T" 'type externalTemperature; h uniform 50; Ta constant 400; q uniform 5e4; value uniform 300;' ;;
        of14Mixed) setWalls "$c/0/T" 'type externalTemperature; h uniform 50; Ta constant 400; Q 20; value uniform 300;' ;;
        of13Radiative) setWalls "$c/0/T" 'type externalTemperature; h uniform 50; Ta constant 400; emissivity 0.8; relaxation 0.7; value uniform 300;' ;;
        of14Radiative)
            setWalls "$c/0/T" 'type externalTemperature; h { type externalWallLayersHeatTransferCoefficient; h 50; thicknessLayers (0.01); kappaLayers (2); } Ta constant 400; emissivity 0.8; relaxation 0.7; value uniform 300;' ;;
        of14Layers)
            setWalls "$c/0/T" 'type externalTemperature; h { type externalWallLayersHeatTransferCoefficient; h 50; thicknessLayers (0.01); kappaLayers (2); } Ta constant 400; thicknessLayers (0.05); kappaLayers (0.1); value uniform 300;' ;;
    esac
    if [ "$3" = 1 ]; then
        python3 - "$c/constant/momentumTransport" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = s.replace('model kEpsilon;', 'model kEpsilon; kEpsilonCoeffs { C1 1.4401; }', 1)
open(p, 'w').write(s)
PY
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    have=${WM_PROJECT_VERSION:?source OpenFOAM 13 or 14 first}
    for k in $CASES; do
        [ "$(release "$k")" = "${have%%.*}" ] || continue
        setUp "$WORK/ref-$k" "$k" 0
        if [ -n "$(restartOf "$k")" ]; then
            # OpenFOAM's first leg to $MID, then its own restart.
            rm -rf "${WORK:?}/ref-$k/$MID"
            sed -i "s/^endTime .*/endTime $MID;/; s/^startFrom .*/startFrom startTime;/" "$WORK/ref-$k/system/controlDict"
            (cd "$WORK/ref-$k" && blockMesh > log.blockMesh 2>&1 && foamRun > log.first 2>&1) ||
                { echo "OpenFOAM failed ($k first leg)"; exit 1; }
            mkdir -p "$DATA/$k/mid"
            for f in "$WORK/ref-$k/$MID"/*; do [ -f "$f" ] && gzip -9 -n -c "$f" > "$DATA/$k/mid/$(basename "$f").gz"; done
            rm -rf "${DATA:?}/$k/mid/uniform"; cp -r "$WORK/ref-$k/$MID/uniform" "$DATA/$k/mid/"
            sed -i "s/^endTime .*/endTime $END;/; s/^startFrom .*/startFrom latestTime;/" "$WORK/ref-$k/system/controlDict"
        fi
        (cd "$WORK/ref-$k" && { [ -d constant/polyMesh ] || blockMesh > log.blockMesh 2>&1; } && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed ($k)"; tail -20 "$WORK/ref-$k/log.foamRun"; exit 1; }
        mkdir -p "$DATA/$k"
        for f in T U p; do gzip -9 -n -c "$WORK/ref-$k/$END/$f" > "$DATA/$k/$f.gz"; done
        echo "reference $k written ($have)"
    done
    exit 0
fi

runVela() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) ||
        { tail -20 "$1/log.vela"; return 1; }
}

fail=0
for k in $CASES; do
    r="$WORK/reference-$k/$END"
    rm -rf "$WORK/reference-$k"; mkdir -p "$r"
    for f in T U p; do gunzip -c "$DATA/$k/$f.gz" > "$r/$f"; done
    setUp "$WORK/case-$k" "$k" 0
    if runVela "$WORK/case-$k" && python3 "$FIELDS" "$WORK/case-$k/$END" "$r" "$TOL" T@300 U p; then
        echo "PASS $k"
    else
        echo "FAIL $k"; fail=1
    fi
    setUp "$WORK/control-$k" "$k" 1
    runVela "$WORK/control-$k" || { echo "FAIL $k: control did not run"; fail=1; continue; }
    if python3 "$FIELDS" "$WORK/control-$k/$END" "$r" "$TOL" T@300 U p > "$WORK/control-$k/compare.log" 2>&1; then
        cat "$WORK/control-$k/compare.log"
        echo "must-fail control PASSED: the comparison cannot see C1 1.4401 ($k)"; fail=1
    else
        echo "PASS must-fail control ($k)"
    fi
done

[ "$fail" = 0 ] && echo "== Foundation external wall validation: PASS" ||
    { echo "== Foundation external wall validation: FAIL"; exit 1; }
