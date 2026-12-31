#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the heat-transfer rules that the ESI releases between
# v1912 and v2412 changed, against stored results of OpenFOAM v2112 and
# v2212. VelaCFD switches each rule on from the release that changed it
# (io::esiSince); before, every case older than v2306 ran with v1912's
# rules and none of these errors was reported.
#
# solidRelax: the snappyMultiRegionHeater case of v2412ChtSettings
# (chtMultiRegionFoam, tight solvers, 50 steps of 1 ms) with
# nNonOrthogonalCorrectors 2 and relaxationFactors { equations { h 0.7; } }
# in the solids. From v2112 solveSolid.H solves a solid's energy once per
# outer corrector and relaxes it before it marks the final corrector (the
# solid takes h's factor, never hFinal's). v1912's rules: heater T 39% of
# its rise off in v2112 and v2212.
#
# externalWall: the coarse hotRadiationRoomFvDOM of v2412FvDomExternalFlux
# (buoyantSimpleFoam, 3 iterations) with the box wall an
# externalWallHeatFluxTemperature (coefficient, h 5, Ta 400, qr with
# qrRelaxation 0.5, emissivity 0.8, one layer 0.02/0.5, relaxation 0.7).
# From v2006: h + VSMALL and the coefficients relaxed against their previous
# values; from v2212: the linearised radiative coefficient with the outer
# surface temperature iterated behind the layers. v1912's rules: T 0.7% of
# its rise off in v2112, 61% in v2212.
#
# radLayers / baffleLayers: the snappyMultiRegionHeater case with
# thicknessLayers (0.002) / kappaLayers (0.1) on heater_to_bottomAir.
# turbulentTemperatureCoupledBaffleMixed (both sides of that interface)
# from v2112 lowers each side's own kappa*deltaCoeffs by its layers (before:
# the layers' conductance in place of the neighbour's); the radiative
# turbulentTemperatureRadCoupledMixed did the same in v2112 only and from
# v2206 puts the layers' conductance 1/(sum + SMALL) in series with the
# neighbour's. v1912's rules: bottomAir T 28% (radiative, v2112), 1e-4
# (radiative, v2212) and 7% (baffle) of its rise off.
#
# Every region's T must agree within 1e-8 of its largest change from 300 K
# or within 1e-10 K (the solids away from the heater barely warm up). Must-fail controls: each case with the banner of
# the release before the rule (v2106 for v2112's rules, v2206 for v2212's
# external wall, v2112 for v2212's radiative layers, v1912 for v2006's
# external wall).
# Determinism: a second run of radLayers v2112 writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2112 and v2212 installed in
# /usr/lib/openfoam (run as a user that may run them) rewrites the stored
# results.
#
# Usage: tests/heatTransfer/esi_release_heat_rules_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_heat_rules_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: esi_release_heat_rules_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
DATA="$HERE/data/esiReleaseHeatRules"
SMRH="$HERE/data/v2412ChtSettings/smrhFrozen.tar.gz"
ROOM="$HERE/data/v2412FvDomExternalFlux/case"
WALLT="$HERE/data/v2412ExternalWallQr/T"
SMRH_REGIONS="bottomAir topAir heater leftSolid rightSolid"

banner() { # dir release (2112, ...; 1912 for v1912)
    grep -rlE "Version: *v?[0-9]{4}" "$1/system" "$1/constant" "$1/0" | xargs sed -i -E "s/(Version: *)v?[0-9]{4}/\1v$2/"
}
# smrh <dir> <kind: relax|rad|baffle>
smrh() {
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar xzf "$SMRH" -C "$1"
    sed -i '/frozenFlow/d' "$1/system/bottomAir/fvSolution"
    if [ "$2" = relax ]; then
        local r
        for r in heater leftSolid rightSolid; do
            printf '\nrelaxationFactors\n{\n    equations\n    {\n        h               0.7;\n    }\n}\n' \
                >> "$1/system/$r/fvSolution"
        done
        return
    fi
    python3 - "$1" "$2" <<'PY'
import sys
d, kind = sys.argv[1], sys.argv[2]
def edit(p, patch, layers):
    s = open(p).read()
    i = s.index("\n    " + patch + "\n")
    j = s.index("}", i)
    blk = s[i:j]
    if kind == "baffle":
        blk = blk.replace("compressible::turbulentTemperatureRadCoupledMixed",
                          "compressible::turbulentTemperatureCoupledBaffleMixed")
    if layers:
        blk = blk.rstrip() + "\n        thicknessLayers (0.002);\n        kappaLayers     (0.1);\n    "
    open(p, "w").write(s[:i] + blk + s[j:])
edit(d + "/0/heater/T", "heater_to_bottomAir", True)
edit(d + "/0/bottomAir/T", "bottomAir_to_heater", kind == "baffle")
PY
}
room() { # dir
    rm -rf "${1:?}"
    cp -r "$ROOM" "$1"
    cp "$WALLT" "$1/0/T"
    sed -i 's/^\( *qrRelaxation *0.5;\)/\1\n        emissivity      0.8;\n        thicknessLayers (0.02);\n        kappaLayers     (0.5);\n        relaxation      0.7;/' "$1/0/T"
    grep -q "emissivity      0.8" "$1/0/T"
}
# setup <stage> <release> <dir>
setup() {
    case $1 in
        solidRelax) smrh "$3" relax ;;
        radLayers) smrh "$3" rad ;;
        baffleLayers) smrh "$3" baffle ;;
        externalWall) room "$3" ;;
    esac
    banner "$3" "$2"
}
endTime() { case $1 in externalWall) echo 3 ;; *) echo 0.05 ;; esac; }
regions() { case $1 in externalWall) echo . ;; *) echo "$SMRH_REGIONS" ;; esac; }
run() { # dir
    (cd "$1" && { [ -f constant/polyMesh/points ] || "$BUILD/vela" blockMesh > log.blockMesh 2>&1; } &&
        OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 "$BUILD/vela" > log.vela 2>&1) ||
        { echo "   vela failed:"; tail -n 5 "$1/log.vela"; return 1; }
}
compare() { # ref-dir result-time-dir regions...
    python3 - "$@" <<'PY'
import gzip, os, re, sys
ref, d, regions = sys.argv[1], sys.argv[2], sys.argv[3:]
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def values(s):
    i = s.index("internalField")
    m = re.search(r"nonuniform\s+List<scalar>\s*(\d+)\s*\(", s[i:])
    if not m:
        return [float(re.search(r"uniform\s+(" + num + ")", s[i:]).group(1))]
    body = s[i + m.end():]
    return [float(v) for v in re.findall(num, body[:body.index("\n)")])]
ok = True
for r in regions:
    p = os.path.join(ref, r, "T.gz")
    if not os.path.exists(p):
        continue
    a = values(gzip.open(p, "rt").read())
    b = values(open(os.path.join(d, r, "T")).read())
    if len(a) != len(b):
        print(f"   {r}/T: size {len(b)} vs {len(a)}"); ok = False; continue
    rise = max(abs(x - 300) for x in a) or 1.0
    dT = max(abs(x - y) for x, y in zip(a, b))
    good = dT / rise <= 1e-8 or dT <= 1e-10
    print(f"   {r}/T: {dT / rise:.2e} of its rise ({dT:.1e} K)" + ("" if good else "  FAILED"))
    ok = ok and good
sys.exit(0 if ok else 1)
PY
}

STAGES="solidRelax:2112 solidRelax:2212 externalWall:2112 externalWall:2212 radLayers:2112 radLayers:2212 baffleLayers:2112"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for s in $STAGES; do
        st=${s%:*}; rel=${s#*:}
        c="$WORK/ref-$st-$rel"
        setup "$st" "$rel" "$c"
        [ "$st" = externalWall ] && (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
        app=$(sed -n -E 's/^application +([A-Za-z]+);/\1/p' "$c/system/controlDict")
        (set +eu; source "/usr/lib/openfoam/openfoam$rel/etc/bashrc" > /dev/null 2>&1; cd "$c" && $app > log.run 2>&1) ||
            { echo "OpenFOAM v$rel failed in $c"; exit 1; }
        t=$(endTime "$st")
        for r in $(regions "$st"); do
            mkdir -p "$DATA/ref/$st-$rel/$r"
            gzip -9nc "$c/$t/$r/T" > "$DATA/ref/$st-$rel/$r/T.gz"
        done
    done
    echo "references written to $DATA/ref"
    exit 0
fi

FAILED=""
for s in $STAGES; do
    st=${s%:*}; rel=${s#*:}
    echo "== $st with a v$rel banner, against OpenFOAM v$rel"
    c="$WORK/$st-$rel"
    setup "$st" "$rel" "$c"
    if run "$c" && compare "$DATA/ref/$st-$rel" "$c/$(endTime "$st")" $(regions "$st"); then
        echo "   PASS"
    else
        echo "   FAILED"; FAILED="$FAILED $st-$rel"
    fi
done

# control <stage> <reference release> <banner release>
control() {
    local c="$WORK/control-$1-$3"
    setup "$1" "$3" "$c"
    if run "$c" > "$c.log" 2>&1 && compare "$DATA/ref/$1-$2" "$c/$(endTime "$1")" $(regions "$1") >> "$c.log" 2>&1; then
        echo "   control $1 v$3 against v$2 PASSED the comparison: the gate cannot see the rule"; FAILED="$FAILED control-$1-$3"
    else
        echo "   control $1 v$3 against v$2 fails, as it must"
    fi
}
echo "== must-fail controls"
control solidRelax 2112 2106
control externalWall 2112 1912
control externalWall 2212 2206
control radLayers 2112 2106
control radLayers 2212 2112
control baffleLayers 2112 2106

echo "== determinism"
d="$WORK/radLayers-2112-again"
setup radLayers 2112 "$d"
run "$d"
for r in $SMRH_REGIONS; do
    if ! cmp -s "$d/0.05/$r/T" "$WORK/radLayers-2112/0.05/$r/T"; then
        echo "   $r/T differs between two runs"; FAILED="$FAILED determinism"
    fi
done

if [ -n "$FAILED" ]; then
    echo "esi_release_heat_rules_validation.sh: FAILED:$FAILED"
    exit 1
fi
echo "esi_release_heat_rules_validation.sh: all passed"
