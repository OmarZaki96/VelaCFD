#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# reactingParcelFoam restart gate (OpenFOAM v1912, backward ddt): a small
# evaporating water spray in air (case in data/reactingParcelRestart, 10
# steps of 1 ms, written at 5 and 10).
#   1. OpenFOAM runs to 0.005, then restarts from it to 0.01 (the reference).
#   2. VelaCFD restarts from OpenFOAM's 0.005: must match. reactingParcelFoam
#      never reads rho (NO_READ), so rho_0 is not read either: the old
#      density is the thermo's. The species are read fields, so H2O_0 is.
#   3. Must-fail control: VelaCFD restarts with H2O_0 removed and must NOT
#      match.
#   4. VelaCFD runs to 0.005 itself (it must write H2O_0) and restarts;
#      OpenFOAM restarting from VelaCFD's 0.005 must match VelaCFD.
#   5. Injection after a restart: model1 becomes a patchInjection from SOI
#      0.006 (its parcels' nParticle scales with 1/volumeTotal; the manual
#      injection's does not) and the saved volumeTotal
#      (uniform/.../reactingCloud1OutputProperties) is doubled. OpenFOAM's injection models set volumeTotal again in their
#      constructors (only injectedParticle(Distribution)Injection keep the
#      file's), so it is ignored: VelaCFD must match, parcel nParticle
#      included. Must-fail control: massTotal doubled must NOT match.
#   6. A subnormal parcel value: the first parcel's U z component in the
#      0.005 cloud files becomes 2e-323 (OpenFOAM writes such values, binary
#      or ascii). OpenFOAM and VelaCFD both restart from it and must match.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc;
#        tests/lagrangian/reacting_parcel_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: reacting_parcel_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"
CLOUD="$HERE/compare_cloud.py"
DATA="$HERE/data/reactingParcelRestart"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
FIELDS="U p H2O T rho"
TOL=1e-5
fail=0

setUp() { # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$DATA/0" "$DATA/constant" "$DATA/system" "$1/"
    (cd "$1" && blockMesh > log.blockMesh 2>&1)
}
endAt() { # dir time
    sed -i "s/^endTime .*/endTime $2;/" "$1/system/controlDict"
}
restartAt() { # dir
    sed -i "s/^startFrom .*/startFrom latestTime;/" "$1/system/controlDict"
    endAt "$1" 0.01
}
vela() { # dir log
    (cd "$1" && "$BUILD/vela" -strict > "$2" 2>&1) || { echo "vela failed in $1"; tail -20 "$1/$2"; exit 1; }
}
of() { # dir log
    (cd "$1" && reactingParcelFoam > "$2" 2>&1) || { echo "OpenFOAM failed in $1"; tail -20 "$1/$2"; exit 1; }
}
check() { # label ref test
    if python3 "$COMPARE" "$2/0.01" "$3/0.01" "$TOL" $FIELDS > "$3/compare.txt" 2>&1 &&
        python3 "$CLOUD" "$2/0.01/lagrangian/reactingCloud1" "$3/0.01/lagrangian/reactingCloud1" "$TOL" "U,d,T" >> "$3/compare.txt" 2>&1; then
        return 0
    fi
    return 1
}

echo "== reactingParcelFoam restart, work dir: $WORK"
setUp "$WORK/half"
endAt "$WORK/half" 0.005
of "$WORK/half" log.first
for k in of vela control; do
    rm -rf "${WORK:?}/$k"
    cp -r "$WORK/half" "$WORK/$k"
    restartAt "$WORK/$k"
done
rm -f "$WORK/control/0.005/H2O_0"
of "$WORK/of" log.run
vela "$WORK/vela" log.vela
vela "$WORK/control" log.vela
if check restart "$WORK/of" "$WORK/vela"; then cat "$WORK/vela/compare.txt"; echo "PASS restart from OpenFOAM's output"
else cat "$WORK/vela/compare.txt"; echo "FAIL restart from OpenFOAM's output"; fail=1; fi
if check control "$WORK/of" "$WORK/control"; then echo "FAIL must-fail control (H2O_0 removed) matched"; fail=1
else echo "PASS must-fail control (H2O_0 removed differs)"; fi

setUp "$WORK/own"
endAt "$WORK/own" 0.005
vela "$WORK/own" log.first
if [ -e "$WORK/own/0.005/H2O_0" ]; then echo "PASS VelaCFD writes H2O_0"; else echo "FAIL VelaCFD does not write H2O_0"; fail=1; fi
rm -rf "${WORK:?}/ownOf"
cp -r "$WORK/own" "$WORK/ownOf"
restartAt "$WORK/own"
restartAt "$WORK/ownOf"
vela "$WORK/own" log.vela
of "$WORK/ownOf" log.run
if check own "$WORK/ownOf" "$WORK/own"; then cat "$WORK/own/compare.txt"; echo "PASS OpenFOAM restarts from VelaCFD's output"
else cat "$WORK/own/compare.txt"; echo "FAIL OpenFOAM restarts from VelaCFD's output"; fail=1; fi

for k in lateOf late lateControl; do
    rm -rf "${WORK:?}/$k"
    cp -r "$WORK/half" "$WORK/$k"
    restartAt "$WORK/$k"
    python3 - "$WORK/$k/constant/reactingCloud1Properties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index("type            manualInjection;")
j = s.index("sizeDistribution", i)
s = s[:i] + """type            patchInjection;
            massTotal       4.188792e-09;
            parcelBasisType mass;
            SOI             0.006;
            duration        0.002;
            patch           inlet;
            parcelsPerSecond 2000;
            U0              (0 0.5 0);
            flowRateProfile constant 1;
            """ + s[j:]
open(p, "w").write(s)
PY
    python3 - "$WORK/$k/0.005/uniform/lagrangian/reactingCloud1/reactingCloud1OutputProperties" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s, n = re.subn(r"(volumeTotal\s+)([0-9.eE+-]+);", lambda m: m.group(1) + repr(2 * float(m.group(2))) + ";", s)
assert n == 1, "volumeTotal not found in " + p
open(p, "w").write(s)
PY
done
grep -q "SOI *0.006;" "$WORK/late/constant/reactingCloud1Properties" || { echo "SOI edit failed"; exit 1; }
sed -i 's/^\( *massTotal *\)4.188792e-09;/\18.377584e-09;/' "$WORK/lateControl/constant/reactingCloud1Properties"
grep -q "8.377584e-09" "$WORK/lateControl/constant/reactingCloud1Properties" || { echo "massTotal edit failed"; exit 1; }
of "$WORK/lateOf" log.run
vela "$WORK/late" log.vela
vela "$WORK/lateControl" log.vela
checkLate() { # ref test
    python3 "$COMPARE" "$1/0.01" "$2/0.01" "$TOL" $FIELDS > "$2/compare.txt" 2>&1 &&
        python3 "$CLOUD" "$1/0.01/lagrangian/reactingCloud1" "$2/0.01/lagrangian/reactingCloud1" "$TOL" "U,d,T,nParticle" >> "$2/compare.txt" 2>&1
}
if checkLate "$WORK/lateOf" "$WORK/late"; then cat "$WORK/late/compare.txt"; echo "PASS injection after a restart ignores the saved volumeTotal"
else cat "$WORK/late/compare.txt"; echo "FAIL injection after a restart (saved volumeTotal)"; fail=1; fi
if checkLate "$WORK/lateOf" "$WORK/lateControl"; then echo "FAIL must-fail control (massTotal doubled) matched"; fail=1
else echo "PASS must-fail control (massTotal doubled differs)"; fi

for k in subOf sub; do
    rm -rf "${WORK:?}/$k"
    cp -r "$WORK/half" "$WORK/$k"
    restartAt "$WORK/$k"
    python3 - "$WORK/$k/0.005/lagrangian/reactingCloud1/U" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
h = s.index("}", s.index("FoamFile"))
m = re.compile(r"\(\s*(\S+)\s+(\S+)\s+(\S+)\s*\)").search(s, h)
assert m, "no parcel velocity in " + p
s = s[: m.start(3)] + "2e-323" + s[m.end(3):]
open(p, "w").write(s)
PY
done
grep -q "2e-323" "$WORK/sub/0.005/lagrangian/reactingCloud1/U" || { echo "subnormal edit failed"; exit 1; }
of "$WORK/subOf" log.run
vela "$WORK/sub" log.vela
if check sub "$WORK/subOf" "$WORK/sub"; then cat "$WORK/sub/compare.txt"; echo "PASS restart from a subnormal parcel value"
else cat "$WORK/sub/compare.txt"; echo "FAIL restart from a subnormal parcel value"; fail=1; fi

if [ "$fail" = 0 ]; then echo "== reactingParcelFoam restart validation: PASS"; else echo "== reactingParcelFoam restart validation: FAIL"; exit 1; fi
