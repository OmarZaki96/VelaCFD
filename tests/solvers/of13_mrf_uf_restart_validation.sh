#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 13 incompressibleFluid restart with an MRF
# zone and backward time stepping. OpenFOAM 13 writes Uf and reads it on a
# restart; the ddtCorr old flux of the first restarted step comes from it.
# The case is OpenFOAM 13's rotor2DSRF in MRF form as OpenFOAM 13 wrote it
# at 0.001 (tests/solvers/data/of13MrfUfRestart/case.tar.gz, prepared by
# the "Track v1912 tutorial coverage" work). VelaCFD restarts from it to
# 0.002; U, p, k and epsilon are compared with what OpenFOAM 13 wrote there,
# to 5e-8 relative.
# Must-fail control: the restart without the Uf file must FAIL.
# Usage: of13_mrf_uf_restart_validation.sh <build dir> <work dir>
set -euo pipefail
BUILD=$(cd "${1:?build dir}" && pwd)
WORK=${2:?work dir}
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
unpack() { # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1" --strip-components=1
}
run() { # dir
    (cd "$1" && OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact VELA_NATURAL_DIC=1 "$BUILD/vela" > log.vela 2>&1) ||
        { echo "   vela failed:"; tail -n 5 "$1/log.vela"; return 1; }
}
compare() { # dir
    python3 - "$REF" "$1/$END" $FIELDS <<'PY'
import gzip, re, sys
ref, d, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
tol = float(__import__("os").environ.get("TOL", "1e-9"))
def internal(s):
    i = s.index("internalField")
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s[i:])
    body = s[i + m.end():]
    vals = re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", body[:body.index("\n)")])
    return [float(v) for v in vals]
ok = True
for f in fields:
    a = internal(gzip.open(f"{ref}/{f}.gz", "rt").read())
    b = internal(open(f"{d}/{f}").read())
    if len(a) != len(b):
        print(f"   {f}: size {len(b)} vs {len(a)}"); ok = False; continue
    m = max(abs(x) for x in a) or 1.0
    e = max(abs(x - y) for x, y in zip(a, b)) / m
    print(f"   {f}: rel {e:.2e}" + ("" if e <= tol else "  FAILED"))
    ok = ok and e <= tol
sys.exit(0 if ok else 1)
PY
}
restartCase() {
    local name=$1 end=$2 tol=$3 fields=$4 what=$5 ctl=$6 cenv=${7:-}
    REF="$HERE/data/$name"
    FIELDS=$fields
    END=$end
    echo "== VelaCFD restarts OpenFOAM ${VER:-14}'s $name, compared at $end"
    unpack "$WORK/$name"
    if run "$WORK/$name" && TOL=$tol compare "$WORK/$name"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED $name"; fi
    echo "-- control: $what (must FAIL)"
    unpack "$WORK/${name}Control"
    (cd "$WORK/${name}Control" && eval "$ctl")
    if ! ( if [ -n "$cenv" ]; then export "${cenv?}"; fi; run "$WORK/${name}Control" ); then
        FAILED="$FAILED ${name}Control"
    elif TOL=$tol compare "$WORK/${name}Control" > "$WORK/${name}Control.log" 2>&1; then
        echo "   control: the comparison passed"; FAILED="$FAILED ${name}Control"
    else
        echo "   control: FAILED as it must"
    fi
}

FAILED=""
VER=13 restartCase of13MrfUfRestart 0.002 5e-8 "U p k epsilon" "no Uf file" 'rm -f 0.001/Uf'
if [ -n "$FAILED" ]; then echo "FAILED:$FAILED"; exit 1; fi
echo "PASS"
