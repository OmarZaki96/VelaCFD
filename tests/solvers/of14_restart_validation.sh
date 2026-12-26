#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of an OpenFOAM 14 Crank-Nicolson restart. OpenFOAM 14
# writes the scheme's state under the scheme's name
# (CrankNicolson:ddt0(U), CrankNicolson:ddt0(sigma),
# CrankNicolson:ddtCorrDdt0(U), CrankNicolson:ddtCorrDdt0(phi)); a restart
# that misses them starts the scheme cold (p 100% off).
# The case is OpenFOAM 14's planarContraction (incompressibleFluid, laminar
# Maxwell, CrankNicolson 0.9, tight solvers) as OpenFOAM 14 wrote it at
# 0.0006, stored in tests/solvers/data/of14CnRestart/case.tar.gz. VelaCFD
# restarts from it to 0.0012; U, p and sigma are compared with what
# OpenFOAM 14 wrote there (stored gzipped), to 1e-9 relative. VelaCFD must
# also write its own state under OpenFOAM 14's names, so that OpenFOAM 14
# can restart from it.
# Must-fail control: the restart without the CrankNicolson:* files must
# FAIL the comparison.
#
# Usage: tests/solvers/of14_restart_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "of14_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of14_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of14CnRestart"
FIELDS="U p sigma"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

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
    python3 - "$REF" "$1/0.0012" $FIELDS <<'PY'
import gzip, re, sys
ref, d, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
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
    print(f"   {f}: rel {e:.2e}" + ("" if e <= 1e-9 else "  FAILED"))
    ok = ok and e <= 1e-9
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== VelaCFD restarts OpenFOAM 14's planarContraction (CrankNicolson 0.9) at 0.0006, compared at 0.0012"
unpack "$WORK/vela"
if run "$WORK/vela" && compare "$WORK/vela"; then echo "   PASS"; else echo "   FAILED"; FAILED="$FAILED restart"; fi
for f in "CrankNicolson:ddt0(U)" "CrankNicolson:ddt0(sigma)" "CrankNicolson:ddtCorrDdt0(U)" "CrankNicolson:ddtCorrDdt0(phi)"; do
    [ -f "$WORK/vela/0.0012/$f" ] || { echo "   VelaCFD did not write $f"; FAILED="$FAILED names"; }
done

echo "-- control: the restart without the CrankNicolson:* files (must FAIL)"
unpack "$WORK/control"
rm -f "$WORK/control/0.0006/CrankNicolson:"*
if ! run "$WORK/control"; then
    FAILED="$FAILED control"
elif compare "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed without the scheme's state"; FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

if [ -n "$FAILED" ]; then echo "== OpenFOAM 14 restart validation: FAILED:$FAILED"; exit 1; fi
echo "== OpenFOAM 14 restart validation: PASS"
