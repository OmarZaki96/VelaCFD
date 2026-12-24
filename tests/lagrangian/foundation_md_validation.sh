#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the molecular dynamics solvers in the OpenFOAM 13
# (Foundation) form: `vela -solver mdFoam` and `vela -solver
# mdEquilibrationFoam` on an OpenFOAM 13 legacy case (no `application` in
# the controlDict). OpenFOAM 13 writes the molecules' barycentric
# coordinates as `positions` (class IOPosition) and no `coordinates` file;
# VelaCFD reads and writes that form. OpenFOAM v1912, which CI installs, is
# not OpenFOAM 13, so the runs are compared with results OpenFOAM 13
# computed, stored gzipped in tests/lagrangian/data/foundationMd.
#
# Case: tests/lagrangian/mdBox without its application entry. Both codes
# start from the molecules OpenFOAM 13's mdInitialise wrote (it seeds its
# velocities from the clock, so that state is stored too) and run 200
# steps:
#   md     mdFoam
#   equil  mdEquilibrationFoam (targetTemperature 250)
# The clouds must agree to 1e-9 relative (as tests/lagrangian/md_validation.sh:
# the interaction lists sum the forces in another order).
# Must-fail control: md with the O-O Lennard-Jones epsilon changed by 1e-6
# relative in the VelaCFD copy must FAIL.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation_md_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_md_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_md_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationMd"
END=2e-13
INIT_FILES="positions Q v a pi tau specialPosition special id origId origProcId"
END_FILES="positions Q v a pi tau id"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# setup <dir>: the mdBox case in the OpenFOAM 13 form.
setup() {
    rm -rf "${1:?}"
    cp -r "$HERE/mdBox" "$1"
    sed -i '/^application/d' "$1/system/controlDict"
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v mdEquilibrationFoam >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    rm -rf "${REF:?}"; mkdir -p "$REF"
    setup "$WORK/ref_init"
    (cd "$WORK/ref_init" && blockMesh > log.blockMesh 2>&1 && mdInitialise > log.mdInitialise 2>&1)
    for f in $INIT_FILES; do gzip -9 -n -c "$WORK/ref_init/0/lagrangian/moleculeCloud/$f" > "$REF/0.$f.gz"; done
    gzip -9 -n -c "$WORK/ref_init/constant/idList" > "$REF/idList.gz"
    for c in md equil; do
        rm -rf "${WORK:?}/ref_$c"; cp -r "$WORK/ref_init" "$WORK/ref_$c"
        app=mdFoam; [ "$c" = equil ] && app=mdEquilibrationFoam
        (cd "$WORK/ref_$c" && $app > log.$app 2>&1)
        for f in $END_FILES; do gzip -9 -n -c "$WORK/ref_$c/$END/lagrangian/moleculeCloud/$f" > "$REF/$c.$f.gz"; done
    done
    echo "reference written to $REF (OpenFOAM $WM_PROJECT_VERSION)"
    exit 0
fi

# run <label> <app> <dir> [O-O epsilon]
run() {
    setup "$3"
    (cd "$3" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
    mkdir -p "$3/0/lagrangian/moleculeCloud"
    for f in $INIT_FILES; do gunzip -c "$REF/0.$f.gz" > "$3/0/lagrangian/moleculeCloud/$f"; done
    gunzip -c "$REF/idList.gz" > "$3/constant/idList"
    if [ -n "${4:-}" ]; then
        python3 - "$3/system/potentialDict" "$4" <<'PY'
import re, sys
p, e = sys.argv[1], sys.argv[2]
s = open(p).read()
s, n = re.subn(r"(O-O\s*\{[^}]*?epsilon\s+)[^;]*", lambda m: m.group(1) + e, s, count=1)
assert n == 1, "no O-O epsilon"
open(p, "w").write(s)
PY
    fi
    (cd "$3" && "$BUILD/vela" -strict -solver "$2" > "log.$2" 2>&1) || {
        echo "   $1: vela failed (see $3/log.$2)"
        tail -5 "$3/log.$2" || true
        return 1
    }
}

# compare <label> <dir>: the cloud at the end against the stored one.
compare() {
    python3 - "$REF" "$1" "$2/$END/lagrangian/moleculeCloud" $END_FILES <<'PY'
import gzip, os, re, sys
ref, label, out, files = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def values(text):
    # The numbers after the header, the leading count first.
    v = [float(x) for x in num.findall(text[text.index("// *"):])]
    return v[1:]
ok = True
for f in files:
    a = values(gzip.open(f"{ref}/{label}.{f}.gz", "rt").read())
    b = values(open(os.path.join(out, f)).read()) if os.path.exists(os.path.join(out, f)) else []
    if len(a) != len(b):
        print(f"   {f}: {len(b)} numbers, reference {len(a)}")
        ok = False
        continue
    scale = max((abs(x) for x in a), default=0) or 1
    d = max((abs(x - y) for x, y in zip(a, b)), default=0) / scale
    flag = d <= 1e-9
    ok &= flag
    print(f"   {f}: max |diff| / max |ref| = {d:.3e}{'' if flag else '  > 1e-9'}")
sys.exit(0 if ok else 1)
PY
}

FAILED=""
echo "== reference: $REF, work dir: $WORK"
for c in md equil; do
    app=mdFoam; [ "$c" = equil ] && app=mdEquilibrationFoam
    echo "-- $c ($app, 200 steps)"
    if run "$c" "$app" "$WORK/vela_$c" && compare "$c" "$WORK/vela_$c"; then
        echo "   $c: PASS"
    else
        echo "   $c: FAILED"
        FAILED="$FAILED $c"
    fi
done

echo "-- control: md with the O-O epsilon changed by 1e-6 relative (must FAIL)"
eps=$(python3 -c "
import re
s = open('$HERE/mdBox/system/potentialDict').read()
print(repr(float(re.search(r'O-O\s*\{[^}]*?epsilon\s+([^;]*)', s).group(1)) * (1 + 1e-6)))")
if ! run control mdFoam "$WORK/control" "$eps"; then
    FAILED="$FAILED control"
elif compare md "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with a changed epsilon"
    FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

if [ -n "$FAILED" ]; then
    echo "== foundation md validation: FAILED:$FAILED"
    exit 1
fi
echo "== foundation md validation: PASS"
