#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of standalone postProcess on a case without a flux file:
# `postProcess -func "grad(U)" -time 0` and `-func "mag(U)"` on the v1912
# cavity (blockMesh, uniform U (1 2 0), no phi written yet). OpenFOAM v1912
# runs both; VelaCFD used to stop with "field phi was not read" because
# the field functions compared the field name with the flux's name.
# Compared with stored OpenFOAM v1912 output to 1e-12.
# Must-fail control: the stored grad(U) with one value changed.
#
# Usage: tests/utilities/post_process_no_phi_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
BUILD=$(cd "${1:?usage: post_process_no_phi_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
COMPARE="$HERE/../solvers/compare_fields.py"
DATA="$HERE/data/postProcessNoPhi"
PY=${PYTHON:-python3}
rm -rf "${WORK:?}/case" "${WORK:?}/ref" "${WORK:?}/bad"
tar -xzf "$DATA/case.tar.gz" -C "$WORK"
tar -xzf "$DATA/ref.tar.gz" -C "$WORK"
fail=0
(cd "$WORK/case" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
for f in "grad(U)" "mag(U)"; do
    if ! (cd "$WORK/case" && "$BUILD/vela" postProcess -func "$f" -time 0 > "log.$f" 2>&1); then
        echo "FAIL: postProcess -func $f stopped:"; tail -n 5 "$WORK/case/log.$f"; fail=1; continue
    fi
    if "$PY" "$COMPARE" "$WORK/ref" "$WORK/case/0" 1e-12 "$f"; then echo "PASS: $f"; else echo "FAIL: $f differs"; fail=1; fi
done
# Must-fail control.
mkdir -p "$WORK/bad" && cp "$WORK/ref/grad(U)" "$WORK/bad/"
"$PY" - "$WORK/bad/grad(U)" <<'PYEOF'
import re, sys
p = sys.argv[1]; s = open(p).read()
s = re.sub(r'\(\s*([-0-9.e+]+)', lambda m: '(' + repr(float(m.group(1)) + 1.0), s, count=1)
open(p, 'w').write(s)
PYEOF
if [ -f "$WORK/case/0/grad(U)" ] && "$PY" "$COMPARE" "$WORK/bad" "$WORK/case/0" 1e-12 "grad(U)" > /dev/null 2>&1; then
    echo "FAIL: control (changed grad(U)) passed"; fail=1
else echo "PASS: control fails as it should"; fi
[ $fail = 0 ] && echo "postProcessNoPhi: all checks passed"
exit $fail
