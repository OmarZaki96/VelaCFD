#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela decomposePar` with OpenFOAM v2412's method `structured` (the layer
# of cells next to some patches split by an inner method, then carried
# through the mesh), its 1/2D-direction warnings, v2412's mappedField
# written form, and `decomposePar -fields` (the fields over the existing
# processor meshes), against the log and processor files v2412 wrote for
# the same synthetic case (make_decompose_par_structured2412_case.py),
# stored gzipped in tests/utilities/data/decomposeParStructured2412.
# Steps: "decompose" (decomposePar), "fields" (0/T changed, then
# decomposePar -fields). The log from "Create time" on (the decomposition
# time masked) and every processor file from its FoamFile line on must be
# identical. Must-fail control: the case with only `base` selected must
# FAIL. MAKE_REFERENCE=1 with v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/decompose_par_structured2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "decompose_par_structured2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: decompose_par_structured2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/decomposeParStructured2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

# The log from "Create time" on, the decomposition time masked, then every
# processor file from its FoamFile line on.
dump() {
    python3 - "$1" "$2" << 'PY'
import os, re, sys
case, log = sys.argv[1], sys.argv[2]
text = open(log).read()
i = text.find("Create time")
text = text[i:] if i >= 0 else text
text = re.sub(r"Finished decomposition in [^\n]*", "Finished decomposition in X", text)
text = re.sub(r"\n[^\n]*(ExecutionTime|ClockTime)[^\n]*", "", text)
out = ["== log\n" + text]
for root, dirs, files in sorted(os.walk(case)):
    dirs.sort()
    rel = os.path.relpath(root, case)
    if not rel.startswith("processor"):
        continue
    for f in sorted(files):
        b = open(os.path.join(root, f)).read()
        j = b.find("FoamFile")
        out.append("== %s/%s\n%s" % (rel, f, b[j:] if j >= 0 else b))
sys.stdout.write("\n".join(out))
PY
}

run() {  # <case dir> <step> ; runs the step with the decomposePar in PATH
    local c=$1
    if [ "$2" = fields ]; then
        sed -i 's/^internalField   uniform 300;/internalField   uniform 301.5;/' "$c/0/T"
        (cd "$c" && $DP decomposePar -fields > log.fields 2>&1)
    else
        (cd "$c" && $DP decomposePar > log.decompose 2>&1)
    fi
}

STEPS="decompose fields"
rm -rf "$WORK/case" "$WORK/control"
python3 "$HERE/make_decompose_par_structured2412_case.py" "$WORK/case"
python3 "$HERE/make_decompose_par_structured2412_case.py" "$WORK/control" control
for c in case control; do
    (cd "$WORK/$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1)
done

if [ -n "$MAKE_REFERENCE" ]; then
    DP=""
    mkdir -p "$REF"
    for s in $STEPS; do
        run "$WORK/case" $s
        dump "$WORK/case" "$WORK/case/log.$s" | gzip -n > "$REF/$s.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

DP="$BUILD/vela"
status=0
for s in $STEPS; do
    run "$WORK/case" $s
    if cmp -s <(dump "$WORK/case" "$WORK/case/log.$s") <(gunzip -c "$REF/$s.gz"); then
        echo "  $s: identical"
    else
        echo "  $s: DIFFERS"
        diff <(dump "$WORK/case" "$WORK/case/log.$s") <(gunzip -c "$REF/$s.gz") | head -20
        status=1
    fi
done
# Must-fail control.
run "$WORK/control" decompose
if cmp -s <(dump "$WORK/control" "$WORK/control/log.decompose") <(gunzip -c "$REF/decompose.gz"); then
    echo "  control: identical (should differ)"
    status=1
else
    echo "  control: differs as it should"
fi
if [ $status -eq 0 ]; then
    echo "== decomposePar structured (v2412) validation: PASS"
else
    echo "== decomposePar structured (v2412) validation: FAIL"
fi
exit $status
