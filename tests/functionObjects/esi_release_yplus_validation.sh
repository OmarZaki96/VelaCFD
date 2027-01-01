#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the yPlus function object's wall-function rule in the
# ESI releases: from v2112, nutkWallFunction::yPlus takes the viscous
# sublayer value y sqrt(nuEff |snGrad U|)/nu where Cmu^0.25 y sqrt(k)/nu is
# below yPlusLam; before (v1912-v2106), always the k form.
# Case: the pisoFoam RAS cavity (kEpsilon, nutkWallFunction walls), 20
# steps of 0.005 s, a yPlus function object writing at the end. Its yPlus
# field (walls) is compared with stored OpenFOAM v2106 and v2212 output
# (data/esiReleaseYPlus/<rel>.yPlus.gz) to 1e-6 of the largest value
# (the flow itself agrees to ~1e-8).
# Must-fail controls: the v2212 case against v2106's output and the v2106
# case against v2212's.
# LES leg: the same cavity with a kEqn LES model and a turbulenceFields
# function object asking for epsilon and omega, which LESModel computes
# from v2112 (Ce k^1.5/delta, omega = epsilon/(0.09 (k + SMALL))). Its
# fields are compared with stored OpenFOAM v2212 output
# (data/esiReleaseYPlus/2212.les.<field>.gz); the v2106 case must not
# write them (OpenFOAM v2106 divides by the walls' zero k).
#
# MAKE_REFERENCE=<rel>: run inside that release's OpenFOAM environment and
# store data/esiReleaseYPlus/<rel>.yPlus.gz (and, for 2212, the LES leg's
# fields).
#
# Usage: tests/functionObjects/esi_release_yplus_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_yplus_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: esi_release_yplus_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/esiReleaseYPlus"
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pisoFoam/RAS/cavity" ]; then TUT=$d/incompressible/pisoFoam/RAS/cavity; break; fi
done
[ -n "$TUT" ] || { echo "the pisoFoam RAS cavity tutorial was not found"; exit 1; }

setUp() {  # dir release [les]
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1"/[1-9]* "$1/constant/polyMesh"
    python3 - "$1" "$2" "${3:-}" <<'PY'
import os, re, sys
case, rel, les = sys.argv[1], sys.argv[2], sys.argv[3] == 'les' 
for root, _, files in os.walk(case):
    for f in files:
        p = os.path.join(root, f)
        s = open(p).read()
        s = re.sub(r'Version:\s+v?\d{4}', 'Version:  v' + rel, s)
        open(p, 'w').write(s)
p = case + '/system/controlDict'
s = open(p).read()
for k, v in (('endTime', '0.1'), ('writeInterval', '20'), ('writePrecision', '15')):
    s, n = re.subn(r'\n%s\s+[^;]*;' % k, '\n%s %s;' % (k, v), s)
    if n != 1:
        sys.exit('controlDict: no ' + k)
s = re.sub(r'\nfunctions\b.*', '', s, flags=re.S)
if les:
    s += ('\nfunctions\n{\n    tf { type turbulenceFields; libs (fieldFunctionObjects); '
          'fields (epsilon omega); writeControl writeTime; }\n}\n')
    t = case + '/constant/turbulenceProperties'
    u = open(t).read()
    u = re.sub(r'simulationType\s+\w+;', 'simulationType LES;', u)
    u = re.sub(r'\nRAS\b.*', '', u, flags=re.S)
    u += ('\nLES\n{\n    LESModel kEqn;\n    turbulence on;\n    printCoeffs on;\n'
          '    delta cubeRootVol;\n    cubeRootVolCoeffs { deltaCoeff 1; }\n}\n')
    open(t, 'w').write(u)
else:
    s += '\nfunctions\n{\n    yp { type yPlus; libs (fieldFunctionObjects); writeControl writeTime; }\n}\n'
open(p, 'w').write(s)
p = case + '/system/fvSolution'
s = open(p).read()
s = re.sub(r'tolerance\s+[^;]*;', 'tolerance 1e-12;', s)
s = re.sub(r'relTol\s+[^;]*;', 'relTol 0;', s)
open(p, 'w').write(s)
PY
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    c="$WORK/ref${MAKE_REFERENCE}"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
        { tail -n 20 "$c"/log.*; echo "OpenFOAM failed"; exit 1; }
    grep -q "Version: *$MAKE_REFERENCE" "$c/log.pisoFoam" || { echo "not OpenFOAM v$MAKE_REFERENCE"; exit 1; }
    mkdir -p "$DATA"
    gzip -9 -n -c "$c/0.1/yPlus" > "$DATA/$MAKE_REFERENCE.yPlus.gz"
    echo "stored $DATA/$MAKE_REFERENCE.yPlus.gz"
    if [ "$MAKE_REFERENCE" = 2212 ]; then
        c="$WORK/ref${MAKE_REFERENCE}les"
        setUp "$c" "$MAKE_REFERENCE" les
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && pisoFoam > log.pisoFoam 2>&1) ||
            { tail -n 20 "$c"/log.*; echo "OpenFOAM failed (LES)"; exit 1; }
        for f in epsilon omega; do
            gzip -9 -n -c "$c/0.1/turbulenceProperties:$f" > "$DATA/2212.les.$f.gz"
        done
        echo "stored the LES leg's fields"
    fi
    exit 0
fi

# compare <vela file> <reference .gz> [all]: the patch values below
# boundaryField (all: every number after the header)
compare() {
    python3 - "$1" "$2" "${3:-}" <<'PY'
import gzip, re, sys
num = r'-?\d+\.?\d*(?:[eE][-+]?\d+)?'
def walls(s):
    s = s[s.index('internalField' if sys.argv[3] == 'all' else 'boundaryField'):]
    return [float(v) for v in re.findall(num, s)]
a = walls(open(sys.argv[1]).read())
b = walls(gzip.open(sys.argv[2], 'rt').read())
if len(a) != len(b):
    print('  %d values against %d' % (len(a), len(b))); sys.exit(1)
big = max(abs(v) for v in b)
d = max(abs(p - q) for p, q in zip(a, b)) / big
print('  max difference %.2e of the largest value' % d)
sys.exit(0 if d <= 1e-6 else 1)
PY
}

fail=0
for r in 2106 2212; do
    c="$WORK/v$r"
    setUp "$c" "$r"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" > log.vela 2>&1) ||
        { tail -n 20 "$c"/log.vela; echo "FAIL Vela run v$r"; exit 1; }
done
for x in "2106 2106 pass" "2212 2212 pass" "2212 2106 fail" "2106 2212 fail"; do
    set -- $x
    if compare "$WORK/v$1/0.1/yPlus" "$DATA/$2.yPlus.gz"; then
        if [ "$3" = pass ]; then echo "PASS v$1 case = OpenFOAM v$2"; else echo "FAIL must-fail control: v$1 case matched OpenFOAM v$2"; fail=1; fi
    else
        if [ "$3" = pass ]; then echo "FAIL v$1 case against OpenFOAM v$2"; fail=1; else echo "PASS must-fail control: v$1 case differs from OpenFOAM v$2"; fi
    fi
done
# LES leg
for r in 2106 2212; do
    c="$WORK/les$r"
    setUp "$c" "$r" les
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && OMP_NUM_THREADS=1 "$BUILD/vela" > log.vela 2>&1) ||
        { tail -n 20 "$c"/log.vela; echo "FAIL Vela run LES v$r"; exit 1; }
done
for f in epsilon omega; do
    if [ -f "$WORK/les2212/0.1/turbulenceProperties:$f" ] &&
        compare "$WORK/les2212/0.1/turbulenceProperties:$f" "$DATA/2212.les.$f.gz" all; then
        echo "PASS LES v2212 $f = OpenFOAM v2212"
    else
        echo "FAIL LES v2212 $f against OpenFOAM v2212"; fail=1
    fi
    if [ -f "$WORK/les2106/0.1/turbulenceProperties:$f" ]; then
        echo "FAIL must-fail control: the LES v2106 case wrote $f"; fail=1
    else
        echo "PASS must-fail control: the LES v2106 case writes no $f"
    fi
done
[ $fail = 0 ] && echo "== ESI release yPlus validation: PASS" || { echo "== ESI release yPlus validation: FAIL"; exit 1; }
