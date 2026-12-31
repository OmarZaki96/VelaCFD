#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the field files decomposePar writes for the ESI
# releases, where they changed between v2106 and v2412:
#   - Function1 entries (uniformFixedValue, fanPressure's fanCurve) in the
#     v2412 forms from v2106 (e.g. "table;" with its Coeffs dictionary);
#   - mixed writes its (zero) source term from v2112;
#   - inletOutlet/outletInlet without a value start from the cell values next
#     to the patch from v2306 (the inlet value before);
#   - mappedField: offsetMode/offset unless collocated, its own field name
#     written until v2206 (and an empty processor patch keeps the one-word
#     offsetMode).
#   - point uniformFixedValue is built (value = f(t), empty list on a patch
#     without points) from v2206, when it moved to meshTools; generic before.
#     A value it read is mapped, not evaluated again (every ESI release).
#   - reconstructPar: uniformFixedValue's constant uniformValue on a patch
#     without faces on processor0 is read as Zero before v2112 (h1).
# Case: pitzDaily (simple decomposition in two) with fields using these
# conditions. The processor field files are compared token by token
# (comments left out) with stored OpenFOAM v2106, v2212, v2306 and v2412 output
# (data/esiReleaseDecomposeForms/<rel>.tar.gz).
# Must-fail controls: each case against the next release's output.
#
# MAKE_REFERENCE=<rel>: run inside that release's OpenFOAM environment and
# store its decomposePar output (the mesh is made by the given build).
#
# Usage: tests/utilities/esi_release_decompose_forms_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "esi_release_decompose_forms_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: esi_release_decompose_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/esiReleaseDecomposeForms"
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d/incompressible/simpleFoam/pitzDaily; break; fi
done
[ -n "$TUT" ] || { echo "the simpleFoam pitzDaily tutorial was not found"; exit 1; }

setUp() {  # dir release
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$TUT/system" "$TUT/constant" "$1/"
    chmod -R u+w "$1"
    rm -rf "$1/constant/polyMesh"
    python3 - "$1" "$2" <<'PY'
import os, re, sys
case, rel = sys.argv[1], sys.argv[2]
banner = ('/*--------------------------------*- C++ -*----------------------------------*\\\n'
          '| =========                 |                                                 |\n'
          '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
          '|  \\\\    /   O peration     | Version:  v%s                                 |\n'
          '\\*---------------------------------------------------------------------------*/\n' % rel)
p = case + '/system/controlDict'
s = open(p).read()
s = re.sub(r'/\*.*?\*/\n', '', s, count=1, flags=re.S)
open(p, 'w').write(banner + s)
open(case + '/system/decomposeParDict', 'w').write(
    'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n'
    'numberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n')
os.makedirs(case + '/0')
open(case + '/constant/tab', 'w').write('((0 0) (1 3))\n')
def field(name, cls, dims, internal, inlet, outlet, walls):
    open(case + '/0/' + name, 'w').write(
        banner + 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n'
        '    object      %s;\n}\ndimensions %s;\ninternalField %s;\nboundaryField\n{\n'
        '    inlet { %s }\n    outlet { %s }\n    upperWall { %s }\n    lowerWall { %s }\n'
        '    frontAndBack { type empty; }\n}\n' % (cls, name, dims, internal, inlet, outlet, walls, walls))
z = '[0 0 0 0 0 0 0]'
field('U', 'volVectorField', '[0 1 -1 0 0 0 0]', 'uniform (1 0 0)', 'type surfaceNormalFixedValue; refValue uniform -10;',
      'type inletOutlet; inletValue uniform (0 0 0);', 'type noSlip;')
field('f1', 'volScalarField', z, 'uniform 0.5', 'type inletOutlet; inletValue uniform 1;',
      'type mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform 0.5; value uniform 1;',
      'type zeroGradient;')
field('f2', 'volScalarField', z, 'uniform 0', 'type uniformFixedValue; uniformValue table ((0 1) (1 2));',
      'type outletInlet; outletValue uniform 3;', 'type fixedValue; value uniform 0;')
field('p', 'volScalarField', '[0 2 -2 0 0 0 0]', 'uniform 0', 'type zeroGradient;',
      'type fanPressure; direction in; p0 uniform 0; fanCurve table ((0 10) (1 5)); value uniform 0;',
      'type zeroGradient;')
for i, f in enumerate(['constant 5', '{ type sine; frequency 1; amplitude 2; scale 1; level 0; }',
                       '{ type square; frequency 1; amplitude 1; scale 1; level 0; markSpace 1; }',
                       '{ type table; values ((0 0) (1 1)); outOfBounds clamp; }',
                       '{ type scale; scale { type linearRamp; start 0; duration 1; } value 5; }', 'zero',
                       'tableFile; uniformValueCoeffs { file "<constant>/tab"; }']):
    field('g%d' % i, 'volScalarField', z, 'uniform 0', 'type uniformFixedValue; uniformValue %s; value uniform 0;' % f,
          'type zeroGradient;', 'type zeroGradient;')
field('m1', 'volScalarField', z, 'uniform 0', 'type fixedValue; value uniform 1;',
      'type mappedField; sampleMode nearestCell; offset (-0.01 0 0); sampleRegion region0; samplePatch none; '
      'field m1; setAverage 0; average 0; interpolationScheme cell; value uniform 0;', 'type zeroGradient;')
# A point uniformFixedValue on a patch with no points on processor1: a
# library type from v2206 (meshTools), generic before.
# uniformFixedValue with a constant uniformValue on a patch without faces on
# processor0, reconstructed: read as Zero before v2112, as given from v2112.
field('h1', 'volScalarField', z, 'uniform 0', 'type fixedValue; value uniform 1;',
      'type uniformFixedValue; uniformValue constant 4; value uniform 4;', 'type zeroGradient;')
field('pf1', 'pointScalarField', z, 'uniform 0', 'type uniformFixedValue; uniformValue constant 2; value uniform 0;',
      'type zeroGradient;', 'type zeroGradient;')
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/log.blockMesh"; echo "blockMesh failed"; exit 1; }
}

if [ -n "${MAKE_REFERENCE:-}" ]; then
    c="$WORK/ref$MAKE_REFERENCE"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && decomposePar > log.decomposePar 2>&1) || { tail -n 20 "$c/log.decomposePar"; echo "OpenFOAM failed"; exit 1; }
    grep -q "Version: *v\?$MAKE_REFERENCE" "$c/log.decomposePar" || { echo "not OpenFOAM v$MAKE_REFERENCE"; exit 1; }
    mkdir -p "$DATA"
    (cd "$c" && tar --sort=name --owner=0 --group=0 --numeric-owner --mtime='2026-01-01' -cf - processor0/0 processor1/0) |
        gzip -9 -n > "$DATA/$MAKE_REFERENCE.tar.gz"
    rm -rf "$c/0"
    (cd "$c" && reconstructPar -withZero -fields '(h1)' > log.reconstructPar 2>&1) ||
        { tail -n 20 "$c/log.reconstructPar"; echo "OpenFOAM reconstructPar failed"; exit 1; }
    gzip -9 -n -c "$c/0/h1" > "$DATA/$MAKE_REFERENCE.reconstructed.h1.gz"
    echo "stored $DATA/$MAKE_REFERENCE.tar.gz and $DATA/$MAKE_REFERENCE.reconstructed.h1.gz"
    exit 0
fi

# compare <case> <reference .tar.gz>: every processor field file, token by token
compare() {
    python3 - "$1" "$2" <<'PY'
import io, os, re, sys, tarfile
case, ref = sys.argv[1], sys.argv[2]
def toks(s):
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    return re.sub(r'//[^\n]*', '', s).split()
bad = 0
with tarfile.open(ref) as t:
    names = sorted(m.name for m in t.getmembers() if m.isfile())
    for n in names:
        p = os.path.join(case, n)
        if not os.path.isfile(p):
            print('  missing', n); bad += 1; continue
        if toks(open(p).read()) != toks(t.extractfile(n).read().decode()):
            print('  differs', n); bad += 1
print('  %d files, %d differ' % (len(names), bad))
sys.exit(1 if bad else 0)
PY
}

fail=0
for r in 2106 2212 2306 2412; do
    c="$WORK/v$r"
    setUp "$c" "$r"
    (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
        { tail -n 20 "$c/log.decomposePar"; echo "FAIL Vela decomposePar v$r"; exit 1; }
done
for x in "2106 2106 pass" "2212 2212 pass" "2306 2306 pass" "2412 2412 pass" "2106 2212 fail" "2212 2306 fail"; do
    set -- $x
    if compare "$WORK/v$1" "$DATA/$2.tar.gz"; then
        if [ "$3" = pass ]; then echo "PASS v$1 case = OpenFOAM v$2"; else echo "FAIL must-fail control: v$1 case matched OpenFOAM v$2"; fail=1; fi
    else
        if [ "$3" = pass ]; then echo "FAIL v$1 case against OpenFOAM v$2"; fail=1; else echo "PASS must-fail control: v$1 case differs from OpenFOAM v$2"; fi
    fi
done
# reconstructPar of the decomposed case (serial 0 removed) against OpenFOAM's.
for x in "2106 2106 pass" "2212 2212 pass" "2106 2212 fail"; do
    set -- $x
    c="$WORK/r$1"
    rm -rf "$c"; cp -r "$WORK/v$1" "$c"; rm -rf "$c/0"
    (cd "$c" && "$BUILD/vela" reconstructPar -withZero -fields '(h1)' > log.reconstructPar 2>&1) ||
        { tail -n 20 "$c/log.reconstructPar"; echo "FAIL Vela reconstructPar v$1"; exit 1; }
    if python3 - "$c/0/h1" "$DATA/$2.reconstructed.h1.gz" <<'PY'
import gzip, re, sys
def toks(s):
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    return re.sub(r'//[^\n]*', '', s).split()
sys.exit(0 if toks(open(sys.argv[1]).read()) == toks(gzip.open(sys.argv[2]).read().decode()) else 1)
PY
    then
        [ "$3" = pass ] && echo "PASS reconstructPar v$1 = OpenFOAM v$2" || { echo "FAIL must-fail control: reconstructPar v$1 matched OpenFOAM v$2"; fail=1; }
    else
        [ "$3" = pass ] && { echo "FAIL reconstructPar v$1 against OpenFOAM v$2"; fail=1; } || echo "PASS must-fail control: reconstructPar v$1 differs from OpenFOAM v$2"
    fi
done
[ $fail = 0 ] && echo "== ESI release decomposePar forms validation: PASS" || { echo "== ESI release decomposePar forms validation: FAIL"; exit 1; }
