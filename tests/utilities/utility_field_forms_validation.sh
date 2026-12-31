#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the field files that mesh utilities write back
# (renumberMesh here; transformPoints, subsetMesh, setFields and the others
# share the code):
#   - mixed is evaluated again on reading (mixedFvPatchField's dictionary
#     constructor, every version): f*refValue + (1 - f)*internal without a
#     refGradient, whatever the file's value (Vela kept the value);
#   - v2412 atmBoundaryLayerInlet* conditions are only constructed (their
#     profile evaluated) when the controlDict loads atmosphericModels;
#     otherwise they are generic and written as read;
#   - turbulentDFSEMInlet in its v2412 form from v2106;
#   - a generic patch field writes its entries token by token, spaced
#     ("( 1 0 0 )"), in v1912 and every ESI release;
#   - partialSlip writes its refValue (zero unless given) (w);
#   - fixedProfile is evaluated on reading (v); inletOutletTotalTemperature
#     writes psi and no inletValue (T);
#   - setFields writes every patch in that form too, with uniformFixedValue
#     keeping its read value (g) (Vela wrote patches as read);
#   - createBaffles' patchFields likewise (uniformFixedValue keeps its read
#     value), and on a baffle without faces every entry is an empty list
#     with a constant uniformValue kept from v2112 (zero before);
#   - mergeOrSplitBaffles merging them back: the emptied baffle patches'
#     entries are empty lists (Vela refused);
#   - subsetMesh maps patch fields: uniformFixedValue keeps its value;
#   - foamFormatConvert's header: arch in ascii, ahead of class, from v2106.
# Case: pitzDaily, renumberMesh -overwrite, setFields, createBaffles
# -overwrite (+ mergeOrSplitBaffles), topoSet + subsetMesh (dictionaries
# below). Against live OpenFOAM v1912 and
# stored OpenFOAM v2106/v2412 output (data/utilityFieldForms/<rel>.<f>.gz,
# <rel>.setFields.<f>.gz, <rel>.createBaffles.<f>.gz).
# Must-fail controls: Vela's field against the field as read (it must have
# been evaluated), and the v2412 k against the profile Vela writes with
# atmosphericModels loaded.
#
# Usage: utility_field_forms_validation.sh <build-dir> [work-dir]
# MAKE_REFERENCE=<rel> (under that OpenFOAM release) stores its files.
set -eo pipefail
trap 'echo "utility_field_forms_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: utility_field_forms_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/utilityFieldForms"
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d/incompressible/simpleFoam/pitzDaily; break; fi
done
[ -n "$TUT" ] || { echo "the simpleFoam pitzDaily tutorial was not found"; exit 1; }

setUp() {  # dir release [libs]
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$TUT/system" "$TUT/constant" "$1/"
    chmod -R u+w "$1"
    rm -rf "$1/constant/polyMesh"
    python3 - "$1" "$2" "${3:-}" <<'PY'
import os, re, sys
case, rel, libs = sys.argv[1], sys.argv[2], sys.argv[3]
banner = ('/*--------------------------------*- C++ -*----------------------------------*\\\n'
          '| =========                 |                                                 |\n'
          '| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |\n'
          '|  \\\\    /   O peration     | Version:  %s                                  |\n'
          '\\*---------------------------------------------------------------------------*/\n'
          % (rel if rel == '1912' else 'v' + rel))
p = case + '/system/controlDict'
s = re.sub(r'/\*.*?\*/\n', '', open(p).read(), count=1, flags=re.S)
if libs:
    s = re.sub(r'(\napplication[^\n]*\n)', r'\1libs (%s);\n' % libs, s, count=1)
open(p, 'w').write(banner + s)
os.makedirs(case + '/0')
def field(name, cls, dims, internal, inlet, outlet, walls):
    open(case + '/0/' + name, 'w').write(
        banner + 'FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n'
        '    object      %s;\n}\ndimensions %s;\ninternalField %s;\nboundaryField\n{\n'
        '    inlet { %s }\n    outlet { %s }\n    upperWall { %s }\n    lowerWall { %s }\n'
        '    frontAndBack { type empty; }\n}\n' % (cls, name, dims, internal, inlet, outlet, walls, walls))
field('f1', 'volScalarField', '[0 0 0 0 0 0 0]', 'uniform 0.5', 'type fixedValue; value uniform 1;',
      'type mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform 0.5; value uniform 1;',
      'type zeroGradient;')
field('k', 'volScalarField', '[0 2 -2 0 0 0 0]', 'uniform 0.1',
          'type atmBoundaryLayerInletK; flowDir (1 0 0); zDir (0 1 0); Uref 10; Zref 0.02; z0 uniform 0.001; '
      'zGround uniform -0.03; d uniform 0; kappa 0.41; Cmu 0.09; value uniform 0.1;',
      'type zeroGradient;', 'type zeroGradient;')
# partialSlip writes refValue (zero unless given) before valueFraction.
field('w', 'volVectorField', '[0 1 -1 0 0 0 0]', 'uniform (1 0 0)', 'type fixedValue; value uniform (1 0 0);',
      'type zeroGradient;', 'type partialSlip; valueFraction uniform 0.5;')
# fixedProfile is evaluated on reading (constant profile); inletOutletTotalTemperature
# writes psi (thermo:psi by default) and no inletValue.
field('v', 'volVectorField', '[0 1 -1 0 0 0 0]', 'uniform (1 0 0)',
      'type fixedProfile; profile constant (2 0 0); direction (0 1 0); origin 0; value uniform (0 0 0);',
      'type zeroGradient;', 'type noSlip;')
field('T', 'volScalarField', '[0 0 0 1 0 0 0]', 'uniform 300', 'type fixedValue; value uniform 300;',
      'type inletOutletTotalTemperature; gamma 1.4; T0 uniform 305; inletValue uniform 300; value uniform 300;',
      'type zeroGradient;')
field('g', 'volScalarField', '[0 0 0 0 0 0 0]', 'uniform 0.5', 'type uniformFixedValue; uniformValue constant 5; value uniform 0;',
      'type zeroGradient;', 'type zeroGradient;')
sv = ' '.join('vol%sFieldValue %s %s' % (c, n, v) for n, c, v in
              (('f1', 'Scalar', 1.5), ('w', 'Vector', '(0.1 0 0)'), ('v', 'Vector', '(0.1 0 0)'), ('T', 'Scalar', 310), ('g', 'Scalar', 1.5)))
rv = sv.replace('1.5', '2.5').replace('(0.1 0 0)', '(0.2 0.1 0)').replace('310', '320')
open(case + '/system/setFieldsDict', 'w').write(
    'FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }\n'
    'defaultFieldValues (%s);\nregions ( boxToCell { box (-30 -1 -1) (0 30 1); fieldValues (%s); } );\n' % (sv, rv))
# createBaffles: one baffle across the channel and one outside the mesh
# (no faces); their patchFields in the dictionary form.
os.makedirs(case + '/constant/triSurface', exist_ok=True)
for n, x in (('plate', 0.1), ('outside', 1.0)):
    open(case + '/constant/triSurface/%s.stl' % n, 'w').write(
        'solid %s\n' % n + ''.join('facet normal 1 0 0\n outer loop\n' + ''.join(
            '  vertex %g %g %g\n' % (x, y, z) for y, z in tri) + ' endloop\nendfacet\n' for tri in
            (((-0.03, -0.001), (0.03, -0.001), (0.03, 0.001)), ((-0.03, -0.001), (0.03, 0.001), (-0.03, 0.001))))
        + 'endsolid %s\n' % n)
pf = ('w { type partialSlip; valueFraction uniform 0.5; } '
      'v { type fixedProfile; profile constant (7 0 0); direction (0 1 0); origin 0; value uniform (1 0 0); } '
      'f1 { type mixed; refValue uniform 1; refGradient uniform 0; valueFraction uniform 0.5; value uniform 3; } '
      'g { type uniformFixedValue; uniformValue constant 5; value uniform 0; }')
open(case + '/system/createBafflesDict', 'w').write(
    'FoamFile { version 2.0; format ascii; class dictionary; object createBafflesDict; }\n'
    'internalFacesOnly true;\nbaffles\n{\n' + ''.join(
        '    %s { type searchableSurface; surface triSurfaceMesh; name %s.stl; '
        'patchPairs { type wall; patchFields { %s } } }\n' % (b, n, pf) for b, n in (('b1', 'plate'), ('b2', 'outside')))
    + '}\n')
open(case + '/system/topoSetDict', 'w').write(
    'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\n'
    'actions ( { name c0; type cellSet; action new; source boxToCell; box (-1 -1 -1) (0.15 1 1); } );\n')
if rel != '1912':
    field('U', 'volVectorField', '[0 1 -1 0 0 0 0]', 'uniform (10 0 0)',
          'type turbulentDFSEMInlet; delta 0.05; nCellPerEddy 1; U uniform (10 0 0); R uniform (1 0 0 1 0 1); '
          'L uniform 0.01; value uniform (10 0 0);', 'type zeroGradient;', 'type noSlip;')
PY
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$1/log.blockMesh"; echo "blockMesh failed"; exit 1; }
}

same() {  # a b(.gz or not): 0 when the token streams (comments left out) match
    python3 - "$1" "$2" <<'PY'
import gzip, re, sys
def read(p):
    return (gzip.open(p).read().decode() if p.endswith('.gz') else open(p).read())
def toks(s):
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    s = re.sub(r'//[^\n]*', '', s)
    return s[s.find('boundaryField'):].split()
sys.exit(0 if toks(read(sys.argv[1])) == toks(read(sys.argv[2])) else 1)
PY
}

SETF="f1 w v T g"
BAFF="f1 w v g"
if [ -n "${MAKE_REFERENCE:-}" ]; then
    c="$WORK/ref$MAKE_REFERENCE"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && renumberMesh -overwrite > log.renumberMesh 2>&1) || { tail -n 20 "$c/log.renumberMesh"; echo "OpenFOAM failed"; exit 1; }
    grep -q "Version: *v\?$MAKE_REFERENCE" "$c/log.renumberMesh" || { echo "not OpenFOAM v$MAKE_REFERENCE"; exit 1; }
    mkdir -p "$DATA"
    for f in f1 k U w v T; do gzip -9 -n -c "$c/0/$f" > "$DATA/$MAKE_REFERENCE.$f.gz"; done
    echo "stored $DATA/$MAKE_REFERENCE.{f1,k,U,w,v,T}.gz"
    c="$WORK/refS$MAKE_REFERENCE"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && setFields > log.setFields 2>&1) || { tail -n 20 "$c/log.setFields"; echo "OpenFOAM setFields failed"; exit 1; }
    for f in $SETF; do gzip -9 -n -c "$c/0/$f" > "$DATA/$MAKE_REFERENCE.setFields.$f.gz"; done
    echo "stored $DATA/$MAKE_REFERENCE.setFields.*.gz"
    c="$WORK/refB$MAKE_REFERENCE"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && createBaffles -overwrite > log.createBaffles 2>&1) || { tail -n 20 "$c/log.createBaffles"; echo "OpenFOAM createBaffles failed"; exit 1; }
    for f in $BAFF; do gzip -9 -n -c "$c/0/$f" > "$DATA/$MAKE_REFERENCE.createBaffles.$f.gz"; done
    echo "stored $DATA/$MAKE_REFERENCE.createBaffles.*.gz"
    (cd "$c" && mergeOrSplitBaffles -overwrite > log.mergeOrSplitBaffles 2>&1) ||
        { tail -n 20 "$c/log.mergeOrSplitBaffles"; echo "OpenFOAM mergeOrSplitBaffles failed"; exit 1; }
    for f in $BAFF; do gzip -9 -n -c "$c/0/$f" > "$DATA/$MAKE_REFERENCE.mergeBaffles.$f.gz"; done
    echo "stored $DATA/$MAKE_REFERENCE.mergeBaffles.*.gz"
    c="$WORK/refM$MAKE_REFERENCE"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && topoSet > log.topoSet 2>&1 && subsetMesh c0 -overwrite > log.subsetMesh 2>&1) ||
        { tail -n 20 "$c/log.subsetMesh"; echo "OpenFOAM subsetMesh failed"; exit 1; }
    for f in $SETF; do gzip -9 -n -c "$c/0/$f" > "$DATA/$MAKE_REFERENCE.subsetMesh.$f.gz"; done
    echo "stored $DATA/$MAKE_REFERENCE.subsetMesh.*.gz"
    c="$WORK/refF$MAKE_REFERENCE"
    setUp "$c" "$MAKE_REFERENCE"
    (cd "$c" && foamFormatConvert > log.foamFormatConvert 2>&1) ||
        { tail -n 20 "$c/log.foamFormatConvert"; echo "OpenFOAM foamFormatConvert failed"; exit 1; }
    sed -n '/^FoamFile/,/^}/p' "$c/0/T" | gzip -9 -n > "$DATA/$MAKE_REFERENCE.foamFormatConvert.header.gz"
    echo "stored $DATA/$MAKE_REFERENCE.foamFormatConvert.header.gz"
    exit 0
fi

fail=0
check() {  # message status(0 = same) want(pass|fail)
    if [ "$2" = 0 ]; then
        [ "$3" = pass ] && echo "PASS $1" || { echo "FAIL must-fail control: $1"; fail=1; }
    else
        [ "$3" = pass ] && { echo "FAIL $1"; fail=1; } || echo "PASS must-fail control: $1"
    fi
}

# setFields: live v1912, stored v2106/v2412; control: the fields as read.
if command -v setFields > /dev/null 2>&1; then
    setUp "$WORK/sof1912" 1912
    cp -r "$WORK/sof1912" "$WORK/sve1912"
    (cd "$WORK/sof1912" && setFields > log.setFields 2>&1) ||
        { tail -n 20 "$WORK/sof1912/log.setFields"; echo "FAIL OpenFOAM v1912 setFields"; exit 1; }
    (cd "$WORK/sve1912" && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { tail -n 20 "$WORK/sve1912/log.setFields"; echo "FAIL Vela setFields v1912"; exit 1; }
    for f in $SETF; do
        s=0; same "$WORK/sve1912/0/$f" "$WORK/sof1912/0/$f" || s=$?
        check "v1912 setFields $f = OpenFOAM v1912" "$s" pass
    done
else
    echo "FAIL OpenFOAM v1912 (setFields) not found"; exit 1
fi
for r in 2106 2412; do
    setUp "$WORK/sve$r" $r
    (cd "$WORK/sve$r" && "$BUILD/vela" setFields > log.setFields 2>&1) ||
        { tail -n 20 "$WORK/sve$r/log.setFields"; echo "FAIL Vela setFields v$r"; fail=1; continue; }
    for f in $SETF; do
        s=0; same "$WORK/sve$r/0/$f" "$DATA/$r.setFields.$f.gz" || s=$?
        check "v$r setFields $f = OpenFOAM v$r" "$s" pass
    done
done
setUp "$WORK/sin2412" 2412
s=0; same "$WORK/sin2412/0/w" "$DATA/2412.setFields.w.gz" || s=$?
check "v2412 setFields w differs from the field as read" "$s" fail
# createBaffles: live v1912, stored v2106/v2412.
if command -v createBaffles > /dev/null 2>&1; then
    setUp "$WORK/bof1912" 1912
    cp -r "$WORK/bof1912" "$WORK/bve1912"
    (cd "$WORK/bof1912" && createBaffles -overwrite > log.createBaffles 2>&1) ||
        { tail -n 20 "$WORK/bof1912/log.createBaffles"; echo "FAIL OpenFOAM v1912 createBaffles"; exit 1; }
    (cd "$WORK/bve1912" && "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1) ||
        { tail -n 20 "$WORK/bve1912/log.createBaffles"; echo "FAIL Vela createBaffles v1912"; exit 1; }
    for f in $BAFF; do
        s=0; same "$WORK/bve1912/0/$f" "$WORK/bof1912/0/$f" || s=$?
        check "v1912 createBaffles $f = OpenFOAM v1912" "$s" pass
    done
    # mergeOrSplitBaffles on OpenFOAM's baffles: the merged-away patches'
    # entries become empty lists.
    cp -r "$WORK/bof1912" "$WORK/mof1912"
    cp -r "$WORK/bof1912" "$WORK/mve1912"
    (cd "$WORK/mof1912" && mergeOrSplitBaffles -overwrite > log.mergeOrSplitBaffles 2>&1) ||
        { tail -n 20 "$WORK/mof1912/log.mergeOrSplitBaffles"; echo "FAIL OpenFOAM v1912 mergeOrSplitBaffles"; exit 1; }
    s=0; (cd "$WORK/mve1912" && "$BUILD/vela" mergeOrSplitBaffles -overwrite > log.mergeOrSplitBaffles 2>&1) || s=$?
    check "v1912 Vela mergeOrSplitBaffles runs" "$s" pass
    for f in $BAFF; do
        s=0; same "$WORK/mve1912/0/$f" "$WORK/mof1912/0/$f" || s=$?
        check "v1912 mergeOrSplitBaffles $f = OpenFOAM v1912" "$s" pass
    done
else
    echo "FAIL OpenFOAM v1912 (createBaffles) not found"; exit 1
fi
for r in 2106 2412; do
    setUp "$WORK/bve$r" $r
    (cd "$WORK/bve$r" && "$BUILD/vela" createBaffles -overwrite > log.createBaffles 2>&1) ||
        { tail -n 20 "$WORK/bve$r/log.createBaffles"; echo "FAIL Vela createBaffles v$r"; fail=1; continue; }
    for f in $BAFF; do
        s=0; same "$WORK/bve$r/0/$f" "$DATA/$r.createBaffles.$f.gz" || s=$?
        check "v$r createBaffles $f = OpenFOAM v$r" "$s" pass
    done
    s=0; (cd "$WORK/bve$r" && "$BUILD/vela" mergeOrSplitBaffles -overwrite > log.mergeOrSplitBaffles 2>&1) || s=$?
    check "v$r Vela mergeOrSplitBaffles runs" "$s" pass
    for f in $BAFF; do
        s=0; same "$WORK/bve$r/0/$f" "$DATA/$r.mergeBaffles.$f.gz" || s=$?
        check "v$r mergeOrSplitBaffles $f = OpenFOAM v$r" "$s" pass
    done
done
s=0; same "$DATA/2106.createBaffles.g.gz" "$DATA/2412.createBaffles.g.gz" || s=$?
check "v2106 createBaffles g (zero on the empty baffle) differs from v2412's" "$s" fail
# subsetMesh (topoSet cellSet c0): mapped patch fields keep their values
# (uniformFixedValue too).
if command -v subsetMesh > /dev/null 2>&1; then
    setUp "$WORK/uof1912" 1912
    cp -r "$WORK/uof1912" "$WORK/uve1912"
    (cd "$WORK/uof1912" && topoSet > log.topoSet 2>&1 && subsetMesh c0 -overwrite > log.subsetMesh 2>&1) ||
        { tail -n 20 "$WORK/uof1912/log.subsetMesh"; echo "FAIL OpenFOAM v1912 subsetMesh"; exit 1; }
    (cd "$WORK/uve1912" && "$BUILD/vela" topoSet > log.topoSet 2>&1 && "$BUILD/vela" subsetMesh c0 -overwrite > log.subsetMesh 2>&1) ||
        { tail -n 20 "$WORK/uve1912/log.subsetMesh"; echo "FAIL Vela subsetMesh v1912"; exit 1; }
    for f in $SETF; do
        s=0; same "$WORK/uve1912/0/$f" "$WORK/uof1912/0/$f" || s=$?
        check "v1912 subsetMesh $f = OpenFOAM v1912" "$s" pass
    done
else
    echo "FAIL OpenFOAM v1912 (subsetMesh) not found"; exit 1
fi
for r in 2106 2412; do
    setUp "$WORK/uve$r" $r
    (cd "$WORK/uve$r" && "$BUILD/vela" topoSet > log.topoSet 2>&1 && "$BUILD/vela" subsetMesh c0 -overwrite > log.subsetMesh 2>&1) ||
        { tail -n 20 "$WORK/uve$r/log.subsetMesh"; echo "FAIL Vela subsetMesh v$r"; fail=1; continue; }
    for f in $SETF; do
        s=0; same "$WORK/uve$r/0/$f" "$DATA/$r.subsetMesh.$f.gz" || s=$?
        check "v$r subsetMesh $f = OpenFOAM v$r" "$s" pass
    done
done
# foamFormatConvert: the FoamFile header as text (from v2106 arch is
# written in ascii too, ahead of class); v2012 stored, v2412 stored.
for r in 2012 2412; do
    setUp "$WORK/fve$r" $r
    (cd "$WORK/fve$r" && "$BUILD/vela" foamFormatConvert > log.foamFormatConvert 2>&1) ||
        { tail -n 20 "$WORK/fve$r/log.foamFormatConvert"; echo "FAIL Vela foamFormatConvert v$r"; fail=1; continue; }
    s=0; cmp -s <(sed -n '/^FoamFile/,/^}/p' "$WORK/fve$r/0/T") <(gzip -dc "$DATA/$r.foamFormatConvert.header.gz") || s=$?
    check "v$r foamFormatConvert header = OpenFOAM v$r" "$s" pass
done
s=0; cmp -s <(gzip -dc "$DATA/2012.foamFormatConvert.header.gz") <(gzip -dc "$DATA/2412.foamFormatConvert.header.gz") || s=$?
check "v2012 foamFormatConvert header differs from v2412's" "$s" fail
# v1912: live OpenFOAM.
if command -v renumberMesh > /dev/null 2>&1; then
    setUp "$WORK/of1912" 1912
    cp -r "$WORK/of1912" "$WORK/ve1912"
    (cd "$WORK/of1912" && renumberMesh -overwrite > log.renumberMesh 2>&1) ||
        { tail -n 20 "$WORK/of1912/log.renumberMesh"; echo "FAIL OpenFOAM v1912 renumberMesh"; exit 1; }
    (cd "$WORK/ve1912" && "$BUILD/vela" renumberMesh -overwrite > log.renumberMesh 2>&1) ||
        { tail -n 20 "$WORK/ve1912/log.renumberMesh"; echo "FAIL Vela renumberMesh v1912"; exit 1; }
    s=0; same "$WORK/ve1912/0/f1" "$WORK/of1912/0/f1" || s=$?
    check "v1912 mixed f1 = OpenFOAM v1912" "$s" pass
    s=0; same "$WORK/ve1912/0/k" "$WORK/of1912/0/k" || s=$?
    check "v1912 generic k (entries token-spaced) = OpenFOAM v1912" "$s" pass
    for f in w v T; do
        s=0; same "$WORK/ve1912/0/$f" "$WORK/of1912/0/$f" || s=$?
        check "v1912 $f = OpenFOAM v1912" "$s" pass
    done
    setUp "$WORK/in1912" 1912
    s=0; same "$WORK/ve1912/0/f1" "$WORK/in1912/0/f1" || s=$?
    check "v1912 f1 differs from the field as read" "$s" fail
else
    echo "FAIL OpenFOAM v1912 (renumberMesh) not found"; exit 1
fi

# v2106 and v2412: stored OpenFOAM output; atm without and with
# atmosphericModels.
for r in 2106 2412; do
    setUp "$WORK/ve$r" $r
    (cd "$WORK/ve$r" && "$BUILD/vela" renumberMesh -overwrite > log.renumberMesh 2>&1) ||
        { tail -n 20 "$WORK/ve$r/log.renumberMesh"; echo "FAIL Vela renumberMesh v$r"; fail=1; continue; }
    for f in f1 k U w v T; do
        s=0; same "$WORK/ve$r/0/$f" "$DATA/$r.$f.gz" || s=$?
        check "v$r $f = OpenFOAM v$r" "$s" pass
    done
done
setUp "$WORK/ve2412atm" 2412 atmosphericModels
(cd "$WORK/ve2412atm" && "$BUILD/vela" renumberMesh -overwrite > log.renumberMesh 2>&1) ||
    { tail -n 20 "$WORK/ve2412atm/log.renumberMesh"; echo "FAIL Vela renumberMesh v2412 with atmosphericModels"; exit 1; }
s=0; same "$WORK/ve2412atm/0/k" "$DATA/2412.k.gz" || s=$?
check "v2412 k with atmosphericModels (profile) differs from OpenFOAM's generic k" "$s" fail

[ $fail = 0 ] && echo "== utility field forms validation: PASS" || { echo "== utility field forms validation: FAIL"; exit 1; }
