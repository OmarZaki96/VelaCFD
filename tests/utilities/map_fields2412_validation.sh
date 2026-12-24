#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM v2412's mapFields without -consistent (system/mapFieldsDict with
# empty patchMap and cuttingPatches): meshToMesh0's cell addressing and
# inverse-distance interpolation of the volume fields the target has (its
# patches as reading left them: a mixed patch re-evaluated, with v2412's
# source entry), its
# surface fields renamed .unmapped, and a Lagrangian cloud mapped parcel by
# parcel (tracked from target cell centres to the parcel positions; label,
# scalar and vector fields and field-fields copied), against the files and
# logs v2412 wrote for the same synthetic cases (stored gzipped in
# tests/utilities/data/mapFields2412; CI has no v2412). The source is a
# skewed, graded block (5x4x3) meshed by `vela blockMesh` with a cloud of 31
# parcels written here at time 0.5; the target the same domain at 9x7x4:
#   interpolate   -sourceTime latestTime (the default inverse distance)
#   nearest       -mapMethod mapNearest
# Every file of the target case (from its FoamFile line on) and the log
# from "Source:" on (case paths masked) must be identical. Must-fail
# control: a target vertex moved by 0.01 must FAIL. MAKE_REFERENCE=1 with
# v2412 sourced rewrites the reference.
#
# Usage: tests/utilities/map_fields2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "map_fields2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: map_fields2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/mapFields2412"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

MAP=("$BUILD/vela" mapFields)
[ "${MAKE_REFERENCE:-}" = 1 ] && MAP=(mapFields)

STEPS="interpolate nearest"

argsOf() {  # step -> mapFields options
    case $1 in
        interpolate) echo "../source -sourceTime latestTime" ;;
        nearest) echo "../source -sourceTime latestTime -mapMethod mapNearest" ;;
    esac
}

blockDict() {  # nx ny nz x-shift of vertex 2
    cat << EOF
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ((0 0 0) (1 0 0) ($4 1.1 0) (0 1 0) (0 0 0.6) (1 0 0.6) (1 1 0.7) (0 1 0.6));
blocks (hex (0 1 2 3 4 5 6 7) ($1 $2 $3) simpleGrading (1.4 0.8 1.2));
boundary (
 walls { type wall; faces ((0 4 7 3) (2 6 5 1) (0 1 5 4) (3 7 6 2)); }
 ends { type patch; faces ((0 3 2 1) (4 5 6 7)); }
);
EOF
}

prepare() {  # generated cases dir, out dir, x-shift of a target vertex
    local o=$2 c
    rm -rf "$o" && mkdir -p "$o"
    for c in source target; do
        mkdir -p "$o/$c/system"
        cp "$1/cyclic/system/controlDict" "$1/cyclic/system/fvSolution" "$1/cyclic/system/fvSchemes" "$o/$c/system/"
        cat >> "$o/$c/system/fvSchemes" << 'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    done
    blockDict 5 4 3 1.1 > "$o/source/system/blockMeshDict"
    blockDict 9 7 4 "$3" > "$o/target/system/blockMeshDict"
    cat > "$o/target/system/mapFieldsDict" << 'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object mapFieldsDict; }
patchMap ( );
cuttingPatches ( );
EOF
    (cd "$o/source" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && rm -f log.blockMesh)
    (cd "$o/target" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && rm -f log.blockMesh)
    python3 - "$o" << 'PYEOF'
import math, os, re, sys
o = sys.argv[1]


def body(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    text = re.sub(r"//[^\n]*", " ", text)
    return text[text.index("}", text.index("FoamFile")) + 1:]


def labels(path):
    t = body(path)
    n = int(t.split("(")[0].split()[-1])
    return [int(x) for x in t[t.index("(") + 1:t.rindex(")")].split()][:n]


def mesh(c):
    t = body(c + "/constant/polyMesh/faces")
    sizes = [int(m.group(1)) for m in re.finditer(r"(\d+)\(([\d ]+)\)", t[t.index("(") + 1:])]
    owner = labels(c + "/constant/polyMesh/owner")
    neighbour = labels(c + "/constant/polyMesh/neighbour")
    ncells = max(owner) + 1
    cf = [[] for _ in range(ncells)]
    for f, c_ in enumerate(owner):
        cf[c_].append(f)
    for f, c_ in enumerate(neighbour):
        cf[c_].append(f)
    b = open(c + "/constant/polyMesh/boundary").read()
    nb = {m.group(1): int(m.group(2)) for m in re.finditer(r"(\w+)\s*\{[^}]*nFaces\s+(\d+)", b)}
    return sizes, cf, ncells, nb


banner = open(o + "/source/system/controlDict").read()
banner = banner[:banner.index("FoamFile")]


def head(cls, loc, obj):
    return (banner + "FoamFile\n{\n    version     2.0;\n    format      ascii;\n    class       %s;\n"
            "    location    \"%s\";\n    object      %s;\n}\n\n" % (cls, loc, obj))


def vol(case, time, name, cls, dims, internal, bf):
    os.makedirs(case + "/" + time, exist_ok=True)
    with open(case + "/" + time + "/" + name, "w") as f:
        f.write(head(cls, time, name) + "dimensions %s;\ninternalField %s;\nboundaryField\n{\n%s}\n" % (dims, internal, bf))


s_sizes, s_cf, s_n, s_nb = mesh(o + "/source")
t_sizes, t_cf, t_n, t_nb = mesh(o + "/target")
sc = " ".join("%.9g" % (300 + 20 * math.sin(0.7 * i)) for i in range(s_n))
vc = " ".join("(%.9g %.9g %.9g)" % (math.cos(0.3 * i), 0.1 * (i % 5), -0.02 * i) for i in range(s_n))
vol(o + "/source", "0.5", "T", "volScalarField", "[0 0 0 1 0 0 0]", "nonuniform List<scalar> %d(%s)" % (s_n, sc),
    " walls { type fixedValue; value uniform 310; }\n ends { type zeroGradient; }\n")
vol(o + "/source", "0.5", "U", "volVectorField", "[0 1 -1 0 0 0 0]", "nonuniform List<vector> %d(%s)" % (s_n, vc),
    " walls { type noSlip; }\n ends { type fixedValue; value uniform (1 0 0); }\n")
vol(o + "/source", "0.5", "p", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0",
    " walls { type zeroGradient; }\n ends { type fixedValue; value uniform 0; }\n")
vol(o + "/target", "0", "T", "volScalarField", "[0 0 0 1 0 0 0]", "uniform 290",
    " walls { type fixedValue; value uniform 290; }\n ends { type inletOutlet; inletValue uniform 280; value uniform 285; }\n")
vol(o + "/target", "0", "U", "volVectorField", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
    " walls { type noSlip; }\n ends { type fixedValue; value uniform (2 0 0); }\n")
kc = " ".join("%.9g" % (0.01 * (i % 9) + 0.002 * i) for i in range(s_n))
vol(o + "/source", "0.5", "k", "volScalarField", "[0 2 -2 0 0 0 0]", "nonuniform List<scalar> %d(%s)" % (s_n, kc),
    " walls { type calculated; value uniform 0.3; }\n ends { type zeroGradient; }\n")
vol(o + "/target", "0", "k", "volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0.7",
    " walls { type calculated; value uniform 0.2; }\n ends { type mixed; refValue uniform 0.1; "
    "refGradient uniform 0; valueFraction uniform 0.25; value uniform 0.9; }\n")
with open(o + "/target/0/phi", "w") as f:
    f.write(head("surfaceScalarField", "0", "phi") + "dimensions [0 3 -1 0 0 0 0];\ninternalField uniform 0;\n"
            "boundaryField\n{\n walls { type calculated; value uniform 0; }\n ends { type calculated; value uniform 0; }\n}\n")
# The cloud: parcels in every fourth source cell (two in some), out of cell
# order, inside a tet of the cell.
parts = []
for c in range(0, s_n, 2):
    for j in range(1 + (c % 3 == 0)):
        fs = sorted(s_cf[c])
        f = fs[(c + j) % len(fs)]
        pt = 1 + (c + j) % (s_sizes[f] - 2)
        a = 0.15 + 0.01 * (c % 7)
        b = 0.2 + 0.03 * j
        cc = 0.25 - 0.004 * (c % 5)
        parts.append(((a, b, cc, 1 - a - b - cc), c, f, pt))
parts = parts[1::2] + parts[0::2]
n = len(parts)
d = o + "/source/0.5/lagrangian/cloud1"
os.makedirs(d, exist_ok=True)


def write(name, cls, items):
    with open(os.path.join(d, name), "w") as f:
        f.write(head(cls, "0.5/lagrangian/cloud1", name) + "%d\n(\n%s\n)\n" % (len(items), "\n".join(items)))


write("coordinates", "Cloud<passiveParticle>",
      ["(%.15g %.15g %.15g %.15g) %d %d %d" % (y + (c, f, pt)) for y, c, f, pt in parts])
write("origId", "labelField", [str(i) for i in range(n)])
write("typeId", "labelField", ["1" for _ in range(n)])
write("d", "scalarField", ["%.12g" % (1e-4 * (1 + 0.37 * i)) for i in range(n)])
write("U", "vectorField", ["(%.9g %.9g 0)" % (0.5 + 0.01 * i, -0.25 * (i % 3)) for i in range(n)])
write("acc", "labelFieldField", ["%d(%s)" % (i % 4, " ".join(["0"] * (i % 4))) if i % 7 else
                                 "12(%s)" % " ".join(str(k) for k in range(12)) for i in range(n)])
write("rec", "vectorFieldField", ["%d(%s)" % (i % 3, " ".join("(%.6g %.6g %.6g)" % (i * 1e-3, -k * 0.5, k)
                                                              for k in range(i % 3))) for i in range(n)])
PYEOF
}

logBody() {  # log, work dir -> the log from "Source:" on, the paths masked
    sed -n '/^Source:/,$p' "$1" | sed "s|$2|ROOT|g"
}

run() {  # generated cases dir, out dir, x-shift of a target vertex
    local g=$1 o=$2 s
    mkdir -p "$o"
    for s in $STEPS; do
        prepare "$g" "$o/$s.cases" "$3"
        # shellcheck disable=SC2046
        (cd "$o/$s.cases/target" && "${MAP[@]}" $(argsOf "$s") > log.mapFields 2>&1) || return 1
        python3 "$HERE/case_bundle.py" "$o/$s.cases/target" "$o/$s" .
        logBody "$o/$s.cases/target/log.mapFields" "$o/$s.cases" > "$o/$s.log"
    done
}

rm -rf "$WORK/cases"
python3 "$HERE/make_decompose_par2412_cases.py" "$WORK/cases" > /dev/null

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v mapFields > /dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    run "$WORK/cases" "$WORK/out" 1.1
    rm -rf "${REF:?}" && mkdir -p "$REF"
    for s in $STEPS; do
        gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"
        gzip -9n -c "$WORK/out/$s.log" > "$REF/$s.log.gz"
    done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s x
    for s in $STEPS; do
        for x in "$s" "$s.log"; do
            if [ -f "$1/$x" ] && cmp -s <(gunzip -c "$REF/$x.gz") "$1/$x"; then
                echo "  $x identical"
            else
                echo "  $x differs from v2412's"; r=1
            fi
        done
    done
    return $r
}

fail=0
run "$WORK/cases" "$WORK/out" 1.1 || { echo "vela failed"; tail -n 5 "$WORK"/out/*.cases/target/log.mapFields; exit 1; }
if compare "$WORK/out"; then echo "PASS cases"; else echo "FAIL cases"; fail=1; fi

echo "== must-fail control (a target vertex moved by 0.01)"
run "$WORK/cases" "$WORK/out-control" 1.11 > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the moved vertex"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== mapFields2412 validation: PASS"; else echo "== mapFields2412 validation: FAIL"; exit 1; fi
