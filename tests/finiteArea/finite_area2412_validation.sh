#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 finite-area case layout (cases with
# a v2412 banner): area fields read from and written to <time>/finite-area/,
# faSchemes/faSolution/faMeshDefinition in system/finite-area/, setFields
# on area fields (defaultFieldValues and a clipPlaneToFace region: the
# "Detected finite-area mesh" log, the area faces of the selected mesh
# faces) and the surfaceCourantNumber function object (log lines,
# surfaceCourantNumber.dat, the result field at write times).
#
# OpenFOAM v1912, which CI installs, has neither, so the results are
# compared with what OpenFOAM v2412 wrote for the same cases, stored in
# tests/finiteArea/data/finiteArea2412. The cases are v1912's
# planeTransport (surfactantFoam, 2 steps) and cylinder (liquidFilmFoam,
# 3 steps), moved into the v2412 layout, with tight solver tolerances.
# Must-fail control: planeTransport with Ds 1% larger.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored
# reference (FOAM_TUTORIALS_V1912 must name v1912's tutorials then).
#
# Usage: source <OpenFOAM v1912>/etc/bashrc; tests/finiteArea/finite_area2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "finite_area2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: finite_area2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/finiteArea2412"
COMPARE="$HERE/../solvers/compare_fields.py"
V="$BUILD/vela"
[ -x "$V" ] || { echo "missing $V"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS_V1912:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples \
    /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -f "$d/finiteArea/liquidFilmFoam/cylinder/constant/faMesh/faMeshDefinition" ]; then
        TUT=$d/finiteArea
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM v1912 tutorials not found (set FOAM_TUTORIALS_V1912)"; exit 1; }
echo "== tutorials: $TUT, work dir: $WORK"

# entry file value: sets a top-level `entry value;` line (added when missing).
setEntry() {
    if grep -q "^$1 " "$2"; then
        sed -i "s|^$1 .*|$1 $3;|" "$2"
    else
        printf '%s %s;\n' "$1" "$3" >> "$2"
    fi
}

# v1912 tutorial -> the v2412 layout, v2412 banners.
v2412Case() {  # dst tutorial
    local c=$1 f
    rm -rf "$c"
    cp -r "$TUT/$2" "$c"
    chmod -R u+w "$c"
    rm -rf "$c"/Allrun* "$c"/Allclean "$c"/log.*
    grep -rl 'Version:  v1912' "$c" | xargs sed -i 's/Version:  v1912/Version:  v2412/'
    mkdir -p "$c/system/finite-area" "$c/0/finite-area"
    mv "$c/system/faSchemes" "$c/system/faSolution" "$c/system/finite-area/"
    mv "$c/constant/faMesh/faMeshDefinition" "$c/system/finite-area/"
    rmdir "$c/constant/faMesh"
    for f in "$c"/0/*; do
        [ -f "$f" ] && grep -q 'class *area' "$f" && mv "$f" "$c/0/finite-area/"
    done
    # Entries neither version reads here (vela -strict would list them).
    sed -i '/^PISO/,/^}/d; /^SIMPLE/,/^}/d' "$c/system/finite-area/faSolution"
    sed -i '/grad(p)/d' "$c/system/finite-area/faSchemes"
    setEntry writeFormat "$c/system/controlDict" ascii
    setEntry writePrecision "$c/system/controlDict" 17
    setEntry runTimeModifiable "$c/system/controlDict" false
    sed -i '/#include "areaWrite"/d' "$c/system/controlDict"
    sed -i '/^functions/,/^}/d' "$c/system/controlDict"
}

# solver entry for one field: PBiCGStab, tolerance 1e-30, at most 200 iterations.
tightSolver() {  # case field...
    local c=$1 f
    shift
    for f in "$@"; do
        python3 - "$c/system/finite-area/faSolution" "$f" <<'PY'
import re, sys
p, f = sys.argv[1], sys.argv[2]
s = open(p).read()
i = s.index("solvers")
j = s.index("{", i)
body = "\n    %s\n    {\n        solver PBiCGStab; preconditioner DILU; tolerance 1e-30; relTol 0; maxIter 200;\n    }\n" % f
s = re.sub(r"\n    %s\n    \{.*?\n    \}\n" % re.escape(f), "\n", s, flags=re.S)
s = s[: j + 1] + body + s[j + 1 :]
open(p, "w").write(s)
PY
    done
}

prepare() {
    local c
    c="$WORK/planeTransport"
    v2412Case "$c" surfactantFoam/planeTransport
    setEntry endTime "$c/system/controlDict" 0.2
    setEntry writeInterval "$c/system/controlDict" 0.2
    tightSolver "$c" Cs

    c="$WORK/cylinder"
    v2412Case "$c" liquidFilmFoam/cylinder
    setEntry endTime "$c/system/controlDict" 0.0006
    setEntry writeControl "$c/system/controlDict" timeStep
    setEntry writeInterval "$c/system/controlDict" 3
    tightSolver "$c" Us h
    cat >> "$c/system/controlDict" <<'EOF'
functions
{
    courant
    {
        type            surfaceCourantNumber;
        libs            (regionFaModels);
        result          surfaceCourantNumberField;
        phis            phis;
        writePrecision  8;
        writeControl    writeTime;
    }
}
EOF
    cat > "$c/system/setFieldsDict" <<'EOF'
/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2412                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object setFieldsDict; }
defaultFieldValues ( areaScalarFieldValue h 0.00014 );
regions
(
    clipPlaneToFace
    {
        point (0 0 0);
        normal (1 0.2 0);
        fieldValues ( areaScalarFieldValue h 0.00015 areaVectorFieldValue Us (0.001 0 0) );
    }
);
EOF
}

# OpenFOAM v2412 (MAKE_REFERENCE) or vela: every step of the gate.
run() {  # case app...
    local c=$1
    shift
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$c" && "$@" > "log.$1" 2>&1)
    else
        (cd "$c" && "$V" "$@" -case . > "log.$1" 2>&1)
    fi
}
solve() {  # case solver
    if [ -n "${MAKE_REFERENCE:-}" ]; then
        (cd "$1" && "$2" > "log.$2" 2>&1)
    else
        (cd "$1" && "$V" -case . > "log.$2" 2>&1)
    fi
}

prepare
for c in planeTransport cylinder; do
    run "$WORK/$c" blockMesh
    run "$WORK/$c" makeFaMesh
done
run "$WORK/cylinder" setFields
solve "$WORK/planeTransport" surfactantFoam
solve "$WORK/cylinder" liquidFilmFoam

if [ -n "${MAKE_REFERENCE:-}" ]; then
    rm -rf "$REF"
    mkdir -p "$REF/planeTransport/0.2" "$REF/cylinder/0" "$REF/cylinder/0.0006"
    cp -r "$WORK/planeTransport/0.2/finite-area" "$REF/planeTransport/0.2/"
    cp -r "$WORK/cylinder/0/finite-area" "$REF/cylinder/0/"
    cp -r "$WORK/cylinder/0.0006/finite-area" "$REF/cylinder/0.0006/"
    sed -n '/^Detected/,$p' "$WORK/cylinder/log.setFields" > "$REF/cylinder/setFields.log"
    grep -E '^Surface Courant|^surfaceCourantNumber ' "$WORK/cylinder/log.liquidFilmFoam" > "$REF/cylinder/courant.log"
    cp "$WORK/cylinder/postProcessing/courant/0/surfaceCourantNumber.dat" "$REF/cylinder/"
    echo "reference written to $REF"
    exit 0
fi

fail=0
check() {  # message command...
    local m=$1
    shift
    if "$@"; then echo "PASS: $m"; else echo "FAIL: $m"; fail=1; fi
}
inArea() {  # case time field: written under finite-area/ only, with its location
    [ -f "$1/$2/finite-area/$3" ] && [ ! -e "$1/$2/$3" ] && grep -q "location *\"$2/finite-area\";" "$1/$2/finite-area/$3"
}

P="$WORK/planeTransport"
C="$WORK/cylinder"
check "planeTransport: Cs in 0.2/finite-area" inArea "$P" 0.2 Cs
check "planeTransport: Cvf and U in 0.2" test -f "$P/0.2/Cvf" -a -f "$P/0.2/U"
check "planeTransport: Cs = v2412 (1e-10)" python3 "$COMPARE" "$P/0.2/finite-area" "$REF/planeTransport/0.2/finite-area" 1e-10 Cs
check "cylinder setFields: log = v2412" diff <(sed -n '/^Detected/,$p' "$C/log.setFields") "$REF/cylinder/setFields.log"
check "cylinder setFields: h and Us = v2412 (exact)" python3 "$COMPARE" "$C/0/finite-area" "$REF/cylinder/0/finite-area" 1e-15 h Us
check "cylinder: h, Us, surfaceCourantNumberField in 0.0006/finite-area" \
    bash -c "$(declare -f inArea); inArea $C 0.0006 h && inArea $C 0.0006 Us && inArea $C 0.0006 surfaceCourantNumberField"
# (liquidFilmFoam itself agrees with OpenFOAM to about 1e-8 here.)
check "cylinder: h, Us, phis = v2412 (1e-6)" \
    python3 "$COMPARE" "$C/0.0006/finite-area" "$REF/cylinder/0.0006/finite-area" 1e-6 h Us phis
check "cylinder: surfaceCourantNumberField = v2412 (1e-6)" \
    python3 "$COMPARE" "$C/0.0006/finite-area" "$REF/cylinder/0.0006/finite-area" 1e-6 surfaceCourantNumberField
sameNumbers() {  # a b rtol: the same lines, numbers within rtol
    python3 - "$@" <<'PY'
import re, sys
a, b = (open(p).read().splitlines() for p in sys.argv[1:3])
tol = float(sys.argv[3])
num = re.compile(r"[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?")
ok = len(a) == len(b)
for x, y in zip(a, b):
    if num.sub("#", x) != num.sub("#", y):
        ok = False
    for u, v in zip(num.findall(x), num.findall(y)):
        if abs(float(u) - float(v)) > tol * max(abs(float(v)), 1e-300):
            ok = False
if not ok:
    print("\n".join(a), "\n---\n", "\n".join(b), sep="")
sys.exit(0 if ok else 1)
PY
}
grep -E '^Surface Courant|^surfaceCourantNumber ' "$C/log.liquidFilmFoam" > "$C/courant.log"
check "cylinder: Courant log lines = v2412 (1e-6)" sameNumbers "$C/courant.log" "$REF/cylinder/courant.log" 1e-6
check "cylinder: surfaceCourantNumber.dat = v2412 (1e-6)" \
    sameNumbers "$C/postProcessing/courant/0/surfaceCourantNumber.dat" "$REF/cylinder/surfaceCourantNumber.dat" 1e-6
check "cylinder: field boundary types = v2412" \
    diff <(sed -n '/^boundaryField/,$p' "$C/0.0006/finite-area/surfaceCourantNumberField") \
    <(sed -n '/^boundaryField/,$p' "$REF/cylinder/0.0006/finite-area/surfaceCourantNumberField")

# Must-fail control: Ds 1% larger.
M="$WORK/planeTransportDs"
rm -rf "$M"
cp -r "$P" "$M"
rm -rf "$M/0.2" "$M/0.1"
sed -i 's/^\(Ds .*\) \([0-9.e+-]*\);/\1 X\2;/' "$M/constant/transportProperties"
ds=$(sed -n 's/^Ds .* X\([0-9.e+-]*\);/\1/p' "$M/constant/transportProperties")
sed -i "s/ X$ds;/ $(python3 -c "print(repr(float('$ds') * 1.01))");/" "$M/constant/transportProperties"
solve "$M" surfactantFoam
if python3 "$COMPARE" "$M/0.2/finite-area" "$REF/planeTransport/0.2/finite-area" 1e-10 Cs > /dev/null 2>&1; then
    echo "FAIL: control (Ds 1% larger) matched the reference"
    fail=1
else
    echo "PASS: control (Ds 1% larger) differs from the reference"
fi

[ "$fail" = 0 ] && echo "All finite-area v2412 checks passed." || { echo "finite-area v2412 gate FAILED"; exit 1; }
