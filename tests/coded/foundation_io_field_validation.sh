#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of IOFields written by an OpenFOAM 13 coded function
# object (as mesh/refineMesh/sector makes its fieldBased directions):
# `foamPostProcess -func ioFields` runs system/ioFields, whose codeWrite
# writes vectorIOField er (the unit radial direction of the cell centres,
# made with tensor::I), vectorIOField ez (all equal: OpenFOAM's N{value}
# form), scalarIOField r and scalarIOField held (a vol field times the cell
# volumes, neg(|C| - 2)*|C|*V), each as <time>/<name>.
#
# Case: a 3x2x2 box of 12 cells off the axis. The three files from their
# FoamFile line on must equal the stored OpenFOAM 13 ones. Must-fail
# control: the radius scaled by 1 + 1e-6 must differ.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/coded/foundation_io_field_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "foundation_io_field_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_io_field_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationIOField"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {  # <class> <object>
    printf 'FoamFile\n{\n    format      ascii;\n    class       %s;\n    object      %s;\n}\n\n' "$1" "$2"
}

makeCase() {  # <dir> <radius scale>
    local d=$1
    rm -rf "${d:?}"
    mkdir -p "$d/system" "$d/constant" "$d/0"
    { header dictionary controlDict; cat <<'X'
application     foamRun;
solver          incompressibleFluid;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
writeFormat     ascii;
writePrecision  8;
timeFormat      general;
timePrecision   6;
X
    } > "$d/system/controlDict"
    { header dictionary blockMeshDict; cat <<'X'
vertices ((0.5 0.2 -1) (2 0.3 -1) (2.1 1.7 -1) (0.4 1.5 -1) (0.5 0.2 1.2) (2 0.3 1.2) (2.1 1.7 1.2) (0.4 1.5 1.2));
blocks (hex (0 1 2 3 4 5 6 7) (3 2 2) simpleGrading (1.3 0.8 1));
boundary
(
    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
X
    } > "$d/system/blockMeshDict"
    header dictionary fvSchemes > "$d/system/fvSchemes"
    header dictionary fvSolution > "$d/system/fvSolution"
    { header dictionary ioFields; cat <<X
type            coded;
libs            ("libutilityFunctionObjects.so");
name            ioFields;

codeInclude
#{
    #include "volFields.H"
    #include "scalarIOField.H"
#};

codeWrite
#{
    const tensor P(1, 0, 0, 0, 1, 0, 0, 0, 0);
    const vectorField c(mesh().C().primitiveField());
    const vectorField rv(P & c);
    const vectorField axial((tensor::I - P) & c);
    const scalarField r($2*mag(rv));

    vectorIOField(IOobject("er", mesh().time().name(), mesh()), rv/mag(rv)).write();
    vectorIOField
    (
        IOobject("ez", mesh().time().name(), mesh()),
        axial/mag(axial) - axial/mag(axial) + vector(0, 0, 1)
    ).write();
    scalarIOField(IOobject("r", mesh().time().name(), mesh()), r).write();
    // A vol field times the cell volumes (scalarField), as the
    // aeratedStirredTankMRF gasHoldup function does.
    const volScalarField magC(mag(mesh().C())/dimensionedScalar(dimLength, 1));
    scalarIOField
    (
        IOobject("held", mesh().time().name(), mesh()),
        neg(magC - $2*2.0)*magC*mesh().V()
    ).write();
#};
X
    } > "$d/system/ioFields"
}

FILES="er ez r held"
body() { sed -n '/^FoamFile/,$p' "$1"; }
run() {  # <dir> <vela|openfoam>
    if [ "$2" = openfoam ]; then
        (cd "$1" && blockMesh > log.blockMesh 2>&1 && foamPostProcess -func ioFields > log.post 2>&1)
    else
        (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
            "$BUILD/vela" foamPostProcess -func ioFields > log.post 2>&1)
    fi
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v foamPostProcess >/dev/null || { echo "OpenFOAM 13 is not sourced"; exit 1; }
    makeCase "$WORK/ref" 1
    run "$WORK/ref" openfoam || { tail -20 "$WORK/ref/log.post"; exit 1; }
    rm -rf "${REF:?}"
    mkdir -p "$REF"
    for f in $FILES; do body "$WORK/ref/0/$f" | gzip -9n > "$REF/$f.gz"; done
    echo "reference written to $REF"
    exit 0
fi

compare() {  # <dir> -> 0 when every file matches
    local r=0 f
    for f in $FILES; do
        if [ ! -f "$1/0/$f" ]; then
            echo "  0/$f missing"; r=1
        elif ! cmp -s <(gunzip -c "$REF/$f.gz") <(body "$1/0/$f"); then
            echo "  0/$f differs"; r=1
        fi
    done
    return $r
}

fail=0
makeCase "$WORK/case" 1
if run "$WORK/case" vela && compare "$WORK/case"; then
    echo "PASS IOFields er, ez, r, held"
else
    echo "FAIL IOFields"; tail -20 "$WORK/case/log.post" || true; fail=1
fi

makeCase "$WORK/control" 1.000001
if run "$WORK/control" vela && compare "$WORK/control" > /dev/null; then
    echo "control (radius scaled by 1 + 1e-6) unexpectedly PASSED"; fail=1
else
    echo "control (radius scaled by 1 + 1e-6) FAILED as expected"
fi

if [ $fail = 0 ]; then echo "== foundation IOField validation: PASS"; else echo "== foundation IOField validation: FAIL"; exit 1; fi
