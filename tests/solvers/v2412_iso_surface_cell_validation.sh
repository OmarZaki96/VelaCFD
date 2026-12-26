#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The isoSurfaceCell sampled surface (surfaces function object, OpenFOAM
# v1912 and v2412 sampledIsoSurfaceCell: the cell algorithm, cut anew at
# every write from the iso field's cell values and its volPointInterpolation
# point values, cell values sampled), as the v2412 porousDamBreak tutorial
# writes its free surface. The case is the v1912 interFoam damBreak tutorial
# (copied at run time) with a v2412 banner, a fixed time step, converged
# solvers, three
# isoSurfaceCell surfaces of alpha.water (0.5, 0.01, 0.99, raw format) and,
# in the phases of transportProperties, the coefficients of viscosity models
# they do not select (porousDamBreak's CrossPowerLawCoeffs and
# BirdCarreauCoeffs, which OpenFOAM never reads). Vela runs it with -strict
# for 3 steps; the surfaces at each step are compared with what OpenFOAM
# v2412 wrote for the same case, stored gzipped in
# tests/solvers/data/v2412IsoSurfaceCell (same faces in the same order,
# every column to 1e-8 of its largest value).
# Must-fail control: the free surface at isoValue 0.52.
#
# MAKE_REFERENCE=1 rewrites the stored reference; it needs OF2412_RUN, a
# command that runs an OpenFOAM v2412 application in a case directory:
# "$OF2412_RUN <case dir> <application>".
#
# Usage: source <OpenFOAM v1912>/etc/bashrc; tests/solvers/v2412_iso_surface_cell_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_iso_surface_cell_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_iso_surface_cell_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412IsoSurfaceCell"
command -v blockMesh >/dev/null || { echo "OpenFOAM is not sourced (blockMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
if [ "${MAKE_REFERENCE:-0}" = 1 ] && [ -z "${OF2412_RUN:-}" ]; then
    echo "v2412_iso_surface_cell_validation.sh: MAKE_REFERENCE=1 needs OF2412_RUN" >&2
    exit 1
fi
TUT=""
for d in "${VELA_V1912_TUTORIALS:-}" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/interFoam/laminar/damBreak/damBreak" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
SURFACES="freeSurface alpha_001 alpha_099"
TIMES="0.001 0.002 0.003"

# dambreak <case dir> <free-surface iso value>
dambreak() {
    local c=$1 iso=$2
    rm -rf "${c:?}"
    cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak" "$c"
    rm -f "$c/system/sampling"
    cat > "$c/system/controlDict" <<EOF
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     interFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         0.003;
deltaT          0.001;
writeControl    timeStep;
writeInterval   1;
purgeWrite      0;
writeFormat     ascii;
writePrecision  15;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable no;
adjustTimeStep  no;
maxCo           1;
maxAlphaCo      1;
functions
{
    freeSurface
    {
        type            surfaces;
        libs            (sampling);
        interpolationScheme cell;
        writeControl    writeTime;
        surfaceFormat   raw;
        fields          (alpha.water p_rgh);
        surfaces
        {
            freeSurface { type isoSurfaceCell; isoField alpha.water; isoValue $iso; interpolate false; regularise false; }
            alpha_001   { type isoSurfaceCell; isoField alpha.water; isoValue 0.01; interpolate false; regularise false; }
            alpha_099   { type isoSurfaceCell; isoField alpha.water; isoValue 0.99; interpolate false; regularise true; }
        }
    }
}
EOF
    # Converged solvers, so that the comparison tests the surfaces.
    sed -i -E "s/(tolerance +)[^;]+;/\\11e-14;/g; s/(relTol +)[^;]+;/\\10;/g" "$c/system/fvSolution"
    python3 - "$c/constant/transportProperties" <<'PY'
import re, sys
p = sys.argv[1]; s = open(p).read()
extra = ("\n    CrossPowerLawCoeffs { nu0 [0 2 -1 0 0 0 0] 1e-06; nuInf [0 2 -1 0 0 0 0] 1e-06; "
         "m [0 0 1 0 0 0 0] 1; n [0 0 0 0 0 0 0] 0; }\n"
         "    BirdCarreauCoeffs { nu0 [0 2 -1 0 0 0 0] 0.0142515; nuInf [0 2 -1 0 0 0 0] 1e-06; "
         "k [0 0 1 0 0 0 0] 99.6; n [0 0 0 0 0 0 0] 0.1003; }\n")
for ph in ("water", "air"):
    s = re.sub(r"(\n%s\s*\{)" % ph, r"\1" + extra.replace("\\", "\\\\"), s, count=1)
open(p, "w").write(s)
PY
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && rm -rf 0 && cp -r "$TUT/multiphase/interFoam/laminar/damBreak/damBreak/0" 0 &&
        setFields > log.setFields 2>&1) || { echo "damBreak preparation failed in $c"; exit 1; }
}

surf() { echo "$1/postProcessing/freeSurface/$2/alpha.water_$3.raw"; }

# compare <case dir> <reference root>: prints FAIL lines
compare() {
    python3 - "$1" "$2" "$TIMES" "$SURFACES" <<'PY'
import gzip, os, sys
case, ref, times, surfs = sys.argv[1], sys.argv[2], sys.argv[3].split(), sys.argv[4].split()
def rows(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt") as f:
        return [[float(x) for x in l.split()] for l in f if l.strip() and not l.startswith("#")]
bad = 0
for t in times:
    for s in surfs:
        for fld in ("alpha.water", "p_rgh"):
            name = "%s_%s.raw" % (fld, s)
            a = os.path.join(case, "postProcessing/freeSurface", t, name)
            b = os.path.join(ref, t, name + ".gz")
            if not os.path.exists(a):
                print("FAIL %s/%s: not written" % (t, name)); bad += 1; continue
            A, B = rows(a), rows(b)
            if len(A) != len(B):
                print("FAIL %s/%s: %d faces, reference %d" % (t, name, len(A), len(B))); bad += 1; continue
            worst = 0.0
            for j in range(len(A[0]) if A else 0):
                m = max((abs(r[j]) for r in B), default=0.0) or 1.0
                worst = max(worst, max(abs(x[j] - y[j]) for x, y in zip(A, B)) / m)
            print("  %s/%s: %d faces, max rel diff %.3e" % (t, name, len(A), worst))
            if worst > 1e-8:
                print("FAIL %s/%s" % (t, name)); bad += 1
sys.exit(1 if bad else 0)
PY
}

C="$WORK/dambreak"
dambreak "$C" 0.5
if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    O="$WORK/dambreak.of"
    rm -rf "${O:?}"
    cp -r "$C" "$O"
    $OF2412_RUN "$O" interFoam > "$WORK/log.of2412" 2>&1 || { echo "OpenFOAM v2412 failed"; exit 1; }
    rm -rf "${REF:?}"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for s in $SURFACES; do
            for fld in alpha.water p_rgh; do gzip -9nc "$O/postProcessing/freeSurface/$t/${fld}_$s.raw" > "$REF/$t/${fld}_$s.raw.gz"; done
        done
    done
    echo "reference written to $REF"
fi
(cd "$C" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -20 "$C/log.vela"; echo "vela failed"; exit 1; }
echo "== isoSurfaceCell surfaces against OpenFOAM v2412"
compare "$C" "$REF" || { echo "v2412 isoSurfaceCell: FAIL"; exit 1; }

echo "== control: free surface at isoValue 0.52 (must fail)"
K="$WORK/control"
dambreak "$K" 0.52
(cd "$K" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { echo "control: vela failed"; exit 1; }
if compare "$K" "$REF" > "$WORK/control.txt"; then
    cat "$WORK/control.txt"
    echo "control: the surfaces match the reference, so the comparison is not sensitive"
    exit 1
fi
echo "  control: the free surface differs from the reference, as it should"
echo "v2412 isoSurfaceCell: matches OpenFOAM v2412"
