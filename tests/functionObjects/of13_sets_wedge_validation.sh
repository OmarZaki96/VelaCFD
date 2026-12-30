#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's cellPoint sets of a vector field next to
# wedge patches: volPointInterpolation's wedgePointPatchField sets the
# points of each wedge to (I - nHat nHat) & v, with nHat the point normal of
# the patch's first point, wedge after wedge in patch order; the points on
# the axis keep what both projections leave (pointConstraints applies no
# corner constraint on wedge or empty patches).
# The case is a swirling laminar pipe on a 2.5-degree wedge (12x7 cells, the
# radial cells graded towards the axis) after three OpenFOAM 13 steps; its
# U and p are stored, and both codes sample them with -postProcess on two
# lines: across the radius in the centre plane (to the axis) and close to
# the front wedge. OpenFOAM v1912, which CI installs, is not OpenFOAM 13, so
# OpenFOAM 13's sets output is stored (ref/).
# Checks: both lines within 1e-13 of OpenFOAM's largest value.
# Must-fail control: the wedges as plain patches (no projection).
# Determinism: a second run writes identical bytes.
#
# Usage: tests/functionObjects/of13_sets_wedge_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_sets_wedge_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_sets_wedge_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/of13SetsWedge"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
T=0.03

writeCase() {  # dir
    local c=$1
    rm -rf "${c:?}"; mkdir -p "$c/system" "$c/constant" "$c/$T"
    cat > "$c/system/blockMeshDict" <<'EOF'
FoamFile { format ascii; class dictionary; object blockMeshDict; }
convertToMeters 1;
vertices ( (0 0 0) (1 0 0) (1 0.0998096 -0.0043578) (0 0.0998096 -0.0043578) (1 0.0998096 0.0043578) (0 0.0998096 0.0043578) );
blocks ( hex (0 1 2 3 0 1 4 5) (12 7 1) simpleGrading (1 0.5 1) );
boundary
(
    front { type wedge; faces ((0 1 4 5)); }
    back { type wedge; faces ((0 3 2 1)); }
    inlet { type patch; faces ((0 0 3 5)); }
    outlet { type patch; faces ((1 4 2 1)); }
    wall { type wall; faces ((3 5 4 2)); }
    axis { type empty; faces ((0 1 1 0)); }
);
EOF
    cat > "$c/system/controlDict" <<'EOF'
FoamFile { format ascii; class dictionary; object controlDict; }
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.01;
writeControl timeStep; writeInterval 3; writeFormat ascii; writePrecision 17; timePrecision 6;
functions
{
    lines
    {
        type sets;
        libs ("libsampling.so");
        writeControl writeTime;
        interpolationScheme cellPoint;
        setFormat raw;
        fields (U p);
        sets
        (
            radial { type lineUniform; start (0.43 0 0); end (0.43 0.0997 0); nPoints 23; axis distance; }
            nearFront { type lineUniform; start (0.71 0.001 0.00004); end (0.21 0.0995 0.0043); nPoints 19; axis xyz; }
        );
    }
}
EOF
    cat > "$c/system/fvSchemes" <<'EOF'
FoamFile { format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<'EOF'
FoamFile { format ascii; class dictionary; object fvSolution; }
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }
    pFinal { $p; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { nCorrectors 2; nNonOrthogonalCorrectors 0; }
EOF
    cat > "$c/constant/physicalProperties" <<'EOF'
FoamFile { format ascii; class dictionary; object physicalProperties; }
viscosityModel constant; nu [0 2 -1 0 0 0 0] 0.001;
EOF
    cat > "$c/constant/momentumTransport" <<'EOF'
FoamFile { format ascii; class dictionary; object momentumTransport; }
simulationType laminar;
EOF
    (cd "$c" && "$VELA" blockMesh > log.blockMesh 2>&1) || { tail -5 "$c/log.blockMesh"; exit 1; }
    gunzip -c "$DATA/U.gz" > "$c/$T/U"
    gunzip -c "$DATA/p.gz" > "$c/$T/p"
}

run() {
    (cd "$1" && "$VELA" -postProcess -time $T -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; return 1; }
}

# compare dir: both lines within 1e-13 of the reference's largest value
compare() {
    local f ok=0
    for f in radial nearFront; do
        python3 - "$DATA/ref/$f.xy.gz" "$1/postProcessing/lines/$T/$f.xy" <<'PYEOF' || ok=1
import gzip, sys
ref = [l.split() for l in gzip.open(sys.argv[1], "rt") if not l.startswith("#")]
got = [l.split() for l in open(sys.argv[2]) if not l.startswith("#")]
if len(ref) != len(got) or any(len(a) != len(b) for a, b in zip(ref, got)):
    print("  %s: %d rows, OpenFOAM %d" % (sys.argv[2], len(got), len(ref))); sys.exit(1)
scale = max(abs(float(x)) for r in ref for x in r)
d = max(abs(float(x) - float(y)) for a, b in zip(ref, got) for x, y in zip(a, b))
print("  %s: max difference %.3g of %.3g" % (sys.argv[2].split("/")[-1], d, scale))
sys.exit(0 if d <= 1e-13 * scale else 1)
PYEOF
    done
    return $ok
}

fail=0
c="$WORK/case"
writeCase "$c"
run "$c"
if compare "$c"; then echo "PASS wedge sets"; else echo "FAIL wedge sets"; fail=1; fi

c2="$WORK/again"
writeCase "$c2"
run "$c2"
for f in radial nearFront; do
    cmp -s "$c/postProcessing/lines/$T/$f.xy" "$c2/postProcessing/lines/$T/$f.xy" || { echo "FAIL determinism ($f)"; fail=1; }
done

c3="$WORK/control"
writeCase "$c3"
sed -i -e 's/type *wedge;/type patch;/' -e '/inGroups.*(wedge)/d' "$c3/constant/polyMesh/boundary"
sed -i 's/type *wedge;/type zeroGradient;/' "$c3/$T/U" "$c3/$T/p"
grep -q wedge "$c3/constant/polyMesh/boundary" "$c3/$T/U" && { echo "control edit failed"; exit 1; }
run "$c3"
if compare "$c3" > /dev/null; then echo "must-fail control PASSED: the comparison cannot see the wedges"; fail=1
else echo "PASS must-fail control (wedges as plain patches)"; fi

if [ $fail = 0 ]; then echo "== OpenFOAM 13 wedge sets validation: PASS"; else echo "== OpenFOAM 13 wedge sets validation: FAIL"; exit 1; fi
