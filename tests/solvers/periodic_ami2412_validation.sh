#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the OpenFOAM v2412 cyclicPeriodicAMI forms that a case
# with a v2412 banner selects:
# - the periodic AMI is built with requireMatch false, so each image's
#   weights are the overlap areas over the face area and a face's weights
#   add up to its covered fraction (not normalised to one); the matrix
#   diagonal still takes the face's whole coefficient;
# - with a rotational periodic patch, vectors (and tensors) cross the AMI in
#   cylindrical coordinates about its axis (cyclicAMIPolyPatch::interpolate),
#   the neighbour delta too, with the segregated solve's explicit
#   correction for the rotated part.
# OpenFOAM v1912, which CI installs, has neither, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/solvers/data/periodicAmi2412 (17 digits).
#
# Case: two 72 degree annular sectors (r 0.5..1) stacked along z: the upper
# one (theta 0..72, 5 x 7 x 4 cells) and the lower one turned by 20 degrees
# (theta 20..92, 6 x 9 x 3 cells), each with a rotational cyclic pair on
# its sides, coupled by cyclicPeriodicAMI on z = 0.3 whose periodic patch is
# the lower sector's cyclic. The faceted arcs differ (7 and 9 cells), so the
# faces at the hub and the shroud are not fully covered. Swirling start
# field, inlet (0 0 -1) on top, outlet below, hub and shroud walls.
# Laminar pimpleFoam, linearUpwindV, 3 steps of 0.01 s, every linear solver
# converged to 1e-14. The mesh is made by `vela blockMesh`. U and p must
# agree within 1e-8 of their largest reference value.
# Must-fail control: the same case with a v1912 banner (normalised weights,
# Cartesian interpolation) must FAIL against the references.
#
# Releases in between: cases with a v2112 or v2212 banner have both forms
# (OpenFOAM v2112 and v2212 give the very numbers of v2412 here), and v2006
# has the first without the cylindrical interpolation; its 0.03 s result is
# stored in v2006-0.03. Control: the v2006 banner must FAIL against v2412.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference
# (MAKE_REFERENCE=v2006 with OpenFOAM v2006 sourced: that of v2006)
# (VELA=<path to vela> if the build directory is not readable there).
#
# Usage: tests/solvers/periodic_ami2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "periodic_ami2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: periodic_ami2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/periodicAmi2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
VELA=${VELA:-$BUILD/vela}
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  $1                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir version: the case with the banner of that release.
makeCase() {
    local c=$1 ver=$2
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner "$ver"; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.03; deltaT 0.01;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    } > "$c/system/controlDict"
    python3 - "$c/system/blockMeshDict" <<'PY'
import math, sys
def pt(r, a, z):
    return (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)), z)
verts = []
def block(a0, z0, z1):
    base = len(verts)
    for z in (z0, z1):
        verts.extend([pt(0.5, a0, z), pt(1.0, a0, z), pt(1.0, a0 + 72, z), pt(0.5, a0 + 72, z)])
    return base
bu = block(0, 0.3, 0.6)
bd = block(20, 0.0, 0.3)
def hexs(b):
    return " ".join(str(b + i) for i in range(8))
def arcs(b, a0):
    out = []
    for o in (0, 4):
        z = verts[b + o][2]
        out.append("arc %d %d (%r %r %r)" % ((b + o + 1, b + o + 2) + pt(1.0, a0 + 36, z)))
        out.append("arc %d %d (%r %r %r)" % ((b + o + 0, b + o + 3) + pt(0.5, a0 + 36, z)))
    return out
def face(b, idx):
    return "(" + " ".join(str(b + i) for i in idx) + ")"
rot = "transform rotational; rotationAxis (0 0 1); rotationCentre (0 0 0);"
s = "FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n"
s += "vertices (\n" + "\n".join("(%r %r %r)" % v for v in verts) + "\n);\n"
s += "blocks (\n hex (%s) (5 7 4) simpleGrading (1 1 1)\n hex (%s) (6 9 3) simpleGrading (1 1 1)\n);\n" % (hexs(bu), hexs(bd))
s += "edges (\n" + "\n".join(arcs(bu, 0) + arcs(bd, 20)) + "\n);\n"
s += """boundary (
 inlet { type patch; faces (%s); }
 outlet { type patch; faces (%s); }
 hub { type wall; faces (%s %s); }
 shroud { type wall; faces (%s %s); }
 uside1 { type cyclic; neighbourPatch uside2; %s faces (%s); }
 uside2 { type cyclic; neighbourPatch uside1; %s faces (%s); }
 dside1 { type cyclic; neighbourPatch dside2; %s faces (%s); }
 dside2 { type cyclic; neighbourPatch dside1; %s faces (%s); }
 amiu { type patch; faces (%s); }
 amid { type patch; faces (%s); }
);
""" % (face(bu, (4, 5, 6, 7)), face(bd, (0, 3, 2, 1)),
       face(bu, (0, 4, 7, 3)), face(bd, (0, 4, 7, 3)),
       face(bu, (1, 2, 6, 5)), face(bd, (1, 2, 6, 5)),
       rot, face(bu, (0, 1, 5, 4)), rot, face(bu, (3, 7, 6, 2)),
       rot, face(bd, (0, 1, 5, 4)), rot, face(bd, (3, 7, 6, 2)),
       face(bu, (0, 3, 2, 1)), face(bd, (4, 5, 6, 7)))
open(sys.argv[1], "w").write(s)
PY
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwindV grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "(p|pcorr)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pcorr)Final" { $p; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    UFinal { $U; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 1; }
relaxationFactors { equations { U 0.8; UFinal 1; } }
EOD
    } > "$c/system/fvSolution"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 0.001;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    local cyc='"(uside.*|dside.*)" { type cyclic; }'
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo "boundaryField { \"(inlet|hub|shroud)\" { type zeroGradient; } outlet { type fixedValue; value uniform 0; }"
      echo "  $cyc \"ami.*\" { type cyclicAMI; value uniform 0; } }"; } > "$c/0/p"
    (cd "$c" && "$VELA" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
    # The interface faces become the cyclicPeriodicAMI pair (blockMesh
    # writes them as patches).
    python3 - "$c/constant/polyMesh/boundary" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
for name, nbr in (("amiu", "amid"), ("amid", "amiu")):
    s = re.sub(r"(\n\s*%s\s*\{[^}]*?)type\s+patch;" % name,
               r"\1type cyclicPeriodicAMI; neighbourPatch %s; periodicPatch dside1; transform noOrdering;"
               r" matchTolerance 0.01; maxIter 4;" % nbr, s)
open(p, "w").write(s)
PY
    (cd "$c" && "$VELA" postProcess -func writeCellCentres -time 0 > log.centres 2>&1) || { cat "$c/log.centres"; exit 1; }
    # Swirling start field: (0 0 -1) plus 0.5 (z x r), varying along z.
    python3 - "$c" <<'PY'
import math, re, sys
c = sys.argv[1]
t = open(c + "/0/C").read()
m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", t)
n = int(m.group(1))
pts = re.findall(r"\(([^()]*)\)", t[m.end():])[:n]
vals = []
for p in pts:
    x, y, z = map(float, p.split())
    s = 0.5 + 0.3 * math.sin(5 * z)
    vals.append("(%.17g %.17g %.17g)" % (-s * y, s * x, -1 + 0.2 * (x * x + y * y)))
hdr = "FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n"
body = "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d\n(\n%s\n);\n" % (n, "\n".join(vals))
body += ('boundaryField { inlet { type fixedValue; value uniform (0 0 -1); } outlet { type zeroGradient; }\n'
         '  "(hub|shroud)" { type noSlip; } "(uside.*|dside.*)" { type cyclic; }\n'
         '  "ami.*" { type cyclicAMI; value uniform (0 0 -1); } }\n')
open(c + "/0/U", "w").write(hdr + body)
PY
    rm -f "$c"/0/C "$c"/0/Cx "$c"/0/Cy "$c"/0/Cz
    # The banner goes on the field files too (the dialect is read from them).
    for f in U p; do { banner "$ver"; cat "$c/0/$f"; } > "$c/0/$f.tmp" && mv "$c/0/$f.tmp" "$c/0/$f"; done
}

FIELDS_LIST="U p"
TIMES="0.01 0.02 0.03"

if [ "${MAKE_REFERENCE:-}" = v2006 ]; then
    makeCase "$WORK/ref2006" v2006
    (cd "$WORK/ref2006" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref2006/log.pimpleFoam"; exit 1; }
    mkdir -p "$REF/v2006-0.03"
    for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref2006/0.03/$f" > "$REF/v2006-0.03/$f.gz"; done
    exit 0
fi
if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" v2412
    (cd "$WORK/ref" && pimpleFoam > log.pimpleFoam 2>&1) || { tail -30 "$WORK/ref/log.pimpleFoam"; exit 1; }
    rm -rf "$REF"
    mkdir -p "$REF"
    for t in $TIMES; do
        mkdir -p "$REF/$t"
        for f in $FIELDS_LIST; do gzip -9n -c "$WORK/ref/$t/$f" > "$REF/$t/$f.gz"; done
    done
    echo "reference written to $REF"
    exit 0
fi

# run name version: Vela on the case with that banner.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$VELA" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
}

# compare name: every stored time and field within TOL.
compare() {
    local ok=0 t f
    for t in $TIMES; do
        mkdir -p "$WORK/ref/$t"
        for f in $FIELDS_LIST; do gunzip -c "$REF/$t/$f.gz" > "$WORK/ref/$t/$f"; done
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$WORK/$1/$t" "$WORK/ref/$t" "$TOL" $FIELDS_LIST || ok=1
    done
    return $ok
}

run v2412 v2412
echo "== v2412 banner (must PASS)"
compare v2412 || { echo "FAIL: periodicAmi2412"; exit 1; }
for v in v2112 v2212; do
    run "$v" "$v"
    echo "== $v banner, the forms of v2412 (must PASS)"
    compare "$v" || { echo "FAIL: periodicAmi2412, $v"; exit 1; }
done
run v2006 v2006
echo "== v2006 banner against v2006, Cartesian interpolation (must PASS)"
mkdir -p "$WORK/ref2006"
for f in $FIELDS_LIST; do gunzip -c "$REF/v2006-0.03/$f.gz" > "$WORK/ref2006/$f"; done
# shellcheck disable=SC2086
python3 "$FIELDS" "$WORK/v2006/0.03" "$WORK/ref2006" "$TOL" $FIELDS_LIST || { echo "FAIL: periodicAmi2412, v2006"; exit 1; }
echo "== v2006 banner against v2412 (must FAIL)"
if compare v2006; then
    echo "FAIL: the must-fail control (v2006 form) passed"
    exit 1
fi
run v1912 v1912
echo "== v1912 banner, normalised weights and Cartesian interpolation (must FAIL)"
if compare v1912; then
    echo "FAIL: the must-fail control (v1912 forms) passed"
    exit 1
fi
echo "PASS: periodicAmi2412 (and its must-fail controls failed as they should)"
