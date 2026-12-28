#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's dynamicMotionSolverFvMeshAMI (the
# mixerVesselAMI2D-topologyChange tutorial's mesh): at every update the
# faces of the cyclicAMI pair are split so that each face meets one face
# of the other side (createAMIFaces). The split faces take their
# original's area at the old points times the AMI weight, the cells keep
# the raw geometry of the copies, the mesh fluxes are rescaled, and U is
# interpolated to Uf before CorrectPhi. OpenFOAM v1912, which CI installs,
# has no such mesh, so the results are compared with what OpenFOAM v2412
# computed for the same case, stored in tests/solvers/data/amiTopology2412
# (17 digits).
#
# Case: a 2-D annulus (empty front and back) in two rings: the rotor
# (cellZone rotor, r 0.2..0.5, 4 blocks of 3 x 7 cells) turning at 20 rad/s
# about z, and the stator (r 0.5..1, 4 blocks of 4 x 5 cells, turned by 10
# degrees), coupled by the cyclicAMI pair AMI1/AMI2 at r = 0.5. Walls rotor
# and stator (movingWallVelocity). pimpleFoam, laminar, nu 1e-3, correctPhi,
# 2 outer correctors, 5 steps of 0.002 s, every linear solver converged to
# 1e-14. The mesh is made by `vela blockMesh`. U, p and phi must agree
# within 1e-8 of their largest reference value at every step.
# Must-fail control: the same case moved by a dynamicMotionSolverFvMesh
# (AMI interpolation, no split faces) must FAIL against the references.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/solvers/ami_topology_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "ami_topology_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ami_topology_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/amiTopology2412"
FIELDS="$HERE/compare_fields.py"
TOL=1e-8
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}

banner() {
    cat <<EOB
/*--------------------------------*- C++ -*----------------------------------*\\
| =========                 |                                                 |
| \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\\\    /   O peration     | Version:  v2412                                 |
|   \\\\  /    A nd           | Website:  www.openfoam.com                      |
|    \\\\/     M anipulation  |                                                 |
\\*---------------------------------------------------------------------------*/
EOB
}

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

# makeCase dir dynamicFvMesh: the case moved by that dynamic mesh.
makeCase() {
    local c=$1 mesh=$2
    rm -rf "$c"
    mkdir -p "$c/0" "$c/constant" "$c/system"
    { banner; header dictionary controlDict
      cat <<'EOD'
application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.01; deltaT 0.002;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOD
    } > "$c/system/controlDict"
    python3 - "$c/system/blockMeshDict" <<'PY'
import math, sys
def pt(r, a, z):
    return (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)), z)
H = 0.1
verts = []
def ring(r0, r1, a):
    # Vertices at angles a, a+90, a+180, a+270 on radii r0, r1, at z 0 and H.
    base = len(verts)
    for z in (0, H):
        for k in range(4):
            verts.extend([pt(r0, a + 90 * k, z), pt(r1, a + 90 * k, z)])
    return base
inner = ring(0.2, 0.5, 0)
outer = ring(0.5, 1.0, 10)
def v(base, k, outerRadius, top):
    return base + 8 * top + 2 * (k % 4) + outerRadius
def hexOf(base, k):
    return [v(base, k, 0, 0), v(base, k, 1, 0), v(base, k + 1, 1, 0), v(base, k + 1, 0, 0),
            v(base, k, 0, 1), v(base, k, 1, 1), v(base, k + 1, 1, 1), v(base, k + 1, 0, 1)]
blocks, edges, faces = [], [], {"rotor": [], "stator": [], "AMI1": [], "AMI2": [], "front": [], "back": []}
for base, r0, r1, a, cells, zone, wall, ami in ((inner, 0.2, 0.5, 0, "(3 7 1)", "rotor ", "rotor", "AMI1"),
                                                 (outer, 0.5, 1.0, 10, "(4 5 1)", "", "AMI2", "stator")):
    for k in range(4):
        h = hexOf(base, k)
        blocks.append("hex (%s) %s%s simpleGrading (1 1 1)" % (" ".join(map(str, h)), zone, cells))
        am = a + 90 * k + 45
        for top, z in ((0, 0), (1, H)):
            edges.append("arc %d %d (%r %r %r)" % ((v(base, k, 0, top), v(base, k + 1, 0, top)) + pt(r0, am, z)))
            edges.append("arc %d %d (%r %r %r)" % ((v(base, k, 1, top), v(base, k + 1, 1, top)) + pt(r1, am, z)))
        f = lambda idx: "(" + " ".join(str(h[i]) for i in idx) + ")"
        faces[wall].append(f((0, 4, 7, 3)))
        faces[ami].append(f((1, 2, 6, 5)))
        faces["front"].append(f((4, 5, 6, 7)))
        faces["back"].append(f((0, 3, 2, 1)))
s = "FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n"
s += "vertices (\n" + "\n".join("(%r %r %r)" % p for p in verts) + "\n);\n"
s += "blocks (\n" + "\n".join(blocks) + "\n);\n"
s += "edges (\n" + "\n".join(edges) + "\n);\n"
s += "boundary (\n"
s += " rotor { type wall; faces (%s); }\n" % " ".join(faces["rotor"])
s += " stator { type wall; faces (%s); }\n" % " ".join(faces["stator"])
s += " AMI1 { type cyclicAMI; neighbourPatch AMI2; transform noOrdering; faces (%s); }\n" % " ".join(faces["AMI1"])
s += " AMI2 { type cyclicAMI; neighbourPatch AMI1; transform noOrdering; faces (%s); }\n" % " ".join(faces["AMI2"])
s += " front { type empty; faces (%s); }\n" % " ".join(faces["front"])
s += " back { type empty; faces (%s); }\n" % " ".join(faces["back"])
s += ");\n"
open(sys.argv[1], "w").write(s)
PY
    { header dictionary fvSchemes
      cat <<'EOD'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U);
             div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOD
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOD'
solvers
{
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { correctPhi yes; nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOD
    } > "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      echo "dynamicFvMesh $mesh; motionSolver solidBody; cellZone rotor;"
      echo 'solidBodyMotionFunction rotatingMotion; origin (0 0 0); axis (0 0 1); omega 20;'; } \
        > "$c/constant/dynamicMeshDict"
    { header dictionary transportProperties; echo 'transportModel Newtonian; nu 1e-03;'; } > "$c/constant/transportProperties"
    { header dictionary turbulenceProperties; echo 'simulationType laminar;'; } > "$c/constant/turbulenceProperties"
    { header volVectorField U
      echo 'dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);'
      echo 'boundaryField { "(rotor|stator)" { type movingWallVelocity; value uniform (0 0 0); }'
      echo '  "(front|back)" { type empty; } "AMI.*" { type cyclicAMI; value uniform (0 0 0); } }'; } > "$c/0/U"
    { header volScalarField p
      echo 'dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;'
      echo 'boundaryField { "(rotor|stator)" { type zeroGradient; } "(front|back)" { type empty; }'
      echo '  "AMI.*" { type cyclicAMI; value uniform 0; } }'; } > "$c/0/p"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { cat "$c/log.blockMesh"; exit 1; }
}

FIELDS_LIST="U p phi"
TIMES="0.002 0.004 0.006 0.008 0.01"

if [ -n "${MAKE_REFERENCE:-}" ]; then
    command -v pimpleFoam >/dev/null || { echo "OpenFOAM v2412 is not sourced"; exit 1; }
    makeCase "$WORK/ref" dynamicMotionSolverFvMeshAMI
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

# run name dynamicFvMesh: Vela on the case moved by that mesh.
run() {
    makeCase "$WORK/$1" "$2"
    (cd "$WORK/$1" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { tail -30 "$WORK/$1/log.vela"; exit 1; }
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

run split dynamicMotionSolverFvMeshAMI
echo "== dynamicMotionSolverFvMeshAMI (must PASS)"
compare split || { echo "FAIL: amiTopology2412"; exit 1; }
# The same decomposed (2 processors, the cut through the AMI ring): v2412
# splits each processor's faces with the AMI of the gathered pair, and a
# face's partner can be on the other processor. reconstructPar puts the
# split processor meshes together as the serial run splits them, so the
# reconstructed fields (U, p and phi, AMI faces included) compare with the
# same serial reference. Skipped where mpirun is missing.
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    makeCase "$WORK/parallel" dynamicMotionSolverFvMeshAMI
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
        'numberOfSubdomains 2;' 'method hierarchical;' 'coeffs { n (2 1 1); order xyz; }' \
        > "$WORK/parallel/system/decomposeParDict"
    (cd "$WORK/parallel" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { echo "decomposed vela failed"; tail -20 "$WORK/parallel"/log.*; exit 1; }
    echo "== dynamicMotionSolverFvMeshAMI on 2 processors, reconstructed (must PASS)"
    compare parallel || { echo "FAIL: amiTopology2412 decomposed"; exit 1; }
fi
run plain dynamicMotionSolverFvMesh
echo "== dynamicMotionSolverFvMesh, no split faces (must FAIL)"
if compare plain; then
    echo "FAIL: the must-fail control (no split faces) passed"
    exit 1
fi
echo "PASS: amiTopology2412 (and its must-fail control failed as it should)"
