#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's non-conformal couples (static mesh)
# against stored OpenFOAM 13 results (OpenFOAM v1912, which CI installs, has
# none): `createNonConformalCouples` adds zero-face nonConformalCyclic and
# nonConformalError patches on two original patches, and the solver stitches
# them: the original faces are intersected (projected along the point
# normals), each overlap becomes a coupled face with its own area and centre,
# and the original faces keep the uncovered rest (with the edge and error
# corrections that close every cell).
# Two blocks that do not match at the interface: A (4 x 5 x 3 cells) whose
# interface is slanted (x = 1 to 1.02), and B (5 x 7 x 4, graded) larger than
# A, so part of B's interface is uncovered (a no-slip wall there). Laminar
# incompressibleFluid, steady, 20 SIMPLE iterations: U, p and phi, including
# phi on the coupled faces (written in OpenFOAM 13's stitched face order).
# Must-fail control: A's interface at x = 1.0205 instead of 1.02.
# Second case (fan): the same mesh with the original patches as walls,
# transient (PIMPLE, Euler, 10 steps) with kEpsilon and wall functions, and a
# fanPressureJump on the coupled faces. The partly covered wall cells are
# constrained in part (OpenFOAM 13's wall-cell fractions). U, p, phi, k,
# epsilon and nut. Must-fail control: fan curve 0.5 -> 0.505.
# Third case (rotor): a moving mesh. A 2-D annulus whose inner ring (r 0.5
# to 1, 6 cells per quarter turn) rotates (solidBody, 1 rad/s) inside an
# outer ring (r 1 to 1.5, 8 cells per quarter turn); the couple is stitched
# again at every step, the face fields are mapped across the new stitch and
# the nonConformalError faces carry the mesh-flux mismatch of the faceted
# interface (with the original patches' movingWallSlipVelocity). Laminar,
# PIMPLE, Euler, 10 steps: U, p, phi, Uf and meshPhi, and phi on the
# coupled faces (nearly no flux relative to the moving faces: compared
# against the largest |phi|, 1e-2). Must-fail control: omega 1 -> 1.001.
# Fourth case (sector): couples with transforms. A quarter of the annulus,
# periodic (rotational cyclics), with the outer ring's quarter turned 30
# degrees from the inner one's, so that the inner ring meets the outer ring
# directly and through the 90 and -90 degree rotated couples (OpenFOAM 13
# moves the neighbour patch by the transform before the intersection; the
# edge parts, point normals and original-face counts at the original
# patches' edges are synced across the cyclics). The inner ring rotates as
# in the rotor case. Must-fail control: omega 1 -> 1.001.
# Fifth case (meshPhi): the rotor case with the rotor's outer arcs bowed in
# (middle radius 0.97, so its interface faces sweep volume as they turn) and
# PIMPLE `correctMeshPhi yes`
# (OpenFOAM 13 makes the mesh flux of the cells next to the couple conserve
# their volumes: the owner side takes the neighbour side's flux, a Laplace
# solve for MeshPhi on the cells at the couple, loose as in the tutorials
# (smoothSolver, symGaussSeidel, tolerance 1e-2), then the rest of the
# volume error swept back to the couple). Must-fail control: correctMeshPhi
# no.
# Sixth case (slide): the fan case's mesh, walls and kEpsilon (no fan) with
# block A sliding along the interface (solidBody linearMotion, 0.25 m/s),
# so the covered parts of the wall original patches change every step:
# OpenFOAM 13 recomputes the wall-cell fractions after each move, and its
# wall distances (the turbulence model's and the wall functions') use the
# moved points and reach the walls across the stitched faces. U, p, phi, k,
# epsilon, nut, Uf and meshPhi. Must-fail control: velocity 0.25 -> 0.2525.
#
# Seventh case (fluid): the rotor case with the compressible fluid solver
# (perfect gas at 1e5 Pa, a heated rotor wall): OpenFOAM 13's pressure
# corrector on the moving mesh and rhoUf mapped across each new stitch.
# U, p, T, rho, phi, rhoUf and meshPhi. Must-fail control: omega 1 -> 1.001.
#
# Eighth case (vof): the rotor case with incompressibleVoF (water below
# y = -0.2), OpenFOAM 13's interface sub-cycles from the interface Courant
# number before the move. U, p_rgh, alpha.water, phi, Uf and meshPhi.
# Must-fail control: omega 2 -> 2.002.
#
# Ninth case (sst): the slide case with kOmegaSST and the yPlus function
# object. OpenFOAM 13's model wall distance leaves out the wall faces the
# couples cover to below minFaceFraction of their area; yPlus takes the
# near-wall distance of the wall functions. U, p, phi, k, omega, nut and
# yPlus (cells and walls). Must-fail control: minFaceFraction 0.1 -> -1.
#
# Tenth case (cloud): particles crossing the rotating couple (the
# mixerVesselHorizontal2DParticles tutorial's set-up: the functions solver
# with an incompressibleFluid sub-solver and a clouds fvModel, here a plain
# `cloud`). 48 particles start on rings in the rotor and in the stator at
# (3 0.5 0) m/s; OpenFOAM 13 tracks them on the original faces: on a
# nonConformalCyclic original patch a ray along the displacement relative to
# the face's motion is cast onto the neighbour original faces at the
# particle's step fraction, and the particle goes on from the face it hits
# (else the wall rebound of the original patch applies). 10 steps: positions
# (cell, tet face and point, barycentric coordinates), U, d and age of every
# particle. Decomposed on 3 processors, a ray may hit a face of another
# processor: the particle is sent there with the hit point. Each processor's
# particles, in their order, must equal OpenFOAM 13's own decomposed run,
# and reconstructPar must join them as OpenFOAM 13's does.
# Must-fail control: U0 (3 0.5 0) -> (3 0.505 0).
#
# correctMeshPhi on 3 processors must equal OpenFOAM 13's own decomposed run
# (its MeshPhi solve stops at 1e-2, so the decomposed run differs from the
# serial one; must-fail control: the serial reference).
#
# Eleventh case (models): the slide case with RNGkEpsilon, LaunderSharmaKE and
# kOmega (each with its wall functions on the partly covered walls): the
# wall cells are constrained in part, as in kEpsilon, and RNGkEpsilon and
# kOmega take OpenFOAM 13's production forms (G after the wall functions
# times epsilon/k or omega/k). U, p, phi, k, nut and epsilon or omega.
# Must-fail control: kOmega with the slide velocity 0.25 -> 0.2525.
#
# Rotor through a full turn: the rotor case run on to 6.4 s (320 steps, the
# inner ring turned once past every stator face, 1.02 turns) against stored
# OpenFOAM 13 results at the end. OpenFOAM 13 against itself with the points
# moved by 1e-12 of their size differs there by about 1e-12 (see
# ROTFULLTOL). MAKE_REFERENCE_FULL=1 with OpenFOAM 13 sourced rewrites it.
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference;
# MAKE_REFERENCE=models rewrites only the models case's.
#
# Usage: tests/io/foundation_non_conformal_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_non_conformal_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_non_conformal_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationNonConformal"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../solvers/compare_patches.py"
TOL=${VELA_NON_CONFORMAL_TOL:-1e-10}
END=20
FANEND=0.2
FANFIELDS="U p phi k epsilon nut"
ROTEND=0.2
ROTFIELDS="U p phi Uf meshPhi"
SLIDEFIELDS="U p phi k epsilon nut Uf meshPhi"
SSTFIELDS="U p phi k omega nut yPlus"
MODELS="RNGkEpsilon LaunderSharmaKE kOmega"
modelFields() { if [ "$1" = kOmega ]; then echo "U p phi k omega nut"; else echo "U p phi k epsilon nut"; fi; }
FLUIDFIELDS="U p T rho phi rhoUf meshPhi"
VOFEND=1
CAVEND=0.04
CAVFIELDS="U p_rgh alpha.water phi"
# Schnerr-Sauer rates grow as the cube root of alpha near 0: round-off in
# nearly empty cells grows (OpenFOAM 13 itself moves 1e-8 of U with points
# perturbed by 3e-16 over a few steps).
CAVTOL=1e-7
VOFFIELDS="U p_rgh alpha.water phi Uf meshPhi"
CLOUDFIELDS="positions U d age origId origProcId"
CLOUDU0="(3 0.5 0)"
CLOUD="$HERE/../lagrangian/compare_cloud.py"
# p of the rotor case is small (1e-3, against a dynamic pressure of 1e-2):
# the pressure solver's tolerance shows at 1e-10 of it.
ROTTOL=${VELA_NON_CONFORMAL_ROTOR_TOL:-1e-9}
ROTFULLTOL=${VELA_NON_CONFORMAL_ROTOR_FULL_TOL:-1e-9}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

header() {
    printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"
}

setUp() {  # dir interface-x [fan-curve-constant]
    local c=$1 fan=${3:-}
    local wall=patch
    [ -n "$fan" ] && wall=wall
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    { header dictionary blockMeshDict
      cat <<EOF
vertices
(
    (0 0 0) (1 0 0) ($2 1 0) (0 1 0)
    (0 0 0.6) (1 0 0.6) ($2 1 0.6) (0 1 0.6)
    (1 -0.15 -0.05) (2 -0.15 -0.05) (2 1.1 -0.05) (1.02 1.1 -0.05)
    (1 -0.15 0.62) (2 -0.15 0.62) (2 1.1 0.62) (1.02 1.1 0.62)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 5 3) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) (5 7 4) simpleGrading (1 1.3 1)
);
boundary
(
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((9 10 14 13)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7) (8 12 13 9) (11 10 14 15) (8 9 10 11) (12 15 14 13)); }
    nonCouple1 { type $wall; faces ((1 2 6 5)); }
    nonCouple2 { type $wall; faces ((8 11 15 12)); }
);
EOF
    } > "$c/system/blockMeshDict"
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $END; deltaT 1;
writeControl timeStep; writeInterval $END;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    p { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; }
relaxationFactors { equations { U 0.9; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 0.01;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet { type fixedValue; value uniform (1 0.1 0); }
    outlet { type zeroGradient; }
    walls { type noSlip; }
    nonCouple1 { type noSlip; }
    nonCouple2 { type noSlip; }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet { type zeroGradient; }
    outlet { type fixedValue; value uniform 0; }
    walls { type zeroGradient; }
    nonCouple1 { type zeroGradient; }
    nonCouple2 { type zeroGradient; }
}
EOF
    } > "$c/0/p"
    [ -n "$fan" ] && fanCase "$c" "$fan"
    return 0
}

# Turbulent transient variant with a fan on the coupled faces.
fanCase() {  # dir fan-curve-constant
    local c=$1
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $FANEND; deltaT 0.02;
writeControl timeStep; writeInterval 10;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,k) Gauss upwind;
    div(phi,epsilon) Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "p.*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "(U|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 1; }
relaxationFactors { equations { epsilon 0.8; } }
EOF
    } > "$c/system/fvSolution"
    { header dictionary momentumTransport; echo 'simulationType RAS; RAS { model kEpsilon; turbulence on; printCoeffs off; }'; } \
        > "$c/constant/momentumTransport"
    turbField() {  # name dims value wall-type inlet-type
        { header volScalarField "$1"
          cat <<EOF
dimensions $2;
internalField uniform $3;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    inlet { type $5; value uniform $3; }
    outlet { type $( [ "$5" = calculated ] && echo calculated || echo zeroGradient ); value uniform $3; }
    walls { type $4; value uniform $3; }
    nonCouple1 { type $4; value uniform $3; }
    nonCouple2 { type $4; value uniform $3; }
}
EOF
        } > "$c/0/$1"
    }
    turbField k "[0 2 -2 0 0 0 0]" 0.01 kqRWallFunction fixedValue
    turbField epsilon "[0 2 -3 0 0 0 0]" 0.01 epsilonWallFunction fixedValue
    turbField nut "[0 2 -1 0 0 0 0]" 0 nutkWallFunction calculated
    # The fan jump on the coupled patches (named: a regex entry would lose
    # to the constraint-type group entries).
    python3 - "$c/0/p" "$2" <<'PY'
import sys
path, a = sys.argv[1], sys.argv[2]
s = open(path).read()
k = s.rindex("}")
fan = ("    nonConformalCyclic_on_%s { type fanPressureJump; patchType nonConformalCyclic; jump uniform 0; "
       "jumpTable polynomial (" + a + " -0.2); value uniform 0; }\n")
s = s[:k] + fan % "nonCouple1" + fan % "nonCouple2" + s[k:]
open(path, "w").write(s)
PY
}

# Sliding variant of the fan case (no fan): block A (cellZone slider) moves
# along the interface, so the walls' covered parts change every step.
slideCase() {  # dir velocity
    local c=$1
    setUp "$c" 1.02 0.5
    sed -i '/fanPressureJump/d' "$c/0/p"
    sed -i 's/hex (0 1 2 3 4 5 6 7) (4 5 3)/hex (0 1 2 3 4 5 6 7) slider (4 5 3)/' "$c/system/blockMeshDict"
    sed -i 's/{ type noSlip; }/{ type movingWallVelocity; value uniform (0 0 0); }/' "$c/0/U"
    sed -i 's/^PIMPLE { /PIMPLE { correctPhi yes; correctMeshPhi no; /' "$c/system/fvSolution"
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody; cellZone slider;
    solidBodyMotionFunction linearMotion; velocity (0 $2 0);
}
EOF
    } > "$c/constant/dynamicMeshDict"
}

# The slide case with kOmegaSST and a yPlus function object: the model's
# cell wall distance leaves out the wall faces the couples cover to below
# minFaceFraction (0.1) of their area, the near-wall distance of the wall
# functions and of yPlus does not.
sstCase() {  # dir velocity
    local c=$1
    slideCase "$c" "$2"
    rm -f "$c/0/epsilon"
    turbField omega "[0 0 -1 0 0 0 0]" 1 omegaWallFunction fixedValue
    { header dictionary momentumTransport; echo 'simulationType RAS; RAS { model kOmegaSST; turbulence on; printCoeffs off; }'; } \
        > "$c/constant/momentumTransport"
    sed -i 's/div(phi,epsilon) Gauss upwind;/div(phi,omega) Gauss upwind;/' "$c/system/fvSchemes"
    echo 'wallDist { method meshWave; }' >> "$c/system/fvSchemes"
    sed -i 's/"(U|k|epsilon).\*"/"(U|k|omega).*"/; s/equations { epsilon 0.8; }/equations { omega 0.8; }/' "$c/system/fvSolution"
    echo 'functions { yPlus { type yPlus; libs ("libfieldFunctionObjects.so"); writeControl writeTime; } }' \
        >> "$c/system/controlDict"
}

# The slide case with another RAS model.
modelCase() {  # dir model velocity
    local c=$1
    slideCase "$c" "$3"
    if [ "$2" = kOmega ]; then
        rm -f "$c/0/epsilon"
        turbField omega "[0 0 -1 0 0 0 0]" 1 omegaWallFunction fixedValue
        sed -i 's/div(phi,epsilon) Gauss upwind;/div(phi,omega) Gauss upwind;/' "$c/system/fvSchemes"
        sed -i 's/"(U|k|epsilon).\*"/"(U|k|omega).*"/; s/equations { epsilon 0.8; }/equations { omega 0.8; }/' "$c/system/fvSolution"
    fi
    { header dictionary momentumTransport; echo "simulationType RAS; RAS { model $2; turbulence on; printCoeffs off; }"; } \
        > "$c/constant/momentumTransport"
}

# 2-D annulus: rotor ring r 0.5-1 (cellZone rotor), stator ring r 1-1.5,
# not matching at r = 1 (nonCouple1 / nonCouple2). Optional argument: the
# radius at the middle of the rotor's outer arcs (1 by default), below 1 the
# rotor's interface is not concentric with the stator's, so that its faces
# sweep volume as they turn.
rotorBlockMesh() {  # [rotor-arc-middle-radius]
    python3 - "${1:-1}" <<'PY'
import math, sys
nr, nth_r, nth_s = 4, 6, 8
R = [0.5, 1.0, 1.0, 1.5]  # rotor inner, rotor outer, stator inner, stator outer
z = [0.0, 0.1]
def vid(ri, k, zi): return zi * 16 + ri * 4 + (k % 4)
out = ["vertices", "("]
for zi in range(2):
    for ri in range(4):
        for k in range(4):
            a = k * math.pi / 2
            out.append("    (%.17g %.17g %.17g)" % (R[ri] * math.cos(a), R[ri] * math.sin(a), z[zi]))
out += [");", "blocks", "("]
for k in range(4):
    for r0, r1, nth, zone in ((0, 1, nth_r, "rotor"), (2, 3, nth_s, "stator")):
        h = [vid(r0, k, 0), vid(r1, k, 0), vid(r1, k + 1, 0), vid(r0, k + 1, 0),
             vid(r0, k, 1), vid(r1, k, 1), vid(r1, k + 1, 1), vid(r0, k + 1, 1)]
        out.append("    hex (%s) %s (%d %d 1) simpleGrading (1 1 1)" % (" ".join(map(str, h)), zone, nr, nth))
out += [");", "edges", "("]
for zi in range(2):
    for ri in range(4):
        for k in range(4):
            a = (k + 0.5) * math.pi / 2
            r = float(sys.argv[1]) if ri == 1 else R[ri]
            out.append("    arc %d %d (%.17g %.17g %.17g)" % (vid(ri, k, zi), vid(ri, k + 1, zi),
                                                         r * math.cos(a), r * math.sin(a), z[zi]))
out += [");", "boundary", "("]
def faces(ri, outward):
    f = []
    for k in range(4):
        a, b, c, d = vid(ri, k, 0), vid(ri, k + 1, 0), vid(ri, k + 1, 1), vid(ri, k, 1)
        f.append("(%d %d %d %d)" % ((a, d, c, b) if outward else (a, b, c, d)))
    return " ".join(f)
out.append("    rotor { type wall; faces (%s); }" % faces(0, False))
out.append("    stator { type wall; faces (%s); }" % faces(3, True))
out.append("    nonCouple1 { type patch; faces (%s); }" % faces(1, True))
out.append("    nonCouple2 { type patch; faces (%s); }" % faces(2, False))
fb = []
for k in range(4):
    for r0, r1 in ((0, 1), (2, 3)):
        fb.append("(%d %d %d %d)" % (vid(r0, k, 0), vid(r0, k + 1, 0), vid(r1, k + 1, 0), vid(r1, k, 0)))
        fb.append("(%d %d %d %d)" % (vid(r0, k, 1), vid(r1, k, 1), vid(r1, k + 1, 1), vid(r0, k + 1, 1)))
out.append("    frontAndBack { type empty; faces (%s); }" % " ".join(fb))
out.append(");")
print("\n".join(out))
PY
}

# A quarter of the annulus (inner ring 0 to 90 degrees, outer ring 30 to 120
# degrees), periodic: rotational cyclics on both rings' sides.
sectorBlockMesh() {
    python3 - <<'PY'
import math, sys
# 90-degree sector: rotor ring 0..90 deg (r 0.5..1), stator ring 30..120 deg (r 1..1.5)
nr, nth_r, nth_s = 4, 6, 8
z = [0.0, 0.1]
rings = {"rotor": (0.5, 1.0, 0.0, nth_r), "stator": (1.0, 1.5, 30.0, nth_s)}
pts = []
def P(r, a, zz):
    pts.append("    (%.17g %.17g %.17g)" % (r * math.cos(math.radians(a)), r * math.sin(math.radians(a)), zz))
    return len(pts) - 1
blocks, edges, ids = [], [], {}
for name, (r0, r1, a0, nth) in rings.items():
    a1 = a0 + 90
    v = {}
    for zi in range(2):
        for ri, r in enumerate((r0, r1)):
            for ai, a in enumerate((a0, a1)):
                v[(ri, ai, zi)] = P(r, a, z[zi])
    ids[name] = v
    h = [v[(0, 0, 0)], v[(1, 0, 0)], v[(1, 1, 0)], v[(0, 1, 0)], v[(0, 0, 1)], v[(1, 0, 1)], v[(1, 1, 1)], v[(0, 1, 1)]]
    blocks.append("    hex (%s) %s (%d %d 1) simpleGrading (1 1 1)" % (" ".join(map(str, h)), name, nr, nth))
    for zi in range(2):
        for ri, r in enumerate((r0, r1)):
            am = math.radians(a0 + 45)
            edges.append("    arc %d %d (%.17g %.17g %.17g)" % (v[(ri, 0, zi)], v[(ri, 1, zi)], r * math.cos(am), r * math.sin(am), z[zi]))
def F(*k): return "(%d %d %d %d)" % k
R, S = ids["rotor"], ids["stator"]
out = ["vertices", "("] + pts + [");", "blocks", "("] + blocks + [");", "edges", "("] + edges + [");", "boundary", "("]
out.append("    rotor { type wall; faces (%s); }" % F(R[(0,0,0)], R[(0,1,0)], R[(0,1,1)], R[(0,0,1)]))
out.append("    stator { type wall; faces (%s); }" % F(S[(1,0,0)], S[(1,0,1)], S[(1,1,1)], S[(1,1,0)]))
out.append("    nonCouple1 { type patch; faces (%s); }" % F(R[(1,0,0)], R[(1,0,1)], R[(1,1,1)], R[(1,1,0)]))
out.append("    nonCouple2 { type patch; faces (%s); }" % F(S[(0,0,0)], S[(0,1,0)], S[(0,1,1)], S[(0,0,1)]))
cyc = "type cyclic; transformType rotational; rotationAxis (0 0 1); rotationCentre (0 0 0);"
for n, V in (("rotorCyclic", R), ("statorCyclic", S)):
    out.append("    %s1 { %s neighbourPatch %s2; rotationAngle -90; faces (%s); }" % (n, cyc, n, F(V[(0,0,0)], V[(0,0,1)], V[(1,0,1)], V[(1,0,0)])))
    out.append("    %s2 { %s neighbourPatch %s1; rotationAngle 90; faces (%s); }" % (n, cyc, n, F(V[(0,1,0)], V[(1,1,0)], V[(1,1,1)], V[(0,1,1)])))
fb = []
for V in (R, S):
    fb.append(F(V[(0,0,0)], V[(1,0,0)], V[(1,1,0)], V[(0,1,0)]) if False else F(V[(0,0,0)], V[(0,1,0)], V[(1,1,0)], V[(1,0,0)]))
    fb.append(F(V[(0,0,1)], V[(1,0,1)], V[(1,1,1)], V[(0,1,1)]))
out.append("    frontAndBack { type empty; faces (%s); }" % " ".join(fb))
out.append(");")
print("\n".join(out))
PY
}

# Moving-mesh variant: the inner ring rotates at omega (rad/s); sector: the
# quarter annulus with its 0, 90 and -90 degree couples.
rotorCase() {  # dir omega [sector|meshphi|nomeshphi]
    local c=$1
    rm -rf "$c"; mkdir -p "$c/0" "$c/constant" "$c/system"
    if [ "${3:-}" = sector ]; then
        { header dictionary blockMeshDict; sectorBlockMesh; } > "$c/system/blockMeshDict"
        { header dictionary createNonConformalCouplesDict
          cat <<'EOF'
nonConformalCouples
{
    nonConformalCouple0 { patches (nonCouple1 nonCouple2); transform none; }
    nonConformalCouple90
    {
        patches (nonCouple1 nonCouple2); transform rotational;
        rotationAxis (0 0 1); rotationCentre (0 0 0); rotationAngle 90;
    }
    nonConformalCoupleM90 { $nonConformalCouple90; rotationAngle -90; }
}
EOF
        } > "$c/system/createNonConformalCouplesDict"
    else
        local arc=1
        case "${3:-}" in meshphi|nomeshphi) arc=0.97 ;; esac
        { header dictionary blockMeshDict; rotorBlockMesh "$arc"; } > "$c/system/blockMeshDict"
    fi
    { header dictionary controlDict
      cat <<EOF
solver incompressibleFluid;
startFrom startTime; startTime 0; stopAt endTime; endTime $ROTEND; deltaT 0.02;
writeControl timeStep; writeInterval 10;
writeFormat ascii; writePrecision 17; writeCompression off; timeFormat general; timePrecision 6;
runTimeModifiable false;
EOF
    } > "$c/system/controlDict"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "(pcorr|p).*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    MeshPhi { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-2; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0;
    correctPhi yes; correctMeshPhi no; pRefCell 0; pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 0.01;'; } \
        > "$c/constant/physicalProperties"
    { header dictionary momentumTransport; echo 'simulationType laminar;'; } > "$c/constant/momentumTransport"
    if [ "${3:-}" = meshphi ]; then sed -i 's/correctMeshPhi no;/correctMeshPhi yes;/' "$c/system/fvSolution"; fi
    { header dictionary dynamicMeshDict
      cat <<EOF
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so"); motionSolver solidBody; cellZone rotor;
    solidBodyMotionFunction rotatingMotion; origin (0 0 0); axis (0 0 1); omega $2;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header volVectorField U
      cat <<'EOF'
dimensions [0 1 -1 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    rotor { type movingWallVelocity; value uniform (0 0 0); }
    stator { type noSlip; }
    nonCouple1 { type movingWallSlipVelocity; value uniform (0 0 0); }
    nonCouple2 { type movingWallSlipVelocity; value uniform (0 0 0); }
}
EOF
    } > "$c/0/U"
    { header volScalarField p
      cat <<'EOF'
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    #includeEtc "caseDicts/setConstraintTypes"
    rotor { type zeroGradient; }
    stator { type zeroGradient; }
    nonCouple1 { type zeroGradient; }
    nonCouple2 { type zeroGradient; }
}
EOF
    } > "$c/0/p"
}

# The rotor case with the compressible fluid solver.
fluidCase() {  # dir omega
    local c=$1
    rotorCase "$c" "$2"
    sed -i 's/^solver incompressibleFluid;/solver fluid;/' "$c/system/controlDict"
    { header dictionary physicalProperties
      cat <<'EOF'
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
}
mixture
{
    specie { molWeight 28.9; }
    thermodynamics { Cp 1005; Hf 0; }
    transport { mu 0.01; Pr 0.7; }
}
EOF
    } > "$c/constant/physicalProperties"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(phi,U) Gauss linearUpwind grad(U);
    div(phi,K) Gauss linear;
    div(phi,h) Gauss upwind;
    div(phi,(p|rho)) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    sed -i 's/"(pcorr|p).\*" {/"(pcorr|p|rho).*" {/; s/"U.\*" {/"(U|h).*" {/; s/ pRefCell 0; pRefValue 0;//' "$c/system/fvSolution"
    sed -i 's/dimensions \[0 2 -2 0 0 0 0\];/dimensions [1 -1 -2 0 0 0 0];/; s/internalField uniform 0;/internalField uniform 1e5;/' "$c/0/p"
    sed 's/object p;/object T;/; s/dimensions \[1 -1 -2 0 0 0 0\];/dimensions [0 0 0 1 0 0 0];/; s/internalField uniform 1e5;/internalField uniform 300;/; s/rotor { type zeroGradient; }/rotor { type fixedValue; value uniform 310; }/' "$c/0/p" > "$c/0/T"
}

# A cellZone "outer" of the stator-side cells away from the couple: every
# cell with no face point inside 0.8 of the outer radius (64 of 224 cells).
addOuterZone() {  # polyMesh dir
    python3 - "$1" <<'PY'
import math, re, sys
d = sys.argv[1]
def body(name):
    s = open(d + "/" + name).read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", s)
    return int(m.group(1)), s[m.end():]
n, t = body("points")
pts = [tuple(map(float, x.split())) for x in re.findall(r"\(([^()]*)\)", t)[:n]]
R = 0.8 * max(math.hypot(p[0], p[1]) for p in pts)
n, t = body("faces")
faces = [list(map(int, x.split())) for x in re.findall(r"\d+\(([^()]*)\)", t)[:n]]
own = list(map(int, body("owner")[1].split(")")[0].split()))
nei = list(map(int, body("neighbour")[1].split(")")[0].split()))
inside = [False] * (max(own) + 1)
for f, fp in enumerate(faces):
    near = any(math.hypot(pts[q][0], pts[q][1]) <= R for q in fp)
    for c in [own[f]] + ([nei[f]] if f < len(nei) else []):
        inside[c] = inside[c] or near
outer = [c for c in range(len(inside)) if not inside[c]]
s = open(d + "/cellZones").read()
k = s.rindex(")")
s = s[:k] + "outer\n{\n    type cellZone;\ncellLabels List<label> %d\n(\n%s\n)\n;\n}\n" % (len(outer), "\n".join(map(str, outer))) + s[k:]
m = re.search(r"\n(\d+)\n\(\n", s)
s = s[:m.start()] + "\n%d\n(\n" % (int(m.group(1)) + 1) + s[m.end():]
open(d + "/cellZones", "w").write(s)
PY
}

# The fluid case with an MRF zone on the static stator side (away from the
# couple; OpenFOAM 13 needs MRFnoSlip on the walls inside the zone).
fluidMrfCase() {  # dir rpm
    local c=$1
    fluidCase "$c" 1
    sed -i 's/stator { type noSlip; }/stator { type MRFnoSlip; value uniform (0 0 0); }/' "$c/0/U"
    { header dictionary MRFProperties
      echo "MRF { cellZone outer; origin (0 0 0); axis (0 0 1); omega $2 [rpm]; }"
    } > "$c/constant/MRFProperties"
}

# The rotor case with incompressibleVoF: water below y = -0.2, air above,
# the interface crossing the rotating couple (MULES sub-cycles set by the
# interface Courant number of the step's start, with the
# semi-implicit correction, and correctMeshPhi).
vofCase() {  # dir omega
    local c=$1
    rotorCase "$c" "$2"
    sed -i 's/^solver incompressibleFluid;/solver incompressibleVoF;/; s/endTime [^;]*;/endTime 1;/; s/writeInterval 10;/writeInterval 50;/' \
        "$c/system/controlDict"
    rm -f "$c/constant/physicalProperties" "$c/0/p"
    { header dictionary phaseProperties; printf 'phases (water air);\nsigma 0.07;\n'; } > "$c/constant/phaseProperties"
    { header dictionary physicalProperties.water; printf 'viscosityModel constant;\nnu 1e-2;\nrho 1000;\n'; } \
        > "$c/constant/physicalProperties.water"
    { header dictionary physicalProperties.air; printf 'viscosityModel constant;\nnu 1e-2;\nrho 1;\n'; } \
        > "$c/constant/physicalProperties.air"
    { header uniformDimensionedVectorField g; printf 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 -9.81 0);\n'; } \
        > "$c/constant/g"
    { header dictionary fvSchemes
      cat <<'EOF'
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwind grad(U);
    div(phi,alpha) Gauss interfaceCompression vanLeer 1;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    } > "$c/system/fvSchemes"
    { header dictionary fvSolution
      cat <<'EOF'
solvers
{
    "alpha.water.*"
    {
        nAlphaCorr 1; nAlphaSubCycles polynomial (1 8); MULESCorr yes; nLimiterIter 3;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-15; relTol 0; maxIter 5000;
    }
    "(pcorr|p_rgh).*" { solver PCG; preconditioner DIC; tolerance 1e-15; relTol 0; maxIter 5000; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }
    MeshPhi { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-2; relTol 0; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 2; nCorrectors 2; nNonOrthogonalCorrectors 0;
    correctPhi yes; correctMeshPhi yes; pRefCell 0; pRefValue 0;
}
EOF
    } > "$c/system/fvSolution"
    { header dictionary setFieldsDict
      cat <<'EOF'
defaultFieldValues ( volScalarFieldValue alpha.water 0 );
regions ( boxToCell { box (-2 -2 -1) (2 -0.2 1); fieldValues ( volScalarFieldValue alpha.water 1 ); } );
EOF
    } > "$c/system/setFieldsDict"
    local walls="rotor stator nonCouple1 nonCouple2" w
    { header volScalarField p_rgh
      printf 'dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n'
      printf '    #includeEtc "caseDicts/setConstraintTypes"\n'
      for w in $walls; do printf '    %s { type fixedFluxPressure; value uniform 0; }\n' "$w"; done
      printf '}\n'; } > "$c/0/p_rgh"
    { header volScalarField alpha.water
      printf 'dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n'
      printf '    #includeEtc "caseDicts/setConstraintTypes"\n'
      for w in $walls; do printf '    %s { type zeroGradient; }\n' "$w"; done
      printf '}\n'; } > "$c/0/alpha.water"
}

# The vof case with OpenFOAM 13's VoFCavitation (Schnerr-Sauer, pSat 100 Pa)
# on the rotating mesh: the low-pressure cells vaporise. OpenFOAM 13 keeps
# div(absolute phi) of the mesh before the motion for CorrectPhi, adds the
# mesh flux to the alpha predictor's divU, takes the old density times
# V0/V in the momentum continuity source and sets no pressure level at
# start-up. One outer corrector (two step the cavitation round-off up).
cavCase() {  # dir omega Cv
    local c=$1
    vofCase "$c" "$2"
    sed -i "s/endTime 1;/endTime $CAVEND;/; s/writeInterval 50;/writeInterval 1;/" "$c/system/controlDict"
    sed -i 's/nOuterCorrectors 2; nCorrectors 2;/nOuterCorrectors 1; nCorrectors 2;/' "$c/system/fvSolution"
    { header dictionary fvModels
      cat <<'EOF'
VoFCavitation
{
    type VoFCavitation;
    model SchnerrSauer;
    SchnerrSauerCoeffs { pSat 100; liquid water; n 1.6e+13; dNuc 2.0e-06; Cc 0.001; Cv CVVALUE; }
}
EOF
    } | sed "s/CVVALUE/${3:-0.001}/" > "$c/constant/fvModels"
}

# decomposeParDict: method simple with n (nx ny nz), or manual (the
# cellDecomposition file in constant).
decomposeDict() {  # dir nProcs "(nx ny nz)"|manual
    if [ "$3" = manual ]; then
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            "numberOfSubdomains $2;" 'method manual;' 'manualCoeffs { dataFile "cellDecomposition"; }' \
            > "$1/system/decomposeParDict"
    else
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            "numberOfSubdomains $2;" 'method simple;' "simpleCoeffs { n $3; }" > "$1/system/decomposeParDict"
    fi
}

# The rotor case's cells, rotor on processor 0 and the stator's first and
# last two quarters on processors 1 and 2 (blockMesh's block order: per
# quarter the rotor's 4 x 6 cells, then the stator's 4 x 8), so that every
# particle crossing the couple changes processor.
ringDecomposition() {  # dir
    { header labelList cellDecomposition
      python3 -c '
cells = []
for k in range(4):
    cells += [0] * 24 + [1 if k < 2 else 2] * 32
print("%d\n(" % len(cells)); print("\n".join(map(str, cells))); print(")")'
    } > "$1/constant/cellDecomposition"
}

# The rotor case with particles crossing the couple.
cloudCase() {  # dir U0
    local c=$1
    rotorCase "$c" 1
    sed -i 's/^solver incompressibleFluid;/solver functions; subSolver incompressibleFluid;/' "$c/system/controlDict"
    { header dictionary functions; echo 'clouds { type fvModel; #includeModel clouds(name=fvModel) }'; } > "$c/system/functions"
    { header dictionary physicalProperties; echo 'viscosityModel constant; nu [0 2 -1 0 0 0 0] 1e-5; rho [1 -3 0 0 0 0 0] 1.2;'; } \
        > "$c/constant/physicalProperties"
    { header uniformDimensionedVectorField g; echo 'dimensions [0 1 -2 0 0 0 0]; value (0 0 0);'; } > "$c/constant/g"
    { header vectorField cloudPositions
      python3 - <<'PY'
import math
pts = []
for r, n, a0 in ((0.75, 24, 3.0), (1.25, 24, 10.0)):
    for k in range(n):
        a = math.radians(a0 + 360.0 * k / n)
        pts.append((r * math.cos(a), r * math.sin(a), 0.05))
print("%d\n(" % len(pts))
for p in pts:
    print("(%.17g %.17g %.17g)" % p)
print(")")
PY
    } > "$c/constant/cloudPositions"
    { header dictionary cloudProperties
      cat <<EOF
type cloud;
solution
{
    coupled false; transient yes; cellValueSourceCorrection off;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
    sourceTerms { schemes { U semiImplicit 1; } }
}
constantProperties { parcelTypeId 1; rhoMin 1e-15; minParcelMass 1e-15; rho0 2526; constantVolume false; }
subModels
{
    particleForces { sphereDrag; }
    injectionModels
    {
        model1
        {
            type manualInjection; nParticle 1; SOI 0; positionsFile "cloudPositions"; U0 $2;
            sizeDistribution { type fixedValue; value 0.0025; }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }
    heatTransferModel none;
    surfaceFilmModel none;
    stochasticCollisionModel none;
    radiation off;
}
cloudFunctions {}
EOF
    } > "$c/constant/cloudProperties"
}

# The patches createNonConformalCouples adds (zero faces, at the end of the
# boundary; the faces stay on the original patches).
addCouplePatches() {  # dir
    python3 - "$1/constant/polyMesh/boundary" <<'PY'
import re, sys
path = sys.argv[1]
s = open(path).read()
n = int(re.search(r"\n(\d+)\s*\n\(", s).group(1))
end = max(int(a) + int(b) for a, b in re.findall(r"nFaces\s+(\d+);\s*startFace\s+(\d+);", s))
def ncc(own, nbr):
    return ("    nonConformalCyclic_on_%s\n    {\n        type nonConformalCyclic;\n"
            "        inGroups List<word> 1(nonConformalCyclic);\n        nFaces 0;\n        startFace %d;\n"
            "        matchTolerance 0.0001;\n        neighbourPatch nonConformalCyclic_on_%s;\n"
            "        transformType none;\n        originalPatch %s;\n    }\n" % (own, end, nbr, own))
def err(own):
    return ("    nonConformalError_on_%s\n    {\n        type nonConformalError;\n"
            "        inGroups List<word> 1(nonConformalError);\n        nFaces 0;\n        startFace %d;\n"
            "        originalPatch %s;\n    }\n" % (own, end, own))
extra = ncc("nonCouple1", "nonCouple2") + ncc("nonCouple2", "nonCouple1") + err("nonCouple1") + err("nonCouple2")
k = s.rindex(")")
s = s[:k] + extra + s[k:]
s = re.sub(r"\n%d(\s*\n\()" % n, r"\n%d\1" % (n + 4), s, count=1)
open(path, "w").write(s)
PY
}

# The sector's patches as createNonConformalCouples writes them (with the
# couples' transforms), and the cyclics' OpenFOAM 13 transform entries.
addSectorPatches() {  # dir
    python3 - "$1/constant/polyMesh/boundary" <<'PY'
import re, sys
path = sys.argv[1]
s = open(path).read()
n = int(re.search(r"\n(\d+)\s*\n\(", s).group(1))
end = max(int(a) + int(b) for a, b in re.findall(r"nFaces\s+(\d+);\s*startFace\s+(\d+);", s))
# OpenFOAM 13 cyclic transforms (VelaCFD's blockMesh writes transform unknown)
for name, ang in (("rotorCyclic1", -90), ("rotorCyclic2", 90), ("statorCyclic1", -90), ("statorCyclic2", 90)):
    s = re.sub(r"(\n    %s\n    \{[^}]*?)\n        transform\s+unknown;" % name,
               r"\1\n        transformType rotational;\n        rotationAxis (0 0 1);\n"
               r"        rotationCentre (0 0 0);\n        rotationAngle %d;" % ang, s)
def ncc(couple, own, nbr, angle):
    t = ("        transformType none;\n" if angle is None else
         "        transformType rotational;\n        rotationAxis (0 0 1);\n        rotationCentre (0 0 0);\n"
         "        rotationAngle %d;\n" % angle)
    return ("    %s_on_%s\n    {\n        type nonConformalCyclic;\n"
            "        inGroups List<word> 1(nonConformalCyclic);\n        nFaces 0;\n        startFace %d;\n"
            "        matchTolerance 0.0001;\n        neighbourPatch %s_on_%s;\n%s"
            "        originalPatch %s;\n    }\n" % (couple, own, end, couple, nbr, t, own))
def err(own):
    return ("    nonConformalError_on_%s\n    {\n        type nonConformalError;\n"
            "        inGroups List<word> 1(nonConformalError);\n        nFaces 0;\n        startFace %d;\n"
            "        originalPatch %s;\n    }\n" % (own, end, own))
extra = ""
for couple, a in (("nonConformalCouple0", None), ("nonConformalCouple90", 90), ("nonConformalCoupleM90", -90)):
    extra += ncc(couple, "nonCouple1", "nonCouple2", a)
    extra += ncc(couple, "nonCouple2", "nonCouple1", None if a is None else -a)
extra += err("nonCouple1") + err("nonCouple2")
k = s.rindex(")")
s = s[:k] + extra + s[k:]
s = re.sub(r"\n%d(\s*\n\()" % n, r"\n%d\1" % (n + 8), s, count=1)
open(path, "w").write(s)
PY
}

ROTFULL=6.4
rotorFull() {  # dir: the rotor case run on through a full turn, written only at the end
    rotorCase "$1" 1
    sed -i "s/endTime $ROTEND;/endTime $ROTFULL;/; s/writeInterval 10;/writeInterval 320;/" "$1/system/controlDict"
    grep -q "endTime $ROTFULL;" "$1/system/controlDict" || { echo "FAIL: full-turn endTime edit"; exit 1; }
}
rotorRelTol() {  # dir: one outer corrector, U to relTol 0.1 and UFinal to 0 (separate settings)
    rotorCase "$1" 1
    python3 - "$1/system/fvSolution" <<'PY'
import sys
p = sys.argv[1]; s = open(p).read()
old = '"U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }'
assert s.count(old) == 1 and s.count("nOuterCorrectors 2;") == 1
s = s.replace(old, 'U { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0.1; maxIter 5000; }\n'
                   '    UFinal { solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }')
s = s.replace("nOuterCorrectors 2;", "nOuterCorrectors 1;")
open(p, "w").write(s)
PY
}
# The sliding kEpsilon and kOmegaSST cases on 3 processors, the couple
# split between them: OpenFOAM 13's own decomposed runs (its processor
# patches, those of the couple included, keep stale values and their own
# diffusivity forms, so they differ from the serial runs by about 1e-2).
# MAKE_REFERENCE_TURBPAR=1 with OpenFOAM 13 sourced rewrites them.
if [ "${MAKE_REFERENCE_TURBPAR:-}" = 1 ]; then
    rm -rf "${REF:?}/slideParallel" "${REF:?}/sstParallel"; mkdir -p "$REF/slideParallel" "$REF/sstParallel"
    slideCase "$WORK/refslidepar" 0.25
    sstCase "$WORK/refsstpar" 0.25
    for c in refslidepar refsstpar; do
        decomposeDict "$WORK/$c" 3 "(3 1 1)"
        (cd "$WORK/$c" && blockMesh > log.blockMesh 2>&1 &&
            createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 && decomposePar > log.decomposePar 2>&1 &&
            mpirun -np 3 foamRun -parallel > log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { echo "OpenFOAM failed for $c"; exit 1; }
    done
    # OpenFOAM 13's split restart from its own files halfway (the couple's
    # processor patches restart from their written, held values).
    rm -rf "${REF:?}/slideParallelRestart"; mkdir -p "$REF/slideParallelRestart"
    slideCase "$WORK/refslideparrst" 0.25
    sed -i 's/writeInterval [^;]*;/writeInterval 5;/' "$WORK/refslideparrst/system/controlDict"
    decomposeDict "$WORK/refslideparrst" 3 "(3 1 1)"
    (cd "$WORK/refslideparrst" && blockMesh > log.blockMesh 2>&1 &&
        createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        mpirun -np 3 foamRun -parallel > log.foamRun 2>&1 && rm -rf processor*/"$FANEND" &&
        sed -i 's/startFrom [^;]*;/startFrom latestTime;/' system/controlDict &&
        mpirun -np 3 foamRun -parallel > log.foamRun2 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "OpenFOAM failed for refslideparrst"; exit 1; }
    for f in $SLIDEFIELDS; do gzip -9 -n -c "$WORK/refslideparrst/$FANEND/$f" > "$REF/slideParallelRestart/$f.gz"; done
    for f in $SLIDEFIELDS; do gzip -9 -n -c "$WORK/refslidepar/$FANEND/$f" > "$REF/slideParallel/$f.gz"; done
    for f in $SSTFIELDS; do gzip -9 -n -c "$WORK/refsstpar/$FANEND/$f" > "$REF/sstParallel/$f.gz"; done
    echo "decomposed turbulence references written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE_FLUIDMRF:-}" = 1 ]; then
    rm -rf "${REF:?}/fluidMrf"; mkdir -p "$REF/fluidMrf"
    fluidMrfCase "$WORK/reffluidmrf" -20
    (cd "$WORK/reffluidmrf" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 &&
        addOuterZone constant/polyMesh && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for reffluidmrf"; exit 1; }
    for f in $FLUIDFIELDS; do gzip -9 -n -c "$WORK/reffluidmrf/$ROTEND/$f" > "$REF/fluidMrf/$f.gz"; done
    echo "fluid MRF reference written to $REF/fluidMrf ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE_RELTOL:-}" = 1 ]; then
    rm -rf "${REF:?}/rotorRelTol"; mkdir -p "$REF/rotorRelTol"
    rotorRelTol "$WORK/refrotorreltol"
    (cd "$WORK/refrotorreltol" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for refrotorreltol"; exit 1; }
    for f in $ROTFIELDS; do gzip -9 -n -c "$WORK/refrotorreltol/$ROTEND/$f" > "$REF/rotorRelTol/$f.gz"; done
    echo "relTol reference written to $REF/rotorRelTol ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE_FULL:-}" = 1 ]; then
    rm -rf "${REF:?}/rotorFull"; mkdir -p "$REF/rotorFull"
    rotorFull "$WORK/refrotorfull"
    (cd "$WORK/refrotorfull" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for refrotorfull"; exit 1; }
    for f in $ROTFIELDS; do gzip -9 -n -c "$WORK/refrotorfull/$ROTFULL/$f" > "$REF/rotorFull/$f.gz"; done
    echo "full-turn reference written to $REF/rotorFull ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi
if [ "${MAKE_REFERENCE:-}" = models ]; then
    for m in $MODELS; do
        rm -rf "${REF:?}/models/$m"; mkdir -p "$REF/models/$m"
        modelCase "$WORK/refmodel-$m" "$m" 0.25
        (cd "$WORK/refmodel-$m" && blockMesh > log.blockMesh 2>&1 &&
            createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 && foamRun > log.foamRun 2>&1) ||
            { echo "OpenFOAM failed for $m"; exit 1; }
        for f in $(modelFields "$m"); do gzip -9 -n -c "$WORK/refmodel-$m/$FANEND/$f" > "$REF/models/$m/$f.gz"; done
    done
    echo "models reference written to $REF/models ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"/[!m]* "$REF"/meshPhi "$REF"/meshPhiParallel; mkdir -p "$REF/fan" "$REF/rotor" "$REF/sector" "$REF/meshPhi" "$REF/slide" "$REF/sst" "$REF/fluid" "$REF/vof" "$REF/cav" "$REF/cloud" "$REF/meshPhiParallel"
    setUp "$WORK/ref" 1.02
    setUp "$WORK/reffan" 1.02 0.5
    rotorCase "$WORK/refrotor" 1
    rotorCase "$WORK/refsector" 1 sector
    rotorCase "$WORK/refmeshphi" 1 meshphi
    rotorCase "$WORK/refmeshphipar" 1 meshphi
    decomposeDict "$WORK/refmeshphipar" 3 "(3 1 1)"
    slideCase "$WORK/refslide" 0.25
    sstCase "$WORK/refsst" 0.25
    fluidCase "$WORK/reffluid" 1
    vofCase "$WORK/refvof" 2
    cavCase "$WORK/refcav" 2
    cloudCase "$WORK/refcloud" "$CLOUDU0"
    cloudCase "$WORK/refcloudpar" "$CLOUDU0"
    ringDecomposition "$WORK/refcloudpar"
    decomposeDict "$WORK/refcloudpar" 3 manual
    (cd "$WORK/refsector" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite > log.ncc 2>&1 &&
        foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for refsector"; exit 1; }
    for c in ref reffan refrotor refmeshphi refslide refsst reffluid refcloud; do
        (cd "$WORK/$c" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 &&
            foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for $c"; exit 1; }
    done
    (cd "$WORK/refvof" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 &&
        setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for refvof"; exit 1; }
    (cd "$WORK/refcav" && blockMesh > log.blockMesh 2>&1 && createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 &&
        setFields > log.setFields 2>&1 && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed for refcav"; exit 1; }
    for f in U p phi; do gzip -9 -n -c "$WORK/ref/$END/$f" > "$REF/$f.gz"; done
    for f in $FANFIELDS; do gzip -9 -n -c "$WORK/reffan/$FANEND/$f" > "$REF/fan/$f.gz"; done
    for f in $ROTFIELDS; do gzip -9 -n -c "$WORK/refrotor/$ROTEND/$f" > "$REF/rotor/$f.gz"; done
    for f in $ROTFIELDS; do gzip -9 -n -c "$WORK/refsector/$ROTEND/$f" > "$REF/sector/$f.gz"; done
    for f in $ROTFIELDS; do gzip -9 -n -c "$WORK/refmeshphi/$ROTEND/$f" > "$REF/meshPhi/$f.gz"; done
    # correctMeshPhi decomposed: OpenFOAM 13's own parallel algorithm (its
    # MeshPhi solve stops at 1e-2, so it differs from the serial run).
    (cd "$WORK/refmeshphipar" && blockMesh > log.blockMesh 2>&1 &&
        createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        mpirun -np 3 foamRun -parallel > log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "OpenFOAM failed for refmeshphipar"; exit 1; }
    for f in $ROTFIELDS; do gzip -9 -n -c "$WORK/refmeshphipar/$ROTEND/$f" > "$REF/meshPhiParallel/$f.gz"; done
    for f in $SLIDEFIELDS; do gzip -9 -n -c "$WORK/refslide/$FANEND/$f" > "$REF/slide/$f.gz"; done
    for f in $SSTFIELDS; do gzip -9 -n -c "$WORK/refsst/$FANEND/$f" > "$REF/sst/$f.gz"; done
    for f in $FLUIDFIELDS; do gzip -9 -n -c "$WORK/reffluid/$ROTEND/$f" > "$REF/fluid/$f.gz"; done
    for f in $VOFFIELDS; do gzip -9 -n -c "$WORK/refvof/$VOFEND/$f" > "$REF/vof/$f.gz"; done
    for f in $CAVFIELDS; do gzip -9 -n -c "$WORK/refcav/$CAVEND/$f" > "$REF/cav/$f.gz"; done
    (cd "$WORK/refcloudpar" && blockMesh > log.blockMesh 2>&1 &&
        createNonConformalCouples -overwrite nonCouple1 nonCouple2 > log.ncc 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        mpirun -np 3 foamRun -parallel > log.foamRun 2>&1 && reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "OpenFOAM failed for refcloudpar"; exit 1; }
    for f in $CLOUDFIELDS; do gzip -9 -n -c "$WORK/refcloud/$ROTEND/lagrangian/cloud/$f" > "$REF/cloud/$f.gz"; done
    mkdir -p "$REF/cloud/reconstructed"
    for f in $CLOUDFIELDS; do
        gzip -9 -n -c "$WORK/refcloudpar/$ROTEND/lagrangian/cloud/$f" > "$REF/cloud/reconstructed/$f.gz"
    done
    for p in 0 1 2; do
        mkdir -p "$REF/cloud/processor$p"
        for f in $CLOUDFIELDS; do
            gzip -9 -n -c "$WORK/refcloudpar/processor$p/$ROTEND/lagrangian/cloud/$f" > "$REF/cloud/processor$p/$f.gz"
        done
    done
    echo "reference written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

r="$WORK/reference/$END"
rm -rf "$WORK/reference"; mkdir -p "$r"
for f in U p phi; do gunzip -c "$REF/$f.gz" > "$r/$f"; done
rf="$WORK/reference/fan/$FANEND"
mkdir -p "$rf"
for f in $FANFIELDS; do gunzip -c "$REF/fan/$f.gz" > "$rf/$f"; done
rr="$WORK/reference/rotor/$ROTEND"
mkdir -p "$rr"
for f in $ROTFIELDS; do gunzip -c "$REF/rotor/$f.gz" > "$rr/$f"; done
rs="$WORK/reference/sector/$ROTEND"
mkdir -p "$rs"
for f in $ROTFIELDS; do gunzip -c "$REF/sector/$f.gz" > "$rs/$f"; done
rm="$WORK/reference/meshPhi/$ROTEND"
mkdir -p "$rm"
for f in $ROTFIELDS; do gunzip -c "$REF/meshPhi/$f.gz" > "$rm/$f"; done
rmp="$WORK/reference/meshPhiParallel/$ROTEND"
mkdir -p "$rmp"
for f in $ROTFIELDS; do gunzip -c "$REF/meshPhiParallel/$f.gz" > "$rmp/$f"; done

rl="$WORK/reference/slide/$FANEND"
mkdir -p "$rl"
for f in $SLIDEFIELDS; do gunzip -c "$REF/slide/$f.gz" > "$rl/$f"; done
rt="$WORK/reference/sst/$FANEND"
mkdir -p "$rt"
for f in $SSTFIELDS; do gunzip -c "$REF/sst/$f.gz" > "$rt/$f"; done
rlp="$WORK/reference/slideParallel/$FANEND"
mkdir -p "$rlp"
for f in $SLIDEFIELDS; do gunzip -c "$REF/slideParallel/$f.gz" > "$rlp/$f"; done
rlr="$WORK/reference/slideParallelRestart/$FANEND"
mkdir -p "$rlr"
for f in $SLIDEFIELDS; do gunzip -c "$REF/slideParallelRestart/$f.gz" > "$rlr/$f"; done
rtp="$WORK/reference/sstParallel/$FANEND"
mkdir -p "$rtp"
for f in $SSTFIELDS; do gunzip -c "$REF/sstParallel/$f.gz" > "$rtp/$f"; done
rc="$WORK/reference/fluid/$ROTEND"
mkdir -p "$rc"
for f in $FLUIDFIELDS; do gunzip -c "$REF/fluid/$f.gz" > "$rc/$f"; done
rv="$WORK/reference/vof/$VOFEND"
mkdir -p "$rv"
for f in $VOFFIELDS; do gunzip -c "$REF/vof/$f.gz" > "$rv/$f"; done
rcav="$WORK/reference/cav/$CAVEND"
mkdir -p "$rcav"
for f in $CAVFIELDS; do gunzip -c "$REF/cav/$f.gz" > "$rcav/$f"; done
rp="$WORK/reference/cloud"
for d in "" /processor0 /processor1 /processor2 /reconstructed; do
    mkdir -p "$rp$d"
    for f in $CLOUDFIELDS; do gunzip -c "$REF/cloud$d/$f.gz" > "$rp$d/$f"; done
done

runVela() {  # dir [sector]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed for $1"; exit 1; }
    if [ "${2:-}" = sector ]; then addSectorPatches "$1"; else addCouplePatches "$1"; fi
    if [ -f "$1/constant/MRFProperties" ]; then addOuterZone "$1/constant/polyMesh"; fi
    if [ -f "$1/system/setFieldsDict" ]; then
        (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" setFields > log.setFields 2>&1) ||
            { echo "vela setFields failed for $1"; tail -20 "$1/log.setFields"; exit 1; }
    fi
    # The fields' #includeEtc "caseDicts/setConstraintTypes" must resolve to
    # OpenFOAM 13's (with nonConformalCyclic/nonConformalError), not to a
    # v1912 installation the environment points at (CI): VelaCFD then reads
    # its own copy.
    (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" -strict > log.vela 2>&1) ||
        { echo "vela failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}

# phi on the coupled faces, in the stitched face order.
couplePhi() {  # file
    python3 - "$1" <<'PY'
import re, sys
s = open(sys.argv[1]).read()
for name in ("nonConformalCyclic_on_nonCouple1", "nonConformalCyclic_on_nonCouple2"):
    body = s[s.index(name):]
    body = body[body.index("value"):]
    body = body[body.index("(") + 1:body.index(")")]
    print(name, " ".join(body.split()))
PY
}

comparePhi() {  # vela-file ref-file tol [scale: in place of the largest coupled-face |phi|]
    python3 - "$1" "$2" "$3" "${4:-0}" <<'PY'
import sys
def read(p):
    return {l.split()[0]: [float(x) for x in l.split()[1:]] for l in open(p)}
a, b, tol, scale = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
ok = True
for k in b:
    if len(a.get(k, [])) != len(b[k]):
        print("  %s: %d faces, reference %d" % (k, len(a.get(k, [])), len(b[k]))); ok = False; continue
    d = max(abs(x - y) for x, y in zip(a[k], b[k])); m = scale or max(abs(y) for y in b[k])
    print("  %s: %d faces, max |diff| = %.3e (max |ref| = %.3e)" % (k, len(b[k]), d, m))
    ok = ok and d <= tol * m
sys.exit(0 if ok else 1)
PY
}

fail=0
setUp "$WORK/case" 1.02
runVela "$WORK/case"
couplePhi "$WORK/case/$END/phi" > "$WORK/case/couplePhi"
couplePhi "$r/phi" > "$WORK/reference/couplePhi"
if python3 "$FIELDS" "$WORK/case/$END" "$r" "$TOL" U p phi &&
    comparePhi "$WORK/case/couplePhi" "$WORK/reference/couplePhi" "$TOL"; then
    echo "PASS non-conformal couple"
else
    echo "FAIL non-conformal couple"; fail=1
fi

setUp "$WORK/control" 1.0205
runVela "$WORK/control"
if python3 "$FIELDS" "$WORK/control/$END" "$r" "$TOL" U p phi > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the interface"; fail=1
else
    echo "PASS must-fail control (interface x 1.02 -> 1.0205)"
fi

setUp "$WORK/fan" 1.02 0.5
runVela "$WORK/fan"
couplePhi "$WORK/fan/$FANEND/phi" > "$WORK/fan/couplePhi"
couplePhi "$rf/phi" > "$WORK/reference/fan/couplePhi"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fan/$FANEND" "$rf" "$TOL" $FANFIELDS &&
    comparePhi "$WORK/fan/couplePhi" "$WORK/reference/fan/couplePhi" "$TOL"; then
    echo "PASS fan + kEpsilon on a non-conformal couple"
else
    echo "FAIL fan + kEpsilon on a non-conformal couple"; fail=1
fi

setUp "$WORK/fancontrol" 1.02 0.505
runVela "$WORK/fancontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fancontrol/$FANEND" "$rf" "$TOL" $FANFIELDS > "$WORK/fancontrol/compare.log" 2>&1; then
    cat "$WORK/fancontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the fan"; fail=1
else
    echo "PASS must-fail control (fan curve 0.5 -> 0.505)"
fi

rotorCase "$WORK/rotor" 1
runVela "$WORK/rotor"
couplePhi "$WORK/rotor/$ROTEND/phi" > "$WORK/rotor/couplePhi"
couplePhi "$rr/phi" > "$WORK/reference/rotor/couplePhi"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/rotor/$ROTEND" "$rr" "$ROTTOL" $ROTFIELDS &&
    comparePhi "$WORK/rotor/couplePhi" "$WORK/reference/rotor/couplePhi" "$ROTTOL" 1e-2; then
    echo "PASS rotating non-conformal couple"
else
    echo "FAIL rotating non-conformal couple"; fail=1
fi

rrf="$WORK/reference/rotorFull/$ROTFULL"
mkdir -p "$rrf"
for f in $ROTFIELDS; do gunzip -c "$REF/rotorFull/$f.gz" > "$rrf/$f"; done
rotorFull "$WORK/rotorfull"
runVela "$WORK/rotorfull"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/rotorfull/$ROTFULL" "$rrf" "$ROTFULLTOL" $ROTFIELDS; then
    echo "PASS rotating non-conformal couple through a full turn (6.4 s)"
else
    echo "FAIL rotating non-conformal couple through a full turn"; fail=1
fi

# OpenFOAM 13's CorrectPhi leaves the PIMPLE control in a non-final
# iteration, so with one outer corrector the momentum predictor after the
# mesh motion takes U's settings, not UFinal's. Must-fail control:
# VELA_CORRECTPHI_FINAL_PREDICTORS=1 (UFinal's).
rrt="$WORK/reference/rotorRelTol/$ROTEND"
mkdir -p "$rrt"
for f in $ROTFIELDS; do gunzip -c "$REF/rotorRelTol/$f.gz" > "$rrt/$f"; done
rotorRelTol "$WORK/rotorreltol"
runVela "$WORK/rotorreltol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/rotorreltol/$ROTEND" "$rrt" "$ROTTOL" $ROTFIELDS; then
    echo "PASS rotating non-conformal couple, one outer corrector with separate U and UFinal settings"
else
    echo "FAIL rotating non-conformal couple, one outer corrector with separate U and UFinal settings"; fail=1
fi
rotorRelTol "$WORK/rotorreltolcontrol"
VELA_CORRECTPHI_FINAL_PREDICTORS=1 runVela "$WORK/rotorreltolcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/rotorreltolcontrol/$ROTEND" "$rrt" "$ROTTOL" $ROTFIELDS > "$WORK/rotorreltolcontrol/compare.log" 2>&1; then
    cat "$WORK/rotorreltolcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the predictor settings"; fail=1
else
    echo "PASS must-fail control (UFinal settings after the mesh motion)"
fi

rotorCase "$WORK/rotorcontrol" 1.001
runVela "$WORK/rotorcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/rotorcontrol/$ROTEND" "$rr" "$ROTTOL" $ROTFIELDS > "$WORK/rotorcontrol/compare.log" 2>&1; then
    cat "$WORK/rotorcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the rotation"; fail=1
else
    echo "PASS must-fail control (omega 1 -> 1.001)"
fi

rotorCase "$WORK/sector" 1 sector
runVela "$WORK/sector" sector
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/sector/$ROTEND" "$rs" "$ROTTOL" $ROTFIELDS; then
    echo "PASS non-conformal couples with transforms (rotating sector)"
else
    echo "FAIL non-conformal couples with transforms (rotating sector)"; fail=1
fi

rotorCase "$WORK/sectorcontrol" 1.001 sector
runVela "$WORK/sectorcontrol" sector
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/sectorcontrol/$ROTEND" "$rs" "$ROTTOL" $ROTFIELDS > "$WORK/sectorcontrol/compare.log" 2>&1; then
    cat "$WORK/sectorcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the sector's rotation"; fail=1
else
    echo "PASS must-fail control (sector omega 1 -> 1.001)"
fi

rotorCase "$WORK/meshphi" 1 meshphi
runVela "$WORK/meshphi"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/meshphi/$ROTEND" "$rm" "$ROTTOL" $ROTFIELDS; then
    echo "PASS correctMeshPhi on a rotating non-conformal couple"
else
    echo "FAIL correctMeshPhi on a rotating non-conformal couple"; fail=1
fi

rotorCase "$WORK/meshphicontrol" 1 nomeshphi
runVela "$WORK/meshphicontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/meshphicontrol/$ROTEND" "$rm" "$ROTTOL" $ROTFIELDS > "$WORK/meshphicontrol/compare.log" 2>&1; then
    cat "$WORK/meshphicontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see correctMeshPhi"; fail=1
else
    echo "PASS must-fail control (correctMeshPhi yes -> no)"
fi

slideCase "$WORK/slide" 0.25
runVela "$WORK/slide"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/slide/$FANEND" "$rl" "$TOL" $SLIDEFIELDS; then
    echo "PASS kEpsilon with walls on a sliding non-conformal couple"
else
    echo "FAIL kEpsilon with walls on a sliding non-conformal couple"; fail=1
fi

slideCase "$WORK/slidecontrol" 0.2525
runVela "$WORK/slidecontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/slidecontrol/$FANEND" "$rl" "$TOL" $SLIDEFIELDS > "$WORK/slidecontrol/compare.log" 2>&1; then
    cat "$WORK/slidecontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the slide"; fail=1
else
    echo "PASS must-fail control (slide velocity 0.25 -> 0.2525)"
fi

sstCase "$WORK/sst" 0.25
runVela "$WORK/sst"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/sst/$FANEND" "$rt" "$TOL" $SSTFIELDS &&
    python3 "$PATCHES" "$WORK/sst/$FANEND" "$rt" "$TOL" yPlus nut omega; then
    echo "PASS kOmegaSST and yPlus with walls on a sliding non-conformal couple"
else
    echo "FAIL kOmegaSST and yPlus with walls on a sliding non-conformal couple"; fail=1
fi

# Must-fail control: the model's wall distance seeded from every wall face.
sstCase "$WORK/sstcontrol" 0.25
sed -i 's/wallDist { method meshWave; }/wallDist { method meshWave; minFaceFraction -1; }/' "$WORK/sstcontrol/system/fvSchemes"
runVela "$WORK/sstcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/sstcontrol/$FANEND" "$rt" "$TOL" $SSTFIELDS > "$WORK/sstcontrol/compare.log" 2>&1; then
    cat "$WORK/sstcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see minFaceFraction"; fail=1
else
    echo "PASS must-fail control (wallDist minFaceFraction 0.1 -> -1)"
fi

fluidCase "$WORK/fluid" 1
runVela "$WORK/fluid"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fluid/$ROTEND" "$rc" "$ROTTOL" $FLUIDFIELDS; then
    echo "PASS compressible fluid on a rotating non-conformal couple"
else
    echo "FAIL compressible fluid on a rotating non-conformal couple"; fail=1
fi

fluidCase "$WORK/fluidcontrol" 1.001
runVela "$WORK/fluidcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fluidcontrol/$ROTEND" "$rc" "$ROTTOL" $FLUIDFIELDS > "$WORK/fluidcontrol/compare.log" 2>&1; then
    cat "$WORK/fluidcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the fluid case's rotation"; fail=1
else
    echo "PASS must-fail control (fluid omega 1 -> 1.001)"
fi

# MRF in the fluid module on a moving couple: OpenFOAM 13 and 14 agree to
# 1.2e-11 in U there; VelaCFD is 1.5e-11 from each.
rcm="$WORK/reference/fluidMrf/$ROTEND"
mkdir -p "$rcm"
for f in $FLUIDFIELDS; do gunzip -c "$REF/fluidMrf/$f.gz" > "$rcm/$f"; done
fluidMrfCase "$WORK/fluidmrf" -20
runVela "$WORK/fluidmrf"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fluidmrf/$ROTEND" "$rcm" "$ROTTOL" $FLUIDFIELDS; then
    echo "PASS fluid with an MRF zone on a rotating non-conformal couple"
else
    echo "FAIL fluid with an MRF zone on a rotating non-conformal couple"; fail=1
fi
fluidMrfCase "$WORK/fluidmrfcontrol" -20.02
runVela "$WORK/fluidmrfcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/fluidmrfcontrol/$ROTEND" "$rcm" "$ROTTOL" $FLUIDFIELDS > "$WORK/fluidmrfcontrol/compare.log" 2>&1; then
    cat "$WORK/fluidmrfcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the MRF zone"; fail=1
else
    echo "PASS must-fail control (MRF -20 -> -20.02 rpm)"
fi

vofCase "$WORK/vof" 2
runVela "$WORK/vof"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/vof/$VOFEND" "$rv" "$ROTTOL" $VOFFIELDS; then
    echo "PASS incompressibleVoF on a rotating non-conformal couple"
else
    echo "FAIL incompressibleVoF on a rotating non-conformal couple"; fail=1
fi

vofCase "$WORK/vofcontrol" 2.002
runVela "$WORK/vofcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/vofcontrol/$VOFEND" "$rv" "$ROTTOL" $VOFFIELDS > "$WORK/vofcontrol/compare.log" 2>&1; then
    cat "$WORK/vofcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the VoF case's rotation"; fail=1
else
    echo "PASS must-fail control (VoF omega 2 -> 2.002)"
fi

cavCase "$WORK/cav" 2
runVela "$WORK/cav"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/cav/$CAVEND" "$rcav" "$CAVTOL" $CAVFIELDS; then
    echo "PASS incompressibleVoF VoFCavitation on a rotating non-conformal couple"
else
    echo "FAIL incompressibleVoF VoFCavitation on a rotating non-conformal couple"; fail=1
fi

cavCase "$WORK/cavcontrol" 2 0.0011
runVela "$WORK/cavcontrol"
# shellcheck disable=SC2086
if python3 "$FIELDS" "$WORK/cavcontrol/$CAVEND" "$rcav" "$CAVTOL" $CAVFIELDS > "$WORK/cavcontrol/compare.log" 2>&1; then
    cat "$WORK/cavcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the vaporisation rate"; fail=1
else
    echo "PASS must-fail control (VoFCavitation Cv 0.001 -> 0.0011)"
fi

cloudCase "$WORK/cloud" "$CLOUDU0"
runVela "$WORK/cloud"
if python3 "$CLOUD" "$rp" "$WORK/cloud/$ROTEND/lagrangian/cloud" 1e-12; then
    echo "PASS particles crossing a rotating non-conformal couple"
else
    echo "FAIL particles crossing a rotating non-conformal couple"; fail=1
fi
cloudCase "$WORK/cloudcontrol" "(3 0.505 0)"
runVela "$WORK/cloudcontrol"
if python3 "$CLOUD" "$rp" "$WORK/cloudcontrol/$ROTEND/lagrangian/cloud" 1e-12 > /dev/null; then
    echo "must-fail control PASSED: the comparison cannot see the particles' start velocity"; fail=1
else
    echo "PASS must-fail control (cloud U0 (3 0.5 0) -> (3 0.505 0))"
fi

# Decomposed runs.
runVelaParallel() {  # dir nProcs "(nx ny nz)" [unaddressed]
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { echo "vela blockMesh failed for $1"; exit 1; }
    # The couples as createNonConformalCouples writes them (decomposePar
    # needs its constant/fvMesh/polyFaces).
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object createNonConformalCouplesDict; }' \
        'fields no;' 'nonConformalCouples { nonConformalCyclic { patches (nonCouple1 nonCouple2); transform none; } }' \
        > "$1/system/createNonConformalCouplesDict"
    (cd "$1" && "$BUILD/vela" createNonConformalCouples -overwrite > log.createNonConformalCouples 2>&1) ||
        { echo "vela createNonConformalCouples failed for $1"; exit 1; }
    if [ -f "$1/constant/MRFProperties" ]; then addOuterZone "$1/constant/polyMesh"; fi
    decomposeDict "$1" "$2" "$3"
    (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" decomposePar > log.decomposePar 2>&1) ||
        { echo "vela decomposePar failed for $1"; exit 1; }
    if [ "${4:-}" = unaddressed ]; then
        # As meshed decomposed (snappyHexMesh, createNonConformalCouples
        # -parallel): no addressing to a complete mesh.
        for d in "$1"/processor*/constant/polyMesh; do
            rm -f "$d/cellProcAddressing" "$d/faceProcAddressing" "$d/pointProcAddressing" "$d/boundaryProcAddressing"
        done
        (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR OMP_NUM_THREADS=1 $MPIRUN -np "$2" "$BUILD/vela" -parallel -strict \
            > log.vela 2>&1 < /dev/null) || { echo "decomposed vela run failed for $1"; tail -20 "$1/log.vela"; exit 1; }
        return
    fi
    (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR OMP_NUM_THREADS=1 $MPIRUN -np "$2" "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
        env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
        { echo "decomposed vela run failed for $1"; tail -20 "$1/log.vela"; exit 1; }
}
if command -v mpirun > /dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    setUp "$WORK/parallel" 1.02
    runVelaParallel "$WORK/parallel" 2 "(1 2 1)"
    if python3 "$FIELDS" "$WORK/parallel/$END" "$r" "$TOL" U p phi; then
        echo "PASS non-conformal couple on 2 processors"
    else
        echo "FAIL non-conformal couple on 2 processors"; fail=1
    fi
    # MRF away from the couple, the zone split over 3 processors, against
    # OpenFOAM 13's serial run.
    fluidMrfCase "$WORK/fluidmrfparallel" -20
    runVelaParallel "$WORK/fluidmrfparallel" 3 "(3 1 1)"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/fluidmrfparallel/$ROTEND" "$rcm" "$ROTTOL" $FLUIDFIELDS; then
        echo "PASS fluid with an MRF zone on 3 processors"
    else
        echo "FAIL fluid with an MRF zone on 3 processors"; fail=1
    fi
    # Turbulence with walls on a sliding couple split over 3 processors,
    # against OpenFOAM 13's decomposed runs: the couple's faces across
    # processors carry the processor rules (values held until evaluated,
    # kOmegaSST's processor diffusivities) and the near-wall distance
    # correction takes wall faces from the other processors.
    slideCase "$WORK/slideparallel" 0.25
    runVelaParallel "$WORK/slideparallel" 3 "(3 1 1)"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/slideparallel/$FANEND" "$rlp" "$TOL" $SLIDEFIELDS; then
        echo "PASS kEpsilon with walls on a sliding non-conformal couple on 3 processors"
    else
        echo "FAIL kEpsilon with walls on a sliding non-conformal couple on 3 processors"; fail=1
    fi
    # Restarted halfway from its own files: the couple's processor patches
    # are written with their held values, which the restart holds again
    # (as OpenFOAM 13 does).
    slideCase "$WORK/slideparallelrst" 0.25
    sed -i 's/writeInterval [^;]*;/writeInterval 5;/' "$WORK/slideparallelrst/system/controlDict"
    runVelaParallel "$WORK/slideparallelrst" 3 "(3 1 1)"
    rm -rf "$WORK"/slideparallelrst/processor*/"$FANEND" "${WORK:?}/slideparallelrst/$FANEND"
    sed -i 's/startFrom [^;]*;/startFrom latestTime;/' "$WORK/slideparallelrst/system/controlDict"
    (cd "$WORK/slideparallelrst" && env -u FOAM_ETC -u WM_PROJECT_DIR OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -parallel -strict \
        > log.vela2 2>&1 < /dev/null && env -u FOAM_ETC -u WM_PROJECT_DIR "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar2 2>&1) ||
        { echo "restarted decomposed vela run failed"; tail -20 "$WORK/slideparallelrst/log.vela2"; exit 1; }
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/slideparallelrst/$FANEND" "$rlr" "$TOL" $SLIDEFIELDS; then
        echo "PASS kEpsilon on a sliding non-conformal couple on 3 processors, restarted halfway"
    else
        echo "FAIL kEpsilon on a sliding non-conformal couple on 3 processors, restarted halfway"; fail=1
    fi
    sstCase "$WORK/sstparallel" 0.25
    runVelaParallel "$WORK/sstparallel" 3 "(3 1 1)"
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/sstparallel/$FANEND" "$rtp" "$TOL" $SSTFIELDS; then
        echo "PASS kOmegaSST with walls on a sliding non-conformal couple on 3 processors"
    else
        echo "FAIL kOmegaSST with walls on a sliding non-conformal couple on 3 processors"; fail=1
    fi
    # Must-fail controls: the couple's processor faces without the
    # processor rules; the wall distance without other processors' walls.
    slideCase "$WORK/slideparallelcontrol" 0.25
    (export VELA_NCC_PROCESSOR_FORMS=0; runVelaParallel "$WORK/slideparallelcontrol" 3 "(3 1 1)")
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/slideparallelcontrol/$FANEND" "$rlp" "$TOL" $SLIDEFIELDS \
        > "$WORK/slideparallelcontrol/compare.log" 2>&1; then
        cat "$WORK/slideparallelcontrol/compare.log"
        echo "must-fail control PASSED: the comparison cannot see the couple's processor rules"; fail=1
    else
        echo "PASS must-fail control (VELA_NCC_PROCESSOR_FORMS=0)"
    fi
    sstCase "$WORK/sstparallelcontrol" 0.25
    (export VELA_WALLDIST_PROCESSOR_WALLS=0; runVelaParallel "$WORK/sstparallelcontrol" 3 "(3 1 1)")
    # shellcheck disable=SC2086
    if python3 "$FIELDS" "$WORK/sstparallelcontrol/$FANEND" "$rtp" "$TOL" $SSTFIELDS \
        > "$WORK/sstparallelcontrol/compare.log" 2>&1; then
        cat "$WORK/sstparallelcontrol/compare.log"
        echo "must-fail control PASSED: the comparison cannot see other processors' walls"; fail=1
    else
        echo "PASS must-fail control (VELA_WALLDIST_PROCESSOR_WALLS=0)"
    fi
    rotorCase "$WORK/rotorparallel" 1
    runVelaParallel "$WORK/rotorparallel" 3 "(3 1 1)"
    if python3 "$FIELDS" "$WORK/rotorparallel/$ROTEND" "$rr" "$ROTTOL" U phi Uf meshPhi; then
        echo "PASS rotating non-conformal couple on 3 processors"
    else
        echo "FAIL rotating non-conformal couple on 3 processors"; fail=1
    fi
    # correctMeshPhi decomposed, against OpenFOAM 13 on 3 processors.
    rotorCase "$WORK/meshphiparallel" 1 meshphi
    runVelaParallel "$WORK/meshphiparallel" 3 "(3 1 1)"
    if python3 "$FIELDS" "$WORK/meshphiparallel/$ROTEND" "$rmp" "$ROTTOL" $ROTFIELDS; then
        echo "PASS correctMeshPhi on 3 processors"
    else
        echo "FAIL correctMeshPhi on 3 processors"; fail=1
    fi
    # Must-fail control: the serial run's corrected mesh flux differs.
    if python3 "$FIELDS" "$rm" "$rmp" "$ROTTOL" meshPhi > "$WORK/meshphiparallel/control.log" 2>&1; then
        echo "FAIL must-fail control: the decomposed correctMeshPhi reference equals the serial one"; fail=1
    else
        echo "PASS must-fail control (correctMeshPhi decomposed differs from serial)"
    fi
    # The same without the processors' addressing: the complete mesh is
    # merged from the processor meshes in memory.
    rotorCase "$WORK/rotorunaddressed" 1
    runVelaParallel "$WORK/rotorunaddressed" 3 "(3 1 1)" unaddressed
    ok=1
    for p in 0 1 2; do
        python3 "$FIELDS" "$WORK/rotorunaddressed/processor$p/$ROTEND" "$WORK/rotorparallel/processor$p/$ROTEND" "$ROTTOL" \
            U phi Uf meshPhi || ok=0
    done
    if [ "$ok" = 1 ]; then
        echo "PASS rotating non-conformal couple on 3 processors meshed decomposed (no addressing)"
    else
        echo "FAIL rotating non-conformal couple on 3 processors meshed decomposed (no addressing)"; fail=1
    fi
    # A decomposed restart with correctPhi off (the restarted step starts
    # from the read flux): the couples are stitched at the start time's
    # points, as OpenFOAM 13/14 do, so the restart continues the run (OpenFOAM
    # 14's own decomposed restart equals its continuous run).
    restartRotor() {  # dir
        rotorCase "$1" 1
        sed -i 's/correctPhi yes;/correctPhi no;/' "$1/system/fvSolution"
        sed -i 's/writeInterval 10;/writeInterval 5;/' "$1/system/controlDict"
        sed -i 's/nOuterCorrectors 2;/nOuterCorrectors 1;/' "$1/system/fvSolution"
    }
    restartRotor "$WORK/rotorrestartcont"
    runVelaParallel "$WORK/rotorrestartcont" 3 "(3 1 1)"
    restartFrom() {  # dir [env]
        rm -rf "${1:?}"; mkdir -p "$1"
        cp -r "$WORK/rotorrestartcont/system" "$WORK/rotorrestartcont/constant" "$1/"
        for p in 0 1 2; do
            mkdir -p "$1/processor$p"
            cp -r "$WORK/rotorrestartcont/processor$p/constant" "$WORK/rotorrestartcont/processor$p/0.1" "$1/processor$p/"
        done
        sed -i 's/startFrom startTime;/startFrom latestTime;/' "$1/system/controlDict"
        (cd "$1" && env -u FOAM_ETC -u WM_PROJECT_DIR ${2:-} OMP_NUM_THREADS=1 $MPIRUN -np 3 "$BUILD/vela" -parallel -strict \
            > log.vela 2>&1 < /dev/null) || { echo "decomposed vela restart failed for $1"; tail -20 "$1/log.vela"; exit 1; }
    }
    restartFrom "$WORK/rotorrestart"
    ok=1
    for p in 0 1 2; do
        python3 "$FIELDS" "$WORK/rotorrestart/processor$p/$ROTEND" "$WORK/rotorrestartcont/processor$p/$ROTEND" 1e-12 \
            U p phi Uf || ok=0
    done
    if [ "$ok" = 1 ]; then
        echo "PASS rotating non-conformal couple on 3 processors restarted with correctPhi off"
    else
        echo "FAIL rotating non-conformal couple on 3 processors restarted with correctPhi off"; fail=1
    fi
    # Must-fail control: stitched at constant/polyMesh's points.
    restartFrom "$WORK/rotorrestartcontrol" VELA_NCC_RESTART_POINTS=1
    ok=1
    for p in 0 1 2; do
        python3 "$FIELDS" "$WORK/rotorrestartcontrol/processor$p/$ROTEND" "$WORK/rotorrestartcont/processor$p/$ROTEND" 1e-12 \
            U p phi Uf > "$WORK/rotorrestartcontrol/control$p.log" 2>&1 || ok=0
    done
    if [ "$ok" = 1 ]; then
        echo "FAIL must-fail control: the restart stitched at constant/polyMesh's points continues the run"; fail=1
    else
        echo "PASS must-fail control (restart stitched at constant/polyMesh's points differs)"
    fi
    cloudCase "$WORK/cloudparallel" "$CLOUDU0"
    ringDecomposition "$WORK/cloudparallel"
    runVelaParallel "$WORK/cloudparallel" 3 manual
    ok=1
    for p in 0 1 2; do
        python3 "$CLOUD" "$rp/processor$p" "$WORK/cloudparallel/processor$p/$ROTEND/lagrangian/cloud" 1e-12 || ok=0
    done
    # reconstructPar joins the processors' particles in processor order.
    python3 "$CLOUD" "$rp/reconstructed" "$WORK/cloudparallel/$ROTEND/lagrangian/cloud" 1e-12 || ok=0
    if [ "$ok" = 1 ]; then
        echo "PASS particles crossing a rotating non-conformal couple between 3 processors"
    else
        echo "FAIL particles crossing a rotating non-conformal couple between 3 processors"; fail=1
    fi
else
    echo "SKIP decomposed non-conformal couples: no mpirun"
fi

for m in $MODELS; do
    rmo="$WORK/reference/models/$m/$FANEND"
    mkdir -p "$rmo"
    for f in $(modelFields "$m"); do gunzip -c "$REF/models/$m/$f.gz" > "$rmo/$f"; done
    modelCase "$WORK/model-$m" "$m" 0.25
    runVela "$WORK/model-$m"
    # shellcheck disable=SC2046
    if python3 "$FIELDS" "$WORK/model-$m/$FANEND" "$rmo" "$TOL" $(modelFields "$m"); then
        echo "PASS $m with walls on a sliding non-conformal couple"
    else
        echo "FAIL $m with walls on a sliding non-conformal couple"; fail=1
    fi
done
modelCase "$WORK/modelcontrol" kOmega 0.2525
runVela "$WORK/modelcontrol"
# shellcheck disable=SC2046
if python3 "$FIELDS" "$WORK/modelcontrol/$FANEND" "$WORK/reference/models/kOmega/$FANEND" "$TOL" $(modelFields kOmega) \
    > "$WORK/modelcontrol/compare.log" 2>&1; then
    cat "$WORK/modelcontrol/compare.log"
    echo "must-fail control PASSED: the comparison cannot see the slide (kOmega)"; fail=1
else
    echo "PASS must-fail control (kOmega, slide velocity 0.25 -> 0.2525)"
fi

[ "$fail" = 0 ] && echo "== foundation non-conformal validation: PASS" || { echo "== foundation non-conformal validation: FAIL"; exit 1; }
