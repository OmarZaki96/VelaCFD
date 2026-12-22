#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Mesh-motion point boundary conditions against OpenFOAM v1912: a 2-D
# square box (pimpleFoam, laminar) around a square body whose points are
# moved by the condition under test, 20 steps of 1e-3 s, the mesh moved by
# displacementLaplacian, velocityLaplacian or displacementComponentLaplacian
# (uniform diffusivity, PCG to 1e-14).
#
#   angDisp     angularOscillatingDisplacement (outer walls zeroFixedValue,
#               which v1912 registers in libsnappyHexMesh)
#   angVel      angularOscillatingVelocity (velocityLaplacian; p0 taken from
#               the points at the start)
#   angVelRestart  the same, OpenFOAM's run to 0.01 s continued to 0.02 s by
#               both codes (p0, value and the motion fields read back; the
#               control moves the p0 points written at 0.01 s)
#   oscVel      oscillatingVelocity
#   wave        waveDisplacement (cos(omega t - k.x) of the moving points)
#   tvu         timeVaryingUniformFixedValue (a vector table file)
#   tvuScalar   timeVaryingUniformFixedValue on pointDisplacementx
#               (displacementComponentLaplacian, a scalar table file)
#   uid         uniformInterpolatedDisplacement (a point field written at
#               0, 0.01 and 0.03, interpolated linearly in time)
#   slipNearest surfaceSlipDisplacement (projectMode nearest) on the outer
#               walls, onto an STL of the box with a bulged right side
#   slipNormal, slipPointNormal  the same on the right side alone
#               (projectMode fixedNormal and pointNormal)
#   sixDoF      sixDoFRigidBodyDisplacement (fluid force, g, spring, spin,
#               plane and axis constraints, Newmark, relaxation)
#   sixDoFRestart  the same continued from OpenFOAM's 0.01 s (state read
#               back from the condition)
#   sixDoFUncoupled  uncoupledSixDoFRigidBodyDisplacement (spring, damper)
#
# The fields of the last time are compared: the largest difference below
# 1e-8 times the largest value of the reference. Must-fail control: a
# changed coefficient in the VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/point_motion_bc_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: point_motion_bc_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE=${COMPARE:-$HERE/compare_fields.py}
echo "== OpenFOAM: $(command -v pimpleFoam), work dir: $WORK"

H='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'

# The box: x and y split at 0.35 and 0.65, the middle block left out (the
# body), 10 x 10 cells per block, one cell thick.
makeBase() {  # dir solver point-field point-class dims-time cell-field
    local c=$1
    rm -rf "$c" && mkdir -p "$c/system" "$c/constant" "$c/0"
    {
        echo "$H"
        echo "vertices ("
        for z in 0 0.1; do
            for y in 0 0.35 0.65 1; do
                for x in 0 0.35 0.65 1; do echo " ($x $y $z)"; done
            done
        done
        echo ");"
        echo "blocks ("
        for j in 0 1 2; do
            for i in 0 1 2; do
                [ "$i$j" = 11 ] && continue
                local a=$((j * 4 + i))
                echo " hex ($a $((a + 1)) $((a + 5)) $((a + 4)) $((a + 16)) $((a + 17)) $((a + 21)) $((a + 20))) (10 10 1) simpleGrading (1 1 1)"
            done
        done
        echo ");"
        cat <<'EOF'
boundary (
 walls { type wall; faces ((0 1 17 16) (1 2 18 17) (2 3 19 18) (3 7 23 19) (7 11 27 23) (11 15 31 27)
         (12 13 29 28) (13 14 30 29) (14 15 31 30) (0 4 20 16) (4 8 24 20) (8 12 28 24)); }
 body { type wall; faces ((5 6 22 21) (6 10 26 22) (9 10 26 25) (5 9 25 21)); }
 frontAndBack { type empty; faces (
   (0 4 5 1) (1 5 6 2) (2 6 7 3) (4 8 9 5) (6 10 11 7) (8 12 13 9) (9 13 14 10) (10 14 15 11)
   (16 17 21 20) (17 18 22 21) (18 19 23 22) (20 21 25 24) (22 23 27 26) (24 25 29 28) (25 26 30 29)
   (26 27 31 30)); }
);
EOF
    } > "$c/system/blockMeshDict"
    cat > "$c/system/controlDict" <<EOF
$H
application pimpleFoam; startFrom latestTime; startTime 0; stopAt endTime; endTime 0.02; deltaT 0.001;
writeControl timeStep; writeInterval 10; purgeWrite 0; writeFormat ascii; writePrecision 17;
writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;
EOF
    cat > "$c/system/fvSchemes" <<EOF
$H
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
    cat > "$c/system/fvSolution" <<EOF
$H
solvers {
 "(p|pFinal|pcorr|pcorrFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
 "(U|UFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
 "$6.*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; correctPhi yes; pRefCell 0; pRefValue 0; }
EOF
    local extra=""
    [ "$2" = displacementComponentLaplacian ] && extra="component x; applyPointLocation false;"
    cat > "$c/constant/dynamicMeshDict" <<EOF
$H
dynamicFvMesh   dynamicMotionSolverFvMesh;
motionSolverLibs (fvMotionSolvers);
motionSolver    $2;
${2}Coeffs { diffusivity uniform; $extra }
EOF
    printf '%s\ntransportModel Newtonian; nu 0.01;\n' "$H" > "$c/constant/transportProperties"
    printf '%s\nsimulationType laminar;\n' "$H" > "$c/constant/turbulenceProperties"
    cat > "$c/0/U" <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object U; }
dimensions [0 1 -1 0 0 0 0]; internalField uniform (0 0 0);
boundaryField {
    walls { type noSlip; }
    body { type movingWallVelocity; value uniform (0 0 0); }
    frontAndBack { type empty; }
}
EOF
    cat > "$c/0/p" <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions [0 2 -2 0 0 0 0]; internalField uniform 0;
boundaryField {
    walls { type zeroGradient; }
    body { type zeroGradient; }
    frontAndBack { type empty; }
}
EOF
    local zero="(0 0 0)"
    [ "$4" = pointScalarField ] && zero=0
    cat > "$c/0/$3" <<EOF
FoamFile { version 2.0; format ascii; class $4; object $3; }
dimensions [0 1 $5 0 0 0 0]; internalField uniform $zero;
boundaryField {
    walls { type fixedValue; value uniform $zero; }
    body { BODY }
    frontAndBack { type empty; }
}
EOF
}
setBody() {  # dir point-field condition
    python3 - "$1/0/$2" "$3" <<'EOF'
import sys
p, body = sys.argv[1], sys.argv[2]
s = open(p).read().replace("BODY", body)
open(p, "w").write(s)
EOF
}

cases=()  # "name|end|control-file|control-sed|fields|restart-mid"

c=$WORK/angDisp
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement "type angularOscillatingDisplacement; axis (0 0 2); origin (0.5 0.52 0);
        angle0 0.02; amplitude 0.2; omega 50; value uniform (0 0 0);"
sed -i 's/walls { type fixedValue; value uniform (0 0 0); }/walls { type zeroFixedValue; }/' "$c/0/pointDisplacement"
# v1912 registers zeroFixedValue in the snappyHexMesh library.
echo 'libs ("libsnappyHexMesh.so");' >> "$c/system/controlDict"
cases+=("angDisp|0.02|0/pointDisplacement|s/omega 50/omega 50.05/|U p phi meshPhi cellDisplacement pointDisplacement|")

for n in angVel angVelRestart; do
    c=$WORK/$n
    makeBase "$c" velocityLaplacian pointMotionU pointVectorField -1 cellMotionU
    setBody "$c" pointMotionU "type angularOscillatingVelocity; axis (0 0 1); origin (0.48 0.5 0);
        angle0 0.01; amplitude 0.2; omega 50; value uniform (0 0 0);"
done
cases+=("angVel|0.02|0/pointMotionU|s/amplitude 0.2/amplitude 0.2002/|U p phi meshPhi cellMotionU pointMotionU|")
cases+=("angVelRestart|0.02|0.01/pointMotionU|/^ *p0 /,/^)/ s/^(0.34999999999999998 0.34999999999999998 0)/(0.3502 0.35 0)/|U p phi meshPhi cellMotionU pointMotionU|0.01")

c=$WORK/oscVel
makeBase "$c" velocityLaplacian pointMotionU pointVectorField -1 cellMotionU
setBody "$c" pointMotionU "type oscillatingVelocity; amplitude (0.02 0.01 0); omega 50; value uniform (0 0 0);"
cases+=("oscVel|0.02|0/pointMotionU|s/omega 50/omega 50.05/|U p phi meshPhi cellMotionU pointMotionU|")

c=$WORK/wave
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement "type waveDisplacement; amplitude (0.01 0.005 0); omega 50; waveNumber (10 5 0);
        value uniform (0 0 0);"
cases+=("wave|0.02|0/pointDisplacement|s/omega 50/omega 50.05/|U p phi meshPhi cellDisplacement pointDisplacement|")

c=$WORK/tvu
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement 'type timeVaryingUniformFixedValue; file "$FOAM_CASE/constant/bodyMotion";
        outOfBounds clamp;'
echo "( (0 (0 0 0)) (0.01 (0.02 0.01 0)) (0.015 (0.025 0.02 0)) (1 (0.03 0.01 0)) )" > "$c/constant/bodyMotion"
cases+=("tvu|0.02|constant/bodyMotion|s/0.025 0.02/0.025 0.02002/|U p phi meshPhi cellDisplacement pointDisplacement|")

c=$WORK/tvuScalar
makeBase "$c" displacementComponentLaplacian pointDisplacementx pointScalarField 0 cellDisplacementx
setBody "$c" pointDisplacementx 'type timeVaryingUniformFixedValue; file "constant/bodyMotion";'
echo "( (0 0) (0.004 0.01) (0.012 -0.005) (0.03 0.02) )" > "$c/constant/bodyMotion"
cases+=("tvuScalar|0.02|constant/bodyMotion|s/0.03 0.02/0.03 0.02002/|U p phi meshPhi cellDisplacementx pointDisplacementx|")

c=$WORK/uid
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement "type uniformInterpolatedDisplacement; field bodyDisp; interpolationScheme linear;
        value uniform (0 0 0);"
sed -i 's/startFrom latestTime/startFrom startTime/' "$c/system/controlDict"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "uid: blockMesh failed"; exit 1; }
# bodyDisp at 0 (zero), 0.01 (the body's fixedValue, a uniform shift) and
# 0.03 (calculated: a rotation-like field over every point, the body taking
# its points' values), so the run interpolates 0..0.01 and 0.01..0.03.
python3 - "$c" <<'PYEOF'
import re, sys
c = sys.argv[1]
txt = open(c + "/constant/polyMesh/points").read()
pts = re.findall(r"\(([-0-9.e]+) ([-0-9.e]+) ([-0-9.e]+)\)", txt[txt.index("(") + 1:])
head = "FoamFile { version 2.0; format ascii; class pointVectorField; object bodyDisp; }\ndimensions [0 1 0 0 0 0 0];\n"
def write(t, internal, body):
    import os
    os.makedirs(f"{c}/{t}", exist_ok=True)
    open(f"{c}/{t}/bodyDisp", "w").write(head + f"internalField {internal};\nboundaryField {{\n"
        f" walls {{ type fixedValue; value uniform (0 0 0); }}\n body {{ {body} }}\n frontAndBack {{ type empty; }}\n}}\n")
write("0", "uniform (0 0 0)", "type fixedValue; value uniform (0 0 0);")
write("0.01", "uniform (0 0 0)", "type fixedValue; value uniform (0.02 0.01 0);")
vals = " ".join(f"({0.08 * (float(y) - 0.5):.12g} {-0.06 * (float(x) - 0.5):.12g} 0)" for x, y, z in pts)
write("0.03", f"nonuniform List<vector> {len(pts)}({vals})", "type calculated;")
PYEOF
cases+=("uid|0.02|0.01/bodyDisp|s/value uniform (0.02 0.01 0)/value uniform (0.02002 0.01 0)/|U p phi meshPhi cellDisplacement pointDisplacement|")

# surfaceSlipDisplacement: an STL of the box with its right side bulged out
# (x = 1 + 0.03 sin(pi y)); the body moves by oscillatingDisplacement.
writeStl() {  # file sides...
    python3 - "$@" <<'PYEOF'
import math, sys
path, sides = sys.argv[1], sys.argv[2:]
tris = []
zs = (-0.1, 0.2)
n = 20
def strip(f):
    for i in range(n):
        a, b = f(i / n), f((i + 1) / n)
        p = [(a[0], a[1], zs[0]), (b[0], b[1], zs[0]), (b[0], b[1], zs[1]), (a[0], a[1], zs[1])]
        tris.append((p[0], p[1], p[2])); tris.append((p[0], p[2], p[3]))
shapes = {"bottom": lambda s: (s, 0.0), "top": lambda s: (s, 1.0), "left": lambda s: (0.0, s),
          "bulge": lambda s: (1 + 0.03 * math.sin(math.pi * s), s)}
for side in sides: strip(shapes[side])
with open(path, "w") as f:
    f.write("solid s\n")
    for t in tris:
        f.write(" facet normal 0 0 0\n  outer loop\n")
        for q in t: f.write("   vertex %.12g %.12g %.12g\n" % q)
        f.write("  endloop\n endfacet\n")
    f.write("endsolid s\n")
PYEOF
}
# The box's right side as its own patch "right", open (p fixed): the
# slipping wall changes the volume.
splitRight() {
    python3 - "$1" <<'PYEOF'
import sys
c = sys.argv[1]
b = open(c + "/system/blockMeshDict").read()
b = b.replace(" (3 7 23 19) (7 11 27 23) (11 15 31 27)", "")
b = b.replace(" body {", " right { type wall; faces ((3 7 23 19) (7 11 27 23) (11 15 31 27)); }\n body {")
open(c + "/system/blockMeshDict", "w").write(b)
for f, e in (("0/U", "right { type pressureInletOutletVelocity; value uniform (0 0 0); }"),
             ("0/p", "right { type fixedValue; value uniform 0; }")):
    t = open(c + "/" + f).read().replace("    body {", "    " + e + "\n    body {", 1)
    open(c + "/" + f, "w").write(t)
PYEOF
}
for n in slipNearest slipNormal slipPointNormal; do
    c=$WORK/$n
    makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
    setBody "$c" pointDisplacement "type oscillatingDisplacement; amplitude (0.03 0.02 0); omega 60; value uniform (0 0 0);"
    mkdir -p "$c/constant/triSurface"
    # p has a fixed level here, so the reference cell is unread.
    sed -i 's/ pRefCell 0; pRefValue 0;//' "$c/system/fvSolution"
done
c=$WORK/slipNearest
writeStl "$c/constant/triSurface/box.stl" bottom top left bulge
# Open walls (p fixed), as the slipping walls change the volume.
sed -i 's/walls { type noSlip; }/walls { type pressureInletOutletVelocity; value uniform (0 0 0); }/' "$c/0/U"
sed -i 's/walls { type zeroGradient; }/walls { type fixedValue; value uniform 0; }/' "$c/0/p"
sed -i 's/walls { type fixedValue; value uniform (0 0 0); }/walls { type surfaceSlipDisplacement; geometry { box.stl { type triSurfaceMesh; } }\n        projectMode nearest; projectDirection (0 0 0); }/' "$c/0/pointDisplacement"
cases+=("slipNearest|0.02|0/pointDisplacement|s/omega 60/omega 60.05/|U p phi meshPhi cellDisplacement pointDisplacement|")
for n in slipNormal slipPointNormal; do
    c=$WORK/$n
    splitRight "$c"
    writeStl "$c/constant/triSurface/bulge.stl" bulge
    mode=fixedNormal
    [ $n = slipPointNormal ] && mode=pointNormal
    sed -i "s/    body {/    right { type surfaceSlipDisplacement; geometry { bulge.stl { type triSurfaceMesh; } }\n        projectMode $mode; projectDirection (1 0 0); }\n    body {/" "$c/0/pointDisplacement"
    cases+=("$n|0.02|0/pointDisplacement|s/omega 60/omega 60.05/|U p phi meshPhi cellDisplacement pointDisplacement|")
done

# sixDoFRigidBodyDisplacement: the body (mass 0.5, g in the condition,
# a spring, an initial spin, kept in the plane) moved by the fluid force on
# it; uncoupledSixDoFRigidBodyDisplacement: no fluid force and no gravity
# (v1912 looks g up where no solver registers it), an initial velocity and
# spin with a spring and a damper.
body='centreOfMass (0.5 0.5 0.05); momentOfInertia (0.01 0.01 0.01); mass 0.5;
        accelerationRelaxation 0.8; solver { type Newmark; }
        constraints { plane { sixDoFRigidBodyMotionConstraint plane; normal (0 0 1); }
                      axis { sixDoFRigidBodyMotionConstraint axis; axis (0 0 1); } }'
spring='spring { sixDoFRigidBodyMotionRestraint linearSpring; anchor (0.5 0.9 0.05); refAttachmentPt (0.5 0.6 0.05);
            stiffness 50; damping 0.5; restLength 0.25; }'
c=$WORK/sixDoF
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement "type sixDoFRigidBodyDisplacement; $body rho rhoInf; rhoInf 1; g (0 -9.81 0);
        angularMomentum (0 0 0.002); restraints { $spring } value uniform (0 0 0);"
echo 'libs ("libsixDoFRigidBodyMotion.so");' >> "$c/system/controlDict"
cases+=("sixDoF|0.02|0/pointDisplacement|s/stiffness 50;/stiffness 50.5;/|U p phi meshPhi cellDisplacement pointDisplacement|")
c=$WORK/sixDoFRestart
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement "type sixDoFRigidBodyDisplacement; $body rho rhoInf; rhoInf 1; g (0 -9.81 0);
        angularMomentum (0 0 0.002); restraints { $spring } value uniform (0 0 0);"
echo 'libs ("libsixDoFRigidBodyMotion.so");' >> "$c/system/controlDict"
# OpenFOAM's run to 0.01 continued by both codes from the state it wrote
# into the condition (and initialPoints).
cases+=("sixDoFRestart|0.02|0.01/pointDisplacement|s/stiffness *50;/stiffness 50.5;/|U p phi meshPhi cellDisplacement pointDisplacement|0.01")
c=$WORK/sixDoFUncoupled
makeBase "$c" displacementLaplacian pointDisplacement pointVectorField 0 cellDisplacement
setBody "$c" pointDisplacement "type uncoupledSixDoFRigidBodyDisplacement; $body velocity (0.3 0.1 0);
        angularMomentum (0 0 0.004); restraints { $spring damper { sixDoFRigidBodyMotionRestraint linearDamper; coeff 2; } }
        value uniform (0 0 0);"
echo 'libs ("libsixDoFRigidBodyMotion.so");' >> "$c/system/controlDict"
cases+=("sixDoFUncoupled|0.02|0/pointDisplacement|s/coeff 2;/coeff 2.02;/|U p phi meshPhi cellDisplacement pointDisplacement|")

# --- run and compare -------------------------------------------------------------------
fail=0
for entry in "${cases[@]}"; do
    IFS="|" read -r name t ctlFile ctlSed fields mid <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "$name: blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }
    v="${c}_vela"
    rm -rf "$v" "${v}_control"
    if [ -n "$mid" ]; then
        # OpenFOAM's run to the middle time; both codes continue from it.
        foamDictionary -entry endTime -set "$mid" "$c/system/controlDict" >/dev/null
        (cd "$c" && pimpleFoam > log.pimpleFoam.1 2>&1) || { echo "$name: pimpleFoam failed"; tail "$c/log.pimpleFoam.1"; exit 1; }
        foamDictionary -entry endTime -set "$t" "$c/system/controlDict" >/dev/null
        if [ "$name" = angVelRestart ]; then
            grep -q "^p0" "$c/$mid/pointMotionU" || grep -q " p0 " "$c/$mid/pointMotionU" ||
                { echo "$name: OpenFOAM wrote no p0"; fail=1; }
        fi
    fi
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && pimpleFoam > log.pimpleFoam 2>&1) || { echo "$name: pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name (t = $t${mid:+, restarted at $mid})"
    python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $fields || fail=1
    sed -i "$ctlSed" "${v}_control/$ctlFile"
    if cmp -s "${v}_control/$ctlFile" "$c/$ctlFile"; then echo "  control edit did not apply: $ctlSed"; fail=1; fi
    "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" = 0 ]; then echo "== all point mesh-motion condition cases passed"; else echo "== FAILED"; exit 1; fi
