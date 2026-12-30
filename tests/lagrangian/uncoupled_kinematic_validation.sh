#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of uncoupledKinematicParcelFoam (a kinematic cloud moved
# through a given compressible flow): VelaCFD (the `vela` command) against
# a real OpenFOAM installation. v1912 has no tutorial for it, so the gate
# builds one from the hopperInitialState tutorial (3300 glass beads, manual
# injection, collisions off, rebounding walls) with a compressible carrier:
# hePsiThermo air (Sutherland viscosity), and nonuniform U, T and p written
# from the cell centres, so rho = psi p and thermo:mu vary from cell to cell.
# Parcels are matched by origId and every one is compared (position,
# velocity, diameter, age); the carrier fields written must be equal too.
#
# Cases:
#   laminar   no dispersion, to 0.1 s; also two patchPostProcessing
#             cloud functions, whose .post files must be identical
#   kEpsilon  stochasticDispersionRAS with nonuniform k and epsilon (random
#             numbers: the cloud's Random), to 0.1 s
#   kOmegaSST the same with k and omega (epsilon = betaStar k omega)
#   gradient  kEpsilon with gradientDispersionRAS (along -grad(k))
#   restart   kEpsilon restarted at 0.05 s from OpenFOAM's output, to 0.1 s
#   dym       gradient as uncoupledKinematicParcelDyMFoam with the whole
#             mesh rotating (solidBody rotatingMotion), to 0.05 s: tracking
#             through moving tets, grad(k) on the moved mesh, positions of
#             a non-colliding cloud written in the new geometry
#   parallel  laminar plus facePostProcessing on 2 processors against
#             OpenFOAM -parallel (MPIRUN overrides the launcher)
#
# Must-fail control: laminar with the Sutherland coefficient As changed by
# 0.1% in the VelaCFD copy (the carrier viscosity); it must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/uncoupled_kinematic_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: uncoupled_kinematic_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
# postProcess reads function objects, which the Ubuntu v1912 package aborts
# on (dictionary::digest); see tests/functionObjects/openfoam_validation.sh.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
command -v uncoupledKinematicParcelFoam >/dev/null ||
    { echo "OpenFOAM is not sourced (uncoupledKinematicParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_CLOUD_TOL:-1e-9}

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/icoUncoupledKinematicParcelFoam/hopper/hopperInitialState"
echo "== OpenFOAM: $(command -v uncoupledKinematicParcelFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

# makeCase <name> <turbulence: laminar|kEpsilon|kOmegaSST> [dispersion model]
makeCase() {
    local d="$WORK/$1" turb=$2 disp=${3:-stochasticDispersionRAS}
    rm -rf "${WORK:?}/${1:?}"
    cp -r "$TUT" "$d"
    chmod -R u+w "$d"
    rm -rf "$d"/log.* "$d/constant/polyMesh" "$d/constant/transportProperties"
    (cd "$d" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed in $d"; exit 1; }
    edit "$d/system/controlDict" "re.sub(r'\napplication\s+[^;]*;', '\napplication uncoupledKinematicParcelFoam;', s)"
    edit "$d/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.1;', s)"
    edit "$d/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.05;', s)"
    edit "$d/system/controlDict" "re.sub(r'\nwritePrecision\s+[^;]*;', '\nwritePrecision 15;', s)"
    local cp="$d/constant/kinematicCloudProperties"
    edit "$cp" "re.sub(r'collisionModel\s+\w+;', 'collisionModel none;', s)"
    edit "$cp" "re.sub(r'patchInteractionModel\s+none;', \
        'patchInteractionModel standardWallInteraction;\\n    standardWallInteractionCoeffs { type rebound; e 0.97; mu 0.09; }', s)"
    # The carrier viscosity is the thermo's: thermo:mu.
    edit "$cp" "re.sub(r'\n(\s*)mu(\s+)cell;', r'\n\1thermo:mu\2cell;', s)"
    [ "$turb" = laminar ] || edit "$cp" "re.sub(r'dispersionModel\s+none;', 'dispersionModel $disp;', s)"
    # grad(k) of gradientDispersionRAS.
    edit "$d/system/fvSchemes" "re.sub(r'(gradSchemes\s*\{\s*default\s+)none;', r'\g<1>Gauss linear;', s)"
    cat > "$d/constant/thermophysicalProperties" <<'TP'
FoamFile { version 2.0; format ascii; class dictionary; object thermophysicalProperties; }
thermoType
{
    type            hePsiThermo;
    mixture         pureMixture;
    transport       sutherland;
    thermo          hConst;
    equationOfState perfectGas;
    specie          specie;
    energy          sensibleEnthalpy;
}
mixture
{
    specie         { molWeight 28.9; }
    thermodynamics { Cp 1007; Hf 0; }
    transport      { As 1.4792e-06; Ts 116; }
}
TP
    if [ "$turb" != laminar ]; then
        cat > "$d/constant/turbulenceProperties" <<TP
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType RAS;
RAS { RASModel $turb; turbulence on; printCoeffs on; }
TP
        # kOmegaSST's constructor looks up the wall distance method.
        echo 'wallDist { method meshWave; }' >> "$d/system/fvSchemes"
    fi
    (cd "$d" && LD_PRELOAD="$PRELOAD" postProcess -func writeCellCentres -time 0 > log.cellCentres 2>&1) ||
        { echo "writeCellCentres failed in $d"; tail "$d/log.cellCentres"; exit 1; }
    python3 - "$d" "$turb" <<'PY'
import math, re, sys
d, turb = sys.argv[1], sys.argv[2]
s = open(d + "/0/C").read()
m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*\d+\s*\((.*?)\n\)", s, re.S)
C = [tuple(map(float, t)) for t in re.findall(r"\(([^ ]+) ([^ ]+) ([^ )]+)\)", m.group(1))]
def write(name, cls, dims, vals, bnd):
    kind = "vector" if cls == "volVectorField" else "scalar"
    open(d + "/0/" + name, "w").write(
        "FoamFile { version 2.0; format ascii; class %s; object %s; }\ndimensions %s;\n"
        "internalField nonuniform List<%s> %d\n(\n%s\n);\nboundaryField\n{\n%s\n}\n"
        % (cls, name, dims, kind, len(vals), "\n".join(vals), bnd))
walls = "outlet { type zeroGradient; } walls { type %s; %s } frontAndBack { type %s; %s }"
write("U", "volVectorField", "[0 1 -1 0 0 0 0]",
      ["(%.12g %.12g 0)" % (0.4 * math.sin(20 * y) + 0.1, -0.3 * math.cos(15 * x)) for x, y, z in C],
      walls % ("noSlip", "", "noSlip", ""))
write("T", "volScalarField", "[0 0 0 1 0 0 0]", ["%.12g" % (300 + 500 * x + 130 * y) for x, y, z in C],
      '".*" { type zeroGradient; }')
write("p", "volScalarField", "[1 -1 -2 0 0 0 0]", ["%.12g" % (1e5 + 2e4 * y) for x, y, z in C],
      '".*" { type zeroGradient; }')
if turb != "laminar":
    write("k", "volScalarField", "[0 2 -2 0 0 0 0]",
          ["%.12g" % (0.01 + 0.05 * abs(math.sin(30 * x * y + 1))) for x, y, z in C],
          walls % ("kqRWallFunction", "value uniform 0.01;", "kqRWallFunction", "value uniform 0.01;"))
    eps = [0.02 + 0.3 * abs(math.cos(10 * x + 7 * y)) for x, y, z in C]
    if turb == "kOmegaSST":
        write("omega", "volScalarField", "[0 0 -1 0 0 0 0]", ["%.12g" % (e * 40) for e in eps],
              walls % ("omegaWallFunction", "value uniform 1;", "omegaWallFunction", "value uniform 1;"))
    else:
        write("epsilon", "volScalarField", "[0 2 -3 0 0 0 0]", ["%.12g" % e for e in eps],
              walls % ("epsilonWallFunction", "value uniform 0.02;", "epsilonWallFunction", "value uniform 0.02;"))
    for f, t, dims in (("nut", "nutkWallFunction", "[0 2 -1 0 0 0 0]"),
                       ("alphat", "compressible::alphatWallFunction", "[1 -1 -1 0 0 0 0]")):
        open(d + "/0/" + f, "w").write(
            "FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\ndimensions %s;\n"
            "internalField uniform 0;\nboundaryField\n{\n%s\n}\n"
            % (f, dims, "outlet { type calculated; value uniform 0; } " +
               walls % (t, "value uniform 0;", t, "value uniform 0;")))
PY
    rm -f "$d"/0/C "$d"/0/Cx "$d"/0/Cy "$d"/0/Cz
}

fail=0
runOF() {
    (cd "$1" && uncoupledKinematicParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed in $1"; tail "$1/log.of"; exit 1; }
}
copyCase() {  # from-name to-name
    rm -rf "${WORK:?}/${2:?}"
    mkdir "$WORK/$2"
    cp -r "$WORK/$1/0" "$WORK/$1/constant" "$WORK/$1/system" "$WORK/$2/"
}
runVela() {
    "$BUILD/vela" -strict -case "$1" > "$1/log.vela" 2>&1 || { echo "vela failed in $1"; tail -20 "$1/log.vela"; exit 1; }
}
compareCase() {  # name times...
    local name=$1 ok=1 t
    shift
    for t in "$@"; do
        echo "-- $name, t = $t"
        python3 "$COMPARE" "$WORK/$name/$t/lagrangian/kinematicCloud" \
            "$WORK/${name}_vela/$t/lagrangian/kinematicCloud" "$TOL" || ok=0
        python3 "$FIELDS" "$WORK/$name/$t" "$WORK/${name}_vela/$t" 1e-12 U T p rho phi || ok=0
    done
    python3 "$HERE/compare_cloud_log.py" "$WORK/$name/log.of" "$WORK/${name}_vela/log.vela" --tol 1e-9 || ok=0
    python3 "$HERE/compare_cloud_fn_fields.py" "$WORK/$name" "$WORK/${name}_vela" 1e-12 0 || ok=0
    [ "$ok" = 1 ] && echo "== $name: PASS" || { echo "== $name: FAIL"; fail=1; }
}

makeCase laminar laminar
makeCase kEpsilon kEpsilon
makeCase kOmegaSST kOmegaSST
makeCase gradient kEpsilon gradientDispersionRAS
# patchPostProcessing in the laminar case: the beads' state at every hit of
# the walls (all properties, 20 per write) and of the walls and the empty
# front and back (a regular-expression patch list and a field filter), plus
# particleTracks (every third face crossing, at most 4 samples per parcel)
# and the field-writing ones: voidFraction (kinematicCloudTheta),
# particleErosion (kinematicCloudQ) and patchCollisionDensity, and two
# particleCollectors (polygons, concentric circle sectors).
edit "$WORK/laminar/constant/kinematicCloudProperties" "re.sub(r'cloudFunctions\s*\{\s*\}', '''cloudFunctions
{
    ppA { type patchPostProcessing; maxStoredParcels 20; patches ( walls ); }
    ppB { type patchPostProcessing; maxStoredParcels 100; fields (position \"U.*\" d nParticle); patches ( \"w.*\" frontAndBack ); }
    tracks { type particleTracks; trackInterval 3; maxSamples 4; resetOnWrite yes; }
    voidFraction1 { type voidFraction; }
    erosion { type particleErosion; patches ( walls ); p 5.4e8; }
    collisions { type patchCollisionDensity; }
    halves { type particleCollector; mode polygon; normal (0 1 0); negateParcelsOppositeNormal yes; removeCollected no; surfaceFormat vtk; resetOnWrite no; log yes;
        polygons ( ((0 0.25 -0.01) (0.15 0.25 -0.01) (0.15 0.25 0.02) (0 0.25 0.02)) ((0.15 0.25 -0.01) (0.3 0.25 -0.01) (0.3 0.25 0.02) (0.15 0.25 0.02)) ); }
    rings { type particleCollector; mode concentricCircle; origin (0.15 0.3 0.003); radius (0.05 0.1 0.2); nSector 3; refDir (1 0 0); normal (0 1 0);
        negateParcelsOppositeNormal no; removeCollected no; surfaceFormat vtk; resetOnWrite yes; log yes; }
}''', s)"
# particleCollector in the kEpsilon case (and its restart): a single-sector
# circle (its reference direction drawn from the cloud's random numbers,
# which the dispersion model then continues), and polygons with their own
# normals for injector 0's parcels only.
edit "$WORK/kEpsilon/constant/kinematicCloudProperties" "re.sub(r'cloudFunctions\s*\{\s*\}', '''cloudFunctions
{
    quadrants { type particleCollector; mode concentricCircle; origin (0.15 0.2 0.003); radius (0.03 0.08 0.3); nSector 1; normal (0 1 0);
        negateParcelsOppositeNormal yes; removeCollected no; surfaceFormat vtk; formatOptions { vtk { format ascii; precision 10; } } resetOnWrite no; log yes; }
    plates { type particleCollector; mode polygonWithNormal; parcelType 0; negateParcelsOppositeNormal no; removeCollected no; surfaceFormat none; resetOnWrite yes; log yes;
        polygons ( ( ((0 0.3 -0.01) (0.1 0.3 -0.01) (0.1 0.3 0.02) (0 0.3 0.02)) (0 -2 0) ) ( ((0.1 0.3 -0.01) (0.3 0.3 -0.01) (0.2 0.3 0.02) (0.1 0.3 0.02) (0.05 0.3 0.01)) (0 1 0) ) ); }
}''', s)"
for c in laminar kEpsilon kOmegaSST gradient; do
    copyCase "$c" "${c}_vela"
done
copyCase gradient dym
cat > "$WORK/dym/constant/dynamicMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
solver solidBody;
solidBodyCoeffs
{
    solidBodyMotionFunction rotatingMotion;
    rotatingMotionCoeffs { origin (0.15 0.25 0); axis (0 0 1); omega 8; }
}
EOF
edit "$WORK/dym/system/controlDict" "re.sub(r'\napplication\s+[^;]*;', '\napplication uncoupledKinematicParcelDyMFoam;', s)"
edit "$WORK/dym/system/controlDict" "re.sub(r'\nendTime\s+[^;]*;', '\nendTime 0.05;', s)"
edit "$WORK/dym/system/controlDict" "re.sub(r'\nwriteInterval\s+[^;]*;', '\nwriteInterval 0.025;', s)"
copyCase dym dym_vela
copyCase laminar control
edit "$WORK/control/constant/thermophysicalProperties" "s.replace('As 1.4792e-06', 'As 1.48068e-06')"

for c in laminar kEpsilon kOmegaSST gradient; do
    runOF "$WORK/$c"
    runVela "$WORK/${c}_vela"
done
grep -q "^VelaCFD .* vela (uncoupledKinematicParcelFoam)" "$WORK/laminar_vela/log.vela" ||
    { echo "vela did not run uncoupledKinematicParcelFoam"; fail=1; }
grep -q "Selecting dispersion model stochasticDispersionRAS" "$WORK/kEpsilon/log.of" ||
    { echo "kEpsilon case: OpenFOAM did not select the dispersion model"; fail=1; }
runVela "$WORK/control"
(cd "$WORK/dym" && uncoupledKinematicParcelDyMFoam > log.of 2>&1) || { echo "OpenFOAM failed in dym"; tail "$WORK/dym/log.of"; exit 1; }
runVela "$WORK/dym_vela"

# GPU builds compare the tracks to 1e-12 instead of exactly: their parcel
# positions are ulps off (laminar tracks 9.6e-15 relative on an RTX 4090,
# 2026-12-30, well inside the clouds' TOL), and the tracks sample them.
postTol=0
grep -q "(cuda backend)" "$WORK/laminar_vela/log.vela" && postTol=1e-12
compareCase laminar 0.05 0.1
python3 "$HERE/compare_cloud_fn_fields.py" "$WORK/laminar" "$WORK/laminar_vela" 1e-12 6 >/dev/null ||
    { echo "laminar: the cloud function fields are missing"; fail=1; }
python3 "$HERE/compare_post.py" "$WORK/laminar" "$WORK/laminar_vela" "$postTol" 100 || fail=1
compareCase kEpsilon 0.05 0.1
python3 "$HERE/compare_post.py" "$WORK/kEpsilon" "$WORK/kEpsilon_vela" "$postTol" 5 || fail=1
compareCase kOmegaSST 0.05 0.1
compareCase gradient 0.05 0.1
compareCase dym 0.025 0.05

# Restart from OpenFOAM's 0.05 s output.
for c in restart restart_vela; do
    rm -rf "${WORK:?}/${c:?}"
    mkdir "$WORK/$c"
    cp -r "$WORK/kEpsilon/0" "$WORK/kEpsilon/0.05" "$WORK/kEpsilon/constant" "$WORK/kEpsilon/system" "$WORK/$c/"
    edit "$WORK/$c/system/controlDict" "re.sub(r'\nstartFrom\s+[^;]*;', '\nstartFrom latestTime;', s)"
done
runOF "$WORK/restart"
runVela "$WORK/restart_vela"
compareCase restart 0.1
python3 "$HERE/compare_post.py" "$WORK/restart" "$WORK/restart_vela" "$postTol" 2 || fail=1

# Decomposed: the laminar case (all its cloud functions) plus two
# facePostProcessing objects on faceZones (a plane the beads fall through
# and the faces between the processors; faces1 also writes the zone
# surfaces, merged across the processors on the master), on 2 processors
# (simple 2 1 1)
# against OpenFOAM -parallel: each processor's parcels and tracks, the
# reconstructed fields and cloud-function fields, and the post-processing
# files the master gathers (patchPostProcessing, particleCollector,
# facePostProcessing).
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
copyCase laminar parallel
edit "$WORK/parallel/constant/kinematicCloudProperties" "s.replace('cloudFunctions\n{', '''cloudFunctions
{
    faces1 { type facePostProcessing; surfaceFormat vtk; resetOnWrite no; log yes; faceZones (plane split); }
    faces2 { type facePostProcessing; surfaceFormat none; resetOnWrite yes; log yes; faceZones (split); }''', 1)"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
    > "$WORK/parallel/system/decomposeParDict"
(cd "$WORK/parallel" && decomposePar > log.decomposePar0 2>&1) || { echo "decomposePar failed"; exit 1; }
python3 "$HERE/hopper_face_zones.py" "$WORK/parallel" "$WORK/parallel/processor0/constant/polyMesh"
rm -rf "$WORK/parallel/processor"*
copyCase parallel parallel_vela
(cd "$WORK/parallel" && decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 2 uncoupledKinematicParcelFoam -parallel > log.of 2>&1 < /dev/null &&
    reconstructPar > log.reconstructPar 2>&1) || { echo "OpenFOAM -parallel failed"; tail "$WORK/parallel/log.of"; exit 1; }
(cd "$WORK/parallel_vela" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
    $MPIRUN -np 2 "$BUILD/vela" -parallel -strict -case "$WORK/parallel_vela" > log.vela 2>&1 < /dev/null &&
    "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
    { echo "vela -parallel failed"; tail -20 "$WORK/parallel_vela/log.vela"; exit 1; }
ok=1
for t in 0.05 0.1; do
    for p in 0 1; do
        echo "-- parallel, processor$p, t = $t"
        python3 "$COMPARE" "$WORK/parallel/processor$p/$t/lagrangian/kinematicCloud" \
            "$WORK/parallel_vela/processor$p/$t/lagrangian/kinematicCloud" "$TOL" || ok=0
    done
    python3 "$FIELDS" "$WORK/parallel/$t" "$WORK/parallel_vela/$t" 1e-12 U T p rho phi || ok=0
done
# The decomposed tracks: as the serial ones (2.2e-15 relative on the GPU).
for p in 0 1; do
    python3 "$HERE/compare_post.py" "$WORK/parallel/processor$p" "$WORK/parallel_vela/processor$p" "$postTol" 1 || ok=0
done
# reconstructPar gathers the tracks clouds into the case too (both codes).
python3 "$HERE/compare_post.py" "$WORK/parallel" "$WORK/parallel_vela" "$postTol" 100 || ok=0
python3 "$HERE/compare_cloud_fn_fields.py" "$WORK/parallel" "$WORK/parallel_vela" 1e-12 8 || ok=0
for f in faces1/0/facePostProcessing_plane.dat faces1/0/facePostProcessing_split.dat \
    faces2/0/facePostProcessing_split.dat; do
    cmp "$WORK/parallel/postProcessing/lagrangian/kinematicCloud/$f" \
        "$WORK/parallel_vela/postProcessing/lagrangian/kinematicCloud/$f" || { echo "  $f differs"; ok=0; }
done
grep -q "^0.1	0.0[1-9]" "$WORK/parallel/postProcessing/lagrangian/kinematicCloud/faces1/0/facePostProcessing_plane.dat" ||
    { echo "  facePostProcessing: no mass crossed the plane (the check would be empty)"; ok=0; }
[ "$ok" = 1 ] && echo "== parallel: PASS" || { echo "== parallel: FAIL"; fail=1; }

echo "-- must-fail control (Sutherland As changed by 0.1%)"
if python3 "$COMPARE" "$WORK/laminar/0.1/lagrangian/kinematicCloud" "$WORK/control/0.1/lagrangian/kinematicCloud" \
    "$TOL" >/dev/null; then
    echo "== control: the perturbed run PASSED the comparison (the gate cannot detect a change): FAIL"
    fail=1
else
    echo "== control: detected (as it must be)"
fi

[ "$fail" = 0 ] && echo "== uncoupledKinematicParcelFoam validation: PASS" ||
    { echo "== uncoupledKinematicParcelFoam validation: FAIL"; exit 1; }
