#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gates for overInterDyMFoam (interFoam on overset meshes):
# VelaCFD (`vela`) against a real OpenFOAM v1912 overInterDyMFoam on the
# twoSimpleRotors tutorial (blockMesh + topoSet + subsetMesh + setFields: two
# counter-rotating rotor meshes, cellVolumeWeight interpolation, a
# water/air interface crossing both rotors and the background):
#   twoSimpleRotorsLaminar   laminar, the tutorial's PIMPLE loop (2 outer
#                            correctors, 3 pressure correctors, MULESCorr with
#                            3 alpha correctors and 2 subcycles), 3 steps
#   twoSimpleRotorsSymmetry  as twoSimpleRotorsLaminar with the outer
#                            walls a symmetry patch
#   twoSimpleRotorsExplicit  laminar, explicit MULES (MULESCorr no) with 3
#                            alpha correctors and 1 outer corrector, 3 steps
#   twoSimpleRotorsTutorial  the tutorial's kEpsilon and its time-step
#                            control (maxCo 1.5, maxAlphaCo 2) for 0.03 s,
#                            its probes function object; the time-step
#                            sequence must be identical
#   floatingBodyTutorial     a six-DoF floating box on its own overset mesh
#                            (coarsened), the tutorial's settings to 0.1 s
#   floatingBodyWithSpringTutorial  the box on a linear spring, plane
#                            constraint, a drivenLinearMotion zone and
#                            variableHeightFlowRate patches, to 0.1 s
#   hullPropellerRudder      rigidBodyMotion: a floating hull with propeller
#                            and rudder child bodies (prescribedRotation) on
#                            nested overset zones, to 0.05 s
# All cases tighten the linear solvers (PBiCGStab/DILU to 1e-15, relTol 0)
# and compare alpha.water, p_rgh, p, U, phi and the overset fields
# (cellTypes, zoneID) to 1e-8 of their largest reference values (the
# turbulence fields too in the tutorial case); the codes agree to ~1e-11.
# VelaCFD runs with -strict.
#
# Must-fail controls: each comparison is repeated with the first rotor's
# angular velocity (floatingBody: the body's density; hullPropellerRudder:
# the hull's mass) raised by 0.1% in the
# VelaCFD copy, and must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/multiphase/over_inter_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: over_inter_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v overInterDyMFoam >/dev/null || { echo "OpenFOAM is not sourced (overInterDyMFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/multiphase/overInterDyMFoam/twoSimpleRotors" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v overInterDyMFoam), tutorials: $TUT, work dir: $WORK"

# Ubuntu's v1912 package aborts in dictionary::digest() (SHA1 stream); a
# one-function shim library replaces it.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }

# The mesh and the initial fields (the tutorial's Allrun.pre), made once.
MESH="$WORK/mesh"
rm -rf "$MESH"
cp -r "$TUT/multiphase/overInterDyMFoam/twoSimpleRotors" "$MESH"
chmod -R u+w "$MESH"
(cd "$MESH" && of blockMesh > log.blockMesh 2>&1 && of topoSet > log.topoSet1 2>&1 &&
    of subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && of topoSet > log.topoSet2 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && of setFields > log.setFields 2>&1) ||
    { echo "mesh generation failed"; tail "$MESH"/log.*; exit 1; }

# newCase dst: the prepared case with tight linear solvers and full-precision
# output.
newCase() {
    local c=$1
    rm -rf "$c"
    mkdir -p "$c"
    cp -r "$MESH/0" "$MESH/constant" "$MESH/system" "$c/"
    tightenCase "$c"
}

# tightenCase dst: tight linear solvers and full-precision output.
tightenCase() {
    local c=$1
    fd -entry startFrom -set startTime "$c/system/controlDict"
    fd -entry writePrecision -set 17 "$c/system/controlDict"
    fd -entry timePrecision -set 10 "$c/system/controlDict"
    local tight='{ solver PBiCGStab; preconditioner DILU; tolerance 1e-15; relTol 0; maxIter 5000; }'
    for k in p_rgh p_rghFinal pcorr pcorrFinal; do
        fd -entry "solvers/$k" -set "$tight" "$c/system/fvSolution"
    done
    fd -entry 'solvers/"(U|k|epsilon).*"' -set "$tight" "$c/system/fvSolution"
    for k in solver smoother preconditioner tolerance relTol; do
        fd -entry "solvers/\"alpha.water.*\"/$k" -remove "$c/system/fvSolution" || true
    done
    for e in "solver PBiCGStab" "preconditioner DILU" "tolerance 1e-15" "relTol 0"; do
        fd -entry "solvers/\"alpha.water.*\"/${e% *}" -add "${e#* }" "$c/system/fvSolution"
    done
}

# strictCase dst endTime: laminar, fixed 1 ms steps, every step written.
strictCase() {
    local c=$1
    newCase "$c"
    fd -entry endTime -set "$2" "$c/system/controlDict"
    fd -entry deltaT -set 0.001 "$c/system/controlDict"
    fd -entry adjustTimeStep -set no "$c/system/controlDict"
    fd -entry writeControl -set timeStep "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry functions -remove "$c/system/controlDict"
    fd -entry simulationType -set laminar "$c/constant/turbulenceProperties"
    rm -f "$c/0/k" "$c/0/epsilon" "$c/0/nut"
    fd -entry 'solvers/"(U|k|epsilon).*"' -remove "$c/system/fvSolution"
    fd -entry 'divSchemes/div(phi,k)' -remove "$c/system/fvSchemes"
    fd -entry 'divSchemes/div(phi,epsilon)' -remove "$c/system/fvSchemes"
}

cases=()
declare -A extraFields=()

c="$WORK/twoSimpleRotorsLaminar"
strictCase "$c" 0.003
cases+=("twoSimpleRotorsLaminar 0.003")

# A symmetry wall: HbyA is a copy of U assigned rAU*H, so the symmetry
# condition evaluates and carries no normal flux.
c="$WORK/twoSimpleRotorsSymmetry"
strictCase "$c" 0.003
python3 "$HERE/../solvers/make_symmetry_patch.py" "$c" walls
cases+=("twoSimpleRotorsSymmetry 0.003")

c="$WORK/twoSimpleRotorsExplicit"
strictCase "$c" 0.003
fd -entry 'solvers/"alpha.water.*"/MULESCorr' -set no "$c/system/fvSolution"
fd -entry PIMPLE/nOuterCorrectors -set 1 "$c/system/fvSolution"
cases+=("twoSimpleRotorsExplicit 0.003")

# The tutorial's settings: kEpsilon, maxCo/maxAlphaCo time-step control, the
# probes function object (the coded alphaVol one is dropped: it needs a
# compiler at run time).
c="$WORK/twoSimpleRotorsTutorial"
newCase "$c"
fd -entry endTime -set 0.03 "$c/system/controlDict"
fd -entry writeInterval -set 0.01 "$c/system/controlDict"
fd -entry functions/alphaVol -remove "$c/system/controlDict"
# v1912's probes never reads its name keyword (the output directory is the
# dictionary's name): -strict would report it.
fd -entry functions/probes/name -remove "$c/system/controlDict"
cases+=("twoSimpleRotorsTutorial 0.03")
extraFields[twoSimpleRotorsTutorial]="k epsilon nut"

# floatingBody: a six-DoF floating box on its own overset mesh (Newmark,
# line constraint), coarsened (background 20x20x18, body 10x10x12 before
# the subset), the tutorial's kEpsilon, PIMPLE loop and time-step control to
# 0.1 s. The codeStream moment of inertia becomes its value (codeStream needs
# a compiler at run time); the coded alphaVol function object is dropped.
# prepFloatingBody <tutorial> <work-dir> <momentOfInertia>: the tutorial's
# Allrun.pre on the coarsened meshes.
prepFloatingBody() {
    local fb=$2
    rm -rf "$fb"
    cp -r "$TUT/multiphase/overInterDyMFoam/$1" "$fb"
    chmod -R u+w "$fb"
    sed -i 's/(40 40 45)/(10 10 12)/' "$fb/floatingBody/system/blockMeshDict"
    sed -i 's/(80 80 70)/(20 20 18)/' "$fb/background/system/blockMeshDict"
    python3 - "$fb/background/constant/dynamicMeshDict" "$3" <<'PY2'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index("momentOfInertia")
j = s.index("{", i)
depth, k = 0, j
while True:
    if s[k] == "{":
        depth += 1
    elif s[k] == "}":
        depth -= 1
        if depth == 0:
            break
    k += 1
end = s.index(";", k) + 1
s = s[:i] + "momentOfInertia " + sys.argv[2] + ";" + s[end:]
open(p, "w").write(s)
PY2
    (cd "$fb/floatingBody" && of blockMesh > log.blockMesh 2>&1 && of topoSet > log.topoSet 2>&1 &&
        of subsetMesh -overwrite c0 -patch floatingObject > log.subsetMesh 2>&1) &&
        (cd "$fb/background" && of blockMesh > log.blockMesh 2>&1 &&
            of mergeMeshes . ../floatingBody -overwrite > log.mergeMeshes 2>&1 && of topoSet > log.topoSet 2>&1 &&
            rm -rf 0 && cp -r 0.orig 0 && of setFields > log.setFields 2>&1) ||
        { echo "$1 mesh generation failed"; tail "$fb"/*/log.*; exit 1; }
}
# mass/12 diag(Ly^2 + Lz^2, Lx^2 + Lz^2, Lx^2 + Ly^2), mass = 700*0.24*0.24*0.4
FB="$WORK/floatingBodyMesh"
prepFloatingBody floatingBody "$FB" "(0.29245440000000006 0.29245440000000006 0.1548288)"
c="$WORK/floatingBodyTutorial"
rm -rf "$c"
mkdir -p "$c"
cp -r "$FB/background/0" "$FB/background/constant" "$FB/background/system" "$c/"
tightenCase "$c"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
fd -entry functions/alphaVol -remove "$c/system/controlDict"
fd -entry functions/probes/name -remove "$c/system/controlDict"
cases+=("floatingBodyTutorial 0.1")
extraFields[floatingBodyTutorial]="k epsilon nut"

# floatingBodyWithSpring: the same box (rhoSolid 500) on a linear spring with
# a plane constraint, its overset zone carried by a drivenLinearMotion
# solidBody zone (the dynamicOversetFvMesh "solvers" list) and
# variableHeightFlowRate side patches; coarsened like floatingBody, the
# tutorial's kEpsilon and time-step control to 0.1 s.
FBS="$WORK/floatingBodyWithSpringMesh"
# mass = 500*0.24*0.24*0.4
prepFloatingBody floatingBodyWithSpring "$FBS" "(0.208896 0.208896 0.11059199999999998)"
c="$WORK/floatingBodyWithSpringTutorial"
rm -rf "$c"
mkdir -p "$c"
cp -r "$FBS/background/0" "$FBS/background/constant" "$FBS/background/system" "$c/"
tightenCase "$c"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
cases+=("floatingBodyWithSpringTutorial 0.1")
extraFields[floatingBodyWithSpringTutorial]="k epsilon nut"

# hullPropellerRudder: rigidBodyMotion with a body tree on nested overset
# zones, after the boatAndPropeller tutorial (too large to gate: ~600k
# cells): a floating hull (Pz, Ry) on its own zone, and a propeller (Rx) and
# a rudder (Ry) that are its children, each on a smaller zone inside the
# hull's, turned by prescribedRotation restraints (table and sine omega),
# Newmark with nIter 3. One blockMesh with four blocks, subsetMesh cuts the
# three bodies; the floatingBody tutorial's fields and kEpsilon, to 0.05 s.
# Many cells next to the child walls are acceptors, so the body forces see
# the interpolated velocity gradient.
c="$WORK/hullPropellerRudder"
rm -rf "$c"
mkdir -p "$c"
cp -r "$TUT/multiphase/overInterDyMFoam/floatingBody/background/0.orig" \
    "$TUT/multiphase/overInterDyMFoam/floatingBody/background/constant" \
    "$TUT/multiphase/overInterDyMFoam/floatingBody/background/system" "$c/"
chmod -R u+w "$c"
for f in "$c"/0.orig/*; do sed -i 's/^    floatingObject$/    "(hull|propeller|rudder)Wall"/' "$f"; done
python3 - "$c/0.orig/pointDisplacement" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
i = s.index("    sides\n")
j = s.index("    }\n", i) + 6
s = s[:i] + "".join(s[i:j].replace("sides", "overset%d" % k) for k in (1, 2, 3)) + s[j:]
open(p, "w").write(s)
PY
hdr='FoamFile { version 2.0; format ascii; class dictionary; object dict; }'
cat > "$c/system/blockMeshDict" <<EOF
$hdr
scale 1;
vertices
(
    (-0.2 -0.2 -0.2) (1.2 -0.2 -0.2) (1.2 1.2 -0.2) (-0.2 1.2 -0.2)
    (-0.2 -0.2 1) (1.2 -0.2 1) (1.2 1.2 1) (-0.2 1.2 1)
    (0.2 0.2 0.1) (0.8 0.2 0.1) (0.8 0.8 0.1) (0.2 0.8 0.1)
    (0.2 0.2 0.8) (0.8 0.2 0.8) (0.8 0.8 0.8) (0.2 0.8 0.8)
    (0.22 0.41 0.22) (0.37 0.41 0.22) (0.37 0.59 0.22) (0.22 0.59 0.22)
    (0.22 0.41 0.40) (0.37 0.41 0.40) (0.37 0.59 0.40) (0.22 0.59 0.40)
    (0.63 0.42 0.15) (0.78 0.42 0.15) (0.78 0.58 0.15) (0.63 0.58 0.15)
    (0.63 0.42 0.35) (0.78 0.42 0.35) (0.78 0.58 0.35) (0.63 0.58 0.35)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) background (20 20 18) simpleGrading (1 1 1)
    hex (8 9 10 11 12 13 14 15) hullBox (10 10 12) simpleGrading (1 1 1)
    hex (16 17 18 19 20 21 22 23) propeller (8 9 9) simpleGrading (1 1 1)
    hex (24 25 26 27 28 29 30 31) rudder (8 8 10) simpleGrading (1 1 1)
);
boundary
(
    oversetPatch { type overset; faces (); }
    overset1 { type overset; faces ((8 12 15 11) (10 14 13 9) (11 15 14 10) (9 13 12 8) (9 8 11 10) (12 13 14 15)); }
    overset2 { type overset; faces ((16 20 23 19) (18 22 21 17) (19 23 22 18) (17 21 20 16) (20 21 22 23) (19 18 17 16)); }
    overset3 { type overset; faces ((24 28 31 27) (26 30 29 25) (28 29 30 31) (25 24 27 26) (27 31 30 26) (24 25 29 28)); }
    hullWall { type wall; faces (); }
    propellerWall { type wall; faces (); }
    rudderWall { type wall; faces (); }
    stationaryWalls { type wall; faces ((0 3 2 1) (2 6 5 1) (1 5 4 0) (3 7 6 2) (0 4 7 3)); }
    atmosphere { type patch; faces ((4 5 6 7)); }
);
EOF
# keepDict <zone> <box>: every cell but those of the zone inside the box.
keepDict() {
    printf '%s\n' "$hdr" "actions" "(" \
        "    { name z; type cellSet; action new; source zoneToCell; zone $1; }" \
        "    { name keep; type cellSet; action new; source cellToCell; set z; }" \
        "    { name keep; type cellSet; action subset; source boxToCell; box $2; }" \
        "    { name keep; type cellSet; action invert; }" ");"
}
keepDict hullBox "(0.38 0.38 0.2) (0.62 0.62 0.6)" > "$c/system/topoSetDict.hull"
keepDict propeller "(0.265 0.465 0.28) (0.33 0.535 0.34)" > "$c/system/topoSetDict.propeller"
keepDict rudder "(0.67 0.47 0.20) (0.74 0.53 0.30)" > "$c/system/topoSetDict.rudder"
cat > "$c/system/topoSetDict" <<EOF
$hdr
actions
(
    { name c0; type cellSet; action new; source zoneToCell; zone background; }
    { name c1; type cellSet; action new; source zoneToCell; zone hullBox; }
    { name c2; type cellSet; action new; source zoneToCell; zone propeller; }
    { name c3; type cellSet; action new; source zoneToCell; zone rudder; }
);
EOF
cat > "$c/system/setFieldsDict" <<EOF
$hdr
defaultFieldValues ( volScalarFieldValue alpha.water 0 volScalarFieldValue zoneID 123 );
regions
(
    boxToCell { box (-100 -100 -100) (100 100 0.5368); fieldValues ( volScalarFieldValue alpha.water 1 ); }
    cellToCell { set c0; fieldValues ( volScalarFieldValue zoneID 0 ); }
    cellToCell { set c1; fieldValues ( volScalarFieldValue zoneID 1 ); }
    cellToCell { set c2; fieldValues ( volScalarFieldValue zoneID 2 ); }
    cellToCell { set c3; fieldValues ( volScalarFieldValue zoneID 3 ); }
);
EOF
cat > "$c/constant/dynamicMeshDict" <<EOF
$hdr
motionSolverLibs (rigidBodyMeshMotion);
dynamicFvMesh dynamicOversetFvMesh;
motionSolver rigidBodyMotion;
report on;
solver { type Newmark; }
accelerationRelaxation 0.4;
nIter 3;
bodies
{
    hull
    {
        type cuboid;
        parent root;
        L (0.24 0.24 0.4);
        mass 16.128;
        centreOfMass (0 0 0);
        transform (1 0 0 0 1 0 0 0 1) (0.5 0.5 0.3);
        joint { type composite; joints ( { type Pz; } { type Ry; } ); }
        patches (hullWall);
        innerDistance 100;
        outerDistance 200;
    }
    propeller
    {
        type rigidBody;
        parent hull;
        mass 0.5;
        inertia (1e-3 0 0 1e-3 0 1e-3);
        centreOfMass (0 0 0);
        transform (1 0 0 0 1 0 0 0 1) (-0.2025 0 0.01);
        joint { type Rx; }
        patches (propellerWall);
        innerDistance 100;
        outerDistance 200;
    }
    rudder
    {
        type rigidBody;
        parent hull;
        mass 0.5;
        inertia (1e-3 0 0 1e-3 0 1e-3);
        centreOfMass (0 0 0);
        transform (1 0 0 0 1 0 0 0 1) (0.205 0 -0.05);
        joint { type Ry; }
        patches (rudderWall);
        innerDistance 100;
        outerDistance 200;
    }
}
restraints
{
    rudderRotation
    {
        type prescribedRotation;
        body rudder;
        referenceOrientation (1 0 0 0 1 0 0 0 1);
        axis (0 1 0);
        omega sine;
        omegaCoeffs { frequency 4; amplitude 0.2; scale (0 1 0); level (0 1 0); }
    }
    propellerRotation
    {
        type prescribedRotation;
        body propeller;
        referenceOrientation (1 0 0 0 1 0 0 0 1);
        axis (1 0 0);
        omega table ( (0 (0 0 0)) (0.05 (20 0 0)) );
    }
}
EOF
(cd "$c" && of blockMesh > log.blockMesh 2>&1 &&
    for b in hull propeller rudder; do
        of topoSet -dict system/topoSetDict.$b > log.topoSet.$b 2>&1 &&
            of subsetMesh keep -patch ${b}Wall -overwrite > log.subsetMesh.$b 2>&1 || exit 1
    done &&
    of topoSet > log.topoSet 2>&1 && cp -r 0.orig 0 && of setFields > log.setFields 2>&1) ||
    { echo "hullPropellerRudder mesh generation failed"; tail "$c"/log.*; exit 1; }
tightenCase "$c"
fd -entry endTime -set 0.05 "$c/system/controlDict"
fd -entry writeInterval -set 0.05 "$c/system/controlDict"
fd -entry functions/alphaVol -remove "$c/system/controlDict"
fd -entry functions/probes/name -remove "$c/system/controlDict"
cases+=("hullPropellerRudder 0.05")
extraFields[hullPropellerRudder]="k epsilon nut"

# --- run and compare -----------------------------------------------------------
fields="alpha.water p_rgh p U phi cellTypes zoneID"
tol=1e-8
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for entry in "${cases[@]}"; do
    read -r name tEnd <<<"$entry"
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    # -strict: the libs entry is OpenFOAM's (overset, fvMotionSolvers).
    fd -entry libs -remove "$v/system/controlDict"
    cp -r "$v" "${v}_control"
    (cd "$c" && of overInterDyMFoam > log.overInterDyMFoam 2>&1) ||
        { echo "$name: overInterDyMFoam failed"; tail "$c/log.overInterDyMFoam"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela (overInterDyMFoam)" "$v/log.vela" ||
        { echo "$name: vela did not run overInterDyMFoam"; fail=1; }
    echo "== $name (t = $tEnd, tolerance $tol)"
    python3 "$COMPARE" "$v/$tEnd" "$c/$tEnd" "$tol" $fields ${extraFields[$name]:-} || fail=1
    if [ -d "$c/postProcessing/probes" ]; then
        python3 - "$v/postProcessing/probes/0" "$c/postProcessing/probes/0" "$tol" <<'PY' || fail=1
import os, re, sys
ok = True
for f in ("p", "U"):
    rows = []
    for d in sys.argv[1:3]:
        rows.append([[float(x) for x in re.findall(r"[-+0-9.eE]+", l)] for l in open(os.path.join(d, f))
                     if l.strip() and not l.startswith("#")])
    a, b = rows
    ref = max(max(abs(x) for x in r[1:]) for r in b) or 1.0
    d = max(max(abs(x - y) for x, y in zip(u, w)) for u, w in zip(a, b))
    good = len(a) == len(b) and d <= float(sys.argv[3]) * ref
    ok &= good
    print(f"  probes/{f}: {len(b)} rows, max |diff| = {d:.3e} (rel {d / ref:.2e})" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
PY
    fi
    # The moved mesh points (the body's motion).
    python3 - "$v/$tEnd/polyMesh/points" "$c/$tEnd/polyMesh/points" "$tol" <<'PY' || fail=1
import re, sys
def pts(p):
    s = open(p).read()
    s = s[s.index("}", s.index("FoamFile")) + 1:]
    n = int(re.search(r"\n\s*(\d+)\s*\n\s*\(", s).group(1))
    return [tuple(map(float, x.split())) for x in re.findall(r"\(([^()]*)\)", s)][:n]
a, b = pts(sys.argv[1]), pts(sys.argv[2])
ref = max(max(abs(x) for x in q) for q in b)
d = max(max(abs(x - y) for x, y in zip(u, w)) for u, w in zip(a, b))
good = len(a) == len(b) and d <= float(sys.argv[3]) * ref
print(f"  points: {len(b)}, max |diff| = {d:.3e} (rel {d / ref:.2e})" + ("" if good else "  FAILED"))
sys.exit(0 if good else 1)
PY
    a=$(grep -E "^deltaT|^Time =" "$v/log.vela" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.overInterDyMFoam" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
    # Must-fail control: the first rotor's omega x 1.001 (floatingBody: the
    # body's density x 1.001).
    sed -i -e '0,/omega  *20\.0;/s//omega 20.02;/' -e 's/rhoSolid  *700;/rhoSolid 700.7;/' \
        -e 's/rhoSolid  *500;/rhoSolid 500.5;/' -e 's/mass 16\.128;/mass 16.144128;/' \
        "${v}_control/constant/dynamicMeshDict"
    if cmp -s "${v}_control/constant/dynamicMeshDict" "$c/constant/dynamicMeshDict"; then
        echo "  must-fail control: the perturbation did not apply"; fail=1; continue
    fi
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$tEnd" "$c/$tEnd" "$tol" $fields > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% rotation change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all overInterDyMFoam validation gates passed"
