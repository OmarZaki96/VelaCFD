#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validates the function objects (forces, forceCoeffs, scalarTransport (also
# compressible),
# solverInfo, yPlus, wallShearStress, fieldMinMax, probes,
# surfaceFieldValue, fieldAverage, vorticity, Q, sets, surfaces (raw and
# vtk; patch, plane, cuttingPlane, patchInternalField, distanceSurface), streamLine, wallBoundedStreamLine, energySpectrum, CourantNo, enstrophy, pressure, writeObjects, -postProcess,
# also decomposed) against a real OpenFOAM
# installation:
# the same case runs in OpenFOAM and VelaCFD with tight linear-solver
# tolerances, and the postProcessing/ files, the scalar field and the yPlus
# and wallShearStress fields are compared.
#
# OpenFOAM v1912 as packaged by Ubuntu 24.04 aborts in
# functionObjectList::read() (dictionary::digest() fails on its SHA1
# stream). The script works around that with a small LD_PRELOAD library that
# returns a fixed digest (only used to detect changed function-object
# dictionaries).
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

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
tight() {  # case, solver dictionary keys...
    local c=$1; shift
    for k in "$@"; do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 12 "$c/system/controlDict"
}
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.* "$2"/postProcessing
}
scalarField() {  # file, then "patch type" lines
    local f=$1; shift
    {
        echo 'FoamFile { version 2.0; format ascii; class volScalarField; object s; }'
        echo 'dimensions [0 0 0 0 0 0 0];'
        echo 'internalField uniform 0;'
        echo 'boundaryField {'
        for p in "$@"; do echo "    $p"; done
        echo '}'
    } > "$f"
}
# Non-uniform smooth initial scalar s = 0.5 + 0.3 sin(kx x) cos(ky y): with a
# uniform start the limitedLinear limiter depends on the sign of round-off
# in the gradient, which differs between the codes.
smoothScalar() {  # case kx ky
    (cd "$1" && of postProcess -func writeCellCentres -time 0 > log.writeCellCentres 2>&1)
    python3 - "$1/0/C" "$1/0/s" "$2" "$3" <<'PY'
import math, re, sys
c, s, kx, ky = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
txt = open(c).read()
m = re.search(r"internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(", txt)
pts = re.findall(r"\(([^()]+)\)", txt[m.end():])[: int(m.group(1))]
vals = []
for p in pts:
    x, y, _ = map(float, p.split())
    vals.append("%.15g" % (0.5 + 0.3 * math.sin(kx * x) * math.cos(ky * y)))
f = open(s).read()
f = f.replace("internalField uniform 0;", "internalField nonuniform List<scalar> %d\n(\n%s\n);" % (len(vals), "\n".join(vals)))
open(s, "w").write(f)
PY
    rm -f "$1"/0/C "$1"/0/Cx "$1"/0/Cy "$1"/0/Cz
}
setFunctions() {  # case, functions dictionary body
    fd -entry functions -remove "$1/system/controlDict" || true
    printf 'functions\n{\n%s\n}\n' "$2" >> "$1/system/controlDict"
}

fail=0
run() {  # name ofSolver velaSolver time patchFields...
    local name=$1 ofSolver=$2 velaSolver=$3 t=$4; shift 4
    local c="$WORK/$name" v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
    (cd "$c" && of $ofSolver > log.$ofSolver 2>&1) || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    # -strict: every function-object keyword must be read and honoured.
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 ||
        { echo "$name: vela ($velaSolver) failed"; tail "$v/log.vela"; fail=1; return; }
    echo "== $name (vela -strict as $ofSolver)"
    python3 "$HERE/compare_postprocessing.py" "$v" "$c" 1e-6 --time "$t" --patch-fields "$@" || fail=1
    python3 "$HERE/../solvers/compare_fields.py" "$v/$t" "$c/$t" 1e-6 s || fail=1
    # Must-fail control: nu changed by 0.1% must fail the comparison.
    python3 "$HERE/../solvers/perturb_nu.py" "${v}_control" 1.001
    "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 ||
        { echo "$name: control run failed"; fail=1; return; }
    if python3 "$HERE/compare_postprocessing.py" "${v}_control" "$c" 1e-6 --time "$t" --patch-fields "$@" \
        > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in nu"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
}

# --- pitzDaily, simpleFoam, k-epsilon --------------------------------------
# From a non-uniform start (3 OpenFOAM iterations with upwind k and epsilon),
# as in tests/solvers/openfoam_validation.sh, then 10 iterations with the
# tutorial schemes and the function objects.
s="$WORK/pitzDailyStart"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$s"
fd -entry functions -remove "$s/system/controlDict" || true
tight "$s" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry "divSchemes/div(phi,k)" -set "bounded Gauss upwind" "$s/system/fvSchemes"
fd -entry "divSchemes/div(phi,epsilon)" -set "bounded Gauss upwind" "$s/system/fvSchemes"
fd -entry endTime -set 3 "$s/system/controlDict"
fd -entry writeInterval -set 3 "$s/system/controlDict"
(cd "$s" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1) ||
    { echo "pitzDailyStart: simpleFoam failed"; tail "$s/log.simpleFoam"; exit 1; }
# Zones for the cellZone/faceZone function objects: a block of cells, the
# faces of one mesh plane, the same faces flipped (pointing away from the
# cells downstream), and every face in a box (with processor faces in the
# decomposed runs, which count once). Every case below copies this mesh.
cat > "$s/system/topoSetDict" <<'TOPO'
FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name box1; type cellSet; action new; source boxToCell; sourceInfo { box (0.05 -0.03 -1) (0.15 0.03 1); } }
    { name zone1; type cellZoneSet; action new; source setToCellZone; sourceInfo { set box1; } }
    { name fs1; type faceSet; action new; source boxToFace; sourceInfo { box (0.10021 -0.03 -1) (0.10024 0.03 1); } }
    { name fz1; type faceZoneSet; action new; source setToFaceZone; sourceInfo { faceSet fs1; } }
    { name down; type cellSet; action new; source boxToCell; sourceInfo { box (0.10022 -1 -1) (1 1 1); } }
    { name fz2; type faceZoneSet; action new; source setsToFaceZone; sourceInfo { faceSet fs1; cellSet down; } }
    { name fs3; type faceSet; action new; source boxToFace; sourceInfo { box (0 -0.03 -1) (0.2 0.03 1); } }
    { name fz3; type faceZoneSet; action new; source setToFaceZone; sourceInfo { faceSet fs3; } }
);
TOPO
(cd "$s" && topoSet > log.topoSet 2>&1) || { echo "pitzDailyStart: topoSet failed"; tail "$s/log.topoSet"; exit 1; }

c="$WORK/pitzDaily"
newCase "$s" "$c"
rm -rf "$c/0" && cp -r "$s/3" "$c/0" && rm -rf "$c/0/uniform"
cp "$TUT/incompressible/simpleFoam/pitzDaily/system/fvSchemes" "$c/system/fvSchemes"
fd -entry "divSchemes/div(phi,s)" -add "bounded Gauss limitedLinear 1" "$c/system/fvSchemes"
fd -entry "divSchemes/div(lambVector)" -add "Gauss linear" "$c/system/fvSchemes"
fd -entry 'solvers/"(U|k|epsilon|omega|f|v2|s)"' -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-12; relTol 0; maxIter 5000; }' "$c/system/fvSolution"
fd -entry endTime -set 10 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
scalarField "$c/0/s" 'inlet { type fixedValue; value uniform 1; }' \
    'outlet { type inletOutlet; inletValue uniform 0; value uniform 0; }' \
    'upperWall { type zeroGradient; }' 'lowerWall { type zeroGradient; }' 'frontAndBack { type empty; }'
(cd "$c" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1)
smoothScalar "$c" 40 60
# A slanted rectangle across the channel (narrower than it, so distance 0
# ignores the cells beyond its edges) for the distanceSurface samplers.
mkdir -p "$c/constant/triSurface"
printf '%s\n' 'o slant' 'v 0.108 -0.0142 -0.0116' 'v 0.096 0.0158 -0.0116' 'v 0.092 0.0142 0.0116' \
    'v 0.104 -0.0158 0.0116' 'f 1 2 3' 'f 1 3 4' > "$c/constant/triSurface/slant.obj"
setFunctions "$c" '
    forces1 { type forces; libs ("libforces.so"); patches (lowerWall); rho rhoInf; rhoInf 1.2; CofR (0.1 0 0); pRef 3; }
    coeffs1
    {
        type forceCoeffs; libs ("libforces.so"); patches (wall); rho rhoInf; rhoInf 1.2; CofR (0.05 0.01 0);
        liftDir (-0.6 0.8 0); dragDir (0.8 0.6 0); pitchAxis (0 0 1); magUInf 10; lRef 0.1; Aref 0.001;
        writeControl timeStep; writeInterval 2;
    }
    s1 { type scalarTransport; libs ("libsolverFunctionObjects.so"); field s; D 1e-4; }
    info { type solverInfo; libs ("libutilityFunctionObjects.so"); fields (p U k epsilon); }
    yPlus1 { type yPlus; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    wss1 { type wallShearStress; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    minMax1 { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (U p k); }
    minMax2 { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (U p); mode component; location false; }
    minMax3 { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (U nut); mode component; }
    probes1 { type probes; libs ("libsampling.so"); fields (p U k); probeLocations ((0.01 0 0) (0.1 0.01 0) (0.2 -0.01 0) (5 5 5)); }
    sfvSum { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name outlet; operation sum; fields (phi k); writeFields false; }
    sfvArea { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name inlet; operation areaAverage; fields (p U); writeFields false; }
    sfvWeighted { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name outlet; operation weightedAverage; weightField phi; fields (U k); writeFields false; scaleFactor 2; }
    sfvCoV { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name outlet; operation CoV; fields (k U); writeFields false; }
    sfvNormal { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name outlet; operation areaNormalIntegrate; fields (U); writeFields false; }
    sfvMax { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name lowerWall; operation max; fields (p nut); writeFields false; }
    vorticity1 { type vorticity; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    Q1 { type Q; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    ens1 { type enstrophy; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    magU { type mag; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    magSqrU { type magSqr; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    compU { type components; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    gradp { type grad; libs ("libfieldFunctionObjects.so"); field p; writeControl writeTime; }
    gradU { type grad; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    divphi { type div; libs ("libfieldFunctionObjects.so"); field phi; writeControl writeTime; }
    lambv { type lambVector; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    divLamb { type div; libs ("libfieldFunctionObjects.so"); field lambVector; writeControl writeTime; }
    avgDivLamb { type fieldAverage; libs ("libfieldFunctionObjects.so"); writeControl writeTime; fields ( lambVector { mean on; prime2Mean off; base time; } div(lambVector) { mean on; prime2Mean off; base time; } ); }
    lambda2 { type Lambda2; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    centres { type writeCellCentres; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    volumes { type writeCellVolumes; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    addpk { type add; libs ("libfieldFunctionObjects.so"); fields (p k); writeControl writeTime; }
    subpk { type subtract; libs ("libfieldFunctionObjects.so"); fields (p k); result pmk; writeControl writeTime; }
    turb { type turbulenceFields; libs ("libfieldFunctionObjects.so"); fields (k epsilon omega nuTilda nut nuEff R devReff L I); writeControl writeTime; }
    setsR { type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cellPoint; setFormat raw; fields (p turbulenceProperties:R U turbulenceProperties:devReff); sets ( lR { type uniform; axis x; start (0.001 0.0101 0); end (0.25 0.0101 0); nPoints 23; } ); }
    setsRc { type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cell; setFormat raw; fields (turbulenceProperties:devReff); sets ( lRc { type face; axis y; start (0.1 -0.03 0); end (0.1 0.03 0); } ); }
    setsRf { type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cellPointFace; setFormat raw; fields (turbulenceProperties:R k); sets ( lRf { type face; axis y; start (0.15 -0.03 0); end (0.15 0.03 0); } ); }
    probesNone { type probes; libs ("libsampling.so"); fields (p U); probeLocations (); }
    probesLate { type probes; libs ("libsampling.so"); fields (p U); probeLocations ((0.05 0.01 0)); timeStart 1000; }
    vfvAvg { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType all; operation volAverage; fields (p U k mag(U)); writeFields false; }
    vfvMax { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType all; operation max; fields (p U); writeFields false; }
    vfvInt { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType all; operation volIntegrate; fields (k mag(U)); writeFields false; scaleFactor 3; }
    vfvCoV { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType all; operation CoV; fields (k); writeFields false; }
    vfvW { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType all; operation weightedVolAverage; weightField k; fields (p turbulenceProperties:L); writeFields false; }
    vzAvg { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType cellZone; name zone1; operation volAverage; fields (p U k); writeFields false; }
    vzMax { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType cellZone; name zone1; operation max; fields (p U); writeFields false; }
    szSum { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType faceZone; name fz1; operation sum; fields (phi); writeFields false; }
    szAvg { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType faceZone; name fz1; operation areaAverage; fields (phi); writeFields false; }
    szFlip { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType faceZone; name fz2; operation sum; fields (phi); writeFields false; }
    szBox { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType faceZone; name fz3; operation sumMag; fields (phi); writeFields false; }
    ssAvg { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType sampledSurface; name cut1; sampledSurfaceDict { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate false; } operation areaAverage; fields (p U); writeFields false; }
    ssFlux { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType sampledSurface; name cut2; sampledSurfaceDict { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.2 0 0); normal (1 0.2 0); } interpolate false; regularise false; } operation areaNormalIntegrate; fields (U); writeFields false; }
    ssFluxReg { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType sampledSurface; name cut3; sampledSurfaceDict { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.2 0.001 0.0003); normal (1 0.2 0.1); } interpolate false; } operation areaNormalIntegrate; fields (U); writeFields false; }
    probesOps { type probes; libs ("libsampling.so"); fields (mag(U) turbulenceProperties:I Ux V); probeLocations ((0.01 0 0) (0.1 0.01 0)); }
    pStatic { type pressure; libs ("libfieldFunctionObjects.so"); writeControl writeTime; mode static; rho rhoInf; rhoInf 1.2; result pStatic; }
    pTotal { type pressure; libs ("libfieldFunctionObjects.so"); writeControl writeTime; mode total; rho rhoInf; rhoInf 1.2; pRef 2; result pTot; }
    pCoeff { type pressure; libs ("libfieldFunctionObjects.so"); writeControl writeTime; mode staticCoeff; rho rhoInf; rhoInf 1.2; UInf (10 0 0); pInf 0; result Cp; }
    pTotCoeff { type pressure; libs ("libfieldFunctionObjects.so"); writeControl writeTime; mode totalCoeff; rho rhoInf; rhoInf 1; UInf (10 0 0); pInf 1; }
    wo { type writeObjects; libs ("libutilityFunctionObjects.so"); writeControl writeTime; objects (enstrophy); }
    surfFO
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cellPoint; fields (vorticity Q Cp);
        surfaces
        (
            wallFO { type patch; patches (lowerWall); interpolate false; }
            cutFO { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate true; }
        );
    }
    setsFO
    {
        type sets; libs ("libsampling.so"); writeControl writeTime; setFormat raw; interpolationScheme cell; fields (enstrophy pStatic vorticity);
        sets ( lineFO { type face; axis xyz; start (0.1 -0.02 0); end (0.1 0.02 0); } );
    }
    sets1
    {
        type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cell; setFormat raw; fields (p U k);
        sets
        (
            lineUniform { type uniform; axis distance; start (0.01 -0.02 0); end (0.01 0.02 0); nPoints 7; }
            lineFace { type face; axis xyz; start (0.1 -0.02 0); end (0.1 0.02 0); }
            lineMid { type midPoint; axis y; start (0.2 -0.02 0); end (0.2 0.02 0); }
            lineBoth { type midPointAndFace; axis x; start (-0.01 0.01 0); end (0.05 0.01 0); }
            lineOutside { type face; axis distance; start (0.15 -0.05 0); end (0.15 0.05 0); }
            cloud1 { type cloud; axis xyz; points ((0.02 0.001 0) (0.12 -0.005 0) (0.25 0.01 0)); }
            lineInside { type midPoint; axis x; start (0.0503 0.0011 0); end (0.0812 0.0021 0); }
            lineInsideFace { type face; axis xyz; start (0.0503 0.0011 0); end (0.0812 0.0021 0); }
            lineEndOnFace { type face; axis y; start (0.0611 0.0123 0); end (0.0611 0 0); }
            lineEndOnFaceMid { type midPointAndFace; axis y; start (0.0611 0.0123 0); end (0.0611 0 0); }
            cellsBox { type cellCentre; bounds (0.1 -0.01 -1) (0.12 0.01 1); }
            cellsDist { type cellCentre; axis distance; bounds (0.2 0 -1) (0.21 0.01 1); }
        );
    }
    surf1
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cell; fields (p U nut);
        surfaces
        (
            wall { type patch; patches (lowerWall); interpolate false; }
            ends { type patch; patches (inlet outlet); interpolate false; }
        );
    }
    surf2
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cellPoint; fields (p U);
        surfaces
        (
            wallPts { type patch; patches (lowerWall); interpolate true; }
            endsPts { type patch; patches (inlet outlet); interpolate true; }
        );
    }
    surfPif
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cellPoint; fields (p U);
        surfaces
        (
            wallPif { type patchInternalField; patches (lowerWall); distance 1e-6; interpolate false; }
            wallPifPts { type patchInternalField; patches (lowerWall); distance 1e-6; interpolate true; }
            endsPifPts { type patchInternalField; patches (inlet outlet); distance 2e-4; interpolate true; }
            wallPifUniform { type patchInternalField; patches (upperWall); offsetMode uniform; offset (0 -3e-4 0); interpolate true; }
        );
    }
    surfDist
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; executeControl timeStep; executeInterval 1; sampleOnExecute true;
        surfaceFormat raw; interpolationScheme cell; fields (p U); store true;
        surfaces
        (
            dist0 { type distanceSurface; distance 0; signed true; surfaceType triSurfaceMesh; surfaceName slant.obj; }
            distPos { type distanceSurface; distance 0.01; signed true; surfaceType triSurfaceMesh; surfaceName slant.obj; }
            distAbs { type distanceSurface; distance 0.004; signed false; surfaceType triSurfaceMesh; surfaceName slant.obj; }
            distNoReg { type distanceSurface; distance 0; regularise false; surfaceType triSurfaceMesh; surfaceName slant.obj; }
            distDiag { type distanceSurface; distance -0.003; regularise diagcell; isoAlgorithm cell; surfaceType triSurfaceMesh; surfaceName slant.obj; }
        );
    }
    uniDist { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType functionObjectSurface; name surfDist.dist0; operation uniformity; fields (U p); writeFields false; }
    normalDist { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType functionObjectSurface; name surfDist.distAbs; operation areaNormalIntegrate; fields (U); writeFields false; }
    surf3
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cell; fields (p U);
        surfaces
        (
            xPlane { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } triangulate false; }
            slanted { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } triangulate false; }
        );
    }
    surf4
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cellPoint; fields (p U);
        store true;
        surfaces
        (
            cutX { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate false; }
            cutOff { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.15 0 0); normal (1 0 0); } interpolate false; enabled false; store false; }
            cutXPts { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate true; }
            cutSlanted { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } interpolate false; regularise false; }
            cutSlantedPts { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } interpolate true; regularise false; }
            cutSlantedReg { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } interpolate false; }
            cutSlantedRegPts { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.0503 0.0021 0.0002); normal (1 0.31 0.27); } interpolate true; mergeTol 1e-5; }
            planeXPts { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate true; }
            planeSlantedPts { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } interpolate true; triangulate false; }
            cutY { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.2 0.003 0); normal (0.1 1 0); } interpolate false; regularise false; }
        );
    }
    surfVtk
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat vtk; interpolationScheme cellPoint; fields (U p k nut);
        surfaces
        (
            wall { type patch; patches (lowerWall outlet); interpolate false; }
            wallPts { type patch; patches (lowerWall); interpolate true; }
            cut { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } interpolate false; regularise false; }
            plane { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.05 0.002 0.0001); normal (1 0.3 0.2); } interpolate true; triangulate false; }
        );
    }
    surfVtkAscii
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat vtk; formatOptions { vtk { format ascii; } } interpolationScheme cellPoint; fields (p U);
        surfaces
        (
            ends { type patch; patches (inlet outlet); interpolate true; }
            cutX { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate true; }
            planeX { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate false; triangulate false; }
        );
    }
    setsVtk
    {
        type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cellPoint; setFormat vtk; fields (U p k nut);
        sets
        (
            vtkUniform { type uniform; axis distance; start (0.01 -0.02 0.0001); end (0.01 0.02 0.0001); nPoints 9; }
            vtkFace { type face; axis xyz; start (0.1 -0.02 0.0002); end (0.1 0.02 0.0002); }
        );
    }
    sets2
    {
        type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cellPoint; setFormat raw; fields (p U);
        sets
        (
            cpUniform { type uniform; axis distance; start (0.01 -0.02 0.0001); end (0.01 0.02 0.0001); nPoints 9; }
            cpFace { type face; axis xyz; start (0.1 -0.02 0.0002); end (0.1 0.02 0.0002); }
            cpBoth { type midPointAndFace; axis x; start (-0.01 0.011 -0.0001); end (0.05 0.011 -0.0001); }
            cpCloud { type cloud; axis xyz; points ((0.02 0.001 0.0003) (0.12 -0.005 -0.0002) (0.25 0.01 0) (-0.02 0.02 0.0004)); }
        );
    }
    sets3
    {
        type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cellPointFace; setFormat raw; fields (p U);
        sets
        (
            cpfUniform { type uniform; axis distance; start (0.01 -0.02 0.0001); end (0.01 0.02 0.0001); nPoints 9; }
            cpfCloud { type cloud; axis xyz; points ((0.02 0.001 0.0003) (0.12 -0.005 -0.0002) (0.25 0.01 0) (-0.02 0.02 0.0004) (0.0611 0.0123 0)); }
        );
    }
    streamlines
    {
        type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat vtk;
        U U; fields (p k U); trackForward true; lifeTime 10000; nSubCycle 5; cloud particleTracks;
        seedSampleSet { type uniform; axis x; start (-0.0205 0.001 1e-05); end (-0.0205 0.0251 1e-05); nPoints 10; }
    }
    streamBack
    {
        type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat raw;
        fields (p k U nut); trackForward false; lifeTime 30; nSubCycle 3; cloud tracksBack;
        seedSampleSet { type cloud; axis distance; points ((0.1 0.001 0) (0.2 -0.01 0.0002) (5 5 5) (0.15 0.02 0)); }
    }
    streamFixed
    {
        type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat raw;
        fields (U p); trackForward true; lifeTime 200; trackLength 1e-3; cloud tracksFixed;
        seedSampleSet { type uniform; axis xyz; start (0.001 -0.02 0.0001); end (0.001 0.02 0.0001); nPoints 4; }
    }
    probesCP { type probes; libs ("libsampling.so"); interpolationScheme cellPoint; fields (p U); probeLocations ((0.01 0.001 0) (0.1 -0.01 0.0002) (0.2 0.02 -0.0003) (5 5 5)); }'
run pitzDaily simpleFoam velaSimple 10 yPlus wallShearStress
# A surface with `enabled false` is neither sampled nor written (v1912).
if compgen -G "$WORK/pitzDaily/postProcessing/surf4/*/*cutOff*" > /dev/null ||
    compgen -G "$WORK/pitzDaily_vela/postProcessing/surf4/*/*cutOff*" > /dev/null; then
    echo "  surf4: the disabled surface cutOff was written"; fail=1
else
    echo "  surf4: the disabled surface cutOff is not written (as required)"
fi
echo "== pitzDaily volume fields of the function objects"
python3 "$HERE/../solvers/compare_fields.py" "$WORK/pitzDaily_vela/10" "$WORK/pitzDaily/10" 1e-6 vorticity Q enstrophy \
    pStatic pTot Cp "total(p)_coeff" "mag(U)" "magSqr(U)" Ux Uy "grad(p)" "grad(U)" C Cx Cy V "add(p,k)" pmk \
    turbulenceProperties:k turbulenceProperties:epsilon turbulenceProperties:omega turbulenceProperties:nuTilda \
    turbulenceProperties:nut turbulenceProperties:nuEff turbulenceProperties:R turbulenceProperties:devReff \
    turbulenceProperties:L turbulenceProperties:I lambVector "div(lambVector)" lambVectorMean "div(lambVector)Mean" || fail=1
# Lambda2 against OpenFOAM's grad(U) (the v1912 package's eigenvalue
# solver is off in part of the cells); div(phi) is round-off on both sides.
python3 "$HERE/check_field_ops.py" "$WORK/pitzDaily_vela/10" "$WORK/pitzDaily/10" || fail=1

# --- -postProcess on the time directories OpenFOAM wrote ------------------------
# Both codes run the function objects on the same stored fields (no solve):
# derived fields at every time, tables appended across times (fieldMinMax
# under the controlDict start time, probes under the first processed time).
pp="$WORK/pitzDailyPost"
newCase "$WORK/pitzDaily" "$pp"
for t in 5 10; do cp -r "$WORK/pitzDaily/$t" "$pp/$t"; rm -f "$pp/$t"/{Co,enstrophy,pStatic,vorticity,Q,yPlus,wallShearStress}; done
setFunctions "$pp" '
    Co1 { type CourantNo; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    ens1 { type enstrophy; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    pStatic { type pressure; libs ("libfieldFunctionObjects.so"); mode static; rho rhoInf; rhoInf 1.2; result pStatic; }
    vort1 { type vorticity; libs ("libfieldFunctionObjects.so"); }
    minMax1 { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (U p k); }
    probes1 { type probes; libs ("libsampling.so"); fields (p U nut); probeLocations ((0.01 0 0) (0.1 0.01 0)); }'
rm -rf "${pp}_vela" && cp -r "$pp" "${pp}_vela"
(cd "$pp" && of simpleFoam -postProcess -time '1:' > log.postProcess 2>&1) ||
    { echo "pitzDailyPost: simpleFoam -postProcess failed"; tail "$pp/log.postProcess"; exit 1; }
echo "== pitzDaily -postProcess (times 5 and 10)"
if "$BUILD/vela" -strict -postProcess -time '1:' -case "${pp}_vela" > "${pp}_vela/log.vela" 2>&1; then
    python3 "$HERE/compare_postprocessing.py" "${pp}_vela" "$pp" 1e-9 || fail=1
    for t in 5 10; do
        python3 "$HERE/../solvers/compare_fields.py" "${pp}_vela/$t" "$pp/$t" 1e-9 Co enstrophy pStatic vorticity || fail=1
    done
else
    echo "  vela -postProcess failed"; tail "${pp}_vela/log.vela"; fail=1
fi

# --- -postProcess -func: function objects named on the command line ----------
# OpenFOAM's "name(arguments)" calls (positional arguments are fields,
# key=value entries), outputs named by the call without spaces.
pf="$WORK/pitzDailyFunc"
newCase "$WORK/pitzDaily" "$pf"
mkdir -p "$pf/10" && for f in p U k epsilon nut phi; do cp "$WORK/pitzDaily/10/$f" "$pf/10/"; done
fd -entry functions -remove "$pf/system/controlDict" || true
rm -rf "${pf}_vela" && cp -r "$pf" "${pf}_vela"
funcs=('mag(U)' 'magSqr(U)' 'components(U)' 'grad(p)' 'add(p,k)' 'subtract(p, k)' vorticity Q enstrophy CourantNo
    yPlus wallShearStress R staticPressure 'totalPressureIncompressible(rhoInf=1)' 'flowRatePatch(name=outlet)'
    'flowRateFaceZone(name=fz2)' 'patchAverage(name=inlet, fields=(p U))' 'patchIntegrate(name=outlet, p)' cellMax
    'cellMin(p,U)' minMaxMagnitude 'minMaxComponents(U)' writeCellVolumes flowType lambVector PecletNo)
echo "== pitzDaily -postProcess -func (${#funcs[@]} calls)"
for f in "${funcs[@]}"; do
    (cd "$pf" && of simpleFoam -postProcess -latestTime -func "$f" > log.postProcess 2>&1) ||
        { echo "pitzDailyFunc: simpleFoam -postProcess -func '$f' failed"; tail "$pf/log.postProcess"; exit 1; }
    "$BUILD/vela" -strict -postProcess -latestTime -func "$f" -case "${pf}_vela" > "${pf}_vela/log.vela" 2>&1 ||
        { echo "  vela -postProcess -func '$f' failed"; tail "${pf}_vela/log.vela"; fail=1; }
done
python3 "$HERE/compare_postprocessing.py" "${pf}_vela" "$pf" 1e-9 || fail=1
python3 "$HERE/../solvers/compare_fields.py" "${pf}_vela/10" "$pf/10" 1e-9 Co Q Ux Uy Uz V 'add(p,k)' enstrophy \
    'grad(p)' 'mag(U)' 'magSqr(U)' 'static(p)' 'subtract(p,k)' 'total(p)' turbulenceProperties:R vorticity \
    wallShearStress yPlus flowType lambVector Pe || fail=1

# --- decomposed pitzDaily: streamLine and cellPoint sampling across processors
# Laminar (OpenFOAM v1912's decomposed k-epsilon is not decomposition
# invariant, see tests/parallel), one iteration from the k-epsilon start.
# Tracks cross processor faces and are gathered on the master in OpenFOAM's
# order (by the processor where each particle stops); cellPoint point values
# on processor patches add the cells of every processor.
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    pb="$WORK/pitzDailyParallel"
    newCase "$s" "$pb"
    rm -rf "$pb/0" && cp -r "$s/3" "$pb/0" && rm -rf "$pb/0/uniform"
    fd -entry simulationType -set laminar "$pb/constant/turbulenceProperties"
    fd -entry endTime -set 1 "$pb/system/controlDict"
    fd -entry writeInterval -set 1 "$pb/system/controlDict"
    setFunctions "$pb" '
    streamlines
    {
        type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat vtk;
        U U; fields (p U); trackForward true; lifeTime 10000; nSubCycle 5; cloud particleTracks;
        seedSampleSet { type uniform; axis x; start (-0.0205 0.001 1e-05); end (-0.0205 0.0251 1e-05); nPoints 10; }
    }
    streamBack
    {
        type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat raw;
        fields (p U); trackForward false; lifeTime 300; nSubCycle 3; cloud tracksBack;
        seedSampleSet { type cloud; axis distance; points ((0.1 0.001 0) (0.2 -0.01 0.0002) (5 5 5) (0.15 0.02 0)); }
    }
    streamFixed
    {
        type streamLine; libs ("libfieldFunctionObjects.so"); writeControl writeTime; setFormat raw;
        fields (U p); trackForward true; lifeTime 400; trackLength 1e-3; cloud tracksFixed;
        seedSampleSet { type uniform; axis xyz; start (0.001 -0.02 0.0001); end (0.001 0.02 0.0001); nPoints 4; }
    }
    probesCP { type probes; libs ("libsampling.so"); interpolationScheme cellPoint; fields (p U); probeLocations ((0.01 0.001 0) (0.1 -0.01 0.0002) (0.2 0.02 -0.0003) (5 5 5)); }
    vzAvg { type volFieldValue; libs ("libfieldFunctionObjects.so"); regionType cellZone; name zone1; operation volAverage; fields (p U); writeFields false; }
    szFlip { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType faceZone; name fz2; operation sum; fields (phi); writeFields false; }
    szBox { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType faceZone; name fz3; operation sumMag; fields (phi); writeFields false; }
    cutsPar
    {
        type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cell; fields (p U);
        surfaces
        (
            cutX { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate false; }
            cutSlanted { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.2 0 0); normal (1 0.2 0); } interpolate false; regularise false; }
        );
    }
    ssAvg { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType sampledSurface; name cut1; sampledSurfaceDict { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.1 0 0); normal (1 0 0); } interpolate false; } operation areaAverage; fields (p U); writeFields false; }
    ssFlux { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType sampledSurface; name cut2; sampledSurfaceDict { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.2 0 0); normal (1 0.2 0); } interpolate false; regularise false; } operation areaNormalIntegrate; fields (U); writeFields false; }'
    for dec in "3_1_1 3" "2_2_1 4"; do
        read -r d n <<<"$dec"
        of="$WORK/pitzDailyParallel_${d}"
        v="${of}_vela"
        for x in "$of" "$v" "${v}_control"; do
            newCase "$pb" "$x"
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n (%s); delta 0.001; }\n' \
                "$n" "${d//_/ }" > "$x/system/decomposeParDict"
        done
        python3 "$HERE/../solvers/perturb_nu.py" "${v}_control" 1.001
        for x in "$of" "$v" "${v}_control"; do (cd "$x" && decomposePar > log.decomposePar 2>&1); done
        (cd "$of" && $MPIRUN -np "$n" -x LD_PRELOAD="$PRELOAD" simpleFoam -parallel > log.simpleFoam 2>&1) ||
            { echo "pitzDailyParallel $d: simpleFoam -parallel failed"; tail "$of/log.simpleFoam"; exit 1; }
        echo "== pitzDailyParallel ($n processors, $d): streamLine and cellPoint probes"
        for x in "$v" "${v}_control"; do
            (cd "$x" && OMP_NUM_THREADS=1 $MPIRUN -np "$n" "$BUILD/vela" -parallel -strict > log.vela 2> log.vela.err) ||
                { echo "  vela -parallel failed in $x"; tail "$x/log.vela" "$x/log.vela.err"; fail=1; continue 2; }
        done
        python3 "$HERE/compare_postprocessing.py" "$v" "$of" 1e-6 || fail=1
        if python3 "$HERE/compare_postprocessing.py" "${v}_control" "$of" 1e-6 > "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    done
else
    echo "== decomposed pitzDaily skipped (no mpirun/decomposePar or VELA_SKIP_PARALLEL=1)"
fi

# --- lid-driven cavity, pimpleFoam (PISO, 2 correctors) --------------------
c="$WORK/cavity"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
fd -entry application -set pimpleFoam "$c/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
fd -entry transportModel -add Newtonian "$c/constant/transportProperties"
fd -entry "divSchemes/div((nuEff*dev2(T(grad(U)))))" -add "Gauss linear" "$c/system/fvSchemes"
fd -entry "divSchemes/div(phi,s)" -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
fd -entry PISO -remove "$c/system/fvSolution"
fd -entry PIMPLE -add "{ nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }" "$c/system/fvSolution"
fd -entry solvers/UFinal -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0; }' "$c/system/fvSolution"
fd -entry solvers/s -add '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }' "$c/system/fvSolution"
tight "$c" p pFinal U UFinal
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 10 "$c/system/controlDict"
scalarField "$c/0/s" 'movingWall { type fixedValue; value uniform 1; }' 'fixedWalls { type zeroGradient; }' \
    'frontAndBack { type empty; }'
(cd "$c" && blockMesh > log.blockMesh 2>&1)
smoothScalar "$c" 30 20
setFunctions "$c" '
    forces1 { type forces; libs ("libforces.so"); patches (movingWall); rho rhoInf; rhoInf 1; CofR (0.05 0.05 0); writeControl timeStep; writeInterval 3; }
    coeffs1
    {
        type forceCoeffs; libs ("libforces.so"); patches (movingWall fixedWalls); rho rhoInf; rhoInf 1; CofR (0.05 0.05 0);
        liftDir (0 1 0); dragDir (1 0 0); magUInf 1; lRef 0.1; Aref 0.001;
    }
    s1 { type scalarTransport; libs ("libsolverFunctionObjects.so"); field s; D 1e-3;
        fvOptions { src1 { type scalarSemiImplicitSource; selectionMode all; volumeMode specific; injectionRateSuSp { s (0.5 -2); } } } }
    info { type solverInfo; libs ("libutilityFunctionObjects.so"); fields (U p); }
    wss1 { type wallShearStress; libs ("libfieldFunctionObjects.so"); patches (movingWall); }
    probes1 { type probes; libs ("libsampling.so"); fields (p U); probeLocations ((0.05 0.05 0.005) (0.0125 0.0925 0.005)); }
    average1
    {
        type fieldAverage; libs ("libfieldFunctionObjects.so"); writeControl writeTime;
        fields ( U { mean on; prime2Mean on; base time; } p { mean on; prime2Mean on; base iteration; } );
    }
    Co1 { type CourantNo; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    vortC { type vorticity; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    avgFO { type fieldAverage; libs ("libfieldFunctionObjects.so"); writeControl writeTime; fields ( vorticity { mean on; prime2Mean on; base time; } Co { mean on; prime2Mean off; base iteration; } ); }
    probesFO { type probes; libs ("libsampling.so"); fields (Co UMean pMean pPrime2Mean s); probeLocations ((0.05 0.05 0.005) (0.0125 0.0925 0.005)); }
    minMaxFO { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (UMean pMean s); }
    sfvMovingWall { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name movingWall; operation areaIntegrate; fields (p); writeFields false; }'
run cavity pimpleFoam velaPimple 0.1 wallShearStress
echo "== cavity volume fields of the function objects"
python3 "$HERE/../solvers/compare_fields.py" "$WORK/cavity_vela/0.1" "$WORK/cavity/0.1" 1e-6 UMean pMean UPrime2Mean pPrime2Mean \
    Co vorticityMean vorticityPrime2Mean CoMean || fail=1

# --- cavity: ddt, ddt2, zeroGradient, surfaceInterpolate, flux, patchProbes,
# fieldExtents, histogram, fieldValueDelta
# Euler, and backward with ddt2's mag option. p has no old time in
# pimpleFoam: OpenFOAM makes it on the first request, so ddt(p) is zero at
# the first step.
for scheme in Euler backward; do
    c="$WORK/cavityDdt_$scheme"
    newCase "$WORK/cavity" "$c"
    fd -entry endTime -set 0.02 "$c/system/controlDict"
    fd -entry writeInterval -set 1 "$c/system/controlDict"
    fd -entry ddtSchemes/default -set "$scheme" "$c/system/fvSchemes"
    mag=false && [ "$scheme" = backward ] && mag=true
    setFunctions "$c" "
    ddtU { type ddt; libs (\"libfieldFunctionObjects.so\"); field U; writeControl writeTime; }
    ddtp { type ddt; libs (\"libfieldFunctionObjects.so\"); field p; writeControl writeTime; }
    ddt2p { type ddt2; libs (\"libfieldFunctionObjects.so\"); fields (p U); mag $mag; writeControl writeTime; }
    zg { type zeroGradient; libs (\"libfieldFunctionObjects.so\"); fields (p U); writeControl writeTime; }
    si { type surfaceInterpolate; libs (\"libfieldFunctionObjects.so\"); fields ((p pf) (U Uf)); writeControl writeTime; }
    fl { type flux; libs (\"libfieldFunctionObjects.so\"); field U; writeControl writeTime; }
    cu1 { type Curle; libs (\"libfieldFunctionObjects.so\"); patches (movingWall); c0 340; writeControl writeTime; }
    cu2
    {
        type Curle; libs (\"libfieldFunctionObjects.so\"); patches (movingWall fixedWalls); c0 300; result C2;
        executeControl timeStep; executeInterval 3;
    }
    et { type energyTransport; libs (\"libsolverFunctionObjects.so\"); field s; phases (); Cp 1000; kappa 0.5; rhoInf 2; Prt 0.85; }
    sbf
    {
        type stabilityBlendingFactor; libs (\"libfieldFunctionObjects.so\"); field U; switchNonOrtho no; switchGradCc yes;
        minGradCc 1.8; maxGradCc 1.2; switchResiduals no; switchFaceWeight no; switchSkewness no; switchCo no;
    }
    probesWall
    {
        type patchProbes; libs (\"libsampling.so\"); patches (movingWall fixedWalls); fields (p U);
        probeLocations ((0.05 0.2 0.005) (-1 0.05 0.003) (0.0333 0.1 0.005));
    }
    ext { type fieldExtents; libs (\"libfieldFunctionObjects.so\"); fields (p U); threshold 0.5; }
    ext2
    {
        type fieldExtents; libs (\"libfieldFunctionObjects.so\"); fields (p); threshold 0.1;
        referencePosition (0.05 0.05 0); internalField false; patches (movingWall fixedWalls);
    }
    hist { type histogram; libs (\"libfieldFunctionObjects.so\"); field p; nBins 6; setFormat raw; }
    hist2 { type histogram; libs (\"libfieldFunctionObjects.so\"); field p; nBins 4; min -0.45; max 0.55; setFormat raw; }
    dp
    {
        type fieldValueDelta; libs (\"libfieldFunctionObjects.so\"); operation subtract;
        region1 { type surfaceFieldValue; regionType patch; name movingWall; operation areaAverage; fields (p U); writeFields false; }
        region2 { type volFieldValue; regionType all; operation volAverage; fields (p U); writeFields false; }
    }
    dp2
    {
        type fieldValueDelta; libs (\"libfieldFunctionObjects.so\"); operation average;
        region1 { type volFieldValue; regionType all; operation max; fields (p); writeFields false; }
        region2 { type volFieldValue; regionType all; operation min; fields (p); writeFields false; }
    }"
    rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
    (cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "cavityDdt_$scheme: pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
    echo "== cavity ($scheme): ddt, ddt2, zeroGradient, surfaceInterpolate, flux, patchProbes, Curle, energyTransport"
    if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
        m=magSqr && [ "$mag" = true ] && m=mag
        for t in 0.01 0.02; do
            python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$t" "$c/$t" 1e-9 'ddt(U)' 'ddt(p)' "$m(ddt(p))" \
                "$m(ddt(U))" 'zeroGradient(p)' 'zeroGradient(U)' pf Uf 'interpolate(U)' Curle C2 s blendedIndicatorU || fail=1
        done
        python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-9 --time 0.02 --patch-fields 'ddt(p)' "$m(ddt(p))" pf \
            || fail=1
    else
        echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
    fi
done

# --- cavity systemCall: commands at each execute and write and at the end,
# in the order of the function objects (v1912 runs none for root: then
# neither file is written).
c="$WORK/cavitySystemCall"
newCase "$WORK/cavity" "$c"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
setFunctions "$c" '    sc { type systemCall; libs ("libutilityFunctionObjects.so"); executeCalls ("echo exec >> calls.txt" "exit 3"); writeCalls ("echo write >> calls.txt"); endCalls ("echo end >> calls.txt"); writeControl timeStep; writeInterval 2; }
    sc2 { type systemCall; libs ("libutilityFunctionObjects.so"); writeCalls ("echo write2 >> calls.txt"); }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "cavitySystemCall: pimpleFoam failed"; exit 1; }
echo "== cavity systemCall"
if (cd "${c}_vela" && "$BUILD/vela" -strict -case . > log.vela 2>&1); then
    if [ "$(id -u)" = 0 ] && [ ! -f "${c}_vela/calls.txt" ] && [ -f "$c/calls.txt" ]; then
        # OpenFOAM's result came from a cache written by a non-root runner
        # (GPU pods run as root, where v1912 and VelaCFD run no calls).
        echo "  no calls as root; the cached OpenFOAM result ran them as another user: not compared"
    elif [ -f "$c/calls.txt" ] || [ -f "${c}_vela/calls.txt" ]; then
        if cmp -s "$c/calls.txt" "${c}_vela/calls.txt"; then echo "  calls.txt: OK"; else
            echo "  calls.txt differs  FAILED"; fail=1; fi
    else
        echo "  no calls (run as root, as v1912): OK"
    fi
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi

# Decomposed (2 processors): every processor runs every call (as v1912;
# the order between processors varies, so the lines are compared sorted).
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    c="$WORK/cavitySystemCall"
    p="${c}Parallel"
    rm -rf "$p" && mkdir "$p" && cp -r "$c"/{0,constant,system} "$p/"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
        > "$p/system/decomposeParDict"
    (cd "$p" && decomposePar > log.decomposePar 2>&1) || { echo "cavitySystemCallParallel: decomposePar failed"; exit 1; }
    rm -rf "${p}_vela" && cp -r "$p" "${p}_vela"
    (cd "$p" && $MPIRUN -np 2 -x LD_PRELOAD="$PRELOAD" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
        { echo "cavitySystemCallParallel: pimpleFoam -parallel failed"; exit 1; }
    echo "== cavity systemCall (2 processors)"
    if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
        if [ "$(id -u)" = 0 ] && [ ! -f "${p}_vela/calls.txt" ] && [ -f "$p/calls.txt" ]; then
            echo "  no calls as root; the cached OpenFOAM result ran them as another user: not compared"
        elif [ -f "$p/calls.txt" ] || [ -f "${p}_vela/calls.txt" ]; then
            if cmp -s <(sort "$p/calls.txt") <(sort "${p}_vela/calls.txt"); then echo "  calls.txt: OK"; else
                echo "  calls.txt differs  FAILED"; fail=1; fi
        else
            echo "  no calls (run as root, as v1912): OK"
        fi
    else
        echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
    fi
fi

# --- decomposed cavity (2 processors): vtkWrite and ensightWrite. v1912
# writes the same files as a serial run: vtkWrite concatenates the
# processors' pieces (points not merged; cellID global, procID added with
# writeIds; patch point values from each processor's own faces);
# ensightWrite merges the points (processor 0's, then each next
# processor's new ones) and writes each element type in rank order. The
# ensightWrite case is repeated on the polyDualMesh of the cavity (hexahedra
# and polyhedra).
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    for variant in vtk dual; do
        p="$WORK/cavityWriteParallel_$variant"
        newCase "$WORK/cavity" "$p"
        rm -f "$p/0/s"
        fd -entry endTime -set 0.01 "$p/system/controlDict"
        fd -entry deltaT -set 0.005 "$p/system/controlDict"
        fd -entry writeControl -set timeStep "$p/system/controlDict"
        fd -entry writeInterval -set 2 "$p/system/controlDict"
        if [ $variant = vtk ]; then
            setFunctions "$p" '    vtk1 { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format ascii; interpolate yes; writeIds yes; }
    vtk2 { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (p); internal false; patches (movingWall); }
    ens { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format ascii; }'
        else
            (cd "$p" && polyDualMesh -overwrite 60 > log.polyDualMesh 2>&1) ||
                { echo "cavityWriteParallel: polyDualMesh failed"; exit 1; }
            setFunctions "$p" '    ens { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format ascii; }
    ens2 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format binary; patches (movingWall); }'
        fi
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
            > "$p/system/decomposeParDict"
        (cd "$p" && decomposePar > log.decomposePar 2>&1) || { echo "cavityWriteParallel: decomposePar failed"; exit 1; }
        rm -rf "${p}_vela" && cp -r "$p" "${p}_vela"
        (cd "$p" && $MPIRUN -np 2 -x LD_PRELOAD="$PRELOAD" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
            { echo "cavityWriteParallel: pimpleFoam -parallel failed"; exit 1; }
        echo "== cavity vtkWrite/ensightWrite ($variant, 2 processors)"
        if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
            for d in "$p"/postProcessing/*; do
                d=$(basename "$d")
                echo "  $d:"
                if [[ $d == vtk* ]]; then
                    python3 "$HERE/compare_vtk.py" "${p}_vela/postProcessing/$d" "$p/postProcessing/$d" 1e-6 \
                        "$(basename "$p")_vela" "$(basename "$p")" || fail=1
                else
                    python3 "$HERE/compare_ensight.py" "${p}_vela/postProcessing/$d" "$p/postProcessing/$d" 1e-6 || fail=1
                fi
            done
            # The solver's fields: processor patches hold the values of the
            # cells across (as v1912 writes them).
            if [ $variant = vtk ]; then
                for i in 0 1; do
                    python3 "$HERE/compare_postprocessing.py" "${p}_vela/processor$i" "$p/processor$i" 1e-6 --time 0.01 \
                        --patch-fields p U phi || fail=1
                done
            fi
        else
            echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
        fi
    done
fi

# --- cavity mapFields: p and U mapped (faceAreaWeightAMI on the patches)
# onto two other meshes of the cavity: cellVolumeWeight onto a coarse mesh
# of four skewed blocks, correctedCellVolumeWeight (gradient extrapolation
# to the overlap centroids) onto a finer graded mesh with two cells in z,
# and with consistent no onto the skewed mesh with renamed patches (lid from
# movingWall by patchMap; walls a cutting patch: the values of its cells). The mapped
# fields are written at write times to <time>/<region>/ (v1912 needs
# system/<region>/fvSchemes and fvSolution).
c="$WORK/cavityMapFields"
newCase "$WORK/cavity" "$c"
fd -entry endTime -set 0.02 "$c/system/controlDict"
fd -entry writeInterval -set 2 "$c/system/controlDict"
mkdir -p "$c/system/skewed" "$c/system/graded" "$c/system/renamed"
cat > "$c/system/skewed/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.1;
vertices
(
 (0 0 0) (0.45 0 0) (1 0 0)
 (0 0.6 0) (0.3 0.7 0) (1 0.4 0)
 (0 1 0) (0.6 1 0) (1 1 0)
 (0 0 0.1) (0.45 0 0.1) (1 0 0.1)
 (0 0.6 0.1) (0.3 0.7 0.1) (1 0.4 0.1)
 (0 1 0.1) (0.6 1 0.1) (1 1 0.1)
);
blocks
(
 hex (0 1 4 3 9 10 13 12) (7 9 1) simpleGrading (1 1 1)
 hex (1 2 5 4 10 11 14 13) (11 9 1) simpleGrading (1 1 1)
 hex (3 4 7 6 12 13 16 15) (7 6 1) simpleGrading (1 1 1)
 hex (4 5 8 7 13 14 17 16) (11 6 1) simpleGrading (1 1 1)
);
boundary
(
 movingWall { type wall; faces ((6 15 16 7) (7 16 17 8)); }
 fixedWalls { type wall; faces ((0 9 12 3) (3 12 15 6) (2 5 14 11) (5 8 17 14) (0 1 10 9) (1 2 11 10)); }
 frontAndBack { type empty; faces ((0 3 4 1) (1 4 5 2) (3 6 7 4) (4 7 8 5) (9 10 13 12) (10 11 14 13) (12 13 16 15) (13 14 17 16)); }
);
EOF
sed 's/(20 20 1) simpleGrading (1 1 1)/(31 23 2) simpleGrading (3 0.5 1)/' "$c/system/blockMeshDict" > "$c/system/graded/blockMeshDict"
sed 's/movingWall {/lid {/; s/fixedWalls {/walls {/' "$c/system/skewed/blockMeshDict" > "$c/system/renamed/blockMeshDict"
for r in skewed graded renamed; do
    cp "$c/system/fvSchemes" "$c/system/fvSolution" "$c/system/$r/"
    (cd "$c" && blockMesh -region $r > log.blockMesh.$r 2>&1) || { echo "cavityMapFields: blockMesh -region $r failed"; exit 1; }
done
setFunctions "$c" '    mf1 { type mapFields; libs ("libfieldFunctionObjects.so"); mapRegion skewed; mapMethod cellVolumeWeight; consistent yes; fields (p U missing); }
    mf2 { type mapFields; libs ("libfieldFunctionObjects.so"); mapRegion graded; mapMethod correctedCellVolumeWeight; consistent yes; fields (U p); writeControl writeTime; }
    mf3 { type mapFields; libs ("libfieldFunctionObjects.so"); mapRegion renamed; mapMethod cellVolumeWeight; consistent no; patchMap (movingWall lid); cuttingPatches (walls); fields (p U); }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "cavityMapFields: pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
echo "== cavity mapFields"
if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    for t in 0.01 0.02; do
        for r in skewed graded; do
            python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$t/$r" "$c/$t/$r" 1e-9 p U || fail=1
            python3 "$HERE/compare_patch_values.py" "${c}_vela/$t/$r" "$c/$t/$r" 1e-9 p movingWall fixedWalls || fail=1
        done
        python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$t/renamed" "$c/$t/renamed" 1e-9 p U || fail=1
        python3 "$HERE/compare_patch_values.py" "${c}_vela/$t/renamed" "$c/$t/renamed" 1e-9 p lid walls || fail=1
    done
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi
# Decomposed (2 processors; the skewed region decomposed across the other
# direction): every processor maps its part of each region from the whole
# mesh, and the region's processor patches take the mapped values of the
# cells across them, as v1912.
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    p="${c}Parallel"
    newCase "$c" "$p"
    rm -rf "$p"/0/{skewed,graded,renamed}
    dec() { printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (%s); delta 0.001; }\n' "$1"; }
    dec "2 1 1" > "$p/system/decomposeParDict"
    dec "1 2 1" > "$p/system/skewed/decomposeParDict"
    dec "2 1 1" > "$p/system/graded/decomposeParDict"
    dec "2 1 1" > "$p/system/renamed/decomposeParDict"
    (cd "$p" && decomposePar > log.decomposePar 2>&1 && for r in skewed graded renamed; do
        decomposePar -region $r > log.decomposePar.$r 2>&1 || exit 1; done) ||
        { echo "cavityMapFieldsParallel: decomposePar failed"; exit 1; }
    rm -rf "${p}_vela" && cp -r "$p" "${p}_vela"
    (cd "$p" && $MPIRUN -np 2 -x LD_PRELOAD="$PRELOAD" pimpleFoam -parallel > log.pimpleFoam 2>&1) ||
        { echo "cavityMapFieldsParallel: pimpleFoam -parallel failed"; exit 1; }
    echo "== cavity mapFields (2 processors)"
    if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
        for t in 0.01 0.02; do
            for i in 0 1; do
                proc="procBoundary${i}to$((1 - i))"
                for r in skewed graded renamed; do
                    a="${p}_vela/processor$i/$t/$r" b="$p/processor$i/$t/$r"
                    python3 "$HERE/../solvers/compare_fields.py" "$a" "$b" 1e-9 p U || fail=1
                    if [ $r = renamed ]; then patches="lid walls"; else patches="movingWall fixedWalls"; fi
                    python3 "$HERE/compare_patch_values.py" "$a" "$b" 1e-9 p $patches $proc || fail=1
                done
            done
        done
    else
        echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
    fi
fi
# --- cavity setTimeStep: deltaT from a table of time replaces the solver's
# Courant-number step and the adjustment to write times (written times are
# not round).
c="$WORK/cavitySetTimeStep"
newCase "$WORK/cavity" "$c"
fd -entry endTime -set 0.03 "$c/system/controlDict"
fd -entry adjustTimeStep -add yes "$c/system/controlDict"
fd -entry maxCo -add 100 "$c/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c/system/controlDict"
fd -entry writeInterval -set 0.005 "$c/system/controlDict"
setFunctions "$c" '    st { type setTimeStep; libs ("libutilityFunctionObjects.so"); deltaT table ((0 0.001) (0.004 0.002) (0.01 0.005)); }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "cavitySetTimeStep: pimpleFoam failed"; exit 1; }
"$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
tOf=$(cd "$c" && ls -d 0.* | sort -g | tr '\n' ' ')
tVela=$(cd "${c}_vela" && ls -d 0.* 2>/dev/null | sort -g | tr '\n' ' ')
echo "== cavity setTimeStep: OpenFOAM wrote $tOf; VelaCFD $tVela"
if [ "$tOf" = "$tVela" ]; then
    last=$(cd "$c" && ls -d 0.* | sort -g | tail -1)
    python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$last" "$c/$last" 1e-6 U p || fail=1
else
    echo "  FAILED: different write times"; fail=1
fi

# --- cavity timeActivatedFileUpdate: the file of the reached time is copied
# at the start and after the step that reaches the next one.
c="$WORK/cavityFileUpdate"
newCase "$WORK/cavity" "$c"
fd -entry endTime -set 0.02 "$c/system/controlDict"
printf '// A\n' > "$c/system/f.0" && printf '// B\n' > "$c/system/f.1"
setFunctions "$c" '    tf { type timeActivatedFileUpdate; libs ("libutilityFunctionObjects.so"); fileToUpdate "$FOAM_CASE/system/f.x"; timeVsFile ((-1 "$FOAM_CASE/system/f.0") (0.008 "$FOAM_CASE/system/f.1")); }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "cavityFileUpdate: pimpleFoam failed"; exit 1; }
"$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
seqOf=$(grep -E '^Time = |copying file' "$c/log.pimpleFoam" | tr '\n' '|')
seqVela=$(grep -E '^Time = |copying file' "${c}_vela/log.vela" | tr '\n' '|')
echo "== cavity timeActivatedFileUpdate: $seqVela"
if [ "$seqOf" != "$seqVela" ] || ! cmp -s "$c/system/f.x" "${c}_vela/system/f.x"; then
    echo "  FAILED: OpenFOAM $seqOf"; fail=1
fi

# --- pitzDaily -postProcess: continuityError of a non-conservative flux ------
# phi replaced by interpolate(U) & Sf (the flux function object), so the
# local and global errors are not round-off.
pc="$WORK/pitzDailyCont"
newCase "$WORK/pitzDaily" "$pc"
mkdir -p "$pc/10" && for f in p U k epsilon nut phi; do cp "$WORK/pitzDaily/10/$f" "$pc/10/"; done
setFunctions "$pc" '    fl { type flux; libs ("libfieldFunctionObjects.so"); field U; }'
(cd "$pc" && of simpleFoam -postProcess -latestTime > log.flux 2>&1) || { echo "pitzDailyCont: flux failed"; exit 1; }
sed 's/object      interpolate(U);/object      phi;/' "$pc/10/interpolate(U)" > "$pc/10/phi"
rm -f "$pc/10/interpolate(U)"
setFunctions "$pc" '    cont { type continuityError; libs ("libfieldFunctionObjects.so"); }'
rm -rf "${pc}_vela" && cp -r "$pc" "${pc}_vela"
(cd "$pc" && of simpleFoam -postProcess -latestTime > log.postProcess 2>&1) || { echo "pitzDailyCont: failed"; exit 1; }
echo "== pitzDaily continuityError (-postProcess)"
if "$BUILD/vela" -strict -postProcess -latestTime -case "${pc}_vela" > "${pc}_vela/log.vela" 2>&1; then
    python3 "$HERE/compare_postprocessing.py" "${pc}_vela" "$pc" 1e-9 || fail=1
else
    echo "  vela -postProcess failed"; tail "${pc}_vela/log.vela"; fail=1
fi

# --- pitzDaily -postProcess: limitFields (in place, written back), reference
# (sampled with cell and cellPoint; v1912 ignores refValue), momentum,
# fieldCoordinateSystemTransform, processorField, removeRegisteredObject,
# proudmanAcousticPower, fluxSummary (faceZone flip maps, directions),
# surfaceDistance (two objects share one field), blendingFactor,
# nearWallFields, streamFunction (point field), vtkWrite (ascii and binary,
# fields by regular expression),
# valueAverage (of fieldMinMax and surfaceFieldValue results, with a window).
pm="$WORK/pitzDailyMod"
newCase "$WORK/pitzDaily" "$pm"
for t in 5 10; do mkdir -p "$pm/$t" && for f in p U k epsilon nut phi; do cp "$WORK/pitzDaily/$t/$f" "$pm/$t/"; done; done
setFunctions "$pm" '    mom { type momentum; libs ("libfieldFunctionObjects.so"); }
    momR { type momentum; libs ("libfieldFunctionObjects.so"); rhoRef 2; }
    ref { type reference; libs ("libfieldFunctionObjects.so"); field p; position (0.01 0 0); }
    ref2 { type reference; libs ("libfieldFunctionObjects.so"); field U; scale 2; offset (0.5 0 0); }
    ref3 { type reference; libs ("libfieldFunctionObjects.so"); field p; result pr; scale 3; offset 1; position (0.2 0.01 0); interpolationScheme cellPoint; }
    ref4 { type reference; libs ("libfieldFunctionObjects.so"); field k; refValue sample; position (0.1 0 0); }
    lim { type limitFields; libs ("libfieldFunctionObjects.so"); fields (p U k); limit both; min 0.1; max 0.5; }
    lim2 { type limitFields; libs ("libfieldFunctionObjects.so"); fields (U); limit max; max 0.3; }
    momL { type momentum; libs ("libfieldFunctionObjects.so"); }
    refL { type reference; libs ("libfieldFunctionObjects.so"); field U; position (0.2 0.01 0); result UL; }
    ct { type fieldCoordinateSystemTransform; libs ("libfieldFunctionObjects.so"); fields (U p); coordinateSystem { origin (0 0 0); rotation { type axesRotation; e1 (1 1 0); e2 (-1 1 0); } } }
    pf { type processorField; libs ("libfieldFunctionObjects.so"); }
    rr { type removeRegisteredObject; libs ("libfieldFunctionObjects.so"); objects (nut); }
    pa { type proudmanAcousticPower; libs ("libfieldFunctionObjects.so"); rhoInf 1.2; aRef 340; alphaEps 0.1; }
    fs1 { type fluxSummary; libs ("libfieldFunctionObjects.so"); mode faceZone; faceZones (fz1 fz2 fz3); scaleFactor 2; }
    fs2 { type fluxSummary; libs ("libfieldFunctionObjects.so"); mode faceZoneAndDirection; faceZoneAndDirection ((fz1 (1 0 0)) (fz2 (-1 0 0)) (fz3 (1 1 0))); }
    fs3 { type fluxSummary; libs ("libfieldFunctionObjects.so"); mode faceZoneAndDirection; faceZoneAndDirection ((fz3 (0 1 0.3))); tolerance 0.7; }
    sd1 { type surfaceDistance; libs ("libfieldFunctionObjects.so"); geometry { s1 { type searchableSphere; centre (0.05 0 0); radius 0.02; } box { type searchableBox; min (0 -0.01 -1); max (0.1 0.01 1); } } }
    sd2 { type surfaceDistance; libs ("libfieldFunctionObjects.so"); geometry { s2 { type searchableSphere; centre (0.2 0.01 0); radius 0.03; } } calculateCells no; }
    bk { type blendingFactor; libs ("libfieldFunctionObjects.so"); field k; }
    bu { type blendingFactor; libs ("libfieldFunctionObjects.so"); field U; result bU; }
    nw { type nearWallFields; libs ("libfieldFunctionObjects.so"); fields ((U UNear) (p pNear)); patches (lowerWall); distance 0.002; }
    nw2 { type nearWallFields; libs ("libfieldFunctionObjects.so"); fields ((k kN)); patches ("(upper|lower)Wall" outlet); distance 0.01; }
    sf { type streamFunction; libs ("libfieldFunctionObjects.so"); }
    vtk1 { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (U p k); format ascii; interpolate yes; writeIds yes; }
    vtk2 { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (p UNear); internal false; patches (inlet "(upper|lower)Wall"); }
    vtk3 { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (p "(k|epsilon|omega)" "nu[tT].*" "UN.*"); format ascii; boundary false; }
    vavg1 { type valueAverage; libs ("libfieldFunctionObjects.so"); functionObject mmv; fields (max(p) min(p) max(mag(U)) bogus); window 1; }
    mmv { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (p U); }
    vavg2 { type valueAverage; libs ("libfieldFunctionObjects.so"); functionObject mmv; fields (max(p) min(p) max(mag(U))); }
    svv { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); regionType patch; name outlet; operation areaAverage; fields (p U); writeFields false; }
    vavg3 { type valueAverage; libs ("libfieldFunctionObjects.so"); functionObject svv; fields (areaAverage(outlet,p) areaAverage(outlet,U)); }
    rnd1 { type randomise; libs ("libfieldFunctionObjects.so"); field U; magPerturbation 0.1; }
    rnd2 { type randomise; libs ("libfieldFunctionObjects.so"); field k; magPerturbation 0.01; }
    ca1 { type columnAverage; libs ("libfieldFunctionObjects.so"); patches (inlet); fields (p U); }
    ca2 { type columnAverage; libs ("libfieldFunctionObjects.so"); patches (upperWall); fields (k); }
    ens1 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (p U k UNear); }
    ens2 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (p U); format binary; patches (inlet outlet); }
    ens3 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields ("(k|epsilon|omega)" "UN.*"); format ascii; }
    vtk4 { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format ascii; writeIds yes; interpolate yes;
        selection { a { action use; source sphere; origin (0.05 0 0); radius 0.03; } b { action subtract; source box; box (0.04 -1 -1) (0.06 1 1); } c { action add; source cylinder; p1 (0.2 0 -1); p2 (0.2 0 1); radius 0.01; } d { action subset; source box; box (-1 -1 -1) (0.25 0.02 1); } } }
    ens4 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (p U k UNear); nodeValues true; format ascii; }
    ens5 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (p U); nodeValues true; format binary; patches (inlet "(upper|lower)Wall"); }
    ens6 { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (p U); format ascii; consecutive true; overwrite true; }'
rm -rf "${pm}_vela" && cp -r "$pm" "${pm}_vela"
(cd "$pm" && of simpleFoam -postProcess -time '1:' > log.postProcess 2>&1) || { echo "pitzDailyMod: failed"; exit 1; }
echo "== pitzDaily limitFields, reference, momentum, randomise, columnAverage, ensightWrite (-postProcess)"
if "$BUILD/vela" -strict -postProcess -time '1:' -case "${pm}_vela" > "${pm}_vela/log.vela" 2>&1; then
    python3 "$HERE/compare_postprocessing.py" "${pm}_vela" "$pm" 1e-9 --time 10 \
        --patch-fields p U k 'reference(p)' 'reference(U)' pr 'reference(k)' UL U:Transformed p:Transformed \
        processorID pa:P_A pa:L_P surfaceDistance 'blendingFactor(k)' bU UNear pNear kN || fail=1
    python3 "$HERE/../solvers/compare_fields.py" "${pm}_vela/10" "$pm/10" 1e-9 p U k 'reference(p)' 'reference(U)' pr \
        'reference(k)' UL U:Transformed p:Transformed processorID pa:P_A pa:L_P surfaceDistance 'blendingFactor(k)' bU UNear pNear kN \
        streamFunction URandom kRandom 'ca1:columnAverage(p)' 'ca1:columnAverage(U)' 'ca2:columnAverage(k)' || fail=1
    for d in ens1 ens2 ens3 ens4 ens5 ens6; do
        echo "  ensightWrite $d:"
        python3 "$HERE/compare_ensight.py" "${pm}_vela/postProcessing/$d" "$pm/postProcessing/$d" 1e-6 || fail=1
    done
    # nodeValues control: the last point value of the last patch part
    # changed by 1e-4 (ascii and binary) must be detected.
    for d in ens4 ens5; do
        rm -rf "${pm}_ctl_$d" && cp -r "${pm}_vela/postProcessing/$d" "${pm}_ctl_$d"
        python3 - "${pm}_ctl_$d/data/00000001/U" <<'EOF'
import struct, sys
path = sys.argv[1]
data = bytearray(open(path, "rb").read())
if b"\0" in data[:80]:
    (x,) = struct.unpack("<f", data[-4:])
    data[-4:] = struct.pack("<f", x * (1 + 1e-4) + 1e-4)
    open(path, "wb").write(data)
else:
    lines = data.decode().splitlines()
    lines[-1] = "%12.5e" % (float(lines[-1]) * (1 + 1e-4) + 1e-4)
    open(path, "w").write("\n".join(lines) + "\n")
EOF
        if python3 "$HERE/compare_ensight.py" "${pm}_ctl_$d" "$pm/postProcessing/$d" 1e-6 > "${pm}_ctl_$d.txt" 2>&1; then
            echo "  ensightWrite $d must-fail control: PASSED the comparison"; fail=1
        else
            echo "  ensightWrite $d must-fail control: detected (as required)"
        fi
    done
    for d in vtk1 vtk2 vtk3 vtk4; do
        echo "  vtkWrite $d:"
        python3 "$HERE/compare_vtk.py" "${pm}_vela/postProcessing/$d" "$pm/postProcessing/$d" 1e-6 pitzDailyMod_vela pitzDailyMod ||
            fail=1
    done
    # selection control: the sphere radius 0.03 -> 0.031.
    rm -rf "${pm}_selctl" && cp -r "${pm}_vela" "${pm}_selctl" && rm -rf "${pm}_selctl/postProcessing"
    fd -entry functions/vtk4/selection/a/radius -set 0.031 "${pm}_selctl/system/controlDict"
    "$BUILD/vela" -postProcess -time '1:' -case "${pm}_selctl" > "${pm}_selctl/log.vela" 2>&1 || true
    if python3 "$HERE/compare_vtk.py" "${pm}_selctl/postProcessing/vtk4" "$pm/postProcessing/vtk4" 1e-6 pitzDailyMod_selctl \
        pitzDailyMod > "${pm}_selctl/compare.txt" 2>&1; then
        echo "  vtkWrite selection must-fail control: PASSED the comparison"; fail=1
    else
        echo "  vtkWrite selection must-fail control: detected (as required)"
    fi
else
    echo "  vela -postProcess failed"; tail "${pm}_vela/log.vela"; fail=1
fi

# --- cavity polyhedra with symmetry sides (-postProcess): the cavity mesh
# with frontAndBack as a symmetry patch, turned into polyhedra by
# polyDualMesh and rotated (transformPoints), U uniform (1 0.5 0.3).
# vtkWrite writes the polyhedra as VTK face streams (faces, faceoffsets);
# the point values (vtkWrite interpolate, ensightWrite nodeValues) carry
# v1912's point constraints: symmetry points take the mean of the value and
# its reflection in the point normal, points on patch edges the combined
# constraint. Control: frontAndBack as a plain patch (no constraints).
cp="$WORK/cavityPolySym"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$cp"
sed -i 's/type *empty;/type symmetry;/' "$cp/system/blockMeshDict" "$cp/0/U" "$cp/0/p"
fd -entry internalField -set 'uniform (1 0.5 0.3)' "$cp/0/U"
(cd "$cp" && blockMesh > log.blockMesh 2>&1 && polyDualMesh 70 -overwrite > log.polyDualMesh 2>&1 &&
    transformPoints -rollPitchYaw '(10 20 30)' > log.transformPoints 2>&1) ||
    { echo "cavityPolySym: meshing failed"; exit 1; }
grep -q 'symmetry' "$cp/constant/polyMesh/boundary" || { echo "cavityPolySym: no symmetry patch"; exit 1; }
setFunctions "$cp" '    vtkA { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format ascii; writeIds yes; }
    vtkB { type vtkWrite; libs ("libutilityFunctionObjects.so"); fields (U p); format binary; interpolate yes; }
    ensA { type ensightWrite; libs ("libutilityFunctionObjects.so"); fields (U p); nodeValues true; format ascii; }'
rm -rf "${cp}_vela" "${cp}_control" && cp -r "$cp" "${cp}_vela" && cp -r "$cp" "${cp}_control"
sed -i 's/symmetry/patch/g' "${cp}_control/constant/polyMesh/boundary"
sed -i 's/type *symmetry;/type zeroGradient;/' "${cp}_control/0/U" "${cp}_control/0/p"
(cd "$cp" && of icoFoam -postProcess -time 0 > log.postProcess 2>&1) || { echo "cavityPolySym: failed"; exit 1; }
echo "== cavity polyhedra, symmetry sides: vtkWrite, ensightWrite nodeValues (-postProcess)"
for x in vela control; do
    "$BUILD/vela" -strict -postProcess -time 0 -case "${cp}_$x" > "${cp}_$x/log.vela" 2>&1 ||
        { echo "  vela -postProcess failed ($x)"; tail "${cp}_$x/log.vela"; fail=1; }
done
for d in vtkA vtkB; do
    echo "  vtkWrite $d:"
    python3 "$HERE/compare_vtk.py" "${cp}_vela/postProcessing/$d" "$cp/postProcessing/$d" 1e-6 cavityPolySym_vela cavityPolySym ||
        fail=1
done
echo "  ensightWrite ensA:"
python3 "$HERE/compare_ensight.py" "${cp}_vela/postProcessing/ensA" "$cp/postProcessing/ensA" 1e-6 || fail=1
grep -q "faceoffsets" "$cp/postProcessing/vtkA/cavityPolySym_00000000/internal.vtu" ||
    { echo "  OpenFOAM wrote no polyhedra"; fail=1; }
if python3 "$HERE/compare_ensight.py" "${cp}_control/postProcessing/ensA" "$cp/postProcessing/ensA" 1e-6 \
    > "${cp}_control/compare2.txt" 2>&1; then
    echo "  must-fail control: PASSED the comparison"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

# Decomposed (4 processors, 2 x 2): nearWallFields tracks and columnAverage
# columns that cross processor patches, and the processor-patch values of
# the results (the cells across, as v1912 writes every field there).
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    p="$WORK/pitzDailyColumnsParallel"
    newCase "$WORK/pitzDaily" "$p"
    mkdir -p "$p/10" && for f in p U k epsilon nut phi; do cp "$WORK/pitzDaily/10/$f" "$p/10/"; done
    setFunctions "$p" '    nw { type nearWallFields; libs ("libfieldFunctionObjects.so"); fields ((U UNear) (p pNear)); patches (lowerWall); distance 0.002; }
    nw2 { type nearWallFields; libs ("libfieldFunctionObjects.so"); fields ((k kN) (U UN2)); patches ("(upper|lower)Wall" outlet); distance 0.02; }
    ca1 { type columnAverage; libs ("libfieldFunctionObjects.so"); patches (inlet); fields (p U); }
    ca2 { type columnAverage; libs ("libfieldFunctionObjects.so"); patches (upperWall); fields (k); }'
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (2 2 1); delta 0.001; }\n' \
        > "$p/system/decomposeParDict"
    (cd "$p" && decomposePar -time '0:' > log.decomposePar 2>&1) || { echo "pitzDailyColumnsParallel: decomposePar failed"; exit 1; }
    rm -rf "${p}_vela" && cp -r "$p" "${p}_vela"
    (cd "$p" && $MPIRUN -np 4 -x LD_PRELOAD="$PRELOAD" simpleFoam -postProcess -time 10 -parallel > log.postProcess 2>&1) ||
        { echo "pitzDailyColumnsParallel: simpleFoam -postProcess -parallel failed"; exit 1; }
    echo "== pitzDaily nearWallFields, columnAverage (-postProcess, 4 processors)"
    if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -strict -postProcess -time 10 -parallel > log.vela 2>&1); then
        for i in 0 1 2 3; do
            fs=(UNear pNear kN UN2 'ca1:columnAverage(p)' 'ca1:columnAverage(U)' 'ca2:columnAverage(k)')
            python3 "$HERE/../solvers/compare_fields.py" "${p}_vela/processor$i/10" "$p/processor$i/10" 1e-9 "${fs[@]}" || fail=1
            python3 "$HERE/compare_postprocessing.py" "${p}_vela/processor$i" "$p/processor$i" 1e-9 --time 10 \
                --patch-fields "${fs[@]}" || fail=1
        done
    else
        echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
    fi
fi

# --- pitzDaily -postProcess: setFlow (mode function; v1912 scales the cells
# and the flux but not the fixedValue patches, and reverses after
# reverseTime).
c="$WORK/pitzDailySetFlow"
newCase "$WORK/pitzDaily" "$c"
mkdir -p "$c/10" && for f in p U k epsilon nut phi; do cp "$WORK/pitzDaily/10/$f" "$c/10/"; done
setFunctions "$c" '    sf { type setFlow; libs ("libfieldFunctionObjects.so"); mode function; scale table ((0 1) (20 0.2)); reverseTime 3; velocity (1 2 0.5); }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam -postProcess -latestTime > log.postProcess 2>&1) || { echo "pitzDailySetFlow: failed"; exit 1; }
echo "== pitzDaily setFlow (-postProcess)"
if "$BUILD/vela" -strict -postProcess -latestTime -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-12 --time 10 --patch-fields U phi || fail=1
    python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/10" "$c/10" 1e-12 U phi || fail=1
else
    echo "  vela -postProcess failed"; tail "${c}_vela/log.vela"; fail=1
fi

# --- pitzDaily -postProcess: regionSizeDistribution of k (a solver field)
# and of alpha (a copy of k read from the time directory);
# stabilityBlendingFactor on checkMesh's quality fields.
c="$WORK/pitzDailyRegions"
newCase "$WORK/pitzDaily" "$c"
for t in 5 10; do
    mkdir -p "$c/$t" && for f in p U k epsilon nut phi; do cp "$WORK/pitzDaily/$t/$f" "$c/$t/"; done
    sed 's/object      k;/object      alpha;/' "$c/$t/k" > "$c/$t/alpha"
done
(cd "$c" && of checkMesh -writeFields '(nonOrthoAngle skewness faceWeight)' -time '1:' > log.checkMesh 2>&1) ||
    { echo "pitzDailyRegions: checkMesh failed"; exit 1; }
setFunctions "$c" '    rsd1 { type regionSizeDistribution; libs ("libfieldFunctionObjects.so"); field k; threshold 0.5; nBins 10; maxDiameter 0.05; setFormat raw; fields (p U k); patches (outlet); }
    rsd2 { type regionSizeDistribution; libs ("libfieldFunctionObjects.so"); field alpha; threshold 1.2; nBins 6; maxDiameter 0.03; minDiameter 0.001; setFormat raw; fields (U); patches (inlet lowerWall); }
    rf { type readFields; libs ("libfieldFunctionObjects.so"); fields (nonOrthoAngle skewness faceWeight); }
    sbf
    {
        type stabilityBlendingFactor; libs ("libfieldFunctionObjects.so"); field U; switchResiduals no; switchCo no;
        switchNonOrtho yes; maxNonOrthogonality 2; minNonOrthogonality 5; switchSkewness yes; minSkewness 0.2; maxSkewness 0.1;
        switchFaceWeight yes; minFaceWeight 0.5; maxFaceWeight 0.45; switchGradCc yes; minGradCc 2.0003; maxGradCc 1.9999;
    }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam -postProcess -time '1:' > log.postProcess 2>&1) || { echo "pitzDailyRegions: failed"; exit 1; }
echo "== pitzDaily regionSizeDistribution, stabilityBlendingFactor (-postProcess)"
if "$BUILD/vela" -strict -postProcess -time '1:' -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-9 || fail=1
    for t in 5 10; do
        python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$t" "$c/$t" 1e-12 k_liquidCore k_background alpha_liquidCore \
            alpha_background || fail=1
    done
else
    echo "  vela -postProcess failed"; tail "${c}_vela/log.vela"; fail=1
fi

# Decomposed (4 processors, 2 x 2): regions joined across processor patches
# (the distributions are identical to the serial ones, as v1912's).
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    p="${c}Parallel"
    newCase "$c" "$p"
    for t in 5 10; do
        mkdir -p "$p/$t" && for f in p U k epsilon nut phi alpha nonOrthoAngle skewness faceWeight; do
            [ -f "$c/$t/$f" ] && cp "$c/$t/$f" "$p/$t/"; done
    done
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod simple;\nsimpleCoeffs { n (2 2 1); delta 0.001; }\n' \
        > "$p/system/decomposeParDict"
    (cd "$p" && decomposePar -time '0:' > log.decomposePar 2>&1) || { echo "pitzDailyRegionsParallel: decomposePar failed"; exit 1; }
    rm -rf "${p}_vela" && cp -r "$p" "${p}_vela"
    (cd "$p" && $MPIRUN -np 4 -x LD_PRELOAD="$PRELOAD" simpleFoam -postProcess -time '1:' -parallel > log.postProcess 2>&1) ||
        { echo "pitzDailyRegionsParallel: simpleFoam -postProcess -parallel failed"; exit 1; }
    echo "== pitzDaily regionSizeDistribution, stabilityBlendingFactor (-postProcess, 4 processors)"
    if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np 4 "$BUILD/vela" -strict -postProcess -time '1:' -parallel > log.vela 2>&1); then
        python3 "$HERE/compare_postprocessing.py" "${p}_vela" "$p" 1e-9 || fail=1
        for t in 5 10; do
            for i in 0 1 2 3; do
                python3 "$HERE/../solvers/compare_fields.py" "${p}_vela/processor$i/$t" "$p/processor$i/$t" 1e-12 \
                    k_liquidCore k_background alpha_liquidCore alpha_background || fail=1
            done
        done
    else
        echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
    fi
fi

# --- pitzDaily SpalartAllmarasDDES (pisoFoam LES tutorial, fixed inlet):
# DESModelRegions with -postProcess on the fields OpenFOAM wrote.
c="$WORK/pitzDailyDES"
if [ -d "$TUT/incompressible/pisoFoam/LES/pitzDaily" ]; then
    newCase "$TUT/incompressible/pisoFoam/LES/pitzDaily" "$c"
    cp -r "$WORK/pitzDaily/constant/polyMesh" "$c/constant/"
    fd -entry LES/LESModel -set SpalartAllmarasDDES "$c/constant/turbulenceProperties"
    fd -entry wallDist -set "{ method meshWave; }" "$c/system/fvSchemes"
    fd -entry 'divSchemes/div(phi,nuTilda)' -add 'Gauss limitedLinear 1' "$c/system/fvSchemes"
    fd -entry boundaryField/inlet -set "{ type fixedValue; value uniform (10 0 0); }" "$c/0/U"
    fd -entry endTime -set 0.0002 "$c/system/controlDict"
    fd -entry writeInterval -set 20 "$c/system/controlDict"
    setFunctions "$c" ''
    (cd "$c" && of pisoFoam > log.pisoFoam 2>&1) || { echo "pitzDailyDES: pisoFoam failed"; tail "$c/log.pisoFoam"; exit 1; }
    setFunctions "$c" '    des { type DESModelRegions; libs ("libfieldFunctionObjects.so"); }'
    rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
    (cd "$c" && of pisoFoam -postProcess -latestTime > log.postProcess 2>&1) || { echo "pitzDailyDES: -postProcess failed"; exit 1; }
    echo "== pitzDaily SpalartAllmarasDDES: DESModelRegions (-postProcess)"
    if "$BUILD/vela" -strict -postProcess -latestTime -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
        python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-9 --time 0.0002 --patch-fields des || fail=1
        python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/0.0002" "$c/0.0002" 0 des || fail=1
    else
        echo "  vela -postProcess failed"; tail "${c}_vela/log.vela"; fail=1
    fi
fi

# --- pitzDaily runTimeControl: the run stops (writing its fields) when a
# condition holds; conditions with one groupID must all hold. The last case
# restarts from time 3 (conditions count the absolute time index). The last
# two count 7 simulated seconds with maxDuration (the clock before 0.13),
# the second over a restart at time 5 from OpenFOAM's state (startTime 1).
rtcCases=('c1 { type equationInitialResidual; fields (p U); value 0.06; mode minimum; }'
    'c1 { type equationMaxIter; fields (p); threshold 260; }'
    'c1 { type minTimeStep; minValue 2; groupID 1; } c2 { type equationInitialResidual; fields (p); value 0.1; mode minimum; groupID 1; }'
    'c1 { type equationInitialResidual; fields (U); value 0.05; mode maximum; }'
    'c1 { type equationInitialResidual; fields (p); value 0.15; mode minimum; }'
    'c1 { type maxDuration; duration 7; }'
    'c1 { type maxDuration; duration 7; }')
for i in "${!rtcCases[@]}"; do
    c="$WORK/pitzDailyRtc$i"
    newCase "$WORK/pitzDaily" "$c"
    fd -entry endTime -set 30 "$c/system/controlDict"
    fd -entry writeInterval -set 100 "$c/system/controlDict"
    setFunctions "$c" "    rtc { type runTimeControl; libs (\"libutilityFunctionObjects.so\"); conditions { ${rtcCases[$i]} } }"
    if [ "$i" = 4 ]; then  # restart from time 3
        fd -entry endTime -set 3 "$c/system/controlDict"
        fd -entry writeInterval -set 3 "$c/system/controlDict"
        fd -entry functions/rtc/enabled -add false "$c/system/controlDict"
        (cd "$c" && of simpleFoam > log.start 2>&1) || { echo "pitzDailyRtc$i: start failed"; exit 1; }
        fd -entry functions/rtc/enabled -remove "$c/system/controlDict"
        fd -entry startFrom -set latestTime "$c/system/controlDict"
        fd -entry endTime -set 30 "$c/system/controlDict"
        fd -entry writeInterval -set 100 "$c/system/controlDict"
        [ -d "$c/3" ] || { echo "pitzDailyRtc$i: no time 3 to restart from"; exit 1; }
    fi
    if [ "$i" = 6 ]; then  # restart from time 5 with the condition's state
        fd -entry endTime -set 5 "$c/system/controlDict"
        fd -entry writeInterval -set 5 "$c/system/controlDict"
        (cd "$c" && of simpleFoam > log.start 2>&1) || { echo "pitzDailyRtc$i: start failed"; exit 1; }
        grep -q "startTime *1;" "$c/5/uniform/functionObjects/functionObjectProperties" ||
            { echo "pitzDailyRtc$i: OpenFOAM kept no maxDuration start"; exit 1; }
        fd -entry startFrom -set latestTime "$c/system/controlDict"
        fd -entry endTime -set 30 "$c/system/controlDict"
        fd -entry writeInterval -set 100 "$c/system/controlDict"
    fi
    rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
    (cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pitzDailyRtc$i: simpleFoam failed"; exit 1; }
    "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
    tOf=$(cd "$c" && ls -d [1-9]* | sort -n | tail -1)
    tVela=$(cd "${c}_vela" && ls -d [1-9]* | sort -n | tail -1)
    echo "== pitzDaily runTimeControl $i: OpenFOAM stopped at $tOf, VelaCFD at $tVela"
    if [ "$tOf" = "$tVela" ] && [ "$tOf" != 30 ]; then
        python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$tOf" "$c/$tOf" 1e-6 U p || fail=1
    else
        echo "  FAILED: different stop times"; fail=1
    fi
done

# --- pitzDaily (steady) ddt2: OpenFOAM's ddt2 stops reading at a steady
# default ddt scheme and writes nothing; so must Vela.
c="$WORK/pitzDailyDdt2"
newCase "$WORK/pitzDaily" "$c"
fd -entry endTime -set 2 "$c/system/controlDict"
fd -entry writeInterval -set 2 "$c/system/controlDict"
setFunctions "$c" "    d2 { type ddt2; libs (\"libfieldFunctionObjects.so\"); fields (p U); }"
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pitzDailyDdt2: simpleFoam failed"; exit 1; }
"$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
echo "== pitzDaily steady ddt2"
for d in "$c" "${c}_vela"; do
    if ls "$d/2" | grep -q "ddt"; then echo "  FAILED: $d/2 has a ddt2 field: $(ls "$d/2" | grep ddt)"; fail=1; fi
done
grep -q "ddt2 function object not appropriate for steady-state" "${c}_vela/log.vela" ||
    { echo "  FAILED: no steady-state warning from Vela"; fail=1; }
python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/2" "$c/2" 1e-6 U p || fail=1

# --- pitzDaily solverInfo executing every step, writing at write times: the
# table row comes from execute, so OpenFOAM writes one per step (VelaCFD
# wrote them at the write times before 0.13).
c="$WORK/pitzDailySolverInfoRows"
newCase "$WORK/pitzDaily" "$c"
fd -entry endTime -set 6 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
setFunctions "$c" "    si { type solverInfo; libs (\"libutilityFunctionObjects.so\"); fields (U p); executeControl timeStep; executeInterval 1; writeControl writeTime; }"
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pitzDailySolverInfoRows: simpleFoam failed"; exit 1; }
"$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
echo "== pitzDaily solverInfo rows at every execution"
nOf=$(grep -vc '^#' "$c/postProcessing/si/0/solverInfo.dat")
nVela=$(grep -vc '^#' "${c}_vela/postProcessing/si/0/solverInfo.dat" || true)
[ "$nOf" = 6 ] || { echo "  FAILED: OpenFOAM wrote $nOf rows, not 6"; fail=1; }
[ "$nVela" = "$nOf" ] || { echo "  FAILED: VelaCFD wrote $nVela rows, OpenFOAM $nOf"; fail=1; }
python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-6 || fail=1

# --- pitzDaily probes with includeOutOfBounds false: v1912 leaves out the
# columns of a probe outside the mesh (VelaCFD ignored the keyword before
# 0.13 and wrote them as -1e+300).
c="$WORK/pitzDailyProbesInBounds"
newCase "$WORK/pitzDaily" "$c"
fd -entry endTime -set 3 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
setFunctions "$c" "    probesIn { type probes; libs (\"libsampling.so\"); fields (p U); probeLocations ((0.01 0 0) (5 5 5) (0.1 0.01 0)); includeOutOfBounds false; }"
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pitzDailyProbesInBounds: simpleFoam failed"; exit 1; }
"$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
echo "== pitzDaily probes includeOutOfBounds false"
for f in p U; do
    if diff <(head -5 "$c/postProcessing/probesIn/0/$f") <(head -5 "${c}_vela/postProcessing/probesIn/0/$f") > /dev/null; then
        echo "  probesIn/0/$f header: identical"
    else echo "  probesIn/0/$f header differs  FAILED"; fail=1; fi
done
grep -q -- "-1e+300" "${c}_vela/postProcessing/probesIn/0/p" && { echo "  FAILED: the probe outside the mesh is written"; fail=1; }
python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-6 || fail=1

# --- pitzDaily limitFields (k, max 0.1, every step): the clipped inlet
# fixedValue keeps its clipped value, and the function object writes k at
# its own write times (2, 4) as well as the solver at the case's (3).
# (VelaCFD before 0.13 restored the inlet's 0.375 at the next step and
# wrote k at the case's write times only.)
c="$WORK/pitzDailyLimitFields"
newCase "$WORK/pitzDaily" "$c"
fd -entry endTime -set 4 "$c/system/controlDict"
fd -entry writeInterval -set 3 "$c/system/controlDict"
setFunctions "$c" "    limit { type limitFields; libs (\"libfieldFunctionObjects.so\"); fields (k); limit max; max 0.1; executeControl timeStep; executeInterval 1; writeControl timeStep; writeInterval 2; }"
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pitzDailyLimitFields: simpleFoam failed"; exit 1; }
"$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
echo "== pitzDaily limitFields k"
for t in 2 3 4; do
    [ -f "${c}_vela/$t/k" ] || { echo "  FAILED: VelaCFD wrote no k at $t"; fail=1; continue; }
    python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$t" "$c/$t" 1e-6 k || fail=1
done
python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/3" "$c/3" 1e-6 U p epsilon nut || fail=1

# --- pitzDaily abort: the run ends when the file appears. The file is time
# 3's U (written at time 3), so the request comes deterministically at the
# end of step 3; the actions take effect from step 4.
for action in writeNow nextWrite noWriteNow; do
    c="$WORK/pitzDailyAbort_$action"
    newCase "$WORK/pitzDaily" "$c"
    fd -entry endTime -set 20 "$c/system/controlDict"
    setFunctions "$c" "    ab { type abort; libs (\"libutilityFunctionObjects.so\"); file \"\$FOAM_CASE/3/U\"; action $action; }"
    fd -entry writeInterval -set 3 "$c/system/controlDict"
    rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
    (cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pitzDailyAbort_$action: simpleFoam failed"; exit 1; }
    "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1 || { echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1; }
    tOf=$(cd "$c" && ls -d [1-9]* 2>/dev/null | sort -n | tr '\n' ' ')
    tVela=$(cd "${c}_vela" && ls -d [1-9]* 2>/dev/null | sort -n | tr '\n' ' ')
    sOf=$(grep -c '^Time = ' "$c/log.simpleFoam")
    sVela=$(grep -c '^Time = ' "${c}_vela/log.vela")
    echo "== pitzDaily abort $action: OpenFOAM ran $sOf steps, wrote $tOf; VelaCFD ran $sVela, wrote $tVela"
    if [ "$tOf" = "$tVela" ] && [ "$sOf" = "$sVela" ] && [ "$sOf" != 20 ]; then
        last=$(cd "$c" && ls -d [1-9]* | sort -n | tail -1)
        [ -f "$c/$last/p" ] && { python3 "$HERE/../solvers/compare_fields.py" "${c}_vela/$last" "$c/$last" 1e-6 p || fail=1; }
    else
        echo "  FAILED: different stop"; fail=1
    fi
done

# --- compressible cavity (rhoPimpleFoam): MachNo, wallHeatFlux, yPlus,
# wallShearStress. The side walls are held at 350 K, so heat flows in. Both
# codes run the function objects on the same stored fields (-postProcess on
# OpenFOAM's times; the solvers themselves are compared in
# tests/compressible): laminar with the enthalpy and with the internal
# energy (alphaEff = Cp/Cv alpha), and kOmegaSST (alphat added).
if command -v rhoPimpleFoam >/dev/null; then
    for energy in h e ras; do
        c="$WORK/rhoCavity_$energy"
        newCase "$TUT/compressible/rhoPimpleFoam/RAS/cavity" "$c"
        if [ "$energy" = ras ]; then
            # kOmegaSST with wall functions: a 30 m/s lid puts the wall y+
            # above the laminar limit, so alphat is non-zero on the walls.
            fd -entry boundaryField/movingWall/value -set 'uniform (30 0 0)' "$c/0/U"
            fd -entry deltaT -set 0.0001 "$c/system/controlDict"
        else
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
                > "$c/constant/turbulenceProperties"
            rm -f "$c"/0/{k,epsilon,omega,nut,alphat}
        fi
        fd -entry functions -remove "$c/system/controlDict" || true
        fd -entry boundaryField/fixedWalls -set '{ type fixedValue; value uniform 350; }' "$c/0/T"
        if [ "$energy" = e ]; then
            fd -entry thermoType/thermo -set eConst "$c/constant/thermophysicalProperties"
            fd -entry thermoType/energy -set sensibleInternalEnergy "$c/constant/thermophysicalProperties"
            fd -entry mixture/thermodynamics/Cp -remove "$c/constant/thermophysicalProperties"
            fd -entry mixture/thermodynamics/Cv -set 720 "$c/constant/thermophysicalProperties"
            fd -entry 'divSchemes/div(phi,e)' -add "$(foamDictionary -entry 'divSchemes/div(phi,h)' -value "$c/system/fvSchemes")" \
                "$c/system/fvSchemes"
            fd -entry 'divSchemes/div(phiv,p)' -add "Gauss linear" "$c/system/fvSchemes"
        fi
        sed -i 's/(U|h|/(U|h|e|/g' "$c/system/fvSolution"
        fd -entry writeFormat -set ascii "$c/system/controlDict"
        tight "$c" p pFinal '"rho.*"' '"(U|h|e|R|k|epsilon|omega)"' '"(U|h|e|R|k|epsilon|omega)Final"'
        fd -entry endTime -set 0.02 "$c/system/controlDict"
        fd -entry writeInterval -set 0.01 "$c/system/controlDict"
        setFunctions "$c" '
    Ma { type MachNo; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    whf { type wallHeatFlux; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    yp { type yPlus; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    wss { type wallShearStress; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    htc { type heatTransferCoeff; libs ("libfieldFunctionObjects.so"); field T; patches (movingWall fixedWalls); htcModel fixedReferenceTemperature; TRef 300; writeControl writeTime; }
    htc2 { type heatTransferCoeff; libs ("libfieldFunctionObjects.so"); field T; patches ("(moving|fixed).*"); htcModel localReferenceTemperature; result htc2; writeControl writeTime; }'
        (cd "$c" && blockMesh > log.blockMesh 2>&1 && of rhoPimpleFoam > log.rhoPimpleFoam 2>&1) ||
            { echo "rhoCavity_$energy: rhoPimpleFoam failed"; tail "$c/log.rhoPimpleFoam"; exit 1; }
        v="${c}_vela"
        rm -rf "$v" && cp -r "$c" "$v" && rm -rf "$v/postProcessing" && rm -f "$v"/0.0*/{Ma,wallHeatFlux,yPlus,wallShearStress,'heatTransferCoeff(T)',htc2}
        echo "== compressible cavity ($energy): MachNo, wallHeatFlux, yPlus, wallShearStress, heatTransferCoeff (-postProcess)"
        if "$BUILD/vela" -strict -postProcess -time '0.01:' -case "$v" > "$v/log.vela" 2>&1; then
            python3 "$HERE/compare_postprocessing.py" "$v" "$c" 1e-6 --time 0.02 \
                --patch-fields wallHeatFlux yPlus wallShearStress Ma 'heatTransferCoeff(T)' htc2 || fail=1
            for t in 0.01 0.02; do python3 "$HERE/../solvers/compare_fields.py" "$v/$t" "$c/$t" 1e-9 Ma || fail=1; done
        else
            echo "  vela -postProcess failed"; tail "$v/log.vela"; fail=1
        fi
        # Mass-flux forms of CourantNo, PecletNo and pressure, as -funcs calls.
        echo "== compressible cavity ($energy): CourantNo, PecletNo, static/total pressure (-postProcess -funcs)"
        funcs='(CourantNo PecletNo staticPressure totalPressureCompressible)'
        (cd "$c" && of rhoPimpleFoam -postProcess -time 0.02 -funcs "$funcs" > log.funcs 2>&1) ||
            { echo "  rhoPimpleFoam -postProcess failed"; tail "$c/log.funcs"; fail=1; }
        if "$BUILD/vela" -strict -postProcess -time 0.02 -funcs "$funcs" -case "$v" > "$v/log.funcs" 2>&1; then
            python3 "$HERE/../solvers/compare_fields.py" "$v/0.02" "$c/0.02" 1e-9 Co Pe 'static(p)' 'total(p)' || fail=1
        else
            echo "  vela -postProcess -funcs failed"; tail "$v/log.funcs"; fail=1
        fi
    done
    # forces, forceCoeffs and scalarTransport in a compressible run (p in
    # Pa, viscous stress (mu + rho nut) dev(twoSymm(grad U)), the scalar
    # carried by the mass flux with ddt(rho, s) and D = mu + mut), laminar
    # and with kOmegaSST; the RAS walls use nutUSpaldingWallFunction and
    # compressible::alphatJayatillekeWallFunction, with a cooled lid so
    # that heat flows through walls on both sides of the thermal sublayer
    # (yPlus there is nutUSpaldingWallFunction's iterated u_tau).
    for kind in laminar ras; do
        name="rhoCavityForces_$kind"
        c="$WORK/$name"
        newCase "$WORK/rhoCavity_$( [ $kind = ras ] && echo ras || echo h )" "$c"
        rm -rf "$c"/0.0* "$c/postProcessing"
        fd -entry deltaT -set 0.0001 "$c/system/controlDict"
        fd -entry boundaryField/movingWall -set '{ type fixedValue; value uniform 250; }' "$c/0/T"
        if [ "$kind" = ras ]; then
            for w in movingWall fixedWalls; do
                fd -entry "boundaryField/$w" -set '{ type compressible::alphatJayatillekeWallFunction; Prt 0.85; value uniform 0; }' "$c/0/alphat"
                fd -entry "boundaryField/$w" -set '{ type nutUSpaldingWallFunction; value uniform 0; }' "$c/0/nut"
            done
        fi
        scalarField "$c/0/s" "movingWall { type fixedValue; value uniform 1; }" "fixedWalls { type zeroGradient; }" \
            "frontAndBack { type empty; }"
        fd -entry 'divSchemes/div(phi,s)' -add "Gauss limitedLinear 1" "$c/system/fvSchemes"
        fd -entry 'solvers/s' -add '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 5000; }' \
            "$c/system/fvSolution"
        setFunctions "$c" '
    forces1 { type forces; libs ("libforces.so"); patches (movingWall fixedWalls); CofR (0.05 0.05 0); }
    coeffs1
    {
        type forceCoeffs; libs ("libforces.so"); patches (fixedWalls); rho rho; rhoInf 1.2; pRef 1e5;
        CofR (0.05 0.05 0); liftDir (0 1 0); dragDir (1 0 0); magUInf 30; lRef 0.1; Aref 0.001;
    }
    s1 { type scalarTransport; libs ("libsolverFunctionObjects.so"); field s; alphaD 2; alphaDt 3; }
    yp { type yPlus; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }'
        v="${c}_vela"
        rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
        (cd "$c" && of rhoPimpleFoam > log.rhoPimpleFoam 2>&1) ||
            { echo "$name: rhoPimpleFoam failed"; tail "$c/log.rhoPimpleFoam"; exit 1; }
        echo "== $name (vela -strict as rhoPimpleFoam): forces, forceCoeffs, scalarTransport"
        if "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1; then
            python3 "$HERE/compare_postprocessing.py" "$v" "$c" 1e-6 --time 0.02 --patch-fields yPlus || fail=1
            python3 "$HERE/../solvers/compare_fields.py" "$v/0.02" "$c/0.02" 1e-6 s T || fail=1
            if [ "$kind" = ras ]; then
                python3 "$HERE/compare_patch_values.py" "$v/0.02" "$c/0.02" 1e-6 alphat movingWall fixedWalls || fail=1
            fi
        else
            echo "  vela failed"; tail "$v/log.vela"; fail=1
        fi
        # Must-fail control: mu x 1.001.
        python3 "$HERE/../compressible/perturb_mu.py" "${v}_control" 1.001
        if "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 &&
            python3 "$HERE/compare_postprocessing.py" "${v}_control" "$c" 1e-6 > "${v}_control/compare.txt" &&
            python3 "$HERE/../solvers/compare_fields.py" "${v}_control/0.02" "$c/0.02" 1e-6 s >> "${v}_control/compare.txt"; then
            echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in mu"
            cat "${v}_control/compare.txt"; fail=1
        else
            echo "  must-fail control: detected (as required)"
        fi
    done
    # The v1912 squareBend tutorial's own function objects (rhoSimpleFoam,
    # coarsened, tight solvers): derivedFields (rhoU, pTotal), a surfaces
    # function object with a surfaces dictionary, surfaceFormat none and
    # stored planes trimmed by bounds, surfaceFieldValue on those planes
    # (regionType functionObjectSurface: areaNormalIntegrate, uniformity,
    # weighted operations with the scalar T and the vector rhoU as weights)
    # and isentropic pressure, and the distanceSurface plane3 (angledPlane.obj)
    # with its uniformity UI3.
    c="$WORK/squareBendSampling"
    newCase "$TUT/compressible/rhoSimpleFoam/squareBend" "$c"
    sed -i 's/( 20 20 20)/(5 5 5)/; s/(200 20 20)/(40 5 5)/; s/( 30 20 20)/(8 5 5)/g' "$c/system/blockMeshDict"
    fd -entry boundaryField/inlet -set "{ type fixedValue; value uniform (20 0 0); }" "$c/0/U"
    fd -entry SIMPLE/residualControl -remove "$c/system/fvSolution"
    sed -i 's/^endTime .*/endTime 6;/; s/^writeInterval .*/writeInterval 3;/; s/^writePrecision .*/writePrecision 12;/' \
        "$c/system/controlDict"
    sed -i 's/writeControl    none;/writeControl    writeTime;/' "$c/system/derivedFields"
    # (After the edits above: foamDictionary writes the included files
    # into controlDict.)
    tight "$c" p '"(U|e|k|epsilon)"'
    v="${c}_vela"
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "squareBendSampling: blockMesh failed"; exit 1; }
    rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
    (cd "$c" && of rhoSimpleFoam > log.rhoSimpleFoam 2>&1) ||
        { echo "squareBendSampling: rhoSimpleFoam failed"; tail "$c/log.rhoSimpleFoam"; exit 1; }
    echo "== squareBendSampling (vela -strict as rhoSimpleFoam): the tutorial's sampling function objects"
    if "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1; then
        python3 "$HERE/compare_postprocessing.py" "$v" "$c" 1e-6 --time 6 || fail=1
        python3 "$HERE/../solvers/compare_fields.py" "$v/6" "$c/6" 1e-6 rhoU pTotal isentropicP || fail=1
    else
        echo "  vela failed"; tail "$v/log.vela"; fail=1
    fi
    # Must-fail control: mu x 1.001.
    python3 "$HERE/../compressible/perturb_mu.py" "${v}_control" 1.001
    if "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 &&
        python3 "$HERE/compare_postprocessing.py" "${v}_control" "$c" 1e-6 > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in mu"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # The same with the incompressible tutorial (simpleFoam squareBend,
    # k-epsilon): its sampling, derived fields and the distanceSurface plane3
    # with UI3. From 3 OpenFOAM iterations with upwind U, k and epsilon: from
    # the uniform start, limitedLinear's limiter is decided by the sign of
    # round-off in the gradients (face values equal), which differs between
    # the codes. The inlet p keeps zeroGradient without the tutorial's unread
    # mixed-style entries.
    s="$WORK/squareBendIncStart"
    newCase "$TUT/incompressible/simpleFoam/squareBend" "$s"
    sed -i 's/( 20 20 20)/(5 5 5)/; s/(200 20 20)/(40 5 5)/; s/( 30 20 20)/(8 5 5)/g' "$s/system/blockMeshDict"
    fd -entry SIMPLE/residualControl -remove "$s/system/fvSolution" || true
    fd -entry boundaryField/inlet -set "{ type zeroGradient; }" "$s/0/p"
    fd -entry oversetInterpolation -remove "$s/system/fvSchemes"
    sed -i 's/^endTime .*/endTime 6;/; s/^writeInterval .*/writeInterval 3;/; s/^writePrecision .*/writePrecision 12;/' \
        "$s/system/controlDict"
    sed -i 's/writeControl    none;/writeControl    writeTime;/' "$s/system/derivedFields"
    tight "$s" p U k '"(epsilon|omega)"'
    (cd "$s" && blockMesh > log.blockMesh 2>&1) || { echo "squareBendIncStart: blockMesh failed"; exit 1; }
    c="$WORK/squareBendIncSampling"
    rm -rf "$c" && cp -r "$s" "$c"
    fd -entry functions -remove "$s/system/controlDict"
    for k in U k epsilon; do fd -entry "divSchemes/div(phi,$k)" -set "bounded Gauss upwind" "$s/system/fvSchemes"; done
    sed -i 's/^endTime .*/endTime 3;/' "$s/system/controlDict"
    (cd "$s" && of simpleFoam > log.simpleFoam 2>&1) ||
        { echo "squareBendIncStart: simpleFoam failed"; tail "$s/log.simpleFoam"; exit 1; }
    rm -rf "$c/0" && cp -r "$s/3" "$c/0" && rm -rf "$c/0/uniform"
    v="${c}_vela"
    rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
    (cd "$c" && of simpleFoam > log.simpleFoam 2>&1) ||
        { echo "squareBendIncSampling: simpleFoam failed"; tail "$c/log.simpleFoam"; exit 1; }
    echo "== squareBendIncSampling (vela -strict as simpleFoam): the tutorial's sampling with distanceSurface"
    if "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1; then
        python3 "$HERE/compare_postprocessing.py" "$v" "$c" 1e-6 --time 6 || fail=1
        python3 "$HERE/../solvers/compare_fields.py" "$v/6" "$c/6" 1e-6 p U k epsilon rhoU pTotal || fail=1
    else
        echo "  vela failed"; tail "$v/log.vela"; fail=1
    fi
    python3 "$HERE/../solvers/perturb_nu.py" "${v}_control" 1.001
    if "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 &&
        python3 "$HERE/compare_postprocessing.py" "${v}_control" "$c" 1e-6 > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in nu"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # thermoCoupleProbes: bead temperatures heated by convection (Whitaker
    # sphere correlation) and by a radiation field G read with readFields.
    # It executes every third step and writes every second, so the bead is
    # heated over one time step only in steps where it executes or writes.
    # Tight RKCK45 tolerances (OpenFOAM's error is then below 1e-9), then a
    # restart from 0.001 that reads the bead temperatures OpenFOAM stored in
    # uniform/functionObjects/functionObjectProperties.
    c="$WORK/rhoCavityThermoCouple"
    newCase "$WORK/rhoCavity_h" "$c"
    rm -rf "$c"/0.0* "$c/postProcessing"
    fd -entry deltaT -set 0.0001 "$c/system/controlDict"
    fd -entry endTime -set 0.002 "$c/system/controlDict"
    fd -entry writeInterval -set 0.001 "$c/system/controlDict"
    fd -entry writePrecision -set 12 "$c/system/controlDict"
    fd -entry startFrom -set latestTime "$c/system/controlDict"
    printf '%s\n' 'FoamFile { version 2.0; format ascii; class volScalarField; object G; }' \
        'dimensions [1 0 -3 0 0 0 0];' 'internalField uniform 1000;' \
        'boundaryField { movingWall { type zeroGradient; } fixedWalls { type zeroGradient; } frontAndBack { type empty; } }' \
        > "$c/0/G"
    setFunctions "$c" '
    rf { type readFields; libs ("libfieldFunctionObjects.so"); fields (G); }
    tcprobes
    {
        type thermoCoupleProbes; libs ("libutilityFunctionObjects.so");
        probeLocations ((0.05 0.05 0.005) (0.02 0.08 0.005) (0.05 0.095 0.005) (0.003 0.003 0.005));
        fields (T); radiationField G; rho 1000; Cp 100; d 0.001; epsilon 0.8;
        solver RKCK45; absTol 1e-12; relTol 1e-12;
        executeControl timeStep; executeInterval 3; writeControl timeStep; writeInterval 2;
    }'
    v="${c}_vela"
    rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
    sed -i 's/Cp 100;/Cp 100.1;/' "${v}_control/system/controlDict"
    (cd "$c" && of rhoPimpleFoam > log.rhoPimpleFoam 2>&1) ||
        { echo "rhoCavityThermoCouple: rhoPimpleFoam failed"; tail "$c/log.rhoPimpleFoam"; exit 1; }
    # The restart: OpenFOAM's fields and bead state at 0.001.
    r="$WORK/rhoCavityThermoCoupleRestart"
    rm -rf "$r" "${r}_vela" && mkdir "$r" && cp -r "$c"/{0,0.001,constant,system} "$r/" && cp "$c/0/G" "$r/0.001/"
    cp -r "$r" "${r}_vela"
    (cd "$r" && of rhoPimpleFoam > log.rhoPimpleFoam 2>&1) ||
        { echo "rhoCavityThermoCoupleRestart: rhoPimpleFoam failed"; tail "$r/log.rhoPimpleFoam"; exit 1; }
    echo "== rhoCavityThermoCouple (vela -strict as rhoPimpleFoam): thermoCoupleProbes, run and restart"
    for pair in "$v:$c" "${r}_vela:$r"; do
        a=${pair%%:*} b=${pair#*:}
        if "$BUILD/vela" -strict -case "$a" > "$a/log.vela" 2>&1; then
            python3 "$HERE/compare_postprocessing.py" "$a" "$b" 1e-9 || fail=1
            cmp "$a/0.002/uniform/functionObjects/functionObjectProperties" \
                "$b/0.002/uniform/functionObjects/functionObjectProperties" >/dev/null ||
                [ "$(grep Tc "$a/0.002/uniform/functionObjects/functionObjectProperties")" = \
                    "$(grep Tc "$b/0.002/uniform/functionObjects/functionObjectProperties")" ] ||
                { echo "  $(basename "$a"): stored bead temperatures differ at 0.002"; fail=1; }
        else
            echo "  vela failed"; tail "$a/log.vela"; fail=1
        fi
    done
    # Decomposed (2 processors): each processor integrates its own beads and
    # stores all of them in its functionObjectProperties.
    if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
        MPIRUN=${MPIRUN:-mpirun --oversubscribe}
        [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
        p="$WORK/rhoCavityThermoCoupleParallel"
        rm -rf "$p" "${p}_vela" && mkdir "$p" && cp -r "$c"/{0,constant,system} "$p/" && rm -rf "$p/postProcessing"
        printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\nsimpleCoeffs { n (2 1 1); delta 0.001; }\n' \
            > "$p/system/decomposeParDict"
        (cd "$p" && decomposePar > log.decomposePar 2>&1) || { echo "rhoCavityThermoCoupleParallel: decomposePar failed"; exit 1; }
        cp -r "$p" "${p}_vela"
        (cd "$p" && $MPIRUN -np 2 -x LD_PRELOAD="$PRELOAD" rhoPimpleFoam -parallel > log.rhoPimpleFoam 2>&1) ||
            { echo "rhoCavityThermoCoupleParallel: rhoPimpleFoam -parallel failed"; tail "$p/log.rhoPimpleFoam"; exit 1; }
        echo "== rhoCavityThermoCouple (2 processors)"
        if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
            python3 "$HERE/compare_postprocessing.py" "${p}_vela" "$p" 1e-9 || fail=1
            for q in 0 1; do
                [ "$(grep Tc "${p}_vela/processor$q/0.002/uniform/functionObjects/functionObjectProperties")" = \
                    "$(grep Tc "$p/processor$q/0.002/uniform/functionObjects/functionObjectProperties")" ] ||
                    { echo "  processor$q: stored bead temperatures differ at 0.002"; fail=1; }
            done
        else
            echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
        fi
    fi
    # Must-fail control: the bead Cp x 1.001.
    if "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 &&
        python3 "$HERE/compare_postprocessing.py" "${v}_control" "$c" 1e-9 > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in the bead Cp"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # The same beads with interpolationScheme cellPoint (the tutorial
    # thermocoupleTestCase's setting): T, |U|, rho, kappa = Cp alpha, mu, Cp
    # and G are all interpolated from cell and boundary values. The corner
    # bead (0.003 0.003) uses wall values. Control: the bead Cp x 1.001.
    k="$WORK/rhoCavityThermoCoupleCellPoint"
    rm -rf "$k" "${k}_vela" "${k}_control" && mkdir "$k" && cp -r "$c"/{0,constant,system} "$k/"
    sed -i 's/fields (T); radiationField G;/fields (T); interpolationScheme cellPoint; radiationField G;/' \
        "$k/system/controlDict"
    grep -q 'interpolationScheme cellPoint' "$k/system/controlDict" || { echo "cellPoint edit failed"; exit 1; }
    cp -r "$k" "${k}_vela" && cp -r "$k" "${k}_control"
    sed -i 's/Cp 100;/Cp 100.1;/' "${k}_control/system/controlDict"
    (cd "$k" && of rhoPimpleFoam > log.rhoPimpleFoam 2>&1) ||
        { echo "rhoCavityThermoCoupleCellPoint: rhoPimpleFoam failed"; tail "$k/log.rhoPimpleFoam"; exit 1; }
    echo "== rhoCavityThermoCoupleCellPoint (vela -strict as rhoPimpleFoam): thermoCoupleProbes with cellPoint"
    if "$BUILD/vela" -strict -case "${k}_vela" > "${k}_vela/log.vela" 2>&1; then
        python3 "$HERE/compare_postprocessing.py" "${k}_vela" "$k" 1e-9 || fail=1
        [ "$(grep Tc "${k}_vela/0.002/uniform/functionObjects/functionObjectProperties")" = \
            "$(grep Tc "$k/0.002/uniform/functionObjects/functionObjectProperties")" ] ||
            { echo "  stored bead temperatures differ at 0.002"; fail=1; }
    else
        echo "  vela failed"; tail "${k}_vela/log.vela"; fail=1
    fi
    if "$BUILD/vela" -strict -case "${k}_control" > "${k}_control/log.vela" 2>&1 &&
        python3 "$HERE/compare_postprocessing.py" "${k}_control" "$k" 1e-9 > "${k}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in the bead Cp"
        cat "${k}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # The thermocoupleTestCase tutorial itself (buoyantPimpleFoam, fvDOM:
    # the bead reads the radiation model's G), on a 6x6x6 mesh with a second
    # bead near the hot wall corner, with the tutorial's ODE solver (rodas23,
    # relTol 1e-8: its truncation error shows at 1e-6, so VelaCFD has to take
    # OpenFOAM's adaptive steps). Control: the bead epsilon x 1.001.
    t="$WORK/thermocoupleTestCase"
    rm -rf "$t" "${t}_vela" "${t}_control"
    cp -r "$TUT/heatTransfer/buoyantPimpleFoam/thermocoupleTestCase" "$t" && chmod -R u+w "$t"
    find "$t" -name '*.gz' -exec gunzip {} +
    sed -i 's/(20 20 20)/(6 6 6)/' "$t/system/blockMeshDict"
    (cd "$t" && blockMesh > log.blockMesh 2>&1) || { echo "thermocoupleTestCase: blockMesh failed"; exit 1; }
    fd -entry endTime -set 0.3 "$t/system/controlDict"
    fd -entry writeInterval -set 0.3 "$t/system/controlDict"
    fd -entry writePrecision -set 12 "$t/system/controlDict"
    fd -entry functions/probes/probeLocations -set "((0.5 0.5 0.5) (0.03 0.05 0.97))" "$t/system/controlDict"
    grep -q 'interpolationScheme cellPoint' "$t/system/controlDict" || { echo "thermocoupleTestCase: no cellPoint"; exit 1; }
    grep -q 'solver *rodas23' "$t/system/controlDict" || { echo "thermocoupleTestCase: no rodas23"; exit 1; }
    for q in $(foamDictionary -entry solvers -keywords "$t/system/fvSolution"); do
        fd -entry "solvers/$q/tolerance" -set 1e-13 "$t/system/fvSolution"
        fd -entry "solvers/$q/relTol" -set 0 "$t/system/fvSolution"
        fd -entry "solvers/$q/maxIter" -set 2000 "$t/system/fvSolution"
    done
    cp -r "$t" "${t}_vela" && cp -r "$t" "${t}_control"
    fd -entry functions/probes/epsilon -set 0.85085 "${t}_control/system/controlDict"
    (cd "$t" && of buoyantPimpleFoam > log.buoyantPimpleFoam 2>&1) ||
        { echo "thermocoupleTestCase: buoyantPimpleFoam failed"; tail "$t/log.buoyantPimpleFoam"; exit 1; }
    echo "== thermocoupleTestCase (vela -strict as buoyantPimpleFoam): thermoCoupleProbes with cellPoint and fvDOM G"
    if "$BUILD/vela" -strict -case "${t}_vela" > "${t}_vela/log.vela" 2>&1; then
        python3 "$HERE/compare_postprocessing.py" "${t}_vela" "$t" 1e-9 || fail=1
    else
        echo "  vela failed"; tail "${t}_vela/log.vela"; fail=1
    fi
    if "$BUILD/vela" -strict -case "${t}_control" > "${t}_control/log.vela" 2>&1 &&
        python3 "$HERE/compare_postprocessing.py" "${t}_control" "$t" 1e-9 > "${t}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see a 0.1% change in the bead epsilon"
        cat "${t}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
else
    echo "== compressible cavity skipped (no rhoPimpleFoam)"
fi

# --- AMIWeights on the pipeCyclic tutorial (cyclicAMI, refined so that the
# faces overlap up to several neighbours): weight sums and neighbour counts
# per side. The counts are exact; the weight sums agree to about 1e-7 (v1912's
# own sums exceed 1 by up to 7e-7 from its face-intersection round-off).
source "$HERE/../solvers/cyclic_cases.sh"
c="$WORK/pipeAMIWeights"
pipeCase "$c" cyclicAMI refine
fd -entry endTime -set 2 "$c/system/controlDict"
setFunctions "$c" '    aw { type AMIWeights; libs ("libfieldFunctionObjects.so"); writeFields no; }'
rm -rf "${c}_vela" && cp -r "$c" "${c}_vela"
(cd "$c" && of simpleFoam > log.simpleFoam 2>&1) || { echo "pipeAMIWeights: simpleFoam failed"; tail "$c/log.simpleFoam"; exit 1; }
echo "== pipe AMIWeights"
if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-6 || fail=1
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi

# Decomposed: the statistics of the whole pair, and a "distributed" column
# (true when the pair is split between processors: 3 processors along the
# pipe; false with every face of the pair on processor 0, by a manual
# decomposition).
if [ "${VELA_SKIP_PARALLEL:-0}" != 1 ] && command -v mpirun >/dev/null && command -v decomposePar >/dev/null; then
    MPIRUN=${MPIRUN:-mpirun --oversubscribe}
    [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
    for v in split whole; do
        p="$WORK/pipeAMIWeightsParallel_$v"
        newCase "$c" "$p"
        if [ $v = split ]; then
            n=3
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 3;\nmethod simple;\nsimpleCoeffs { n (1 1 3); delta 0.001; }\n' \
                > "$p/system/decomposeParDict"
        else
            n=2
            python3 - "$p" <<'PYEOF'
import re, sys
c = sys.argv[1]
s = open(c + "/constant/polyMesh/owner").read()
own = list(map(int, re.search(r"\n(\d+)\n\(\n(.*?)\n\)", s, re.S).group(2).split()))
nCells = int(re.search(r"nCells:\s*(\d+)", s).group(1))
b = open(c + "/constant/polyMesh/boundary").read()
side = set()
for name in ("side1", "side2"):
    e = re.search(name + r"\s*\{[^}]*?nFaces\s+(\d+);\s*startFace\s+(\d+);", b, re.S)
    n, start = int(e.group(1)), int(e.group(2))
    side.update(own[start:start + n])
lab = [0 if i in side else i % 2 for i in range(nCells)]
open(c + "/constant/cellDecomposition", "w").write(
    "FoamFile { version 2.0; format ascii; class labelList; object cellDecomposition; }\n%d\n(\n%s\n)\n"
    % (nCells, "\n".join(map(str, lab))))
PYEOF
            printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod manual;\nmanualCoeffs { dataFile "cellDecomposition"; }\n' \
                > "$p/system/decomposeParDict"
        fi
        (cd "$p" && decomposePar > log.decomposePar 2>&1) || { echo "pipeAMIWeightsParallel: decomposePar failed"; exit 1; }
        rm -rf "${p}_vela" && cp -r "$p" "${p}_vela"
        (cd "$p" && $MPIRUN -np $n -x LD_PRELOAD="$PRELOAD" simpleFoam -parallel > log.simpleFoam 2>&1) ||
            { echo "pipeAMIWeightsParallel: simpleFoam -parallel failed"; exit 1; }
        echo "== pipe AMIWeights ($v, $n processors)"
        if (cd "${p}_vela" && OMP_NUM_THREADS=1 $MPIRUN -np $n "$BUILD/vela" -parallel -strict > log.vela 2>&1); then
            python3 "$HERE/compare_postprocessing.py" "${p}_vela" "$p" 1e-6 || fail=1
        else
            echo "  vela -parallel failed"; tail "${p}_vela/log.vela"; fail=1
        fi
    done
fi

# --- injectorPipe (rhoSimpleFoam tutorial, snappyHexMesh mesh): STL planes
# sampled with sampledTriSurfaceMesh (source cells, store true, surfaceFormat
# none), fluxSummary functionObjectSurface of the sampled rhoU, fieldAverage
# with subRegion on the stored surfaces, and surfaceFieldValue
# weightedAreaIntegrate on them. Plane x = 0.25 lies on mesh faces (snapped
# to within 1e-5), where only v1912's rule (nearest centre among the cells
# whose bounding box meets the surface's box) picks the same cells. Both
# codes post-process OpenFOAM's fields after 4 iterations (the tutorial's
# scalarTransport replaced by readFields, with a non-trivial tracer0), then
# Vela runs the tutorial itself for 4 iterations. Control: plane-0.25 moved
# by 5e-6 in x.
if command -v rhoSimpleFoam >/dev/null && command -v snappyHexMesh >/dev/null; then
    ip="$WORK/injectorPipe"
    rm -rf "$ip" "${ip}_pp" "${ip}_pp_vela" "${ip}_pp_control" "${ip}_vela"
    cp -r "$TUT/compressible/rhoSimpleFoam/gasMixing/injectorPipe" "$ip" && chmod -R u+w "$ip"
    find "$ip" -name '*.gz' -exec gunzip {} +
    (cd "$ip" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 && blockMesh > log.blockMesh 2>&1 &&
        snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) || { echo "injectorPipe: meshing failed"; exit 1; }
    rm -rf "$ip/0" && cp -r "$ip/0.orig" "$ip/0"
    # Dimensioned rhoMin/rhoMax entries as plain numbers.
    sed -i -E 's/^(\s*)(rhoM(in|ax))\s+rhoM(in|ax)\s+\[[^]]*\]\s+/\1\2 /' "$ip/system/fvSolution"
    fd -entry endTime -set 4 "$ip/system/controlDict"
    fd -entry writeInterval -set 4 "$ip/system/controlDict"
    fd -entry writeFormat -set ascii "$ip/system/controlDict"
    fd -entry writePrecision -set 12 "$ip/system/controlDict"
    for q in $(foamDictionary -entry solvers -keywords "$ip/system/fvSolution"); do
        fd -entry "solvers/$q/tolerance" -set 1e-12 "$ip/system/fvSolution"
        fd -entry "solvers/$q/relTol" -set 0 "$ip/system/fvSolution"
        fd -entry "solvers/$q/maxIter" -set 3000 "$ip/system/fvSolution"
    done
    cp -r "$ip" "${ip}_vela"
    (cd "$ip" && of rhoSimpleFoam > log.rhoSimpleFoam 2>&1) ||
        { echo "injectorPipe: rhoSimpleFoam failed"; tail "$ip/log.rhoSimpleFoam"; exit 1; }
    pp="${ip}_pp"
    mkdir "$pp" && cp -r "$ip"/{constant,system} "$pp/" && mkdir "$pp/4"
    for f in T U alphat epsilon k nut p phi rho; do cp "$ip/4/$f" "$pp/4/"; done
    python3 - "$pp/4" <<'EOF'
import re, sys
d = sys.argv[1]
t = open(d + "/T").read().replace("object      T;", "object      tracer0;")
open(d + "/tracer0", "w").write(re.sub(r"dimensions\s+\[[^\]]*\];", "dimensions      [0 0 0 0 0 0 0];", t))
EOF
    # (foamDictionary expanded the #include'd function objects.)
    fd -entry functions/tracer0 -remove "$pp/system/controlDict"
    fd -entry functions/rf -add "{ type readFields; libs (fieldFunctionObjects); fields (tracer0); }" \
        "$pp/system/controlDict"
    grep -q 'scalarTransport' "$pp/system/controlDict" && { echo "injectorPipe: scalarTransport still there"; exit 1; }
    cp -r "$pp" "${pp}_vela" && cp -r "$pp" "${pp}_control"
    sed -i -E 's/vertex 0\.25 /vertex 0.250005 /' "${pp}_control/constant/triSurface/plane-0.25.stl"
    (cd "$pp" && of rhoSimpleFoam -postProcess -latestTime > log.postProcess 2>&1) ||
        { echo "injectorPipe: rhoSimpleFoam -postProcess failed"; tail "$pp/log.postProcess"; exit 1; }
    echo "== injectorPipe (vela -postProcess -strict as rhoSimpleFoam): STL surfaces, fluxSummary, fieldAverage subRegion"
    surfMeans() {  # vela-case reference-case
        python3 - "$1" "$2" <<'EOF'
import os, re, sys
def read(p):
    t = open(p).read()
    m = re.search(r"value\s+(nonuniform List<(\w+)>\s*(\d+)\s*\((.*)\)\s*;|uniform\s+(.*?);)", t, re.S)
    if m.group(5) is not None:
        return ["uniform " + m.group(5)]
    if m.group(2) == "vector":
        return [tuple(map(float, x.split())) for x in re.findall(r"\(([^()]*)\)", m.group(4))]
    return [float(x) for x in m.group(4).split()]
a, b = sys.argv[1] + "/4/functionObjectObjects", sys.argv[2] + "/4/functionObjectObjects"
bad = 0
for s in sorted(os.listdir(b)):
    for f in sorted(os.listdir(b + "/" + s)):
        p = a + "/" + s + "/" + f
        if not os.path.exists(p):
            print("  %s/%s: missing" % (s, f)); bad = 1; continue
        x, y = read(p), read(b + "/" + s + "/" + f)
        ok = x == y
        print("  %s/%s: %d faces, %s" % (s, f, len(y), "identical" if ok else "DIFFER"))
        bad |= not ok
sys.exit(bad)
EOF
    }
    if (cd "${pp}_vela" && "$BUILD/vela" -postProcess -strict -latestTime > log.vela 2>&1); then
        python3 "$HERE/compare_postprocessing.py" "${pp}_vela" "$pp" 1e-12 || fail=1
        surfMeans "${pp}_vela" "$pp" || fail=1
    else
        echo "  vela failed"; tail "${pp}_vela/log.vela"; fail=1
    fi
    if (cd "${pp}_control" && "$BUILD/vela" -postProcess -strict -latestTime > log.vela 2>&1) &&
        python3 "$HERE/compare_postprocessing.py" "${pp}_control" "$pp" 1e-12 > "${pp}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the cell choice on plane-0.25"
        cat "${pp}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
    # The tutorial itself runs (4 iterations; its fvSolution has entries
    # v1912 does not read either, so not -strict).
    echo "== injectorPipe tutorial (vela as rhoSimpleFoam, 4 iterations)"
    if "$BUILD/vela" -case "${ip}_vela" > "${ip}_vela/log.vela" 2>&1 &&
        [ -f "${ip}_vela/postProcessing/flux/0/sampled.plane-0.45.dat" ] &&
        [ -f "${ip}_vela/4/functionObjectObjects/sampled.plane-0.45/UMean" ]; then
        echo "  ran, flux and surface averages written"
    else
        echo "  vela failed"; tail "${ip}_vela/log.vela"; fail=1
    fi
else
    echo "== injectorPipe skipped (no rhoSimpleFoam/snappyHexMesh)"
fi

# --- energySpectrum on a 16^3 box of cubic cells (lid-driven, from a
# smooth three-dimensional velocity field): the binned spectrum at each
# write time (box size a power of two, then 0.1).
c="$WORK/boxEnergySpectrum"
newCase "$WORK/cavity" "$c"
cat > "$c/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
scale 0.125;
vertices ( (0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1) );
blocks ( hex (0 1 2 3 4 5 6 7) (16 16 16) simpleGrading (1 1 1) );
boundary
(
    movingWall { type wall; faces ((3 7 6 2)); }
    fixedWalls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (0 3 2 1) (4 5 6 7)); }
);
EOF
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "boxEnergySpectrum: blockMesh failed"; exit 1; }
python3 - "$c" <<'PY2'
import math, sys
c = sys.argv[1]; N = 16; v = []
for k in range(N):
    for j in range(N):
        for i in range(N):
            x, y, z = (i + .5) / N, (j + .5) / N, (k + .5) / N
            v.append((math.sin(math.pi * x) ** 2 * math.sin(2 * math.pi * y) * math.sin(math.pi * z),
                      -math.sin(2 * math.pi * x) * math.sin(math.pi * y) ** 2 * math.sin(math.pi * z) + 0.1 * math.cos(6 * math.pi * z),
                      0.2 * math.sin(4 * math.pi * x + 2 * math.pi * y)))
open(c + "/0/U", "w").write("FoamFile { version 2.0; format ascii; class volVectorField; object U; }\n"
    "dimensions [0 1 -1 0 0 0 0];\ninternalField nonuniform List<vector> %d\n(\n%s\n);\n"
    "boundaryField { movingWall { type fixedValue; value uniform (1 0 0); } fixedWalls { type noSlip; } }\n"
    % (len(v), "\n".join("(%.17g %.17g %.17g)" % t for t in v)))
open(c + "/0/p", "w").write("FoamFile { version 2.0; format ascii; class volScalarField; object p; }\n"
    "dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\n"
    "boundaryField { movingWall { type zeroGradient; } fixedWalls { type zeroGradient; } }\n")
PY2
rm -f "$c/0/s"
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
setFunctions "$c" '    es { type energySpectrum; libs ("librandomProcessesFunctionObjects.so"); }'
rm -rf "${c}_vela" "${c}_control" && cp -r "$c" "${c}_vela" && cp -r "$c" "${c}_control"
python3 "$HERE/../solvers/perturb_nu.py" "${c}_control" 1.001
(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "boxEnergySpectrum: pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
echo "== box energySpectrum"
cat > "$c/compare_es.py" <<'PY2'
import os, sys
a, b = sys.argv[1], sys.argv[2]
times = sorted(os.listdir(b + "/postProcessing/es"), key=float)
ok = times == sorted(os.listdir(a + "/postProcessing/es"), key=float) and len(times) == 2
for t in times:
    la = open(f"{a}/postProcessing/es/{t}/es.dat").read().splitlines()
    lb = open(f"{b}/postProcessing/es/{t}/es.dat").read().splitlines()
    ok = ok and la[:2] == lb[:2] and len(la) == len(lb) == 18
    ra = [[float(x) for x in l.split()] for l in la[2:]]
    rb = [[float(x) for x in l.split()] for l in lb[2:]]
    scale = max(r[1] for r in rb)
    d = max(abs(p[1] - q[1]) / scale for p, q in zip(ra, rb))
    same_k = all(abs(p[0] - q[0]) <= 1e-12 * q[0] for p, q in zip(ra, rb))
    print(f"  es {t}: kappa {'OK' if same_k else 'FAILED'}, E max difference {d:.1e} of max E")
    ok = ok and same_k and d < 1e-8
print("  energySpectrum:", "OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
PY2
if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    python3 "$c/compare_es.py" "${c}_vela" "$c" || fail=1
    "$BUILD/vela" -strict -case "${c}_control" > "${c}_control/log.vela" 2>&1 || true
    if python3 "$c/compare_es.py" "${c}_control" "$c" > "${c}_control/compare.txt" 2>&1; then
        echo "  must-fail control (nu x 1.001): PASSED the comparison"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi
# The same box at L = 0.1 (not a power of two): v1912 computes each mode's
# bin from the cell centres in floating point, so half-integer ties round
# by the centres' last bits; VelaCFD evaluates the same expressions.
c2="$WORK/boxEnergySpectrumL01"
rm -rf "${c2:?}" "${c2}_vela" "${c2}_control"
cp -r "$c" "$c2"
rm -rf "$c2"/0.0* "$c2/postProcessing" "$c2"/log.*
sed -i 's/^scale 0.125;/scale 0.1;/' "$c2/system/blockMeshDict"
(cd "$c2" && blockMesh > log.blockMesh 2>&1) || { echo "boxEnergySpectrumL01: blockMesh failed"; exit 1; }
cp -r "$c2" "${c2}_vela" && cp -r "$c2" "${c2}_control"
python3 "$HERE/../solvers/perturb_nu.py" "${c2}_control" 1.001
(cd "$c2" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "boxEnergySpectrumL01: pimpleFoam failed"; exit 1; }
echo "== box energySpectrum, L = 0.1"
if "$BUILD/vela" -strict -case "${c2}_vela" > "${c2}_vela/log.vela" 2>&1; then
    python3 "$c/compare_es.py" "${c2}_vela" "$c2" || fail=1
    "$BUILD/vela" -strict -case "${c2}_control" > "${c2}_control/log.vela" 2>&1 || true
    if python3 "$c/compare_es.py" "${c2}_control" "$c2" > "${c2}_control/compare.txt" 2>&1; then
        echo "  must-fail control (nu x 1.001): PASSED the comparison"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
else
    echo "  vela failed"; tail "${c2}_vela/log.vela"; fail=1
fi

# --- wallBoundedStreamLine on a 3D lid-driven cavity (all six sides walls,
# graded, lid moving diagonally): tracks of nearWallFields' UNear seeded on
# every face of frontAndBack (patchSeed). Forward raw tracks with the lid a
# wall, backward vtk tracks with the lid a plain patch (tracks stop there).
# The tracks run edge to edge over the wall triangles, so a wrong lifeTime
# cost or stopping rule changes the number of samples. Must-fail control:
# lifeTime 99 instead of 100. The subset variant seeds a random 100 of the
# 240 faces (v1912 shuffles the faces with its Random(0)), with the set in
# the old patchSeedCoeffs form beside an unused uniformCoeffs (motorBike).
for variant in wall patch subset; do
    c="$WORK/cavityWallTracks_$variant"
    newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
    sed -i 's/(\([01]\) \([01]\) 0.1)/(\1 \2 0.4)/; s/(20 20 1) simpleGrading (1 1 1)/(12 10 6) simpleGrading (2 1 0.5)/' \
        "$c/system/blockMeshDict"
    sed -i '/frontAndBack/,/}/s/type empty/type wall/' "$c/system/blockMeshDict"
    sed -i '/frontAndBack/,/}/s/type *empty;/type noSlip;/; s/uniform (1 0 0)/uniform (1 0 0.5)/' "$c/0/U"
    sed -i '/frontAndBack/,/}/s/type *empty;/type zeroGradient;/' "$c/0/p"
    fd -entry endTime -set 0.3 "$c/system/controlDict"
    fd -entry deltaT -set 0.005 "$c/system/controlDict"
    fd -entry writeInterval -set 60 "$c/system/controlDict"
    fd -entry writePrecision -set 15 "$c/system/controlDict"
    (cd "$c" && blockMesh > log.blockMesh 2>&1 && of icoFoam > log.icoFoam 2>&1) ||
        { echo "cavityWallTracks: icoFoam failed"; tail "$c/log.icoFoam"; exit 1; }
    if [ "$variant" = patch ]; then
        sed -i '/movingWall/,/}/s/type *wall;/type patch;/' "$c/constant/polyMesh/boundary"
        track='setFormat vtk; trackForward false; fields (p UNear);'  # U is round-off on walls
    else
        track='setFormat raw; trackForward true; fields (p U UNear);'
    fi
    funcs="
    near { type nearWallFields; libs (fieldFunctionObjects); fields ((U UNear)); patches (frontAndBack); distance 0.02; }
    wbs
    {
        type wallBoundedStreamLine; libs (fieldFunctionObjects); U UNear; $track lifeTime 100;
        cloud wallTracks; interpolationScheme cellPoint;
        seedSampleSet { type patchSeed; patches (frontAndBack); axis xyz; maxPoints 1000; }
    }"
    if [ "$variant" = subset ]; then
        funcs=${funcs/'{ type patchSeed; patches (frontAndBack); axis xyz; maxPoints 1000; }'/'{ type patchSeed;
            uniformCoeffs { axis x; start (0 0 0); end (1 1 1); nPoints 3; }
            patchSeedCoeffs { patches (frontAndBack); axis xyz; maxPoints 100; } }'}
    fi
    sed -i '/^functions/,$d' "$c/system/controlDict"
    printf 'functions\n{%s\n}\n' "$funcs" >> "$c/system/controlDict"
    rm -rf "${c}_vela" "${c}_control" && cp -r "$c" "${c}_vela" && cp -r "$c" "${c}_control"
    sed -i 's/lifeTime 100;/lifeTime 99;/' "${c}_control/system/controlDict"
    (cd "$c" && of icoFoam -postProcess -time 0.3 > log.postProcess 2>&1) ||
        { echo "cavityWallTracks: icoFoam -postProcess failed"; tail "$c/log.postProcess"; exit 1; }
    echo "== cavity wallBoundedStreamLine (lid $variant)"
    for x in "${c}_vela" "${c}_control"; do
        (cd "$x" && "$BUILD/vela" -strict -postProcess -time 0.3 > log.vela 2>&1) ||
            { echo "  vela -postProcess failed in $x"; tail "$x/log.vela"; fail=1; continue 2; }
    done
    python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-6 || fail=1
    if python3 "$HERE/compare_postprocessing.py" "${c}_control" "$c" 1e-6 > "${c}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# --- adaptive refinement (dynamicRefineFvMesh): the 3-D cavity refined and
# unrefined in every step (as cavityRefine in tests/solvers), with the lid
# moving out of the symmetry plane so that minima and maxima have one place.
# The function objects follow the mesh as v1912's do: probes find their
# cells again, surfaceFieldValue writes its header again with the new faces
# and area, volFieldValue keeps the header of the starting mesh, and the
# averages are mapped like the solver's fields. The two codes number new
# cells differently, so the fields are compared matched by position.
refineFOCase() {  # name "functions" "compared fields"
local fields=$3
local c="$WORK/$1" v x
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
sed -i 's/(20 20 1)/(8 8 8)/; s/empty/wall/; s/ 0\.1)/ 1)/' "$c/system/blockMeshDict"
fd -entry application -set pimpleFoam "$c/system/controlDict"
fd -entry endTime -set 0.1 "$c/system/controlDict"
fd -entry writeInterval -set 4 "$c/system/controlDict"
fd -entry writePrecision -set 16 "$c/system/controlDict"
fd -entry transportModel -add Newtonian "$c/constant/transportProperties"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
fd -entry boundaryField/movingWall/value -set 'uniform (1 0 0.3)' "$c/0/U"
fd -entry boundaryField/frontAndBack -set '{ type noSlip; }' "$c/0/U"
fd -entry boundaryField/frontAndBack -set '{ type zeroGradient; }' "$c/0/p"
fd -entry 'divSchemes/div((nuEff*dev2(T(grad(U)))))' -add 'Gauss linear' "$c/system/fvSchemes"
cat > "$c/system/fvSolution" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    "p|pFinal" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }
    "U|UFinal" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
EOF2
cat > "$c/constant/dynamicMeshDict" <<'EOF2'
FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }
dynamicFvMesh dynamicRefineFvMesh;
refineInterval 1; field p; lowerRefineLevel 0.02; upperRefineLevel 10; unrefineLevel 0.01;
nBufferLayers 1; maxRefinement 2; maxCells 200000; correctFluxes ((phi none)); dumpLevel true;
EOF2
(cd "$c" && blockMesh > log.blockMesh 2>&1)
setFunctions "$c" "$2"
v="${c}_vela"
rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "$1: pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
echo "== $1 (adaptive refinement, vela -strict as pimpleFoam)"
python3 "$HERE/../solvers/perturb_nu.py" "${v}_control" 1.001
# Refinement takes the mesh past 10k cells, where GPU builds' solverSelection
# auto runs GAMG as GAMG-preconditioned PCG and solverInfo names it GAMGPCG
# (RTX 4090, 2026-12-30; residuals still 3e-10). Keep OpenFOAM's GAMG here.
for x in "$v" "${v}_control"; do
    VELA_AUTO_KRYLOV_MIN_CELLS=0 "$BUILD/vela" -strict -case "$x" > "$x/log.vela" 2>&1 || { echo "  vela failed in $x"; tail "$x/log.vela"; fail=1; }
done
refinedOk() {  # vela-case
    local t
    python3 "$HERE/compare_postprocessing.py" "$1" "$c" 1e-8 &&
        for t in 0.02 0.1; do
            python3 "$HERE/../solvers/compare_refined.py" "$1" "$t" "$c" "$t" 1e-9 \
                $fields || return 1
        done
}
refinedOk "$v" || fail=1
if refinedOk "${v}_control" > "${v}_control/compare.txt" 2>&1; then
    echo "  must-fail control: PASSED the comparison"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi
}
refineFOCase cavityRefineFO '
    forces { type forces; libs ("libforces.so"); patches (movingWall); rho rhoInf; rhoInf 1; CofR (0.05 0.05 0.05); }
    coeffs { type forceCoeffs; libs ("libforces.so"); patches (movingWall fixedWalls); rho rhoInf; rhoInf 1; CofR (0.05 0.05 0.05); liftDir (0 1 0); dragDir (1 0 0); magUInf 1; lRef 0.1; Aref 0.01; }
    minMaxU { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (U); location false; }
    vol { type volFieldValue; libs ("libfieldFunctionObjects.so"); fields (p U); operation volAverage; regionType all; writeFields false; }
    volMax { type volFieldValue; libs ("libfieldFunctionObjects.so"); fields (p); operation max; regionType all; writeFields false; }
    surf { type surfaceFieldValue; libs ("libfieldFunctionObjects.so"); fields (p U); operation areaAverage; regionType patch; name movingWall; writeFields false; }
    avg { type fieldAverage; libs ("libfieldFunctionObjects.so"); writeControl writeTime; fields ( U { mean on; prime2Mean on; base time; } p { mean on; prime2Mean on; base iteration; } ); }
    info { type solverInfo; libs ("libutilityFunctionObjects.so"); fields (U p); }
    Co { type CourantNo; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    vort { type vorticity; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    Q { type Q; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    probes { type probes; libs ("libsampling.so"); fields (p U UMean); probeLocations ((0.0503 0.0913 0.0511) (0.0217 0.0231 0.0492) (0.0961 0.0968 0.0507)); }
    minMax { type fieldMinMax; libs ("libfieldFunctionObjects.so"); fields (p Co); location true; }
    wss { type wallShearStress; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }' "U p UMean UPrime2Mean pMean pPrime2Mean vorticity Q Co"
# The field function objects that are made again on each refined mesh
# (v1912's flux function object names its result interpolate(U)).
refineFOCase cavityRefineFO2 '
    magU { type mag; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    compU { type components; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    gradp { type grad; libs ("libfieldFunctionObjects.so"); field p; writeControl writeTime; }
    Pe { type PecletNo; libs ("libfieldFunctionObjects.so"); writeControl writeTime; }
    zg { type zeroGradient; libs ("libfieldFunctionObjects.so"); fields (p U); writeControl writeTime; }
    si { type surfaceInterpolate; libs ("libfieldFunctionObjects.so"); fields ((p pf) (U Uf2)); writeControl writeTime; }
    fl { type flux; libs ("libfieldFunctionObjects.so"); field U; writeControl writeTime; }
    ext { type fieldExtents; libs ("libfieldFunctionObjects.so"); fields (p U); threshold 0.5; }
    hist { type histogram; libs ("libfieldFunctionObjects.so"); field p; nBins 6; setFormat raw; }
    wd { type writeDictionary; libs ("libutilityFunctionObjects.so"); dictNames (fvSolution); }
    sets1 { type sets; libs ("libsampling.so"); writeControl writeTime; interpolationScheme cell; setFormat raw; fields (p U);
        sets ( lineU { type uniform; axis distance; start (0.0113 0.0117 0.0521); end (0.0871 0.0913 0.0477); nPoints 9; }
               lineF { type face; axis xyz; start (0.0503 0.001 0.0511); end (0.0503 0.099 0.0511); }
               lineM { type midPoint; axis y; start (0.0731 0.001 0.0287); end (0.0731 0.099 0.0287); }
               cloud1 { type cloud; axis xyz; points ((0.0213 0.0891 0.0517) (0.0791 0.0211 0.0333)); } ); }' \
    "U p mag(U) Ux Uy Uz grad(p) zeroGradient(p) zeroGradient(U) pf Uf2 interpolate(U) Pe"

# --- surfaceMountedCube initChannel (boundaryFoam): surfaces written as
# boundaryData (the timeVaryingMappedFixedValue input of fullCase) on the
# cyclic inlet, with U and turbulenceFields' L, nuTilda and the symmetric
# tensor R (its values on the coupled faces are the evaluated coupled values).
c="$WORK/initChannel"
rm -rf "$c" && cp -r "$TUT/incompressible/pimpleFoam/LES/surfaceMountedCube/initChannel" "$c" && chmod -R u+w "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "initChannel: blockMesh failed"; exit 1; }
fd -entry endTime -set 3 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
tight "$c" U '"(k|epsilon|R|nuTilda)"'
rm -rf "${c}_vela" "${c}_control" && cp -r "$c" "${c}_vela" && cp -r "$c" "${c}_control"
python3 "$HERE/../solvers/perturb_nu.py" "${c}_control" 1.001
(cd "$c" && of boundaryFoam > log.boundaryFoam 2>&1) || { echo "initChannel: boundaryFoam failed"; tail "$c/log.boundaryFoam"; exit 1; }
echo "== initChannel boundaryData surfaces"
cat > "$c/compare_bd.py" <<'PY2'
import os, re, sys
a, b = sys.argv[1], sys.argv[2]
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
def values(p):
    t = open(p).read()
    return [float(x) for x in num.findall(t[t.index("("):])]
root = "postProcessing/surfaces/inlet"
ok = True
files = sorted(os.path.relpath(os.path.join(d, f), f"{b}/{root}") for d, _, fs in os.walk(f"{b}/{root}") for f in fs)
mine = sorted(os.path.relpath(os.path.join(d, f), f"{a}/{root}") for d, _, fs in os.walk(f"{a}/{root}") for f in fs)
if files != mine or len(files) != 13:
    print("  file lists differ:", mine, files); ok = False
for f in files:
    if not os.path.exists(f"{a}/{root}/{f}"): continue
    va, vb = values(f"{a}/{root}/{f}"), values(f"{b}/{root}/{f}")
    la, lb = open(f"{a}/{root}/{f}").read().splitlines(), open(f"{b}/{root}/{f}").read().splitlines()
    scale = max(abs(x) for x in vb) or 1
    d = max(abs(x - y) for x, y in zip(va, vb)) / scale if len(va) == len(vb) else float("inf")
    same = len(la) == len(lb) and all(len(x.split()) == len(y.split()) for x, y in zip(la, lb))
    ok = ok and same and d < 1e-9
    print(f"  {f}: layout {'OK' if same else 'FAILED'}, max difference {d:.1e}")
print("  boundaryData:", "OK" if ok else "FAILED")
sys.exit(0 if ok else 1)
PY2
if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    python3 "$c/compare_bd.py" "${c}_vela" "$c" || fail=1
    "$BUILD/vela" -strict -case "${c}_control" > "${c}_control/log.vela" 2>&1 || true
    if python3 "$c/compare_bd.py" "${c}_control" "$c" > "${c}_control/compare.txt" 2>&1; then
        echo "  must-fail control (nu x 1.001): PASSED the comparison"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi

# --- cavity: surfaces with surfaceFormat ensight (v1912 ensightSurfaceWriter):
# collated ascii and binary (fieldsDict, case, geometry, data/<index>), face
# and point values on patches and on a sampled plane (polygons in v1912's
# walk order), and uncollated (<time>/<field>/<surface>.case). Ascii values
# have 6 digits, so a last-digit flip is 1e-5 of the largest value: compared
# at 2e-5 (the nu x 1.001 control differs by 1e-3).
c="$WORK/cavityEnsight"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "cavityEnsight: blockMesh failed"; exit 1; }
fd -entry endTime -set 0.015 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
tight "$c" p pFinal U
setFunctions "$c" '    surfEns { type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat ensight;
        formatOptions { ensight { format ascii; } } interpolationScheme cellPoint; fields (p U);
        surfaces ( lid { type patch; patches (movingWall); interpolate false; }
                   wallPts { type patch; patches (fixedWalls); interpolate true; }
                   planeX { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.0512 0 0); normal (1 0 0); } interpolate false; triangulate false; } ); }
    surfEnsBin { type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat ensight;
        formatOptions { ensight { format binary; collateTimes true; } } interpolationScheme cellPoint; fields (U p);
        surfaces ( lid { type patch; patches (movingWall); interpolate true; }
                   planeX { type plane; planeType pointAndNormal; pointAndNormalDict { point (0.0512 0 0); normal (1 0 0); } interpolate true; triangulate false; } ); }
    surfEnsUnc { type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat ensight;
        formatOptions { ensight { collateTimes false; } } fields (p U);
        surfaces ( lid { type patch; patches (movingWall); interpolate false; } ); }'
rm -rf "${c}_vela" "${c}_control" && cp -r "$c" "${c}_vela" && cp -r "$c" "${c}_control"
python3 "$HERE/../solvers/perturb_nu.py" "${c}_control" 1.001
(cd "$c" && of icoFoam > log.icoFoam 2>&1) || { echo "cavityEnsight: icoFoam failed"; tail "$c/log.icoFoam"; exit 1; }
echo "== cavity surfaces (surfaceFormat ensight)"
ensDirs="surfEns/lid surfEns/wallPts surfEns/planeX surfEnsBin/lid surfEnsBin/planeX surfEnsUnc"
if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    for d in $ensDirs; do
        echo "  $d:"
        python3 "$HERE/compare_ensight.py" "${c}_vela/postProcessing/$d" "$c/postProcessing/$d" 2e-5 || fail=1
    done
    "$BUILD/vela" -strict -case "${c}_control" > "${c}_control/log.vela" 2>&1 || true
    if python3 "$HERE/compare_ensight.py" "${c}_control/postProcessing/surfEns/lid" "$c/postProcessing/surfEns/lid" 2e-5 \
        > "${c}_control/compare.txt" 2>&1; then
        echo "  must-fail control (nu x 1.001): PASSED the comparison"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi

# --- 3-D cavity (walls all round): regularised cuttingPlane (v1912
# isoSurface point algorithm: cell centres and interior mesh points snap to
# the plane), face and point values, an unregularised cut of the same plane,
# and isoSurface surfaces of p (cut anew at every write). Raw surfaces, the
# points within 1e-12 (the iso surfaces move with p's round-off).
c="$WORK/cavity3dCut"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
sed -i 's/(20 20 1)/(9 11 7)/; s/^convertToMeters.*/convertToMeters 0.1;/; s/type empty;/type wall;/' "$c/system/blockMeshDict"
sed -i 's/type  *empty;/type noSlip;/' "$c/0/U"
sed -i 's/type  *empty;/type zeroGradient;/' "$c/0/p"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "cavity3dCut: blockMesh failed"; exit 1; }
fd -entry endTime -set 0.01 "$c/system/controlDict"
fd -entry writeInterval -set 1 "$c/system/controlDict"
tight "$c" p pFinal U
setFunctions "$c" '    cuts { type surfaces; libs ("libsampling.so"); writeControl writeTime; surfaceFormat raw; interpolationScheme cellPoint; fields (p U);
        surfaces ( slantF { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.0503 0.0497 0.00511); normal (1 0.37 0.21); } interpolate false; }
                   slantP { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.0503 0.0497 0.00511); normal (1 0.37 0.21); } interpolate true; }
                   yP { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.03 0.0612 0.004); normal (0.05 1 0.02); } interpolate true; }
                   noReg { type cuttingPlane; planeType pointAndNormal; pointAndNormalDict { point (0.0503 0.0497 0.00511); normal (1 0.37 0.21); } interpolate true; regularise false; }
                   isoP { type isoSurface; isoField p; isoValue 0.01; interpolate true; }
                   isoPn { type isoSurface; isoField p; isoValue -0.013; interpolate true; regularise false; } ); }'
rm -rf "${c}_vela" "${c}_control" && cp -r "$c" "${c}_vela" && cp -r "$c" "${c}_control"
python3 "$HERE/../solvers/perturb_nu.py" "${c}_control" 1.001
(cd "$c" && of icoFoam > log.icoFoam 2>&1) || { echo "cavity3dCut: icoFoam failed"; tail "$c/log.icoFoam"; exit 1; }
echo "== 3-D cavity regularised cuttingPlane"
cat > "$c/compare_cut.py" <<'PY2'
import os, sys
a, b, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def rows(p):
    return [[float(x) for x in l.split()] for l in open(p) if not l.startswith("#")]
ok, root = True, "postProcessing/cuts"
for t in sorted(os.listdir(f"{b}/{root}")):
    for f in sorted(os.listdir(f"{b}/{root}/{t}")):
        ra, rb = rows(f"{a}/{root}/{t}/{f}"), rows(f"{b}/{root}/{t}/{f}")
        if len(ra) != len(rb):
            print(f"  {t}/{f}: {len(ra)} vs {len(rb)} rows  FAILED"); ok = False; continue
        scale = max([abs(x) for r in rb for x in r[3:]] + [1e-30])
        dx = max([abs(x - y) for r, s in zip(ra, rb) for x, y in zip(r[:3], s[:3])] + [0.0])
        dv = max([abs(x - y) for r, s in zip(ra, rb) for x, y in zip(r[3:], s[3:])] + [0.0]) / scale
        good = dx <= 1e-10 and dv <= tol
        ok &= good
        print(f"  {t}/{f}: {len(rb)} rows, points {dx:.1e}, values {dv:.1e}  {'OK' if good else 'FAILED'}")
sys.exit(0 if ok else 1)
PY2
if "$BUILD/vela" -strict -case "${c}_vela" > "${c}_vela/log.vela" 2>&1; then
    python3 "$c/compare_cut.py" "${c}_vela" "$c" 1e-9 || fail=1
    "$BUILD/vela" -strict -case "${c}_control" > "${c}_control/log.vela" 2>&1 || true
    if python3 "$c/compare_cut.py" "${c}_control" "$c" 1e-9 > "${c}_control/compare.txt" 2>&1; then
        echo "  must-fail control (nu x 1.001): PASSED the comparison"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
else
    echo "  vela failed"; tail "${c}_vela/log.vela"; fail=1
fi

[ "$fail" = 0 ] && echo "All function-object comparisons passed." || echo "Some comparisons FAILED."
exit "$fail"
