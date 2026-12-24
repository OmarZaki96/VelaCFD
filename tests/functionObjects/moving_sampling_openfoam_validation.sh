#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# probes and surfaces on a moving mesh against OpenFOAM v1912 (pimpleFoam):
# the lid-driven cavity shaken sideways as a solid body
# (oscillatingLinearMotion, amplitude 0.02 m in a 0.1 m box), with three
# probe sets:
#   fixed      fixedLocations true (default): the cells holding the points
#              are found again after every motion (probes::movePoints)
#   moving     fixedLocations false: the start cells are kept (the probes
#              ride with the mesh)
#   cellPoint  fixedLocations true with cellPoint interpolation (weights on
#              the moved mesh)
# and surfaces cut again on the moved mesh (sampledSurfaces::movePoints): the
# moving wall's faces (face values, and cellPoint point values) and a
# cuttingPlane fixed in space (raw and vtk); and invariant surfaces (cut at
# the first write, then kept: patch face and point values, the points
# interpolated where they were on the moved faces, and a cuttingPlane),
# one written as ensight and one as ascii vtk by a surfaceFormat of their own.
# The postProcessing/ files are compared (1e-9). Must-fail control: the
# VelaCFD copy runs the fixed set with fixedLocations false, and that
# comparison must FAIL; a second copy with invariant false must FAIL too.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/moving_sampling_openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: moving_sampling_openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/icoFoam/cavity/cavity" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

mkdir -p "$WORK/shim"
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi
of() { LD_PRELOAD="$PRELOAD" "$@"; }
fd() { foamDictionary "$@" >/dev/null; }

c="$WORK/cavityShaken"
rm -rf "$c" "${c}_vela" "${c}_control"
cp -r "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
chmod -R u+w "$c"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; exit 1; }
fd -entry application -set pimpleFoam "$c/system/controlDict"
for kv in "endTime 0.05" "deltaT 0.001" "writeControl timeStep" "writeInterval 25" "writePrecision 12"; do
    fd -entry "${kv%% *}" -set "${kv#* }" "$c/system/controlDict"
done
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
fd -entry transportModel -add Newtonian "$c/constant/transportProperties"
printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object dynamicMeshDict; }' \
    'dynamicFvMesh dynamicMotionSolverFvMesh;' 'motionSolverLibs (fvMotionSolvers);' 'motionSolver solidBody;' \
    'solidBodyMotionFunction oscillatingLinearMotion;' 'amplitude (0.02 0.005 0);' 'omega 60;' \
    > "$c/constant/dynamicMeshDict"
fd -entry "divSchemes/div((nuEff*dev2(T(grad(U)))))" -add "Gauss linear" "$c/system/fvSchemes"
fd -entry PISO -remove "$c/system/fvSolution"
fd -entry PIMPLE -add '{ nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0;
    correctPhi no; }' "$c/system/fvSolution"
fd -entry solvers -set '{
    "(p|pFinal)" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 2000; }
    "(U|UFinal)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-14; relTol 0; maxIter 2000; }
}' "$c/system/fvSolution"
# Points near the walls and cell boundaries, so that the motion moves them
# into other cells (and one in and out of the mesh).
locs='((0.003 0.05 0.005) (0.0251 0.0251 0.005) (0.05 0.097 0.005) (0.0985 0.04 0.005) (0.071 0.012 0.005))'
fd -entry functions -add "{
    probesFixed { type probes; libs (sampling); fields (p U); probeLocations $locs; }
    probesMoving { type probes; libs (sampling); fields (p U); probeLocations $locs; fixedLocations false; }
    probesCellPoint { type probes; libs (sampling); fields (p U); probeLocations $locs; interpolationScheme cellPoint; }
    surfacesRaw { type surfaces; libs (sampling); writeControl writeTime; surfaceFormat raw; fields (p U);
        interpolationScheme cellPoint;
        surfaces ( lid { type patch; patches (movingWall); } lidPoints { type patch; patches (movingWall);
            interpolate true; } cut { type cuttingPlane; planeType pointAndNormal;
            pointAndNormalDict { point (0.0503 0.0497 0.005); normal (1 0.2 0); } regularise false; interpolate false; } ); }
    surfacesVtk { type surfaces; libs (sampling); writeControl writeTime; surfaceFormat vtk;
        formatOptions { vtk { format ascii; } }; fields (p); interpolationScheme cellPoint;
        surfaces ( cut { type cuttingPlane; planeType pointAndNormal;
            pointAndNormalDict { point (0.0503 0.0497 0.005); normal (1 0.2 0); } regularise false; interpolate true; } ); }
    surfacesInv { type surfaces; libs (sampling); writeControl writeTime; surfaceFormat raw; fields (p U);
        interpolationScheme cellPoint;
        surfaces ( lidInv { type patch; patches (movingWall); invariant true; }
            lidInvPoints { type patch; patches (movingWall); interpolate true; invariant true; }
            cutInv { type cuttingPlane; planeType pointAndNormal; invariant true;
                pointAndNormalDict { point (0.0503 0.0497 0.005); normal (1 0.2 0); } regularise false; }
            lidEns { type patch; patches (movingWall); interpolate true; invariant true; surfaceFormat ensight; }
            cutVtk { type cuttingPlane; planeType pointAndNormal; surfaceFormat vtk; formatOptions { vtk { format ascii; } };
                pointAndNormalDict { point (0.0503 0.0497 0.005); normal (1 0.2 0); } regularise false; } ); }
}" "$c/system/controlDict"
cp -r "$c" "${c}_vela"
cp -r "$c" "${c}_control"
cp -r "$c" "${c}_control2"
fd -entry functions/probesFixed/fixedLocations -add false "${c}_control/system/controlDict"
sed -i "s/invariant true/invariant false/g" "${c}_control2/system/controlDict"

(cd "$c" && of pimpleFoam > log.pimpleFoam 2>&1) || { echo "pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
fail=0
for v in "${c}_vela" "${c}_control" "${c}_control2"; do
    (cd "$v" && "$BUILD/vela" -strict > log.vela 2>&1) || { echo "vela failed in $v"; tail "$v/log.vela"; exit 1; }
done
echo "== cavityShaken probes (fixedLocations true, false, cellPoint) and surfaces"
python3 "$HERE/compare_postprocessing.py" "${c}_vela" "$c" 1e-9 || fail=1
if python3 "$HERE/compare_postprocessing.py" "${c}_control" "$c" 1e-9 > "${c}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see fixedLocations"
    cat "${c}_control/compare.txt"
    fail=1
else
    echo "  must-fail control: detected (as required)"
fi
echo "== cavityShaken surfaces with a surfaceFormat of their own (ensight)"
python3 "$HERE/compare_ensight.py" "${c}_vela/postProcessing/surfacesInv/lidEns" "$c/postProcessing/surfacesInv/lidEns" 1e-9 ||
    fail=1
if python3 "$HERE/compare_postprocessing.py" "${c}_control2" "$c" 1e-9 > "${c}_control2/compare.txt" &&
    python3 "$HERE/compare_ensight.py" "${c}_control2/postProcessing/surfacesInv/lidEns" \
        "$c/postProcessing/surfacesInv/lidEns" 1e-9 >> "${c}_control2/compare.txt"; then
    echo "  must-fail control (invariant false): PASSED the comparison, so the gate cannot see invariant"
    fail=1
else
    echo "  must-fail control (invariant false): detected (as required)"
fi
if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== moving-mesh sampling validation passed"
