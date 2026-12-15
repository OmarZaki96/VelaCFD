#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# lumpedPointDisplacement gate: the incompressible/lumpedPointMotion/building
# tutorial (a tower whose wall points follow lumped points driven by an
# external structural program through files) on a block mesh with the tower
# cut out (the tutorial meshes the tower with snappyHexMesh), run with
# pimpleFoam (laminar, the tutorial's U, p, pointDisplacement and
# lumpedPointMovement settings) by OpenFOAM and by VelaCFD. Both runs are driven by the same
# external program, OpenFOAM's own `lumpedPointMovement -slave`, which
# answers each exchange with the next state of the tutorial's response
# table (every 10th entry, motion scaled by 0.1). Compared: the fields, the
# moved points and the forces and moments written to the external program
# at every exchange (comms/movement.log, comms/forces.out).
#
# Must-fail controls: the VelaCFD run repeated with rhoRef x 1.001 (the
# forces change, the motion does not) and with relax 0.999 (the motion
# changes), each of which must fail the comparison.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/lumped_point_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: lumped_point_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
command -v lumpedPointMovement >/dev/null || { echo "OpenFOAM's lumpedPointMovement utility not found"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/lumpedPointMotion/building" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
SRC=$TUT/incompressible/lumpedPointMotion/building
echo "== OpenFOAM: $(command -v pimpleFoam), tutorial: $SRC, work dir: $WORK"
fd() { foamDictionary "$@" >/dev/null; }

# --- the case ------------------------------------------------------------------
c=$WORK/lumpedPointBuilding
rm -rf "$c"
cp -r "$SRC/steady" "$c"
chmod -R u+w "$c"
rm -rf "$c/0" "$c"/Allrun* "$c"/Allclean "$c/system/decomposeParDict"
cp -r "$c/0.orig" "$c/0"
gzip -dc "$SRC/files/response.txt.gz" > "$c/response.txt"
H='FoamFile { version 2.0; format ascii; class dictionary; object'
# The tutorial's domain with a 0.1 x 0.1 x 0.5 tower at the origin (patch
# "targetBuilding"), 0.025 cells along the tower.
python3 - "$c/system/blockMeshDict" <<'EOF2'
import sys
xs = [-1.6065, -0.05, 0.05, 1.6065]; nx = [10, 4, 12]
ys = [-1.428, -0.05, 0.05, 1.428]; ny = [8, 4, 8]
zs = [0.0, 0.5, 2.021031]; nz = [20, 10]
def v(i, j, k): return (k * 4 + j) * 4 + i
out = ["FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }", "scale 1;", "vertices", "("]
for z in zs:
    for y in ys:
        for x in xs:
            out.append(f"    ({x} {y} {z})")
out += [");", "blocks", "("]
for k in range(2):
    for j in range(3):
        for i in range(3):
            if (i, j, k) == (1, 1, 0):
                continue
            h = [v(i, j, k), v(i + 1, j, k), v(i + 1, j + 1, k), v(i, j + 1, k),
                 v(i, j, k + 1), v(i + 1, j, k + 1), v(i + 1, j + 1, k + 1), v(i, j + 1, k + 1)]
            out.append(f"    hex ({' '.join(map(str, h))}) ({nx[i]} {ny[j]} {nz[k]}) simpleGrading (1 1 1)")
out += [");", "boundary", "("]
def quad(a, b, c, d): return f"({a} {b} {c} {d})"
faces = {"inlet": [], "outlet": [], "y_": [], "_y": [], "z_": [], "_z": [], "targetBuilding": []}
for k in range(2):
    for j in range(3):
        faces["inlet"].append(quad(v(0, j, k), v(0, j, k + 1), v(0, j + 1, k + 1), v(0, j + 1, k)))
        faces["outlet"].append(quad(v(3, j, k), v(3, j + 1, k), v(3, j + 1, k + 1), v(3, j, k + 1)))
    for i in range(3):
        faces["y_"].append(quad(v(i, 0, k), v(i + 1, 0, k), v(i + 1, 0, k + 1), v(i, 0, k + 1)))
        faces["_y"].append(quad(v(i, 3, k), v(i, 3, k + 1), v(i + 1, 3, k + 1), v(i + 1, 3, k)))
for j in range(3):
    for i in range(3):
        if (i, j) != (1, 1):
            faces["z_"].append(quad(v(i, j, 0), v(i, j + 1, 0), v(i + 1, j + 1, 0), v(i + 1, j, 0)))
        faces["_z"].append(quad(v(i, j, 2), v(i + 1, j, 2), v(i + 1, j + 1, 2), v(i, j + 1, 2)))
# The tower's sides (normals out of the fluid, into the tower) and top.
faces["targetBuilding"] += [quad(v(1, 1, 0), v(1, 2, 0), v(1, 2, 1), v(1, 1, 1)),
                      quad(v(2, 1, 0), v(2, 1, 1), v(2, 2, 1), v(2, 2, 0)),
                      quad(v(1, 1, 0), v(1, 1, 1), v(2, 1, 1), v(2, 1, 0)),
                      quad(v(1, 2, 0), v(2, 2, 0), v(2, 2, 1), v(1, 2, 1)),
                      quad(v(1, 1, 1), v(1, 2, 1), v(2, 2, 1), v(2, 1, 1))]
types = {"z_": "wall", "targetBuilding": "wall"}
for name, fl in faces.items():
    out.append(f"    {name} {{ type {types.get(name, 'patch')}; faces ({' '.join(fl)}); }}")
out += [");"]
open(sys.argv[1], "w").write("\n".join(out) + "\n")
EOF2
cat > "$c/system/controlDict" <<EOF2
$H controlDict; }
libs (meshTools lumpedPointMotion fvMotionSolvers);
application pimpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 0.001; deltaT 1e-4;
writeControl timeStep; writeInterval 10; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 6;
adjustTimeStep no;
EOF2
cat > "$c/system/fvSchemes" <<EOF2
$H fvSchemes; }
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwindV grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF2
cat > "$c/system/fvSolution" <<EOF2
$H fvSolution; }
solvers
{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "U(|Final)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-13; relTol 0; maxIter 5000; }
    "cellDisplacement(|Final)" { solver PCG; preconditioner DIC; tolerance 0; relTol 0; minIter 400; maxIter 400; }
}
PIMPLE { nOuterCorrectors 2; nCorrectors 1; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
EOF2
# The inverseDistance diffusivity is 1/SMALL on the tower's faces, which
# makes the normalised residual of the displacement solve meaningless: both
# codes iterate a fixed 400 times.
# Laminar: the tutorial's kEpsilon started impulsively at 100 m/s (it
# starts from a steady solution) runs away within ten steps.
echo "$H turbulenceProperties; } simulationType laminar;" > "$c/constant/turbulenceProperties"
rm -f "$c/0/k" "$c/0/epsilon" "$c/0/omega" "$c/0/nut"
(cd "$c" && blockMesh > log.blockMesh 2>&1) || { echo "blockMesh failed"; tail "$c/log.blockMesh"; exit 1; }

# --- runs ----------------------------------------------------------------------
# runWithSlave <case> <command...>: starts OpenFOAM's slave responder, waits
# for its lock file, runs the solver, then tells the slave to stop.
runWithSlave() {
    local d=$1; shift
    rm -rf "$d/comms"
    (cd "$d" && exec lumpedPointMovement -span 10 -scale 0.1 -removeLock -slave response.txt > log.slave 2>&1) &
    local slave=$! n=0
    while [ ! -f "$d/comms/OpenFOAM.lock" ]; do
        sleep 0.2; n=$((n + 1))
        [ $n -lt 300 ] || { echo "$d: the slave did not start"; kill "$slave" 2>/dev/null; return 1; }
    done
    local rc=0
    (cd "$d" && "$@") || rc=$?
    echo "status=done" > "$d/comms/OpenFOAM.lock"
    wait "$slave" || true
    return $rc
}
fail=0
t=0.001
v=${c}_vela
rm -rf "$v" "${v}_rho" "${v}_relax"
for d in "$v" "${v}_rho" "${v}_relax"; do cp -r "$c" "$d"; done
fd -entry forces/rhoRef -set 1.001 "${v}_rho/system/lumpedPointMovement"
fd -entry relax -set 0.999 "${v}_relax/system/lumpedPointMovement"
runWithSlave "$c" pimpleFoam > "$c/log.pimpleFoam" 2>&1 || { echo "pimpleFoam failed"; tail "$c/log.pimpleFoam"; exit 1; }
runWithSlave "$v" "$BUILD/vela" -strict -case . > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
echo "== lumpedPointBuilding (vela as pimpleFoam, t = $t)"
compareRun() {  # vela-case
    python3 "$HERE/compare_fields.py" "$1/$t" "$c/$t" 1e-8 U p phi pointDisplacement cellDisplacement &&
        python3 "$HERE/compare_lumped.py" forces "$1/comms/movement.log" "$c/comms/movement.log" 1e-8 &&
        python3 "$HERE/compare_lumped.py" forces "$1/comms/forces.out" "$c/comms/forces.out" 1e-8 &&
        python3 "$HERE/compare_lumped.py" points "$1/$t/polyMesh/points" "$c/$t/polyMesh/points" 1e-10
}
compareRun "$v" || fail=1
for ctl in rho relax; do
    runWithSlave "${v}_$ctl" "$BUILD/vela" -strict -case . > "${v}_$ctl/log.vela" 2>&1 ||
        { echo "control $ctl: vela failed"; tail "${v}_$ctl/log.vela"; fail=1; continue; }
    if compareRun "${v}_$ctl" > "${v}_$ctl/compare.txt" 2>&1; then
        echo "  must-fail control ($ctl): PASSED the comparison"; cat "${v}_$ctl/compare.txt"; fail=1
    else
        echo "  must-fail control ($ctl): detected (as required)"
    fi
done
[ $fail = 0 ] && echo "lumpedPointDisplacement gate: PASS" || echo "lumpedPointDisplacement gate: FAIL"
exit $fail
