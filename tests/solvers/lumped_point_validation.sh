#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# lumpedPointDisplacement gate: the incompressible/lumpedPointMotion/building
# tutorial (a tower whose wall points follow lumped points driven by an
# external structural program through files) on a block mesh with the tower
# cut out (the tutorial meshes the tower with snappyHexMesh), run with
# pimpleFoam (laminar, the tutorial's U, p, pointDisplacement and
# lumpedPointMovement settings) by OpenFOAM and by VelaCFD. Each run is
# driven by its code's external program, `lumpedPointMovement -slave`, which
# answers each exchange with the next state of the tutorial's response
# table (every 10th entry, motion scaled by 0.1): OpenFOAM's for OpenFOAM,
# `vela lumpedPointMovement -slave` for VelaCFD (its control runs use
# OpenFOAM's). Compared: the fields, the moved points, the forces and
# moments written to the external program at every exchange
# (comms/movement.log, comms/forces.out) and the last state the slaves wrote
# (comms/positions.in).
#
# The lumpedPoint utilities on OpenFOAM's results: lumpedPointZones,
# lumpedPointForces -vtk and lumpedPointMovement -span 25 -max 3 (VTP files
# and the forces printed).
#
# Must-fail controls: the VelaCFD run repeated with rhoRef x 1.001 (the
# forces change, the motion does not) and with relax 0.999 (the motion
# changes); the utilities with division 0.5 -> 0.8 and -scale 0.999.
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
# SLAVE: the slave command (default OpenFOAM's lumpedPointMovement).
runWithSlave() {
    local d=$1; shift
    rm -rf "$d/comms"
    # shellcheck disable=SC2086
    (cd "$d" && exec ${SLAVE:-lumpedPointMovement} -span 10 -scale 0.1 -removeLock -slave response.txt > log.slave 2>&1) &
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
SLAVE="$BUILD/vela lumpedPointMovement" runWithSlave "$v" "$BUILD/vela" -strict -case . > "$v/log.vela" 2>&1 ||
    { echo "vela failed"; tail "$v/log.vela"; tail "$v/log.slave"; exit 1; }
echo "== lumpedPointBuilding (vela as pimpleFoam, t = $t)"
compareRun() {  # vela-case
    python3 "$HERE/compare_fields.py" "$1/$t" "$c/$t" 1e-8 U p phi pointDisplacement cellDisplacement &&
        python3 "$HERE/compare_lumped.py" forces "$1/comms/movement.log" "$c/comms/movement.log" 1e-8 &&
        python3 "$HERE/compare_lumped.py" forces "$1/comms/forces.out" "$c/comms/forces.out" 1e-8 &&
        python3 "$HERE/compare_lumped.py" points "$1/$t/polyMesh/points" "$c/$t/polyMesh/points" 1e-10
}
compareRun "$v" || fail=1
if cmp -s "$v/comms/positions.in" "$c/comms/positions.in"; then
    echo "  slave input (comms/positions.in): identical"
else
    echo "  slave input (comms/positions.in): DIFFERS"; diff "$v/comms/positions.in" "$c/comms/positions.in" | head; fail=1
fi
for ctl in rho relax; do
    runWithSlave "${v}_$ctl" "$BUILD/vela" -strict -case . > "${v}_$ctl/log.vela" 2>&1 ||
        { echo "control $ctl: vela failed"; tail "${v}_$ctl/log.vela"; fail=1; continue; }
    if compareRun "${v}_$ctl" > "${v}_$ctl/compare.txt" 2>&1; then
        echo "  must-fail control ($ctl): PASSED the comparison"; cat "${v}_$ctl/compare.txt"; fail=1
    else
        echo "  must-fail control ($ctl): detected (as required)"
    fi
done
# --- the utilities on OpenFOAM's results -----------------------------------------
echo "== lumpedPoint utilities (lumpedPointZones, lumpedPointForces -vtk, lumpedPointMovement)"
utilOut="lumpedPointZones.vtp initialState.vtp forces_000000.vtp forces_000010.vtp geom_init.vtp
         state_000000.vtp state_000003.vtp geom_000000.vtp geom_000003.vtp"
# runUtils <case> <command prefix>
runUtils() {
    local d=$1; shift
    rm -f "$d"/*.vtp
    (cd "$d" && "$@" lumpedPointZones > log.zones 2>&1 && "$@" lumpedPointForces -vtk > log.forces 2>&1 &&
        "$@" lumpedPointMovement -span 25 -scale "${SCALE:-1}" -max 3 response.txt > log.movement 2>&1)
}
compareUtils() {  # <vela-case>
    local ok=0 f
    for f in $utilOut; do
        [ -f "$1/$f" ] || { echo "  $f: missing"; ok=1; continue; }
        python3 - "$1/$f" "$c/$f" <<'EOF3' || ok=1
import re, sys
a, b = (open(p).read() for p in sys.argv[1:3])
ta, tb = re.split(r"(\s+)", a), re.split(r"(\s+)", b)
def num(t):
    try: return float(t)
    except ValueError: return None
bad = len(ta) != len(tb)
for x, y in zip(ta, tb):
    if x == y: continue
    u, v = num(x), num(y)
    if u is None or v is None or abs(u - v) > 1e-6 * max(abs(u), abs(v), 1e-30): bad = True; break
print("  %s: %s" % (sys.argv[1].split("/")[-1], "DIFFERS" if bad else "agrees"))
sys.exit(1 if bad else 0)
EOF3
    done
    # The forces printed for each time.
    if diff <(sed -n '/^Time = /,$p' "$1/log.forces" | grep -v '^Reading') \
            <(sed -n '/^Time = /,$p' "$c/log.forces" | grep -v '^Reading') > "$1/forces.diff"; then
        echo "  forces per zone (log): identical"
    else
        echo "  forces per zone (log): DIFFER"; head "$1/forces.diff"; ok=1
    fi
    return $ok
}
u=${c}_utils
rm -rf "$u" "${u}_div" "${u}_scale"
for d in "$u" "${u}_div" "${u}_scale"; do cp -r "$c" "$d"; done
runUtils "$c" env || { echo "OpenFOAM's utilities failed"; tail "$c"/log.zones "$c"/log.forces "$c"/log.movement; exit 1; }
runUtils "$u" "$BUILD/vela" || { echo "vela utilities failed"; tail "$u"/log.zones "$u"/log.forces "$u"/log.movement; exit 1; }
compareUtils "$u" || fail=1
fd -entry division -set 0.8 "${u}_div/system/lumpedPointMovement"
runUtils "${u}_div" "$BUILD/vela" || true
SCALE=0.999 runUtils "${u}_scale" "$BUILD/vela" || true
for ctl in div scale; do
    if compareUtils "${u}_$ctl" > "${u}_$ctl/compare.txt" 2>&1; then
        echo "  must-fail control ($ctl): PASSED the comparison"; cat "${u}_$ctl/compare.txt"; fail=1
    else
        echo "  must-fail control ($ctl): detected (as required)"
    fi
done

# --- the steady case as the tutorial writes it ----------------------------------
# The tutorial's own controlDict and fvSolution (steady settings selected by
# ${_${FOAM_EXECUTABLE}}, solver dictionaries merged by "$p;" into regex
# keys), its kEpsilon fields and its dynamicMeshDict (not read by
# simpleFoam), on the block mesh above, run by simpleFoam: 20 iterations,
# linear solves converged fully. Must-fail control: nu x 1.001.
echo "== lumpedPointBuilding steady (vela as simpleFoam, the tutorial's dictionaries)"
s=${c}_steady
rm -rf "$s" "${s}_vela" "${s}_nu"
mkdir -p "$s/system" "$s/constant"
cp -r "$c/constant/polyMesh" "$c/constant/transportProperties" "$SRC/steady/constant/turbulenceProperties" \
    "$SRC/steady/constant/dynamicMeshDict" "$s/constant/"
cp "$SRC"/steady/system/{controlDict,fvSchemes,fvSolution,lumpedPointMovement} "$s/system/"
cp -r "$SRC/steady/0.orig" "$s/0"
chmod -R u+w "$s"
python3 - "$s/system" <<'EOF3'
import re, sys
d = sys.argv[1]
c = open(d + "/controlDict").read()
c = c.replace("endTime         500;", "endTime         20;").replace("writeInterval   100;", "writeInterval   20;")
c = re.sub(r"^writeFormat\s+binary;", "writeFormat     ascii;", c, flags=re.M)
c = re.sub(r"^writePrecision\s+8;", "writePrecision  12;", c, flags=re.M)
open(d + "/controlDict", "w").write(c)
f = open(d + "/fvSolution").read()
# Converged linear solves; the dictionary structure ($pcorr, $p, $U) is kept.
f = f.replace("tolerance       1e-2;", "tolerance       1e-13; maxIter 5000;")
f = f.replace("tolerance       1e-7;\n        relTol          0.01;", "tolerance       1e-13;\n        relTol          0;")
f = f.replace("tolerance        1e-8;\n        relTol           0.1;", "tolerance        1e-13;\n        relTol           0; maxIter 5000;")
open(d + "/fvSolution", "w").write(f)
EOF3
for d in "${s}_vela" "${s}_nu"; do cp -r "$s" "$d"; done
sed -i 's/^nu .*/nu [0 2 -1 0 0 0 0] 1.5015e-05;/' "${s}_nu/constant/transportProperties"
grep -q '^nu \[0 2 -1 0 0 0 0\] 1.5015e-05;' "${s}_nu/constant/transportProperties" ||
    { echo "control nu: transportProperties not changed"; cat "${s}_nu/constant/transportProperties"; exit 1; }
(cd "$s" && simpleFoam > log.simpleFoam 2>&1) || { echo "simpleFoam failed"; tail "$s/log.simpleFoam"; exit 1; }
for d in "${s}_vela" "${s}_nu"; do
    (cd "$d" && "$BUILD/vela" -strict -case . > log.vela 2>&1) || { echo "$d: vela failed"; tail "$d/log.vela"; exit 1; }
done
python3 "$HERE/compare_fields.py" "${s}_vela/20" "$s/20" 1e-8 U p phi k epsilon nut || fail=1
if python3 "$HERE/compare_fields.py" "${s}_nu/20" "$s/20" 1e-8 U p phi k epsilon nut > "${s}_nu/compare.txt" 2>&1; then
    echo "  must-fail control (nu): PASSED the comparison"; cat "${s}_nu/compare.txt"; fail=1
else
    echo "  must-fail control (nu): detected (as required)"
fi

[ $fail = 0 ] && echo "lumpedPointDisplacement gate: PASS" || echo "lumpedPointDisplacement gate: FAIL"
exit $fail
