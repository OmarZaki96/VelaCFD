#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# End-to-end compatibility check against a real OpenFOAM installation.
#
#   1. Generates the cavity (icoFoam) and pitzDaily (simpleFoam) tutorial
#      cases with OpenFOAM's own tools, in ASCII and binary.
#   2. Runs test_io_openfoam_cases: VelaCFD reads every mesh and field,
#      rewrites the cases (ASCII, binary, compressed binary) and re-reads them.
#   3. If Python's vtk module is available, opens every rewritten case with
#      vtkOpenFOAMReader (the reader ParaView uses).
#   4. Checks VelaCFD's output with OpenFOAM: checkMesh on every rewritten
#      mesh, and solver restarts from the rewritten fields, whose residual
#      history must match a restart from OpenFOAM's own files.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/io/openfoam_compat.sh <build-dir> [work-dir]
# The tutorials are copied from $FOAM_TUTORIALS (or the Debian/Ubuntu
# openfoam-examples package location).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=${1:?usage: openfoam_compat.sh <build-dir> [work-dir]}
BUILD=$(cd "$BUILD" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
TEST_BIN="$BUILD/tests/test_io_openfoam_cases"
[ -x "$TEST_BIN" ] || { echo "missing $TEST_BIN (build the tests first)"; exit 1; }
command -v blockMesh >/dev/null || { echo "OpenFOAM is not sourced (blockMesh not found)"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }

echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"
CASES="$WORK/cases"
EXPORT="$WORK/export"
REF="$WORK/reference"
mkdir -p "$CASES" "$EXPORT" "$REF"

setEntry() { foamDictionary -entry "$2" -set "$3" "$1/system/controlDict" >/dev/null; }

copyCase() {  # src dst
    [ -e "$2" ] && { echo "refusing to overwrite $2"; exit 1; }
    cp -r "$1" "$2"
    chmod -R u+w "$2"
}

echo "== generating cases"
copyCase "$TUT/incompressible/icoFoam/cavity/cavity" "$CASES/cavity"
(cd "$CASES/cavity" && blockMesh > log.blockMesh 2>&1 && icoFoam > log.icoFoam 2>&1)

copyCase "$TUT/incompressible/simpleFoam/pitzDaily" "$CASES/pitzDaily"
(cd "$CASES/pitzDaily" &&
    foamDictionary -entry functions -remove system/controlDict >/dev/null 2>&1 || true)
setEntry "$CASES/pitzDaily" endTime 20
setEntry "$CASES/pitzDaily" writeInterval 20
(cd "$CASES/pitzDaily" && blockMesh > log.blockMesh 2>&1 && simpleFoam > log.simpleFoam 2>&1)

for c in cavity pitzDaily; do
    copyCase "$CASES/$c" "$CASES/${c}_binary"
    setEntry "$CASES/${c}_binary" writeFormat binary
    (cd "$CASES/${c}_binary" && foamFormatConvert > log.convert 2>&1)
done
find "$CASES" -maxdepth 2 -name 'log.*' -delete

echo "== VelaCFD read / rewrite / re-read"
VELA_OPENFOAM_CASES="$CASES" VELA_IO_EXPORT_DIR="$EXPORT" "$TEST_BIN"

fail=0
PY=${PYTHON:-python3}
if "$PY" -c "import vtk" 2>/dev/null; then
    echo "== vtkOpenFOAMReader (ParaView's reader)"
    "$PY" - "$EXPORT" <<'EOF' || fail=1
import glob, os, sys, vtk
ok = True
for stub in sorted(glob.glob(os.path.join(sys.argv[1], "*", "*.foam"))):
    r = vtk.vtkOpenFOAMReader()
    r.SetFileName(stub)
    r.UpdateInformation()
    times = r.GetTimeValues()
    r.EnableAllCellArrays()
    r.UpdateTimeStep(times.GetValue(times.GetNumberOfTuples() - 1))
    r.Update()
    mesh = r.GetOutput().GetBlock(0)
    n = mesh.GetNumberOfCells() if mesh else 0
    arrays = sorted(mesh.GetCellData().GetArrayName(i) for i in range(mesh.GetCellData().GetNumberOfArrays())) if mesh else []
    good = n > 0 and "U" in arrays and "p" in arrays
    ok = ok and good
    print(f"  {os.path.basename(os.path.dirname(stub))}: {times.GetNumberOfTuples()} times, {n} cells, fields {arrays}" + ("" if good else "  FAILED"))
sys.exit(0 if ok else 1)
EOF
else
    echo "== Python vtk module not found: skipping the ParaView reader check"
fi

echo "== checkMesh on VelaCFD-written meshes"
for c in "$EXPORT"/*/; do
    name=$(basename "$c")
    if (cd "$c" && checkMesh > log.checkMesh 2>&1) && grep -q "Mesh OK" "$c/log.checkMesh"; then
        echo "  $name: Mesh OK"
    else
        echo "  $name: checkMesh FAILED"; tail -20 "$c/log.checkMesh"; fail=1
    fi
done

echo "== solver restarts from VelaCFD-written fields"
restart() {  # dir solver endTime
    setEntry "$1" startFrom latestTime
    setEntry "$1" endTime "$3"
    (cd "$1" && $2 > log.restart 2>&1)
    # Residual history (printed to 6 digits). The "global" continuity error
    # is round-off noise (~1e-18) that changes with the last bit of the
    # inputs, and OpenFOAM's ASCII number parser is not always correctly
    # rounded, so it is dropped; "cumulative" is solver state kept in
    # uniform/, not in the field files.
    grep -E "Solving for|continuity" "$1/log.restart" | sed 's/, global = .*//'
}
copyCase "$CASES/cavity" "$REF/cavity"
copyCase "$CASES/pitzDaily" "$REF/pitzDaily"
refCavity=$(restart "$REF/cavity" icoFoam 0.6)
refPitz=$(restart "$REF/pitzDaily" simpleFoam 25)
for c in "$EXPORT"/*/; do
    name=$(basename "$c")
    case "$name" in
        cavity*) got=$(restart "$c" icoFoam 0.6); want=$refCavity ;;
        pitzDaily*) got=$(restart "$c" simpleFoam 25); want=$refPitz ;;
        *) continue ;;
    esac
    if [ -n "$got" ] && [ "$got" = "$want" ]; then
        echo "  $name: residual history identical to the OpenFOAM restart"
    elif [ -n "$got" ] && python3 "$HERE/compare_logs.py" <(echo "$want") <(echo "$got"); then
        echo "  $name: residual history matches the OpenFOAM restart (round-off level differences)"
    else
        echo "  $name: residual history DIFFERS"; diff <(echo "$want") <(echo "$got") | head -20; fail=1
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all OpenFOAM compatibility checks passed"
