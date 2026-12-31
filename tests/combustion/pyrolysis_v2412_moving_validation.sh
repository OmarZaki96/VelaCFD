#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's moving pyrolysis region (fireFoam
# reactingOneDim with moveMesh true) against stored OpenFOAM v2412 results.
# Case: v2412's simplePMMApanel tutorial as its Allrun meshes it (the gas,
# 1 x 10 x 10 cells with an empty direction, and the extruded 8-cell
# columns of the PMMA panel), the panel starting at a uniform 700 K so that
# it pyrolyses and shrinks from the first step, 10 steps of 1 s.
# Two v2412 rules differ from v1912 here:
#   - regionModel1D::moveMesh keeps the face on the gas and moves the back
#     face by the column's whole volume change, each column face by the
#     change of the cells in front of it (v1912 moved the gas face);
#   - hConst's sensible enthalpy is Cp (T - Tref) + Href with Tref = Tstd
#     (v1912: Cp T). The offset cancels on a fixed mesh, but not once the
#     cells shrink (0.7% in the panel's T after one step).
# Checked at 10 s, relative to the stored v2412 serial result:
#   - serial: the panel's T, rho, PMMA0, meshPhi and points, the gas's T,
#     alphat and nut (1e-10);
#   - 2 processors, the gas and the panel split along the panel (whole
#     columns on each processor; v2412's own 2-processor run is its serial
#     run to 1e-15): the same fields. The split also cuts the gas along its
#     empty direction, where LES cubeRootVol's thickness is the whole
#     mesh's (each processor's own made nut 41% off);
#   - a split across the columns is refused with a clear message (v2412's
#     own run moves the cut columns only in part, 4% off its serial run).
# Must-fail control: the serial run with v1912's rules
# (VELA_OPENFOAM_DIALECT=v1912).
#
# Usage: tests/combustion/pyrolysis_v2412_moving_validation.sh <build-dir> [work-dir]
set -eo pipefail
trap 'echo "pyrolysis_v2412_moving_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: pyrolysis_v2412_moving_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/v2412PyrolysisMoving"
VELA="$BUILD/vela"
[ -x "$VELA" ] || { echo "missing $VELA"; exit 1; }
export OMP_NUM_THREADS=1 VELA_SOLVER_SELECTION=exact
export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

unpack() { # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    tar -xzf "$REF/case.tar.gz" -C "$1" --strip-components=1
}
compare() { # case-dir
    python3 - "$REF" "$1/10" <<'PY'
import gzip, os, re, sys
ref, d = sys.argv[1], sys.argv[2]
tol = float(os.environ.get("TOL", "1e-10"))
num = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"
def internal(s):
    i = s.index("internalField")
    u = re.match(r"internalField\s+uniform\s+(" + num + ")", s[i:])
    if u:
        return [float(u.group(1))]
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", s[i:])
    body = s[i + m.end():]
    return [float(v) for v in re.findall(num, body[:body.index("\n)")])]
def points(s):
    m = re.search(r"\n(\d+)\s*\n\(", s)
    body = s[m.end():]
    return [float(v) for v in re.findall(num, body[:body.index("\n)")])]
ok = True
for name, path, read in [("T", "T", internal), ("alphat", "alphat", internal), ("nut", "nut", internal),
                         ("panel_T", "panelRegion/T", internal), ("panel_rho", "panelRegion/rho", internal),
                         ("panel_PMMA0", "panelRegion/PMMA0", internal),
                         ("panel_meshPhi", "panelRegion/meshPhi", internal),
                         ("panel_points", "panelRegion/polyMesh/points", points)]:
    a = read(gzip.open(f"{ref}/{name}.gz", "rt").read())
    try:
        b = read(open(f"{d}/{path}").read())
    except (OSError, ValueError, AttributeError) as e:
        print(f"   {path}: unreadable ({e})"); ok = False; continue
    if len(a) == 1 and len(b) > 1:
        a = a * len(b)
    if len(b) == 1 and len(a) > 1:
        b = b * len(a)
    if len(a) != len(b):
        print(f"   {path}: size {len(b)} vs {len(a)}"); ok = False; continue
    m = max(abs(x) for x in a) or 1.0
    e = max(abs(x - y) for x, y in zip(a, b)) / m
    print(f"   {path}: rel {e:.2e}" + ("" if e <= tol else "  FAILED"))
    ok = ok and e <= tol
sys.exit(0 if ok else 1)
PY
}
decompose() { # dir
    (cd "$1" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        "$VELA" decomposePar -region panelRegion >> log.decomposePar 2>&1)
}

FAILED=""
echo "== serial: v2412 moving pyrolysis panel (700 K PMMA, 10 steps)"
unpack "$WORK/serial"
if (cd "$WORK/serial" && "$VELA" > log.vela 2>&1) && compare "$WORK/serial"; then
    echo "   PASS"
else
    tail -n 5 "$WORK/serial/log.vela"; echo "   FAILED"; FAILED="$FAILED serial"
fi

echo "== 2 processors, split along the panel"
unpack "$WORK/par"
if decompose "$WORK/par" &&
    (cd "$WORK/par" && mpirun --allow-run-as-root --oversubscribe -np 2 "$VELA" -parallel > log.vela 2>&1 &&
        "$VELA" reconstructPar -latestTime > log.reconstructPar 2>&1 &&
        "$VELA" reconstructPar -region panelRegion -latestTime >> log.reconstructPar 2>&1) &&
    compare "$WORK/par"; then
    echo "   PASS"
else
    tail -n 5 "$WORK/par/log.vela" 2>/dev/null; echo "   FAILED"; FAILED="$FAILED parallel"
fi

echo "== 2 processors, split across the panel's columns (must be refused)"
unpack "$WORK/cut"
sed -i 's/(1 2 1)/(2 1 1)/g' "$WORK/cut/system/decomposeParDict" "$WORK/cut/system/panelRegion/decomposeParDict"
if decompose "$WORK/cut" &&
    ! (cd "$WORK/cut" && mpirun --allow-run-as-root --oversubscribe -np 2 "$VELA" -parallel > log.vela 2>&1) &&
    grep -q "processor boundaries cut the region's cell columns" "$WORK/cut/log.vela"; then
    echo "   refused: PASS"
else
    tail -n 5 "$WORK/cut/log.vela" 2>/dev/null; echo "   FAILED"; FAILED="$FAILED cut"
fi

echo "-- control: v1912's rules (must FAIL)"
unpack "$WORK/control"
if ! (cd "$WORK/control" && VELA_OPENFOAM_DIALECT=v1912 "$VELA" > log.vela 2>&1); then
    FAILED="$FAILED control"
elif compare "$WORK/control" > "$WORK/control.log" 2>&1; then
    echo "   control: the comparison passed with v1912's rules"; FAILED="$FAILED control"
else
    echo "   control: FAILED as it must"
fi

if [ -n "$FAILED" ]; then
    echo "pyrolysis_v2412_moving_validation: FAILED:$FAILED"
    exit 1
fi
echo "pyrolysis_v2412_moving_validation: PASS"
