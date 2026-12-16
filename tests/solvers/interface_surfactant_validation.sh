#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# interfaceTrackingFvMesh on a closed, curved free surface against OpenFOAM
# v1912: pimpleFoam's contaminatedDroplet2D tutorial (a 2-D droplet whose
# surface moves along its normals, normalMotionDir, with a soluble
# surfactant: the surface concentration Cs on the finite-area mesh and the
# bulk concentration C, coupled by adsorption and desorption; the surface
# tension falls with Cs and its gradient drives the surface velocity).
#
#   droplet       the tutorial, 25 steps of 5e-5 s
#   dropletClean  pureFreeSurface true (no surfactant), 25 steps
#
# The tutorial's makePerturbation utility (compiled in its Allrun) is
# replaced by droplet_perturbation.py plus one moveDynamicMesh step. The
# interpolation is linear instead of skewCorrected linear (VelaCFD
# approximates skewCorrected as linear), and all solver tolerances are
# 1e-14. OpenFOAM v1912 itself goes unstable at 0.0014 s on this case
# (also with the tutorial's own schemes and without the surfactant), so
# the runs stop before that.
#
# Compared: U, p, phi, meshPhi, the area fields Us, fsNetPhi, Cs and the
# bulk C, below 1e-9 of the reference's largest magnitude, and the moved
# points below 1e-12 of the droplet's size. Must-fail control: sigma x
# 1.001 in the VelaCFD copy of droplet.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/interface_surfactant_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases.

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: interface_surfactant_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_fields.py"
# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream; see
# openfoam_validation.sh): a small LD_PRELOAD library returns a fixed digest.
PRELOAD=""
if [ "${WM_PROJECT_VERSION:-}" = "v1912" ] || [ "${WM_PROJECT_VERSION:-}" = "1912" ]; then
    mkdir -p "$WORK/shim"
    printf '%s\n' '#include <string.h>' \
        'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
        > "$WORK/shim/digest.c"
    cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
    PRELOAD="$WORK/shim/libdigest.so"
fi

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/laminar/contaminatedDroplet2D" ]; then
        TUT=$d/incompressible/pimpleFoam/laminar/contaminatedDroplet2D
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }

# The perturbed mesh, made once.
base=$WORK/base
rm -rf "${base:?}"
cp -r "$TUT" "$base"
chmod -R u+w "$base"
rm -rf "$base/makePerturbation" "$base"/log.*
(cd "$base" && m4 < system/blockMeshDict.m4 > system/blockMeshDict && blockMesh > log.blockMesh 2>&1 &&
    makeFaMesh > log.makeFaMesh 2>&1) || { echo "droplet: mesh generation failed"; exit 1; }
pert=$WORK/perturb
rm -rf "${pert:?}"
cp -r "$base" "$pert"
python3 "$HERE/droplet_perturbation.py" "$pert" 5e-05
fd -entry dynamicFvMesh -set dynamicMotionSolverFvMesh "$pert/constant/dynamicMeshDict"
fd -entry endTime -set 5e-05 "$pert/system/controlDict"
fd -entry writeInterval -set 1 "$pert/system/controlDict"
fd -entry writePrecision -set 17 "$pert/system/controlDict"
fd -entry functions -remove "$pert/system/controlDict"
(cd "$pert" && LD_PRELOAD="$PRELOAD" moveDynamicMesh > log.moveDynamicMesh 2>&1) ||
    { echo "droplet: moveDynamicMesh failed"; tail "$pert/log.moveDynamicMesh"; exit 1; }
cp "$pert/5e-05/polyMesh/points" "$base/constant/polyMesh/points"

# newCase name: the tutorial on the perturbed mesh, linear interpolation,
# tight tolerances, 25 steps.
newCase() {
    local c=$WORK/$1
    rm -rf "${c:?}"
    cp -r "$base" "$c"
    sed -i 's/skewCorrected linear/linear/g' "$c/system/fvSchemes"
    for k in p pFinal U UFinal '"cellMotionU|cellMotionUFinal"' '"C|CFinal"'; do
        fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry solvers/Cs/tolerance -set 1e-14 "$c/system/faSolution"
    fd -entry endTime -set 0.00125 "$c/system/controlDict"
    fd -entry writeInterval -set 25 "$c/system/controlDict"
    fd -entry writePrecision -set 15 "$c/system/controlDict"
}

newCase droplet
newCase dropletClean
fd -entry pureFreeSurface -set true "$WORK/dropletClean/constant/dynamicMeshDict"
cases=(droplet dropletClean)

compare_points() {  # vela-points of-points
    python3 - "$1" "$2" <<'EOF'
import re, sys
def read(p):
    s = open(p).read()
    return [tuple(map(float, m)) for m in re.findall(r'\(([-+0-9.eE]+) ([-+0-9.eE]+) ([-+0-9.eE]+)\)', s)]
a, b = read(sys.argv[1]), read(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit("points: different sizes")
d = max(max(abs(x - y) for x, y in zip(p, q)) for p, q in zip(a, b))
span = max(max(abs(c) for c in p) for p in b)
print(f"  points: max |diff| = {d:.3e} (size {span:.3e}, rel {d / span:.2e})")
sys.exit(0 if d <= 1e-12 * span else 1)
EOF
}

failed=0
fields="U p phi meshPhi Us fsNetPhi"
for name in "${cases[@]}"; do
    [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]] && continue
    c=$WORK/$name
    rm -rf "${c:?}.vela"
    cp -r "$c" "$c.vela"
    (cd "$c" && LD_PRELOAD="$PRELOAD" pimpleFoam > log.pimpleFoam 2>&1) ||
        { echo "$name: OpenFOAM failed"; tail "$c/log.pimpleFoam"; exit 1; }
    (cd "$c.vela" && "$BUILD/vela" -case . > log.vela 2>&1) || { echo "$name: VelaCFD failed"; tail "$c.vela/log.vela"; exit 1; }
    f=$fields
    [ -f "$c/0.00125/Cs" ] && f="$f Cs"
    [ -f "$c/0.00125/C" ] && f="$f C"
    echo "== $name"
    # shellcheck disable=SC2086
    if python3 "$COMPARE" "$c.vela/0.00125" "$c/0.00125" 1e-9 $f &&
        compare_points "$c.vela/0.00125/polyMesh/points" "$c/0.00125/polyMesh/points"; then
        echo "$name: PASS"
    else
        echo "$name: FAILED"
        failed=1
    fi
done

if [ -z "${VELA_CASES:-}" ] || [[ droplet =~ $VELA_CASES ]]; then
    c=$WORK/droplet
    rm -rf "${c:?}.control"
    cp -r "$WORK/base" "$c.control"
    rm -rf "${c:?}.control"
    cp -r "$c.vela" "$c.control"
    rm -rf "$c.control"/0.0*
    sed -i 's/^sigma .*/sigma           [1 0 -2 0 0 0 0] 0.073073;/' "$c.control/constant/transportProperties"
    (cd "$c.control" && "$BUILD/vela" -case . > log.vela 2>&1) || { echo "control: VelaCFD failed"; exit 1; }
    if python3 "$COMPARE" "$c.control/0.00125" "$c/0.00125" 1e-9 $fields Cs C > /dev/null; then
        echo "control (sigma x 1.001): NOT DETECTED"
        failed=1
    else
        echo "control (sigma x 1.001): detected"
    fi
fi

if [ "$failed" = 0 ]; then
    echo "All interface-tracking surfactant comparisons passed"
else
    echo "Some interface-tracking surfactant comparisons FAILED"
    exit 1
fi
