#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the rhoPimpleFoam tutorial RAS/annularThermalMixer
# (VelaCFD's `vela` command against a real OpenFOAM installation): a mixer
# with a rotating cellZone (solidBody rotation) behind four cyclicAMI
# baffles made by createBaffles + mergeOrSplitBaffles, kEpsilon, hot and
# cold inlets, adjustable time step (maxCo 1), three PIMPLE outer
# correctors.
#
# The mesh is the tutorial's (OpenFOAM's surfaceFeatureExtract, blockMesh,
# snappyHexMesh, createBaffles, mergeOrSplitBaffles) on a coarser background
# block, (14 14 14) instead of (21 21 21): 35k cells instead of 84k. Both
# codes then run STEPS time steps with tight linear solvers (PCG for p,
# PBiCGStab for the rest, 1e-13, relTol 0). Fields at 1e-8 relative; the
# time steps to 1e-9. Must-fail control: Cp x1.001.
#
# Usage: source <OpenFOAM>/etc/bashrc;
#        tests/compressible/annular_thermal_mixer_validation.sh <build-dir> [work-dir]
set -eo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
COMPARE="$HERE/../solvers/compare_fields.py"
BUILD=$(cd "${1:?usage: annular_thermal_mixer_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
STEPS=${STEPS:-10}
command -v rhoPimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (rhoPimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/rhoPimpleFoam/RAS/annularThermalMixer" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/compressible/rhoPimpleFoam/RAS/annularThermalMixer"
echo "== OpenFOAM: $(command -v rhoPimpleFoam), tutorial: $TUT, work dir: $WORK"
fd() { foamDictionary "$@" >/dev/null; }

c="$WORK/annularThermalMixer"
rm -rf "$c" && cp -r "$TUT" "$c" && chmod -R u+w "$c"
rm -rf "$c"/0 "$c"/[1-9]* "$c"/log.* "$c"/constant/polyMesh "$c"/constant/extendedFeatureEdgeMesh
sed -i 's/(21 21 21)/(14 14 14)/' "$c/system/blockMeshDict"
(
    cd "$c" &&
    surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 &&
    blockMesh > log.blockMesh 2>&1 &&
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1 &&
    rm -rf 0 &&
    createBaffles -overwrite > log.createBaffles 2>&1 &&
    mergeOrSplitBaffles -split -overwrite > log.mergeOrSplitBaffles 2>&1 &&
    cp -r 0.orig 0
) || { echo "annularThermalMixer: mesh preparation failed"; exit 1; }

# 1 ms first step; the run length is STEPS adjustable steps.
dt=$(foamDictionary -entry deltaT -value "$c/system/controlDict")
for e in "startFrom startTime" "writeFormat ascii" "writePrecision 17" "writeControl timeStep" \
         "writeInterval $STEPS" "endTime 1" "runTimeModifiable false"; do
    fd -entry "${e% *}" -set "${e#* }" "$c/system/controlDict"
done
fd -entry stopAt -set nextWrite "$c/system/controlDict"
fd -entry functions -remove "$c/system/controlDict" 2>/dev/null || true
fd -entry solvers -set '{
    "(p|pcorr)(|Final)" { solver PCG; preconditioner DIC; tolerance 1e-13; relTol 0; maxIter 5000; }
    "(rho|U|h|k|epsilon)(|Final)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }
}' "$c/system/fvSolution"

v="$WORK/annularThermalMixer_vela"
rm -rf "$v" "${v}_control" && cp -r "$c" "$v" && cp -r "$c" "${v}_control"
(cd "$c" && rhoPimpleFoam > log.rhoPimpleFoam 2>&1) || { echo "rhoPimpleFoam failed"; tail "$c/log.rhoPimpleFoam"; exit 1; }
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
grep -q "^VelaCFD .* vela (rhoPimpleFoam)" "$v/log.vela" || { echo "vela did not run rhoPimpleFoam"; exit 1; }

fail=0
t=$(cd "$c" && ls -d [0-9]* | sort -g | tail -1)
[ "$t" != 0 ] || { echo "OpenFOAM wrote no time"; exit 1; }
[ -d "$v/$t" ] || { echo "vela did not write time $t ($(cd "$v" && ls -d [0-9]* | tr '\n' ' '))"; exit 1; }
FIELDS="U p T rho k epsilon nut alphat phi"
echo "== annularThermalMixer ($STEPS steps, t = $t, first deltaT $dt)"
# shellcheck disable=SC2086
python3 "$COMPARE" "$v/$t" "$c/$t" 1e-8 $FIELDS || fail=1
# Time steps: the Courant number comes from phi, so they agree to round-off.
python3 - "$v/log.vela" "$c/log.rhoPimpleFoam" <<'PY' || fail=1
import re, sys
def steps(p):
    return [float(m.group(1)) for m in re.finditer(r"^deltaT = (\S+)", open(p).read(), re.M)]
a, b = steps(sys.argv[1]), steps(sys.argv[2])
if len(a) != len(b) or not a:
    sys.exit(f"  time steps: {len(a)} vs {len(b)}")
r = max(abs(x - y) / abs(y) for x, y in zip(a, b))
print(f"  time steps: {len(a)}, max rel diff {r:.1e}")
if r > 1e-9:
    sys.exit("  time steps: DIFFER")
PY
python3 "$HERE/perturb_mu.py" "${v}_control" 1.001 Cp
"$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; fail=1; }
# shellcheck disable=SC2086
if [ "$fail" -eq 0 ] && python3 "$COMPARE" "${v}_control/$t" "$c/$t" 1e-8 $FIELDS > "${v}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
    cat "${v}_control/compare.txt"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== annularThermalMixer validation passed"
