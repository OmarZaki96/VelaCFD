#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the `radiation` fvOption in reactingFoam: VelaCFD (the
# `vela` command, as reactingFoam) against a real OpenFOAM installation, on
# the reactingFoam tutorial SandiaD_LTS (GRI-Mech 3.0, RAS kEpsilon, the P1
# model with greyMeanAbsorptionEmission of CO2 and H2O, Marshak walls).
# The tutorial runs with local time stepping and TDAC chemistry; the gate
# keeps the mesh, fields, models and schemes but steps in time (Euler, three
# steps of 1e-6 s) with the standard ode chemistry (seulex) and the EDC
# combustion model, and sets EhrrCoeff 0.2 so the heat release feeds the
# emission (E = EhrrCoeff Qdot). The linear solvers converge to 1e-14.
# Compared: G, T, U, p, Qdot, the absorption coefficient a and the species,
# plus qr and G on the boundary patches.
#
# Must-fail control: the VelaCFD copy runs with EhrrCoeff 0.21, and the
# comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/radiation_fvoption_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: radiation_fvoption_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/reactingFoam/RAS/SandiaD_LTS" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/reactingFoam/RAS/SandiaD_LTS"
echo "== OpenFOAM: $(command -v reactingFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
c="$WORK/SandiaD"
rm -rf "$c"
cp -r "$TUT" "$c"
chmod -R u+w "$c"
find "$c" -name '*.gz' -exec gunzip -f {} +
rm -rf "${c:?}/0"
cp -r "$c/0.orig" "$c/0"
(
    cd "$c"
    chemkinToFoam chemkin/grimech30.dat chemkin/thermo30.dat chemkin/transportProperties \
        constant/reactionsGRI constant/thermo.compressibleGasGRI > log.chemkinToFoam 2>&1
    blockMesh > log.blockMesh 2>&1
    setFields > log.setFields 2>&1
) || { echo "case setup failed"; exit 1; }

cd_=$c/system/controlDict
fd -entry startFrom -set startTime "$cd_"
fd -entry deltaT -set 1e-06 "$cd_"
fd -entry endTime -set 3e-06 "$cd_"
fd -entry writeInterval -set 3e-06 "$cd_"
fd -entry writeFormat -set ascii "$cd_"
fd -entry writePrecision -set 17 "$cd_"
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
fv=$c/system/fvSolution
tight="relTol 0; tolerance 1e-14; maxIter 5000;"
fd -entry 'solvers/p' -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry 'solvers/pFinal' -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry 'solvers/"(U|h|k|epsilon)"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry 'solvers/"(U|h|k|epsilon)Final"' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry 'solvers/Yi' -set "{ solver PBiCGStab; preconditioner DILU; $tight }" "$fv"
fd -entry 'solvers/G' -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
fd -entry 'solvers/GFinal' -set "{ solver PCG; preconditioner DIC; $tight }" "$fv"
# Local-time-stepping controls (not read with Euler, by either code).
for k in maxDeltaT maxCo alphaTemp alphaY Yref rDeltaTSmoothingCoeff rDeltaTDampingCoeff; do
    fd -entry "PIMPLE/$k" -remove "$fv"
done
fd -entry chemistryType/method -set standard "$c/constant/chemistryProperties"
fd -entry chemistry -set on "$c/constant/chemistryProperties"
fd -entry combustionModel -set EDC "$c/constant/combustionProperties"
fd -entry greyMeanAbsorptionEmissionCoeffs/EhrrCoeff -set 0.2 "$c/constant/radiationProperties"

v="$WORK/SandiaD_vela"
rm -rf "$v" "${v}_control"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
fd -entry greyMeanAbsorptionEmissionCoeffs/EhrrCoeff -set 0.21 "${v}_control/constant/radiationProperties"

(cd "$c" && reactingFoam > log.reactingFoam 2>&1) || { echo "reactingFoam failed"; tail "$c/log.reactingFoam"; exit 1; }
fail=0
"$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "vela failed"; tail "$v/log.vela"; exit 1; }
grep -q "^VelaCFD .* vela (reactingFoam)" "$v/log.vela" || { echo "vela did not run reactingFoam"; fail=1; }

t=3e-06
FIELDS="G T U p Qdot a CH4 O2 H2O CO2 CO OH"
TOL=1e-9
echo "== SandiaD (P1 greyMeanAbsorptionEmission through the radiation fvOption, t = $t)"
# shellcheck disable=SC2086
python3 "$COMPARE" "$v/$t" "$c/$t" "$TOL" $FIELDS || fail=1
python3 "$HERE/../solvers/compare_patches.py" "$v/$t" "$c/$t" "$TOL" G qr a || fail=1

"$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || { echo "control run failed"; exit 1; }
# shellcheck disable=SC2086
if python3 "$COMPARE" "${v}_control/$t" "$c/$t" "$TOL" $FIELDS > "${v}_control/compare.txt"; then
    echo "  must-fail control (EhrrCoeff 0.21): PASSED the comparison, so the gate cannot see the change"
    cat "${v}_control/compare.txt"
    fail=1
else
    echo "  must-fail control (EhrrCoeff 0.21): detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "radiation fvOption validation: FAILED"
    exit 1
fi
echo "radiation fvOption validation: PASSED"
