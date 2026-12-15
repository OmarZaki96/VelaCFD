#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# forces and forceCoeffs with porosity, bins and fields against OpenFOAM
# v1912, on the simpleFoam simpleCar tutorial (a 2-D car body with a porous
# radiator zone, explicitPorositySource DarcyForchheimer, k-epsilon):
#
#   simpleCar   the tutorial's forceCoeffs (porosity on, 20 cumulative bins
#               along x, writeFields), fieldAverage and runTimeControl, plus
#               a forces object with porosity, 7 non-cumulative bins along
#               (1 1 0) from min -1, and writeFields; 20 iterations
#   simpleCarPP porousSimpleFoam's porosityProperties instead of fvOptions
#               (the same zone), forceCoeffs with porosity and no bins; a
#               runTimeControl average condition (approximate window) sets
#               trigger 1, which starts a fieldMinMax (controlMode trigger)
#
# The mesh is OpenFOAM's (blockMesh, topoSet, createPatch). All linear
# solves converge to 1e-14. The coefficient, force and moment tables (rows
# and headers), every bin table and the force, moment, forceCoeff and
# momentCoeff fields (cells and boundary faces) must agree to 1e-9.
# Must-fail control: the porosity coefficient d changed by 0.1%.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/functionObjects/porosity_forces_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: porosity_forces_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v simpleFoam >/dev/null || { echo "OpenFOAM is not sourced (simpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/simpleCar" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v simpleFoam), tutorials: $TUT, work dir: $WORK"

# OpenFOAM v1912 on Ubuntu 24.04 needs the digest shim for function objects
# (see tests/functionObjects/openfoam_validation.sh).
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

base="$WORK/simpleCar"
rm -rf "$base" && cp -r "$TUT/incompressible/simpleFoam/simpleCar" "$base" && chmod -R u+w "$base"
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    createPatch -overwrite > log.createPatch 2>&1) || { echo "simpleCar: meshing failed"; exit 1; }
cd_="$base/system/controlDict"
fd -entry writePrecision -set 17 "$cd_"
fd -entry endTime -set 20 "$cd_"
fd -entry writeInterval -set 10 "$cd_"
fd -entry functions/forces1 -set '{
    type forces; libs (forces); writeControl writeTime; writeFields true;
    patches (body); rho rhoInf; rhoInf 1.2; CofR (1 0.1 0); porosity on;
    binData { nBin 7; direction (1 1 0); cumulative no; min -1; }
}' "$cd_"
grep -q 'nBin *7' "$cd_" || { echo "simpleCar: controlDict edit did not apply"; exit 1; }
fsol="$base/system/fvSolution"
fd -entry solvers/p -set '{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }' "$fsol"
fd -entry 'solvers/"(U|k|epsilon|R|nuTilda)"' \
    -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }' "$fsol"

# porousSimpleFoam: the same zone from constant/porosityProperties.
pp="$WORK/simpleCarPP"
rm -rf "$pp" && cp -r "$base" "$pp" && rm -f "$pp"/log.* "$pp/system/fvOptions"
fd -entry application -set porousSimpleFoam "$pp/system/controlDict"
fd -entry functions/forces1 -remove "$pp/system/controlDict"
fd -entry functions/forceCoeffs1/binData -remove "$pp/system/controlDict"
fd -entry functions/forceCoeffs1/writeFields -set false "$pp/system/controlDict"
# A trigger: once Cd and Cl have been averaged (approximate window of 3)
# after 4 start-up calls, runTimeControl3 sets trigger 1, which starts mm.
fd -entry functions/runTimeControl3 -set '{
    type runTimeControl; libs (utilityFunctionObjects); satisfiedAction setTrigger; trigger 1;
    conditions { c1 { type average; functionObject forceCoeffs1; fields (Cd Cl); tolerance 1e9;
        window 3; windowType approximate; nIterStartUp 4; } }
}' "$pp/system/controlDict"
fd -entry functions/mm -set '{
    type fieldMinMax; libs (fieldFunctionObjects); fields (p U); controlMode trigger; triggerStart 1;
}' "$pp/system/controlDict"
grep -q 'triggerStart *1' "$pp/system/controlDict" || { echo "simpleCarPP: controlDict edit did not apply"; exit 1; }
cat > "$pp/constant/porosityProperties" <<'PYX'
FoamFile { version 2.0; format ascii; class dictionary; object porosityProperties; }
porosity1
{
    type            DarcyForchheimer;
    active          yes;
    cellZone        porousZone;
    DarcyForchheimerCoeffs
    {
        d   d [0 -2 0 0 0 0 0] (5e7 -1000 -1000);
        f   f [0 -1 0 0 0 0 0] (0 0 0);
        coordinateSystem { origin (0 0 0); e1 (1 0 0); e2 (0 1 0); }
    }
}
PYX

fail=0
for name in simpleCar simpleCarPP; do
    c="$WORK/$name"
    v="${c}_vela"
    k="${c}_control"
    app=simpleFoam
    [ "$name" = simpleCarPP ] && app=porousSimpleFoam
    rm -rf "$v" "$k"
    cp -r "$c" "$v"
    cp -r "$c" "$k"
    (cd "$c" && of "$app" > "log.$app" 2>&1) || { echo "$name: $app failed"; tail "$c/log.$app"; exit 1; }
    "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    echo "== $name"
    fields=(U p k epsilon)
    if [ "$name" = simpleCar ]; then
        fields+=("forceCoeffs1:forceCoeff" "forceCoeffs1:momentCoeff" "forces1:force" "forces1:moment")
    fi
    cmpCase() {  # vela-case
        python3 "$HERE/compare_postprocessing.py" "$1" "$c" 1e-9 --time 20 --patch-fields "${fields[@]}" &&
            python3 "$HERE/../solvers/compare_fields.py" "$1/20" "$c/20" 1e-9 "${fields[@]}"
    }
    cmpCase "$v" || fail=1
    if [ "$name" = simpleCar ]; then pf="$k/system/fvOptions"; else pf="$k/constant/porosityProperties"; fi
    sed -i 's/(5e7 -1000 -1000)/(5.005e7 -1000 -1000)/' "$pf"
    grep -q 5.005e7 "$pf" || { echo "$name: control edit did not apply"; exit 1; }
    echo "  control: porosity d x1.001"
    "$BUILD/vela" -strict -case "$k" > "$k/log.vela" 2>&1 || { echo "$name: control run failed"; fail=1; continue; }
    if cmpCase "$k" > "$k/compare.txt" 2>&1; then
        echo "  must-fail control: PASSED the comparison"; cat "$k/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== porosity forces validation passed"
