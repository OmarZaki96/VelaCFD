#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of overRhoPimpleDyMFoam (rhoPimpleFoam on moving overset
# meshes) and overRhoSimpleFoam (rhoSimpleFoam on overset meshes): VelaCFD
# (the `vela` command) against a real OpenFOAM installation
# on the overRhoPimpleDyMFoam/twoSimpleRotors tutorial: two rotors turning
# in a background mesh, coupled by the cellVolumeWeight stencil recomputed
# every step; laminar air (heRhoThermo, Sutherland, sensible enthalpy);
# rhoEqn, h and p solved with the overset rows; correctPhi (pcorr keeps p's
# overset patches, divrhoU interpolated twice); cellMask/faceMask flux
# masking and rhoUf blending on uncovered faces; dpdt with the mesh flux.
# Ten fixed steps of 2e-5 s (the tutorial adjusts the step; its coded
# function object is left out). Variants: ddtCorr on, two outer
# correctors, kEpsilon (the tutorial's k, epsilon, nut and alphat files
# with simulationType RAS) and realizableKE. kOmegaSST is not gated: from
# the uniform start OpenFOAM itself moves k by 1e-2 when the rotation speed
# changes by 1e-12 (the near-wall F1 blending amplifies round-off).
#
# overRhoSimpleFoam/hotCylinder: a heated cylinder mesh (extruded around a
# surface) in a background mesh, inverseDistance stencil, kEpsilon with
# wall functions, heRhoThermo; five SIMPLE iterations with the momentum
# predictor masked by cellMask, rhorAUf = faceMask interpolate(rho rAU),
# HbyA = cellMask rAU H, pressure limits and two non-orthogonal
# correctors. Variants: laminar, oversetAdjustPhi and realizableKE. The tutorial's two
# typos are fixed in the copy (a missing ';' after epsilon's inletValue,
# which OpenFOAM swallows, and `diffusivity uniform 1`).
#
# Changed so that round-off cannot switch a discrete decision: div(phi,h)
# is linear instead of limitedLinear (h starts uniform, so the limiter
# depends on the sign of round-off-sized differences: 5e-8 apart after one
# step otherwise). In the kEpsilon and realizableKE variants k and epsilon
# take linearUpwind instead of limitedLinear for the same reason: with
# limitedLinear OpenFOAM itself moves U by 3e-4 after 10 steps when the
# rotor speed changes by 1e-12 (1e-10 with linearUpwind), and the GPU's
# round-off failed the gate. Linear solvers are tightened (tolerance 1e-13/1e-14,
# relTol 0): with nCorrectors 4 and no momentum predictor, the unconverged
# early pressure solves leak into U.
#
# Must-fail control: each comparison is repeated with Cp changed by 0.1% in
# the VelaCFD copy, and must FAIL. Determinism: the base case twice with
# binary output gives identical bytes; one ULP in Cp gives different bytes.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/compressible/overset_validation.sh <build-dir> [work-dir]
# VELA_CASES=<regex> runs only the matching cases (and skips determinism).

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: overset_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v overRhoPimpleDyMFoam >/dev/null || { echo "OpenFOAM is not sourced (overRhoPimpleDyMFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../solvers/compare_fields.py"

TUTS=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/compressible/overRhoPimpleDyMFoam/twoSimpleRotors" ]; then TUTS=$d; break; fi
done
[ -n "$TUTS" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUTS/compressible/overRhoPimpleDyMFoam/twoSimpleRotors"
echo "== OpenFOAM: $(command -v overRhoPimpleDyMFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
END=0.0002
FIELDS="U p@1e5 T@300 rho phi rhoUf dpdt cellTypes"

# --- cases -------------------------------------------------------------------
base="$WORK/twoSimpleRotors"
rm -rf "$base" && cp -r "$TUT" "$base" && chmod -R u+w "$base" && rm -rf "$base"/log.*
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    subsetMesh box -patch hole -overwrite > log.subsetMesh 2>&1 && topoSet > log.topoSet.2 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "twoSimpleRotors: mesh preparation failed"; exit 1; }
for k in libs functions DebugSwitches; do fd -entry "$k" -remove "$base/system/controlDict" 2>/dev/null || true; done
fd -entry adjustTimeStep -set no "$base/system/controlDict"
fd -entry deltaT -set 2e-05 "$base/system/controlDict"
fd -entry endTime -set "$END" "$base/system/controlDict"
fd -entry writeControl -set timeStep "$base/system/controlDict"
fd -entry writeInterval -set 10 "$base/system/controlDict"
fd -entry writeFormat -set ascii "$base/system/controlDict"
fd -entry writePrecision -set 17 "$base/system/controlDict"
fd -entry 'divSchemes/div(phi,h)' -set "Gauss linear" "$base/system/fvSchemes"
for k in $(foamDictionary -entry solvers -keywords "$base/system/fvSolution"); do
    [[ $k == cellDisplacement* ]] && continue
    fd -entry "solvers/$k/tolerance" -set 1e-13 "$base/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$base/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 2000 "$base/system/fvSolution"
done
cases=(twoSimpleRotors)
c="$WORK/twoSimpleRotorsDdtCorr"
rm -rf "$c" && cp -r "$base" "$c"
fd -entry PIMPLE/ddtCorr -set yes "$c/system/fvSolution"
cases+=(twoSimpleRotorsDdtCorr)
c="$WORK/twoSimpleRotorsOuter"
rm -rf "$c" && cp -r "$base" "$c"
fd -entry PIMPLE/nOuterCorrectors -set 2 "$c/system/fvSolution"
cases+=(twoSimpleRotorsOuter)
c="$WORK/twoSimpleRotorsKEpsilon"
rm -rf "$c" && cp -r "$base" "$c"
fd -entry simulationType -set RAS "$c/constant/turbulenceProperties"
fd -entry 'divSchemes/div(phi,k)' -set "Gauss linearUpwind grad(k)" "$c/system/fvSchemes"
fd -entry 'divSchemes/div(phi,epsilon)' -set "Gauss linearUpwind grad(epsilon)" "$c/system/fvSchemes"
cases+=(twoSimpleRotorsKEpsilon)
c="$WORK/twoSimpleRotorsRealizableKE"
rm -rf "$c" && cp -r "$WORK/twoSimpleRotorsKEpsilon" "$c"
fd -entry RAS/RASModel -set realizableKE "$c/constant/turbulenceProperties"
cases+=(twoSimpleRotorsRealizableKE)
# A symmetry wall: HbyA is a copy of U assigned rAU*H, so the symmetry
# condition evaluates and carries no normal flux.
c="$WORK/twoSimpleRotorsSymmetry"
rm -rf "$c" && cp -r "$base" "$c"
python3 "$HERE/../solvers/make_symmetry_patch.py" "$c" walls
cases+=(twoSimpleRotorsSymmetry)
declare -A app endt fields tol
for n in "${cases[@]}"; do app[$n]=overRhoPimpleDyMFoam; endt[$n]=$END; fields[$n]=$FIELDS; tol[$n]=1e-8; done
fields[twoSimpleRotorsKEpsilon]="$FIELDS k epsilon nut alphat"
fields[twoSimpleRotorsRealizableKE]="$FIELDS k epsilon nut alphat"

# overRhoSimpleFoam/hotCylinder
hc="$WORK/hotCylinderTutorial"
rm -rf "$hc" && cp -r "$TUTS/compressible/overRhoSimpleFoam/hotCylinder" "$hc" && chmod -R u+w "$hc"
sed -i 's/^\( *inletValue *\$internalField\)$/\1;/' "$hc/cylinderAndBackground/0.orig/epsilon"
(cd "$hc/cylinderMesh" && extrudeMesh > log.extrudeMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1 &&
    cd ../cylinderAndBackground && blockMesh > log.blockMesh 2>&1 &&
    mergeMeshes . ../cylinderMesh -overwrite > log.mergeMeshes 2>&1 && topoSet > log.topoSet 2>&1 &&
    rm -rf 0 && cp -r 0.orig 0 && setFields > log.setFields 2>&1) ||
    { echo "hotCylinder: mesh preparation failed"; exit 1; }
c="$WORK/hotCylinder"
rm -rf "$c" && cp -r "$hc/cylinderAndBackground" "$c" && rm -rf "$c"/log.*
for k in libs functions; do fd -entry "$k" -remove "$c/system/controlDict" 2>/dev/null || true; done
fd -entry endTime -set 5 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
fd -entry writeFormat -set ascii "$c/system/controlDict"
fd -entry writePrecision -set 17 "$c/system/controlDict"
fd -entry displacementLaplacianCoeffs/diffusivity -set uniform "$c/constant/dynamicMeshDict"
for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
    fd -entry "solvers/$k/tolerance" -set 1e-14 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
    fd -entry "solvers/$k/maxIter" -set 2000 "$c/system/fvSolution"
done
HFIELDS="U p@1e5 T@300 rho phi k epsilon nut alphat cellTypes"
hcases=(hotCylinder)
v="$WORK/hotCylinderLaminar"
rm -rf "$v" && cp -r "$c" "$v"
fd -entry simulationType -set laminar "$v/constant/turbulenceProperties"
hcases+=(hotCylinderLaminar)
v="$WORK/hotCylinderSymmetry"
rm -rf "$v" && cp -r "$c" "$v"
python3 "$HERE/../solvers/make_symmetry_patch.py" "$v" topAndBottom
hcases+=(hotCylinderSymmetry)
v="$WORK/hotCylinderAdjustPhi"
rm -rf "$v" && cp -r "$c" "$v"
fd -entry SIMPLE/oversetAdjustPhi -set yes "$v/system/fvSolution"
hcases+=(hotCylinderAdjustPhi)
v="$WORK/hotCylinderRealizableKE"
rm -rf "$v" && cp -r "$c" "$v"
fd -entry RAS/RASModel -set realizableKE "$v/constant/turbulenceProperties"
hcases+=(hotCylinderRealizableKE)
for n in "${hcases[@]}"; do app[$n]=overRhoSimpleFoam; endt[$n]=5; fields[$n]=$HFIELDS; tol[$n]=1e-8; done
fields[hotCylinderLaminar]="U p@1e5 T@300 rho phi cellTypes"
# Laminar, rAU is large: U = HbyA - rAU grad(p) turns the round-off of the
# converged absolute pressure (~1e5 Pa, solved to 1e-14: 3e-9 Pa apart, as
# OpenFOAM with tolerance 1e-14 and 1e-17 gives identical bytes) into 2e-8
# of U from the first iteration on; it does not grow.
tol[hotCylinderLaminar]=1e-7
cases+=("${hcases[@]}")

# --- run and compare -----------------------------------------------------------
fail=0
vela() {  # case-dir log-file
    "$BUILD/vela" -strict -case "$1" > "$2" 2>&1
}
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    a=${app[$name]}
    e=${endt[$name]}
    (cd "$c" && "$a" > log.of 2>&1) || { echo "$name: OpenFOAM failed"; tail "$c/log.of"; exit 1; }
    vela "$v" "$v/log.vela" || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    echo "== $name (vela as $a, t = $e)"
    python3 "$COMPARE" "$v/$e" "$c/$e" "${tol[$name]}" ${fields[$name]} || fail=1
    python3 "$HERE/perturb_mu.py" "${v}_control" 1.001 Cp
    vela "${v}_control" "${v}_control/log.vela" || { echo "$name: control run failed"; fail=1; continue; }
    if python3 "$COMPARE" "${v}_control/$e" "$c/$e" "${tol[$name]}" ${fields[$name]} > "${v}_control/compare.txt"; then
        echo "  must-fail control: PASSED the comparison, so the gate cannot see the change"
        cat "${v}_control/compare.txt"; fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

if [ -z "${VELA_CASES:-}" ]; then
    for det in "twoSimpleRotors $END U p T rho phi rhoUf" "hotCylinder 5 U p T rho phi k epsilon"; do
        read -r dname dend dfiles <<< "$det"
        d="$WORK/determinism_$dname"
        for k in 1 2 ulp; do
            rm -rf "$d$k" && cp -r "$WORK/$dname" "$d$k"
            rm -rf "$d$k"/[1-9]* "$d$k"/0.0* "$d$k"/log.of
            fd -entry writeFormat -set binary "$d$k/system/controlDict"
        done
        python3 "$HERE/perturb_mu.py" "${d}ulp" ulp Cp > /dev/null
        dfail=0
        for k in 1 2 ulp; do vela "$d$k" "$d$k/log.vela" || { echo "determinism: run $k failed"; tail -3 "$d$k/log.vela"; dfail=1; }; done
        echo "== determinism ($dname, binary output)"
        if [ "$dfail" -ne 0 ]; then
            fail=1
            continue
        fi
        if cmp -s <(cd "${d}1/$dend" && cat $dfiles) <(cd "${d}2/$dend" && cat $dfiles); then
            echo "  repeat run: identical bytes"
        else
            echo "  repeat run: DIFFERENT bytes"; fail=1
        fi
        if cmp -s <(cd "${d}1/$dend" && cat $dfiles) <(cd "${d}ulp/$dend" && cat $dfiles); then
            echo "  ULP control: identical bytes, so the gate cannot see a 1-ULP change"; fail=1
        else
            echo "  ULP control: different bytes (as required)"
        fi
    done
fi

# Decomposed hotCylinder (2 processors): its hole rows (zero diagonal) take
# the normalisation walk across the processor faces.
if [ -z "${VELA_CASES:-}" ] || [[ hotCylinderParallel =~ $VELA_CASES ]]; then
    if command -v mpirun > /dev/null; then
        MPIRUN=${MPIRUN:-mpirun --oversubscribe}
        [ "$(id -u)" = 0 ] && [[ $MPIRUN != *allow-run-as-root* ]] && MPIRUN="$MPIRUN --allow-run-as-root"
        c="$WORK/hotCylinder"
        v="$WORK/hotCylinderParallel_vela"
        rm -rf "$v" && cp -r "$c" "$v" && rm -rf "$v"/[1-9]* "$v"/log.of
        printf '%s\n' 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }' \
            'numberOfSubdomains 2;' 'method simple;' 'simpleCoeffs { n (2 1 1); }' > "$v/system/decomposeParDict"
        if (cd "$v" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
            OMP_NUM_THREADS=1 $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1 < /dev/null &&
            "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1); then
            e=${endt[hotCylinder]}
            echo "== hotCylinderParallel (2 processors, t = $e)"
            python3 "$COMPARE" "$v/$e" "$c/$e" "${tol[hotCylinder]}" ${fields[hotCylinder]} || fail=1
        else
            echo "hotCylinderParallel: decomposed vela run failed"; tail -5 "$v/log.vela"; fail=1
        fi
    else
        echo "SKIP hotCylinderParallel: no mpirun"
    fi
fi

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all overRhoPimpleDyMFoam and overRhoSimpleFoam validation gates passed"
