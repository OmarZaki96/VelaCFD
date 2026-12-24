#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# solarLoad radiation validated against OpenFOAM v1912: every case runs in
# both codes and the solar wall fluxes (qr and the primary bands
# qprimaryRad_0/1) must agree on every patch.
#
#   carSolarPanel     buoyantSimpleFoam simpleCarSolarPanel tutorial (snappy
#                     mesh, fair-weather sun, two bands, transparent roof),
#                     without reflected rays, 1 iteration
#   carSolarPanelReflected  the same with the tutorial's reflected rays
#                     (qreflective_0/1 compared too)
#   carSolarPanelRoof the tutorial with its prghTotalPressure roof, tight
#                     solvers, U/p_rgh/T compared too
#   twistedBoxTracking  the tutorial's block mesh with three corners moved
#                     (warped quads), buoyantPimpleFoam over 800 s with sun
#                     tracking every 300 s; compared at 300, 600 and 800 s
#   twistedBoxTheoreticalMax  the same mesh, steady, fixed sun direction,
#                     theoretical-maximum load
#   fin               a thin fin on the floor of a box with fine floor
#                     cells at the far wall (where the shading rays start),
#                     constant load
#   saddle            a block whose top is one warped quad (how quads are
#                     split into triangles decides its shadow)
#   finSide           the fin lit from the side (rays through shared edges)
#   finUncoupled      the fin with wallCoupled false: the absorbed light heats
#                     the wall cells (Ru); 5 tight iterations, T/U/p_rgh too
#
# Except in carSolarPanelRoof (the tutorial's prghTotalPressure roof, U,
# p_rgh and T compared) the roof is fixedValue in both codes; the solar
# fluxes do not depend on the flow.
# Must-fail controls scale every absorptivity by 1.001 in the VelaCFD copy;
# that comparison must FAIL.
# carSolarPanelReflected and fin also run decomposed (2 and 4 processors)
# against the same serial OpenFOAM fluxes, with a decomposed control.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/heatTransfer/solar_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: solar_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v buoyantSimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (buoyantSimpleFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
PATCHCMP="$HERE/../solvers/compare_patches.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/heatTransfer/buoyantSimpleFoam/simpleCarSolarPanel" ]; then
        TUT=$d/heatTransfer/buoyantSimpleFoam/simpleCarSolarPanel
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v buoyantSimpleFoam), tutorial: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
rad() { fd -entry "solarLoadCoeffs/$1" -set "$2" "$3/constant/radiationProperties"; }
# copy the tutorial's dictionaries into a fresh case directory
baseCase() {
    rm -rf "${1:?}"
    cp -r "$TUT" "$1"
    chmod -R u+w "$1"
    rm -rf "$1"/log.* "$1/0"
    cp -r "$1/0.orig" "$1/0"
    fd -entry endTime -set 1 "$1/system/controlDict"
    fd -entry writeControl -set timeStep "$1/system/controlDict"
    fd -entry writeInterval -set 1 "$1/system/controlDict"
    fd -entry writeFormat -set ascii "$1/system/controlDict"
    fd -entry writePrecision -set 17 "$1/system/controlDict"
    rad useReflectedRays false "$1"
    # prghTotalPressure is not supported yet: a fixed roof pressure.
    sed -i -E 's/type +prghTotalPressure;/type fixedValue;/; s/p0( +)\$internalField;/value\1$internalField;/' "$1/0/p_rgh"
}
blockMeshCase() {
    (cd "$1" && blockMesh > log.blockMesh 2>&1) || { echo "$1: blockMesh failed"; exit 1; }
}
# ".*" opaque black walls; the listed patches (regex) transparent
blackWalls() {
    cat > "$1/constant/boundaryRadiationProperties" <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object boundaryRadiationProperties; }
".*" { type opaqueDiffusive; wallAbsorptionEmissionModel { type multiBandAbsorption; absorptivity (1 1); emissivity (1 1); } }
"$2" { type transparent; wallAbsorptionEmissionModel { type multiBandAbsorption; emissivity (1 1); absorptivity (0 0); } }
EOF
}
# the tutorial's block mesh with corners 4 and 7 moved in x and corner 6 in y
twistedBox() {
    baseCase "$1"
    python3 - "$1/system/blockMeshDict" <<'PYEOF'
import re, sys
p = sys.argv[1]
t = open(p).read()
for pat, rep in ((r"\( \$X_MIN_TUNNEL( +\$Y_MIN_TUNNEL +\$Z_MAX_TUNNEL \)\s*//Node 4)", r"( -0.5\1"),
                 (r"(\( \$X_MAX_TUNNEL +)\$Y_MAX_TUNNEL( +\$Z_MAX_TUNNEL \)\s*//Node 6)", r"\g<1>1.5\2"),
                 (r"\( \$X_MIN_TUNNEL( +\$Y_MAX_TUNNEL +\$Z_MAX_TUNNEL \)\s*//Node 7)", r"( -0.5\1")):
    t, n = re.subn(pat, rep, t)
    assert n == 1, "corner not moved: " + pat
open(p, "w").write(t)
PYEOF
    blockMeshCase "$1"
}

cases=()
declare -A app=() times=() flow=() extra=() alias=()

c="$WORK/carSolarPanel"
baseCase "$c"
blockMeshCase "$c"
(cd "$c" && surfaceFeatureExtract > log.surfaceFeatureExtract 2>&1 &&
    snappyHexMesh -overwrite > log.snappyHexMesh 2>&1) || { echo "$c: snappyHexMesh failed"; exit 1; }
cases+=(carSolarPanel)
app[carSolarPanel]=buoyantSimpleFoam
times[carSolarPanel]=1
c="$WORK/carSolarPanelReflected"
rm -rf "${c:?}" && cp -r "$WORK/carSolarPanel" "$c"
rad useReflectedRays true "$c"
cases+=(carSolarPanelReflected)
app[carSolarPanelReflected]=buoyantSimpleFoam
times[carSolarPanelReflected]=1
extra[carSolarPanelReflected]="qreflective_0 qreflective_1"
# The tutorial as it is (prghTotalPressure roof), tight solvers, the flow
# compared too.
c="$WORK/carSolarPanelRoof"
rm -rf "${c:?}" && cp -r "$WORK/carSolarPanel" "$c"
cp "$TUT/0.orig/p_rgh" "$c/0/p_rgh"
for k in $(foamDictionary -entry solvers -keywords "$c/system/fvSolution"); do
    fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
    fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
done
cases+=(carSolarPanelRoof)
app[carSolarPanelRoof]=buoyantSimpleFoam
times[carSolarPanelRoof]=1
flow[carSolarPanelRoof]=1
# The Debian v1912 build's reconstruct (tensor & vector aliasing) shifts U
# in the snappy mesh's cells; Vela reproduces it for the comparison only.
alias[carSolarPanelRoof]=tensor

c="$WORK/twistedBoxTracking"
twistedBox "$c"
fd -entry application -set buoyantPimpleFoam "$c/system/controlDict"
fd -entry endTime -set 800 "$c/system/controlDict"
fd -entry deltaT -set 100 "$c/system/controlDict"
fd -entry ddtSchemes/default -set Euler "$c/system/fvSchemes"
fd -entry solvers/p_rghFinal -set '{ solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0; }' "$c/system/fvSolution"
fd -entry 'solvers/"(U|h|k|epsilon)Final"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0; }' "$c/system/fvSolution"
fd -entry 'solvers/"rho.*"' -set '{ solver diagonal; }' "$c/system/fvSolution"
fd -entry PIMPLE -set '{ momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }' "$c/system/fvSolution"
rad sunDirectionModel sunDirTracking "$c"
fd -entry solarLoadCoeffs/sunTrackingUpdateInterval -add 300 "$c/constant/radiationProperties"
cases+=(twistedBoxTracking)
app[twistedBoxTracking]=buoyantPimpleFoam
times[twistedBoxTracking]="300 600 800"

c="$WORK/twistedBoxTheoreticalMax"
twistedBox "$c"
rad sunLoadModel sunLoadTheoreticalMaximum "$c"
fd -entry solarLoadCoeffs/Setrn -add 10 "$c/constant/radiationProperties"
fd -entry solarLoadCoeffs/SunPrime -add 2 "$c/constant/radiationProperties"
cases+=(twistedBoxTheoreticalMax)
app[twistedBoxTheoreticalMax]=buoyantSimpleFoam
times[twistedBoxTheoreticalMax]=1

for n in fin saddle; do
    c="$WORK/$n"
    baseCase "$c"
    rm -rf "${c:?}/0"
    python3 "$HERE/solar_mesh.py" "$n" "$c"
    blockMeshCase "$c"
    fd -entry SIMPLE/pRefCell -add 0 "$c/system/fvSolution"
    fd -entry SIMPLE/pRefValue -add 1e5 "$c/system/fvSolution"
    rad sunLoadModel sunLoadConstant "$c"
    fd -entry solarLoadCoeffs/directSolarRad -add 500 "$c/constant/radiationProperties"
    fd -entry solarLoadCoeffs/diffuseSolarRad -add 40 "$c/constant/radiationProperties"
    cases+=("$n")
    app[$n]=buoyantSimpleFoam
    times[$n]=1
done
blackWalls "$WORK/fin" ZMax
rad sunDirection "(-1 0 -0.5)" "$WORK/fin"
# The fin lit from the side: rays from the YMax wall cross the opposite
# wall through edges shared by its triangles (missed by both without a
# tolerance).
c="$WORK/finSide"
rm -rf "${c:?}" && cp -r "$WORK/fin" "$c"
rad sunDirection "(-1 0.7 -1.5)" "$c"
cases+=(finSide)
app[finSide]=buoyantSimpleFoam
times[finSide]=1
# The fin with wallCoupled false: the sunlight absorbed by the walls heats
# their cells (v1912's Ru), so T changes; tight solvers, 5 iterations,
# the flow compared too.
c="$WORK/finUncoupled"
rm -rf "${c:?}" && cp -r "$WORK/fin" "$c"
rad wallCoupled false "$c"
fd -entry endTime -set 5 "$c/system/controlDict"
fd -entry writeInterval -set 5 "$c/system/controlDict"
fd -entry solvers/p_rgh -set '{ solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
fd -entry 'solvers/"(U|h|k|epsilon)"' -set '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-13; relTol 0; maxIter 5000; }' \
    "$c/system/fvSolution"
cases+=(finUncoupled)
app[finUncoupled]=buoyantSimpleFoam
times[finUncoupled]=5
flow[finUncoupled]=1
blackWalls "$WORK/saddle" "(ZMax|XMax)"
rad sunDirection "(-1 0 -0.3)" "$WORK/saddle"

# --- run and compare -----------------------------------------------------------
fail=0
for name in "${cases[@]}"; do
    if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
    fields="qr qprimaryRad_0 qprimaryRad_1 ${extra[$name]:-}"
    c="$WORK/$name"
    v="$WORK/${name}_vela"
    a=${app[$name]}
    rm -rf "$v" "${v}_control"
    cp -r "$c" "$v"
    cp -r "$c" "${v}_control"
    (cd "$c" && $a > "log.$a" 2>&1) || { echo "$name: $a failed"; tail "$c/log.$a"; exit 1; }
    VELA_EMULATE_V1912_ALIASING=${alias[$name]:-} "$BUILD/vela" -strict -case "$v" > "$v/log.vela" 2>&1 || { echo "$name: vela failed"; tail "$v/log.vela"; fail=1; continue; }
    grep -q "^VelaCFD .* vela ($a)" "$v/log.vela" || { echo "$name: vela did not run $a"; fail=1; }
    a1=$(grep -m1 "potential' direct hits" "$c/log.$a")
    a2=$(grep -m1 "potential' direct hits" "$v/log.vela")
    [ "$a1" = "$a2" ] || { echo "$name: potential hits differ: '$a1' vs '$a2'"; fail=1; }
    for t in ${times[$name]}; do
        echo "== $name ($a, t = $t)"
        python3 "$PATCHCMP" "$v/$t" "$c/$t" 1e-9 $fields || fail=1
        # Cases with converged solves: the flow too (absorbed sunlight
        # heats the cells of walls whose qr is not coupled).
        if [ -n "${flow[$name]:-}" ]; then
            python3 "$HERE/../solvers/compare_fields.py" "$v/$t" "$c/$t" 1e-6 T U p_rgh || fail=1
        fi
    done
    # Must-fail control: every absorptivity x 1.001.
    python3 - "${v}_control/constant/boundaryRadiationProperties" <<'PYEOF'
import re, sys
p = sys.argv[1]
t = open(p).read()
t, n = re.subn(r"(absorptivity\s*\()([^)]*)\)",
               lambda m: m.group(1) + " ".join(repr(float(x) * 1.001) for x in m.group(2).split()) + ")", t)
assert n > 0, "no absorptivity found"
open(p, "w").write(t)
PYEOF
    VELA_EMULATE_V1912_ALIASING=${alias[$name]:-} "$BUILD/vela" -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 || {
        echo "$name: control run failed"
        fail=1
        continue
    }
    t=${times[$name]##* }
    if python3 "$PATCHCMP" "${v}_control/$t" "$c/$t" 1e-9 $fields > "${v}_control/compare.txt" 2>&1 ||
        ! grep -q "FAILED" "${v}_control/compare.txt"; then
        echo "  must-fail control: not detected (the gate cannot see absorptivity x 1.001)"
        cat "${v}_control/compare.txt"
        fail=1
    else
        echo "  must-fail control: detected (as required)"
    fi
done

# --- decomposed runs ------------------------------------------------------------
# The shading and reflected rays cross processor boundaries (OpenFOAM: a
# distributed triangle surface). Vela runs decomposed on 2 and 4 processors
# (OpenFOAM's decomposePar/reconstructPar, hierarchical) must give the serial
# OpenFOAM fluxes; the absorptivity x 1.001 control decomposed the same way
# must FAIL.
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# runDecomposed <run dir> <np> <case to copy (dictionaries and 0/)>
runDecomposed() {
    rm -rf "${1:?}"
    cp -r "${3:?}" "$1"
    rm -rf "${1:?}"/[1-9]* "${1:?}"/processor*
    local n="(2 1 1)"
    [ "$2" = 4 ] && n="(2 2 1)"
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains %s;\nmethod hierarchical;\nhierarchicalCoeffs { n %s; delta 0.001; order xyz; }\n' \
        "$2" "$n" > "$1/system/decomposeParDict"
    (cd "$1" && decomposePar > log.decomposePar 2>&1) || { echo "decomposePar failed ($1)"; return 1; }
    # shellcheck disable=SC2086 # MPIRUN holds its options
    (cd "$1" && OMP_NUM_THREADS=1 $MPIRUN -np "$2" "$BUILD/vela" -parallel -strict > log.vela 2>&1) ||
        { echo "vela -parallel failed ($1)"; tail "$1/log.vela"; return 1; }
    (cd "$1" && reconstructPar > log.reconstructPar 2>&1) || { echo "reconstructPar failed ($1)"; return 1; }
}
if ! command -v mpirun > /dev/null; then
    echo "-- decomposed: SKIPPED (mpirun not found)"
else
    for name in carSolarPanelReflected fin; do
        if [ -n "${VELA_CASES:-}" ] && ! [[ $name =~ $VELA_CASES ]]; then continue; fi
        fields="qr qprimaryRad_0 qprimaryRad_1 ${extra[$name]:-}"
        c="$WORK/$name"
        t=${times[$name]##* }
        for np in 2 4; do
            r="$WORK/${name}_np$np"
            echo "== $name decomposed on $np processors (t = $t)"
            runDecomposed "$r" "$np" "$WORK/${name}_vela" || { fail=1; continue; }
            a1=$(grep -m1 "potential' direct hits" "$c/log.${app[$name]}")
            a2=$(grep -m1 "potential' direct hits" "$r/log.vela")
            [ "$a1" = "$a2" ] || { echo "$name np $np: potential hits differ: '$a1' vs '$a2'"; fail=1; }
            python3 "$PATCHCMP" "$r/$t" "$c/$t" 1e-9 $fields || fail=1
        done
        r="$WORK/${name}_np2_control"
        if runDecomposed "$r" 2 "$WORK/${name}_vela_control" &&
            ! python3 "$PATCHCMP" "$r/$t" "$c/$t" 1e-9 $fields > "$r/compare.txt" 2>&1 &&
            grep -q "FAILED" "$r/compare.txt"; then
            echo "  must-fail control (decomposed): detected (as required)"
        else
            echo "  must-fail control (decomposed): not detected"
            fail=1
        fi
    done
fi

if [ "$fail" -ne 0 ]; then
    echo "== solarLoad validation FAILED"
    exit 1
fi
echo "== all solarLoad validation gates passed"
