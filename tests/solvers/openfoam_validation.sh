#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validates velaSimple and velaPimple against a real OpenFOAM installation.
# Each case is generated from an OpenFOAM tutorial, run with OpenFOAM and with
# VelaCFD, and the written fields are compared. Linear-solver tolerances are
# tightened (1e-12, relTol 0) so that the comparison checks the
# discretisation and the algorithm rather than linear-solver iteration paths.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/openfoam_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: openfoam_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v pimpleFoam >/dev/null || { echo "OpenFOAM is not sourced (pimpleFoam not found)"; exit 1; }
for b in velaSimple velaPimple; do [ -x "$BUILD/$b" ] || { echo "missing $BUILD/$b"; exit 1; }; done

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/simpleFoam/pitzDaily" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

fd() { foamDictionary "$@" >/dev/null; }
tight() {  # case, solver dictionary keys...
    local c=$1; shift
    for k in "$@"; do
        fd -entry "solvers/$k/tolerance" -set 1e-12 "$c/system/fvSolution"
        fd -entry "solvers/$k/relTol" -set 0 "$c/system/fvSolution"
        fd -entry "solvers/$k/maxIter" -set 5000 "$c/system/fvSolution"
    done
    fd -entry writePrecision -set 12 "$c/system/controlDict"
}
newCase() {  # src dst
    rm -rf "$2"
    cp -r "$1" "$2"
    chmod -R u+w "$2"
    rm -rf "$2"/[1-9]* "$2"/0.[0-9]* "$2"/log.*
}

# --- cases -------------------------------------------------------------------
cases=()

# Lid-driven cavity as a pimpleFoam case (PISO: 1 outer, 2 correctors).
c="$WORK/cavity"
newCase "$TUT/incompressible/icoFoam/cavity/cavity" "$c"
fd -entry application -set pimpleFoam "$c/system/controlDict"
printf 'FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\nsimulationType laminar;\n' \
    > "$c/constant/turbulenceProperties"
fd -entry transportModel -add Newtonian "$c/constant/transportProperties"
fd -entry "divSchemes/div((nuEff*dev2(T(grad(U)))))" -add "Gauss linear" "$c/system/fvSchemes"
fd -entry PISO -remove "$c/system/fvSolution"
fd -entry PIMPLE -add "{ nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }" "$c/system/fvSolution"
fd -entry solvers/UFinal -add '{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-05; relTol 0; }' "$c/system/fvSolution"
tight "$c" p pFinal U UFinal
cases+=("cavity pimpleFoam velaPimple 0.5 U p phi")

# Same cavity with backward ddt, PIMPLE outer correctors, SIMPLEC,
# relaxation, linearUpwind and an adjustable time step.
c2="$WORK/cavityPimple"
newCase "$c" "$c2"
fd -entry ddtSchemes/default -set backward "$c2/system/fvSchemes"
fd -entry "divSchemes/div(phi,U)" -set "Gauss linearUpwind grad(U)" "$c2/system/fvSchemes"
fd -entry PIMPLE/nOuterCorrectors -set 3 "$c2/system/fvSolution"
fd -entry PIMPLE/consistent -add yes "$c2/system/fvSolution"
fd -entry relaxationFactors -add '{ equations { U 0.8; } fields { p 0.7; } }' "$c2/system/fvSolution"
fd -entry adjustTimeStep -add yes "$c2/system/controlDict"
fd -entry maxCo -add 0.8 "$c2/system/controlDict"
fd -entry writeControl -set adjustableRunTime "$c2/system/controlDict"
fd -entry writeInterval -set 0.1 "$c2/system/controlDict"
fd -entry endTime -set 0.3 "$c2/system/controlDict"
cases+=("cavityPimple pimpleFoam velaPimple 0.3 U p phi")

# pitzDaily, laminar at nu = 1e-3 (steady), tutorial schemes and SIMPLEC.
c3="$WORK/pitzDailyLaminar"
newCase "$TUT/incompressible/simpleFoam/pitzDaily" "$c3"
fd -entry functions -remove "$c3/system/controlDict" || true
fd -entry simulationType -set laminar "$c3/constant/turbulenceProperties"
fd -entry nu -set 1e-3 "$c3/constant/transportProperties"
rm -f "$c3"/0/{k,epsilon,omega,nut,nuTilda,f,v2}
tight "$c3" p '"(U|k|epsilon|omega|f|v2)"'
fd -entry endTime -set 50 "$c3/system/controlDict"
fd -entry writeInterval -set 50 "$c3/system/controlDict"
cases+=("pitzDailyLaminar simpleFoam velaSimple 50 U p phi")

# --- run and compare -----------------------------------------------------------
fail=0
for entry in "${cases[@]}"; do
    read -r name ofSolver velaSolver t fields <<<"$entry"
    c="$WORK/$name"
    (cd "$c" && blockMesh > log.blockMesh 2>&1)
    v="$WORK/${name}_vela"
    rm -rf "$v"
    cp -r "$c" "$v"
    (cd "$c" && $ofSolver > log.$ofSolver 2>&1) || { echo "$name: $ofSolver failed"; tail "$c/log.$ofSolver"; exit 1; }
    "$BUILD/$velaSolver" -case "$v" > "$v/log.$velaSolver" 2>&1 || { echo "$name: $velaSolver failed"; tail "$v/log.$velaSolver"; fail=1; continue; }
    echo "== $name ($velaSolver vs $ofSolver, t = $t)"
    python3 "$HERE/compare_fields.py" "$v/$t" "$c/$t" 1e-6 $fields || fail=1
    a=$(grep -E "^deltaT|^Time =" "$v/log.$velaSolver" || true)
    b=$(grep -E "^deltaT|^Time =" "$c/log.$ofSolver" || true)
    if [ "$a" = "$b" ]; then
        echo "  time steps: identical"
    else
        echo "  time steps: DIFFER"; diff <(echo "$a") <(echo "$b") | head || true; fail=1
    fi
done

if [ "$fail" -ne 0 ]; then echo "== FAILED"; exit 1; fi
echo "== all solver validation checks passed"
