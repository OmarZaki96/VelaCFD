#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
# Validation gate of OpenFOAM 13's multiphaseEuler module on a deforming
# mesh: the bubble column of of13_euler_refiner_validation.sh without the
# refiner, its bottom (the inlet) oscillating up and down as a piston, the
# interior points following by displacementLaplacian, so that every cell
# changes its volume each step (correctPhi yes, two alpha sub-cycles).
# OpenFOAM v1912, which CI installs, has no such module, so the cases are
# compared with the results OpenFOAM 13's foamRun computed for them, stored
# gzipped in tests/multiphase/data/of13EulerDeforming.
# Cases: laminar phases; kOmegaSST water. Four steps each.
# What it checks (OpenFOAM 13 rules on a mesh whose volumes change):
#   - MULES::explicitSolve scales the old fraction by Vsc0/Vsc;
#   - inside an alpha sub-cycle Vsc0/Vsc are the volumes at the sub-cycle's
#     start and end, between V0 and V;
#   - the phases' turbulence equations take the old part of
#     fvm::ddt(alpha, rho, k) in the old volumes, and their div(U) from the
#     absolute phase flux.
# Must-fail controls: the old fraction unscaled
# (VELA_MULES_EXPLICIT_STATIC_OLD=1), full-step volumes in every sub-cycle
# (VELA_EULER_SUBCYCLE_FULL_VOLUMES=1), the turbulence ddt's old part in the
# new volumes (VELA_EULER_TURBULENCE_DDT_STATIC_OLD=1) and div(U) from the
# relative flux (VELA_EULER_TURBULENCE_DIVU_RELATIVE=1).
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored references.
# Usage: tests/multiphase/of13_euler_deforming_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "of13_euler_deforming_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: of13_euler_deforming_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/of13EulerDeforming"
COMPARE="$HERE/../solvers/compare_fields.py"
TOL=${VELA_OF13_EULER_DEFORMING_TOL:-1e-8}
TIMES="0.01 0.02"
FIELDS="alpha.air U.air U.water p_rgh"
TURBFIELDS="k.water omega.water nut.water"
CASES="laminar kOmegaSST"
[ -x "$BUILD/vela" ] || [ "${MAKE_REFERENCE:-}" = 1 ] || { echo "missing $BUILD/vela"; exit 1; }

# header, field and setUp (the bubble column).
# shellcheck source=tests/multiphase/of13_euler_column_case.sh
source "$HERE/of13_euler_column_case.sh"

fieldsOf() {  # case
    case $1 in
        laminar) echo "$FIELDS" ;;
        kOmegaSST) echo "$FIELDS $TURBFIELDS" ;;
    esac
}

setUpDeforming() {  # dir case
    local c=$1 kind=$2
    setUp "$c"
    sed -i 's/endTime 0.2; deltaT 0.005;/endTime 0.02; deltaT 0.005;/; s/writeInterval 0.1;/writeInterval 0.01;/' \
        "$c/system/controlDict"
    { header dictionary dynamicMeshDict; cat <<'EOF'
mover
{
    type motionSolver; libs ("libfvMotionSolvers.so");
    motionSolver displacementLaplacian;
    diffusivity uniform;
}
EOF
    } > "$c/constant/dynamicMeshDict"
    { header pointVectorField pointDisplacement; cat <<'EOF'
dimensions [0 1 0 0 0 0 0];
internalField uniform (0 0 0);
boundaryField
{
    inlet { type oscillatingDisplacement; amplitude (0 0.002 0); omega 20; value uniform (0 0 0); }
    outlet { type fixedValue; value uniform (0 0 0); }
    walls { type slip; }
}
EOF
    } > "$c/0/pointDisplacement"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
v = open(c + "/system/fvSolution").read()
v = v.replace("solvers\n{\n", "solvers\n{\n"
    "    cellDisplacement { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }\n", 1)
assert "faceMomentum no;" in v
v = v.replace("faceMomentum no;", "faceMomentum no; correctPhi yes;")
open(c + "/system/fvSolution", "w").write(v)
PYEOF
    # Some water above the column too: OpenFOAM 13's water turbulence models
    # need alpha.water > 0 everywhere.
    sed -i 's/volScalarFieldValue alpha.air 1 volScalarFieldValue alpha.water 0 )/volScalarFieldValue alpha.air 0.99 volScalarFieldValue alpha.water 0.01 )/' \
        "$c/system/setFieldsDict"
    sed -i 's/inletValue uniform 1; value uniform 1;/inletValue uniform 0.99; value uniform 0.99;/' "$c/0/alpha.air"
    sed -i 's/inletValue uniform 0; value uniform 0;/inletValue uniform 0.01; value uniform 0.01;/' "$c/0/alpha.water"
    [ "$kind" = laminar ] && return 0
    { header dictionary momentumTransport.water
      echo "simulationType RAS; RAS { model kOmegaSST; turbulence on; printCoeffs off; }"
    } > "$c/constant/momentumTransport.water"
    field "$c/0/k.water" volScalarField "[0 2 -2 0 0 0 0]" "uniform 1e-4" "type fixedValue; value uniform 1e-4;" \
        "type inletOutlet; phi phi.water; inletValue uniform 1e-4; value uniform 1e-4;" "type kqRWallFunction; value uniform 1e-4;"
    field "$c/0/omega.water" volScalarField "[0 0 -1 0 0 0 0]" "uniform 1" "type fixedValue; value uniform 1;" \
        "type inletOutlet; phi phi.water; inletValue uniform 1; value uniform 1;" "type omegaWallFunction; value uniform 1;"
    field "$c/0/nut.water" volScalarField "[0 2 -1 0 0 0 0]" "uniform 0" "type calculated; value uniform 0;" \
        "type calculated; value uniform 0;" "type nutkWallFunction; value uniform 0;"
    python3 - "$c" <<'PYEOF'
import sys
c = sys.argv[1]
h = open(c + "/system/fvSchemes").read()
assert "    div(alphaRhoPhi,K) Gauss upwind;\n" in h
h = h.replace("    div(alphaRhoPhi,K) Gauss upwind;\n",
              "    div(alphaRhoPhi,K) Gauss upwind;\n    \"div\\(alphaRhoPhi.water,(k|omega).water\\)\" Gauss upwind;\n")
if "wallDist" not in h:
    h += "wallDist { method meshWave; }\n"
open(c + "/system/fvSchemes", "w").write(h)
v = open(c + "/system/fvSolution").read()
v = v.replace("solvers\n{\n", "solvers\n{\n"
    "    \"(k|omega).*\" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; minIter 1; }\n", 1)
open(c + "/system/fvSolution", "w").write(v)
PYEOF
}

prepare() {  # dir tool-prefix
    (cd "$1" && $2 blockMesh > log.blockMesh 2>&1 && $2 setFields > log.setFields 2>&1) ||
        { tail -n 20 "$1"/log.*; exit 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    rm -rf "${REF:?}"; mkdir -p "$REF"
    for k in $CASES; do
        setUpDeforming "$WORK/ref-$k" "$k"
        prepare "$WORK/ref-$k" ""
        (cd "$WORK/ref-$k" && foamRun > log.foamRun 2>&1) || { echo "OpenFOAM failed ($k)"; exit 1; }
        for t in $TIMES; do
            mkdir -p "$REF/$k/$t"
            for f in $(fieldsOf "$k"); do gzip -9 -n -c "$WORK/ref-$k/$t/$f" > "$REF/$k/$t/$f.gz"; done
        done
    done
    echo "references written to $REF ($(foamVersion 2>/dev/null || echo "OpenFOAM $WM_PROJECT_VERSION"))"
    exit 0
fi

runCase() {  # dir case [VAR=value]: VelaCFD's run, 0 when it matches the reference
    local c=$1 k=$2 t ok=0 f
    setUpDeforming "$c" "$k"
    prepare "$c" "$BUILD/vela"
    (cd "$c" && env ${3:+"$3"} "$BUILD/vela" -strict > log.vela 2>&1) || { tail -n 20 "$c/log.vela"; exit 1; }
    for t in $TIMES; do
        mkdir -p "$c/ref-$t"
        for f in $(fieldsOf "$k"); do gunzip -c "$REF/$k/$t/$f.gz" > "$c/ref-$t/$f"; done
        # shellcheck disable=SC2046
        python3 "$COMPARE" "$c/$t" "$c/ref-$t" "$TOL" $(fieldsOf "$k") || ok=1
    done
    return $ok
}

fail=0
for k in $CASES; do
    if runCase "$WORK/$k" "$k"; then
        echo "PASS deforming bubble column ($k)"
    else
        echo "FAIL deforming bubble column ($k)"; fail=1
    fi
done
for control in laminar:VELA_MULES_EXPLICIT_STATIC_OLD=1 laminar:VELA_EULER_SUBCYCLE_FULL_VOLUMES=1 \
    kOmegaSST:VELA_EULER_TURBULENCE_DDT_STATIC_OLD=1 kOmegaSST:VELA_EULER_TURBULENCE_DIVU_RELATIVE=1; do
    k=${control%%:*}; e=${control#*:}
    if runCase "$WORK/control-${e%%=*}" "$k" "$e" > "$WORK/control-${e%%=*}.log" 2>&1; then
        echo "FAIL control $e matched (the gate cannot see it)"; fail=1
    else
        echo "PASS control $e departs"
    fi
done

[ "$fail" = 0 ] && echo "== OpenFOAM 13 multiphaseEuler deforming-mesh validation: PASS" ||
    { echo "== OpenFOAM 13 multiphaseEuler deforming-mesh validation: FAIL"; exit 1; }
