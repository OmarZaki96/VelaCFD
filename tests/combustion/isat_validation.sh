#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the ISAT chemistry table (TDAC) of v1912 and v2412
# cases. The table is VelaCFD's own, written from S.B. Pope, Combust. Theory
# Modelling 1 (1997) 41-63, with the record keeping measured by running
# OpenFOAM. OpenFOAM writes what the table did in every cell
# (TabulationResults: added a record, grew one, retrieved), so the gate
# compares the decisions one by one, every step, and then every field, to
# 1e-6 of its largest value. Runs, all with upwind convection, tight linear
# solvers and ODE relTol 1e-4:
#   gri: the tutorial counterFlowFlame2D_GRI_TDAC (GRI-Mech 3.0 with DAC
#     reduction), 40 steps, against v1912.
#   full: the same with 40 records at most, a table that keeps filling up.
#   dlr: the tutorial DLR_A_LTS (local time stepping, RAS, EDC), 10 steps on
#     2 processors, against v1912.
#   restart: dlr restarted from step 5 by both codes (the table starts empty).
#   last: dlr on one processor, 5 steps, with OH moved to the end of the
#     species list. When the time step can change (local time stepping,
#     adjustTimeStep), v1912 and v2412 return the last-listed specie of a
#     retrieved record as stored, without the linear correction, which an
#     inert N2 in that place hides.
#   edc: the same with a fixed time step (Euler) and EDC, whose own reaction
#     time per cell does not count as a changing time step.
#   v2412: dlr on one processor as a v2412 case, against stored v2412
#     results. v2412 floors the equilibrium constants of reverse reactions
#     far lower than v1912, which HO2 and H2O2 show.
# Must-fail controls: gri with a tolerance of 1.1e-4 instead of 1e-4, and
# v2412 run as a v1912 case.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites its stored results.
# VELA_ISAT_STORED=1 runs only the v2412 case and its control, without
# OpenFOAM (GPU machines): VelaCFD's utilities prepare it, and the tutorials
# come from Ubuntu's openfoam-examples package when they are not installed.
# GPU builds use another ordering in the preconditioners, and this case then
# takes 2 decisions differently from step 6 on (3e-2 of H2O2), as a CPU run
# with that ordering (VELA_NATURAL_DIC=0) does. OpenFOAM v2412 moves as much
# itself: 1 decision and 7e-3 of HO2 with the diagonal preconditioner, 201
# and 4e-1 with solver tolerances of 1e-16. This mode allows 5 decisions and
# 0.1; its control is 4.5e-1 off.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/combustion/isat_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "isat_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: isat_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
STORED_ONLY=${VELA_ISAT_STORED:-0}
[ "$STORED_ONLY" = 1 ] || command -v reactingFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingFoam not found)"; exit 1; }
export VELA_SOLVER_SELECTION=${VELA_SOLVER_SELECTION:-exact}
CASE="$HERE/isat_case.py"
STORED="$HERE/data/isat/dlr2412.json.gz"
TOL=${VELA_ISAT_TOL:-1e-6}
ALLOWED=0
if [ "${VELA_ISAT_STORED:-0}" = 1 ]; then TOL=0.1; ALLOWED=5; fi

TUT=""
EXAMPLES=""
if [ "$STORED_ONLY" = 1 ]; then
    for u in chemkinToFoam blockMesh setFields; do eval "$u() { \"$BUILD/vela\" $u \"\$@\"; }"; done
    if [ ! -d /usr/share/doc/openfoam-examples/examples ] && [ -z "${FOAM_TUTORIALS:-}" ]; then
        EXAMPLES="$WORK/examples/usr/share/doc/openfoam-examples/examples"
        mkdir -p "$WORK/examples"
        (cd "$WORK/examples" && apt-get download openfoam-examples > log.apt 2>&1 && dpkg-deb -x openfoam-examples*.deb .) ||
            { cat "$WORK/examples/log.apt"; exit 1; }
    fi
fi
for d in "$EXAMPLES" "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/combustion/reactingFoam/laminar/counterFlowFlame2D_GRI_TDAC" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/combustion/reactingFoam"
echo "== OpenFOAM: $(command -v reactingFoam || echo none), tutorials: $TUT, work dir: $WORK"

# name tutorial steps deltaT [banner]
setUp() {
    local c="$WORK/$1"
    rm -rf "${WORK:?}/${1:?}" && cp -r "$TUT/$2" "$c"
    chmod -R u+w "$c"
    find "$c" -name '*.gz' -exec gunzip {} +
    rm -rf "${c:?}"/[1-9]* "${c:?}"/0.[0-9]* "${c:?}"/processor* "${c:?}"/log.* "${c:?}"/constant/polyMesh
    [ -e "$c/system/blockMeshDict" ] || cp "$TUT/laminar/counterFlowFlame2D_GRI/system/blockMeshDict" "$c/system/"
    [ -d "$c/0" ] || cp -r "$c/0.orig" "$c/0"
    local f
    for f in "$c"/0/*.orig; do [ ! -f "$f" ] || cp "$f" "${f%.orig}"; done
    python3 "$CASE" prepare "$c" "$3" "$4" "${@:5}"
    if [ -d "$c/chemkin" ] && [ ! -e "$c/constant/reactionsGRI" ]; then
        (cd "$c" && chemkinToFoam chemkin/grimech30.dat chemkin/thermo30.dat chemkin/transportProperties \
            constant/reactionsGRI constant/thermo.compressibleGasGRI > log.chemkinToFoam 2>&1)
    fi
    (cd "$c" && blockMesh > log.blockMesh 2>&1) || { tail "$c/log.blockMesh"; exit 1; }
    if [ -e "$c/system/setFieldsDict" ]; then
        (cd "$c" && setFields > log.setFields 2>&1) || { tail "$c/log.setFields"; exit 1; }
    fi
}
copy() { rm -rf "${WORK:?}/${2:?}" && cp -r "$WORK/$1" "$WORK/$2"; }
foam() {  # case [np]
    (cd "$WORK/$1" && if [ -n "${2:-}" ]; then mpirun -np "$2" reactingFoam -parallel; else reactingFoam; fi \
        > log.reactingFoam 2>&1) || { echo "reactingFoam failed"; tail "$WORK/$1/log.reactingFoam"; exit 1; }
}
vela() {  # case [np]
    (cd "$WORK/$1" && if [ -n "${2:-}" ]; then mpirun -np "$2" "$BUILD/vela" -strict -parallel; else "$BUILD/vela" -strict; fi \
        > log.vela 2>&1) || { echo "vela failed"; tail "$WORK/$1/log.vela"; exit 1; }
}

setUp dlr2412 RAS/DLR_A_LTS 10 1 2412
if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    foam dlr2412
    mkdir -p "$(dirname "$STORED")"
    python3 "$CASE" store "$WORK/dlr2412" "$STORED"
    echo "v2412 reference written to $STORED"
    exit 0
fi
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }

fail=0
check() {  # title vela-case reference [first]
    echo "== $1"
    python3 "$CASE" compare "$WORK/$2" "$3" "$TOL" "${4:-0}" "$ALLOWED" || fail=1
}
mustFail() {  # title vela-case reference
    local out
    if out=$(python3 "$CASE" compare "$WORK/$2" "$3" "$TOL" 0 "$ALLOWED"); then
        echo "  must-fail control ($1): PASSED the check, so the gate cannot see the change"; fail=1
    elif grep -q "  FAILED$" <<< "$out"; then
        echo "  must-fail control ($1): detected (as required)"
    else
        echo "  must-fail control ($1): the comparison did not run"; fail=1
    fi
    echo "$out"
}

if [ "$STORED_ONLY" != 1 ]; then
setUp gri laminar/counterFlowFlame2D_GRI_TDAC 40 1e-6
copy gri full
foamDictionary -entry tabulation/maxNLeafs -set 40 "$WORK/full/constant/chemistryProperties" > /dev/null
copy gri control
foamDictionary -entry tabulation/tolerance -set 1.1e-4 "$WORK/control/constant/chemistryProperties" > /dev/null
for k in gri full; do
    copy $k ${k}_vela
    foam $k
    vela ${k}_vela
done
check "counterFlowFlame2D_GRI_TDAC" gri_vela "$WORK/gri"
vela control
mustFail "tolerance 1.1e-4" control "$WORK/gri"
check "the same, 40 records at most" full_vela "$WORK/full"

setUp dlr RAS/DLR_A_LTS 10 1
{ echo 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }'
  echo 'numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }'
} > "$WORK/dlr/system/decomposeParDict"
(cd "$WORK/dlr" && decomposePar > log.decomposePar 2>&1) || { tail "$WORK/dlr/log.decomposePar"; exit 1; }
copy dlr dlr_vela
foam dlr 2
vela dlr_vela 2
check "DLR_A_LTS on 2 processors" dlr_vela "$WORK/dlr"

copy dlr restart
foamDictionary -entry startTime -set 5 "$WORK/restart/system/controlDict" > /dev/null
for p in 0 1; do
    rm -rf "${WORK:?}/restart/processor$p"/[6-9] "${WORK:?}/restart/processor$p/10"
    # Species that were never active have no file there.
    cp "$WORK/restart/processor$p/0/Ydefault" "$WORK/restart/processor$p/5/"
done
copy restart restart_vela
foam restart 2
vela restart_vela 2
check "the same, restarted from step 5" restart_vela "$WORK/restart" 6

setUp last RAS/DLR_A_LTS 5 1
python3 - "$WORK/last/constant/reactionsGRI" <<'PY'
import re, sys
text = open(sys.argv[1]).read()
body = re.search(r"species\s+(\d+)\s*\(\n(.*?)\n\)", text, re.S)
names = body.group(2).split()
names.append(names.pop(names.index("OH")))
text = text[: body.start(2)] + "\n" + "\n".join(names) + "\n" + text[body.end(2) :]
open(sys.argv[1], "w").write(text)
PY
copy last last_vela
foam last
vela last_vela
check "DLR_A_LTS with OH as the last specie" last_vela "$WORK/last"

# With EDC each cell has its own reaction time, but the time step is fixed:
# the last specie is then treated like the others.
copy last edc
foamDictionary -entry ddtSchemes/default -set Euler "$WORK/edc/system/fvSchemes" > /dev/null
foamDictionary -entry deltaT -set 1e-6 "$WORK/edc/system/controlDict" > /dev/null
foamDictionary -entry endTime -set 5e-6 "$WORK/edc/system/controlDict" > /dev/null
rm -rf "${WORK:?}"/edc/[1-9]*
foamDictionary -entry combustionModel -set EDC "$WORK/edc/constant/combustionProperties" > /dev/null
for k in maxDeltaT maxCo alphaTemp alphaY Yref rDeltaTSmoothingCoeff rDeltaTDampingCoeff; do
    foamDictionary -entry PIMPLE/$k -remove "$WORK/edc/system/fvSolution" > /dev/null 2>&1 || true
done
copy edc edc_vela
foam edc
vela edc_vela
check "DLR_A with EDC, a fixed time step and OH as the last specie" edc_vela "$WORK/edc"
fi

copy dlr2412 v1912
sed -i 's/Version:  v2412/Version:  v1912/' "$WORK/v1912/system/controlDict"
vela dlr2412
vela v1912
check "DLR_A_LTS as a v2412 case" dlr2412 "$STORED"
mustFail "run as v1912" v1912 "$STORED"

if [ "$fail" -ne 0 ]; then
    echo "isat validation: FAILED"
    exit 1
fi
if [ "$STORED_ONLY" = 1 ]; then
    echo "isat validation: the stored v2412 case is within its limits"
else
    echo "isat validation: VelaCFD's table takes OpenFOAM's decision in every cell"
fi
