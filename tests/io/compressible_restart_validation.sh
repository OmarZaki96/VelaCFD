#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of restarts with a rotating frame (MRF) or a moving mesh
# and backward time stepping (data/compressibleRestart/<case>/case, a user's
# own small 2-D cases). Vela runs each case's blockMesh (topoSet, setFields),
# decomposePar (2), the solver to the middle time on 2 processes, the restart
# to the end and reconstructPar; the result is compared with the OpenFOAM
# version's own serial run stopped and restarted at the middle time (its
# decomposed run agrees with it to 1e-11).
#  fluidMrf13          OpenFOAM 13 fluid, closed box spun up by an MRF zone,
#                      backward. Vela restarted with rhoUf = interpolate(rho*U)
#                      as on a fresh start, not the written rhoUf: 3.5% off in
#                      U (Euler as well); backward was refused.
#  vofMrf13            OpenFOAM 13 incompressibleVoF, tank with an MRF zone,
#                      Euler. Same with Uf: 1.5% off in U after a restart.
#  fluidMoving13       OpenFOAM 13 fluid, whole mesh in oscillating rotation,
#                      backward. OpenFOAM counts the mesh as moving only once
#                      it has moved in this run, so the first restarted step's
#                      fvc::div(fvc::absolute(phi)) has no mesh flux: 2e-7 off.
#  fluidMrfMoving13    fluidMrf13's box in oscillating linear motion as well,
#                      Euler. OpenFOAM's motion correction takes the frame
#                      flux off the mass flux without the density
#                      (MRF.makeRelative(phi)), and its rhoUf and ddtCorr hold
#                      the flux absolute to the zones: Vela was 10% off in U
#                      from the first step.
#  vofMrfMoving13      vofMrf13's tank in oscillating linear motion as well,
#                      Euler. Vela's VoF motion correction left out the MRF
#                      walls and frame flux, and corrected Uf from the
#                      relative flux: 70% off in U from the first step.
#  rhoPimpleCnMoving2412 v2412 rhoPimpleFoam, a box with an MRF zone in
#                      oscillating linear motion, Crank-Nicolson 0.9, with
#                      fieldAverage/probes. v2412 names correctPhi's state
#                      ddt0(thermo:psi,pcorr) (OpenFOAM 13 ddt0(psi,pcorr));
#                      Vela read only the OpenFOAM 13 name, so the restart
#                      took a first Crank-Nicolson step there: 2e-6 off.
#  reactingCn2412      v2412 reactingFoam, the counterFlowFlame2D layout with
#  reactingBackward2412 Crank-Nicolson 0.9 / backward (Vela refused both), on
#                      2 processors. hePsiThermo gives psi an old level from
#                      the start when p_0 or T_0 is read, so the restarted
#                      first step's fvm::ddt(psi, p) takes psi from before
#                      the energy solve; species _0 files are written and
#                      read. References: OpenFOAM v2412's own decomposed
#                      restart (MAKE_REFERENCE writes its serial restart,
#                      1e-5 from that). Chemistry round-off (OpenFOAM's own serial
#                      and decomposed restarts differ by 1e-5): tolerance
#                      1e-4 (Vela 1e-6; without the psi rule 8e-2).
#  fireBackward2412    v2412 fireFoam, smallPoolFire2D with backward, fixed
#                      dt, tight solvers, on 2 processors. fireFoam's
#                      fvc::ddt(psi, rho)*gh and fvc::ddt(psi)*pRef were Euler
#                      forms (the run was refused). Reference: OpenFOAM
#                      v2412's decomposed restart; tolerance 1e-6 (Vela 3e-8,
#                      OpenFOAM's own restart vs straight run 4e-8; with the
#                      Euler forms U was 1e-2 off).
#                      fvc::div(fvc::absolute(phi)) has no mesh flux: 2e-7 off
#                      (Euler as well); backward was refused.
#  rhoPimpleMoving2412 v2412 rhoPimpleFoam, the same rotation, backward: the
#                      backward mesh flux, and correctPhi's ddt(psi,pcorr)
#                      (v2412 takes the backward coefficient from the time
#                      index, not the pcorr field's old levels). Was refused.
# Vela and OpenFOAM agree to about 1e-11; tolerance 1e-9. Must-fail control:
# vofMrf13's omega 20 -> 20.01 rpm.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 (or v2412) sourced rewrites the stored
# references of that version's cases.
#
# Usage: tests/io/compressible_restart_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "compressible_restart_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: compressible_restart_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/compressibleRestart"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_COMPRESSIBLE_RESTART_TOL:-1e-9}
CASES=${VELA_CASES:-"fluidMrf13 vofMrf13 fluidMoving13 fluidMrfMoving13 vofMrfMoving13 rhoPimpleCnMoving2412 reactingCn2412 reactingBackward2412 fireBackward2412 rhoPimpleMoving2412"}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS
export OMP_NUM_THREADS=1

times() {  # case -> "mid end"
    case $1 in vofMrf13) echo "0.01 0.02" ;; fluidMrfMoving13) echo "0.04 0.1" ;; vofMrfMoving13) echo "0.005 0.01" ;; rhoPimpleCnMoving2412) echo "0.04 0.1" ;; reacting*) echo "4e-05 8e-05" ;; fire*) echo "0.01 0.02" ;; *) echo "0.2 0.4" ;; esac
}
names() {
    case $1 in vofMrf13 | vofMrfMoving13) echo "U p_rgh alpha.water" ;; *) echo "U p T" ;; esac
}
tolerance() {
    case $1 in reacting*) echo "${VELA_REACTING_RESTART_TOL:-1e-4}" ;; fire*) echo 1e-6 ;; *) echo "$TOL" ;; esac
}
version() {
    case $1 in *2412) echo v2412 ;; *) echo 13 ;; esac
}

setUp() {  # case dir mid
    rm -rf "$2"; cp -r "$DATA/$1/case" "$2"
    sed -i -E "s/endTime( +)[0-9.e+-]+;/endTime $3;/" "$2/system/controlDict"
    grep -q "endTime $3;" "$2/system/controlDict" || { echo "cannot set endTime"; exit 1; }
}

preProcess() {  # runner dir
    (cd "$2" && $1 blockMesh > log.blockMesh 2>&1 &&
        { [ ! -f system/topoSetDict ] || $1 topoSet > log.topoSet 2>&1; } &&
        { [ ! -f system/createPatchDict ] || $1 createPatch -overwrite > log.createPatch 2>&1; } &&
        { [ ! -f system/setFieldsDict ] || $1 setFields > log.setFields 2>&1; })
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for c in $CASES; do
        v=$(version "$c")
        [ "$WM_PROJECT_VERSION" = "$v" ] || continue
        read -r mid end < <(times "$c")
        setUp "$c" "$WORK/ref-$c" "$mid"
        d="$WORK/ref-$c"
        if [ "$v" = 13 ]; then app=foamRun; else app=$(foamDictionary -entry application -value "$d/system/controlDict"); fi
        (preProcess "" "$d" && cd "$d" && $app > log.run1 2>&1 &&
            foamDictionary -entry endTime -set "$end" system/controlDict > /dev/null &&
            $app > log.run2 2>&1) || { tail -20 "$d"/log.*; echo "OpenFOAM failed: $c"; exit 1; }
        ref="$DATA/$c/reference"
        rm -rf "${ref:?}"; mkdir -p "$ref"
        for f in $(names "$c"); do gzip -9 -n -c "$d/$end/$f" > "$ref/$f.gz"; done
        echo "reference of $c written (OpenFOAM $WM_PROJECT_VERSION)"
    done
    exit 0
fi

command -v mpirun > /dev/null || { echo "SKIP: no mpirun"; exit 0; }
MPIRUN=${MPIRUN:-mpirun --oversubscribe}
[ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"

runVela() {  # dir end
    preProcess "$BUILD/vela" "$1" || { tail -n 20 "$1"/log.*; exit 1; }
    (cd "$1" &&
        "$BUILD/vela" decomposePar > log.decomposePar 2>&1 &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run1 2>&1 &&
        "$BUILD/vela" foamDictionary -entry endTime -set "$2" system/controlDict > /dev/null &&
        $MPIRUN -np 2 "$BUILD/vela" -parallel > log.run2 2>&1 &&
        "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
        { tail -n 20 "$1"/log.*; return 1; }
}

compare() {  # case dir
    local mid end r
    read -r mid end < <(times "$1")
    r="$WORK/reference-$1/$end"
    rm -rf "$WORK/reference-$1"; mkdir -p "$r"
    for f in $(names "$1"); do gunzip -c "$DATA/$1/reference/$f.gz" > "$r/$f"; done
    # shellcheck disable=SC2046
    python3 "$FIELDS" "$2/$end" "$r" "$(tolerance "$1")" $(names "$1")
}

fail=0
for c in $CASES; do
    read -r mid end < <(times "$c")
    setUp "$c" "$WORK/$c" "$mid"
    if runVela "$WORK/$c" "$end" && compare "$c" "$WORK/$c"; then
        echo "PASS $c: decomposed, restarted and reconstructed"
    else
        echo "FAIL $c: decomposed, restarted and reconstructed"; fail=1
    fi
done
if [[ " $CASES " == *" vofMrf13 "* ]]; then
    read -r mid end < <(times vofMrf13)
    setUp vofMrf13 "$WORK/control" "$mid"
    sed -i "s/omega 20 \[rpm\];/omega 20.01 [rpm];/" "$WORK/control/constant/MRFProperties"
    grep -q "omega 20.01" "$WORK/control/constant/MRFProperties" || { echo "cannot set omega"; exit 1; }
    runVela "$WORK/control" "$end"
    if compare vofMrf13 "$WORK/control" > "$WORK/control/compare.log" 2>&1; then
        cat "$WORK/control/compare.log"
        echo "must-fail control PASSED: the comparison cannot see omega"; fail=1
    else
        echo "PASS must-fail control (omega 20 -> 20.01 rpm)"
    fi
fi
[ "$fail" = 0 ] && echo "== compressible restart validation: PASS" ||
    { echo "== compressible restart validation: FAIL"; exit 1; }
