#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13 and 14 RAS models, mostly on decomposed cases,
# restarted from developed flows on a 2-D backward-facing step (1400 cells),
# split in two in x, against OpenFOAM's own 2-process results
# (data/foundationSplitTurbulence.tar.gz):
#  - sst: OpenFOAM 13, kOmegaSST with omegaWallFunction on a skewed mesh,
#    one steady iteration from iteration 400. The wall distance's
#    correction wave (fvPatchDistWave, two layers of exact distances to the
#    wall polygons) crosses the processor faces carrying the wall face's
#    points; VelaCFD's stopped there, so the cell beside the cut, one row
#    from the wall, kept its face-centre distance (29% off) and omega was
#    5e-4 off there (fixed with the non-conformal couples' processor faces,
#    865f5aa33).
#  - lrr: OpenFOAM 14, LRR with epsilonWallFunction, three steady
#    iterations from 400. epsilon's processor values stay those of its last
#    solve while the wall function sets the wall cells, and DepsilonEff's
#    processor values are computed from them; VelaCFD used the new wall
#    cells: nut 2e-3 off by iteration 2.
#  - v2f: OpenFOAM 13, v2f with v2/f wall functions, serial, three steady
#    iterations from 400. v2's floor v2Min is small, which in OpenFOAM 13/14
#    is the machine epsilon (2.2e-16); VelaCFD used ESI's 1e-15, so in the
#    recirculation corner where k sits at its floor v2 was raised and f was
#    2.4e-3 off by iteration 3.
#  - dds, ddsPar: OpenFOAM 13, LES DeardorffDiffStress (cubeRootVol) on the
#    skewed mesh, three backward steps from 0.03 s, serial and on 2
#    processors. The restart reads R_0 (VelaCFD started R's backward ddt
#    without it: R 6e-5 off), and OpenFOAM 13/14's LES deltas keep their
#    construction value small on the processor faces, so epsilon there is
#    Ce k^1.5/small and the stress diffusivity just nu (VelaCFD took the
#    neighbour's epsilon: R 4e-5 off). OpenFOAM's own serial and split runs
#    differ by 1.3e-4.
#  - shockSST: OpenFOAM 13 shockFluid at Mach 2 over a skewed 10 degree
#    ramp, kOmegaSST with eddyDiffusivity, serial, three steps from 8e-4 s.
#    eddyDiffusivity's heat flux is -fvc::laplacian(kappa + Cp alphat, T)
#    plus an implicit correction in e (alphaEff = kappa/Cv + alphat);
#    VelaCFD took fvm::laplacian(alphaEff, e), Cv in place of Cp in the
#    turbulent flux (T 2e-4 off by step 3). OpenFOAM 13 also writes phi.
#  - shockFar: the same ramp, laminar, Tadmor flux, janaf air, with a
#    supersonicFreestream top. OpenFOAM 13/14 update the U patches once,
#    when the momentum matrix is built, from the U and p at the start of the
#    step, and the solve keeps those coefficients; VelaCFD updated the far
#    field again from the new U (U 1e-4 off on the top patch at step 1).
#  - transonic: OpenFOAM 13 fluid, transonic PIMPLE with a non-orthogonal
#    corrector on the ramp, totalPressure/totalTemperature inlet,
#    waveTransmissive outlet, kOmegaSST, three steps from 3 ms.
#    OpenFOAM 13/14 build fvm::div(phid, p) (limitedLinear) once per
#    pressure corrector; VelaCFD rebuilt it in each non-orthogonal pass
#    (phi 1e-8 off at step 1).
#  - central2412, transonic2412: the shockSST and transonic fields run with
#    v2412's rhoCentralFoam and rhoPimpleFoam. v1912 to v2606 rhoCentralFoam
#    never read rho (thermo.rho() of the read p and T); VelaCFD read the
#    file (p 3e-7 off at step 1 from OpenFOAM 13 fields). rhoPimpleFoam
#    builds fvm::div(phid, p) once per corrector, as OpenFOAM 13 (phi 1e-8).
# Must-fail control: the sst case run serial (OpenFOAM's own serial run is
# 1.7e-5 from its split one).
# Skipped when mpirun is missing.
#
# Usage: tests/models/foundation_split_turbulence_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_split_turbulence_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_split_turbulence_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)/splitTurbulence
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=${VELA_SPLIT_TURBULENCE_TOL:-1e-9}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v mpirun > /dev/null || { echo "== foundation split turbulence validation: SKIPPED (no mpirun)"; exit 0; }
rm -rf "${WORK:?}"
mkdir -p "$WORK/data"
tar -xzf "$HERE/data/foundationSplitTurbulence.tar.gz" -C "$WORK/data"
DATA=$WORK/data/foundationSplitTurbulence

run() {  # name source np
    local c=$WORK/$1
    rm -rf "${c:?}"
    cp -r "$DATA/$2/case" "$c"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$c/log.blockMesh"; exit 1; }
    if [ "$3" -gt 1 ]; then
        (cd "$c" && "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { tail -n 20 "$c/log.decomposePar"; exit 1; }
        (cd "$c" && mpirun --allow-run-as-root --oversubscribe -np "$3" "$BUILD/vela" -parallel > log.vela 2>&1 < /dev/null) ||
            { tail -n 20 "$c/log.vela"; echo "FAIL: $1: VelaCFD did not run"; exit 1; }
        (cd "$c" && "$BUILD/vela" reconstructPar -latestTime > log.reconstructPar 2>&1) ||
            { tail -n 20 "$c/log.reconstructPar"; exit 1; }
    else
        (cd "$c" && "$BUILD/vela" > log.vela 2>&1 < /dev/null) ||
            { tail -n 20 "$c/log.vela"; echo "FAIL: $1: VelaCFD did not run"; exit 1; }
    fi
}

fail=0
check() {  # name source time fields... (REF: the reference directory, default ref)
    local n=$1 s=$2 t=$3
    shift 3
    if python3 "$FIELDS" "$WORK/$n/$t" "$DATA/$s/${REF:-ref}" "$TOL" "$@"; then
        echo "PASS: $n ($s)"
    else
        echo "FAIL: $n ($s)"; fail=1
    fi
}

run sst of13/sst 2
check sst of13/sst 401 omega k nut U p
run lrr of14/lrr 2
check lrr of14/lrr 403 nut epsilon R k U p
run v2f of13/v2f 1
check v2f of13/v2f 403 f v2 nut k epsilon U p
run dds of13/dds 1
check dds of13/dds 0.03006 R nut U p
run ddsPar of13/dds 2
REF=refPar check ddsPar of13/dds 0.03006 R nut U p
run shockSST of13/shockSST 1
check shockSST of13/shockSST 0.0008012 U p T k omega nut alphat phi
run shockFar of13/shockFar 1
check shockFar of13/shockFar 0.0008012 U p T phi
run transonic of13/transonic 1
check transonic of13/transonic 0.003003 U p T phi nut

# v2412 forms of two of the OpenFOAM 13 cases above (the same developed
# fields): rhoCentralFoam and transonic rhoPimpleFoam.
to2412() {  # dir application
    local c=$1
    sed -i "s/^solver [a-zA-Z]*;/application $2;/" "$c/system/controlDict"
    mv "$c/constant/physicalProperties" "$c/constant/thermophysicalProperties"
    sed -i 's/object physicalProperties/object thermophysicalProperties/' "$c/constant/thermophysicalProperties"
    mv "$c/constant/momentumTransport" "$c/constant/turbulenceProperties"
    sed -i 's/object momentumTransport/object turbulenceProperties/' "$c/constant/turbulenceProperties"
    rm -f "$c/constant/thermophysicalTransport"
    sed -i 's/divSchemes { default none;/divSchemes { default none; div(tauMC) Gauss linear;/' "$c/system/fvSchemes"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1) || { tail -n 20 "$c/log.blockMesh"; exit 1; }
    (cd "$c" && VELA_OPENFOAM_DIALECT=v2412 "$BUILD/vela" > log.vela 2>&1 < /dev/null) ||
        { tail -n 20 "$c/log.vela"; echo "FAIL: $c: VelaCFD did not run"; exit 1; }
}
rm -rf "${WORK:?}/central2412" "${WORK:?}/transonic2412"
cp -r "$DATA/of13/shockSST/case" "$WORK/central2412"
to2412 "$WORK/central2412" rhoCentralFoam
REF=../../v2412/central check central2412 of13/shockSST 0.0008004 U p T rho
cp -r "$DATA/of13/transonic/case" "$WORK/transonic2412"
to2412 "$WORK/transonic2412" rhoPimpleFoam
REF=../../v2412/transonic check transonic2412 of13/transonic 0.003003 U p T phi nut

run control of13/sst 1
if python3 "$FIELDS" "$WORK/control/401" "$DATA/of13/sst/ref" "$TOL" omega k nut > "$WORK/control/compare.log" 2>&1; then
    cat "$WORK/control/compare.log"
    echo "FAIL: control (serial run) matched the 2-process results"; fail=1
else
    echo "PASS: control (serial run) differs"
fi

[ "$fail" = 0 ] || { echo "== foundation split turbulence validation: FAIL"; exit 1; }
echo "== foundation split turbulence validation: PASS"
