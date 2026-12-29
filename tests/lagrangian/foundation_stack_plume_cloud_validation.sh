#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM 13's coupled parcel cloud (the Lagrangian
# library's parcelCloud fvModel, `#includeModel parcelCloud(name=cloud)`)
# against stored OpenFOAM 13 results, on the stackPlume flow of the
# foundationStackPlumeFlow gate: parcels of 1240 kg/m^3 injected on the
# stack inlet at 4 kg/s, 1000 times the tutorial's, so that the cloud's
# momentum source shows in the flow (patchInjection, flowRateNumber with a mass flow rate and
# uniformSize volume, distributionDiameter normal, carrier velocity),
# gravity, SchillerNaumann drag (Sp(D,U) implicit, Sp(D,Uc) explicit),
# turbulentDispersion, escape and stick (patch group `wall`) velocity
# conditions, cellPoint interpolation and accumulation of the carrier's
# momentum source. OpenFOAM 13 facts checked: the cloud moves at the first
# PIMPLE iteration, before rhoEqn; parcel::solve clears the carrier
# equations before cloud::solve, which returns at once in the later
# iterations (outerCorrectors off), so with nOuterCorrectors 2 only the
# first iteration sees the cloud's momentum source.
# Two runs of 10 steps of 0.05 s: nOuterCorrectors 1 with all fields, and the tutorial's nOuterCorrectors 2 (U and
# the particles). Tolerance 1e-9 (T relative to its rise above 298 K); the
# particles' cell, face and tet labels must be equal.
# Must-fail control: mass flow rate 4 -> 4.4 kg/s.
#
# Decomposed (2 processors, 1 step): decomposePar's processor files (the
# empty cloud with its processor patches and sources as the models write
# them, wall functions with the cells' values, freestreamPressure's
# supersonic) must equal OpenFOAM 13's; the decomposed run (particles
# crossing processor patches, injection split by the processors' patch
# areas, accumulation summed across processors) must agree with OpenFOAM
# 13's decomposed run to the tolerance per processor; reconstructPar of
# OpenFOAM 13's processor run (the processors' particles in turn, face
# triangles turned with the face, sources rewritten, precision 10) must give
# OpenFOAM 13's files. Must-fail control: processors 0 and 1's clouds
# swapped before reconstructPar.
#
# MAKE_REFERENCE=1 with OpenFOAM 13 sourced rewrites the stored reference.
#
# Usage: tests/lagrangian/foundation_stack_plume_cloud_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation_stack_plume_cloud_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation_stack_plume_cloud_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundationStackPlumeCloud"
CMP="$HERE/../solvers/compare_fields.py"
CMPL="$HERE/compare_lagrangian13.py"
TOL=${VELA_STACK_PLUME_CLOUD_TOL:-1e-9}
END=0.5
NAMES="U p_rgh p T@298 k epsilon nut alphat"
CLOUD="cell face faceTri coordinates U d number rho Uturb tTurb fractionTurb"
# The files as written (boundary conditions, sources with the generators'
# states, the models' state dictionaries), values aside.
LAYOUT="U d number rho Uturb tTurb fractionTurb"
# (turbulentDispersionState's generator state follows the particles' eddy
# draws, which OpenFOAM 13 builds on other machines take differently: not
# stored.)
STATES="uniform/inletState uniform/gravityState uniform/dragState"
CMPF="$HERE/compare_lagrangian13_files.py"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
unset VELA_V1912_FORMS

PEND=0.05
if [ -z "${MPIRUN:-}" ]; then
    MPIRUN="mpirun --oversubscribe"
    [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
fi
# A deterministic tarball of directories (run from the case).
packDirs() {  # tarball dir...
    local out=$1
    shift
    mkdir -p "$(dirname "$out")"
    tar --sort=name --mtime=@0 --owner=0 --group=0 --numeric-owner -cf - "$@" | gzip -9n > "$out"
}
# Every file under <ref> equal to the one under <test>, the header banner
# aside (the text from the FoamFile dictionary on).
sameFiles() {  # ref test
    python3 - "$1" "$2" << 'EOF'
import os, sys
ref, test = sys.argv[1], sys.argv[2]
def body(p):
    with open(p, errors="replace") as f:
        s = f.read()
    i = s.find("FoamFile")
    return s[i:] if i >= 0 else s
bad = 0
for root, _, files in os.walk(ref):
    for n in sorted(files):
        r = os.path.join(root, n)
        t = os.path.join(test, os.path.relpath(r, ref))
        if not os.path.exists(t):
            print("  missing", os.path.relpath(r, ref)); bad += 1
        elif body(r) != body(t):
            print("  differs", os.path.relpath(r, ref)); bad += 1
print("  %s: %d files compared, %d differ" % (os.path.basename(test.rstrip("/")) or test, sum(len(f) for _, _, f in os.walk(ref)), bad))
sys.exit(1 if bad else 0)
EOF
}
# The case for the decomposed checks: 1 step, 2 processors, written then.
par() {  # dir
    fresh "$1" 1
    sed -i "s/^endTime .*/endTime         $PEND;/; s/^writeInterval .*/writeInterval   1;/" "$1/system/controlDict"
    grep -q "^endTime         $PEND;" "$1/system/controlDict"
    cat > "$1/system/decomposeParDict" << 'EOF'
FoamFile
{
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}

numberOfSubdomains 2;

method          simple;

simpleCoeffs
{
    n           (2 1 1);
}
EOF
}

fresh() {  # dir nOuterCorrectors
    rm -rf "${1:?}"
    cp -r "$REF/case" "$1"
    sed -i "s/nOuterCorrectors 2;/nOuterCorrectors $2;/" "$1/system/fvSolution"
    grep -q "nOuterCorrectors $2;" "$1/system/fvSolution"
}

if [ "${MAKE_REFERENCE:-0}" = 1 ]; then
    for n in 1 2; do
        fresh "$WORK/of$n" "$n"
        (cd "$WORK/of$n" && blockMesh > log.blockMesh 2>&1 && foamRun > log.foamRun 2>&1)
        mkdir -p "$REF/reference/n$n/cloud"
        fields="U"
        [ "$n" = 1 ] && fields="U p_rgh p T k epsilon nut alphat"
        for f in $fields; do
            gzip -9nc "$WORK/of$n/$END/$f" > "$REF/reference/n$n/$f.gz"
        done
        for f in $CLOUD; do
            gzip -9nc "$WORK/of$n/$END/Lagrangian/cloud/$f" > "$REF/reference/n$n/cloud/$f.gz"
        done
        if [ "$n" = 1 ]; then
            mkdir -p "$REF/reference/n$n/cloud/uniform"
            for f in $STATES; do
                gzip -9nc "$WORK/of$n/$END/Lagrangian/cloud/$f" > "$REF/reference/n$n/cloud/$f.gz"
            done
        fi
    done
    par "$WORK/ofp"
    (cd "$WORK/ofp" && blockMesh > log.blockMesh 2>&1 && decomposePar > log.decomposePar 2>&1 &&
        packDirs "$REF/reference/par/decomposed.tgz" processor0/0 processor1/0 \
            processor0/constant processor1/constant &&
        $MPIRUN -np 2 foamRun -parallel > log.foamRun 2>&1 &&
        packDirs "$REF/reference/par/run.tgz" processor0/$PEND processor1/$PEND &&
        reconstructPar > log.reconstructPar 2>&1 &&
        packDirs "$REF/reference/par/reconstructed.tgz" $PEND)
    echo "reference rewritten in $REF/reference"
    exit 0
fi

for n in 1 2; do
    mkdir -p "$WORK/reference/n$n"
    for f in "$REF/reference/n$n"/*.gz; do
        gunzip -c "$f" > "$WORK/reference/n$n/$(basename "$f" .gz)"
    done
done

run() {  # dir
    (cd "$1" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

fresh "$WORK/vela1" 1
run "$WORK/vela1"
echo "== nOuterCorrectors 1: flow at $END s"
python3 "$CMP" "$WORK/vela1/$END" "$WORK/reference/n1" "$TOL" $NAMES
echo "== nOuterCorrectors 1: particles"
python3 "$CMPL" "$REF/reference/n1/cloud" "$WORK/vela1/$END/Lagrangian/cloud" "$TOL" $CLOUD
echo "== nOuterCorrectors 1: the cloud files as OpenFOAM 13 writes them"
# shellcheck disable=SC2086
python3 "$CMPF" "$REF/reference/n1/cloud" "$WORK/vela1/$END/Lagrangian/cloud" $LAYOUT $STATES

fresh "$WORK/vela2" 2
run "$WORK/vela2"
echo "== nOuterCorrectors 2: U at $END s"
python3 "$CMP" "$WORK/vela2/$END" "$WORK/reference/n2" "$TOL" U
echo "== nOuterCorrectors 2: particles"
python3 "$CMPL" "$REF/reference/n2/cloud" "$WORK/vela2/$END/Lagrangian/cloud" "$TOL" $CLOUD

echo "== must-fail control: mass flow rate 4 -> 4.4 kg/s"
fresh "$WORK/control" 1
sed -i 's/massFlowRate    4 \[kg\/s\];/massFlowRate    4.4 [kg\/s];/' "$WORK/control/0/Lagrangian/cloud/number"
grep -q 'massFlowRate    4.4 \[kg/s\];' "$WORK/control/0/Lagrangian/cloud/number"
run "$WORK/control"
if python3 "$CMP" "$WORK/control/$END" "$WORK/reference/n1" "$TOL" U k epsilon; then
    echo "control passed: the comparison does not see the cloud"
    exit 1
fi
# shellcheck disable=SC2086
if python3 "$CMPF" "$REF/reference/n1/cloud" "$WORK/control/$END/Lagrangian/cloud" number > /dev/null; then
    echo "control passed: the file comparison does not see the number source"
    exit 1
fi
echo "== decomposed: decomposePar's processor files"
mkdir -p "$WORK/parref/decomposed" "$WORK/parref/run" "$WORK/parref/reconstructed"
tar -xzf "$REF/reference/par/decomposed.tgz" -C "$WORK/parref/decomposed"
tar -xzf "$REF/reference/par/run.tgz" -C "$WORK/parref/run"
tar -xzf "$REF/reference/par/reconstructed.tgz" -C "$WORK/parref/reconstructed"
par "$WORK/vp"
(cd "$WORK/vp" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
    "$BUILD/vela" decomposePar > log.decomposePar 2>&1) || { tail -20 "$WORK/vp/log.decomposePar"; exit 1; }
for p in 0 1; do
    sameFiles "$WORK/parref/decomposed/processor$p/0" "$WORK/vp/processor$p/0"
done
echo "== decomposed: the run, processor by processor, at $PEND s"
(cd "$WORK/vp" && $MPIRUN -np 2 "$BUILD/vela" -parallel -strict > log.vela 2>&1) || { tail -20 "$WORK/vp/log.vela"; exit 1; }
for p in 0 1; do
    python3 "$CMP" "$WORK/vp/processor$p/$PEND" "$WORK/parref/run/processor$p/$PEND" "$TOL" $NAMES
    python3 "$CMPL" "$WORK/parref/run/processor$p/$PEND/Lagrangian/cloud" \
        "$WORK/vp/processor$p/$PEND/Lagrangian/cloud" "$TOL" $CLOUD
done
echo "== decomposed: reconstructPar of OpenFOAM 13's processor run"
recon() {  # dir
    rm -rf "${1:?}"
    mkdir -p "$1"
    cp -r "$WORK/vp/system" "$WORK/vp/constant" "$1/"
    for p in 0 1; do
        mkdir -p "$1/processor$p"
        cp -r "$WORK/parref/decomposed/processor$p/constant" "$WORK/parref/run/processor$p/$PEND" "$1/processor$p/"
    done
}
recon "$WORK/vr"
(cd "$WORK/vr" && "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) ||
    { tail -20 "$WORK/vr/log.reconstructPar"; exit 1; }
sameFiles "$WORK/parref/reconstructed/$PEND" "$WORK/vr/$PEND"

echo "== must-fail control: processors 0 and 1's clouds swapped before reconstructPar"
recon "$WORK/vrc"
mv "$WORK/vrc/processor0/$PEND/Lagrangian/cloud" "$WORK/vrc/c0"
mv "$WORK/vrc/processor1/$PEND/Lagrangian/cloud" "$WORK/vrc/processor0/$PEND/Lagrangian/cloud"
mv "$WORK/vrc/c0" "$WORK/vrc/processor1/$PEND/Lagrangian/cloud"
if (cd "$WORK/vrc" && "$BUILD/vela" reconstructPar > log.reconstructPar 2>&1) &&
    sameFiles "$WORK/parref/reconstructed/$PEND/Lagrangian" "$WORK/vrc/$PEND/Lagrangian" > /dev/null; then
    echo "control passed: the reconstruct comparison does not see the particles' processors"
    exit 1
fi
echo "foundation_stack_plume_cloud_validation.sh: OK"
