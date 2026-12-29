#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the surface film region under OpenFOAM v2412's rules:
# v2412's rivuletPanel tutorial (reactingParcelFoam, kinematicSingleLayer
# film, primary region not solved) on a 36 x 48 panel mesh, 0 -> 0.02 s.
# The case files carry v2412's banner, so Vela applies v2412's forms:
#   - the contact angle force's `normal` distribution with v2412's keys
#     (mu, sigma) and v2412's sampling (truncated through the normal
#     cumulative distribution);
#   - the filmFlux function object (the film's flux per unit film height,
#     result myPhi, written in the film region), and surfaceFieldValue and
#     fieldExtents in the film region (postProcessing/wallFilmRegion/);
#   - (drip) the same panel tilted so that the film hangs from it
#     (g = (0 -9.81 -5)) with drippingInjection, whose parcel sizes follow
#     v2412's RosinRammler form (lambda, sampled by its own formula).
# OpenFOAM v1912, which CI installs, has none of these, so the results are
# compared with what OpenFOAM v2412 computed for the same case, stored in
# tests/film/data/filmV2412/ref (17 digits). The mesh is v2412's (blockMesh,
# topoSet, extrudeToRegionMesh), stored with the case.
#
# Decomposed (2 processors, simple 2 1 1, the cut across the rivulet): the
# film fields and myPhi against OpenFOAM v2412's own 2-processor run
# (tests/film/data/filmV2412/refpar; v2412's contact angle samples are drawn
# per processor, so its serial and decomposed runs differ), within 1e-6.
#
# Every film field (Uf, deltaf, phi, alpha, the contact force, myPhi) must
# agree within 1e-6 of its largest reference value at 0.02 s (they agree to
# ~1e-8: round-off at the contact line), the function objects' tables
# within 1e-6, and the dripped mass of every step within 1e-6.
# Must-fail controls: sigma 101 instead of 100 in the contact angle
# distribution (contact force 4e-5 off), the v1912 banner (v1912's normal
# keys: expectation/variance are required, so the run stops), and lambda
# 7.6e-4 instead of 7.5e-4 in drip (film 50% off). Determinism: a second
# run writes identical bytes.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored serial
# reference (refpar: the same base case decomposed as above, run with
# mpirun -np 2 reactingParcelFoam -parallel and reconstructed).
#
# Usage: tests/film/film_v2412_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "film_v2412_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: film_v2412_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/filmV2412"
FIELDS="$HERE/../solvers/compare_fields.py"
TOL=1e-6
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"
FILM_FIELDS="Uf deltaf phi alpha contactAngle:contactForce myPhi"

# fresh dir variant: a copy of the stored case (variant drip: tilted, dripping)
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
    if [ "$2" = drip ]; then
        sed -i 's/value           (0 -9.81 0);/value           (0 -9.81 -5);/' "$1/constant/g"
        python3 - "$1/constant/surfaceFilmProperties" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
old = "    injectionModels ();\n"
assert old in s
s = s.replace(old, """    injectionModels (drippingInjection);

    drippingInjectionCoeffs
    {
        cloud        reactingCloud1;
        deltaStable  0;

        particlesPerParcel 100.0;

        parcelDistribution
        {
            type         RosinRammler;
            RosinRammlerDistribution
            {
                minValue        5e-04;
                maxValue        0.0012;
                lambda          7.5e-04;
                n               3;
            }
        }
    }
""")
open(p, "w").write(s)
PY
    fi
}

runVela() {
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela"; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    for v in base drip; do
        c="$WORK/reference-$v"
        fresh "$c" $v
        (cd "$c" && reactingParcelFoam > log.run 2>&1)
        rm -rf "${DATA:?}/ref/$v"
        mkdir -p "$DATA/ref/$v"
        for f in $FILM_FIELDS; do gzip -9c "$c/0.02/wallFilmRegion/$f" > "$DATA/ref/$v/${f#*:}.gz"; done
        if [ $v = base ]; then
            for n in fieldExtents filmPatchFluxIn filmPatchFluxOut; do
                cp "$c"/postProcessing/wallFilmRegion/$n/0/*.dat "$DATA/ref/$v/$n.dat"
            done
        else
            grep "injected mass" "$c/log.run" | awk '{print $4}' > "$DATA/ref/$v/injectedMass"
        fi
    done
    echo "reference written to $DATA/ref"
    exit 0
fi

for v in base drip; do
    rm -rf "${WORK:?}/ref-$v"
    mkdir -p "$WORK/ref-$v"
    for f in $FILM_FIELDS; do gunzip -c "$DATA/ref/$v/${f#*:}.gz" > "$WORK/ref-$v/$f"; done
done

# compareTable reference vela: numeric columns of two tables, rows in order
compareTable() {
    python3 - "$1" "$2" "$TOL" <<'PY'
import sys
read = lambda p: [[float(x.strip("()")) for x in l.split()] for l in open(p) if l.strip() and not l.startswith("#")]
a, b, tol = read(sys.argv[1]), read(sys.argv[2]), float(sys.argv[3])
if len(a) != len(b) or not a:
    print(f"  {sys.argv[2]}: {len(b)} rows, reference {len(a)}  FAILED")
    sys.exit(1)
scale = max(abs(x) for r in a for x in r[1:]) or 1.0
d = max(abs(x - y) for r, q in zip(a, b) for x, y in zip(r, q))
bad = d > tol * scale or any(len(r) != len(q) for r, q in zip(a, b))
print(f"  {sys.argv[2].split('/')[-1]}: {len(a)} rows, max |diff| = {d:.3e} (scale {scale:.3e}){'  FAILED' if bad else ''}")
sys.exit(1 if bad else 0)
PY
}

compare() {  # case-dir variant
    local ok=0 c=$1 v=$2 t
    # shellcheck disable=SC2086
    python3 "$FIELDS" "$c/0.02/wallFilmRegion" "$WORK/ref-$v" "$TOL" $FILM_FIELDS || ok=1
    if [ "$v" = base ]; then
        compareTable "$DATA/ref/base/fieldExtents.dat" "$c/postProcessing/wallFilmRegion/fieldExtents/0/fieldExtents.dat" || ok=1
        for n in filmPatchFluxIn filmPatchFluxOut; do
            compareTable "$DATA/ref/base/$n.dat" "$c/postProcessing/wallFilmRegion/$n/0/surfaceFieldValue.dat" || ok=1
        done
    else
        t="$c/injectedMass"
        grep "injected mass" "$c/log.vela" | awk '{print NR, $4}' > "$t"
        compareTable <(awk '{print NR, $1}' "$DATA/ref/drip/injectedMass") "$t" || ok=1
    fi
    return $ok
}

fail=0
for v in base drip; do
    echo "== v2412 rivuletPanel ($v), 0 -> 0.02 s, against stored OpenFOAM v2412 results"
    c="$WORK/run-$v"
    fresh "$c" $v
    runVela "$c"
    compare "$c" $v || { echo "FAILED"; fail=1; }
done

if ! command -v mpirun > /dev/null; then
    echo "== decomposed: SKIPPED (mpirun not found)"
else
    echo "== v2412 rivuletPanel (base) on 2 processors, against OpenFOAM v2412's 2-processor run"
    if [ -z "${MPIRUN:-}" ]; then
        MPIRUN="mpirun --oversubscribe"
        [ "$(id -u)" = 0 ] && MPIRUN="$MPIRUN --allow-run-as-root"
    fi
    c="$WORK/run-par"
    fresh "$c" base
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n' \
        > "$c/system/decomposeParDict"
    cp "$c/system/decomposeParDict" "$c/system/wallFilmRegion/"
    rm -rf "${WORK:?}/refpar"
    mkdir -p "$WORK/refpar"
    for f in $FILM_FIELDS; do gunzip -c "$DATA/refpar/base/${f#*:}.gz" > "$WORK/refpar/$f"; done
    # shellcheck disable=SC2086 # MPIRUN holds its options
    if (cd "$c" && "$VELA" decomposePar > log.decomposePar 2>&1 &&
        "$VELA" decomposePar -region wallFilmRegion > log.decomposeParFilm 2>&1 &&
        OMP_NUM_THREADS=1 $MPIRUN -np 2 "$VELA" -parallel -strict > log.vela 2>&1 < /dev/null &&
        "$VELA" reconstructPar > log.reconstructPar 2>&1 &&
        "$VELA" reconstructPar -region wallFilmRegion > log.reconstructParFilm 2>&1); then
        # shellcheck disable=SC2086
        python3 "$FIELDS" "$c/0.02/wallFilmRegion" "$WORK/refpar" "$TOL" $FILM_FIELDS || { echo "FAILED"; fail=1; }
    else
        tail -20 "$c"/log.* 2>/dev/null
        echo "decomposed run FAILED"
        fail=1
    fi
fi

echo "== determinism"
d="$WORK/rerun"
fresh "$d" base
runVela "$d"
same=1
for f in Uf deltaf contactAngle:contactForce myPhi; do cmp -s "$WORK/run-base/0.02/wallFilmRegion/$f" "$d/0.02/wallFilmRegion/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label variant file sed-expression [stops]: must fail the comparison
# (or, with "stops", must stop the run)
control() {
    local label=$1 v=$2 file=$3 expr=$4 ctl="$WORK/control"
    fresh "$ctl" "$v"
    cp "$ctl/$file" "$ctl/$file.before"
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$ctl/$file.before"; then
        echo "must-fail control ($label): the edit changed nothing"
        fail=1
        return
    fi
    if [ "${5:-}" = stops ]; then
        if (cd "$ctl" && "$VELA" -strict > log.vela 2>&1); then
            echo "must-fail control ($label) PASSED: the run did not stop"
            fail=1
        else
            echo "  must-fail control ($label): stops as required ($(grep -m1 -o "expectation[^)]*" "$ctl/log.vela" || true))"
        fi
        return
    fi
    runVela "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compare "$ctl" "$v" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "contact angle sigma 101" base constant/surfaceFilmProperties 's/sigma           100;/sigma           101;/'
control "v1912 banner" base system/controlDict 's/Version:  v2412/Version:  v1912/' stops
control "RosinRammler lambda 7.6e-4" drip constant/surfaceFilmProperties 's/lambda          7.5e-04;/lambda          7.6e-04;/'

if [ $fail = 0 ]; then
    echo "== v2412 film validation: PASS"
else
    echo "== v2412 film validation: FAIL"
    exit 1
fi
