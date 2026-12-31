#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's and v2606's viewFactorsGen and
# viewFactor radiation with a two-band solar load, on a coarser copy of the
# externalSolarLoad tutorial (chtMultiRegionFoam: an air region with
# viewFactor radiation, sun tracking, the fair-weather load and reflected
# rays, above a floor and around a hollow solid).
#
# What it checks against stored OpenFOAM results:
# - Vela's viewFactorsGen, run without faceAgglomerate as the v2412 and
#   v2606 tutorials do, writes F, globalFaceFaces and mapDist with the same
#   bytes as OpenFOAM's (from the FoamFile header on). v2606's mapDist has a
#   different layout from v2412's.
# - The radiation solve. v2412 solves each band on its own and sums the
#   bands' fluxes, with the self view factor left out (v1912 carried the
#   flux from band to band); v2606 also subtracts the direct sunlight
#   (qprimaryRad) where v2412 adds it. The walls' qr, after 2 time steps,
#   must agree within 1e-9 of its largest magnitude, the air's T within
#   1e-8 of its change from 300 K, its flow within 1e-6 and the solids' T
#   within 1e-8. Both OpenFOAM versions run the same case; only the banner
#   differs.
#
# The case (data/v2412SolarViewFactor/case) is the tutorial on a (16 16 15)
# graded block mesh (the zones' cell centres stay off the topoSet boxes'
# edges), 2 steps of 1 s, tight linear solvers, no time-step adjustment.
# Stored: the view factor files of each version (vf24, vf26) and the fields
# at t = 2 (ref24, ref26), 17 digits.
# - A restart (v2606): from OpenFOAM's own t = 2 (stored, mid26.tar.gz)
#   one more step, against OpenFOAM's restart from the same state (rst26).
#   The coupled walls have thermalInertia: OpenFOAM creates T's old time
#   lazily, so the first restarted step's first update takes the previous
#   wall temperature from the file's wall values (not from the walls as
#   evaluated at start-up), and the next update takes the walls it produced.
#   Same tolerances as above, but the solid's T within 1e-5 of its change
#   from 300 K (the step moves it 4e-8 K, near one ulp of 300 K).
# Must-fail controls: the v2412 run against v2606's results (the direct
# sunlight's sign), the floor's band-2 absorptivity and emissivity 0.69
# instead of 0.7, viewFactorsGen with GaussQuadTol 0.1 instead of 0.01, and
# the restart with the air's wall values in the t = 2 file shifted by
# 1e-3 K (the previous wall temperature of the first restarted step).
# Determinism: a second run writes identical bytes.
#
# MAKE_REFERENCE=24 (or 26) with OpenFOAM v2412 (or v2606) sourced rewrites
# that version's stored files.
#
# Usage: tests/heatTransfer/v2412_solar_view_factor_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_solar_view_factor_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_solar_view_factor_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412SolarViewFactor"
FIELDS="$HERE/../solvers/compare_fields.py"
PATCHES="$HERE/../solvers/compare_patches.py"
END=2
RSTEND=3
VFFILES="F globalFaceFaces mapDist"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir version: a copy of the stored case with that version's banner
fresh() {
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
    if [ "$2" = 26 ]; then
        grep -rl "Version:  v2412" "$1" | xargs sed -i 's/Version:  v2412/Version:  v2606/'
    fi
}

# prep dir tool...: the tutorial's Allrun.pre and Allrun's viewFactorsGen
prep() {
    local d=$1 r
    shift
    (
        cd "$d"
        "$@" blockMesh > log.blockMesh 2>&1
        "$@" topoSet > log.topoSet 2>&1
        "$@" splitMeshRegions -cellZones -overwrite > log.splitMeshRegions 2>&1
        rm -rf 0/domain3 constant/domain3 system/domain3 0
        cp -r 0.orig 0
        for r in air floor solid; do
            "$@" changeDictionary -region "$r" -subDict dictionaryReplacement > "log.changeDictionary.$r" 2>&1
        done
        "$@" viewFactorsGen -region air > log.viewFactorsGen.air 2>&1
    )
}

# body file: the file from its FoamFile header on (the banner names the version)
body() { sed -n '/^FoamFile/,$p' "$1"; }

if [ -n "${MAKE_REFERENCE:-}" ]; then
    v=$MAKE_REFERENCE
    c="$WORK/reference$v"
    fresh "$c" "$v"
    prep "$c" env
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    rm -rf "${DATA:?}/vf$v" "${DATA:?}/ref$v"
    mkdir -p "$DATA/vf$v" "$DATA/ref$v/air" "$DATA/ref$v/floor" "$DATA/ref$v/solid"
    for f in $VFFILES; do body "$c/constant/air/$f" | gzip -9 > "$DATA/vf$v/$f.gz"; done
    for f in T U p_rgh qr; do gzip -9c "$c/$END/air/$f" > "$DATA/ref$v/air/$f.gz"; done
    for r in floor solid; do gzip -9c "$c/$END/$r/T" > "$DATA/ref$v/$r/T.gz"; done
    if [ "$v" = 26 ]; then
        # OpenFOAM's restart from its own t = 2, one more step
        rm -rf "${DATA:?}/rst$v"
        mkdir -p "$DATA/rst$v/air" "$DATA/rst$v/floor" "$DATA/rst$v/solid"
        tar -C "$c" --exclude=functionObjects -czf "$DATA/mid$v.tar.gz" "$END"
        rs="$WORK/restart$v"
        rm -rf "$rs"
        cp -r "$c" "$rs"
        rm -rf "$rs/$RSTEND"
        sed -i "s/^startFrom .*/startFrom       latestTime;/; s/^endTime .*/endTime         $RSTEND;/" "$rs/system/controlDict"
        (cd "$rs" && chtMultiRegionFoam > log.run 2>&1)
        for f in T U p_rgh qr; do gzip -9c "$rs/$RSTEND/air/$f" > "$DATA/rst$v/air/$f.gz"; done
        for r in floor solid; do gzip -9c "$rs/$RSTEND/$r/T" > "$DATA/rst$v/$r/T.gz"; done
    fi
    echo "view factors and reference of v$v written to $DATA"
    exit 0
fi

for v in 24 26; do
    ref="$WORK/ref$v"
    rm -rf "$ref"
    mkdir -p "$ref/air" "$ref/floor" "$ref/solid"
    for f in T U p_rgh qr; do gunzip -c "$DATA/ref$v/air/$f.gz" > "$ref/air/$f"; done
    for r in floor solid; do gunzip -c "$DATA/ref$v/$r/T.gz" > "$ref/$r/T"; done
done

ref="$WORK/rst26"
rm -rf "$ref"
mkdir -p "$ref/air" "$ref/floor" "$ref/solid"
for f in T U p_rgh qr; do gunzip -c "$DATA/rst26/air/$f.gz" > "$ref/air/$f"; done
for r in floor solid; do gunzip -c "$DATA/rst26/$r/T.gz" > "$ref/$r/T"; done

# viewFactors dir version: Vela's view factor files against the stored ones
viewFactors() {
    local ok=0 f
    for f in $VFFILES; do
        if cmp -s <(body "$1/constant/air/$f") <(gunzip -c "$DATA/vf$2/$f.gz"); then
            echo "  viewFactorsGen $f: identical to v$2"
        else
            echo "  viewFactorsGen $f differs from v$2"
            ok=1
        fi
    done
    return $ok
}

compare() {  # case-dir version|rst26 [time]
    local ok=0 r ref="$WORK/ref$2" t=${3:-$END}
    local tsolid=1e-8
    # (the restarted step moves the solid only 4e-8 K from 300 K: one ulp
    # of 300 is 1.5e-6 of that)
    [ "$2" = rst26 ] && ref="$WORK/rst26" && tsolid=1e-5
    python3 "$FIELDS" "$1/$t/air" "$ref/air" 1e-8 T@300 || ok=1
    python3 "$FIELDS" "$1/$t/air" "$ref/air" 1e-6 U p_rgh@100000 || ok=1
    python3 "$PATCHES" "$1/$t/air" "$ref/air" 1e-9 qr || ok=1
    # The floor moves only ~1e-8 K from 300 K in the coarse external-load
    # case: a difference of a few ulps of 300 K (6e-14 each) always passes.
    python3 "$FIELDS" --abs 3e-13 "$1/$t/floor" "$ref/floor" 1e-8 T@300 || ok=1
    python3 "$FIELDS" "$1/$t/solid" "$ref/solid" "$tsolid" T@300 || ok=1
    return $ok
}

# restartCase dir: the v2606 case with OpenFOAM's t = 2 state, to run one step
restartCase() {
    fresh "$1" 26
    prep "$1" "$VELA" || { echo "preparing failed in $1"; return 1; }
    tar -C "$1" -xzf "$DATA/mid26.tar.gz"
    sed -i "s/^startFrom .*/startFrom       latestTime;/; s/^endTime .*/endTime         $RSTEND;/" \
        "$1/system/controlDict"
}
solve() { (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }; }

# run dir version: prep with Vela and solve
run() {
    fresh "$1" "$2"
    prep "$1" "$VELA" || { echo "preparing failed in $1"; return 1; }
    solve "$1"
}

fail=0
for v in 24 26; do
    name=v2412
    [ "$v" = 26 ] && name=v2606
    echo "== $name externalSolarLoad (coarse), 2 steps, against stored OpenFOAM $name results"
    c="$WORK/run$v"
    run "$c" "$v"
    viewFactors "$c" "$v" || { echo "FAILED"; fail=1; }
    compare "$c" "$v" || { echo "FAILED"; fail=1; }
done

echo "== v2606 restart from OpenFOAM's t = $END, one step, against OpenFOAM's restart"
restartCase "$WORK/restart26" && solve "$WORK/restart26"
compare "$WORK/restart26" rst26 "$RSTEND" || { echo "FAILED"; fail=1; }

echo "== determinism"
d="$WORK/rerun"
run "$d" 24
same=1
for f in T U p_rgh qr; do cmp -s "$WORK/run24/$END/air/$f" "$d/$END/air/$f" || same=0; done
for r in floor solid; do cmp -s "$WORK/run24/$END/$r/T" "$d/$END/$r/T" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

echo "== must-fail controls"
if compare "$WORK/run24" 26 > "$WORK/control-sign.log" 2>&1; then
    cat "$WORK/control-sign.log"
    echo "must-fail control (v2412 run against v2606, direct sunlight's sign) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (v2412 run against v2606, direct sunlight's sign): fails as required"
fi
# control label check(vf|fields) sed-expression file
control() {
    local label=$1 what=$2 expr=$3 file=$4 ctl="$WORK/control"
    fresh "$ctl" 24
    sed -i "$expr" "$ctl/$file"
    if cmp -s "$ctl/$file" "$DATA/case/$file"; then
        echo "must-fail control ($label): the edit changed nothing in $file"
        fail=1
        return
    fi
    prep "$ctl" "$VELA" || { echo "must-fail control ($label): preparing failed"; fail=1; return; }
    if [ "$what" = vf ]; then
        if viewFactors "$ctl" 24 > "$ctl/compare.log" 2>&1; then
            echo "must-fail control ($label) PASSED: the comparison cannot see it"
            fail=1
        else
            echo "  must-fail control ($label): fails as required"
        fi
        return
    fi
    (cd "$ctl" && "$VELA" -strict > log.vela 2>&1) || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    if compare "$ctl" 24 > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
control "floor band-2 absorptivity and emissivity 0.69" fields 's/(0.3 0.7)/(0.3 0.69)/g' \
    constant/air/boundaryRadiationProperties
control "viewFactorsGen GaussQuadTol 0.1" vf 's/^maxDynListLength .*/&\nGaussQuadTol 0.1;/' \
    constant/air/viewFactorsDict

# the air's coupled wall values in the restart file, shifted by 1e-3 K
ctl="$WORK/control-restart"
restartCase "$ctl"
python3 - "$ctl/$END/air/T" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
def bump(m):
    body = m.group(0)
    i = body.index("\n        value")
    return body[:i] + re.sub(r"(?m)^-?[0-9]+\.[0-9eE.+-]*$", lambda n: repr(float(n.group(0)) + 1e-3), body[i:])
s2 = re.sub(r"\n    air_to_(floor|solid)\n    \{.*?\n    \}", bump, s, flags=re.S)
assert s2 != s
open(p, "w").write(s2)
PY
if solve "$ctl" && compare "$ctl" rst26 "$RSTEND" > "$ctl/compare.log" 2>&1; then
    cat "$ctl/compare.log"
    echo "must-fail control (restart file's air wall values +1e-3 K) PASSED: the comparison cannot see it"
    fail=1
else
    echo "  must-fail control (restart file's air wall values +1e-3 K): fails as required"
fi

if [ $fail = 0 ]; then echo "v2412 solar viewFactor validation passed"; else echo "v2412 solar viewFactor validation FAILED"; fi
exit $fail
