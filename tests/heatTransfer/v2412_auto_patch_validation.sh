#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of OpenFOAM v2412's AMI-mapped walls between regions
# (mappedPatch sampleMode nearestPatchFaceAMI), on its
# mesh/createPatch/multiRegionHeater_autoPatch tutorial (chtMultiRegionFoam:
# an air region over three solids, each region meshed on its own, so the
# walls between them do not match face for face: 100 air faces against 10
# solid faces). The coupled temperature conditions take the neighbour's
# face-cell temperature and kappa*deltaCoeffs as AMI-weighted sums, with the
# patches' own AMI controls (requireMatch false, maxDistance2, minCosAngle).
#
# The case (data/.../case) is the tutorial with the solids' density 8
# instead of 8000 (so heat crosses the walls within the run), 100 fixed
# steps of 1 ms and tight linear solvers. The meshes are built as the
# tutorial's Allrun.pre does, with Vela's utilities: blockMesh per region,
# then createPatch -allRegions, whose autoPatch entries find the walls
# between the regions. The fields v2412 computed at 0.1 s are stored in
# data/.../ref (17 digits). Temperatures must
# agree within 1e-9 of their largest change from 300 K, the air flow within
# 1e-6 (they agree to ~1e-12 and ~2e-7, the closed room's pressure level).
# A second run puts contact layers (thicknessLayers/kappaLayers) on the
# walls between the solids, which v2412 sets in series with the
# neighbour's kappa*deltaCoeffs (v1912: in its place), against its own
# v2412 reference (data/.../refLayers).
# A third run makes those walls turbulentTemperatureCoupledBaffleMixed,
# with thicker layers on rightSolid's side (data/.../refBaffle). That type
# puts each side's layers into that side's own conductance (v2412:
# 1/(1/(kappa deltaCoeffs) + sum of thickness/kappa) on both sides), not in
# series with the neighbour as the radiative type does.
# A fourth run puts externalWallHeatFluxTemperature on two outer walls:
# coefficient mode with layers, emissivity and relaxation, and flux mode
# with relaxation (data/.../refWalls). v2412 changed both from v1912: the
# radiative coefficient e sigma (Ta^3 + Ts^3 + Ta Ts (Ta + Ts)) with the
# outer surface temperature Ts iterated behind the layers, added to h
# before the layers; relaxation between the previous and the new
# coefficients (v1912: towards the wall temperature), refValue 293.15 in
# the flux modes.
# Must-fail controls: every mapped wall sampling the nearest face instead
# (sampleMode nearestPatchFace), leftSolid's conductivity 80.8, and the
# layers' conductivity 0.00055 instead of 0.0005.
# Determinism: a second run writes identical bytes.
# vtkWrite of several regions (v2412 `regions`, names and (?i) regular
# expressions): two steps writing the solids' cells and walls (T,
# interpolated to the points) and the air's walls to the solids, against
# the files v2412 wrote (data/.../vtk.tar.gz): postProcessing/<name>/<region>
# per region and the <case>-regions series of them all.
#
# MAKE_REFERENCE=1 with OpenFOAM v2412 sourced rewrites the stored reference.
#
# Usage: tests/heatTransfer/v2412_auto_patch_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "v2412_auto_patch_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_auto_patch_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412AutoPatch"
FIELDS="$HERE/../solvers/compare_fields.py"
END=0.1
SOLIDS="bottomSolid leftSolid rightSolid"
REGIONS="topAir $SOLIDS"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
VELA="$BUILD/vela"

# fresh dir [layers]: a copy of the stored case, with contact layers on the
# walls between the solids
fresh() {
    local r
    rm -rf "${1:?}"
    cp -r "$DATA/case" "$1"
    if [ "${2:-}" = layers ]; then
        for r in $SOLIDS; do
            sed -i '/group_solid/,/}/ s/kappaMethod     solidThermo;/&\n        thicknessLayers (0.001);\n        kappaLayers     (0.0005);/' \
                "$1/0.orig/$r/T"
            grep -q kappaLayers "$1/0.orig/$r/T" || { echo "layers edit failed in $r"; exit 1; }
        done
    fi
    if [ "${2:-}" = walls ]; then
        perl -0pi -e 's/(\n    minX\n    \{\n)        type            zeroGradient;/$1        type externalWallHeatFluxTemperature; mode coefficient; kappaMethod solidThermo;\n        h uniform 50; Ta constant 280; thicknessLayers (0.01 0.02); kappaLayers (2 4);\n        emissivity 0.8; relaxation 0.6; value uniform 300;/' \
            "$1/0.orig/leftSolid/T"
        perl -0pi -e 's/(\n    maxX\n    \{\n)        type            zeroGradient;/$1        type externalWallHeatFluxTemperature; mode flux; kappaMethod solidThermo;\n        q uniform -3000; relaxation 0.8; value uniform 300;/' \
            "$1/0.orig/rightSolid/T"
        grep -q "relaxation 0.6" "$1/0.orig/leftSolid/T" && grep -q "relaxation 0.8" "$1/0.orig/rightSolid/T" ||
            { echo "walls edit failed"; exit 1; }
    fi
    if [ "${2:-}" = baffle ]; then
        fresh "$1" layers
        for r in $SOLIDS; do
            sed -i '/group_solid/,/}/ s/turbulentTemperatureRadCoupledMixed/turbulentTemperatureCoupledBaffleMixed/' \
                "$1/0.orig/$r/T"
        done
        sed -i '/group_solid/,/}/ s/thicknessLayers (0.001);/thicknessLayers (0.003);/' "$1/0.orig/rightSolid/T"
        grep -q "(0.003)" "$1/0.orig/rightSolid/T" || { echo "baffle edit failed"; exit 1; }
    fi
}

# vtkCase dir: two steps written with vtkWrite of several regions
vtkCase() {
    sed -i 's/^endTime .*/endTime 0.002;/; s/^writeInterval .*/writeInterval 1;/' "$1/system/controlDict"
    cat >> "$1/system/controlDict" <<'EOF'
functions
{
    solids
    {
        type vtkWrite;
        libs (utilityFunctionObjects);
        writeControl writeTime;
        regions ("(?i).*SOLID");
        interpolate true;
        fields (T);
    }
    airWalls
    {
        type vtkWrite;
        libs (utilityFunctionObjects);
        writeControl writeTime;
        regions (topAir);
        internal false;
        patches ("topAir_to.*");
        fields (T);
    }
}
EOF
}

# mesh dir tool...: the tutorial's Allrun.pre with the given utility runner
mesh() {
    local d=$1 r
    shift
    (
        cd "$d"
        for r in $REGIONS; do "$@" blockMesh -region "$r" > "log.blockMesh.$r" 2>&1; done
        "$@" createPatch -allRegions -overwrite > log.createPatch 2>&1
        cp -r 0.orig 0
    )
}

# runVela dir: mesh with patches edited by an optional sed expression, solve
runVela() {
    local r
    mesh "$1" "$VELA" || { echo "meshing failed in $1"; return 1; }
    if [ -n "${2:-}" ]; then
        for r in $REGIONS; do sed -i "$2" "$1/constant/$r/polyMesh/boundary"; done
    fi
    (cd "$1" && "$VELA" -strict > log.vela 2>&1) || { tail -20 "$1/log.vela" 2>/dev/null; return 1; }
}

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    c="$WORK/reference"
    for v in "" layers baffle walls; do
        fresh "$c" "$v"
        mesh "$c" env
        (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
        case $v in layers) R="$DATA/refLayers" ;; baffle) R="$DATA/refBaffle" ;; walls) R="$DATA/refWalls" ;;
            *) R="$DATA/ref" ;; esac
        rm -rf "${R:?}"
        for r in $REGIONS; do
            mkdir -p "$R/$r"
            gzip -9c "$c/$END/$r/T" > "$R/$r/T.gz"
        done
        for f in U p_rgh; do gzip -9c "$c/$END/topAir/$f" > "$R/topAir/$f.gz"; done
    done
    c="$WORK/vtk"
    fresh "$c"
    vtkCase "$c"
    mesh "$c" env
    (cd "$c" && chtMultiRegionFoam > log.run 2>&1)
    tar -C "$c/postProcessing" -czf "$DATA/vtk.tar.gz" --owner=0 --group=0 --sort=name --mtime=@0 solids airWalls
    echo "references written to $DATA"
    exit 0
fi

for v in ref refLayers refBaffle refWalls; do
    rm -rf "${WORK:?}/$v"
    for r in $REGIONS; do
        mkdir -p "$WORK/$v/$r"
        gunzip -c "$DATA/$v/$r/T.gz" > "$WORK/$v/$r/T"
    done
    for f in U p_rgh; do gunzip -c "$DATA/$v/topAir/$f.gz" > "$WORK/$v/topAir/$f"; done
done

compare() {  # case-dir [ref-dir]
    local ok=0 r ref=${2:-$WORK/ref}
    for r in $REGIONS; do python3 "$FIELDS" "$1/$END/$r" "$ref/$r" 1e-9 T@300 || ok=1; done
    python3 "$FIELDS" "$1/$END/topAir" "$ref/topAir" 1e-6 U p_rgh@100000 || ok=1
    return $ok
}

fail=0
echo "== v2412 multiRegionHeater_autoPatch, 100 steps, against stored OpenFOAM v2412 results"
c="$WORK/run"
fresh "$c"
runVela "$c"
compare "$c" || { echo "FAILED"; fail=1; }

echo "== the same with contact layers between the solids"
c2="$WORK/layers"
fresh "$c2" layers
runVela "$c2"
compare "$c2" "$WORK/refLayers" || { echo "FAILED"; fail=1; }

echo "== the same layers on turbulentTemperatureCoupledBaffleMixed walls (thicker on rightSolid's side)"
c4="$WORK/baffle"
fresh "$c4" baffle
runVela "$c4"
compare "$c4" "$WORK/refBaffle" || { echo "FAILED"; fail=1; }

echo "== external walls: coefficient with layers, radiation and relaxation; flux with relaxation"
c5="$WORK/walls"
fresh "$c5" walls
runVela "$c5"
compare "$c5" "$WORK/refWalls" || { echo "FAILED"; fail=1; }
# The written form of the external walls (v2412's write(): mode, the
# conductivity entries, h/q, Ta, qr, then refValue, refGradient and
# valueFraction): the keywords in order, as OpenFOAM wrote them.
wallKeys() {  # T file
    awk '/^boundaryField/{b=1} b && /type +externalWallHeatFluxTemperature;/{w=1; next}
         w && /^    }/{w=0; print "--"} w && /^        [A-Za-z]/{print $1}' "$1"
}
for r in leftSolid rightSolid; do
    if [ "$(wallKeys "$c5/$END/$r/T")" = "$(wallKeys "$WORK/refWalls/$r/T")" ]; then
        echo "  $r external walls written as v2412: OK"
    else
        echo "  $r external walls written differently from v2412  FAILED"
        diff <(wallKeys "$WORK/refWalls/$r/T") <(wallKeys "$c5/$END/$r/T") | head -10
        fail=1
    fi
done

echo "== vtkWrite of several regions (2 steps)"
c3="$WORK/vtk"
fresh "$c3"
vtkCase "$c3"
runVela "$c3"
rm -rf "${WORK:?}/vtkRef"
mkdir -p "$WORK/vtkRef"
tar -C "$WORK/vtkRef" -xzf "$DATA/vtk.tar.gz"
for o in solids airWalls; do
    python3 "$HERE/../functionObjects/compare_vtk.py" "$c3/postProcessing/$o" "$WORK/vtkRef/$o" 1e-6 > "$WORK/vtk.$o.log" 2>&1 ||
        { grep -v ": OK" "$WORK/vtk.$o.log" | head -20; echo "FAILED ($o)"; fail=1; }
    echo "  $o: $(grep -c ': OK' "$WORK/vtk.$o.log") files match"
done

echo "== determinism"
d="$WORK/rerun"
fresh "$d"
runVela "$d"
same=1
for r in $REGIONS; do cmp -s "$c/$END/$r/T" "$d/$END/$r/T" || same=0; done
for f in U p_rgh; do cmp -s "$c/$END/topAir/$f" "$d/$END/topAir/$f" || same=0; done
if [ $same = 1 ]; then echo "  repeated run: identical bytes"; else echo "  repeated run differs  FAILED"; fail=1; fi

# control label sed-expression [file...]: the expression applied to the
# files (relative to the case) or, with none, to the meshes' boundary files
control() {
    local label=$1 expr=$2 ctl="$WORK/control" f
    shift 2
    fresh "$ctl" "${LAYERS:-}"
    for f in "$@"; do
        cp "$ctl/$f" "$WORK/control.before"
        sed -i "$expr" "$ctl/$f"
        if cmp -s "$ctl/$f" "$WORK/control.before"; then
            echo "must-fail control ($label): the edit changed nothing in $f"
            fail=1
            return
        fi
    done
    if [ $# = 0 ]; then
        runVela "$ctl" "$expr" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
        if ! grep -q nearestPatchFace "$ctl/constant/topAir/polyMesh/boundary" ||
            grep -q nearestPatchFaceAMI "$ctl/constant/topAir/polyMesh/boundary"; then
            echo "must-fail control ($label): the edit did not reach the meshes"
            fail=1
            return
        fi
    else
        runVela "$ctl" || { echo "must-fail control ($label): the run failed"; fail=1; return; }
    fi
    local cref="$WORK/ref"
    case ${LAYERS:-} in layers) cref="$WORK/refLayers" ;; baffle) cref="$WORK/refBaffle" ;; esac
    if compare "$ctl" "$cref" > "$ctl/compare.log" 2>&1; then
        cat "$ctl/compare.log"
        echo "must-fail control ($label) PASSED: the comparison cannot see it"
        fail=1
    else
        echo "  must-fail control ($label): fails as required"
    fi
}
echo "== must-fail controls"
control "nearest face instead of AMI" 's/nearestPatchFaceAMI;/nearestPatchFace;/'
control "leftSolid kappa 80.8" 's/kappa\( *\)80;/kappa\180.8;/' constant/leftSolid/thermophysicalProperties
LAYERS=layers control "kappaLayers 0.00055" 's/(0.0005);/(0.00055);/' 0.orig/leftSolid/T
# The baffle walls with the radiative type's rule (layers in series with
# the neighbour): the old Vela behaviour.
LAYERS=baffle control "baffle walls as the radiative type" \
    '/group_solid/,/}/ s/turbulentTemperatureCoupledBaffleMixed/turbulentTemperatureRadCoupledMixed/' \
    0.orig/leftSolid/T 0.orig/bottomSolid/T 0.orig/rightSolid/T

if [ $fail = 0 ]; then
    echo "== v2412 AMI-mapped region walls validation: PASS"
else
    echo "== v2412 AMI-mapped region walls validation: FAIL"
    exit 1
fi
