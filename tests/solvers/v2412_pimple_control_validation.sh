#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
#
# Validation gate of v2412's pimpleControl switches. 1) PIMPLE/
# finalOnLastPimpleIterOnly in a solver other than pimpleFoam. v2412's pimpleControl applies it to every PIMPLE
# solver: the pressure takes its Final solver settings in the last outer
# iteration only. Case: v2412's rhoPimpleFoam RAS cavity, 3 outer correctors,
# loose non-Final pressure solves (relTol 0.5), two steps, compared with
# stored v2412 results. Must-fail control: the same case with the option off
# (Final settings at the end of every outer iteration) differs by 3e-3.
# 2) PIMPLE/ddtCorr off in pimpleFoam (v2412 drops the ddtCorr flux; v1912
# has no such switch): a 20x20 laminar cavity, three steps, against stored
# v2412 results; must-fail control with ddtCorr on (7e-3 off).
# 3) fvSchemes geometry: basic runs as before, other methods are refused.
# 4) fvSchemes/fvSolution `select`: the named sub-dictionary is used.
# 5) SpalartAllmaras ft2 trip term (v2412).
# 6) LES Ce from the LES dictionary (v2412).
set -eo pipefail
trap 'echo "v2412_pimple_control_validation.sh: failed at line $LINENO" >&2' ERR
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: v2412_pimple_control_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
DATA="$HERE/data/v2412PimpleControl"
FIELDS="$HERE/compare_fields.py"
TOL=${VELA_FINAL_LAST_TOL:-1e-6}
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export VELA_SOLVER_SELECTION=exact
mkdir -p "$WORK/ref/0.02"
for f in U p T; do gunzip -c "$DATA/$f.gz" > "$WORK/ref/0.02/$f"; done
run() {  # name [finalOnLastPimpleIterOnly value]
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    [ -n "${2:-}" ] && sed -i "s/finalOnLastPimpleIterOnly true;/finalOnLastPimpleIterOnly $2;/" "$c/system/fvSolution"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 &&
        "$BUILD/vela" -strict -solver rhoPimpleFoam > log.vela 2>&1) || { tail -20 "$c/log.vela"; exit 1; }
}
run cavity
echo "== rhoPimpleFoam cavity, finalOnLastPimpleIterOnly true (v2412)"
python3 "$FIELDS" "$WORK/cavity/case/0.02" "$WORK/ref/0.02" "$TOL" U p T || { echo "FAIL: v2412PimpleControl finalOnLastPimpleIterOnly"; exit 1; }
run control false
echo "== must-fail control (finalOnLastPimpleIterOnly false)"
if python3 "$FIELDS" "$WORK/control/case/0.02" "$WORK/ref/0.02" "$TOL" U p T; then
    echo "FAIL: the must-fail control passed"; exit 1
fi

# 2) ddtCorr off in pimpleFoam.
mkdir -p "$WORK/ref/ddt/0.015"
for f in U p; do gunzip -c "$DATA/ddtCorr/$f.gz" > "$WORK/ref/ddt/0.015/$f"; done
ddt() {  # name ddtCorr
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/ddtCorr/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    sed -i "s/ddtCorr false;/ddtCorr $2;/" "$c/system/fvSolution"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$c/log.vela"; exit 1; }
}
ddt ddtOff false
echo "== pimpleFoam cavity, PIMPLE/ddtCorr false (v2412)"
python3 "$FIELDS" "$WORK/ddtOff/case/0.015" "$WORK/ref/ddt/0.015" 1e-9 U p || { echo "FAIL: v2412PimpleControl ddtCorr"; exit 1; }
ddt ddtOn true
echo "== must-fail control (ddtCorr true)"
if python3 "$FIELDS" "$WORK/ddtOn/case/0.015" "$WORK/ref/ddt/0.015" 1e-9 U p; then
    echo "FAIL: the ddtCorr must-fail control passed"; exit 1
fi
# 3) fvSchemes geometry: basic is the geometry Vela computes (same result);
# any other method (highAspectRatio, ...) changes OpenFOAM's results, so it
# must be refused rather than run with the basic geometry.
geo() {  # name type -> exit status of the run
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/ddtCorr/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    printf '\ngeometry\n{\n    type %s;\n    minAspect 2;\n    maxAspect 20;\n}\n' "$2" >> "$c/system/fvSchemes"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1)
}
echo "== fvSchemes geometry basic"
geo geoBasic basic || { tail -20 "$WORK/geoBasic/case/log.vela"; exit 1; }
python3 "$FIELDS" "$WORK/geoBasic/case/0.015" "$WORK/ref/ddt/0.015" 1e-9 U p || { echo "FAIL: v2412PimpleControl geometry basic"; exit 1; }
echo "== fvSchemes geometry highAspectRatio must be refused"
if geo geoHAR highAspectRatio; then
    echo "FAIL: geometry highAspectRatio was not refused"; exit 1
fi
grep -q "unsupported \[fvSchemes\].*geometry type highAspectRatio" "$WORK/geoHAR/case/log.vela" ||
    { tail -20 "$WORK/geoHAR/case/log.vela"; echo "FAIL: no geometry refusal"; exit 1; }
# 4) fvSchemes and fvSolution `select <name>;` (v1912, v2412, OpenFOAM 13):
# the named sub-dictionary replaces the top level. The top level here holds
# ddtCorr on and upwind convection; the selected one the stored case's.
rm -rf "${WORK:?}/select"
mkdir -p "$WORK/select"
tar -xzf "$DATA/ddtCorr/case.tar.gz" -C "$WORK/select"
python3 - "$WORK/select/case/system" <<'PY'
import sys
d = sys.argv[1]
for name, alt in (("fvSolution", lambda b: b.replace("ddtCorr false;", "ddtCorr true;")),
                  ("fvSchemes", lambda b: b.replace("div(phi,U) Gauss linear;", "div(phi,U) Gauss upwind;"))):
    p = d + "/" + name; s = open(p).read()
    i = s.index("}", s.index("FoamFile")) + 1
    head, body = s[:i], s[i:]
    other = alt(body)
    assert other != body, name
    open(p, "w").write(head + other + "\nselect chosen;\nchosen\n{\n" + body + "\n}\n")
PY
(cd "$WORK/select/case" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
    { tail -20 "$WORK/select/case/log.vela"; exit 1; }
echo "== fvSchemes and fvSolution select"
python3 "$FIELDS" "$WORK/select/case/0.015" "$WORK/ref/ddt/0.015" 1e-9 U p || { echo "FAIL: v2412PimpleControl select"; exit 1; }
# 5) v2412 SpalartAllmaras trip term (ft2 true, Ct3, Ct4): simpleFoam
# pitzDaily, 3 iterations, against stored v2412 results; must-fail control
# with ft2 false (2.5e-2 off in nuTilda).
mkdir -p "$WORK/ref/sa/3"
for f in U p nuTilda nut; do gunzip -c "$DATA/saTrip/$f.gz" > "$WORK/ref/sa/3/$f"; done
sa() {  # name ft2
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/saTrip/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    sed -i "s/ft2 true;/ft2 $2;/" "$c/constant/turbulenceProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$c/log.vela"; exit 1; }
}
sa saTrip true
echo "== simpleFoam pitzDaily, SpalartAllmaras ft2 true (v2412)"
python3 "$FIELDS" "$WORK/saTrip/case/3" "$WORK/ref/sa/3" 1e-9 U p nuTilda nut || { echo "FAIL: v2412PimpleControl SpalartAllmaras ft2"; exit 1; }
sa saNoTrip false
echo "== must-fail control (ft2 false)"
if python3 "$FIELDS" "$WORK/saNoTrip/case/3" "$WORK/ref/sa/3" 1e-9 U p nuTilda nut; then
    echo "FAIL: the ft2 must-fail control passed"; exit 1
fi
# 5b) A nut wall function naming another velocity field (U Ux) is refused
# (OpenFOAM reads that field; Vela uses the model's velocity only).
rm -rf "${WORK:?}/nutU"
mkdir -p "$WORK/nutU"
tar -xzf "$DATA/saTrip/case.tar.gz" -C "$WORK/nutU"
sed -i '0,/type            nutkWallFunction;/s//type            nutkWallFunction; U Ux;/' "$WORK/nutU/case/0/nut"
echo "== nut wall function with U Ux must be refused"
(cd "$WORK/nutU/case" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" > log.vela 2>&1) &&
    { echo "FAIL: a nut wall function with U Ux ran"; exit 1; }
grep -q "U Ux is not the model's velocity field U" "$WORK/nutU/case/log.vela" ||
    { tail -5 "$WORK/nutU/case/log.vela"; echo "FAIL: nut U refusal message"; exit 1; }
# 6) v2412 LES Ce: read from the LES dictionary (a <model>Coeffs Ce is not
# read). pisoFoam LES pitzDaily, Smagorinsky, LES/Ce 1.1 and
# SmagorinskyCoeffs/Ce 1.0, 3 steps against stored v2412 results;
# must-fail control without the LES-level Ce (default 1.048).
mkdir -p "$WORK/ref/les/3e-05"
for f in U p nut; do gunzip -c "$DATA/lesCe/$f.gz" > "$WORK/ref/les/3e-05/$f"; done
lesCe() {  # name keepLesCe
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/lesCe/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    [ "$2" = yes ] || sed -i '/^    Ce              1.1;$/d' "$c/constant/turbulenceProperties"
    (cd "$c" && "$BUILD/vela" blockMesh > log.blockMesh 2>&1 && "$BUILD/vela" -strict > log.vela 2>&1) ||
        { tail -20 "$c/log.vela"; exit 1; }
}
lesCe lesCe yes
echo "== pisoFoam LES pitzDaily, Smagorinsky with LES/Ce (v2412)"
python3 "$FIELDS" "$WORK/lesCe/case/3e-05" "$WORK/ref/les/3e-05" 1e-8 U p nut || { echo "FAIL: v2412PimpleControl LES Ce"; exit 1; }
lesCe lesCeDefault no
echo "== must-fail control (no LES/Ce)"
if python3 "$FIELDS" "$WORK/lesCeDefault/case/3e-05" "$WORK/ref/les/3e-05" 1e-8 U p nut; then
    echo "FAIL: the LES Ce must-fail control passed"; exit 1
fi
# 7) v2412 fan conditions: mode (nonDimensional with rpm and dm) with relax
# 0.5, and mode velocity with minJump 74 (clamps some faces). pimpleFoam
# TJunctionFan, 1 step against stored v2412 results; must-fail controls
# without relax and without minJump.
fan() {  # name pFile edit
    rm -rf "${WORK:?}/$1"
    mkdir -p "$WORK/$1"
    tar -xzf "$DATA/fanModes/case.tar.gz" -C "$WORK/$1"
    local c="$WORK/$1/case"
    [ "$2" = minJump ] && cp "$c/p.minJump" "$c/0/p"
    [ -n "$3" ] && sed -i "$3" "$c/0/p"
    (cd "$c" && "$BUILD/vela" -strict > log.vela 2>&1) || { tail -20 "$c/log.vela"; exit 1; }
}
for v in gA gB; do
    mkdir -p "$WORK/ref/fan/$v/0.001"
    for f in U p; do gunzip -c "$DATA/fanModes/$v.$f.gz" > "$WORK/ref/fan/$v/0.001/$f"; done
done
fan fanNonDim nonDim ""
echo "== pimpleFoam TJunctionFan, fan mode nonDimensional with relax (v2412)"
python3 "$FIELDS" "$WORK/fanNonDim/case/0.001" "$WORK/ref/fan/gA/0.001" 1e-9 U p || { echo "FAIL: v2412PimpleControl fan nonDimensional relax"; exit 1; }
fan fanMinJump minJump ""
echo "== pimpleFoam TJunctionFan, fan minJump (v2412)"
python3 "$FIELDS" "$WORK/fanMinJump/case/0.001" "$WORK/ref/fan/gB/0.001" 1e-9 U p || { echo "FAIL: v2412PimpleControl fan minJump"; exit 1; }
fan fanNoRelax nonDim "s/ relax 0.5;//"
echo "== must-fail control (no relax)"
if python3 "$FIELDS" "$WORK/fanNoRelax/case/0.001" "$WORK/ref/fan/gA/0.001" 1e-9 U p; then
    echo "FAIL: the fan relax must-fail control passed"; exit 1
fi
fan fanNoMinJump minJump "s/ minJump 74;//"
echo "== must-fail control (no minJump)"
if python3 "$FIELDS" "$WORK/fanNoMinJump/case/0.001" "$WORK/ref/fan/gB/0.001" 1e-9 U p; then
    echo "FAIL: the fan minJump must-fail control passed"; exit 1
fi
echo "PASS: v2412PimpleControl (and its must-fail controls failed as they should)"
