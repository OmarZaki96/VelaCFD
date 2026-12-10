#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of reactingParcelFoam on the filter tutorial: VelaCFD (the
# `vela` command) against a real OpenFOAM installation. Water droplets from
# reactingMultiphaseLookupTableInjection (four injectors read from
# constant/parcelInjectionProperties, randomise yes) cross cyclic baffles
# (createBaffles) into an explicitPorositySource filter, with point mass
# (rho, H2O) and momentum sources (scalar/vectorSemiImplicitSource on a mesh
# vertex: the cell rule of polyMesh::findCell), kEpsilon and evaporation.
# Cloud functions: patchPostProcessing on the baffle halves,
# facePostProcessing on the baffle faceZone (.dat totals, .vtp surfaces)
# and the localInteraction writeToFile table, plus a voidFraction object
# (the <cloud>Theta field).
#
# Changes to the tutorial (copied at run time): a rectangular channel (the
# tutorial's tapered blocks hit the Debian v1912 tensor&vector aliasing
# defect, which blows OpenFOAM up within three steps; VelaCFD follows it
# with VELA_EMULATE_V1912_ALIASING=1), injection from 0.02 s at x = 1.3
# (close to the baffles), 0.6 s, linear solvers converged to 1e-14, ASCII
# output, no function objects.
#
# Compared at 0.3 and 0.6 s: every parcel (by origId), the carrier fields
# (1e-9 of their largest values), the cloud summaries of every step and
# every cloud-function file (1e-8; surfaces as float32).
#
# Must-fail control: the first injector's temperature 300 -> 300.3 K in the
# VelaCFD copy.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/lagrangian/filter_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: filter_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v reactingParcelFoam >/dev/null || { echo "OpenFOAM is not sourced (reactingParcelFoam not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/compare_cloud.py"
FIELDS="$HERE/../solvers/compare_fields.py"
CLOUD=reactingCloud1

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/lagrangian/reactingParcelFoam/filter" ]; then
        TUT=$d
        break
    fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
TUT="$TUT/lagrangian/reactingParcelFoam/filter"
echo "== OpenFOAM: $(command -v reactingParcelFoam), tutorial: $TUT, work dir: $WORK"

# edit <file> <python expression on s>: rewrites a file with a substitution.
edit() {
    python3 - "$1" "$2" <<'PY'
import re, sys
p, expr = sys.argv[1], sys.argv[2]
s = open(p).read()
s2 = eval(expr, {"re": re, "s": s})
if s2 == s:
    sys.exit("edit had no effect on " + p + ": " + expr)
open(p, "w").write(s2)
PY
}

base=$WORK/base
rm -rf "${base:?}"
mkdir "$base"
cp -r "$TUT/0.orig" "$base/0"
cp -r "$TUT/constant" "$TUT/system" "$base/"
chmod -R u+w "$base"
edit "$base/system/blockMeshDict" "re.sub(r'\((\S+)\s+0\.75\s+(\S+)\)', r'(\1 1 \2)', re.sub(r'\((\S+)\s+0\.25\s+(\S+)\)', r'(\1 0 \2)', s))"
cd_=$base/system/controlDict
edit "$cd_" "re.sub(r'\nendTime\s+[^;]+;', '\nendTime 0.6;', s)"
edit "$cd_" "re.sub(r'\nwriteInterval\s+[^;]+;', '\nwriteInterval 0.05;', s)"
edit "$cd_" "re.sub(r'\nwriteFormat\s+[^;]+;', '\nwriteFormat ascii;', s)"
edit "$cd_" "re.sub(r'\nwritePrecision\s+[^;]+;', '\nwritePrecision 15;', s)"
edit "$cd_" "re.sub(r'\nfunctions\s*\{[^}]*\}', '\nfunctions\n{\n}', s)"
edit "$base/constant/${CLOUD}Properties" "re.sub(r'(\n\s*SOI\s+)0\.5;', r'\g<1>0.02;', s)"
edit "$base/constant/${CLOUD}Properties" "re.sub(r'\ncloudFunctions\s*\{', '\ncloudFunctions\n{\n    voidFraction1 { type voidFraction; }', s, count=1)"
edit "$base/constant/parcelInjectionProperties" "re.sub(r'\n(\s*)\(0\.1 ', r'\n\1(1.3 ', s)"
fs=$base/system/fvSolution
python3 - "$fs" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
a, b = s.index("solvers"), s.index("PIMPLE")
s = s[:a] + """solvers
{
    "(U|h|O2|N2|H2O|Yi|k|epsilon).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; maxIter 5000; }
    "(p_rgh|rho).*" { solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; maxIter 5000; }
}

""" + s[b:]
open(p, "w").write(s)
PY
(cd "$base" && blockMesh > log.blockMesh 2>&1 && topoSet > log.topoSet 2>&1 &&
    createBaffles -overwrite > log.createBaffles 2>&1) || { echo "meshing failed (see $base/log.*)"; exit 1; }

copyCase() {  # from-dir to-name
    rm -rf "${WORK:?}/${2:?}"
    mkdir "$WORK/$2"
    cp -r "$1/0" "$1/constant" "$1/system" "$WORK/$2/"
}
copyCase "$base" filter
copyCase "$base" filter_vela
copyCase "$base" control
edit "$WORK/control/constant/parcelInjectionProperties" "s.replace(' 0.2 300 4200 ', ' 0.2 300.3 4200 ', 1)"

fail=0
(cd "$WORK/filter" && reactingParcelFoam > log.of 2>&1) || { echo "OpenFOAM failed"; tail "$WORK/filter/log.of"; exit 1; }
for c in filter_vela control; do
    "$BUILD/vela" -case "$WORK/$c" > "$WORK/$c/log.vela" 2>&1 || { echo "vela failed in $c"; tail -20 "$WORK/$c/log.vela"; exit 1; }
done
grep -q "^VelaCFD .* vela (reactingParcelFoam)" "$WORK/filter_vela/log.vela" || { echo "vela did not run reactingParcelFoam"; fail=1; }
# The case must test what it is meant to: parcels through the baffles.
tail -1 "$WORK/filter/postProcessing/lagrangian/$CLOUD/facePostProcessing1/0/facePostProcessing_cycLeft.dat" |
    awk '{ exit !($2 > 0) }' || { echo "no parcel mass crossed the baffle faceZone"; fail=1; }

ok=1
for t in 0.3 0.6; do
    echo "-- t = $t"
    A=$WORK/filter/$t
    B=$WORK/filter_vela/$t
    python3 "$COMPARE" "$A/lagrangian/$CLOUD" "$B/lagrangian/$CLOUD" 1e-8 "T,Cp,d,U,rho,mass0,nParticle,age,YH2O(l)" ||
        ok=0
    python3 "$FIELDS" "$A" "$B" 1e-9 U T p p_rgh rho phi O2 N2 H2O k epsilon nut alphat "${CLOUD}Theta" || ok=0
done
python3 "$HERE/compare_cloud_log.py" "$WORK/filter/log.of" "$WORK/filter_vela/log.vela" --tol 1e-8 || ok=0
python3 "$HERE/compare_post.py" "$WORK/filter" "$WORK/filter_vela" 1e-8 50 || ok=0
python3 "$HERE/compare_cloud_fn_fields.py" "$WORK/filter" "$WORK/filter_vela" 1e-8 12 || ok=0
[ "$ok" = 1 ] && echo "== filter: PASS" || { echo "== filter: FAIL"; fail=1; }

echo "-- control (VelaCFD, injector T + 0.1%), must FAIL"
if python3 "$COMPARE" "$WORK/filter/0.6/lagrangian/$CLOUD" "$WORK/control/0.6/lagrangian/$CLOUD" 1e-8 T >/dev/null; then
    echo "== control: the comparison did not detect the change"
    fail=1
else
    echo "== control: detected (PASS)"
fi

[ "$fail" = 0 ] && echo "== reactingParcelFoam filter validation: PASS" || { echo "== reactingParcelFoam filter validation: FAIL"; exit 1; }
