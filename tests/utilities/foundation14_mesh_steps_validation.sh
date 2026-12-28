#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# OpenFOAM 14's forms in the mesh and utility steps of its tutorials, on a
# synthetic case (make_foundation14_mesh_steps_case.py), against the files
# OpenFOAM 14 wrote (stored gzipped in tests/utilities/data/
# foundation14MeshSteps; CI has no OpenFOAM 14):
#  - blockMesh: points at full precision;
#  - mirrorMesh with a plane given by point and normal (no planeType);
#  - splitMeshRegions -cellZones "<zones>" -defaultRegion <name>: one region
#    per listed zone, in list order, then the rest; the Foundation's
#    mappedWall interfaces; cellToRegion as an internal field;
#  - decomposePar with the method's coefficients in a sub-dictionary, the
#    waveAlpha/waveVelocity field functions and patches evaluated, a
#    pressureInletOutletVelocity without a value (with and without a
#    tangentialVelocity), processor patches without a group and the
#    processor files at OpenFOAM 14's precision.
#  - blockMesh's sweep faces (make_foundation14_mesh_steps_case.py's
#    sweep case: two quarter tori, one in the transposed layout, and a
#    cube-to-ball block; vertices from #calc values, full and through #neg):
#    the topology files identical, the points within 1e-12 (VelaCFD's own
#    construction rounds differently).
#  - the surfaces field function (make_foundation14_mesh_steps_case.py's
#    surfaces case: a sphere, a finite cylinder cut at an end, a box and a
#    plane blended in turn, and a functionalFixedValue patch cut by a
#    cylinder): the decomposed internal field and the patch integral
#    within 1e-12.
#  - patch lengths scaled with the points (make_foundation14_mesh_steps_case.py's
#    scaledPatches case: convertToMeters with mapped offset/distance and a
#    cyclic separation);
#  - mesh points written at max(writePrecision, 15) digits
#    (make_foundation14_mesh_steps_case.py's precision17 case, byte for
#    byte);
#  - the coded field function (make_foundation14_mesh_steps_case.py's coded
#    case: velocity and temperature from the cell and face centres with
#    OpenFOAM 14's named dimensions) on a mesh whose length is a #calc of
#    a typed variable in degrees: the decomposed fields and the inlet
#    integral within 1e-12.
# Must-fail controls: a wave amplitude 1% larger must FAIL; a sweep
# rotation fraction 0.5 for 1 must FAIL; a cylinder radius 1% larger must
# FAIL.
# MAKE_REFERENCE=1 with OpenFOAM 14 sourced rewrites the reference.
#
# Usage: tests/utilities/foundation14_mesh_steps_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "foundation14_mesh_steps_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: foundation14_mesh_steps_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
REF="$HERE/data/foundation14MeshSteps"
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
export OMP_NUM_THREADS=1

V=("$BUILD/vela")
[ "${MAKE_REFERENCE:-}" = 1 ] && V=()

steps() {  # case dir, out dir
    local c=$1 o=$2
    mkdir -p "$o"
    (cd "$c" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/blockMesh" constant/polyMesh
    rm -rf "$c-mirror" "$c-split"
    cp -r "$c" "$c-mirror"
    (cd "$c-mirror" && "${V[@]}" mirrorMesh -overwrite > log.mirrorMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$c-mirror" "$o/mirrorMesh" constant/polyMesh
    cp -r "$c" "$c-split"
    rm -rf "${c:?}-split/0"
    mkdir "$c-split/0"
    (cd "$c-split" && "${V[@]}" splitMeshRegions -cellZones "zoneB zoneA" -defaultRegion rest > log.split 2>&1)
    sed -n '/^Create time/,$p' "$c-split/log.split" | grep -v '^--> VelaCFD notice' > "$c-split/split.log"
    python3 "$HERE/case_bundle.py" "$c-split" "$o/splitMeshRegions" constant/zoneA/polyMesh \
        constant/zoneB/polyMesh constant/rest/polyMesh constant/cellToRegion 0/cellToRegion split.log
    (cd "$c" && "${V[@]}" decomposePar > log.decomposePar 2>&1)
    python3 "$HERE/case_bundle.py" "$c" "$o/decomposePar" processor0 processor1
}
STEPS="blockMesh mirrorMesh splitMeshRegions decomposePar"
makeSweep() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.sweep('$1')"; }
makeCoded() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.coded('$1')"; }
makeZones() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.zones('$1')"; }
makeFeatures() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.features('$1')"; }
featuresOut() {  # case dir, out file: the classification and the extended edge mesh
    (cd "$1" && "${V[@]}" surfaceFeatures > log.surfaceFeatures 2>&1) || return 1
    { sed -n '/^Final feature set/,/multiply connected/p' "$1/log.surfaceFeatures"
      sed '1,/^}/d' "$1/constant/extendedFeatureEdgeMesh/strip.extendedFeatureEdgeMesh"; } > "$2"
}
makeRegionRefine() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.regionRefine('$1')"; }
regionRefineOut() {  # case dir, out file: the refined solid region's mesh and hexRef8 files (binary), then decomposed
    (cd "$1" && "${V[@]}" blockMesh -region solid > log.blockMesh 2>&1 &&
        "${V[@]}" refineMesh -region solid > log.refineMesh 2>&1 &&
        "${V[@]}" decomposePar -region solid > log.decomposePar 2>&1) || return 1
    sed -n '/^Create time/,$p' "$1/log.refineMesh" | grep -v '^ExecutionTime' > "$1/refineMesh.log"
    python3 "$HERE/case_bundle.py" "$1" "$2" constant/solid/polyMesh refineMesh.log \
        processor0/constant/solid/polyMesh processor1/constant/solid/polyMesh
}
makeScaled() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.scaledPatches('$1')"; }
scaledOut() {  # case dir, out file: blockMesh's boundary file
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1) || return 1
    python3 "$HERE/case_bundle.py" "$1" "$2" constant/polyMesh/boundary
}
makePrecision() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.precision17('$1')"; }
precisionOut() {  # case dir, out file: blockMesh's points at writePrecision 17
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1) || return 1
    python3 "$HERE/case_bundle.py" "$1" "$2" constant/polyMesh/points
}
makeAbl() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.abl('$1')"; }
makeSurfaces() { python3 -c "import sys; sys.path.insert(0, '$HERE'); import make_foundation14_mesh_steps_case as m; m.surfaces('$1')"; }
fieldValues() {  # case dir, out file, "fields", patch, field: the internal fields per processor, then the patch integral (patch - for none)
    (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1 && "${V[@]}" decomposePar > log.decomposePar 2>&1 &&
        { [ "$4" = - ] || "${V[@]}" foamPostProcess -func "patchIntegrate($5, patch=$4)" -time 0 > log.patchIntegrate 2>&1; })
    python3 - "$1" "$2" "$3" <<'PY'
import glob, os, re, sys
case, out, fields = sys.argv[1], sys.argv[2], sys.argv[3].split()
lines = []
for p in sorted(glob.glob(os.path.join(case, "processor*"))):
    for f in fields:
        s = open(os.path.join(p, "0", f)).read()
        i = s.index("internalField")
        m = re.search(r"List<\w+>\s*(\d+)\s*\(", s[i:])
        if m and s[i:].index("\n") > m.start():
            body = s[i + m.end():]
            body = body[: body.index("\n)\n")]
        else:  # (uniform)
            body = s[i + len("internalField"): s.index(";", i)].replace("uniform", "")
        lines.append(os.path.basename(p) + "/" + f + " " + " ".join(re.findall(r"[-+0-9.eE]+", body)))
dat = glob.glob(os.path.join(case, "postProcessing", "*", "0", "surfaceFieldValue.dat"))
if dat:
    lines.append("patchIntegrate " + open(dat[0]).read().strip().splitlines()[-1].split()[-1])
open(out, "w").write("\n".join(lines) + "\n")
PY
}
surfacesValues() { fieldValues "$1" "$2" a left a; }
codedValues() { fieldValues "$1" "$2" "U T" inlet T; }
ablValues() {  # case dir, out file: fieldValues, then the patch values and the cloud files per processor
    fieldValues "$1" "$2" "U k epsilon" - - || return 1
    python3 - "$1" "$2" <<'PY'
import glob, os, re, sys
case, out = sys.argv[1], sys.argv[2]
lines = []
for p in sorted(glob.glob(os.path.join(case, "processor*"))):
    proc = os.path.basename(p)
    for f, patch, key in [("U", "inletWind", "value"), ("U", "outlet", "value"), ("k", "inletWind", "value"),
                          ("epsilon", "inletWind", "value")]:
        s = open(os.path.join(p, "0", f)).read()
        i = s.index("boundaryField")
        m = re.search(r"\n    %s\n    \{(.*?)\n    \}" % patch, s[i:], re.S)
        if not m:
            continue
        e = m.group(1)
        k = e.index(key)
        body = e[k:]
        body = body[: body.index(";")]
        nums = re.findall(r"[-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?", body.split("List<", 1)[-1].split(">", 1)[-1])
        if "List<" in body:
            nums = nums[1:]  # (the size)
        lines.append(f"{proc}/{f}/{patch}/{key} " + " ".join(nums))
    for f in ["U", "d", "face", "coordinates", "cell", "faceTri"]:
        s = open(os.path.join(p, "0", "Lagrangian", "cloud", f)).read()
        body = s[s.index("}", s.index("FoamFile")) + 1:]
        types = re.findall(r"\n    (\S+)\n    \{\s*type\s+(\w+);", body)
        empty = "0();" in body or "\n0()" in body
        lines.append(f"{proc}/cloud/{f}:" + ",".join(f"{a}={b}" for a, b in types) + (":empty" if empty else ":?"))
open(out, "a").write("\n".join(lines) + "\n")
PY
}
compareValues() {  # reference name, values file -> 0 when within 1e-12 of OpenFOAM 14's
    python3 - "$REF/$1.gz" "$2" "$1" <<'PY'
import gzip, sys
ref = gzip.open(sys.argv[1], "rt").read().split("\n")
got = open(sys.argv[2]).read().split("\n")
ok = len(ref) == len(got)
d = 0.0
for a, b in zip(ref, got):
    a, b = a.split(), b.split()
    if len(a) != len(b) or a[:1] != b[:1]:
        ok = False
        continue
    d = max([d] + [abs(float(x) - float(y)) for x, y in zip(a[1:], b[1:])])
print(f"  {sys.argv[3]}: max |diff| {d:.2e}")
sys.exit(0 if ok and d <= 1e-12 else 1)
PY
}
zonesMesh() {  # case dir, out dir
    mkdir -p "$2"; (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1 && "${V[@]}" createZones > log.createZones 2>&1) || return 1
    python3 "$HERE/case_bundle.py" "$1" "$2/zones" constant/polyMesh
}
sweepMesh() {  # case dir, out dir
    mkdir -p "$2"; (cd "$1" && "${V[@]}" blockMesh > log.blockMesh 2>&1)
    python3 "$HERE/case_bundle.py" "$1" "$2/sweep" constant/polyMesh
}

rm -rf "$WORK/case"
python3 "$HERE/make_foundation14_mesh_steps_case.py" "$WORK/case"

if [ "${MAKE_REFERENCE:-}" = 1 ]; then
    command -v decomposePar >/dev/null || { echo "OpenFOAM 14 is not sourced"; exit 1; }
    rm -rf "${REF:?}"
    steps "$WORK/case" "$WORK/out"
    mkdir -p "$REF"
    for s in $STEPS; do gzip -9n -c "$WORK/out/$s" > "$REF/$s.gz"; done
    rm -rf "$WORK/sweep"; makeSweep "$WORK/sweep"; sweepMesh "$WORK/sweep" "$WORK/out"
    gzip -9n -c "$WORK/out/sweep" > "$REF/sweep.gz"
    rm -rf "$WORK/zones"; makeZones "$WORK/zones"; zonesMesh "$WORK/zones" "$WORK/out"
    gzip -9n -c "$WORK/out/zones" > "$REF/zones.gz"
    rm -rf "$WORK/surfaces"; makeSurfaces "$WORK/surfaces"; surfacesValues "$WORK/surfaces" "$WORK/out/surfaces"
    gzip -9n -c "$WORK/out/surfaces" > "$REF/surfaces.gz"
    rm -rf "$WORK/coded"; makeCoded "$WORK/coded"; codedValues "$WORK/coded" "$WORK/out/coded"
    gzip -9n -c "$WORK/out/coded" > "$REF/coded.gz"
    rm -rf "$WORK/abl"; makeAbl "$WORK/abl"; ablValues "$WORK/abl" "$WORK/out/abl"
    gzip -9n -c "$WORK/out/abl" > "$REF/abl.gz"
    rm -rf "$WORK/features"; makeFeatures "$WORK/features"; featuresOut "$WORK/features" "$WORK/out/features"
    gzip -9n -c "$WORK/out/features" > "$REF/features.gz"
    rm -rf "$WORK/regionRefine"; makeRegionRefine "$WORK/regionRefine"
    regionRefineOut "$WORK/regionRefine" "$WORK/out/regionRefine"
    gzip -9n -c "$WORK/out/regionRefine" > "$REF/regionRefine.gz"
    rm -rf "$WORK/scaled"; makeScaled "$WORK/scaled"; scaledOut "$WORK/scaled" "$WORK/out/scaled"
    gzip -9n -c "$WORK/out/scaled" > "$REF/scaled.gz"
    rm -rf "$WORK/precision"; makePrecision "$WORK/precision"; precisionOut "$WORK/precision" "$WORK/out/precision"
    gzip -9n -c "$WORK/out/precision" > "$REF/precision.gz"
    echo "reference written to $REF"
    exit 0
fi

compare() {  # out dir -> 0 when every step matches
    local r=0 s
    for s in $STEPS; do
        if cmp -s <(gunzip -c "$REF/$s.gz") "$1/$s"; then
            echo "  $s identical"
        else
            echo "  $s differs from OpenFOAM 14's"; r=1
            diff <(gunzip -c "$REF/$s.gz") "$1/$s" | head -n 20
        fi
    done
    return $r
}

compareSweep() {  # bundle [reference name] -> 0 when topology identical, points within 1e-12
    python3 - "$REF/${2:-sweep}.gz" "$1" <<'PY'
import gzip, re, sys
def files(text):
    out, name = {}, None
    for line in text.splitlines(keepends=True):
        if line.startswith("=== "):
            name = line[4:].strip(); out[name] = []
        elif name:
            out[name].append(line)
    return {k: "".join(v) for k, v in out.items()}
a = files(gzip.open(sys.argv[1], "rt").read()); b = files(open(sys.argv[2]).read())
ok = sorted(a) == sorted(b)
num = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?")
for k in sorted(a):
    if k not in b: continue
    if k.endswith("/points"):
        x = [float(v) for v in num.findall(a[k].split("\n(", 1)[1])]
        y = [float(v) for v in num.findall(b[k].split("\n(", 1)[1])]
        d = max(abs(p - q) for p, q in zip(x, y)) if len(x) == len(y) else float("inf")
        print(f"  sweep points: max |diff| {d:.2e}"); ok &= d <= 1e-12
    elif "polyMesh/" in k and a[k] != b[k]:
        print(f"  sweep {k} differs"); ok = False
sys.exit(0 if ok else 1)
PY
}

fail=0
steps "$WORK/case" "$WORK/out" || { echo "vela failed"; tail -5 "$WORK"/case*/log.*; exit 1; }
if compare "$WORK/out"; then echo "PASS"; else echo "FAIL"; fail=1; fi
rm -rf "$WORK/sweep"; makeSweep "$WORK/sweep"
sweepMesh "$WORK/sweep" "$WORK/out" || { echo "vela blockMesh failed on the sweep case"; tail -5 "$WORK/sweep/log.blockMesh"; exit 1; }
if compareSweep "$WORK/out/sweep"; then echo "PASS sweep faces"; else echo "FAIL sweep faces"; fail=1; fi
rm -rf "$WORK/zones"; makeZones "$WORK/zones"
zonesMesh "$WORK/zones" "$WORK/out" || { echo "vela failed on the zones case"; tail -n 5 "$WORK"/zones/log.*; exit 1; }
if compareSweep "$WORK/out/zones" zones; then echo "PASS createZones #codeDict, print and plane zones across a cyclic"; else echo "FAIL createZones #codeDict, print and plane zones across a cyclic"; fail=1; fi
rm -rf "$WORK/surfaces"; makeSurfaces "$WORK/surfaces"
surfacesValues "$WORK/surfaces" "$WORK/out/surfaces" || { echo "vela failed on the surfaces case"; tail -5 "$WORK"/surfaces/log.*; exit 1; }
if compareValues surfaces "$WORK/out/surfaces"; then echo "PASS surfaces field function"; else echo "FAIL surfaces field function"; fail=1; fi
rm -rf "$WORK/coded"; makeCoded "$WORK/coded"
codedValues "$WORK/coded" "$WORK/out/coded" || { echo "vela failed on the coded case"; tail -5 "$WORK"/coded/log.*; exit 1; }
if compareValues coded "$WORK/out/coded"; then echo "PASS coded field function and #calc"; else echo "FAIL coded field function and #calc"; fail=1; fi
rm -rf "$WORK/abl"; makeAbl "$WORK/abl"
ablValues "$WORK/abl" "$WORK/out/abl" || { echo "vela failed on the abl case"; tail -n 5 "$WORK"/abl/log.*; exit 1; }
rm -rf "$WORK/features"; makeFeatures "$WORK/features"
featuresOut "$WORK/features" "$WORK/out/features" || { echo "vela failed on the features case"; tail -n 5 "$WORK/features/log.surfaceFeatures"; exit 1; }
if cmp -s <(gunzip -c "$REF/features.gz") "$WORK/out/features"; then
    echo "PASS surfaceFeatures nonManifoldEdges no, region edge flat tolerance"
else
    echo "FAIL surfaceFeatures nonManifoldEdges no, region edge flat tolerance"; fail=1
fi
rm -rf "$WORK/regionRefine"; makeRegionRefine "$WORK/regionRefine"
regionRefineOut "$WORK/regionRefine" "$WORK/out/regionRefine" ||
    { echo "vela failed on the regionRefine case"; tail -n 5 "$WORK"/regionRefine/log.*; exit 1; }
if cmp -s <(gunzip -c "$REF/regionRefine.gz") "$WORK/out/regionRefine"; then
    echo "PASS refineMesh -region, hexRef8 in three zones, nested and overlapping (binary)"
else
    echo "FAIL refineMesh -region, hexRef8 in a hemisphere zone (binary)"; fail=1
fi
rm -rf "$WORK/scaled"; makeScaled "$WORK/scaled"
scaledOut "$WORK/scaled" "$WORK/out/scaled" || { echo "vela failed on the scaled case"; tail -n 5 "$WORK"/scaled/log.*; exit 1; }
if cmp -s <(gunzip -c "$REF/scaled.gz") "$WORK/out/scaled"; then
    echo "PASS patch lengths scaled with the points (mapped offset and distance, cyclic separation)"
else
    echo "FAIL patch lengths scaled with the points"; fail=1
fi
rm -rf "$WORK/precision"; makePrecision "$WORK/precision"
precisionOut "$WORK/precision" "$WORK/out/precision" || { echo "vela failed on the precision case"; tail -n 5 "$WORK"/precision/log.*; exit 1; }
if cmp -s <(gunzip -c "$REF/precision.gz") "$WORK/out/precision"; then
    echo "PASS mesh points at max(writePrecision, 15) digits (writePrecision 17)"
else
    echo "FAIL mesh points at max(writePrecision, 15) digits (writePrecision 17)"; fail=1
fi
if compareValues abl "$WORK/out/abl"; then echo "PASS atmospheric boundary layer functions and Lagrangian cloud"; else echo "FAIL atmospheric boundary layer functions and Lagrangian cloud"; fail=1; fi
rm -rf "$WORK/ablControl"; makeAbl "$WORK/ablControl"
sed -i 's/^Cmu 0.087;/Cmu 0.09;/' "$WORK/ablControl/constant/atmosphericBoundaryLayerProperties"
ablValues "$WORK/ablControl" "$WORK/out-control-abl" > /dev/null 2>&1 || true
if compareValues abl "$WORK/out-control-abl" > /dev/null 2>&1; then
    echo "FAIL must-fail control (abl): a changed Cmu still matched"; fail=1
else
    echo "PASS must-fail control (abl)"
fi
echo "== must-fail control (cylinder radius 1% larger)"
rm -rf "$WORK/surfacesControl"; makeSurfaces "$WORK/surfacesControl"
sed -i 's/radius 0.11;/radius 0.1111;/' "$WORK/surfacesControl/0/a"
surfacesValues "$WORK/surfacesControl" "$WORK/out-control-surfaces" > /dev/null 2>&1 || true
if compareValues surfaces "$WORK/out-control-surfaces" > /dev/null 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the cylinder"; fail=1
else
    echo "PASS must-fail control (surfaces)"
fi
echo "== must-fail control (sweep rotation fraction 0.5 for 1)"
rm -rf "$WORK/sweepControl"; makeSweep "$WORK/sweepControl"
sed -i 's/sweep (16 17 21 20) 1/sweep (16 17 21 20) 0.5/' "$WORK/sweepControl/system/blockMeshDict"
sweepMesh "$WORK/sweepControl" "$WORK/out-control" > /dev/null 2>&1 || true
if compareSweep "$WORK/out-control/sweep" > /dev/null 2>&1; then
    echo "must-fail control PASSED: the comparison cannot see the rotation"; fail=1
else
    echo "PASS must-fail control (sweep)"
fi

echo "== must-fail control (wave amplitude 1% larger)"
rm -rf "$WORK/control"
python3 "$HERE/make_foundation14_mesh_steps_case.py" "$WORK/control"
sed -i 's/amplitude 0.7;/amplitude 0.707;/' "$WORK/control/constant/waveProperties"
steps "$WORK/control" "$WORK/out-control" > /dev/null 2>&1 || true
if compare "$WORK/out-control" > "$WORK/control.log"; then
    echo "must-fail control PASSED: the comparison cannot see the wave"; fail=1
else
    echo "PASS must-fail control"
fi

if [ "$fail" = 0 ]; then echo "== foundation14MeshSteps validation: PASS"; else echo "== foundation14MeshSteps validation: FAIL"; exit 1; fi
