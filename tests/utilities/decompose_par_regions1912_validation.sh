#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# `vela decomposePar` and `vela reconstructPar` with -allRegions and
# -region on an OpenFOAM v1912 two-region case, against OpenFOAM v1912's
# own decomposePar: a fluid (U, p, T) and a solid (T) box made by
# `blockMesh -region`, constant/regionProperties, a decomposeParDict per
# region in system/<region>/ (fluid simple (2 1 1), solid simple (1 2 1)).
#
#   allRegions  decomposePar -allRegions: every processor mesh file and
#               field of both regions equal to OpenFOAM's (numbers to
#               1e-12, words exactly, file headers ignored)
#   region      decomposePar -region solid on its own, the same
#   reconstruct reconstructPar -allRegions -latestTime of the decomposed
#               start time copied to a later time: both regions' fields
#               equal to the undecomposed ones
#
# Must-fail control: the solid's decomposeParDict with n (2 1 1) must
# FAIL the comparison.
#
# Usage: source <OpenFOAM v1912>/etc/bashrc; tests/utilities/decompose_par_regions1912_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "decompose_par_regions1912_validation.sh: failed at line $LINENO" >&2' ERR

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: decompose_par_regions1912_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
command -v decomposePar >/dev/null || { echo "OpenFOAM is not sourced (decomposePar not found)"; exit 1; }

H() { printf 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' "$1" "$2"; }

make_case() {  # dir
    local c=$1
    rm -rf "$c"
    mkdir -p "$c/system/fluid" "$c/system/solid" "$c/constant" "$c/0/fluid" "$c/0/solid"
    { H dictionary controlDict
      echo "application chtMultiRegionFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1;"
      echo "deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 12;"
      echo "writeCompression off; timeFormat general; timePrecision 6; runTimeModifiable false;"; } > "$c/system/controlDict"
    for f in fvSchemes fvSolution; do H dictionary $f > "$c/system/$f"; done
    { H dictionary regionProperties; echo "regions ( fluid (fluid) solid (solid) );"; } > "$c/constant/regionProperties"
    # fluid: x 0..1, solid: x 1..1.5 (5 cells), both 8 x 6 x 2 cells in y, z
    for r in fluid solid; do
        local x0=0 x1=1 nx=10
        [ $r = solid ] && x0=1 && x1=1.5 && nx=5
        { H dictionary blockMeshDict
          echo "vertices ( ($x0 0 0) ($x1 0 0) ($x1 0.8 0) ($x0 0.8 0) ($x0 0 0.2) ($x1 0 0.2) ($x1 0.8 0.2) ($x0 0.8 0.2) );"
          echo "blocks ( hex (0 1 2 3 4 5 6 7) ($nx 8 2) simpleGrading (1 1.5 1) );"
          echo "boundary ( left { type wall; faces ((0 4 7 3)); } right { type wall; faces ((1 2 6 5)); }"
          echo "  sides { type patch; faces ((0 1 5 4) (3 7 6 2)); } frontBack { type empty; faces ((0 3 2 1) (4 5 6 7)); } );"; } \
            > "$c/system/$r/blockMeshDict"
        H dictionary fvSchemes > "$c/system/$r/fvSchemes"
        H dictionary fvSolution > "$c/system/$r/fvSolution"
    done
    { H dictionary decomposeParDict; echo "numberOfSubdomains 2; method simple; simpleCoeffs { n (2 1 1); delta 0.001; }"; } \
        > "$c/system/fluid/decomposeParDict"
    { H dictionary decomposeParDict; echo "numberOfSubdomains 2; method simple; simpleCoeffs { n (1 2 1); delta 0.001; }"; } \
        > "$c/system/solid/decomposeParDict"
    cp "$c/system/fluid/decomposeParDict" "$c/system/decomposeParDict"
    local T='left { type fixedValue; value uniform 350; } right { type zeroGradient; }
    sides { type mixed; refValue uniform 300; refGradient uniform 0; valueFraction uniform 0.5; value uniform 300; }
    frontBack { type empty; }'
    for r in fluid solid; do
        { H volScalarField T; echo "dimensions [0 0 0 1 0 0 0]; internalField uniform 300;"
          echo "boundaryField { $T }"; } > "$c/0/$r/T"
    done
    { H volVectorField U; echo "dimensions [0 1 -1 0 0 0 0]; internalField uniform (0.1 0 0);"
      echo "boundaryField { left { type fixedValue; value uniform (0.1 0 0); } right { type noSlip; }"
      echo "  sides { type slip; } frontBack { type empty; } }"; } > "$c/0/fluid/U"
    { H volScalarField p; echo "dimensions [1 -1 -2 0 0 0 0]; internalField uniform 1e5;"
      echo "boundaryField { left { type zeroGradient; } right { type fixedValue; value uniform 1e5; }"
      echo "  sides { type zeroGradient; } frontBack { type empty; } }"; } > "$c/0/fluid/p"
    for r in fluid solid; do (cd "$c" && blockMesh -region $r > log.blockMesh.$r 2>&1); done
    # A nonuniform field: T from setFields-like per-cell values.
    python3 - "$c" << 'EOF'
import sys, re, os
c = sys.argv[1]
for r in ("fluid", "solid"):
    owner = open(os.path.join(c, "constant", r, "polyMesh", "owner")).read()
    n = int(re.search(r"nCells:\s*(\d+)", owner).group(1))
    p = os.path.join(c, "0", r, "T")
    s = open(p).read()
    vals = " ".join("%.12g" % (300 + 0.37 * i + (7.5 if r == "solid" else 0)) for i in range(n))
    s = s.replace("internalField uniform 300;", "internalField nonuniform List<scalar> %d(%s);" % (n, vals))
    open(p, "w").write(s)
# The solid's left wall mapped to the fluid's right one with per-face
# offsets (as extrudeToRegionMesh writes them): the solid's split in y
# cuts the patch, so each processor must get its own faces' offsets.
p = os.path.join(c, "constant", "solid", "polyMesh", "boundary")
s = open(p).read()
i = s.index("\n    left\n")
j = s.index("\n    }", i)
n = int(re.search(r"nFaces\s+(\d+)", s[i:j]).group(1))
offs = "\n".join("(%.12g 0 %.12g)" % (1e-3 * (k + 1), -2e-4 * k) for k in range(n))
e = s[i:j].replace("type            wall;", "type            mappedWall;")
e += ("\n        sampleMode      nearestPatchFace;\n        sampleRegion    fluid;\n        samplePatch     right;"
      "\n        offsetMode      nonuniform;\n        offsets         nonuniform List<vector> %d\n(\n%s\n)\n;" % (n, offs))
open(p, "w").write(s[:i] + e + s[j:])
EOF
}

compare() {  # dirA dirB -> 0 when every file under processor*/ matches
    python3 - "$1" "$2" << 'EOF'
import sys, os, re
a, b = sys.argv[1], sys.argv[2]
def toks(p):
    s = open(p).read()
    s = re.sub(r"/\*.*?\*/", " ", s, flags=re.S)
    s = re.sub(r"//[^\n]*", " ", s)
    s = re.sub(r"FoamFile\s*\{[^}]*\}", " ", s, count=1)
    return re.findall(r"[(){};\[\]]|[^\s(){};\[\]]+", s)
def num(t):
    try: return float(t)
    except ValueError: return None
bad = 0; n = 0
for root, _, files in os.walk(a):
    rel = os.path.relpath(root, a)
    if not rel.startswith("processor"): continue
    for f in files:
        pa, pb = os.path.join(root, f), os.path.join(b, rel, f)
        if f.startswith("log") or "uniform" in rel.split(os.sep): continue
        n += 1
        if not os.path.exists(pb): print("  missing in VelaCFD:", os.path.join(rel, f)); bad += 1; continue
        ta, tb = toks(pa), toks(pb)
        ok = len(ta) == len(tb)
        if ok:
            for x, y in zip(ta, tb):
                fx, fy = num(x), num(y)
                if fx is not None and fy is not None:
                    if abs(fx - fy) > 1e-12 * max(1.0, abs(fx)): ok = False; break
                elif x != y: ok = False; break
        if not ok: print("  differs:", os.path.join(rel, f)); bad += 1
for root, _, files in os.walk(b):
    rel = os.path.relpath(root, b)
    if not rel.startswith("processor"): continue
    for f in files:
        if f.startswith("log") or "uniform" in rel.split(os.sep): continue
        if not os.path.exists(os.path.join(a, rel, f)): print("  extra in VelaCFD:", os.path.join(rel, f)); bad += 1
print("  %d files compared, %d differ" % (n, bad))
sys.exit(1 if bad or n == 0 else 0)
EOF
}

fail=0
base="$WORK/base"; make_case "$base"

echo "== allRegions"
rm -rf "$WORK/of" "$WORK/vela"; cp -r "$base" "$WORK/of"; cp -r "$base" "$WORK/vela"
(cd "$WORK/of" && decomposePar -allRegions > log.decomposePar 2>&1) || { echo "OpenFOAM decomposePar failed"; exit 1; }
(cd "$WORK/vela" && "$BUILD/vela" decomposePar -allRegions > log.decomposePar 2>&1) || { echo "vela decomposePar failed"; tail "$WORK/vela/log.decomposePar"; exit 1; }
compare "$WORK/of" "$WORK/vela" || fail=1

echo "== region (-region solid)"
rm -rf "$WORK/ofr" "$WORK/velar"; cp -r "$base" "$WORK/ofr"; cp -r "$base" "$WORK/velar"
(cd "$WORK/ofr" && decomposePar -region solid > log.decomposePar 2>&1) || { echo "OpenFOAM decomposePar -region failed"; exit 1; }
(cd "$WORK/velar" && "$BUILD/vela" decomposePar -region solid > log.decomposePar 2>&1) || { echo "vela decomposePar -region failed"; tail "$WORK/velar/log.decomposePar"; exit 1; }
compare "$WORK/ofr" "$WORK/velar" || fail=1

echo "== reconstruct (-allRegions -latestTime)"
for p in "$WORK/vela"/processor*; do cp -r "$p/0" "$p/1"; done
(cd "$WORK/vela" && "$BUILD/vela" reconstructPar -allRegions -latestTime > log.reconstructPar 2>&1) || { echo "vela reconstructPar failed"; tail "$WORK/vela/log.reconstructPar"; exit 1; }
for f in fluid/T fluid/U fluid/p solid/T; do
    python3 "$HERE/../solvers/compare_fields.py" "$WORK/vela/1/${f%/*}" "$base/0/${f%/*}" 1e-12 "${f#*/}" > "$WORK/rc.txt" || { cat "$WORK/rc.txt"; fail=1; }
done
[ "$fail" = 0 ] && echo "  both regions' fields reconstructed"

echo "== must-fail control (solid split (2 1 1))"
rm -rf "$WORK/ctl"; cp -r "$base" "$WORK/ctl"
sed -i 's/n (1 2 1)/n (2 1 1)/' "$WORK/ctl/system/solid/decomposeParDict"
(cd "$WORK/ctl" && "$BUILD/vela" decomposePar -allRegions > log.decomposePar 2>&1) || { echo "vela control run failed"; exit 1; }
if compare "$WORK/of" "$WORK/ctl" > "$WORK/ctl.txt"; then
    echo "  must-fail control: PASSED the comparison"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" = 0 ]; then echo "== v1912 multi-region decomposePar/reconstructPar: PASS"; else echo "== FAILED"; exit 1; fi
