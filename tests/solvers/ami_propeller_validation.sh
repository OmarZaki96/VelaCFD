#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of the cyclicAMI weights on a snapped mesh: the
# pimpleFoam/RAS/propeller tutorial meshed by OpenFOAM (blockMesh,
# snappyHexMesh, createPatch: about 526,000 cells, 18,496 and 18,720 faces
# on the two AMI sides, both slightly non-planar, with gaps between the
# sides and sharp edges where the cylinder meets its end caps). The
# AMIWeights function object of VelaCFD and of OpenFOAM v1912 on the
# initial mesh must agree to 1e-12: the minimum, maximum and average weight
# sums and neighbour counts of both sides. They only agree if VelaCFD walks
# the faces as v1912's faceAreaWeightAMI does (advancing front, seeds,
# the 89 degree neighbour rule and the restart of source faces covered
# less than half, which leaves their partial overlaps counted twice: the
# source weight sums reach 1.015) and intersects them as faceAreaIntersect
# does.
#
# Must-fail control: the rotating zone of the VelaCFD copy turned by 1e-3
# radians about the propeller axis; the comparison must FAIL.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/solvers/ami_propeller_validation.sh <build-dir> [work-dir]

set -eo pipefail

HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
BUILD=$(cd "${1:?usage: ami_propeller_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
command -v snappyHexMesh >/dev/null || { echo "OpenFOAM is not sourced (snappyHexMesh not found)"; exit 1; }
[ -x "$BUILD/vela" ] || { echo "missing $BUILD/vela"; exit 1; }
COMPARE="$HERE/../functionObjects/compare_postprocessing.py"

TUT=""
for d in "${FOAM_TUTORIALS:-}" /usr/share/doc/openfoam-examples/examples /usr/share/openfoam/tutorials; do
    if [ -n "$d" ] && [ -d "$d/incompressible/pimpleFoam/RAS/propeller" ]; then TUT=$d; break; fi
done
[ -n "$TUT" ] || { echo "OpenFOAM tutorials not found (set FOAM_TUTORIALS)"; exit 1; }
echo "== OpenFOAM: $(command -v pimpleFoam), tutorials: $TUT, work dir: $WORK"

# OpenFOAM v1912 as packaged for Ubuntu aborts when a case has function
# objects (dictionary::digest() fails on its SHA1 stream): a small
# LD_PRELOAD library returns a fixed digest.
mkdir -p "$WORK/shim"
printf '%s\n' '#include <string.h>' \
    'void* _ZNK4Foam10dictionary6digestEv(void* ret, const void* self) { (void)self; memset(ret, 0, 20); return ret; }' \
    > "$WORK/shim/digest.c"
cc -shared -fPIC -O2 -o "$WORK/shim/libdigest.so" "$WORK/shim/digest.c"
PRELOAD="$WORK/shim/libdigest.so"

c="$WORK/propeller"
rm -rf "$c"
cp -r "$TUT/incompressible/pimpleFoam/RAS/propeller" "$c"
chmod -R u+w "$c"
cp "$TUT/resources/geometry/propellerTip.obj.gz" "$c/constant/triSurface/"
foamDictionary -entry writeFormat -set ascii "$c/system/controlDict" >/dev/null
step() {  # log-name command...
    local l=$1
    shift
    (cd "$c" && "$@" > "log.$l" 2>&1) || { echo "$l failed"; tail "$c/log.$l"; exit 1; }
}
step blockMesh blockMesh
step surfaceFeatureExtract surfaceFeatureExtract
step snappyHexMesh snappyHexMesh -overwrite
step renumberMesh renumberMesh -overwrite
rm -rf "$c/0"
step topoSet topoSet -dict system/createInletOutletSets.topoSetDict
step createPatch createPatch -overwrite
cp -r "$c/0.orig" "$c/0"
python3 - "$c/system/controlDict" <<'PY'
import re, sys
p = sys.argv[1]
s = open(p).read()
s = re.sub(r"\nfunctions\s*\{.*\}\s*\n", "\n", s, flags=re.S)
s += """
functions
{
    AMIWeights
    {
        type            AMIWeights;
        libs            (fieldFunctionObjects);
        writeControl    timeStep;
        writeFields     no;
    }
}
"""
open(p, "w").write(s)
PY
v="${c}_vela"
rm -rf "$v" "${v}_control"
cp -r "$c" "$v"
cp -r "$c" "${v}_control"
(cd "$c" && LD_PRELOAD="$PRELOAD" pimpleFoam -postProcess -time 0 > log.postProcess 2>&1) ||
    { echo "pimpleFoam -postProcess failed"; tail "$c/log.postProcess"; exit 1; }

fail=0
echo "== propeller AMIWeights"
"$BUILD/vela" -postProcess -time 0 -strict -case "$v" > "$v/log.vela" 2>&1 ||
    { echo "  vela failed"; tail "$v/log.vela"; exit 1; }
python3 "$COMPARE" "$v" "$c" 1e-12 || fail=1

# Must-fail control: the points of the rotating cell zone turned by 1e-3
# rad about the y axis (as the solver's rotatingMotion would).
python3 - "${v}_control/constant/polyMesh" <<'PY'
import math, re, sys
d = sys.argv[1]
def body(name):
    s = open(f"{d}/{name}").read()
    s = s[s.index("FoamFile"):]
    s = s[s.index("}") + 1:]
    return s
def labels(name):
    s = body(name)
    m = re.search(r"(\d+)\s*\(", s)
    return [int(x) for x in s[m.end():s.rindex(")")].split()]
owner, neigh = labels("owner"), labels("neighbour")
fs = body("faces")
m = re.search(r"(\d+)\s*\(", fs)
faces = [[int(x) for x in f.split()] for f in re.findall(r"\d+\(([^()]*)\)", fs[m.end():])]
zs = body("cellZones")
z = zs[zs.index("innerCylinderSmall"):]
z = z[z.index("cellLabels"):]
m = re.search(r"(\d+)\s*\(", z)
zone = set(int(x) for x in z[m.end():z.index(")")].split())
moved = set()
for f, pts in enumerate(faces):
    if owner[f] in zone or (f < len(neigh) and neigh[f] in zone):
        moved.update(pts)
p = open(f"{d}/points").read()
head, rest = p[:p.index("FoamFile")], p[p.index("FoamFile"):]
hdr = rest[:rest.index("}") + 1]
tail = rest[rest.index("}") + 1:]
m = re.search(r"(\d+)\s*\(", tail)
pts = re.findall(r"\(([^()]*)\)", tail[m.end():])
a = 1e-3
c, s = math.cos(a), math.sin(a)
out = []
for i, t in enumerate(pts):
    x, y, zc = (float(v) for v in t.split())
    if i in moved:
        x, zc = c * x + s * zc, -s * x + c * zc
    out.append(f"({x!r} {y!r} {zc!r})")
open(f"{d}/points", "w").write(head + hdr + "\n\n" + str(len(out)) + "\n(\n" + "\n".join(out) + "\n)\n")
print(f"  control: {len(moved)} points of innerCylinderSmall turned by {a} rad")
PY
"$BUILD/vela" -postProcess -time 0 -strict -case "${v}_control" > "${v}_control/log.vela" 2>&1 ||
    { echo "  control: vela failed"; tail "${v}_control/log.vela"; fail=1; }
if python3 "$COMPARE" "${v}_control" "$c" 1e-12 > "${v}_control/compare.txt"; then
    echo "  must-fail control: PASSED the comparison, so the gate cannot see the rotated zone"
    cat "${v}_control/compare.txt"; fail=1
else
    echo "  must-fail control: detected (as required)"
fi

if [ "$fail" -ne 0 ]; then
    echo "== FAILED"
    exit 1
fi
echo "== AMI propeller validation passed"
