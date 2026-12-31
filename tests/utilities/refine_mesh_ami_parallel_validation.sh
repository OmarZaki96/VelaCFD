#!/usr/bin/env bash
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Validation gate of refineMesh on a mesh with cyclicAMI patches (refined
# like boundary faces: cyclicAMI is not a coupled patch) and of
# `refineMesh -parallel`, against OpenFOAM:
#   - serial: a graded 6x4x2 box whose x ends are a translational cyclicAMI
#     pair, `refineMesh -overwrite` (all cells, all directions); points,
#     faces, owner, neighbour and boundary must hold the same tokens;
#   - parallel: the same box decomposed into 2 (simple 1 2 1), `refineMesh
#     -overwrite -parallel`; Vela refines the merged case and decomposes it
#     again by parent cell, so the processor meshes are compared as
#     geometry: the same boundary and neighbour files, the same sorted face
#     centres (1e-12) and the same sorted points;
#   - parallel from the processor meshes alone (no undecomposed mesh), ASCII
#     at writePrecision 6: Vela merges them first and must not stop on its
#     merge tolerance (OpenFOAM's own -parallel run never merges); the same
#     counts (points, cells, faces, each patch's faces) as OpenFOAM's
#     parallel run (the merged case numbers faces its own way).
# Must-fail control: the serial reference against a refinement in x only.
#
# Usage: source <OpenFOAM>/etc/bashrc; tests/utilities/refine_mesh_ami_parallel_validation.sh <build-dir> [work-dir]

set -eo pipefail
trap 'echo "refine_mesh_ami_parallel_validation.sh: failed at line $LINENO" >&2' ERR

BUILD=$(cd "${1:?usage: refine_mesh_ami_parallel_validation.sh <build-dir> [work-dir]}" && pwd)
WORK=${2:-$(mktemp -d)}
mkdir -p "$WORK"
WORK=$(cd "$WORK" && pwd)
V="$BUILD/vela"
[ -x "$V" ] || { echo "missing $V"; exit 1; }
command -v refineMesh >/dev/null || { echo "OpenFOAM is not sourced (refineMesh not found)"; exit 1; }
MPIRUN=(mpirun -np 2)
if [ "$(id -u)" = 0 ]; then MPIRUN=(mpirun --allow-run-as-root --oversubscribe -np 2); fi

C="$WORK/case"
rm -rf "${WORK:?}/case" "${WORK:?}/of" "${WORK:?}/vela" "${WORK:?}/ofPar" "${WORK:?}/velaPar" "${WORK:?}/velaX" "${WORK:?}/velaAscii6"
mkdir -p "$C/system" "$C/constant"
cat > "$C/system/controlDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application refineMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1;
writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 17; timePrecision 6; runTimeModifiable false;
EOF
cat > "$C/system/blockMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }
vertices ( (0 0 0) (1 0 0) (1 0.6 0) (0 0.6 0) (0 0 0.3) (1 0 0.3) (1 0.6 0.3) (0 0.6 0.3) );
blocks ( hex (0 1 2 3 4 5 6 7) (6 4 2) simpleGrading (2 1 1) );
boundary
(
    left { type patch; faces ((0 4 7 3)); }
    right { type patch; faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }
);
EOF
cat > "$C/system/createPatchDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }
pointSync false;
patches
(
    { name leftAMI; patchInfo { type cyclicAMI; neighbourPatch rightAMI; transform translational;
      separationVector (1 0 0); } constructFrom patches; patches (left); }
    { name rightAMI; patchInfo { type cyclicAMI; neighbourPatch leftAMI; transform translational;
      separationVector (-1 0 0); } constructFrom patches; patches (right); }
);
EOF
cat > "$C/system/decomposeParDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 2; method simple; coeffs { n (1 2 1); }
EOF
(cd "$C" && blockMesh > log.blockMesh 2>&1 && createPatch -overwrite > log.createPatch 2>&1)
for d in of vela ofPar velaPar velaX velaAscii6; do cp -r "$C" "$WORK/$d"; done

(cd "$WORK/of" && refineMesh -overwrite > log.refineMesh 2>&1)
(cd "$WORK/vela" && "$V" refineMesh -overwrite > log.refineMesh 2>&1)
(cd "$WORK/ofPar" && decomposePar > log.decomposePar 2>&1 &&
    "${MPIRUN[@]}" refineMesh -overwrite -parallel > log.refineMesh 2>&1)
(cd "$WORK/velaPar" && "$V" decomposePar > log.decomposePar 2>&1 &&
    "${MPIRUN[@]}" "$V" refineMesh -overwrite -parallel > log.refineMesh 2>&1)
(cd "$WORK/velaAscii6" && sed -i 's/writePrecision 17;/writePrecision 6;/' system/controlDict &&
    "$V" decomposePar > log.decomposePar 2>&1 && rm -rf constant/polyMesh &&
    "${MPIRUN[@]}" "$V" refineMesh -overwrite -parallel > log.refineMesh 2>&1) || true
cat > "$WORK/velaX/system/refineMeshDict" <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object refineMeshDict; }
set c0; coordinateSystem global; globalCoeffs { tan1 (1 0 0); tan2 (0 1 0); }
directions (tan1); useHexTopology no; geometricCut no; writeMesh false;
EOF
# (refinement in x only: the cell set of all cells, made here as a file)
python3 - "$WORK/velaX" <<'PY'
import os, re, sys
c = sys.argv[1]
owner = open(os.path.join(c, "constant/polyMesh/owner")).read()
n = int(re.search(r"nCells:\s*(\d+)", owner).group(1))
os.makedirs(os.path.join(c, "constant/polyMesh/sets"), exist_ok=True)
with open(os.path.join(c, "constant/polyMesh/sets/c0"), "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class cellSet; object c0; }\n%d\n(\n" % n)
    f.write("".join("%d\n" % i for i in range(n)))
    f.write(")\n")
PY
(cd "$WORK/velaX" && "$V" refineMesh -overwrite -dict system/refineMeshDict > log.refineMesh 2>&1)

tokens() {  # file: the tokens after the header (no note/location lines)
    sed -n '/^FoamFile/,$p' "$1" | sed '/^FoamFile/,/^}/d' | tr -s ' \n\t' '\n'
}
fail=0
sameMesh() {  # dirA dirB
    local f ok=0
    for f in points faces owner neighbour boundary; do
        cmp -s <(tokens "$1/constant/polyMesh/$f") <(tokens "$2/constant/polyMesh/$f") || ok=1
    done
    return $ok
}
if sameMesh "$WORK/vela" "$WORK/of"; then echo "PASS: serial refineMesh with cyclicAMI = OpenFOAM"; else
    echo "FAIL: serial refineMesh with cyclicAMI differs from OpenFOAM"
    fail=1
fi
geom() {  # polyMesh dir: sorted points and face centres, 12 digits
    python3 - "$1" <<'PY'
import re, sys
d = sys.argv[1]
def body(name):
    s = open(f"{d}/{name}").read()
    s = s[s.index("}", s.index("FoamFile")) + 1 :]
    return s
num = r"([-+0-9.eE]+)"
pts = [tuple(map(float, m.groups())) for m in re.finditer(r"\(%s %s %s\)" % (num, num, num), body("points"))]
if not pts:
    sys.exit(f"{d}/points: no points read")
faces = [list(map(int, m.group(1).split())) for m in re.finditer(r"\d+\(([\d\s]+)\)", body("faces"))]
fc = []
for f in faces:
    fc.append(tuple(round(sum(pts[i][k] for i in f) / len(f), 12) + 0.0 for k in range(3)))
print(len(pts), len(faces))
for p in sorted(tuple(round(x, 12) + 0.0 for x in p) for p in pts):
    print("p", *p)
for c in sorted(fc):
    print("f", *c)
PY
}
for p in 0 1; do
    a="$WORK/velaPar/processor$p/constant/polyMesh"
    b="$WORK/ofPar/processor$p/constant/polyMesh"
    geom "$a" > "$WORK/geomVela$p"
    geom "$b" > "$WORK/geomOF$p"
    if cmp -s <(tokens "$a/boundary") <(tokens "$b/boundary") && cmp -s <(tokens "$a/neighbour") <(tokens "$b/neighbour") &&
        cmp -s "$WORK/geomVela$p" "$WORK/geomOF$p"; then
        echo "PASS: refineMesh -parallel processor$p = OpenFOAM (boundary, neighbour, geometry)"
    else
        echo "FAIL: refineMesh -parallel processor$p differs from OpenFOAM"
        fail=1
    fi
done
counts() {  # polyMesh dir: the owner note and each patch's name and size
    grep -o 'nPoints:[0-9]* *nCells:[0-9]* *nFaces:[0-9]* *nInternalFaces:[0-9]*' "$1/owner"
    tokens "$1/boundary" | awk '/^[A-Za-z]/ && prev == "" {} {prev = $0} $0 == "nFaces" {getline; print}'
}
for p in 0 1; do
    a="$WORK/velaAscii6/processor$p/constant/polyMesh"
    b="$WORK/ofPar/processor$p/constant/polyMesh"
    if [ -f "$a/owner" ] && cmp -s <(counts "$a") <(counts "$b"); then
        echo "PASS: refineMesh -parallel from ASCII-6 processor meshes, processor$p (mesh and patch sizes)"
    else
        echo "FAIL: refineMesh -parallel from ASCII-6 processor meshes, processor$p"
        tail -3 "$WORK/velaAscii6/log.refineMesh"
        fail=1
    fi
done
if sameMesh "$WORK/velaX" "$WORK/of"; then
    echo "FAIL: control (refinement in x only) matched the reference"
    fail=1
else
    echo "PASS: control (refinement in x only) differs from the reference"
fi
[ "$fail" = 0 ] && echo "All refineMesh cyclicAMI/-parallel checks passed." || { echo "gate FAILED"; exit 1; }
