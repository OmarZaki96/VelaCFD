#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# A DSMC test case with rotational cyclic patches: a 90 degree sector of an
# annulus (walls at both radii, rotational cyclics on the sides, a
# translational cyclic pair in z), built from the freeSpacePeriodic
# tutorial (gas, models, initial state) and the wall conditions of
# supersonicCorner.
#
# Usage: dsmc_sector_case.py <freeSpacePeriodic> <supersonicCorner> <out case>
import math, os, re, shutil, sys
src, corner, out = sys.argv[1:4]
shutil.rmtree(out, ignore_errors=True)
shutil.copytree(src, out)
for root, dirs, files in os.walk(out):
    os.chmod(root, 0o755)
    for f in files: os.chmod(os.path.join(root, f), 0o644)
r0, r1, h, c = 3, 6, 4, math.cos(math.pi / 4)
bm = f"""FoamFile {{ version 2.0; format ascii; class dictionary; object blockMeshDict; }}
scale 0.01;
vertices ( ({r0} 0 0) ({r1} 0 0) (0 {r1} 0) (0 {r0} 0) ({r0} 0 {h}) ({r1} 0 {h}) (0 {r1} {h}) (0 {r0} {h}) );
blocks ( hex (0 1 2 3 4 5 6 7) (10 12 6) simpleGrading (1 1 1) );
edges ( arc 1 2 ({r1*c} {r1*c} 0) arc 0 3 ({r0*c} {r0*c} 0) arc 5 6 ({r1*c} {r1*c} {h}) arc 4 7 ({r0*c} {r0*c} {h}) );
boundary (
 walls {{ type wall; faces ((0 4 7 3) (1 2 6 5)); }}
 side0 {{ type cyclic; neighbourPatch side1; transform rotational; rotationAxis (0 0 1); rotationCentre (0 0 0); faces ((0 1 5 4)); }}
 side1 {{ type cyclic; neighbourPatch side0; transform rotational; rotationAxis (0 0 1); rotationCentre (0 0 0); faces ((3 7 6 2)); }}
 z0 {{ type cyclic; neighbourPatch z1; faces ((0 3 2 1)); }}
 z1 {{ type cyclic; neighbourPatch z0; faces ((4 5 6 7)); }}
);
"""
open(f"{out}/system/blockMeshDict", "w").write(bm)
for name in os.listdir(f"{out}/0"):
    p = f"{out}/0/{name}"
    s = open(p).read()
    cs = open(f"{corner}/0/{name}").read()
    m = re.search(r"\n\s*walls\s*\{[^}]*\}", cs)
    wall = m.group(0) if m else "\n    walls { type zeroGradient; }"
    head = s[: s.index("boundaryField")]
    body = "boundaryField\n{" + wall + "\n    \"(side0|side1|z0|z1)\" { type cyclic; }\n}\n"
    open(p, "w").write(head + body)
