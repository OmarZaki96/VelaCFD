#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Writes constant/polyMesh/faceZones of the hopper case for the decomposed
facePostProcessing check: `plane`, the internal faces of the horizontal grid
line through y = 0.1518 (parcels fall through it), and `split`, the internal
faces that become processor0's processor-boundary faces in a decomposition
already made (its faceProcAddressing and neighbour files).

Usage: hopper_face_zones.py <case> <processor0-polyMesh-dir>
"""
import re
import sys


def body(path):
    text = open(path).read()
    i = text.index("}")
    j = text.index("(", i)
    return text[j:]


def main():
    case, proc0 = sys.argv[1], sys.argv[2]
    mesh = case + "/constant/polyMesh"
    points = [tuple(map(float, s.split())) for s in re.findall(r"\(([^()]+)\)", body(mesh + "/points")[1:])]
    faces = [list(map(int, s.split())) for s in re.findall(r"\d+\(([^()]+)\)", body(mesh + "/faces"))]
    nInternal = len(re.findall(r"\d+", body(mesh + "/neighbour")))
    plane = []
    for k in range(nInternal):
        ys = [points[v][1] for v in faces[k]]
        if 0.1512 < sum(ys) / len(ys) < 0.1524 and max(ys) - min(ys) < 1e-6:
            plane.append(k)
    addr = [int(x) for x in re.findall(r"-?\d+", body(proc0 + "/faceProcAddressing"))]
    n0 = len(re.findall(r"\d+", body(proc0 + "/neighbour")))
    split = sorted(abs(a) - 1 for a in addr[n0:] if abs(a) - 1 < nInternal)
    with open(mesh + "/faceZones", "w") as out:
        out.write("FoamFile { version 2.0; format ascii; class regIOobject; "
                  "location \"constant/polyMesh\"; object faceZones; }\n2\n(\n")
        for name, labels in (("plane", plane), ("split", split)):
            out.write("%s\n{\n    type faceZone;\n    faceLabels List<label> %d(%s);\n"
                      "    flipMap List<bool> %d(%s);\n}\n"
                      % (name, len(labels), " ".join(map(str, labels)), len(labels), " ".join("0" * len(labels))))
        out.write(")\n")
    print("faceZones: plane %d faces, split %d faces" % (len(plane), len(split)))
    if not plane or not split:
        sys.exit("hopper_face_zones.py: empty zone")


if __name__ == "__main__":
    main()
