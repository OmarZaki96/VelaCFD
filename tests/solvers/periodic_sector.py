#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# blockMeshDict of a 20-degree annular sector (axis x, radii 1 to 2) in two
# axial blocks: a stator (x 0..1) and a rotor (x 1..2) turned by <offset>
# degrees. Each block has its own rotational cyclic pair, and the two blocks
# meet on a cyclicPeriodicAMI pair (ami0/ami1) whose periodic patch is the
# stator's cyclic: the rotor's face covers the stator's only through its
# periodic images.
#   periodic_sector.py <case-dir> <offset-degrees> <rotor cell zone name>
import math
import os
import sys

out, offset, zone = sys.argv[1], float(sys.argv[2]), sys.argv[3]
nx, nr, nt = 8, 6, 10
r1, r2, sector = 1.0, 2.0, 20.0


def point(x, r, t):
    t = math.radians(t)
    return (x, r * math.cos(t), r * math.sin(t))


verts = []


def block(x0, x1, t0):
    first = len(verts)
    for t in (t0, t0 + sector):
        verts.extend([point(x0, r1, t), point(x1, r1, t), point(x1, r2, t), point(x0, r2, t)])
    return first, t0


def arcs(b):
    first, t0 = b
    tm = t0 + sector / 2
    rs = [r1, r1, r2, r2]
    return ["arc %d %d (%r %r %r)" % ((first + i, first + 4 + i) + point(verts[first + i][0], rs[i], tm))
            for i in range(4)]


def face(b, *ids):
    return "(" + " ".join(str(b[0] + i) for i in ids) + ")"


stator = block(0, 1, 0.0)
rotor = block(1, 2, offset)
cyc = "transform rotational; rotationAxis (1 0 0); rotationCentre (0 0 0); matchTolerance 1e-4;"
ami = "type cyclicPeriodicAMI; periodicPatch cycA0; matchTolerance 1e-4;"
s = "FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\nscale 1;\n"
s += "vertices (\n" + "\n".join("(%r %r %r)" % v for v in verts) + "\n);\n"
s += "blocks (\n"
s += "hex (%s) stator (%d %d %d) simpleGrading (1 1 1)\n" % (" ".join(str(i) for i in range(8)), nx, nr, nt)
s += "hex (%s) %s (%d %d %d) simpleGrading (1 1 1)\n);\n" % (" ".join(str(8 + i) for i in range(8)), zone, nx, nr, nt)
s += "edges (\n" + "\n".join(arcs(stator) + arcs(rotor)) + "\n);\n"
s += "boundary (\n"
s += "inlet { type patch; faces (%s); }\n" % face(stator, 0, 3, 7, 4)
s += "outlet { type patch; faces (%s); }\n" % face(rotor, 1, 5, 6, 2)
s += "statorWalls { type wall; faces (%s %s); }\n" % (face(stator, 0, 4, 5, 1), face(stator, 3, 2, 6, 7))
s += "rotorWalls { type wall; faces (%s %s); }\n" % (face(rotor, 0, 4, 5, 1), face(rotor, 3, 2, 6, 7))
s += "cycA0 { type cyclic; neighbourPatch cycA1; %s faces (%s); }\n" % (cyc, face(stator, 0, 1, 2, 3))
s += "cycA1 { type cyclic; neighbourPatch cycA0; %s faces (%s); }\n" % (cyc, face(stator, 4, 7, 6, 5))
s += "cycB0 { type cyclic; neighbourPatch cycB1; %s faces (%s); }\n" % (cyc, face(rotor, 0, 1, 2, 3))
s += "cycB1 { type cyclic; neighbourPatch cycB0; %s faces (%s); }\n" % (cyc, face(rotor, 4, 7, 6, 5))
s += "ami0 { %s neighbourPatch ami1; faces (%s); }\n" % (ami, face(stator, 1, 5, 6, 2))
s += "ami1 { %s neighbourPatch ami0; faces (%s); }\n" % (ami, face(rotor, 0, 3, 7, 4))
s += ");\n"
os.makedirs(out + "/system", exist_ok=True)
with open(out + "/system/blockMeshDict", "w") as f:
    f.write(s)
