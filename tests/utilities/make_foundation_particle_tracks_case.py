#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Clouds for the OpenFOAM 13 particleTracks gate.

Usage: make_foundation_particle_tracks_case.py <case> [mesh|clouds] [shift]

"mesh" writes an OpenFOAM 13 case (foamRun controlDict, blockMesh of a
6x5x4 box, system/particleTracksDict); after blockMesh, "clouds" writes a
cloud at three times in OpenFOAM 13's layout: barycentric positions
(class IOPosition), origId and origProcId, with parcels from two origin
processors, some leaving and some injected later. shift (default 0)
moves the first coordinate weight of every parcel at the last time (the
gate's must-fail control).
"""
import os
import random
import re
import sys

HEADER = """FoamFile
{{
    format      ascii;
    class       {cls};
    location    "{loc}";
    object      {obj};
}}
"""


def write(path, cls, loc, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(HEADER.format(cls=cls, loc=loc, obj=obj) + body)


def mesh(case):
    write(f"{case}/system/controlDict", "dictionary", "system", "controlDict",
          "solver fluid;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 0.3;\n"
          "deltaT 0.1;\nwriteControl timeStep;\nwriteInterval 1;\nwritePrecision 10;\n")
    write(f"{case}/system/fvSchemes", "dictionary", "system", "fvSchemes", "")
    write(f"{case}/system/fvSolution", "dictionary", "system", "fvSolution", "")
    write(f"{case}/system/particleTracksDict", "dictionary", "system", "particleTracksDict",
          "cloudName cloud;\nsampleFrequency 2;\nmaxPositions 1000;\nsetFormat raw;\n")
    write(f"{case}/system/steadyParticleTracksDict", "dictionary", "system", "steadyParticleTracksDict",
          "cloudName cloudTracks;\nfields (d U T missing);\n")
    write(f"{case}/system/blockMeshDict", "dictionary", "system", "blockMeshDict",
          "convertToMeters 0.1;\nvertices ((0 0 0) (3 0 0) (3 2 0) (0 2 0) (0 0 1.5) (3 0 1.5) (3 2 1.5) (0 2 1.5));\n"
          "blocks (hex (0 1 2 3 4 5 6 7) (6 5 4) simpleGrading (1 1 1));\n"
          "boundary ( walls { type wall; faces ((0 3 2 1) (4 5 6 7) (0 1 5 4) (2 3 7 6) (0 4 7 3) (1 2 6 5)); } );\n")


def labels(path):
    text = open(path).read()
    text = text[text.index("}", text.index("FoamFile")) + 1:]
    m = re.search(r"(\d+)\s*\(", text)
    return [int(x) for x in text[m.end():text.index(")", m.end())].split()]


def clouds(case, shift):
    poly = f"{case}/constant/polyMesh"
    owner = labels(f"{poly}/owner")
    neighbour = labels(f"{poly}/neighbour")
    nCells = max(owner) + 1
    cellFace = [None] * nCells
    for f, c in enumerate(owner):
        if cellFace[c] is None:
            cellFace[c] = f
    for f, c in enumerate(neighbour):
        if cellFace[c] is None:
            cellFace[c] = f
    rnd = random.Random(1213)
    # parcels: (origProc, origId) -> alive from time index a to b
    parcels = [(p, i, rnd.randrange(0, 2), rnd.randrange(1, 4)) for p in (0, 1) for i in range(23 if p == 0 else 17)]
    for ti, t in enumerate(("0.1", "0.2", "0.3")):
        rows, oid, opid = [], [], []
        for p, i, a, b in parcels:
            if not (a <= ti < b + 1):
                continue
            c = rnd.randrange(nCells)
            w = [rnd.random() + 0.05 for _ in range(4)]
            if ti == 2:
                w[0] += shift
            s = sum(w)
            w = [x / s for x in w]
            w[3] = 1.0 - w[0] - w[1] - w[2]
            rows.append("(%.10g %.10g %.10g %.10g) %d %d 1" % (*w, c, cellFace[c]))
            oid.append(str(i))
            opid.append(str(p))
        loc = f"{t}/lagrangian/cloud"
        d = f"{case}/{loc}"
        n = len(rows)
        write(f"{d}/positions", "IOPosition", loc, "positions", f"\n{n}\n(\n" + "\n".join(rows) + "\n)\n")
        write(f"{d}/origId", "labelField", loc, "origId", f"\n{n}\n(\n" + "\n".join(oid) + "\n)\n")
        write(f"{d}/origProcId", "labelField", loc, "origProcId", f"\n{n}\n(\n" + "\n".join(opid) + "\n)\n")
        os.makedirs(f"{case}/{t}", exist_ok=True)
    # cloudTracks at the last time, as OpenFOAM 13's cloudTracks function
    # writes it: several samples per (origProc, origId), ages out of order.
    rows, oid, opid, age, d, T, U = [], [], [], [], [], [], []
    for p, i, a, b in parcels[:15]:
        for k in range(rnd.randrange(1, 5)):
            c = rnd.randrange(nCells)
            w = [rnd.random() + 0.05 for _ in range(4)]
            w[0] += shift
            s = sum(w)
            w = [x / s for x in w]
            w[3] = 1.0 - w[0] - w[1] - w[2]
            rows.append("(%.10g %.10g %.10g %.10g) %d %d 1" % (*w, c, cellFace[c]))
            oid.append(str(i))
            opid.append(str(p))
            age.append("%.10g" % rnd.uniform(0, 1))
            d.append("%.10g" % rnd.uniform(1e-5, 1e-4))
            T.append("%.10g" % rnd.uniform(300, 400))
            U.append("(%.10g %.10g %.10g)" % (rnd.uniform(-1, 1), rnd.uniform(-1, 1), rnd.uniform(-1, 1)))
    loc = "0.3/lagrangian/cloudTracks"
    d_ = f"{case}/{loc}"
    n = len(rows)
    for name, cls, vals in (("positions", "IOPosition", rows), ("origId", "labelField", oid),
                            ("origProcId", "labelField", opid), ("age", "scalarField", age),
                            ("d", "scalarField", d), ("T", "scalarField", T), ("U", "vectorField", U)):
        write(f"{d_}/{name}", cls, loc, name, f"\n{n}\n(\n" + "\n".join(vals) + "\n)\n")


if __name__ == "__main__":
    case = sys.argv[1]
    what = sys.argv[2] if len(sys.argv) > 2 else "mesh"
    if what == "mesh":
        mesh(case)
    else:
        clouds(case, float(sys.argv[3]) if len(sys.argv) > 3 else 0.0)
