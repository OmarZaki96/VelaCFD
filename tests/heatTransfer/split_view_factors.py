#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Split a region's serial view factors (constant/<region>/F and
globalFaceFaces, v2412 viewFactorsGen without agglomeration: every face of a
viewFactorWall patch is its own radiating face, numbered patch by patch) into
the files of a decomposed case: processor<N>/constant/<region>/F with that
processor's rows, and globalFaceFaces with the columns renumbered to the
decomposed global numbering (each processor's faces in turn, rank order), as
viewFactorsGen -parallel writes them. The decomposition comes from
decomposePar's faceProcAddressing.

Usage: split_view_factors.py <case> <region> [--serial-columns]
(--serial-columns: the columns left in the serial numbering, for a gate's
must-fail control)
"""
import glob
import os
import re
import sys


def strip_header(text):
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    return re.sub(r"FoamFile\s*\{[^}]*\}", "", text, count=1)


def tokens(path):
    return re.findall(r"[()]|[^\s()]+", strip_header(open(path).read()))


def read_list_list(path):
    t = tokens(path)
    pos = 0

    def read_list():
        nonlocal pos
        n = int(t[pos])
        pos += 1
        assert t[pos] == "(", path
        pos += 1
        vals = t[pos:pos + n]
        pos += n
        assert t[pos] == ")", path
        pos += 1
        return vals

    n = int(t[pos])
    pos += 2
    out = [read_list() for _ in range(n)]
    return out


def read_labels(path):
    t = tokens(path)
    n = int(t[0])
    return [int(x) for x in t[2:2 + n]]


def wall_faces(poly):
    """Mesh faces of the viewFactorWall patches, patch by patch."""
    text = strip_header(open(os.path.join(poly, "boundary")).read())
    faces = []
    for m in re.finditer(r"([A-Za-z0-9_.:-]+)\s*\{([^}]*)\}", text):
        body = m.group(2)
        g = re.search(r"inGroups\s*\d*\s*\(([^)]*)\)", body)
        if not g or "viewFactorWall" not in g.group(1).split():
            continue
        n = int(re.search(r"nFaces\s+(\d+)", body).group(1))
        s = int(re.search(r"startFace\s+(\d+)", body).group(1))
        faces.extend(range(s, s + n))
    return faces


def write_list_list(path, cls, rows):
    with open(path, "w") as f:
        f.write("FoamFile\n{\n    version     2.0;\n    format      ascii;\n"
                f"    class       {cls};\n    object      {os.path.basename(path)};\n}}\n\n")
        f.write(f"{len(rows)}\n(\n")
        for r in rows:
            f.write(f"{len(r)}\n(\n" + "".join(f"{v}\n" for v in r) + ")\n")
        f.write(")\n")


def main():
    case, region = sys.argv[1], sys.argv[2]
    keep = "--serial-columns" in sys.argv[3:]
    const = os.path.join(case, "constant", region)
    F = read_list_list(os.path.join(const, "F"))
    cols = read_list_list(os.path.join(const, "globalFaceFaces"))
    serial = {f: i for i, f in enumerate(wall_faces(os.path.join(const, "polyMesh")))}
    assert len(serial) == len(F), "F rows do not match the viewFactorWall faces"
    procs = sorted(glob.glob(os.path.join(case, "processor*")), key=lambda p: int(p.rsplit("processor", 1)[1]))
    local = []  # per processor: serial radiating face of each local one
    for p in procs:
        poly = os.path.join(p, "constant", region, "polyMesh")
        addr = read_labels(os.path.join(poly, "faceProcAddressing"))
        local.append([serial[abs(addr[f]) - 1] for f in wall_faces(poly)])
    new_id = {}
    for rank_faces in local:
        for s in rank_faces:
            new_id[s] = len(new_id)
    assert len(new_id) == len(F), "the processors' radiating faces do not cover the serial ones"
    for p, rank_faces in zip(procs, local):
        d = os.path.join(p, "constant", region)
        write_list_list(os.path.join(d, "F"), "scalarListList", [F[s] for s in rank_faces])
        write_list_list(os.path.join(d, "globalFaceFaces"), "labelListList",
                        [[int(c) if keep else new_id[int(c)] for c in cols[s]] for s in rank_faces])


if __name__ == "__main__":
    main()
