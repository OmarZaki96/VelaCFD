#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares the sets and zones `vela topoSet` wrote with OpenFOAM's.

    compare_topo_set.py <of-polyMesh-dir> <vela-polyMesh-dir>

Every file of sets/ must exist on both sides with the same class and the
same labels (OpenFOAM writes them in hash order, so order is ignored), and
cellZones / faceZones / pointZones must hold the same zones, in the same
order, with the same labels and, for face zones, the same flip of each face.
"""
import gzip
import os
import re
import struct
import sys


def body(path):
    raw = gzip.open(path, "rb").read() if path.endswith(".gz") else open(path, "rb").read()
    head = raw[: raw.index(b"}", raw.index(b"FoamFile")) + 1].decode()
    cls = re.search(r"\bclass\s+(\w+)\s*;", head).group(1)
    binary = re.search(r"\bformat\s+binary\s*;", head) is not None
    return cls, binary, raw[len(head) :]


def read_list(data, pos, binary, size):
    """List at data[pos:] ("N(...)" or "N{v}"): returns (values, end)."""
    m = re.compile(rb"(?:\s|//[^\n]*)*(\d+)\s*([({;])").match(data, pos)
    if m.group(2) == b";":  # empty zone: "cellLabels 0;"
        return [], m.end() - 1
    n = int(m.group(1))
    if m.group(2) == b"{":
        end = data.index(b"}", m.end())
        return [int(data[m.end() : end])] * n, end + 1
    end = data.find(b")", m.end())
    tokens = data[m.end() : end].split() if end > 0 else []
    if len(tokens) == n and all(t.isdigit() for t in tokens):
        return [int(x) for x in tokens], end + 1  # ascii (OpenFOAM writes sets so even in binary cases)
    if binary:
        start = m.end()
        vals = list(struct.unpack("<%d%s" % (n, "i" if size == 4 else "B"), data[start : start + n * size]))
        return vals, start + n * size + 1
    end = data.index(b")", m.end())
    return [int(x) for x in data[m.end() : end].split()], end + 1


def set_labels(path):
    cls, binary, data = body(path)
    vals, _ = read_list(data, 0, binary, 4)
    return cls, sorted(vals)


def zones(path):
    if not os.path.exists(path):
        return []
    _, binary, data = body(path)
    out = []
    pos = 0
    for m in re.finditer(rb"(\w+)\s*\{\s*type\s+\w+\s*;", data):  # noqa: B007
        if m.start() < pos:
            continue
        name = m.group(1).decode()
        lm = re.compile(rb"\s*\w+Labels\s+(?:List<label>)?").match(data, m.end())
        labels, pos = read_list(data, lm.end(), binary, 4)
        flips = []
        fm = re.compile(rb"\s*;\s*flipMap\s+(?:List<bool>)?").match(data, pos)
        if fm:
            flips, pos = read_list(data, fm.end(), binary, 1)
        pairs = sorted(zip(labels, flips)) if flips else sorted((l, 0) for l in labels)
        out.append((name, pairs))
    return out


def main():
    a, b = sys.argv[1], sys.argv[2]
    bad = []
    sa, sb = os.path.join(a, "sets"), os.path.join(b, "sets")
    na = set(os.listdir(sa)) if os.path.isdir(sa) else set()
    nb = set(os.listdir(sb)) if os.path.isdir(sb) else set()
    for f in sorted(na ^ nb):
        bad.append("set %s written by %s only" % (f, "OpenFOAM" if f in na else "vela"))
    for f in sorted(na & nb):
        if set_labels(os.path.join(sa, f)) != set_labels(os.path.join(sb, f)):
            bad.append("set %s differs" % f)
    for z in ("cellZones", "faceZones", "pointZones"):
        za, zb = zones(os.path.join(a, z)), zones(os.path.join(b, z))
        if [n for n, _ in za] != [n for n, _ in zb]:
            bad.append("%s: zones %s vs %s" % (z, [n for n, _ in za], [n for n, _ in zb]))
            continue
        for (n, pa), (_, pb) in zip(za, zb):
            if pa != pb:
                bad.append("%s %s differs (%d vs %d entries)" % (z, n, len(pa), len(pb)))
    for line in bad:
        print(line)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
