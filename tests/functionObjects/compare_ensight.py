#!/usr/bin/env python3
# Compares the EnSight Gold output of an ensightWrite function object, or of
# surfaces with surfaceFormat ensight (VelaCFD vs OpenFOAM, ascii or C
# binary): the same files, the same case files (ensightWrite's one case file
# by content only, as its name starts with the case name), the same
# fieldsDict and time files, the same geometry
# (the "Written by" line aside) and field values within a relative
# tolerance of the largest value of each file (values are 6 digits in
# ascii, Float32 in binary).
# usage: compare_ensight.py <vela postProcessing/<name>> <openfoam postProcessing/<name>> <tol>
import os
import struct
import sys

KEYWORDS = {"part", "coordinates", "tetra4", "pyramid5", "penta6", "hexa8", "nfaced",
            "tria3", "quad4", "nsided"}


def isGeometry(path):
    name = os.path.basename(path)
    return name == "geometry" or name.endswith(".mesh")


def tokens(path):
    """The file as a list of tokens: strings (80-char records in binary)
    and numbers; binary numbers are read by their context."""
    data = open(path, "rb").read()
    binary = data[:8] == b"C Binary" or (b"\0" in data[:80])
    if not binary:
        out = []
        for line in data.decode().split("\n"):
            s = line.strip()
            if not s:
                continue
            try:
                out.extend(float(x) for x in s.split())
            except ValueError:
                out.append(s)
        return out
    out, pos = [], 0
    geometry = isGeometry(path)

    def string():
        nonlocal pos
        s = data[pos:pos + 80].split(b"\0")[0].decode().strip()
        pos += 80
        return s

    def ints(n):
        nonlocal pos
        v = struct.unpack("<%di" % n, data[pos:pos + 4 * n])
        pos += 4 * n
        return [float(x) for x in v]

    def floats(n):
        nonlocal pos
        v = struct.unpack("<%df" % n, data[pos:pos + 4 * n])
        pos += 4 * n
        return list(v)

    nper = {"tetra4": 4, "pyramid5": 5, "penta6": 6, "hexa8": 8, "tria3": 3, "quad4": 4}
    if geometry:
        for _ in range(5):
            out.append(string())
        while pos < len(data):
            out.append(string())  # part
            out.extend(ints(1))
            out.append(string())  # name
            out.append(string())  # coordinates
            (n,) = ints(1)
            out.append(n)
            out.extend(floats(3 * int(n)))
            while pos < len(data) and data[pos:pos + 4] != b"part":
                t = string()
                out.append(t)
                (m,) = ints(1)
                out.append(m)
                m = int(m)
                if t in nper:
                    out.extend(ints(m * nper[t]))
                elif t == "nsided":
                    k = ints(m)
                    out.extend(k)
                    out.extend(ints(int(sum(k))))
                else:  # nfaced
                    nf = ints(m)
                    out.extend(nf)
                    npf = ints(int(sum(nf)))
                    out.extend(npf)
                    out.extend(ints(int(sum(npf))))
        return out
    return None  # binary field files need the geometry: see fieldTokens


def fieldTokens(path, geom):
    """Binary field file, using the element counts of the geometry."""
    data = open(path, "rb").read()
    if b"\0" not in data[:80]:
        return tokens(path)
    first = data[:80].split(b"\0")[0]
    nc = 3 if b"<vector>" in first or first.strip() == b"vector" else 1
    counts, npoints, part, i = {}, {}, None, 0
    while i < len(geom):
        if geom[i] == "part":
            part = int(geom[i + 1])
            i += 2
        elif geom[i] == "coordinates":
            npoints[part] = int(geom[i + 1])
            i += 2
        elif geom[i] in KEYWORDS:
            counts.setdefault(part, []).append((geom[i], int(geom[i + 1])))
            i += 2
        else:
            i += 1
    out, pos = [data[:80].split(b"\0")[0].decode().strip()], 80
    while pos < len(data):
        out.append(data[pos:pos + 80].split(b"\0")[0].decode().strip())
        pos += 80
        (p,) = struct.unpack("<i", data[pos:pos + 4])
        pos += 4
        out.append(float(p))
        if data[pos:pos + 80].split(b"\0")[0].strip() == b"coordinates":  # nodeValues
            out.append("coordinates")
            pos += 80
            n = npoints[p]
            out.extend(struct.unpack("<%df" % (n * nc), data[pos:pos + 4 * n * nc]))
            pos += 4 * n * nc
            continue
        for t, n in counts[p]:
            out.append(data[pos:pos + 80].split(b"\0")[0].decode().strip())
            pos += 80
            out.extend(struct.unpack("<%df" % (n * nc), data[pos:pos + 4 * n * nc]))
            pos += 4 * n * nc
    return out


def main():
    vela, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    ok = True
    files = sorted(os.path.relpath(os.path.join(d, f), ref) for d, _, fs in os.walk(ref) for f in fs)
    vfiles = sorted(os.path.relpath(os.path.join(d, f), vela) for d, _, fs in os.walk(vela) for f in fs)
    if [f for f in files if not f.endswith(".case")] != [f for f in vfiles if not f.endswith(".case")] or \
            sum(f.endswith(".case") for f in files) != sum(f.endswith(".case") for f in vfiles):
        print(f"  file lists differ  FAILED\n    vela: {vfiles}\n    ref:  {files}")
        return 1
    geoms = {}
    files.sort(key=lambda f: (not isGeometry(f), f))
    cases = [f for f in files if f.endswith(".case")]
    vcases = [f for f in vfiles if f.endswith(".case")]
    for rel in files:
        rp = os.path.join(ref, rel)
        if rel.endswith(".case"):
            # ensightWrite's single case file is named after the case.
            vrel = rel if (len(cases) > 1 or rel in vcases) else vcases[0]
            vp = os.path.join(vela, vrel)
            same = os.path.exists(vp) and open(vp).read() == open(rp).read()
            print(f"  {rel}: {'OK' if same else 'differs  FAILED'}")
            ok &= same
            continue
        vp = os.path.join(vela, rel)
        if os.path.basename(rel) in ("time", "fieldsDict"):
            same = open(vp).read() == open(rp).read()
            print(f"  {rel}: {'OK' if same else 'differs  FAILED'}")
            ok &= same
            continue
        if isGeometry(rel):
            tv, tr = tokens(vp), tokens(rp)
            # the "Written by" line
            k = 2 if tr and tr[0] == "C Binary" else 1
            tv[k] = tr[k] = ""
            same = tv == tr
            geoms[os.path.dirname(rel)] = tr
            print(f"  {rel}: {'OK' if same else 'differs  FAILED'}")
            if not same:
                for i, (a, b) in enumerate(zip(tv, tr)):
                    if a != b:
                        print(f"    token {i}: {a!r} vs {b!r}")
                        break
                if len(tv) != len(tr):
                    print(f"    {len(tv)} vs {len(tr)} tokens")
            ok &= same
            continue
        # The geometry beside the field (uncollated), else the series' one.
        geom = geoms.get(os.path.dirname(rel), next(iter(geoms.values()), None))
        tv, tr = fieldTokens(vp, geom), fieldTokens(rp, geom)
        words = [(a, b) for a, b in zip(tv, tr) if isinstance(b, str)]
        nums = [(a, b) for a, b in zip(tv, tr) if not isinstance(b, str)]
        same = len(tv) == len(tr) and all(a == b for a, b in words) and all(not isinstance(a, str) for a, _ in nums)
        scale = max([abs(b) for _, b in nums] + [1e-30])
        worst = max([abs(a - b) / scale for a, b in nums if not isinstance(a, str)] + [0.0])
        good = same and worst <= tol
        ok &= good
        print(f"  {rel}: {'OK' if good else 'FAILED'} (max relative difference {worst:.1e})")
    return 0 if ok else 1


sys.exit(main())
