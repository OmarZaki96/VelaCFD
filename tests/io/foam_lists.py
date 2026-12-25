#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Reads OpenFOAM case files in ASCII or binary (label 32, scalar 64 bits)
for the file-handler gate, and splits collated (decomposedBlockData) files.

  foam_lists.py compare <dir> <reference dir> <tol>
      Compares every file of the reference directory tree that is a field
      (internalField values), a cloud file (coordinates, positions, IOFields,
      compact IOFields) or a DimensionedField (value) with the same file of
      <dir>: the same number of values, and differences at most
      tol * max|reference| + 1e-20 (labels exactly). Other files are skipped. Exits
      non-zero on a difference or a missing file.
  foam_lists.py explode <collated dir> <processor> <out dir>
      Writes processor <processor>'s view of a processors<n>[_a-b] directory
      (decomposedBlockData files as that processor's block, plain files as
      they are). <processor> counts from the directory's first processor.
"""
import os
import re
import struct
import sys

# Collision forces and torques are round-off sized (1e-16 N and below) in
# places: differences under this absolute floor pass.
ABS_FLOOR = 1e-20
COMPONENTS = {"scalar": 1, "vector": 3, "symmTensor": 6, "tensor": 9, "sphericalTensor": 1, "label": 0}


def header(text):
    m = re.search(rb"FoamFile\s*\{(.*?)\}", text, re.S)
    if not m:
        return {}, 0
    h = {}
    for k, v in re.findall(rb"(\w+)\s+(\"[^\"]*\"|[^;]*);", m.group(1)):
        h[k.decode()] = v.strip().strip(b'"').decode()
    return h, m.end()


class Cur:
    def __init__(self, t, i):
        self.t, self.i = t, i

    def ws(self):
        t = self.t
        while self.i < len(t):
            if t[self.i:self.i + 1].isspace():
                self.i += 1
            elif t[self.i:self.i + 2] == b"//":
                j = t.find(b"\n", self.i)
                self.i = len(t) if j < 0 else j + 1
            elif t[self.i:self.i + 2] == b"/*":
                j = t.find(b"*/", self.i + 2)
                self.i = len(t) if j < 0 else j + 2
            else:
                break

    def peek(self):
        self.ws()
        return self.t[self.i:self.i + 1]

    def word(self):
        self.ws()
        m = re.compile(rb"[^\s(){};]+").match(self.t, self.i)
        if not m:
            raise ValueError(f"expected a word at {self.i}")
        self.i = m.end()
        return m.group(0).decode()

    def expect(self, c):
        if self.peek() != c:
            raise ValueError(f"expected {c!r} at {self.i}, found {self.t[self.i:self.i + 20]!r}")
        self.i += 1


def read_elems(c, n, ns, nl, binary, cloud):
    """n elements of ns scalars and nl labels, as a flat list."""
    out = []
    fmt = "<" + "d" * ns + "i" * nl
    size = 8 * ns + 4 * nl
    if binary:
        if cloud:
            c.expect(b"(")
            for _ in range(n):
                c.expect(b"(")
                out += struct.unpack(fmt, c.t[c.i:c.i + size])
                c.i += size
                c.expect(b")")
            c.expect(b")")
            return out
        if n == 0:
            if c.peek() == b"(":
                c.i += 1
                c.expect(b")")
            return out
        if c.peek() == b"{":
            c.i += 1
            v = struct.unpack(fmt, c.t[c.i:c.i + size])
            c.i += size
            c.expect(b"}")
            return list(v) * n
        c.expect(b"(")
        out = list(struct.unpack("<" + (("d" * ns + "i" * nl) * n), c.t[c.i:c.i + n * size]))
        c.i += n * size
        c.expect(b")")
        return out

    def one():
        paren = cloud or ns > 1
        r = []
        if paren:
            c.expect(b"(")
        r += [float(c.word()) for _ in range(ns)]
        if paren:
            c.expect(b")")
        r += [int(c.word()) for _ in range(nl)]
        return r

    if c.peek() == b"{":
        c.i += 1
        v = one()
        c.expect(b"}")
        return v * n
    c.expect(b"(")
    for _ in range(n):
        out += one()
    c.expect(b")")
    return out


def field_value(c, ns, binary):
    """'uniform v' or 'nonuniform List<T> n(...)' (after the keyword)."""
    w = c.word()
    if w == "uniform":
        if ns == 1:
            return ("uniform", [float(c.word())])
        c.expect(b"(")
        v = [float(c.word()) for _ in range(ns)]
        c.expect(b")")
        return ("uniform", v)
    if w != "nonuniform":
        raise ValueError("bad field value " + w)
    c.word()  # List<T>
    n = int(c.word())
    return ("list", read_elems(c, n, ns, 0, binary, False))


def read_file(path):
    """(kind, values) or None when the file is not a list or field."""
    t = open(path, "rb").read()
    h, end = header(t)
    cls = h.get("class", "")
    obj = os.path.basename(path)
    binary = h.get("format") == "binary"
    c = Cur(t, end)
    if cls.startswith("Cloud<"):
        if obj == "coordinates":
            ns, nl = 4, 3
        elif obj == "positions":
            ns, nl = 3, 1
        else:
            return None
        n = int(c.word())
        return ("cloud", read_elems(c, n, ns, nl, binary, True), ns + nl)
    m = re.fullmatch(r"(vol|surface|point)(\w+)Field(::Internal)?", cls)
    if m:
        typ = m.group(2)
        typ = typ[0].lower() + typ[1:]
        ns = COMPONENTS.get(typ)
        if not ns:
            return None
        key = b"value" if m.group(3) else b"internalField"
        k = re.search(rb"(^|\n)\s*" + key + rb"\s", t[end:])
        if not k:
            return None
        c.i = end + k.end()
        kind, vals = field_value(c, ns, binary)
        return ("field", vals, ns)
    m = re.fullmatch(r"(\w+?)Field(CompactField)?", cls)
    if m and m.group(1) in COMPONENTS:
        ns = COMPONENTS[m.group(1)]
        nl = 1 if m.group(1) == "label" else 0
        if m.group(2):
            no = int(c.word())
            offs = read_elems(c, no, 0, 1, binary, False)
            n = int(c.word())
            vals = read_elems(c, n, ns, nl, binary, False)
            return ("compact", offs + vals, 1, len(offs))
        n = int(c.word())
        return ("list", read_elems(c, n, ns, nl, binary, False), ns + nl)
    return None


PAIR_RECORDS = "collisionRecordsPair"


def pair_record_order(cloud_dir):
    """Per particle, the order that sorts its pair collision records by the
    other particle's (origProc, origId), or None without pair records.

    OpenFOAM finds a pair record by that key, so the order of the records
    inside one particle's list has no meaning: it is the order the pairs
    were met in, which depends on the decomposition and on the order
    referred particles arrive in. Sorting both sides the same way compares
    what the records say, not the order they were stored in."""
    files = [os.path.join(cloud_dir, PAIR_RECORDS + "Orig" + w + "OfOther") for w in ("Proc", "Id")]
    if not all(os.path.exists(f) for f in files):
        return None
    procs, ids = (read_file(f) for f in files)
    if not procs or not ids or procs[0] != "compact" or ids[0] != "compact":
        return None
    no = ids[3]
    offs = ids[1][:no]
    kp, ki = procs[1][no:], ids[1][no:]
    order = []
    for a, b in zip(offs, offs[1:]):
        order.extend(sorted(range(a, b), key=lambda k: (kp[k], ki[k])))
    return order


def in_pair_order(rec, order):
    """rec, a compact pair-record field, with its records put in order."""
    if order is None or rec is None or rec[0] != "compact":
        return rec
    no = rec[3]
    vals = rec[1][no:]
    if not order or len(vals) % len(order):
        return rec
    w = len(vals) // len(order)
    out = [x for k in order for x in vals[k * w:(k + 1) * w]]
    return (rec[0], rec[1][:no] + out) + tuple(rec[2:])


def compare(a_dir, ref_dir, tol):
    bad = 0
    n = 0
    for root, _, files in os.walk(ref_dir):
        for f in sorted(files):
            ref = os.path.join(root, f)
            rel = os.path.relpath(ref, ref_dir)
            try:
                r = read_file(ref)
            except Exception as e:  # not a list file we know
                print(f"  {rel}: unreadable reference ({e})")
                bad = 1
                continue
            if r is None:
                continue
            got = os.path.join(a_dir, rel)
            if not os.path.exists(got):
                print(f"  {rel}: MISSING")
                bad = 1
                continue
            a = read_file(got)
            if f.startswith(PAIR_RECORDS):
                r = in_pair_order(r, pair_record_order(root))
                a = in_pair_order(a, pair_record_order(os.path.dirname(got)))
            n += 1
            if a is None or len(a[1]) != len(r[1]):
                print(f"  {rel}: {0 if a is None else len(a[1])} values vs {len(r[1])}")
                bad = 1
                continue
            scale = max([abs(x) for x in r[1]] + [1e-300])
            d = max([abs(x - y) for x, y in zip(a[1], r[1])] + [0])
            ok = d <= tol * scale + ABS_FLOOR
            if not ok:
                print(f"  {rel}: max |diff| {d:.3e} (max |ref| {scale:.3e}) FAILED")
                bad = 1
    print(f"  {n} files compared" + ("" if not bad else ", DIFFERENCES"))
    return bad


def blocks(t):
    h, i = header(t)
    i = t.find(b"\n", t.find(b"// *", i)) + 1 if t.find(b"// *", i) >= 0 else i
    out = []
    c = Cur(t, i)
    while True:
        c.ws()
        if c.i >= len(t):
            break
        m = re.compile(rb"\d+").match(t, c.i)
        if not m:
            break
        n = int(m.group(0))
        c.i = m.end()
        c.expect(b"(")
        out.append(t[c.i:c.i + n])
        c.i += n
        c.expect(b")")
    return out


def head_of(b0):
    h, end = header(b0)
    j = b0.find(b"\n", end)
    k = j + 1
    while k < len(b0) and b0[k:k + 1] in (b" ", b"\t"):
        k += 1
    if b0[k:k + 4] == b"// *":
        j = b0.find(b"\n", k)
    return b0[: j + 1]


def explode(cdir, proc, out):
    for root, _, files in os.walk(cdir):
        for f in files:
            src = os.path.join(root, f)
            rel = os.path.relpath(src, cdir)
            t = open(src, "rb").read()
            h, _ = header(t)
            dst = os.path.join(out, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            if h.get("class") != "decomposedBlockData":
                open(dst, "wb").write(t)
                continue
            b = blocks(t)
            if proc >= len(b) or not b[proc]:
                continue
            open(dst, "wb").write(b[0] if proc == 0 else head_of(b[0]) + b"\n" + b[proc])


def main():
    if len(sys.argv) == 5 and sys.argv[1] == "compare":
        sys.exit(compare(sys.argv[2], sys.argv[3], float(sys.argv[4])))
    if len(sys.argv) == 5 and sys.argv[1] == "explode":
        explode(sys.argv[2], int(sys.argv[3]), sys.argv[4])
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
