#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare two areaWrite output trees (postProcessing/<name>).

Usage: compare_area_write.py <vela-dir> <openfoam-dir> <tol> [binary]

Every file must exist in both trees. Text files (ensight ascii, the .case
file, fieldsDict, time stamps, vtk ascii .vtp) are compared token by token:
words exactly, numbers to within tol * max(1, |value|) (EnSight and vtk
print 5 or 6 digits of float values, so a solve that differs in the last
bits can move the last printed digit). With "binary", EnSight files are C
binary: 80-byte strings exactly, the float32 values to the same tolerance.
"""
import os
import re
import struct
import sys

NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)?$")


def tokens(data):
    return re.findall(r"[^\s'\"<>=]+|['\"<>=]", data)


def close(a, b, tol):
    return abs(a - b) <= tol * max(1.0, abs(a), abs(b))


def compare_text(path, a, b, tol):
    ta, tb = tokens(a), tokens(b)
    if len(ta) != len(tb):
        return "%s: %d tokens vs %d" % (path, len(ta), len(tb))
    worst = 0.0
    for x, y in zip(ta, tb):
        if x == y:
            continue
        if NUM.match(x) and NUM.match(y):
            fx, fy = float(x), float(y)
            if not close(fx, fy, tol):
                return "%s: %s vs %s" % (path, x, y)
            worst = max(worst, abs(fx - fy))
        else:
            return "%s: %r vs %r" % (path, x, y)
    return None


def ensight_binary(data):
    """Split a C-binary EnSight file into 80-byte strings and float/int words.

    Strings are recognised by their text; everything else is read as 4-byte
    words, compared as float32 (an int32 compares equal or not either way)."""
    out = []
    i = 0
    while i < len(data):
        chunk = data[i:i + 80]
        text = chunk.split(b"\0", 1)[0]
        if len(chunk) == 80 and re.match(rb"^[A-Za-z][A-Za-z0-9 _.&|/\-]*$", text) and chunk[len(text):].strip(b"\0") == b"":
            out.append(("s", text.decode()))
            i += 80
            continue
        (v,) = struct.unpack("<f", data[i:i + 4])
        (n,) = struct.unpack("<i", data[i:i + 4])
        out.append(("w", v, n))
        i += 4
    return out


def compare_binary(path, a, b, tol):
    ta, tb = ensight_binary(a), ensight_binary(b)
    if len(ta) != len(tb):
        return "%s: %d items vs %d" % (path, len(ta), len(tb))
    for x, y in zip(ta, tb):
        if x[0] != y[0]:
            return "%s: %r vs %r" % (path, x, y)
        if x[0] == "s":
            if x[1] != y[1]:
                return "%s: %r vs %r" % (path, x[1], y[1])
        elif x[2] != y[2] and not close(x[1], y[1], tol):
            return "%s: %r vs %r" % (path, x[1], y[1])
    return None


def main():
    vela, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    binary = len(sys.argv) > 4 and sys.argv[4] == "binary"
    files = set()
    for root in (vela, ref):
        for d, _, fs in os.walk(root):
            for f in fs:
                files.add(os.path.relpath(os.path.join(d, f), root))
    bad = 0
    for rel in sorted(files):
        pa, pb = os.path.join(vela, rel), os.path.join(ref, rel)
        if not os.path.exists(pa) or not os.path.exists(pb):
            print("  %s: only in %s" % (rel, "OpenFOAM" if os.path.exists(pb) else "VelaCFD"))
            bad += 1
            continue
        a, b = open(pa, "rb").read(), open(pb, "rb").read()
        if a == b:
            continue
        text = not binary or rel.endswith((".case", "fieldsDict", "/time", ".vtp"))
        err = compare_text(rel, a.decode(), b.decode(), tol) if text else compare_binary(rel, a, b, tol)
        if err:
            print("  " + err)
            bad += 1
    print("  areaWrite %s: %d files, %s" % (os.path.basename(ref.rstrip("/")), len(files),
                                           "all match" if not bad else "%d differ" % bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
