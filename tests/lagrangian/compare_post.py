#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares the cloud-function output of two cases: postProcessing/lagrangian/**
(patchPostProcessing: the same files, lines and words) and the particleTracks
clouds <time>/lagrangian/*Tracks (the same field files and values in order,
headers aside), numbers to a relative tolerance (0: identical text for the
.post files, equal numbers for the tracks).

Usage: compare_post.py <reference-case> <case> <tol> [min-data-lines]
"""
import base64
import os
import re
import struct
import sys

SPLIT = re.compile(r"[\s()]+")


def files(case):
    root = os.path.join(case, "postProcessing", "lagrangian")
    out = []
    for d, _, names in os.walk(root):
        out += [os.path.relpath(os.path.join(d, n), case) for n in names]
    return sorted(out)


def trackFiles(case):
    out = []
    for t in os.listdir(case):
        lag = os.path.join(case, t, "lagrangian")
        if not os.path.isdir(lag):
            continue
        for c in os.listdir(lag):
            if c.endswith("Tracks"):
                out += [os.path.join(t, "lagrangian", c, f) for f in os.listdir(os.path.join(lag, c))]
    return sorted(out)


def body(path):
    """The numbers of a field file after its FoamFile header (list size and
    uniform/inline forms expanded)."""
    text = open(path).read()
    text = text[text.index("// * *"):].split("\n", 1)[1]
    text = re.sub(r"//.*", "", text)
    m = re.match(r"\s*(\d+)\s*\{(.*)\}", text, re.S)
    nums = re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", text)
    if m:
        one = re.findall(r"-?\d+\.?\d*(?:e[-+]?\d+)?", m.group(2))
        return [float(x) for x in one * int(m.group(1))]
    return [float(x) for x in nums[1:]]


def vtpArrays(path):
    """(name, size header, values) of each DataArray of a .vtp file."""
    out = []
    text = open(path).read()
    for m in re.finditer(r"<DataArray type='(\w+)' Name='([^']+)'[^>]*format='(\w+)'>\s*(.*?)\s*</DataArray>", text, re.S):
        typ, name, fmt, body = m.groups()
        if fmt == "ascii":
            out.append((name, None, [float(x) for x in body.split()]))
            continue
        raw = base64.b64decode(body)
        head = struct.unpack("<Q", raw[:8])[0]
        code = {"Float32": "f", "Float64": "d", "Int32": "i", "Int64": "q"}[typ]
        n = (len(raw) - 8) // struct.calcsize(code)
        out.append((name, head, list(struct.unpack("<%d%s" % (n, code), raw[8:]))))
    return out


def main():
    ref, got, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    need = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    a, b = files(ref), files(got)
    ta, tb = trackFiles(ref), trackFiles(got)
    if not a and not ta:
        sys.exit("  no cloud-function output in " + ref)
    if ta != tb:
        sys.exit("  particleTracks files differ: %s" % sorted(set(ta) ^ set(tb)))
    tworst, tn = 0.0, 0
    for f in ta:
        x, y = body(os.path.join(ref, f)), body(os.path.join(got, f))
        if len(x) != len(y):
            sys.exit("  %s: %d vs %d numbers" % (f, len(x), len(y)))
        if f.endswith("/positions"):
            tn += 1
        # Barycentric coordinates (0..1, labels after them) absolutely.
        floor = 1.0 if f.endswith("/coordinates") else 1e-300
        for u, v in zip(x, y):
            tworst = max(tworst, abs(u - v) / max(abs(u), abs(v), floor))
    if ta:
        print("  particleTracks: %d files, max relative difference %.3e" % (len(ta), tworst))
        if tworst > max(tol, 1e-15):
            sys.exit(1)
    if a != b:
        sys.exit("  cloud-function files differ: %s" % sorted(set(a) ^ set(b)))
    worst, lines, vworst = 0.0, 0, 0.0
    for f in a:
        if f.endswith(".vtp"):
            # facePostProcessing surfaces: the same arrays (and size
            # headers), float32 values to tol or one rounding of their
            # largest magnitude.
            xa, xb = vtpArrays(os.path.join(ref, f)), vtpArrays(os.path.join(got, f))
            if [(n, h, len(v)) for n, h, v in xa] != [(n, h, len(v)) for n, h, v in xb]:
                sys.exit("  %s: different arrays" % f)
            for (n, _, u), (_, _, v) in zip(xa, xb):
                scale = max([abs(x) for x in u] + [1e-300])
                d = max([abs(x - y) for x, y in zip(u, v)] + [0.0]) / scale
                vworst = max(vworst, d)
            continue
        la = open(os.path.join(ref, f)).read().splitlines()
        lb = open(os.path.join(got, f)).read().splitlines()
        if len(la) != len(lb):
            sys.exit("  %s: %d vs %d lines" % (f, len(la), len(lb)))
        lines += sum(1 for x in la if not x.startswith("#"))
        # The barycentric coordinates (words 2-5 when they come first) are
        # compared absolutely.
        bary = bool(la) and "(coordinates0" in la[0].split("currentProc", 1)[-1][:16]
        for x, y in zip(la, lb):
            if x == y:
                continue
            if tol == 0:
                sys.exit("  %s differs:\n    %s\n    %s" % (f, x[:200], y[:200]))
            tx, ty = SPLIT.split(x), SPLIT.split(y)
            if len(tx) != len(ty):
                sys.exit("  %s: lines differ in length" % f)
            for k, (u, v) in enumerate(zip(tx, ty)):
                if u == v:
                    continue
                try:
                    fu, fv = float(u), float(v)
                except ValueError:
                    sys.exit("  %s: %s vs %s" % (f, u, v))
                floor = 1.0 if bary and 2 <= k <= 5 else 1e-300
                worst = max(worst, abs(fu - fv) / max(abs(fu), abs(fv), floor))
    if a:
        print("  cloud functions: %d files, %d samples, max relative difference %.3e" % (len(a), lines, worst))
    if any(f.endswith(".vtp") for f in a):
        print("  surfaces: max difference %.3e of each array's largest value" % vworst)
        if vworst > max(tol, 2.4e-7):
            sys.exit(1)
    lines += tn
    if lines < need:
        sys.exit("  too few samples (%d, need %d): the case does not test the output" % (lines, need))
    sys.exit(0 if worst <= tol else 1)


if __name__ == "__main__":
    main()
