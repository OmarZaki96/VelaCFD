#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compares what `vela <utility>` and the OpenFOAM utility wrote.
#
#   compare_foam_outputs.py log <vela-log> <openfoam-log>
#       standard output from "Create time" (or the first line after
#       OpenFOAM's banner) on, line for line;
#   compare_foam_outputs.py file <vela-file> <openfoam-file>
#       an OpenFOAM file: the FoamFile header entries other than the
#       version/arch (class, note, location, object) and everything after
#       the "// * * *" divider, byte for byte; files without a FoamFile
#       header are compared whole;
#   compare_foam_outputs.py tree <vela-dir> <openfoam-dir>
#       the same set of files below both directories, each compared as
#       `file`;
#   compare_foam_outputs.py numbers <vela-dir> <openfoam-dir> <rtol>
#       the same set of files, with the same words and the same numbers to
#       a relative tolerance (|a - b| <= rtol max(|a|, |b|)), for outputs
#       whose last digits depend on summation order (FFTW, ...).
# Prints a one-line summary and exits 1 on the first difference.
import os
import re
import sys


def log_body(path):
    with open(path, errors="replace") as f:
        lines = f.read().splitlines()
    # OpenFOAM's banner ends with the "// * * *" divider line.
    for i, line in enumerate(lines):
        if line.startswith("// * * * * "):
            lines = lines[i + 1:]
            break
    return lines


def file_parts(path):
    with open(path, "rb") as f:
        data = f.read()
    m = re.search(rb"FoamFile\s*\{(.*?)\}", data, re.S)
    if not m:
        return {}, data
    header = {}
    for k, v in re.findall(rb"(\w+)\s+([^;]*);", m.group(1)):
        if k not in (b"version", b"arch"):
            header[k] = v.strip()
    d = data.find(b"// * * * * ", m.end())
    if d < 0:
        return header, data[m.end():]
    return header, data[data.index(b"\n", d) + 1:]


def compare_file(a, b):
    ha, ba = file_parts(a)
    hb, bb = file_parts(b)
    if ha != hb:
        return f"{a}: header {ha} != {hb}"
    if ba != bb:
        la, lb = ba.split(b"\n"), bb.split(b"\n")
        for i, (x, y) in enumerate(zip(la, lb)):
            if x != y:
                return f"{a}: line {i + 1} after the header: {x[:120]!r} != {y[:120]!r}"
        return f"{a}: {len(la)} lines after the header, OpenFOAM has {len(lb)}"
    return None


def main():
    mode, a, b = sys.argv[1:4]
    if mode == "log":
        la, lb = log_body(a), log_body(b)
        for i, (x, y) in enumerate(zip(la, lb)):
            if x != y:
                print(f"log line {i + 1}: {x[:160]!r} != {y[:160]!r}")
                return 1
        if len(la) != len(lb):
            print(f"log: {len(la)} lines, OpenFOAM {len(lb)}")
            return 1
        print(f"log identical ({len(la)} lines)")
        return 0
    if mode == "file":
        err = compare_file(a, b)
        if err:
            print(err)
            return 1
        print("identical")
        return 0
    if mode == "tree":
        def files(root):
            out = set()
            for d, _, fs in os.walk(root):
                for f in fs:
                    out.add(os.path.relpath(os.path.join(d, f), root))
            return out
        fa, fb = files(a), files(b)
        if fa != fb:
            print(f"files differ: only vela {sorted(fa - fb)[:5]}, only OpenFOAM {sorted(fb - fa)[:5]}")
            return 1
        for f in sorted(fa):
            err = compare_file(os.path.join(a, f), os.path.join(b, f))
            if err:
                print(err)
                return 1
        print(f"{len(fa)} files identical")
        return 0
    if mode == "numbers":
        rtol = float(sys.argv[4])

        def files(root):
            out = set()
            for d, _, fs in os.walk(root):
                for f in fs:
                    out.add(os.path.relpath(os.path.join(d, f), root))
            return out
        fa, fb = files(a), files(b)
        if fa != fb:
            print(f"files differ: only vela {sorted(fa - fb)[:5]}, only OpenFOAM {sorted(fb - fa)[:5]}")
            return 1
        worst, nnum, nexact = 0.0, 0, 0
        for f in sorted(fa):
            ta = open(os.path.join(a, f)).read().split()
            tb = open(os.path.join(b, f)).read().split()
            if len(ta) != len(tb):
                print(f"{f}: {len(ta)} tokens, OpenFOAM {len(tb)}")
                return 1
            for x, y in zip(ta, tb):
                try:
                    vx, vy = float(x), float(y)
                except ValueError:
                    if x != y:
                        print(f"{f}: {x!r} != {y!r}")
                        return 1
                    continue
                nnum += 1
                nexact += x == y
                d = abs(vx - vy)
                m = max(abs(vx), abs(vy))
                if d > rtol * m:
                    print(f"{f}: {x} != {y} (rtol {rtol})")
                    return 1
                if m > 0:
                    worst = max(worst, d / m)
        print(f"{len(fa)} files, {nnum} numbers ({nexact} identical as written), max rel diff {worst:.2g}")
        return 0
    print(f"unknown mode {mode}")
    return 2


if __name__ == "__main__":
    sys.exit(main())
