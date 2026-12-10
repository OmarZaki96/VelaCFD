#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compares the Lagrangian cloud files a function object wrote in one time
directory with OpenFOAM's: every file of <time>/lagrangian/<cloud>/, the
cloud's <time>/uniform/lagrangian/<cloud>/cloudProperties and
<time>/uniform/functionObjects/functionObjectProperties.

Below the FoamFile header the files must have the same tokens in the same
order (so list lengths, the N{v} uniform form, cell labels and the layout
of each list match); numbers may differ by tol times the largest magnitude
in their file (in the *Properties dictionaries: tol times their own
magnitude). Every file OpenFOAM wrote must exist, and no other.

Usage: compare_clouds.py <vela-time-dir> <openfoam-time-dir> <tol>
       compare_clouds.py --tree <vela-dir> <openfoam-dir> <tol>
The --tree form compares every file below the OpenFOAM directory except
VTK files (.vtp, .series: compare_vtk.py) the same way, each number within
tol of its own magnitude (at least 1e-6 of the largest in its file):
postProcessing tables of cloudInfo and dataCloud.
"""
import os
import re
import sys

TOKEN = re.compile(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[A-Za-z_][\w.:]*|\S")


def body(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    m = re.search(r"FoamFile\s*\{[^}]*\}", text)
    if m:
        text = text[m.end():]
    return TOKEN.findall(text)


def number(t):
    try:
        return float(t)
    except ValueError:
        return None


def files(t):
    out = []
    for sub in ("lagrangian", os.path.join("uniform", "lagrangian")):
        root = os.path.join(t, sub)
        if os.path.isdir(root):
            for cloud in sorted(os.listdir(root)):
                d = os.path.join(root, cloud)
                out += [os.path.join(sub, cloud, f) for f in sorted(os.listdir(d))]
    p = os.path.join("uniform", "functionObjects", "functionObjectProperties")
    if os.path.isfile(os.path.join(t, p)):
        out.append(p)
    return out


def tree(d):
    out = []
    for root, _, fs in os.walk(d):
        for f in fs:
            if not f.endswith((".vtp", ".series")):
                out.append(os.path.relpath(os.path.join(root, f), d))
    return sorted(out)


def main():
    mode = "clouds"
    if sys.argv[1] == "--tree":
        mode = "tree"
        del sys.argv[1]
    vela, ref, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
    ok = True
    fr, fv = (tree(ref), tree(vela)) if mode == "tree" else (files(ref), files(vela))
    if not fr:
        print(f"  OpenFOAM wrote no files in {ref}")
        return 1
    for f in sorted(set(fr) ^ set(fv)):
        print(f"  clouds: {f} only in {'OpenFOAM' if f in fr else 'VelaCFD'}")
        ok = False
    for f in fr:
        if f not in fv:
            continue
        a, b = body(os.path.join(vela, f)), body(os.path.join(ref, f))
        if len(a) != len(b):
            print(f"  {f}: {len(a)} tokens, OpenFOAM {len(b)}")
            ok = False
            continue
        nums = [abs(x) for x in map(number, b) if x is not None]
        scale = max(nums) if nums else 0.0
        # Dictionaries (counters next to volumes): each number on its own.
        own = f.endswith("Properties")
        floor = 1e-6 * scale if mode == "tree" else 0.0
        worst, bad = 0.0, None
        for k, (x, y) in enumerate(zip(a, b)):
            nx, ny = number(x), number(y)
            if nx is None or ny is None:
                if x != y:
                    bad = f"token {k}: '{x}' vs '{y}'"
                    break
                continue
            s = max(abs(ny), floor) if mode == "tree" else abs(ny) if own else scale
            d = abs(nx - ny) / s if s > 0 else abs(nx - ny)
            worst = max(worst, d)
        if bad:
            print(f"  {f}: {bad}")
            ok = False
        elif worst > tol:
            print(f"  {f}: max relative difference {worst:.3g} > {tol:g}")
            ok = False
        else:
            print(f"  {f}: {worst:.3g}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
