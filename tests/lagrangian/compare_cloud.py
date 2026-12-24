#!/usr/bin/env python3
"""Compares two OpenFOAM lagrangian cloud directories parcel by parcel.

usage: compare_cloud.py <reference cloud dir> <vela cloud dir> [tolerance] [fields]

Parcels are matched by origId (with origProcId, when the cloud has it). Checks positions, U, d and age (or the
comma-separated fields given, e.g. T,Cp,mass0,YH2O(l)); prints the largest
differences (relative to the field's scale) and exits non-zero when one is
above the tolerance (default 1e-8) or the parcel sets differ.
"""
import os
import re
import sys


def read_list(path):
    text = open(path).read()
    text = re.sub(r"/\*.*?\*/", "", text, flags=re.S)
    text = re.sub(r"//[^\n]*", "", text)
    text = re.sub(r"FoamFile\s*\{.*?\}", "", text, flags=re.S)
    m = re.search(r"(\d+)\s*\{([^}]*)\}", text)
    if m and not re.search(r"\d+\s*\(", text[: m.start()]):
        n = int(m.group(1))
        v = m.group(2).strip()
        return [parse_item(v)] * n
    m = re.search(r"(\d+)\s*\(", text)
    n = int(m.group(1))
    body = text[m.end():]
    items = []
    i = 0
    while len(items) < n:
        while body[i].isspace():
            i += 1
        if body[i] == "(":
            j = body.index(")", i)
            rest = body[j + 1:].lstrip()
            # positions: "(x y z) cell", or OpenFOAM 13's barycentric
            # "(a b c d) cell tetFace tetPt"
            k = j + 1
            if path.endswith("positions"):
                mm = re.match(r"(?:[ \t]*-?\d+)+", body[k:])
                k += mm.end()
            items.append(parse_item(body[i:j + 1]))
            i = k
        else:
            mm = re.match(r"[^\s()]+", body[i:])
            items.append(parse_item(mm.group(0)))
            i += mm.end()
    return items


def parse_item(s):
    s = s.strip()
    if s.startswith("("):
        return tuple(float(x) for x in s[1:-1].split())
    return float(s)


FIELDS = ("positions", "U", "d", "age")


def load(d, fields, byProc=False):
    out = {}
    for f in ("origId",) + tuple(fields):
        out[f] = read_list(d + "/" + f)
    if byProc:
        procs = read_list(d + "/origProcId")
        return {(int(procs[i]), int(o)): {f: out[f][i] for f in out} for i, o in enumerate(out["origId"])}
    return {int(o): {f: out[f][i] for f in out} for i, o in enumerate(out["origId"])}


def main():
    fields = tuple(sys.argv[4].split(",")) if len(sys.argv) > 4 else FIELDS
    # Decomposed clouds (both with origProcId): origId is unique per
    # processor of origin.
    byProc = all(os.path.exists(d + "/origProcId") for d in sys.argv[1:3])
    ref, got = load(sys.argv[1], fields, byProc), load(sys.argv[2], fields, byProc)
    tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-8
    ok = True
    if set(ref) != set(got):
        print("parcel sets differ: %d reference, %d vela, %d common"
              % (len(ref), len(got), len(set(ref) & set(got))))
        ok = False
    common = sorted(set(ref) & set(got))
    for f in fields:
        scale = max((max(abs(x) for x in v[f]) if isinstance(v[f], tuple) else abs(v[f])) for v in ref.values())
        scale = scale or 1.0
        worst, wid = 0.0, -1
        for o in common:
            a, b = ref[o][f], got[o][f]
            diff = max(abs(x - y) for x, y in zip(a, b)) if isinstance(a, tuple) else abs(a - b)
            if diff > worst:
                worst, wid = diff, o
        rel = worst / scale
        print("%-10s max |diff| %.3e (relative %.3e, origId %s)" % (f, worst, rel, wid))
        ok = ok and rel <= tol
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
