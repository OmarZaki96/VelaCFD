#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare field files written by `vela setFields` and OpenFOAM's setFields:
#   compare_set_fields.py <dirA> <dirB> field...
# For each field: the internal values, and for every patch whether it has a
# value entry and its values, must agree to 1e-12 (relative to the largest
# magnitude in B). ASCII files, plain or gzipped. Exit code 0 when all
# fields pass.
import gzip
import os
import re
import sys


def tokens(text):
    text = re.sub(r"/\*.*?\*/", " ", text, flags=re.S)
    text = re.sub(r"//[^\n]*", " ", text)
    return re.findall(r'"[^"]*"|[(){};]|[^\s(){};]+', text)


def read_values(t, i):
    """Read 'uniform X' or 'nonuniform List<T> N(...)' at t[i]; return (values, next)."""
    kind = t[i]
    i += 1
    if kind == "uniform":
        if t[i] == "(":
            j = t.index(")", i)
            return [[float(x) for x in t[i + 1:j]]], j + 1
        return [[float(t[i])]], i + 1
    if kind != "nonuniform":
        raise ValueError(f"expected uniform/nonuniform, found {kind}")
    i += 1  # List<T>
    n = int(t[i])
    i += 1
    assert t[i] == "("
    i += 1
    vals = []
    while t[i] != ")":
        if t[i] == "(":
            j = t.index(")", i)
            vals.append([float(x) for x in t[i + 1:j]])
            i = j + 1
        else:
            vals.append([float(t[i])])
            i += 1
    if len(vals) != n:
        raise ValueError(f"expected {n} values, read {len(vals)}")
    return vals, i + 1


def skip_block(t, i):
    depth = 0
    while True:
        if t[i] == "{":
            depth += 1
        elif t[i] == "}":
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1


def read_field(path):
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        text = gzip.open(path + ".gz", "rt").read()
    else:
        text = open(path).read()
    t = tokens(text)
    i = 0
    internal = None
    patches = {}
    while i < len(t):
        if t[i] == "FoamFile":
            i = skip_block(t, i + 1)
        elif t[i] == "internalField":
            internal, i = read_values(t, i + 1)
        elif t[i] == "boundaryField":
            i += 2
            while t[i] != "}":
                name = t[i]
                i += 2
                value = None
                while t[i] != "}":
                    if t[i] == "value":
                        value, i = read_values(t, i + 1)
                    elif t[i] == "{":
                        i = skip_block(t, i)
                    else:
                        i += 1
                patches[name] = value
                i += 1
            i += 1
        else:
            i += 1
    return internal, patches


def expand(vals, n):
    return vals * n if len(vals) == 1 and n > 1 else vals


def main():
    a, b, fields = sys.argv[1], sys.argv[2], sys.argv[3:]
    ok = True
    for f in fields:
        ia, pa = read_field(f"{a}/{f}")
        ib, pb = read_field(f"{b}/{f}")
        n = max(len(ia), len(ib))
        ia, ib = expand(ia, n), expand(ib, n)
        scale = max([abs(x) for v in ib for x in v] + [1e-300])
        worst = 0.0
        msgs = []
        if len(ia) != len(ib):
            msgs.append(f"internal size {len(ia)} vs {len(ib)}")
        else:
            worst = max(abs(x - y) for u, v in zip(ia, ib) for x, y in zip(u, v))
        if set(pa) != set(pb):
            msgs.append(f"patches {sorted(pa)} vs {sorted(pb)}")
        for p in sorted(set(pa) & set(pb)):
            va, vb = pa[p], pb[p]
            if (va is None) != (vb is None):
                msgs.append(f"patch {p}: value entry {'present' if va else 'missing'} vs "
                            f"{'present' if vb else 'missing'}")
                continue
            if va is None:
                continue
            m = max(len(va), len(vb))
            va, vb = expand(va, m), expand(vb, m)
            if len(va) != len(vb):
                msgs.append(f"patch {p}: size {len(va)} vs {len(vb)}")
                continue
            d = max(abs(x - y) for u, v in zip(va, vb) for x, y in zip(u, v))
            if d > 1e-12 * scale:
                msgs.append(f"patch {p}: max difference {d:.3g}")
        if worst > 1e-12 * scale:
            msgs.append(f"internal max difference {worst:.3g}")
        status = "ok" if not msgs else "FAIL"
        print(f"  {f}: {status}" + ("" if not msgs else " (" + "; ".join(msgs) + ")"))
        ok = ok and not msgs
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
