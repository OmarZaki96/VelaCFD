#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Compare the fields of two cases whose meshes are the same geometry
# numbered differently (redistributePar's reconstructed mesh against the
# undecomposed one): cells matched on their centres, faces on theirs.
# Face values change sign with the face's orientation (each face's area
# vector turned to point along +x, +y or +z, whichever dominates).
#
# Usage: compare_by_position.py <caseA> <caseB> <tol> <time> <field>...
# Each case's mesh at a time: the latest <time>/polyMesh not after it with
# faces, else constant/polyMesh. ASCII files only. Exit 1 on a mismatch
# (max |a - b| > tol * max |b| + 1e-300).
import os
import re
import sys


def body(path):
    s = open(path).read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//[^\n]*", "", s)
    i = s.find("FoamFile")
    if i >= 0:
        s = s[s.index("}", i) + 1:]
    return s


def numbers(text):
    return [float(x) for x in re.findall(r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?", text)]


def list_after(s, pos=0):
    # A list "N ( ... )" or "N{v}" or "0()" starting at pos: (items, end).
    m = re.compile(r"(\d+)\s*([({])").search(s, pos)
    n = int(m.group(1))
    if m.group(2) == "{":
        e = s.index("}", m.end())
        return [s[m.end():e].strip()] * n, e + 1
    depth, i, start = 1, m.end(), m.end()
    items, cur = [], start
    while depth:
        c = s[i]
        if c == "(":
            if depth == 1:
                cur = i
            depth += 1
        elif c == ")":
            depth -= 1
            if depth == 1:
                items.append(s[cur:i + 1])
        i += 1
    if not items and n:
        items = s[start:i - 1].split()
    return items, i


def mesh_dir(case, time):
    best = None
    for d in os.listdir(case):
        try:
            t = float(d)
        except ValueError:
            continue
        if t <= float(time) + 1e-12 and os.path.exists(os.path.join(case, d, "polyMesh", "faces")):
            if best is None or t > best[0]:
                best = (t, d)
    return os.path.join(case, best[1] if best else "constant", "polyMesh")


def read_mesh(d):
    pts = [tuple(numbers(p)) for p in list_after(body(os.path.join(d, "points")))[0]]
    fs = []
    for f in list_after(body(os.path.join(d, "faces")))[0]:
        v = f[f.index("(") + 1:-1].split()
        fs.append([int(x) for x in v])
    own = [int(x) for x in list_after(body(os.path.join(d, "owner")))[0]]
    nb = [int(x) for x in list_after(body(os.path.join(d, "neighbour")))[0]]
    b = body(os.path.join(d, "boundary"))
    patches = {}
    for m in re.finditer(r"(\w+)\s*\{([^}]*)\}", b):
        kv = dict(re.findall(r"(\w+)\s+([^;]+);", m.group(2)))
        patches[m.group(1)] = (int(kv["startFace"]), int(kv["nFaces"]))
    ncell = max(own + nb) + 1 if own else 0
    cellpts = [set() for _ in range(ncell)]
    for f, verts in enumerate(fs):
        cellpts[own[f]].update(verts)
        if f < len(nb):
            cellpts[nb[f]].update(verts)
    cc = [tuple(sum(pts[p][k] for p in s) / len(s) for k in range(3)) for s in cellpts]
    fc, sg = [], []
    for verts in fs:
        c = tuple(sum(pts[p][k] for p in verts) / len(verts) for k in range(3))
        n = [0.0, 0.0, 0.0]
        for i, p in enumerate(verts):
            a, q = pts[p], pts[verts[(i + 1) % len(verts)]]
            n[0] += (a[1] - q[1]) * (a[2] + q[2])
            n[1] += (a[2] - q[2]) * (a[0] + q[0])
            n[2] += (a[0] - q[0]) * (a[1] + q[1])
        k = max(range(3), key=lambda j: abs(n[j]))
        fc.append(c)
        sg.append(1.0 if n[k] > 0 else -1.0)
    return dict(cc=cc, fc=fc, sg=sg, nInternal=len(nb), patches=patches)


def key(x, scale):
    return tuple(round(v / scale) for v in x)


def field(path, n):
    s = body(path)
    m = re.search(r"internalField\s+(uniform|nonuniform)", s)
    rest = s[m.end():]
    if m.group(1) == "uniform":
        v = numbers(rest[:rest.index(";")])
        internal = [v] * n
    else:
        items, _ = list_after(rest)
        internal = [numbers(x) for x in items]
    bf = s[s.index("boundaryField"):]
    patches = {}
    for pm in re.finditer(r"\n    (\w+)\s*\n\s*\{", bf):
        seg = bf[pm.end():]
        vm = re.search(r"value\s+(uniform|nonuniform)", seg[:seg.find("\n    }")])
        if not vm:
            continue
        r2 = seg[vm.end():]
        if vm.group(1) == "uniform":
            patches[pm.group(1)] = ("u", numbers(r2[:r2.index(";")]))
        else:
            items, _ = list_after(r2)
            patches[pm.group(1)] = ("n", [numbers(x) for x in items])
    return internal, patches


def main():
    a, b, tol, t = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    ma, mb = read_mesh(mesh_dir(a, t)), read_mesh(mesh_dir(b, t))
    allc = [x for c in mb["cc"] for x in c]
    scale = 1e-9 * (max(allc) - min(allc) or 1.0)
    bad = 0
    for name in sys.argv[5:]:
        surface = name.startswith("phi")
        fa, pa = field(os.path.join(a, t, name), 0)
        fb, pb = field(os.path.join(b, t, name), 0)
        if surface:
            ca, cb, n = ma["fc"][:ma["nInternal"]], mb["fc"][:mb["nInternal"]], mb["nInternal"]
        else:
            ca, cb, n = ma["cc"], mb["cc"], len(mb["cc"])
        if len(fa) == 1 and len(ca) > 1:
            fa = fa * len(ca)
        if len(fb) == 1 and len(cb) > 1:
            fb = fb * len(cb)
        ia = {key(x, scale): i for i, x in enumerate(ca)}
        diff, ref = 0.0, 0.0
        for j, x in enumerate(cb):
            i = ia[key(x, scale)]
            sa = ma["sg"][i] if surface else 1.0
            sb = mb["sg"][j] if surface else 1.0
            for u, v in zip(fa[i], fb[j]):
                diff = max(diff, abs(sa * u - sb * v))
                ref = max(ref, abs(v))
        # Boundary values, patch by patch.
        for pn, (st, nf) in mb["patches"].items():
            if pn not in pb or pn not in ma["patches"] or pn not in pa or nf == 0:
                continue
            if (pa[pn][0] == "n" and not pa[pn][1]) or (pb[pn][0] == "n" and not pb[pn][1]):
                continue  # empty patches
            sta, nfa = ma["patches"][pn]
            if nf != nfa:
                print("  %s %s: patch sizes differ" % (name, pn))
                bad += 1
                continue
            va = pa[pn][1] if pa[pn][0] == "n" else [pa[pn][1]] * nf
            vb = pb[pn][1] if pb[pn][0] == "n" else [pb[pn][1]] * nf
            ia2 = {key(ma["fc"][sta + i], scale): i for i in range(nfa)}
            for j in range(nf):
                i = ia2[key(mb["fc"][st + j], scale)]
                for u, v in zip(va[i], vb[j]):
                    diff = max(diff, abs(u - v))
                    ref = max(ref, abs(v))
        ok = diff <= tol * ref + 1e-300
        print("  %s/%s: max |diff| = %.3e (max |ref| = %.3e)%s" % (t, name, diff, ref, "" if ok else "  FAILED"))
        bad += not ok
    sys.exit(1 if bad else 0)


main()
