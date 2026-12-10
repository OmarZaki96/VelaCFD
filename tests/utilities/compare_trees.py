#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Compare two OpenFOAM case trees file by file.

usage: compare_trees.py <reference> <output> [skip ...]

Every file of both trees (except the skipped top-level names and paths) must
exist in the other, gzipped or not, and hold the same tokens after the
banner, comments, FoamFile header and OBJ timestamp are dropped; numbers agree to 1e-10
relative. Set files (.../sets/...) are compared as unordered collections,
since OpenFOAM writes them in hash order. With VELA_TREES_UNIFORM=1 a
"uniform X" entry also matches a "nonuniform List<T> N(...)" whose N items
all match X (for values that are equal only up to round-off)."""
import sys, os, re, gzip
tol = 1e-10
def toks(path):
    op = gzip.open if path.endswith('.gz') else open
    s = op(path, 'rt', errors='replace').read()
    s = re.sub(r'^# Wavefront OBJ file written [^\n]*', ' ', s, flags=re.M)  # timestamp
    s = re.sub(r'/\*.*?\*/', ' ', s, flags=re.S)
    s = re.sub(r'//[^\n]*', ' ', s)
    s = re.sub(r'FoamFile\s*\{[^}]*\}', ' ', s, count=1)
    return re.findall(r'"[^"]*"|[(){};\[\]]|[^\s(){};\[\]]+', s)
def num(t):
    try: return float(t)
    except ValueError: return None
def group(t, i):
    """End index (exclusive) of the value starting at t[i]: a token or a (...) group."""
    if t[i] != '(': return i + 1
    depth = 0
    for j in range(i, len(t)):
        depth += t[j] == '('
        depth -= t[j] == ')'
        if depth == 0: return j + 1
    return len(t)
def expand_uniform(a, b):
    """a and b with each 'uniform X' expanded where the other has a nonuniform list."""
    x, y, i, j = [], [], 0, 0
    def expand(u, i, n, t, j):  # u[i] == 'uniform', t[j] == 'nonuniform'
        e = group(u, i + 1)
        return ['nonuniform', t[j + 1], t[j + 2], '('] + u[i + 1:e] * n + [')'], e
    while i < len(a) and j < len(b):
        if a[i] == 'uniform' and b[j] == 'nonuniform' and j + 2 < len(b) and b[j + 2].isdigit():
            ex, i = expand(a, i, int(b[j + 2]), b, j); x += ex
            f = group(b, j + 3); y += b[j:f]; j = f
        elif b[j] == 'uniform' and a[i] == 'nonuniform' and i + 2 < len(a) and a[i + 2].isdigit():
            ex, j = expand(b, j, int(a[i + 2]), a, i); y += ex
            e = group(a, i + 3); x += a[i:e]; i = e
        else:
            x.append(a[i]); y.append(b[j]); i += 1; j += 1
    return x + a[i:], y + b[j:]
def same(a, b):
    if len(a) != len(b) and os.environ.get('VELA_TREES_UNIFORM') == '1':
        a, b = expand_uniform(a, b)
    if len(a) != len(b): return f'len {len(a)} vs {len(b)}'
    for i, (x, y) in enumerate(zip(a, b)):
        if x == y: continue
        fx, fy = num(x), num(y)
        if fx is not None and fy is not None and abs(fx - fy) <= tol * max(1, abs(fx), abs(fy)): continue
        return f'token {i}: {x!r} vs {y!r} ctx {" ".join(a[max(0,i-8):i+3])}'
    return None
ref, out = sys.argv[1], sys.argv[2]
skip = set(sys.argv[3:])
bad = 0
for root, _, files in os.walk(ref):
    for f in files:
        p = os.path.join(root, f); rel = os.path.relpath(p, ref)
        if any(rel == s or rel.startswith(s + '/') or f == s for s in skip): continue
        q = os.path.join(out, rel)
        if not os.path.exists(q):
            alt = q[:-3] if q.endswith('.gz') else q + '.gz'
            if os.path.exists(alt): q = alt
            else: print('MISSING', rel); bad += 1; continue
        a_, b_ = toks(p), toks(q)
        if '/sets/' in '/'+rel:
            a_, b_ = sorted(a_), sorted(b_)
        r = same(a_, b_)
        if r: print('DIFF', rel, r); bad += 1
for root, _, files in os.walk(out):
    for f in files:
        rel = os.path.relpath(os.path.join(root, f), out)
        if any(rel == s or rel.startswith(s + '/') or f == s for s in skip): continue
        p = os.path.join(ref, rel)
        if not os.path.exists(p) and not os.path.exists(p + '.gz') and not os.path.exists(p[:-3]): print('EXTRA', rel); bad += 1
print('OK' if not bad else f'{bad} problems')
sys.exit(1 if bad else 0)
