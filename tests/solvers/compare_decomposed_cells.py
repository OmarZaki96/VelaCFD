#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""compare_decomposed_cells.py <serial time dir> <decomposed case> <time> <tol> fields...

The cell values of every processor of a decomposed run against a serial run,
matched by processor<N>/constant/polyMesh/cellProcAddressing (for runs whose
processor meshes change topology, which reconstructPar cannot reassemble).
Exits 1 when a field's largest difference over its largest serial value
exceeds tol."""
import sys, os, re, gzip
def opn(p):
    if os.path.exists(p): return open(p, 'rb')
    return gzip.open(p + '.gz', 'rb')
def internal(path):
    s = opn(path).read().decode()
    i = s.index('internalField')
    j = s.index(';', i)
    head = s[i:j]
    if 'nonuniform' not in head:
        m = re.search(r'uniform\s+(\(([^)]*)\)|\S+)', head)
        return None, m.group(2) or m.group(1)
    k = s.index('(', s.index('List<', i))
    n = int(s[s.index('>', i) + 1:k].split()[-1])
    body = s[k + 1:]
    vals = []
    if s[s.index('List<', i) + 5:s.index('>', i)] == 'vector':
        for m in re.finditer(r'\(([^()]*)\)', body):
            vals.append([float(x) for x in m.group(1).split()])
            if len(vals) == n: break
    else:
        toks = body.split(')', 1)[0].split()
        vals = [[float(x)] for x in toks[:n]]
    return vals, None
def labels(path):
    s = opn(path).read().decode()
    k = s.index('(', s.index('}') if '}' in s else 0)
    return [int(x) for x in s[k + 1:].split(')', 1)[0].split()]
ser, case, t, tol, fields = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), sys.argv[5:]
procs = sorted(d for d in os.listdir(case) if d.startswith('processor'))
worst = 0.0
for f in fields:
    ref, _ = internal(os.path.join(ser, f))
    scale = max(max(abs(x) for x in v) for v in ref) or 1.0
    md = 0.0
    for p in procs:
        addr = labels(os.path.join(case, p, 'constant/polyMesh/cellProcAddressing'))
        v, u = internal(os.path.join(case, p, t, f))
        for i, c in enumerate(addr):
            md = max(md, max(abs(a - b) for a, b in zip(v[i], ref[c])))
    print('  %s: max |diff| = %.3e (rel %.2e)' % (f, md, md / scale))
    worst = max(worst, md / scale)
sys.exit(1 if worst > tol else 0)
