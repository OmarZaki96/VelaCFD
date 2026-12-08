#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Byte comparison of surfaceFeatureExtract outputs.

usage: compare_feature_edges.py <reference case> <output case>

The .eMesh files of constant/triSurface and every file of
constant/extendedFeatureEdgeMesh must exist in both cases and agree byte
for byte after the FoamFile header (OBJ files: after the line with the
date they were written)."""
import glob, os, re, sys
ref, out = sys.argv[1], sys.argv[2]
def files(d):
    return sorted(os.path.relpath(p, d) for p in glob.glob(d + '/constant/triSurface/*.eMesh') +
                  glob.glob(d + '/constant/extendedFeatureEdgeMesh/*'))
def body(p):
    b = open(p, 'rb').read()
    if p.endswith('.obj'):
        return re.sub(rb'^# Wavefront OBJ file written [^\n]*\n', b'', b)
    i = b.find(b'\n// * * *')
    return b[i:] if i >= 0 else b
a, b = files(ref), files(out)
bad = 0
for rel in sorted(set(a) | set(b)):
    if rel not in b: print('MISSING', rel); bad += 1; continue
    if rel not in a: print('EXTRA', rel); bad += 1; continue
    x, y = body(os.path.join(ref, rel)), body(os.path.join(out, rel))
    if x != y:
        i = next((k for k in range(min(len(x), len(y))) if x[k] != y[k]), min(len(x), len(y)))
        print('DIFF', rel, 'at byte', i, repr(x[max(0, i - 40):i + 20]), 'vs', repr(y[max(0, i - 40):i + 20])); bad += 1
print('OK' if not bad else f'{bad} problems')
sys.exit(1 if bad else 0)
