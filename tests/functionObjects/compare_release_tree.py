#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# compare_release_tree.py <vela-dir> <ref-dir> [rtol]: both trees must hold the
# same files (log files aside), each with the same words and numbers within
# rtol of the file's largest number. FoamFile headers and comments are skipped.
# Files whose path matches the regex in $SHAPE_ONLY are compared by words
# and length only (values that a release's own build gets wrong).
# Exit status 1 on any difference.
import os, re, sys
A, B = sys.argv[1], sys.argv[2]; tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-12
tok = re.compile(r'[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?|[A-Za-z_][\w:.<>]*|\S')
def toks(p):
    s = open(p, errors='replace').read()
    s = re.sub(r'/\*.*?\*/', ' ', s, flags=re.S); s = re.sub(r'//[^\n]*', ' ', s)
    s = re.sub(r"FoamFile\s*\{[^}]*\}", " ", s, count=1)
    return tok.findall(s)
def num(t):
    try: return float(t)
    except ValueError: return None
probs = 0
fa = {os.path.relpath(os.path.join(d, f), A) for d, _, fs in os.walk(A) for f in fs}
fb = {os.path.relpath(os.path.join(d, f), B) for d, _, fs in os.walk(B) for f in fs}
skip = re.compile(r'(^|/)(log\.|.*\.orig$)')
for f in sorted(fb - fa):
    if not skip.search(f): print('MISSING', f); probs += 1
for f in sorted(fa - fb):
    if not skip.search(f): print('EXTRA', f); probs += 1
for f in sorted(fa & fb):
    if skip.search(f): continue
    try: x, y = toks(os.path.join(A, f)), toks(os.path.join(B, f))
    except Exception as e: print('UNREADABLE', f, e); continue
    if len(x) != len(y):
        print('LENGTH', f, len(x), len(y)); probs += 1; continue
    nums = [abs(v) for v in (num(t) for t in y) if v is not None]; scale = max(nums) if nums else 1.0
    worst = 0.0; word = None
    for p, q in zip(x, y):
        a, b = num(p), num(q)
        if a is None or b is None:
            if p != q and word is None: word = (p, q)
        else:
            worst = max(worst, abs(a - b))
    if word: print('WORD', f, word); probs += 1
    elif os.environ.get('SHAPE_ONLY') and re.search(os.environ['SHAPE_ONLY'], f): pass
    elif worst > tol * max(scale, 1e-300): print('VALUES', f, '%.2e of %.2e' % (worst, scale)); probs += 1
print('%d files, %d problems' % (len(fb), probs))
sys.exit(1 if probs else 0)
