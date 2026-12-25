#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# to_v2606.py <case> <none|default>: rewrites a case of make_case.py (and
# add_fa_options.py) in OpenFOAM v2606's form: v2606 banners, the shell in
# region "vibration" with only the mechanical solid properties, its fields
# named ws/h/ps (none) or ws_vibration/... (`suffixing default`), and the
# finite-area options moved to system/finite-area/faOptions.
import glob
import os
import re
import sys

d, mode = sys.argv[1], sys.argv[2]
sfx = '_vibration' if mode == 'default' else ''


def rename(text):
    for f in ('ws', 'h', 'ps', 'as', 'laplaceW', 'laplace2W'):
        text = text.replace(f + '_vibrationShell', f + sfx)
    return text.replace('Version:  v2412', 'Version:  v2606')


for p in glob.glob(d + '/**/*', recursive=True):
    if not os.path.isfile(p) or '/polyMesh/' in p or '/faMesh/' in p or p.endswith('.case') or '/sampled/' in p:
        continue
    try:
        s = open(p).read()
    except UnicodeDecodeError:
        continue
    t = rename(s)
    if os.path.basename(p) == 'pa':
        t = re.sub(r'solid \{[^}]*\}', 'solid { rho 2500; E 7e10; nu 0.22; }' +
                   (' suffixing default;' if mode == 'default' else ''), t)
        t = t.replace('region vibrationShell;', 'region vibration;')
    if os.path.basename(p) == 'faOptions':
        t = t.replace('region          vibrationShell;', 'region          vibration;')
    if t != s:
        open(p, 'w').write(t)

fa = d + '/0/finite-area'
for f in ('ws', 'h', 'ps'):
    old = fa + '/' + f + '_vibrationShell'
    if os.path.exists(old):
        s = open(old).read()
        s = re.sub(r'object\s+\w+;', 'object      %s;' % (f + sfx), s)
        open(fa + '/' + f + sfx, 'w').write(s)
        if sfx != '_vibrationShell':
            os.remove(old)
if os.path.exists(d + '/system/faOptions'):
    os.makedirs(d + '/system/finite-area', exist_ok=True)
    os.replace(d + '/system/faOptions', d + '/system/finite-area/faOptions')
