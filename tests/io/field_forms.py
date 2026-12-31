#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Written form of OpenFOAM field files, without their numbers.

  field_forms.py forms <file>...        one line per file: the file's text
                                        from FoamFile on, comments, numbers
                                        and list contents replaced, so that
                                        entries, their order and the
                                        uniform/nonuniform choice remain
  field_forms.py numbers <a> <b> <tol>  the boundaryField numbers of two
                                        files, relative difference (values
                                        under 1e-12 compared absolutely)
"""
import re
import sys

NUM = r'(?<![\w.<])[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?(?![\w.>])'


def form(path):
    s = open(path).read()
    s = s[s.index('FoamFile'):]
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    s = re.sub(r'//[^\n]*', '', s)
    s = re.sub(r'List<(\w+)>\s*\d+\s*\(', r'List<\1> (', s)
    s = re.sub(r'\((?:[^()]|\([^()]*\))*\)', '()', s)
    s = re.sub(NUM, 'N', s)
    s = re.sub(r'\s+', ' ', s).replace(' ;', ';')
    return re.sub(r'location "N";', '', s).strip()


def numbers(path):
    s = open(path).read()
    s = s[s.index('boundaryField'):]
    s = re.sub(r'List<\w+>\s*\d+', 'List', s)
    return [float(x) for x in re.findall(NUM, s)]


if sys.argv[1] == 'forms':
    for p in sys.argv[2:]:
        print(p.rsplit('/', 1)[-1] + ': ' + form(p))
elif sys.argv[1] == 'numbers':
    a, b = numbers(sys.argv[2]), numbers(sys.argv[3])
    if len(a) != len(b):
        print(f'  {len(a)} vs {len(b)} numbers')
        sys.exit(1)
    worst = max((abs(x - y) / (abs(x) if abs(x) > 1e-12 else 1.0) for x, y in zip(a, b)), default=0.0)
    print(f'  {len(a)} numbers within {worst:.1e}')
    sys.exit(0 if worst <= float(sys.argv[4]) else 1)
