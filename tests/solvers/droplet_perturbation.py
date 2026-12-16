#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# The boundary values of the contaminatedDroplet2D tutorial's makePerturbation
# utility (a compiled tool): writes the freeSurface point velocities of
# 0/pointMotionU, (s - 1) (x, y, 0)/deltaT with s = 1 + 0.02 cos(4 atan2(y, x)),
# in the order of the patch's points (first appearance along its faces).
# One moveDynamicMesh step with a plain dynamicMotionSolverFvMesh then moves
# the mesh as makePerturbation does.
#   droplet_perturbation.py <case> <deltaT>
import math
import re
import sys


def body(path):
    s = open(path).read()
    s = re.sub(r'/\*.*?\*/', '', s, flags=re.S)
    s = re.sub(r'//[^\n]*', '', s)
    h = s.index('FoamFile')
    return s[h:][s[h:].index('}') + 1:]


def counted(path):
    s = body(path)
    i = s.index('(')
    return int(s[:i].split()[-1]), s[i + 1:]


def main():
    case, dt = sys.argv[1], float(sys.argv[2])
    n, s = counted(case + '/constant/polyMesh/points')
    num = r'([^\s()]+)'
    pts = [tuple(map(float, m)) for m in re.findall(r'\(\s*' + num + r'\s+' + num + r'\s+' + num + r'\s*\)', s)][:n]
    n, s = counted(case + '/constant/polyMesh/faces')
    faces = [list(map(int, m.split())) for m in re.findall(r'\d+\s*\(([^)]*)\)', s)][:n]
    m = re.search(r'freeSurface\s*\{([^}]*)\}', body(case + '/constant/polyMesh/boundary'))
    nf = int(re.search(r'nFaces\s+(\d+)', m.group(1)).group(1))
    sf = int(re.search(r'startFace\s+(\d+)', m.group(1)).group(1))
    order, seen = [], set()
    for f in faces[sf:sf + nf]:
        for p in f:
            if p not in seen:
                seen.add(p)
                order.append(p)
    vals = []
    for p in order:
        x, y, _ = pts[p]
        s = 0.02 * math.cos(4 * math.atan2(y, x))
        vals.append((s * x / dt, s * y / dt, 0.0))
    text = 'nonuniform List<vector> %d\n(\n%s\n)' % (len(vals), '\n'.join('(%.17g %.17g %.17g)' % v for v in vals))
    path = case + '/0/pointMotionU'
    src = open(path).read()
    new, k = re.subn(r'(freeSurface\s*\{[^}]*value\s+)uniform \(0 0 0\)', lambda mm: mm.group(1) + text, src)
    if k != 1:
        sys.exit(path + ': no freeSurface value to set')
    open(path, 'w').write(new)


if __name__ == '__main__':
    main()
