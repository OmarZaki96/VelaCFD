#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Writes the rutlandVortex2D initial vortex (system/preProcess of the
# tutorial) into 0/U, 0/p and 0/T from the cell centres 0/C.
# The tutorial does this with a coded function object, which needs a
# compiler set up for OpenFOAM; this writes the same fields from Python.
# Usage: rutland_vortex.py <case>
import re, sys, math
case = sys.argv[1]
def readvec(path):
    s = open(path).read(); i = s.index('internalField')
    m = re.search(r'nonuniform List<vector>\s*(\d+)\s*\(', s[i:]); n = int(m.group(1))
    v = re.findall(r'\(([^()]*)\)', s[i + m.end():])[:n]
    return [tuple(map(float, x.split())) for x in v]
C = readvec(case + '/0/C')
D, UInf, pInf, TInf, gamma = 0.57, 50.0, 101325.0, 224.0, 1.4
A = -0.3 * D * UInf
R = 8314.47 / 28.970278977370906
rho = pInf / (R * TInf)
r2 = (0.5 * D / math.sqrt(math.log(10.0)))**2
U, p, T = [], [], []
for x, y, _ in C:
    Psi = A * math.exp(-0.5 / r2 * (x * x + y * y))
    U.append((UInf - 1 / rho * Psi / r2 * y, 1 / rho * Psi / r2 * x, 0.0))
    pc = pInf - 0.5 / rho * Psi * Psi / r2
    p.append(pc)
    T.append((pc / pInf)**((gamma - 1) / gamma) * TInf)
def put(name, body):
    path = case + '/0/' + name; s = open(path).read()
    m = re.search(r'internalField\s+(uniform[^;]*);', s)
    s = s.replace('$internalField', m.group(1))
    s = re.sub(r'internalField\s+uniform[^;]*;', 'internalField   ' + body + ';', s, count=1)
    open(path, 'w').write(s)
n = len(C)
put('U', 'nonuniform List<vector> %d\n(\n%s\n)\n' % (n, '\n'.join('(%.17g %.17g %.17g)' % u for u in U)))
put('p', 'nonuniform List<scalar> %d\n(\n%s\n)\n' % (n, '\n'.join('%.17g' % v for v in p)))
put('T', 'nonuniform List<scalar> %d\n(\n%s\n)\n' % (n, '\n'.join('%.17g' % v for v in T)))
