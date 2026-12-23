# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Independent checks of a wrapped OBJ surface: every edge in exactly two
# triangles running opposite ways, enclosed volume (divergence theorem)
# and area by group. Prints "edges <bad> volume <v> area <group> <a> ...".
import sys
from collections import defaultdict

V, F, G = [], [], []
g = ""
for line in open(sys.argv[1]):
    s = line.split()
    if not s:
        continue
    if s[0] == "v":
        V.append([float(x) for x in s[1:4]])
    elif s[0] == "g":
        g = s[1]
    elif s[0] == "f":
        F.append([int(x.split("/")[0]) - 1 for x in s[1:4]])
        G.append(g)
edges = defaultdict(int)
for f in F:
    for k in range(3):
        edges[(f[k], f[(k + 1) % 3])] += 1
bad = sum(1 for (a, b), n in edges.items() if n != 1 or edges.get((b, a), 0) != 1)
vol = 0.0
area = defaultdict(float)
for f, g in zip(F, G):
    a, b, c = (V[i] for i in f)
    vol += (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0]) + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6
    u = [b[k] - a[k] for k in range(3)]
    w = [c[k] - a[k] for k in range(3)]
    n = [u[1] * w[2] - u[2] * w[1], u[2] * w[0] - u[0] * w[2], u[0] * w[1] - u[1] * w[0]]
    area[g] += 0.5 * sum(x * x for x in n) ** 0.5
print("edges", bad, "volume", "%.6f" % vol, "area", " ".join("%s %.6f" % kv for kv in sorted(area.items())))
