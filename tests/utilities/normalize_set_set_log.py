#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Normalises a setSet log for comparison with OpenFOAM's.

    normalize_set_set_log.py <log> <case-dir>

Keeps the log from "Create time" on; drops the banner lines of warnings
and errors (OpenFOAM's "From function"/"in file" lines name its sources);
writes the absolute case path as CASE; and sorts each run of setsToFaceZone
orientation warnings by face (OpenFOAM prints them in hash-table order of
the face set, Vela in face order).
"""
import os
import re
import sys

log = sys.argv[1]
cases = {os.path.abspath(sys.argv[2]), os.path.realpath(sys.argv[2])}
lines = open(log, errors="replace").read().split("\n")
if "Create time" in lines:
    lines = lines[lines.index("Create time") :]
drop = re.compile(r"^(--> (FOAM|VelaCFD) (Warning|Serious Error)|    From function|    in file)")
lines = [l for l in lines if not drop.match(l)]
for case in cases:
    lines = [l.replace(case + "/", "CASE/") for l in lines]
out, i = [], 0
warn = re.compile(r"^    One of owner or neighbour of internal face (\d+) ")
while i < len(lines):
    if warn.match(lines[i]):
        pairs = []
        while i + 1 < len(lines) and warn.match(lines[i]) and lines[i + 1].startswith("Face:"):
            pairs.append((int(warn.match(lines[i]).group(1)), lines[i], lines[i + 1]))
            i += 2
        for _, a, b in sorted(pairs):
            out += [a, b]
        continue
    out.append(lines[i])
    i += 1
print("\n".join(out))
