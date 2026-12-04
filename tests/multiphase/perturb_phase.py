#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Perturbs one property of a two-phase case, for the must-fail controls of
# the interFoam validation gates:
#   perturb_phase.py <case> <phase> <key> <factor>   value *= factor
#   perturb_phase.py <case> <phase> <key> ulp        value = next double above
# <phase> names the phase dictionary in constant/transportProperties
# ("water"), or "-" for a top-level entry such as sigma. Handles "nu 1e-06;"
# and "nu [0 2 -1 0 0 0 0] 1e-06;".
import math
import os
import re
import sys


def main():
    case, phase, key, how = sys.argv[1:5]
    path = os.path.join(case, "constant", "transportProperties")
    with open(path) as f:
        text = f.read()
    start, end = 0, len(text)
    if phase != "-":
        m = re.search(r"^\s*" + re.escape(phase) + r"\s*\{", text, re.M)
        if not m:
            sys.exit(f"{path}: no dictionary for phase {phase}")
        start = m.end()
        depth, i = 1, start
        while depth:
            depth += {"{": 1, "}": -1}.get(text[i], 0)
            i += 1
        end = i
    pat = re.compile(r"^(\s*" + re.escape(key) + r"\b[^;{]*?)([-+0-9.eE]+)(\s*;)", re.M)
    m = pat.search(text, start, end)
    if not m:
        sys.exit(f"{path}: {key} not found" + ("" if phase == "-" else f" in {phase}"))
    old = float(m.group(2))
    new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
    text = text[: m.start(2)] + repr(new) + text[m.end(2):]
    with open(path, "w") as f:
        f.write(text)
    print(f"{path}: {phase}/{key} {old!r} -> {new!r}")


if __name__ == "__main__":
    main()
