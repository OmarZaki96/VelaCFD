#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Perturbs the viscosity of a compressible case, for the must-fail controls
# of the validation gates:
#   perturb_mu.py <case> <factor>    mu (const), As (sutherland) or mu0 (WLF) *= factor
#   perturb_mu.py <case> ulp         the same entry = next double above it
#   perturb_mu.py <case> <how> <key> the same for another entry (e.g. Cp)
# Edits constant/thermophysicalProperties.
import math
import os
import re
import sys


def main():
    case, how = sys.argv[1], sys.argv[2]
    path = os.path.join(case, "constant", "thermophysicalProperties")
    with open(path) as f:
        text = f.read()
    m = None
    for key in sys.argv[3:4] or ("mu", "As", "mu0"):
        m = re.search(r"^(\s*" + key + r"\s+)([-+0-9.eE]+)(\s*;)", text, re.M)
        if m:
            break
    if not m:
        sys.exit(f"{path}: no {' or '.join(sys.argv[3:4] or ('mu', 'As', 'mu0'))} entry")
    old = float(m.group(2))
    new = math.nextafter(old, math.inf) if how == "ulp" else old * float(how)
    text = text[: m.start(2)] + repr(new) + text[m.end(2):]
    with open(path, "w") as f:
        f.write(text)
    print(f"  control: {key} {old!r} -> {new!r}")


if __name__ == "__main__":
    main()
