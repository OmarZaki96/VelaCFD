#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Perturbs the viscosity of a case, for the must-fail controls of the
# validation gates:
#   perturb_nu.py <case> <factor>    nu *= factor
#   perturb_nu.py <case> ulp         nu = next double above nu
# Handles "nu 1e-05;", "nu [0 2 -1 0 0 0 0] 1e-05;" and "nu nu [..] 1e-05;"
# in constant/transportProperties or constant/physicalProperties.
import math
import os
import re
import sys


def main():
    case, how = sys.argv[1], sys.argv[2]
    for name in ("physicalProperties", "transportProperties"):
        path = os.path.join(case, "constant", name)
        if os.path.exists(path):
            break
    else:
        sys.exit(f"{case}: no transportProperties")
    with open(path) as f:
        text = f.read()
    m = re.search(r"^(\s*nu\b[^;]*?)([-+0-9.eE]+)(\s*;)", text, re.M)
    if not m:
        sys.exit(f"{path}: no nu entry")
    nu = float(m.group(2))
    new = math.nextafter(nu, math.inf) if how == "ulp" else nu * float(how)
    text = text[: m.start(2)] + repr(new) + text[m.end(2):]
    with open(path, "w") as f:
        f.write(text)
    print(f"  control: nu {nu!r} -> {new!r}")


if __name__ == "__main__":
    main()
