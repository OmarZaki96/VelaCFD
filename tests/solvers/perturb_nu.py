#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Perturbs the viscosity of a case, for the must-fail controls of the
# validation gates:
#   perturb_nu.py <case> <factor>    nu *= factor
#   perturb_nu.py <case> ulp         nu = next double above nu
# Handles "nu 1e-05;", "nu [0 2 -1 0 0 0 0] 1e-05;" and "nu nu [..] 1e-05;"
# in constant/transportProperties or constant/physicalProperties. Cases with
# a generalised-Newtonian transportModel have no nu: their nu0 is perturbed.
# scalarTransportFoam cases have no viscosity: their diffusivity DT is.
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
        model = re.search(r"^\s*transportModel\s+(\w+)\s*;", text, re.M)
        if model and model.group(1) != "Newtonian":
            coeffs = re.search(model.group(1) + r"Coeffs\s*\{", text)
            start = coeffs.end() if coeffs else 0
            m = re.compile(r"^(\s*nu0\b[^;]*?)([-+0-9.eE]+)(\s*;)", re.M).search(text, start)
    name = "nu"
    if not m:
        m = re.search(r"^(\s*DT\b[^;]*?)([-+0-9.eE]+)(\s*;)", text, re.M)
        name = "DT"
    if not m:
        sys.exit(f"{path}: no nu entry")
    nu = float(m.group(2))
    new = math.nextafter(nu, math.inf) if how == "ulp" else nu * float(how)
    text = text[: m.start(2)] + repr(new) + text[m.end(2):]
    with open(path, "w") as f:
        f.write(text)
    print(f"  control: {name} {nu!r} -> {new!r}")


if __name__ == "__main__":
    main()
