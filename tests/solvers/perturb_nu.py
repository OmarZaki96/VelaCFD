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
# a generalised-Newtonian transportModel have no nu: their nu0 is perturbed
# (Casson, which has none: m).
# scalarTransportFoam and laplacianFoam cases have no viscosity: their
# diffusivity DT is (the field 0/DT when the case has one). financialFoam
# cases: the volatility sigma in constant/financialProperties. Maxwell
# (viscoelastic) cases: the polymer viscosity nuM, which dominates nu.
# moveDynamicMesh and moveMesh cases (no flow): the second coefficient of a
# `directional (a b c)` motion diffusivity in constant/dynamicMeshDict, else
# its first `omega` (a rotating motion), else the z component of a
# surfaceDisplacement `velocity` in 0/pointDisplacement.
import math
import os
import re
import sys


def scale(text, m, how, name, path):
    nu = float(m.group(2))
    new = math.nextafter(nu, math.inf) if how == "ulp" else nu * float(how)
    text = text[: m.start(2)] + repr(new) + text[m.end(2):]
    with open(path, "w") as f:
        f.write(text)
    print(f"  control: {name} {nu!r} -> {new!r}")


def scale_field(path, how):
    # Every value of the internalField list (or its uniform value).
    with open(path) as f:
        text = f.read()
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\(([^)]*)\)", text)
    if not m:
        m = re.search(r"internalField\s+uniform\s+()([-+0-9.eE]+)", text)
        return scale(text, m, how, "DT (field)", path)
    vals = [float(x) for x in m.group(1).split()]
    new = [math.nextafter(x, math.inf) if how == "ulp" else x * float(how) for x in vals]
    body = "\n" + "\n".join(repr(x) for x in new) + "\n"
    text = text[: m.start(1)] + body + text[m.end(1):]
    with open(path, "w") as f:
        f.write(text)
    print(f"  control: DT field x {how}")


def main():
    case, how = sys.argv[1], sys.argv[2]
    with open(os.path.join(case, "system", "controlDict")) as f:
        moving_only = re.search(r"^\s*application\s+(moveDynamicMesh|moveMesh)\s*;", f.read(), re.M)
    if moving_only:
        dm = os.path.join(case, "constant", "dynamicMeshDict")
        with open(dm) as f:
            text = f.read()
        m = re.search(r"^(\s*diffusivity\s+directional\s*\(\s*[-+0-9.eE]+\s+)([-+0-9.eE]+)", text, re.M)
        if m:
            return scale(text, m, how, "directional diffusivity", dm)
        m = re.search(r"^(\s*omega\s+)([-+0-9.eE]+)(\s*;)", text, re.M)
        if m:
            return scale(text, m, how, "omega", dm)
        # surfaceDisplacement: the z clip velocity in 0/pointDisplacement.
        pd = os.path.join(case, "0", "pointDisplacement")
        with open(pd) as f:
            text = f.read()
        m = re.search(r"^(\s*velocity\s*\(\s*[-+0-9.eE]+\s+[-+0-9.eE]+\s+)([-+0-9.eE]+)", text, re.M)
        if not m:
            sys.exit(f"{dm}: no directional diffusivity, omega or surfaceDisplacement velocity to perturb")
        return scale(text, m, how, "surfaceDisplacement velocity", pd)
    if os.path.exists(os.path.join(case, "0", "DT")):
        return scale_field(os.path.join(case, "0", "DT"), how)
    fin = os.path.join(case, "constant", "financialProperties")
    if os.path.exists(fin):
        with open(fin) as f:
            text = f.read()
        m = re.search(r"^(\s*sigma\b[^;]*?)([-+0-9.eE]+)(\s*;)", text, re.M)
        return scale(text, m, how, "sigma", fin)
    for name in ("momentumTransport", "turbulenceProperties"):
        tp = os.path.join(case, "constant", name)
        if os.path.exists(tp):
            with open(tp) as f:
                text = f.read()
            if re.search(r"^\s*(laminarModel|model)\s+Maxwell\s*;", text, re.M):
                m = re.search(r"^(\s*nuM\b[^;]*?)([-+0-9.eE]+)(\s*;)", text, re.M)
                return scale(text, m, how, "nuM", tp)
            break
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
            if not m:  # Casson: no nu0, its plastic viscosity m
                m = re.compile(r"^(\s*m\b[^;]*?)([-+0-9.eE]+)(\s*;)", re.M).search(text, start)
    name = "nu"
    if not m:
        m = re.search(r"^(\s*DT\b[^;]*?)([-+0-9.eE]+)(\s*;)", text, re.M)
        name = "DT"
    if not m:
        sys.exit(f"{path}: no nu entry")
    scale(text, m, how, name, path)


if __name__ == "__main__":
    main()
