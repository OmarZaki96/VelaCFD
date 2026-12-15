#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turns a meshed incompressible channel case (inlet, outlet, walls and
coupled patches, e.g. the oscillatingInlet*2D tutorials) into a laminar
rhoPimpleFoam case: writes 0/U, 0/p and 0/T for every patch of
constant/polyMesh/boundary (air at 1e5 Pa and 300 K, 1 m/s at the inlet)
and copies constant/thermophysicalProperties, constant/turbulenceProperties
and system/fvSchemes, fvSolution from a template rhoPimpleFoam case.

Usage: rho_channel_variant.py <case> <template-case>
"""
import os
import re
import shutil
import sys

CONSTRAINT = {"cyclic", "cyclicAMI", "cyclicACMI", "cyclicPeriodicAMI", "empty", "wedge", "symmetryPlane",
              "symmetry", "processor", "processorCyclic"}


def patches(case):
    text = open(os.path.join(case, "constant/polyMesh/boundary")).read()
    body = text[text.index("(", text.index("FoamFile") + 1):]
    out = []
    for m in re.finditer(r"([A-Za-z0-9_]+)\s*\{([^}]*)\}", body):
        t = re.search(r"\btype\s+([A-Za-z]+)\s*;", m.group(2)).group(1)
        out.append((m.group(1), t))
    return out


def field(name, cls, dims, internal, entries):
    s = ("FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
         "dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n" % (cls, name, dims, internal))
    for n, e in entries:
        s += "    %s { %s }\n" % (n, e)
    return s + "}\n"


def main():
    case, tmpl = sys.argv[1], sys.argv[2]
    ps = patches(case)
    U, p, T = [], [], []
    for n, t in ps:
        if t in CONSTRAINT:
            # cyclicACMI needs a value (its non-overlap patch may come later).
            v = t == "cyclicACMI"
            t = "cyclicAMI" if t == "cyclicPeriodicAMI" else t  # its field type (setConstraintTypes)
            U.append((n, "type %s;%s" % (t, " value uniform (0 0 0);" if v else "")))
            p.append((n, "type %s;%s" % (t, " value uniform 100000;" if v else "")))
            T.append((n, "type %s;%s" % (t, " value uniform 300;" if v else "")))
        elif n == "inlet":
            U.append((n, "type fixedValue; value uniform (1 0 0);"))
            p.append((n, "type zeroGradient;"))
            T.append((n, "type fixedValue; value uniform 300;"))
        elif n == "outlet":
            U.append((n, "type inletOutlet; inletValue uniform (0 0 0); value uniform (0 0 0);"))
            p.append((n, "type fixedValue; value uniform 100000;"))
            T.append((n, "type inletOutlet; inletValue uniform 300; value uniform 300;"))
        else:
            U.append((n, "type noSlip;"))
            p.append((n, "type zeroGradient;"))
            T.append((n, "type zeroGradient;"))
    z = os.path.join(case, "0")
    shutil.rmtree(z, ignore_errors=True)
    os.makedirs(z)
    open(os.path.join(z, "U"), "w").write(field("U", "volVectorField", "[0 1 -1 0 0 0 0]", "(0 0 0)", U))
    open(os.path.join(z, "p"), "w").write(field("p", "volScalarField", "[1 -1 -2 0 0 0 0]", "100000", p))
    open(os.path.join(z, "T"), "w").write(field("T", "volScalarField", "[0 0 0 1 0 0 0]", "300", T))
    for f in ("constant/thermophysicalProperties", "constant/turbulenceProperties", "system/fvSchemes",
              "system/fvSolution"):
        shutil.copy(os.path.join(tmpl, f), os.path.join(case, f))
    for f in ("constant/transportProperties", "0.orig"):
        q = os.path.join(case, f)
        if os.path.isdir(q):
            shutil.rmtree(q)
        elif os.path.exists(q):
            os.remove(q)


if __name__ == "__main__":
    main()
