#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Make the air of a reactingMultiphaseEulerFoam bubble-column case a
multi-component phase (air and H2O).

Usage: euler_species_variant.py <case-dir> <bubbleColumnEvaporating-tutorial-dir> [evaporating]

The case is a column case of the reactingMultiphaseEulerFoam gate (25 x 75
cells, 0.15 x 1 m). The air phase takes the gas thermophysical properties of
the reactingTwoPhaseEulerFoam bubbleColumnEvaporating tutorial (heRhoThermo,
multiComponentMixture of air and H2O, janaf/sutherland, inert air) and
becomes a multiComponentPhaseModel (Sct 0.7). The vapour mass fraction is
seeded between 0.005 and 0.035 (0.02 at the inlet), so the species equation
has convection and diffusion from the first step. The species are solved
with upwind convection to 1e-14.

With "evaporating" the system becomes an
interfaceCompositionPhaseChangeMultiphaseSystem: two-resistance heat
transfer on every pair (spherical on the dispersed side, RanzMarshall on the
continuous side, as the tutorial), saturated H2O (Arden Buck) on the air side
of the air-water pair with spherical/Frossling mass transfer, and the
tutorial's 0/1 heatTransfer and massTransfer blending, so water evaporates
into the unsaturated air. Every phase keeps at least 0.01 in every cell
(and at the outlet inflow): where two phases are both absent their pair's
heat transfer coefficients vanish, and the interface temperature Newton
step divides by SMALL (OpenFOAM's own Tf reaches 1e23 there). The water
takes the tutorial liquid's formation enthalpy (Hf -1.5879e7, molWeight
18.0153), so the latent heat Ha_H2O(gas) - Ha_water is the physical one.
"""

import math
import re
import sys

case, tut = sys.argv[1], sys.argv[2]
evaporating = len(sys.argv) > 3 and sys.argv[3] == "evaporating"
NX, NY = 25, 75


def read(path):
    with open(path) as f:
        return f.read()


def write(path, text):
    with open(path, "w") as f:
        f.write(text)


# Thermophysical properties: the tutorial's gas mixture.
t = read(tut + "/constant/thermophysicalProperties.gas")
t = t.replace("thermophysicalProperties.gas", "thermophysicalProperties.air")
assert "multiComponentMixture" in t and "inertSpecie air;" in t
write(case + "/constant/thermophysicalProperties.air", t)

# The phase model.
pp = read(case + "/constant/phaseProperties")
new = re.sub(r"(\nair\n\{\n\s*type\s+)purePhaseModel;", r"\1multiComponentPhaseModel;\n    Sct 0.7;", pp, count=1)
assert new != pp, "air phase not found"
write(case + "/constant/phaseProperties", new)

# Fields: seeded vapour, air the remainder.
cells = [((i + 0.5) * 0.15 / NX, (j + 0.5) / NY) for j in range(NY) for i in range(NX)]
y = [0.02 + 0.015 * math.sin(8 * yy + 25 * x) for x, yy in cells]


def field(name, vals, inlet):
    body = "\n".join("%.17g" % v for v in vals)
    return (
        "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class volScalarField;\n"
        '    location "0";\n    object %s;\n}\n\n'
        "dimensions [0 0 0 0 0 0 0];\n\n"
        "internalField nonuniform List<scalar>\n%d\n(\n%s\n);\n\n"
        "boundaryField\n{\n"
        "    inlet\n    {\n        type fixedValue;\n        value uniform %s;\n    }\n"
        "    outlet\n    {\n        type inletOutlet;\n        phi phi.air;\n"
        "        inletValue uniform %s;\n        value uniform %s;\n    }\n"
        "    walls\n    {\n        type zeroGradient;\n    }\n}\n" % (name, len(vals), body, inlet, inlet, inlet)
    )


write(case + "/0/H2O.air", field("H2O.air", y, "0.02"))
write(case + "/0/air.air", field("air.air", [1 - v for v in y], "0.98"))

# Solver and scheme.
fs = read(case + "/system/fvSolution")
new = re.sub(
    r"(\nsolvers\n\{\n)",
    r'\1    "Yi.*"\n    {\n        solver smoothSolver;\n        smoother symGaussSeidel;\n'
    r"        tolerance 1e-14;\n        relTol 0;\n        maxIter 5000;\n        minIter 1;\n"
    r"        residualAlpha 1e-8;\n    }\n",
    fs,
    count=1,
)
assert new != fs, "fvSolution solvers not found"
write(case + "/system/fvSolution", new)
sc = read(case + "/system/fvSchemes")
new = re.sub(r"(\ndivSchemes\n\{\n)", r'\1    "div\\(alphaRhoPhi.*,Yi\\)" Gauss upwind;\n', sc, count=1)
assert new != sc, "divSchemes not found"
write(case + "/system/fvSchemes", new)

if evaporating:
    pp = read(case + "/constant/phaseProperties")
    phases = re.search(r"\nphases\s*\(([^)]*)\);", pp).group(1).split()
    t = pp.replace("type basicMultiphaseSystem;", "type interfaceCompositionPhaseChangeMultiphaseSystem;")
    assert t != pp
    # Blending: heatTransfer and massTransfer, 0/1 limits.
    lim = "".join(
        "        minPartlyContinuousAlpha.%s 0;\n        minFullyContinuousAlpha.%s 1;\n" % (p, p) for p in phases
    )
    blend = "".join("    %s\n    {\n        type linear;\n%s    }\n" % (k, lim) for k in ("heatTransfer", "massTransfer"))
    t2 = re.sub(r"(\nblending\n\{\n)", lambda m: m.group(1) + blend, t, count=1)
    assert t2 != t
    t = t2
    # Two-resistance heat transfer tables replace heatTransfer.
    pairs = [(a, b) for i, a in enumerate(phases) for b in phases[i + 1 :]]

    def model(kind, d, c, extra):
        return "    (%s in %s) { type %s; %s}\n" % (d, c, kind, extra)

    tables = ""
    for s_ in phases:
        body = ""
        for a, b in pairs:
            if s_ not in (a, b):
                continue
            for d, c in ((a, b), (b, a)):
                body += model("spherical" if s_ == d else "RanzMarshall", d, c, "residualAlpha 1e-4; ")
        tables += "heatTransfer.%s\n(\n%s);\n\n" % (s_, body)
    t2 = re.sub(r"\nheatTransfer\n\(.*?\n\);\n", "\n" + tables, t, count=1, flags=re.S)
    assert t2 != t, "heatTransfer table not found"
    t = t2
    t += (
        "\ninterfaceComposition\n(\n    (air in water)\n    {\n        type saturated;\n"
        "        species ( H2O );\n        Le 1.0;\n        saturationPressure { type ArdenBuck; }\n    }\n);\n"
        "\nmassTransfer.air\n(\n    (air in water) { type spherical; Le 1.0; }\n"
        "    (water in air) { type Frossling; Le 1.0; }\n);\n"
        "\nmassTransfer.water\n(\n    (air in water) { type Frossling; Le 1.0; }\n"
        "    (water in air) { type spherical; Le 1.0; }\n);\n"
    )
    write(case + "/constant/phaseProperties", t)

    # Traces of every phase.
    def internal(name):
        f = read(case + "/0/" + name)
        m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", f)
        n = int(m.group(1))
        vals = [float(v) for v in f[m.end() :].split(")")[0].split()[:n]]
        return f, m, vals

    names = ["alpha." + p for p in phases]
    data = {k: internal(k) for k in names}
    n = len(data[names[0]][2])
    trace = 0.01
    for c in range(n):
        v = [data[k][2][c] for k in names]
        lo = [max(x, trace) for x in v]
        big = max(range(len(v)), key=lambda i: v[i])
        lo[big] = 1 - sum(x for i, x in enumerate(lo) if i != big)
        for k, x in zip(names, lo):
            data[k][2][c] = x
    for k in names:
        f, m, vals = data[k]
        end = f.index(")", m.end())
        body = "\n".join("%.17g" % x for x in vals) + "\n"
        f = f[: m.end()] + "\n" + body + f[end:]
        if k != "alpha.air":
            f2 = re.sub(r"(outlet\s*\{[^}]*inletValue\s+)uniform 0;", r"\1uniform 0.01;", f)
            f2 = re.sub(r"(outlet\s*\{[^}]*\bvalue\s+)uniform 0;", r"\1uniform 0.01;", f2)
        else:
            f2 = re.sub(r"(outlet\s*\{[^}]*inletValue\s+)uniform 1;", r"\1uniform 0.98;", f)
            f2 = re.sub(r"(outlet\s*\{[^}]*\bvalue\s+)uniform 1;", r"\1uniform 0.98;", f2)
        assert f2 != f, k
        write(case + "/0/" + k, f2)
    # Every phase names its mass transfer table (v1912 looks each up).
    t = read(case + "/constant/phaseProperties")
    for p in phases:
        if "\nmassTransfer." + p + "\n" not in t:
            t += "\nmassTransfer.%s\n(\n);\n" % p
    write(case + "/constant/phaseProperties", t)
    w = read(case + "/constant/thermophysicalProperties.water")
    w2 = re.sub(r"Hf\s+0;", "Hf          -1.5879e+07;", w)
    w2 = re.sub(r"molWeight\s+18;", "molWeight   18.0153;", w2)
    assert w2.count("-1.5879e+07") == 1 and "18.0153" in w2
    write(case + "/constant/thermophysicalProperties.water", w2)
