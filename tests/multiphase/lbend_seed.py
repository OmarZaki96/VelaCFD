#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Seed a prepared LBend case (reactingTwoPhaseEulerFoam RAS tutorial).

Usage: lbend_seed.py <case-dir> <alpha-min> <alpha-amplitude> [elastic-patch]

The tutorial starts with no solids in the bend, where every kinetic-theory
term and the Johnson-Jackson wall coefficients (all proportional to the
solids fraction) are zero. This writes a smooth non-uniform solids fraction
alpha-min + alpha-amplitude (1 + sin(...)) and granular temperature, so the
radial distribution, granular pressure, conductivity, viscosity and wall
conditions act from the first step. With alpha-min + 2 alpha-amplitude
above alphaMinFriction (0.5) the Schaeffer friction acts too. The energy
and kinetic-energy convection become linear (limitedLinear switches on
round-off in the uniform temperature fields). An optional patch name gets
its own JohnsonJacksonParticleTheta entry with restitutionCoefficient 1
(the fixed-gradient branch of that condition).
"""

import math
import re
import sys


def put(case, field, values):
    path = f"{case}/0/{field}"
    with open(path) as f:
        text = f.read()
    body = "\n".join("%.17g" % v for v in values)
    text, n = re.subn(
        r"internalField\s+uniform\s+[^;]*;",
        lambda _: f"internalField nonuniform List<scalar> {len(values)}\n(\n{body}\n);",
        text,
        count=1,
    )
    if n != 1:
        sys.exit(f"{path}: no uniform internalField")
    with open(path, "w") as f:
        f.write(text)


def replace_once(path, old, new):
    with open(path) as f:
        text = f.read()
    if text.count(old) != 1:
        sys.exit(f"{path}: expected one '{old.strip()}'")
    with open(path, "w") as f:
        f.write(text.replace(old, new))


def main():
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    case, a0, a1 = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    with open(f"{case}/constant/polyMesh/owner") as f:
        m = re.search(r"nCells:\s*(\d+)", f.read())
    if not m:
        sys.exit(f"{case}: no nCells in polyMesh/owner")
    n = int(m.group(1))
    # blockMesh numbers the cells in rows of 16 across the channel.
    put(case, "alpha.solids", [a0 + a1 * (1 + math.sin(2 * math.pi * (i % 16) / 16 + 0.1 * (i // 16))) for i in range(n)])
    put(case, "Theta.solids", [1e-4 * (1 + 0.5 * math.cos(0.07 * i)) for i in range(n)])
    schemes = f"{case}/system/fvSchemes"
    replace_once(schemes, '"div\\(alphaRhoPhi.*,(h|e).*\\)"  Gauss limitedLinear 1;', '"div\\(alphaRhoPhi.*,(h|e).*\\)"  Gauss linear;')
    replace_once(schemes, '"div\\(alphaRhoPhi.*,K.*\\)"      Gauss limitedLinear 1;', '"div\\(alphaRhoPhi.*,K.*\\)"      Gauss linear;')
    if len(sys.argv) == 5:
        patch = sys.argv[4]
        replace_once(
            f"{case}/0/Theta.solids",
            '    "wall.*"\n',
            f"    {patch}\n    {{\n        type            JohnsonJacksonParticleTheta;\n"
            "        restitutionCoefficient 1;\n        specularityCoefficient 0.1;\n"
            '        value           uniform 0.0001;\n    }\n    "wall.*"\n',
        )


if __name__ == "__main__":
    main()
