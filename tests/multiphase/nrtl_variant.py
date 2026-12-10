#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn a copy of the bubbleColumnEvaporatingDissolving tutorial into a
nonRandomTwoLiquid interface-composition case.

Usage: nrtl_variant.py <case-dir>

Both phases gain a trace specie N2 (air's properties; none in the gas, 1e-3
in the liquid), and the gas side's saturated water model becomes
nonRandomTwoLiquid over water and N2: each specie's Yf is its liquid mass
fraction times its saturated model (water: ArdenBuck as before; N2: a
constant 2.5e5 Pa) times the activity coefficient of the gas's mole
fractions, with alpha 0.3 (+ 1e-3 Tf for N2) and interaction models
(constant 2 Pa for water, Antoine for N2) giving tau = lnPSat(Tf).
"""

import re
import sys

case = sys.argv[1]


def read(rel):
    with open(f"{case}/{rel}") as f:
        return f.read()


def write(rel, text):
    with open(f"{case}/{rel}", "w") as f:
        f.write(text)


def sub(pattern, repl, text, count=1, flags=0):
    out, n = re.subn(pattern, repl, text, count=count, flags=flags)
    assert n >= 1, pattern
    return out


for ph in ("gas", "liquid"):
    t = read(f"constant/thermophysicalProperties.{ph}")
    t = sub(r"species\s*\(\s*air\s+water\s*\);", "species\n(\n    air\n    water\n    N2\n);", t)
    if ph == "gas":
        t = sub(r'"\(mixture\|air\)"', '"(mixture|air|N2)"', t)
    else:
        # The liquid's air entry is a plain keyword: N2 copies it.
        m = re.search(r"\nair\n\{.*?\n\}\n", t, re.S)
        assert m
        t = t[: m.end()] + "\nN2" + m.group(0)[4:] + t[m.end():]
    write(f"constant/thermophysicalProperties.{ph}", t)

    y = read(f"0/air.{ph}")
    y = sub(r"object\s+air\.%s;" % ph, "object      N2.%s;" % ph, y)
    y = sub(r"internalField\s+uniform\s+[0-9.eE+-]+;", "internalField   uniform %s;" % ("0" if ph == "gas" else "0.001"), y)
    write(f"0/N2.{ph}", y)
    # The inert specie takes the rest.
    inert = "air" if ph == "gas" else "water"
    z = read(f"0/{inert}.{ph}")
    if ph == "liquid":
        z = sub(r"internalField\s+uniform\s+1;", "internalField   uniform 0.999;", z)
    write(f"0/{inert}.{ph}", z)

pp = read("constant/phaseProperties")
pp = sub(r"\(gas in liquid\)\s*\{\s*type\s+saturated;.*?saturationPressure\s*\{[^}]*\}\s*\}", """(gas in liquid)
    {
        type nonRandomTwoLiquid;
        species ( water N2 );
        Le 1.0;
        water
        {
            type saturated;
            species ( water );
            Le 1.0;
            saturationPressure
            {
                type ArdenBuck;
            }
            alpha 0.3;
            beta 0;
            interaction
            {
                type constant;
                pSat 2;
                Tsat 373;
            }
        }
        N2
        {
            type saturated;
            species ( N2 );
            Le 1.0;
            saturationPressure
            {
                type constant;
                pSat 2.5e5;
                Tsat 300;
            }
            alpha 0.3;
            beta 1e-3;
            interaction
            {
                type Antoine;
                A 0.5;
                B -100;
                C 0;
            }
        }
    }""", pp, flags=re.S)
write("constant/phaseProperties", pp)
