#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Turn a copy of the bubbleColumnEvaporatingDissolving tutorial into a Raoult
interface-composition case.

Usage: raoult_variant.py <case-dir>

OpenFOAM v1912 builds Raoult's per-specie models only between phases of the
const/eConst/rhoConst thermo type, so both phases get the rhoConst equation of
state (gas 1.2 kg/m^3, liquid the tutorial's 1027 kg/m^3), and the liquid's
Henry air model becomes Raoult with a saturated (Antoine, about 0.6 Pa near
350 K) model of the air: Yf = Y_air,gas W_air/(W p) pSat(Tf).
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


gas = read("constant/thermophysicalProperties.gas")
gas = sub(r"equationOfState\s+perfectGas;", "equationOfState rhoConst;", gas)
# Each specie entry gets an equationOfState after its specie subdictionary.
gas = sub(r"(\n    specie\n    \{[^}]*\})", r"\1\n    equationOfState\n    {\n        rho         1.2;\n    }",
          gas, count=0)
write("constant/thermophysicalProperties.gas", gas)

liq = read("constant/thermophysicalProperties.liquid")
liq = sub(r"equationOfState\s+perfectFluid;", "equationOfState rhoConst;", liq)
liq = sub(r"R\s+3000;\s*rho0\s+1027;", "rho         1027;", liq, count=0)
write("constant/thermophysicalProperties.liquid", liq)

pp = read("constant/phaseProperties")
pp = sub(r"\(liquid in gas\)\s*\{\s*type\s+Henry;[^}]*\}", """(liquid in gas)
    {
        type Raoult;
        species ( air );
        Le 1.0;
        air
        {
            type saturated;
            species ( air );
            Le 1.0;
            saturationPressure
            {
                type Antoine;
                A 2.346;
                B -1000;
                C 0;
            }
        }
    }""", pp, flags=re.S)
write("constant/phaseProperties", pp)
