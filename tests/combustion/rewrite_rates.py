#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
#
# Rewrites a chemkinToFoam reactions file (the chemFoam h2 tutorial's) so
# that it uses every reaction-rate type of OpenFOAM v1912 that the
# tutorials' mechanisms do not: SRI fall-off, chemically activated
# (Lindemann, Troe, SRI), LandauTeller, Janev, powerSeries and
# non-equilibrium reversible Arrhenius / LandauTeller. The coefficients
# keep each reaction's Arrhenius rate and add small changes, so the
# mechanism still ignites like the original.
#   rewrite_rates.py <constant/reactions>
import re
import sys

path = sys.argv[1]
text = open(path).read()
start = text.index("reactions")
body = text[start:]
# Reaction blocks: "name\n    {\n ... \n    }" at the indentation of 4.
blocks = list(re.finditer(r"\n    (\S+)\n    \{\n(.*?)\n    \}", body, re.S))


def entry(b, key):
    m = re.search(r"^\s*" + key + r"\s+([^;]+);", b, re.M)
    return m.group(1).strip()


def arr(b):
    return entry(b, "A"), entry(b, "beta"), entry(b, "Ta")


def k(name, a, ind="        "):
    return f"{ind}{name}\n{ind}{{\n{ind}    A {a[0]};\n{ind}    beta {a[1]};\n{ind}    Ta {a[2]};\n{ind}}}\n"


def scaled(a, f):
    return (repr(float(a[0]) * f), a[1], a[2])


def simple(b, typ, extra):
    eq = entry(b, "reaction")
    a = arr(b)
    return (f"        type {typ};\n        reaction {eq};\n        A {a[0]};\n        beta {a[1]};\n"
            f"        Ta {a[2]};\n{extra}")


def nonEq(b, rate, extra):
    eq = entry(b, "reaction")
    a = arr(b)
    fwd = f"        forward\n        {{\n            A {a[0]};\n            beta {a[1]};\n            Ta {a[2]};\n{extra}        }}\n"
    r = scaled(a, 1e-4)
    rev = f"        reverse\n        {{\n            A {r[0]};\n            beta {r[1]};\n            Ta {r[2]};\n{extra}        }}\n"
    return f"        type nonEquilibriumReversible{rate}Reaction;\n        reaction {eq};\n{fwd}{rev}"


def fallOff(b, typ, F, chemAct):
    eq = entry(b, "reaction")
    k0 = re.search(r"k0\s*\{(.*?)\}", b, re.S).group(1)
    kInf = re.search(r"kInf\s*\{(.*?)\}", b, re.S).group(1)
    a0 = arr(k0)
    aInf = arr(kInf)
    if chemAct:  # keep the chemically activated rate (k0/(1 + Pr)) moderate
        a0 = scaled(a0, 0.01)
    eff = b[b.index("thirdBodyEfficiencies"):]
    if chemAct:
        # v1912's ChemicallyActivatedReactionRate reads k0, kInf, F and the
        # efficiencies all from the reaction dictionary itself (k0 == kInf).
        coeffs = re.search(r"(coeffs.*?\)\s*;)", eff, re.S).group(1)
        return (f"        type {typ};\n        reaction {eq};\n        A {a0[0]};\n        beta {a0[1]};\n"
                f"        Ta {a0[2]};\n" + F.replace("            ", "        ") + f"        {coeffs}\n")
    return (f"        type {typ};\n        reaction {eq};\n" + k("k0", a0) + k("kInf", aInf) +
            f"        F\n        {{\n{F}        }}\n        {eff.rstrip()}\n")


troe = "            alpha 0.5;\n            Tsss 100;\n            Ts 1000;\n            Tss 5000;\n"
sri = "            a 0.5;\n            b 200;\n            c 1000;\n            d 1.1;\n            e 0.05;\n"
lt = "            B 2;\n            C -5;\n"
newBodies = {}
arrh = [m for m in blocks if "reversibleArrheniusReaction;" in m.group(2)]
fo = [m for m in blocks if "ArrheniusLindemannFallOffReaction;" in m.group(2)]
newBodies[arrh[0].group(1)] = simple(arrh[0].group(2), "reversibleLandauTellerReaction", "        B 2;\n        C -5;\n")
newBodies[arrh[1].group(1)] = simple(arrh[1].group(2), "reversibleJanevReaction",
                                     "        b (0.02 -0.01 0.003 -2e-4 0 0 0 0 1e-9);\n")
newBodies[arrh[2].group(1)] = simple(arrh[2].group(2), "irreversiblepowerSeriesReaction",
                                     "        coeffs (20 -1000 2e4 -1e5);\n")
newBodies[arrh[3].group(1)] = nonEq(arrh[3].group(2), "Arrhenius", "")
newBodies[arrh[4].group(1)] = nonEq(arrh[4].group(2), "LandauTeller", lt)
newBodies[arrh[5].group(1)] = simple(arrh[5].group(2), "irreversibleLandauTellerReaction", "        B -1;\n        C 3;\n")
newBodies[fo[0].group(1)] = fallOff(fo[0].group(2), "reversibleArrheniusSRIFallOffReaction", sri, False)
newBodies[fo[1].group(1)] = fallOff(fo[1].group(2), "reversibleArrheniusTroeChemicallyActivatedReaction", troe, True)
newBodies[fo[2].group(1)] = fallOff(fo[2].group(2), "irreversibleArrheniusSRIChemicallyActivatedReaction", sri, True)
newBodies[fo[3].group(1)] = fallOff(fo[3].group(2), "reversibleArrheniusLindemannChemicallyActivatedReaction", "",
                                    True)

import os
keep = os.environ.get("RATES_ONLY")
if keep:  # development: apply only the listed rewrites (indices)
    names = list(newBodies)
    newBodies = {names[int(i)]: newBodies[names[int(i)]] for i in keep.split(",")}
out = body
for m in reversed(blocks):
    if m.group(1) in newBodies:
        out = out[: m.start(2)] + newBodies[m.group(1)].rstrip("\n") + out[m.end(2):]
open(path, "w").write(text[:start] + out)
print(f"  rewrote {len(newBodies)} reactions")
