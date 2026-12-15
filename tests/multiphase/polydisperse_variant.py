#!/usr/bin/env python3
"""Swap the population balance submodels of a bubbleColumnPolydisperse case.

Usage: polydisperse_variant.py models|binary|drift <case-dir>

models: coalescence by constant (rate 1e-10), hydrodynamic, Luo,
        PrinceBlanch (turbulence and buoyancy) and LehrMilliesMewes;
        breakup by powerLaw (LaakkonenAlopaeusAittamaa daughters) and
        LaakkonenAlopaeusAittamaa (uniformBinary daughters).
binary: no breakup; binary breakup by LuoSvendsen, LehrMilliesMewes and
        powerLawUniformBinary.
drift:  constant and densityChange drift and constant nucleation (2.5 mm),
        fed by a point mass source of air (fvOptions, 1e-5 kg/s); the air
        fraction is held at 0.01 or more (constant drift divides by the
        number density, zero where there is no air).
"""
import re
import sys

kind, case = sys.argv[1], sys.argv[2]
pp = case + "/constant/phaseProperties"
s = open(pp).read()


def set_list(s, key, body):
    t = re.sub(r"(\n        %s\s*)\((.*?)\);" % key,
               lambda m: "\n        %s\n        (\n%s\n        );" % (key, body), s, count=1, flags=re.S)
    assert t != s, key
    return t


if kind == "models":
    s = set_list(s, "coalescenceModels",
                 "            constant { rate 1e-10; }\n            hydrodynamic {}\n            Luo {}\n"
                 "            PrinceBlanch { turbulence on; buoyancy on; laminarShear off; }\n"
                 "            LehrMilliesMewes {}")
    s = set_list(s, "breakupModels",
                 "            powerLaw { power 0.05; daughterSizeDistributionModel LaakkonenAlopaeusAittamaa; }\n"
                 "            LaakkonenAlopaeusAittamaa { daughterSizeDistributionModel uniformBinary; }")
elif kind == "binary":
    s = set_list(s, "breakupModels", "")
    s = set_list(s, "binaryBreakupModels",
                 "            LuoSvendsen {}\n            LehrMilliesMewes {}\n"
                 "            powerLawUniformBinary { power 0.05; }")
elif kind == "drift":
    s = set_list(s, "driftModels", "            constant {}\n            densityChange {}")
    s = set_list(s, "nucleationModels", "            constant { departureDiameter 2.5e-3; velocityGroup air; }")
    with open(case + "/constant/fvOptions", "w") as f:
        f.write("""FoamFile { version 2.0; format ascii; class dictionary; location "constant"; object fvOptions; }
options
{
    massSource1
    {
        type            scalarSemiImplicitSource;
        timeStart       0;
        duration        500;
        selectionMode   points;
        points          ((0.075 0.9 0.05));
        volumeMode      absolute;
        injectionRateSuSp { thermo:rho.air (1.0e-5 0); }
    }
}
""")
    a = case + "/0/alpha.air"
    t = open(a).read()
    head, rest = t.split("internalField", 1)
    body, tail = rest.split(")", 1)
    pre, nums = body.split("(", 1)
    vals = [max(float(v), 0.01) for v in nums.split()]
    open(a, "w").write(head + "internalField" + pre + "(\n" + "\n".join(repr(v) for v in vals) + "\n)" + tail)
else:
    sys.exit("unknown variant " + kind)
open(pp, "w").write(s)
