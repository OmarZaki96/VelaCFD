#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Rules that differ between OpenFOAM versions, against stored OpenFOAM values (version_rules_validation.sh)."""
import os
import re
import shutil
import subprocess
import sys

from burning_states import compare

# case: (largest relative difference allowed, version whose rules must fail, or None). The two density-limit cases
# start from rest, where OpenFOAM's own round-off reaches 1e-5 of the velocity.
CASES = {
    "inlet14": (1e-9, "13"),
    "reverseRate14": (1e-10, None),
    "rhoLimits2606": (1e-4, "v2412"),
    "rhoLimitsRegion1912": (1e-4, None),
    "sorption2606": (1e-9, None),
    "variableHtc2606": (1e-7, "v2412"),
    "cubic2606": (1e-9, "v2412"),
    "cubic14": (1e-9, "13"),
    "limitedCubic2606": (1e-9, "v2412"),
    "limitedCubicV2606": (1e-9, "v2412"),
    "storedGradient2606": (1e-9, "v2412"),
    "mappedInlet14": (1e-9, None),
    "swirlInlet14": (1e-9, None),
    "massOutlet14": (1e-9, None),
    "matchedOutlet2412": (1e-9, None),
    "matchedInletValue2412": (1e-9, None),
    "pressurePatches2412": (1e-9, None),
    "symmetryPatches13": (1e-10, None),
    "marshakStart2412": (1e-9, None),
    "fixedGradient2412": (1e-9, None),
    "particleForces2412": (1e-9, None),
    "melting2212": (1e-8, "v2112"),
    "melting2006": (1e-8, "v1912"),
    "evaporation2412": (1e-10, None),
    "coalDust2212": (1e-9, "v2006"),
    "packing2212": (1e-9, "v2006"),
}


def run(vela, case):
    with open(f"{case}/log.vela", "w") as log:
        env = dict(os.environ, OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "1"))
        code = subprocess.run([vela, "-strict", "-case", case], stdout=log, stderr=subprocess.STDOUT, env=env)
    return code.returncode == 0


def main():
    vela, data, work = sys.argv[1:4]
    failed = False
    for name, (tolerance, other) in CASES.items():
        for version in (None, other) if other else (None,):
            case = f"{work}/{name}" + (f"_as_{version}" if version else "")
            shutil.copytree(f"{data}/{name}", case)
            if version:
                path = f"{case}/system/controlDict"
                s = open(path).read()
                open(path, "w").write(re.sub(r"(Version:\s*)v?\d+", rf"\g<1>{version}", s, count=1))
            if not run(vela, case):
                print(f"{name}: vela failed, see {case}/log.vela")
                print("".join(open(f"{case}/log.vela").readlines()[-5:]))
                failed = True
                continue
            worst, where = compare(case, f"{data}/{name}/reference.txt")
            good = worst > 10 * tolerance if version else worst < tolerance
            label = f"must-fail control, {version}'s rule" if version else "OpenFOAM"
            print(f"  {name}: {label}: {worst:.1e} ({where}) {'ok' if good else 'FAILED'}")
            failed = failed or not good
    print("version rules validation: " + ("FAILED" if failed else "PASS"))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
