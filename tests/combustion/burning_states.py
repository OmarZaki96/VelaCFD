#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Fires started from OpenFOAM's burning state, against stored OpenFOAM values (burning_states_validation.sh)."""
import json
import os
import re
import shutil
import subprocess
import sys

# Largest difference allowed, relative to the field's largest value. The
# stored values have 7 digits.
TOLERANCE = 1e-6
# On 2 processors: OpenFOAM's own runs on 2 are 3.3e-6 (mappedFlowRate) and
# 2.1e-5 (filmPyrolysisVelocityCoupled) off its serial ones.
TOLERANCE_2 = 5e-5
NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


def values(text):
    """The numbers of `uniform ...;` or `nonuniform List<..> n (...)`."""
    text = text.strip()
    if text.startswith("nonuniform"):
        i = text.find("(")
        text = text[i:] if i >= 0 else ""
    else:
        text = text[len("uniform"):]
    return [float(x) for x in re.findall(NUMBER, text)]


def parts(case, time, field):
    """{part: values} of a field: its cells and each patch that has a value. cloudMass: the clouds' mass totals."""
    if field == "cloudMass":
        out = {}
        root = f"{case}/{time}/uniform/lagrangian"
        for cloud in sorted(os.listdir(root)):
            s = open(f"{root}/{cloud}/{cloud}OutputProperties").read()
            out[cloud] = [float(x) for x in re.findall(r"\bmass\s+(" + NUMBER + ");", s)]
        return out
    s = open(f"{case}/{time}/{field}").read()
    b = s.index("boundaryField")
    out = {"cells": values(re.search(r"internalField\s+(.*?);", s[:b], re.S)[1])}
    for m in re.finditer(r"\n    (\S+)\s*\n    \{(.*?)\n    \}", s[b:], re.S):
        v = re.search(r"\n\s+value\s+((?:non)?uniform.*?);", m[2], re.S)
        if v:
            out[m[1]] = values(v[1])
    return out


def difference(a, b):
    """Largest difference of a from b, a single value standing for a uniform one."""
    if len(a) != len(b) and a and b:
        n = max(len(a), len(b))
        a, b = a * (n // len(a)), b * (n // len(b))
    if len(a) != len(b):
        return float("inf")
    return max((abs(x - y) if x == x and y == y else float("inf") for x, y in zip(a, b)), default=0.0)


def compare(case, stored, serial=None):
    """(largest relative difference, where) from the stored values, or from those of the case `serial`."""
    reference = {}
    for line in open(stored):
        time, field, part, *v = line.split()
        reference.setdefault((time, field), {})[part] = [float(x) for x in v]
    if serial:
        reference = {(time, field): parts(serial, time, field) for time, field in reference}
    worst = (0.0, "")
    for (time, field), ref in reference.items():
        got = parts(case, time, field)
        largest = max((abs(x) for v in ref.values() for x in v), default=0.0)
        for part, v in ref.items():
            d = difference(got.get(part, []), v) if v else 0.0
            if field == "cloudMass":
                largest = max(map(abs, v), default=0.0)
            worst = max(worst, (d / largest if largest else (1.0 if d else 0.0), f"{field} {part} at {time}"))
    return worst


def wall_fire(data, case, velocity):
    """v2412's wall fire with this velocity condition on the burning wall."""
    shutil.copytree(f"{data}/wallFire/case", case)
    for name, old, new in (("system/controlDict", r"(Version:\s*)v?\d+", r"\g<1>v2412"),
                           ("4/U", r"type\s+mappedFlowRate;", f"type {velocity};")):
        s = open(f"{case}/{name}").read()
        open(f"{case}/{name}", "w").write(re.sub(old, new, s, count=1))


def decomposed(vela, case):
    """The wall fire in two halves, one without wall faces, then put together again. Its regions are cut along the wall."""
    env = dict(os.environ, OMPI_ALLOW_RUN_AS_ROOT="1", OMPI_ALLOW_RUN_AS_ROOT_CONFIRM="1", OMP_NUM_THREADS="1")
    for region, n in (("", "2 1 1"), ("filmRegion", "1 1 2"), ("pyrolysisRegion", "1 1 2")):
        with open(f"{case}/system/{region}/decomposeParDict", "w") as f:
            f.write("FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n"
                    f"numberOfSubdomains 2;\nmethod simple;\ncoeffs {{ n ({n}); }}\n")
    regions = [[], ["-region", "filmRegion"], ["-region", "pyrolysisRegion"]]
    commands = [[vela, "decomposePar", "-case", case, "-time", "0,4"] + regions[0]]
    commands += [[vela, "decomposePar", "-case", case, "-time", "4"] + r for r in regions[1:]]
    commands += [["mpirun", "--oversubscribe", "-np", "2", vela, "-parallel", "-case", case]]
    commands += [[vela, "reconstructPar", "-case", case, "-time", "4.001:"] + r for r in regions]
    with open(f"{case}/log.vela", "w") as log:
        for c in commands:
            # A process that waits for the other one for ever must fail.
            if subprocess.run(c, stdout=log, stderr=subprocess.STDOUT, env=env, timeout=60).returncode:
                return " ".join(c)
    return None


def local_time_steps(case):
    """OpenFOAM 13's pool fire with a time step per cell, set by the flow, the consumed species and minDeltaT."""
    for name, old, new in (("system/fvSchemes", r"(ddtSchemes\s*\{[^}]*?default\s+)\w+", r"\g<1>localEuler"),
                           ("system/fvSolution", r"\Z",
                            "\nPIMPLE { maxCo 5; maxDeltaT 0.1; minDeltaT 0.08; alphaTemp 1; alphaY 2e-4;\n"
                            "    Yref { CH4 0.1; O2 0.2; } rDeltaTDampingCoeff 0.3; }\n"),
                           ("system/controlDict", r"\Z", "\nendTime 4; deltaT 1;\n")):
        s = open(f"{case}/{name}").read()
        open(f"{case}/{name}", "w").write(re.sub(old, new, s, count=1))


def main():
    vela, data, work = sys.argv[1:4]
    bad = 0
    for name in sorted(os.listdir(data)):
        start = json.load(open(f"{data}/{name}/what"))["start"]
        for stored in sorted(os.listdir(f"{data}/{name}")):
            if stored in ("case", "what"):
                continue
            case = f"{work}/{name}-{stored}"
            shutil.copytree(f"{data}/{name}/case", case)
            # The banner of controlDict tells Vela which OpenFOAM to follow.
            path = f"{case}/system/controlDict"
            s = open(path).read()
            version = stored if stored.startswith("v") else stored[2:]
            open(path, "w").write(re.sub(r"(Version:\s*)v?\d+", lambda m: m[1] + version, s, count=1))
            with open(f"{case}/log.vela", "w") as log:
                rc = subprocess.run([vela, "-case", case], stdout=log, stderr=subprocess.STDOUT).returncode
            if rc:
                out = open(f"{case}/log.vela").read()
                print(f"  FAILED {name} {stored} from {start}: " + " ".join(out[out.find("FATAL ERROR"):].split())[:300])
                bad += 1
                continue
            d, where = compare(case, f"{data}/{name}/{stored}")
            ok = d <= TOLERANCE
            bad += not ok
            print(f"  {'ok    ' if ok else 'FAILED'} {name} {stored} from {start}: {d:.1e} ({where}), tolerance {TOLERANCE:.0e}")
    for velocity in ("mappedFlowRate", "filmPyrolysisVelocityCoupled"):
        case, serial = f"{work}/wallFire-{velocity}-2", None
        wall_fire(data, case, velocity)
        try:
            failed = decomposed(vela, case)
        except subprocess.TimeoutExpired:
            failed = "a command did not end"
        if velocity != "mappedFlowRate":
            serial = f"{work}/wallFire-{velocity}"
            wall_fire(data, serial, velocity)
            with open(f"{serial}/log.vela", "w") as log:
                if subprocess.run([vela, "-case", serial], stdout=log, stderr=subprocess.STDOUT).returncode:
                    failed = "the serial run failed"
        d, where = (float("inf"), failed) if failed else compare(case, f"{data}/wallFire/v2412", serial)
        ok = d <= TOLERANCE_2
        bad += not ok
        print(f"  {'ok    ' if ok else 'FAILED'} wallFire v2412 on 2 processors, {velocity}: {d:.1e} ({where}), tolerance {TOLERANCE_2:.0e}")
    case = f"{work}/poolFire13-localTimeSteps"
    shutil.copytree(f"{data}/poolFire13/case", case)
    local_time_steps(case)
    with open(f"{case}/log.vela", "w") as log:
        failed = subprocess.run([vela, "-case", case], stdout=log, stderr=subprocess.STDOUT).returncode
    d, where = (float("inf"), "vela stopped") if failed else compare(case, f"{os.path.dirname(os.path.abspath(__file__))}/data/pool_fire_local_time_steps.txt")
    ok = d <= TOLERANCE
    bad += not ok
    print(f"  {'ok    ' if ok else 'FAILED'} poolFire13 of13 with local time steps: {d:.1e} ({where}), tolerance {TOLERANCE:.0e}")
    # Must fail: v1912 releases no gas from the burning wall, v2412 does.
    d, where = compare(f"{work}/wallFire-v2412", f"{data}/wallFire/v1912")
    ok = d > 100 * TOLERANCE
    bad += not ok
    print(f"  {'ok    ' if ok else 'FAILED'} control, v2412's wall fire must differ from v1912's: {d:.1e} ({where})")
    if bad:
        sys.exit(f"burning states validation FAILED ({bad})")
    print("burning states validation PASSED")


if __name__ == "__main__":
    main()
