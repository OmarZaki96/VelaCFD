#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Single-step combustion models against stored OpenFOAM fields (single_step_validation.sh)."""
import os
import re
import shutil
import subprocess
import sys

# Largest difference allowed, relative to the field's range. Local time
# stepping runs to larger times, and EDC integrates stiff chemistry with the
# case's ODE tolerance.
TOLERANCE = {"v1912-EDM-semi-LTS": 1e-7, "v2412-ifc-LTS": 1e-7, "of14-EDC-both": 1e-6}
FIELDS_FILE = "reference"


def internal(path):
    s = open(path).read()
    i = s.index("internalField")
    body = s[i:s.index("boundaryField", i)]
    m = re.search(r"\buniform\s+(\([^)]*\)|\S+?)\s*;", body)
    if m and "nonuniform" not in body:
        return [float(x) for x in m.group(1).strip("()").split()]
    return [float(x) for x in body[body.index("(") + 1:body.rindex(")")].replace("(", " ").replace(")", " ").split()]


def reference(case):
    for line in open(f"{case}/{FIELDS_FILE}"):
        if line.startswith("#"):
            continue
        name, comps, *v = line.split()
        yield name, int(comps), [float(x) for x in v]


def run(vela, case):
    with open(f"{case}/log.vela", "w") as log:
        rc = subprocess.run([vela, "-case", case], stdout=log, stderr=subprocess.STDOUT).returncode
    return rc, open(f"{case}/log.vela").read()


def compare(case, parts=("",)):
    """The largest difference of any field and its name (parts: the processor directories, in order)."""
    root = f"{case}/{parts[0]}"
    t = max((d for d in os.listdir(root) if re.fullmatch(r"[\d.e+-]+", d)), key=float)
    worst = (0.0, "none")
    for name, comps, b in reference(case):
        paths = [f"{case}/{p}/{t}/{name}" for p in parts]
        if not all(map(os.path.exists, paths)):
            return float("inf"), name + " (not written)"
        a = [x for p in paths for x in internal(p)]
        if len(a) == comps:
            a = a * (len(b) // comps)
        elif len(b) == comps:
            b = b * (len(a) // comps)
        if len(a) != len(b):
            return float("inf"), name + " (size)"
        # (a uniform field has no range: relative to its size then)
        size = max(map(abs, b))
        spread = max(max(b[k::comps]) - min(b[k::comps]) for k in range(comps))
        scale = spread if spread > 1e-9 * size else size
        d = max(abs(x - y) for x, y in zip(a, b))
        if not d <= 1e300:
            return float("inf"), name
        if scale > 0 and d / scale > worst[0]:
            worst = (d / scale, name)
    return worst


def edit(case, a, b):
    for f in ("combustionProperties", "reactionProperties"):
        p = f"{case}/constant/{f}"
        if os.path.exists(p):
            s, n = re.subn(a, b, open(p).read(), count=1)
            if n:
                open(p, "w").write(s)
                return
    raise SystemExit(f"nothing to change: {a}")


def main():
    vela, data, work = sys.argv[1:4]
    bad = 0
    for name in sorted(os.listdir(data)):
        case = f"{work}/{name}"
        shutil.copytree(f"{data}/{name}", case)
        rc, out = run(vela, case)
        if rc:
            print(f"  FAILED {name}: " + re.sub(r"\s+", " ", out[out.find("FATAL ERROR"):])[:300])
            bad += 1
            continue
        d, field = compare(case)
        tol = TOLERANCE.get(name, 1e-9)
        ok = d <= tol
        bad += not ok
        print(f"  {'ok    ' if ok else 'FAILED'} {name}: {d:.1e} ({field}), tolerance {tol:.0e}")
    # Must fail: another model constant.
    case = f"{work}/control"
    shutil.copytree(f"{data}/of13-diffusion", case)
    edit(case, r"\bC 5;", "C 5.01;")
    rc, _ = run(vela, case)
    d, field = compare(case) if rc == 0 else (0.0, "did not run")
    ok = d > 1e-6
    bad += not ok
    print(f"  {'ok    ' if ok else 'FAILED'} control, C 5.01 for 5 must differ: {d:.1e} ({field})")
    # OpenFOAM 14 stops at a sum of mass fractions outside 0.999 to 1.001; OpenFOAM 13 divides by it.
    for name, stops in (("of14-diffusion-semi-e", True), ("of13-diffusion", False)):
        case = f"{work}/sum-{name}"
        shutil.copytree(f"{data}/{name}", case)
        path = f"{case}/0/N2"
        s = open(path).read()
        i = s.index("(", s.index("nonuniform")) + 1
        first = s[i:].split()[0]
        k = s.index(first, i)
        open(path, "w").write(s[:k] + str(float(first) + 0.002) + s[k + len(first):])
        rc, out = run(vela, case)
        ok = (rc != 0 and "add up to" in out) if stops else rc == 0
        bad += not ok
        print(f"  {'ok    ' if ok else 'FAILED'} {name}, mass fractions adding up to 1.002: {'stops' if rc else 'runs'}")
    if bad:
        sys.exit(f"single-step combustion validation FAILED ({bad})")
    print("single-step combustion validation PASSED")


if __name__ == "__main__":
    main()
