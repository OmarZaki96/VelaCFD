#!/usr/bin/env python3
# VelaCFD - GPU-native finite-volume CFD
# SPDX-License-Identifier: LicenseRef-PolyForm-Noncommercial-1.0.0
"""Changed settings of a small pool fire against stored OpenFOAM fields (fire_settings_validation.sh)."""
import os
import re
import shutil
import subprocess
import sys

# Largest difference allowed, relative to the field's range. The plume is
# sensitive: OpenFOAM with T moved by 1e-12 differs from itself by 1e-5 here.
TOLERANCE = 3e-5


def internal(path):
    s = open(path).read()
    i = s.index("internalField")
    body = s[i:s.index("boundaryField", i)]
    m = re.search(r"\buniform\s+(\([^)]*\)|\S+?)\s*;", body)
    if m and "nonuniform" not in body:
        return [float(x) for x in m.group(1).strip("()").split()]
    return [float(x) for x in body[body.index("(") + 1:body.rindex(")")].replace("(", " ").replace(")", " ").split()]


def reference(case):
    for line in open(f"{case}/reference"):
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


def build(data, version, variant, case):
    """The version's base case with the variant's own files on top."""
    shutil.copytree(f"{data}/{version}/base", case)
    if variant != "base":
        shutil.copytree(f"{data}/{version}/{variant}", case, dirs_exist_ok=True)


def asOpenFOAM(case, time, ranks):
    """Patches without faces on a processor get their emissivity as OpenFOAM writes it: an empty list."""
    n = 0
    for i in range(ranks):
        root = f"{case}/processor{i}"
        for t in os.listdir(root):
            path = f"{root}/{t}/G"
            if os.path.exists(path) and float(t) == time:
                s, k = re.subn(r"emissivity\s+uniform [\d.]+;(\s+value\s+nonuniform List<scalar> 0\(\);)",
                               r"emissivity nonuniform List<scalar> 0();\1", open(path).read())
                open(path, "w").write(s)
                n += k
    assert n, "no empty patch in the restart files"


def runRanks(vela, case, ranks):
    """Decomposes the case (decomposeParDict) and runs it on `ranks` processors, with a restart if the case has a `restart` time."""
    mpi = ["mpirun", "--allow-run-as-root", "--oversubscribe", "-np", str(ranks)]
    solve = mpi + [vela, "-case", case, "-parallel"]
    commands = [[vela, "decomposePar", "-case", case], solve]
    control = f"{case}/system/controlDict"
    text = open(control).read()
    if os.path.exists(f"{case}/restart"):
        # Stop at this time and go on from the files written there.
        half = open(f"{case}/restart").read().strip()
        commands.append(solve)
        open(control, "w").write(re.sub(r"\bendTime\s+[^;]+;", f"endTime {half};", text))
    with open(f"{case}/log.vela", "w") as log:
        for i, cmd in enumerate(commands):
            if i == 2:
                open(control, "w").write(re.sub(r"\bstartFrom\s+[^;]+;", "startFrom latestTime;", text))
                asOpenFOAM(case, float(half), ranks)
            rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode
            if rc:
                break
    return rc, open(f"{case}/log.vela").read()


def main():
    vela, data, work = sys.argv[1:4]
    bad = 0
    for version in sorted(os.listdir(data)):
        for variant in sorted(os.listdir(f"{data}/{version}")):
            if variant == "base":
                continue
            case = f"{work}/{version}-{variant}"
            build(data, version, variant, case)
            parts = ("",)
            if os.path.exists(f"{case}/ranks"):
                ranks = int(open(f"{case}/ranks").read())
                parts = [f"processor{i}" for i in range(ranks)]
                rc, out = runRanks(vela, case, ranks)
            else:
                rc, out = run(vela, case)
            if rc:
                print(f"  FAILED {version} {variant}: " + re.sub(r"\s+", " ", out[out.find("FATAL ERROR"):])[:300])
                bad += 1
                continue
            d, field = compare(case, parts)
            ok = d <= TOLERANCE
            bad += not ok
            print(f"  {'ok    ' if ok else 'FAILED'} {version} {variant}: {d:.1e} ({field}), tolerance {TOLERANCE:.0e}")
    # Must fail: another heat transfer coefficient at the floor.
    case = f"{work}/control"
    build(data, "v2412", "coef", case)
    path = f"{case}/0/T"
    s, n = re.subn(r"\bh uniform 20;", "h uniform 21;", open(path).read())
    assert n == 1, "nothing to change"
    open(path, "w").write(s)
    rc, _ = run(vela, case)
    d, field = compare(case) if rc == 0 else (0.0, "did not run")
    ok = d > 10 * TOLERANCE
    bad += not ok
    print(f"  {'ok    ' if ok else 'FAILED'} control, h 21 for 20 must differ: {d:.1e} ({field})")
    if bad:
        sys.exit(f"fire settings validation FAILED ({bad})")
    print("fire settings validation PASSED")


if __name__ == "__main__":
    main()
